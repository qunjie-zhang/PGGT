#!/usr/bin/env python3
"""Regression tests for PGGT 1.1 runtime optimizations."""

from __future__ import annotations

import csv
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / "src" / "pggt" / "workflow"
DIAMOND_FILTER = (
    WORKFLOW
    / "modules"
    / "component_filter"
    / "03_filter_diamond_hits_to_component_pairs.py"
)


class RuntimeOptimizationTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("diamond"), "diamond is required")
    def test_component_filter_runs_with_fai_and_streamed_diamond(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gff_dir = root / "gff"
            fasta_dir = root / "fasta"
            output = root / "out"
            gff_dir.mkdir()
            fasta_dir.mkdir()
            component_table = root / "components.tsv"
            component_table.write_text(
                "component_id\ttotal_genes\tspecies_count\t"
                "max_genes_per_species\tA\tB\n"
                "component_0000001\t2\t2\t1\tgeneA\tgeneB\n",
                encoding="ascii",
            )
            codons = ("GCT", "GAT", "TTT", "CAA", "TGG")
            cds = "ATG" + "".join(codons[i % len(codons)] for i in range(99))
            cds += "TAA"
            self.assertEqual(len(cds), 303)
            for sample, gene in (("A", "geneA"), ("B", "geneB")):
                transcript = f"tx{sample}"
                (gff_dir / f"{sample}.renamed.sorted.chr.gff3").write_text(
                    "##gff-version 3\n"
                    f"chr1\ttest\tgene\t1\t303\t.\t+\t.\tID={gene}\n"
                    f"chr1\ttest\tmRNA\t1\t303\t.\t+\t.\t"
                    f"ID={transcript};Parent={gene}\n"
                    f"chr1\ttest\texon\t1\t303\t.\t+\t.\t"
                    f"Parent={transcript}\n"
                    f"chr1\ttest\tCDS\t1\t303\t.\t+\t0\t"
                    f"Parent={transcript}\n",
                    encoding="ascii",
                )
                fasta = fasta_dir / f"{sample}.fa"
                fasta.write_text(f">chr1\n{cds}\n", encoding="ascii")
                Path(str(fasta) + ".fai").write_text(
                    "chr1\t303\t6\t303\t304\n",
                    encoding="ascii",
                )

            runner = (
                WORKFLOW / "modules" / "component_filter"
                / "run_diamond_structure_filter.sh"
            )
            environment = os.environ.copy()
            # The synthetic protein is repetitive; disable masking only for
            # this tiny plumbing test so DIAMOND emits the cross-sample hit.
            environment["DIAMOND_MODE"] = "--fast --masking 0"
            environment["PYTHON_WORKERS"] = "2"
            subprocess.run(
                [
                    "bash",
                    str(runner),
                    "-i",
                    str(component_table),
                    "-d",
                    str(gff_dir),
                    "-g",
                    str(fasta_dir),
                    "-o",
                    str(output),
                    "-t",
                    "2",
                ],
                check=True,
                capture_output=True,
                text=True,
                env=environment,
            )

            final_table = output / "10.filtered_component_table.txt"
            with final_table.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            matching = [
                row for row in rows
                if row["A"] == "geneA" and row["B"] == "geneB"
            ]
            diagnostics = {
                name: (output / name).read_text()
                for name in (
                    "04.diamond_hits.component_candidates.tsv",
                    "06.edge_scores.tsv",
                    "09.filtered_edges.rejected.tsv",
                )
                if (output / name).is_file()
            }
            self.assertEqual(
                len(matching),
                1,
                msg=f"rows={rows!r}; diagnostics={diagnostics!r}",
            )
            self.assertFalse((output / "03.diamond_hits.raw.tsv").exists())

    @unittest.skipUnless(shutil.which("bedtools"), "bedtools is required")
    def test_graph_module_runs_with_direct_sample_shards(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gff_dir = root / "gff"
            output = root / "out"
            gff_dir.mkdir()
            output.mkdir()
            gfa = root / "test.gfa"
            gfa.write_text(
                "H\tVN:Z:1.1\n"
                "S\t1\tAAAAA\n"
                "S\t2\tCCCCC\n"
                "W\tA\t0\tchr1\t0\t10\t>1>2\n"
                "W\tB\t0\tchr1\t0\t10\t>1>2\n",
                encoding="ascii",
            )
            for sample, gene in (("A", "geneA"), ("B", "geneB")):
                (gff_dir / f"{sample}.renamed.sorted.chr.gff3").write_text(
                    "##gff-version 3\n"
                    f"chr1\ttest\tgene\t1\t5\t.\t+\t.\tID={gene}\n",
                    encoding="ascii",
                )

            graph_dir = WORKFLOW / "modules" / "graph"
            subprocess.run(
                [
                    "bash",
                    str(graph_dir / "run_graph_mapping_allgenome_noref.sh"),
                    "-g",
                    str(gfa),
                    "-d",
                    str(gff_dir),
                    "-s",
                    "A B",
                    "-p",
                    str(graph_dir),
                    "-o",
                    str(output),
                    "-t",
                    "2",
                    "-m",
                    "4",
                    "-j",
                    "2",
                    "-q",
                    "1",
                ],
                check=True,
                capture_output=True,
                text=True,
            )

            table = output / "noref_gene_map.all_gene_component_table.txt"
            with table.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            matching = [
                row for row in rows
                if row["A"] == "geneA" and row["B"] == "geneB"
            ]
            self.assertEqual(len(matching), 1)
            self.assertFalse(
                (output / "sample_segment_all_test.txt").exists()
            )

    def test_diamond_filter_accepts_streamed_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidate.tsv"
            output = root / "filtered.tsv"
            candidates.write_text(
                "original_component_id\tsample_a\tgene_a\tnode_a\t"
                "sample_b\tgene_b\tnode_b\n"
                "component_1\tA\ta\tA|a\tB\tb\tB|b\n",
                encoding="ascii",
            )
            hit = (
                "A|a\tB|b\t90\t100\t100\t100\t1\t100\t1\t100\t"
                "1e-20\t200\n"
            )
            subprocess.run(
                [
                    sys.executable,
                    str(DIAMOND_FILTER),
                    "--candidate-pairs",
                    str(candidates),
                    "--diamond-raw",
                    "-",
                    "--out",
                    str(output),
                ],
                input=hit,
                text=True,
                check=True,
            )

            with output.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["qseqid"], "A|a")
            self.assertEqual(rows[0]["sseqid"], "B|b")
            self.assertEqual(rows[0]["bitscore"], "200.000")

    def test_graph_runner_uses_direct_sample_shards(self):
        source = (
            WORKFLOW / "modules" / "graph"
            / "run_graph_mapping_allgenome_noref.sh"
        ).read_text(encoding="utf-8")
        self.assertIn("segments.unsorted.tsv", source)
        self.assertNotIn("sample_segment_all_test.txt", source)

    def test_component_filter_streams_diamond_hits(self):
        source = (
            WORKFLOW / "modules" / "component_filter"
            / "run_diamond_structure_filter.sh"
        ).read_text(encoding="utf-8")
        self.assertIn("--diamond-raw -", source)
        self.assertIn("--query-cover 30", source)
        self.assertNotIn("03.diamond_hits.raw.tsv", source)

    def test_component_filter_uses_indexed_fasta(self):
        source = (
            WORKFLOW / "modules" / "component_filter"
            / "02_extract_longest_proteins_and_structure.py"
        ).read_text(encoding="utf-8")
        self.assertIn("class IndexedFasta:", source)
        self.assertNotIn("def load_fasta(", source)

    def test_miniprot_scheduler_has_no_batch_barrier(self):
        source = (
            WORKFLOW / "modules" / "singleton_cnv"
            / "run_singleton_orthogroup_miniprot_pfam_v5.sh"
        ).read_text(encoding="utf-8")
        self.assertIn("wait_for_one_mapping", source)
        self.assertNotIn("wait_miniprot_batch", source)


if __name__ == "__main__":
    unittest.main()
