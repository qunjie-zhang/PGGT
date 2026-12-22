#!/usr/bin/env python3
"""Regression tests for PGGT module 5."""

from __future__ import annotations

import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MODULE = ROOT / "src" / "pggt" / "workflow" / "modules" / "allele_cnv_pav"
BUILD_TABLE = MODULE / "build_allele_cnv_pav_table.py"
BUILD_W = MODULE / "make_w_gfa_from_allele_table.py"
RUNNER = MODULE / "run_allele_cnv_pav_module.sh"


def write_gff(path, records):
    with path.open("w") as handle:
        handle.write("##gff-version 3\n")
        for chrom, start, end, strand, gene in records:
            handle.write(
                f"{chrom}\ttest\tgene\t{start}\t{end}\t.\t"
                f"{strand}\t.\tID={gene};Name={gene}\n"
            )


class Module5Tests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.samples = self.root / "species_list.txt"
        self.samples.write_text("Ref\nA\nB\n")
        self.input_table = self.root / "input.tsv"
        self.input_table.write_text(
            "filtered_component_id\tsource_original_component_ids\t"
            "total_genes\tspecies_count\tmax_genes_per_species\t"
            "support_edge_count\tmean_pident\tmin_min_cov\t"
            "component_class\tRef\tA\tB\n"
            "c1\to1\t4\t3\t2\t3\t99\t0.9\tone_to_many_supported\t"
            "r1,r2\ta1\tb1\n"
            "c2\to2\t3\t2\t2\t2\t98\t0.8\tone_to_many_supported\t"
            "NA\ta2,a3\tb2\n"
            "c3\to3\t2\t2\t1\t1\t97\t0.7\tone_to_one_partial\t"
            "r3\tNA\tb3\n"
        )
        self.gff = self.root / "gff"
        self.gff.mkdir()
        write_gff(
            self.gff / "Ref.renamed.sorted.chr.gff3",
            [
                ("chr1", 10, 15, "+", "r1"),
                ("chr1", 20, 25, "-", "r2"),
                ("chr2", 1, 5, "+", "r3"),
            ],
        )
        write_gff(
            self.gff / "A.renamed.sorted.chr.gff3",
            [
                ("chr1", 11, 16, "+", "a1"),
                ("chr1", 21, 26, "-", "a2"),
                ("chr1", 27, 32, "+", "a3"),
            ],
        )
        write_gff(
            self.gff / "B.renamed.sorted.chr.gff3",
            [
                ("chr1", 12, 17, "+", "b1"),
                ("chr1", 22, 27, "+", "b2"),
                ("chr2", 2, 6, "-", "b3"),
            ],
        )

    def tearDown(self):
        self.temp.cleanup()

    def build_table(self, name):
        output = self.root / name
        selection = self.root / f"{name}.selection.tsv"
        subprocess.run(
            [
                sys.executable,
                str(BUILD_TABLE),
                "--component-table",
                str(self.input_table),
                "--samples-file",
                str(self.samples),
                "--output",
                str(output),
                "--selection-log",
                str(selection),
                "--seed",
                "17",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        return output, selection

    def test_compact_table_columns_reference_priority_and_reproducibility(self):
        output1, _ = self.build_table("compact1.tsv")
        output2, _ = self.build_table("compact2.tsv")
        self.assertEqual(output1.read_bytes(), output2.read_bytes())

        with output1.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            rows = list(reader)
        self.assertEqual(
            reader.fieldnames,
            [
                "filtered_component_id",
                "total_genes",
                "species_count",
                "component_class",
                "representative_geneID",
                "Ref",
                "A",
                "B",
            ],
        )
        by_id = {row["filtered_component_id"]: row for row in rows}
        self.assertIn(by_id["c1"]["representative_geneID"], {"r1", "r2"})
        self.assertIn(
            by_id["c2"]["representative_geneID"],
            {"a2", "a3", "b2"},
        )
        self.assertEqual(by_id["c3"]["representative_geneID"], "r3")

    def test_w_gfa_uses_representatives_and_preserves_copy_visits(self):
        table, _ = self.build_table("compact.tsv")
        outdir = self.root / "W_gfa"
        subprocess.run(
            [
                sys.executable,
                str(BUILD_W),
                "--component-table",
                str(table),
                "--samples-file",
                str(self.samples),
                "--gff-dir",
                str(self.gff),
                "--outdir",
                str(outdir),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        with table.open(newline="") as handle:
            rows = {
                row["filtered_component_id"]: row
                for row in csv.DictReader(handle, delimiter="\t")
            }
        c1_rep = rows["c1"]["representative_geneID"]
        ref_lines = (outdir / "Ref.W.gfa").read_text().splitlines()
        self.assertEqual(len(ref_lines), 2)
        self.assertTrue(ref_lines[0].startswith("W\tRef\t0\tchr1\t*\t*\t"))
        self.assertIn(f">{c1_rep}<{c1_rep}", ref_lines[0])

        combined = (
            outdir / "allele_CNV_PAV.W.gfa"
        ).read_text().splitlines()
        self.assertEqual(len(combined), 5)
        self.assertTrue(all(line.startswith("W\t") for line in combined))

    def test_module_runner_publishes_required_outputs(self):
        outdir = self.root / "module5"
        mapping = self.root / "mapping.tsv"
        mapping.write_text("sample\toriginal_gene_id\toutput_gene_id\tdecision\n" + "".join(
            f"{sample}\t{gene}\t{gene}\tPASS\n"
            for sample, prefix in (("Ref", "r"), ("A", "a"), ("B", "b"))
            for gene in (f"{prefix}{i}" for i in range(1, 4))
        ))
        environment = dict(os.environ)
        environment["PYTHON"] = sys.executable
        result = subprocess.run(
            [
                "bash",
                str(RUNNER),
                "--component-table",
                str(self.input_table),
                "--samples-file",
                str(self.samples),
                "--gff-dir",
                str(self.gff),
                "--gene-id-map", str(mapping),
                "--output-dir",
                str(outdir),
                "--representative-seed",
                "17",
            ],
            check=False,
            capture_output=True,
            text=True,
            env=environment,
        )
        self.assertEqual(
            result.returncode,
            0,
            msg=f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
        )
        self.assertTrue(
            (outdir / "allele_CNV_PAV_component_table.txt").is_file()
        )
        self.assertTrue(
            (outdir / "W_gfa" / "allele_CNV_PAV.W.gfa").is_file()
        )
        self.assertTrue((outdir / "module5_metadata.tsv").is_file())


if __name__ == "__main__":
    unittest.main()
