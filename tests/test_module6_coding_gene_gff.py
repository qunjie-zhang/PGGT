#!/usr/bin/env python3
"""Tests for per-sample PASS-gene GFF generation."""

from __future__ import annotations

import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "src"
    / "pggt"
    / "workflow"
    / "modules"
    / "coding_gene_gff"
    / "extract_coding_gene_gff.py"
)
SPEC = importlib.util.spec_from_file_location("pggt_coding_gene_gff", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class CodingGeneGffTests(unittest.TestCase):
    def test_extracts_complete_pass_gene_models_in_source_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gff = root / "A.gff3"
            output = root / "A.protein_coding.gff3"
            gff.write_text(
                "##gff-version 3\n"
                "chr1\ttest\tgene\t1\t300\t.\t+\t.\tID=A_C01g00001\n"
                "chr1\ttest\tmRNA\t1\t300\t.\t+\t.\t"
                "ID=A_C01g00001.t1;Parent=A_C01g00001\n"
                "chr1\ttest\texon\t1\t300\t.\t+\t.\t"
                "ID=A_C01g00001.t1.exon1;Parent=A_C01g00001.t1\n"
                "chr1\ttest\tCDS\t1\t300\t.\t+\t0\t"
                "ID=A_C01g00001.t1.CDS1;Parent=A_C01g00001.t1\n"
                "chr1\ttest\tgene\t500\t800\t.\t+\t.\tID=A_C01g00002\n"
                "chr1\ttest\tmRNA\t500\t800\t.\t+\t.\t"
                "ID=A_C01g00002.t1;Parent=A_C01g00002\n"
                "chr1\ttest\texon\t500\t800\t.\t+\t.\t"
                "ID=A_C01g00002.t1.exon1;Parent=A_C01g00002.t1\n",
                encoding="utf-8",
            )

            result = MODULE.extract_sample_gff(
                "A", {"A_C01g00001"}, gff, output
            )
            observed = output.read_text(encoding="utf-8")

            self.assertTrue(observed.startswith("##gff-version 3\n"))
            self.assertIn("ID=A_C01g00001\n", observed)
            self.assertIn("ID=A_C01g00001.t1;Parent=A_C01g00001", observed)
            self.assertIn("ID=A_C01g00001.t1.exon1", observed)
            self.assertIn("ID=A_C01g00001.t1.CDS1", observed)
            self.assertNotIn("A_C01g00002", observed)
            self.assertEqual(result["output_gene_count"], 1)
            self.assertEqual(result["output_feature_rows"], 4)
            self.assertEqual(result["id_policy"], "original_ids_preserved")
            self.assertEqual(result["order_policy"], "source_gff_order_preserved")

    def test_pass_selection_uses_mapping_decision_not_ng_pattern(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            samples = root / "samples.txt"
            mapping = root / "mapping.tsv"
            samples.write_text("A\n", encoding="utf-8")
            mapping.write_text(
                "sample\toriginal_gene_id\toutput_gene_id\tdecision\n"
                "A\tA_C01g00001\tA_C01g00001\tPASS\n"
                "A\tA_C01g00002\tA_C01ng00002\tNOCODING\n",
                encoding="utf-8",
            )
            selected = MODULE.read_pass_genes(
                mapping, MODULE.read_samples(samples)
            )
            self.assertEqual(selected, {"A": {"A_C01g00001"}})

    def test_missing_selected_gene_is_rejected_without_publishing_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gff = root / "A.gff3"
            output = root / "A.protein_coding.gff3"
            gff.write_text(
                "##gff-version 3\n"
                "chr1\ttest\tgene\t1\t9\t.\t+\t.\tID=A_C01g00001\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "selected genes absent"):
                MODULE.extract_sample_gff(
                    "A", {"A_C01g99999"}, gff, output
                )
            self.assertFalse(output.exists())

    def test_summary_is_machine_readable(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "summary.tsv"
            row = {
                "sample": "A",
                "source_gff": "/input/A.gff3",
                "output_gff": "/output/A.protein_coding.gff3",
                "selected_gene_count": 1,
                "output_gene_count": 1,
                "output_feature_rows": 4,
                "source_feature_rows": 7,
                "embedded_fasta_omitted": "False",
                "id_policy": "original_ids_preserved",
                "order_policy": "source_gff_order_preserved",
            }
            MODULE.write_summary(path, [row])
            with path.open(encoding="utf-8", newline="") as handle:
                observed = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(observed[0]["sample"], "A")
            self.assertEqual(observed[0]["output_gene_count"], "1")


if __name__ == "__main__":
    unittest.main()
