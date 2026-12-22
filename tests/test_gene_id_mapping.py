#!/usr/bin/env python3
"""Cross-module tests for original-to-output noncoding gene IDs."""

from __future__ import annotations

import csv
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
CNV_DIR = ROOT / "src" / "pggt" / "workflow" / "modules" / "singleton_cnv"
ALLELE_DIR = ROOT / "src" / "pggt" / "workflow" / "modules" / "allele_cnv_pav"
PREPARE = CNV_DIR / "prepare_singleton_cnv_input.py"
V2 = CNV_DIR / "build_singleton_orthogroup_table_v2.py"
MAKE_W = ALLELE_DIR / "make_w_gfa_from_allele_table.py"


def load_v2():
    spec = importlib.util.spec_from_file_location("pggt_v2_mapping_test", V2)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class GeneIdMappingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.mapping = self.root / "13.gene_id_mapping.tsv"
        self.mapping.write_text(
            "sample\toriginal_gene_id\toutput_gene_id\tdecision\n"
            "A\tA_C01g00001\tA_C01ng00001\tNOCODING\n"
            "B\tB_C01g00001\tB_C01g00001\tPASS\n"
        )

    def tearDown(self):
        self.temp.cleanup()

    def test_module4_protein_and_structure_are_remapped(self):
        component = self.root / "component.tsv"
        component.write_text(
            "filtered_component_id\tcomponent_class\tA\tB\n"
            "c1\tsingleton\tA_C01ng00001\tNA\n"
        )
        protein = self.root / "protein.fa"
        protein.write_text(">A|A_C01g00001\nMAAA\n")
        out_genes = self.root / "genes.tsv"
        out_protein = self.root / "singleton.fa"
        out_missing = self.root / "missing.tsv"
        subprocess.run(
            [
                sys.executable,
                str(PREPARE),
                "--component-table", str(component),
                "--protein-fasta", str(protein),
                "--gene-id-map", str(self.mapping),
                "--out-genes", str(out_genes),
                "--out-protein", str(out_protein),
                "--out-missing-protein", str(out_missing),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        self.assertIn(">A|A_C01ng00001", out_protein.read_text())
        with out_genes.open(newline="") as handle:
            row = next(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(row["node_id"], "A|A_C01ng00001")
        self.assertEqual(row["protein_found"], "True")

        structure = self.root / "structure.tsv"
        structure.write_text(
            "sample\tgene_id\tnode_id\tchr\tstart\tend\tstrand\tprotein_length\n"
            "A\tA_C01g00001\tA|A_C01g00001\tchr1\t1\t12\t+\t4\n"
        )
        remapped = load_v2().read_structure(structure, self.mapping)
        self.assertIn("A|A_C01ng00001", remapped)
        self.assertEqual(
            remapped["A|A_C01ng00001"]["gene_id"], "A_C01ng00001"
        )

    def test_module5_uses_original_gff_ids_and_writes_output_ids(self):
        samples = self.root / "samples.txt"
        samples.write_text("A\nB\n")
        component = self.root / "compact.tsv"
        component.write_text(
            "filtered_component_id\ttotal_genes\tspecies_count\tcomponent_class\t"
            "representative_geneID\tA\tB\n"
            "c1\t2\t2\tone_to_one_allele\tA_C01ng00001\t"
            "A_C01ng00001\tB_C01g00001\n"
        )
        gff = self.root / "gff"
        gff.mkdir()
        (gff / "A.renamed.sorted.chr.gff3").write_text(
            "chr1\ttest\tgene\t1\t12\t.\t+\t.\tID=A_C01g00001\n"
        )
        (gff / "B.renamed.sorted.chr.gff3").write_text(
            "chr1\ttest\tgene\t2\t13\t.\t+\t.\tID=B_C01g00001\n"
        )
        outdir = self.root / "W_gfa"
        subprocess.run(
            [
                sys.executable,
                str(MAKE_W),
                "--component-table", str(component),
                "--samples-file", str(samples),
                "--gff-dir", str(gff),
                "--gene-id-map", str(self.mapping),
                "--outdir", str(outdir),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        self.assertIn(">A_C01ng00001", (outdir / "A.W.gfa").read_text())
        self.assertEqual(
            (outdir / "missing_or_extra_genes.tsv").read_text(),
            "sample\tgene_id\treason\n",
        )


if __name__ == "__main__":
    unittest.main()
