"""Tests for standalone gene-to-GFA-W-path search."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "src/pggt/workflow/modules/component_sv/gene_search.py"


class GeneSearchTests(unittest.TestCase):
    def test_cli_reports_each_overlapping_segment_and_missing_id(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gff_dir = root / "gff"
            gff_dir.mkdir()
            (gff_dir / "A.all_genes.gff3").write_text(
                "chr1\ttest\tgene\t51\t150\t.\t+\t.\tID=A_gene1\n"
                "chr1\ttest\tgene\t300\t350\t.\t-\t.\tID=A_gene2\n",
                encoding="utf-8",
            )
            gfa = root / "graph.gfa"
            gfa.write_text(
                "S\t1\t" + "A" * 100 + "\n"
                "S\t2\t" + "C" * 100 + "\n"
                "W\tA\t0\tchr1\t0\t200\t>1>2\n",
                encoding="ascii",
            )
            ids = root / "genes.txt"
            ids.write_text("A_gene1\nNOT_IN_ANNOTATION\n", encoding="utf-8")
            output = root / "gene_positions.tsv"
            result = subprocess.run(
                [
                    sys.executable, str(SCRIPT), "--gene-list", str(ids),
                    "--gff-dir", str(gff_dir), "--gfa", str(gfa),
                    "--output", str(output),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            with output.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))

        mapped = [row for row in rows if row["gene_id"] == "A_gene1"]
        self.assertEqual([row["graph_segment"] for row in mapped], ["1", "2"])
        self.assertEqual([row["overlap_start"] for row in mapped], ["51", "101"])
        self.assertEqual([row["overlap_end"] for row in mapped], ["100", "150"])
        self.assertEqual([row["graph_haplotype"] for row in mapped], ["0", "0"])
        missing = next(row for row in rows if row["gene_id"] == "NOT_IN_ANNOTATION")
        self.assertEqual(missing["status"], "GENE_ID_NOT_FOUND_IN_GFF")

    def test_known_gene_without_path_overlap_gets_a_status_row(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gff_dir = root / "gff"
            gff_dir.mkdir()
            (gff_dir / "A.all_genes.gff3").write_text(
                "chr2\ttest\tgene\t1\t50\t.\t+\t.\tID=A_gene\n",
                encoding="utf-8",
            )
            gfa = root / "graph.gfa"
            gfa.write_text("S\t1\t" + "A" * 50 + "\nW\tA\t0\tchr1\t0\t50\t>1\n")
            ids = root / "genes.txt"
            ids.write_text("A_gene\n")
            output = root / "out.tsv"
            result = subprocess.run(
                [sys.executable, str(SCRIPT), "--gene-list", str(ids),
                 "--gff-dir", str(gff_dir), "--gfa", str(gfa), "--output", str(output)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            with output.open(encoding="utf-8", newline="") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(row["status"], "NO_OVERLAPPING_GFA_W_SEGMENT")


if __name__ == "__main__":
    unittest.main()
