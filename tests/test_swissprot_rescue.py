#!/usr/bin/env python3
"""Tests for PGGT 2.6.0 curated Swiss-Prot rescue."""

from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock


ROOT = Path(__file__).resolve().parents[1]
MODULE_DIR = ROOT / "src/pggt/workflow/modules/singleton_score"
sys.path.insert(0, str(MODULE_DIR))

SPEC = importlib.util.spec_from_file_location(
    "pggt_swissprot_rescue", MODULE_DIR / "swissprot_rescue.py"
)
SWISSPROT = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(SWISSPROT)


def complete_cds(amino_acids: int, codon: str = "GCC") -> str:
    return "ATG" + codon * (amino_acids - 1) + "TAA"


def score_row(node_id: str, decision: str = "NOCODING") -> dict[str, object]:
    sample, gene_id = node_id.split("|", 1)
    return {
        "sample": sample,
        "gene_id": gene_id,
        "node_id": node_id,
        "decision": decision,
        "cds_complete": "True",
        "pu_status": "UNCERTAIN" if decision == "NOCODING" else "PU_POSITIVE_LIKE",
        "strong_coding_rescue": "False",
        "decision_reason": "PU_SCORE_BELOW_THRESHOLD",
    }


class SwissProtRescueTests(unittest.TestCase):
    def test_frozen_rules_apply_length_thresholds_and_reject_te_titles(self):
        self.assertTrue(
            SWISSPROT.strong_swissprot_hit(
                40.0, 70, 99, 1e-5, "Reviewed small protein"
            )
        )
        self.assertFalse(
            SWISSPROT.strong_swissprot_hit(
                39.9, 70, 99, 1e-5, "Reviewed small protein"
            )
        )
        self.assertTrue(
            SWISSPROT.strong_swissprot_hit(
                30.0, 50, 100, 1e-10, "Reviewed enzyme"
            )
        )
        self.assertFalse(
            SWISSPROT.strong_swissprot_hit(
                99.0, 100, 100, 1e-50, "Retrotransposon gag-pol protein"
            )
        )

    def test_rescue_updates_only_uncertain_structurally_complete_genes(self):
        rows = [
            score_row("A|short"),
            score_row("B|long"),
            score_row("C|already_pass", "PASS"),
        ]
        cds_sequences = {
            "A|short": complete_cds(90),
            "B|long": complete_cds(210),
            "C|already_pass": complete_cds(90),
        }
        proteins = {
            "A|short": "M" + "A" * 89,
            "B|long": "M" + "A" * 209,
            "C|already_pass": "M" + "A" * 89,
        }

        def fake_diamond(command, check):
            self.assertTrue(check)
            self.assertEqual(float(command[command.index("--evalue") + 1]), 0.01)
            self.assertEqual(float(command[command.index("--query-cover") + 1]), 30.0)
            output = Path(command[command.index("--out") + 1])
            query = Path(command[command.index("--query") + 1])
            query_lines = query.read_text().splitlines()
            queries = {
                query_lines[index][1:]: query_lines[index + 1]
                for index in range(0, len(query_lines), 2)
            }
            short_id = next(key for key, value in queries.items() if len(value) == 90)
            long_id = next(key for key, value in queries.items() if len(value) == 210)
            output.write_text(
                f"{short_id}\tsp|SHORT\t45\t90\t90\t95\t1e-20\t200\tReviewed short protein\n"
                f"{long_id}\tsp|LONG\t35\t180\t210\t220\t1e-30\t300\tReviewed enzyme\n"
            )

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            database = root / "uniprot_sprot.dmnd"
            database.write_text("test database")
            with mock.patch.object(
                SWISSPROT.subprocess, "run", side_effect=fake_diamond
            ):
                report = SWISSPROT.rescue_with_swissprot(
                    rows,
                    cds_sequences,
                    proteins,
                    database,
                    root / "out",
                    threads=2,
                    short_evalue=0.01,
                    long_qcov=0.30,
                )
            self.assertTrue((root / "out/14.swissprot_rescue.tsv").is_file())
            self.assertTrue((root / "out/15.swissprot_report.json").is_file())

        self.assertEqual(report["rescued_gene_count"], 2)
        self.assertEqual(rows[0]["pu_status"], "HOMOLOGY_RESCUE_SHORT")
        self.assertEqual(rows[1]["pu_status"], "HOMOLOGY_RESCUE_LONG")
        self.assertEqual(rows[2]["pu_status"], "PU_POSITIVE_LIKE")
        self.assertEqual(rows[2]["swissprot_status"], "SKIPPED_ALREADY_PASS")


if __name__ == "__main__":
    unittest.main()
