#!/usr/bin/env python3
"""Regression tests for PGGT scoring without component filtering."""

from __future__ import annotations

import csv
import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock


SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "src"
    / "pggt"
    / "workflow"
    / "modules"
    / "singleton_score"
    / "singleton_score_pipeline.py"
)
SPEC = importlib.util.spec_from_file_location("pggt_singleton_score", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class SingletonScoreNocodingTests(unittest.TestCase):
    def test_end_to_end_scores_all_genes_and_marks_noncoding(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta_dir = root / "fasta"
            gff_dir = root / "gff"
            expression_dir = root / "expression"
            output_dir = root / "output"
            for path in (fasta_dir, gff_dir, expression_dir):
                path.mkdir()

            sequence = "ATGAAATAA" + "A" * 291
            for sample in ("A", "B"):
                fasta = fasta_dir / f"{sample}.fa"
                fasta.write_text(f">chr1\n{sequence}\n")
                (fasta_dir / f"{sample}.fa.fai").write_text(
                    "chr1\t300\t6\t300\t301\n"
                )
            (gff_dir / "A.gff3").write_text(
                "chr1\ttest\tgene\t1\t200\t.\t+\t.\tID=A_C01g00001\n"
                "chr1\ttest\tmRNA\t1\t200\t.\t+\t.\tID=A_C01g00001.t1;Parent=A_C01g00001\n"
                "chr1\ttest\texon\t1\t200\t.\t+\t.\tParent=A_C01g00001.t1\n"
                "chr1\ttest\tCDS\t1\t9\t.\t+\t0\tParent=A_C01g00001.t1\n"
                "chr1\ttest\tgene\t11\t20\t.\t+\t.\tID=A_C01g00002;gene_biotype=lncRNA\n"
                "chr1\ttest\tlnc_RNA\t11\t20\t.\t+\t.\tID=A_C01g00002.t1;Parent=A_C01g00002\n"
                "chr1\ttest\texon\t11\t20\t.\t+\t.\tParent=A_C01g00002.t1\n"
            )
            (gff_dir / "B.gff3").write_text(
                "chr1\ttest\tgene\t1\t200\t.\t+\t.\tID=B_C01g00001\n"
                "chr1\ttest\tmRNA\t1\t200\t.\t+\t.\tID=B_C01g00001.t1;Parent=B_C01g00001\n"
                "chr1\ttest\texon\t1\t200\t.\t+\t.\tParent=B_C01g00001.t1\n"
                "chr1\ttest\tCDS\t1\t9\t.\t+\t0\tParent=B_C01g00001.t1\n"
            )
            (expression_dir / "A.FPKM.tsv").write_text(
                "Gene_ID\tleaf_FPKM\nA_C01g00001\t1\nA_C01g00002\t0\n"
            )
            (expression_dir / "B.FPKM.tsv").write_text(
                "Gene_ID\tleaf_FPKM\nB_C01g00001\t1\n"
            )
            component = root / "components.tsv"
            component.write_text(
                "filtered_component_id\tcomponent_class\tA\tB\n"
                "c1\tone_to_one_allele\tA_C01g00001\tB_C01g00001\n"
                "c2\tsingleton\tA_C01g00002\tNA\n"
            )
            hmm = root / "Pfam-A.hmm"
            hmm.write_text("fake hmm\n")
            protein_hash = MODULE.hashlib.sha256("MK".encode("ascii")).hexdigest()
            fingerprint = MODULE.pfam_hmm_fingerprint(hmm)
            previous = root / "07.pfam_scores.tsv"
            previous.write_text(
                "protein_id\tsequence_sha256\thmm_fingerprint\tstatus\tbest_hit\tdomains\n"
                f"Old|g1\t{protein_hash}\t{fingerprint}\tPASS\t"
                "PF00001;iE=1e-20;coverage=0.800\tPF00001\n"
            )
            environment = dict(os.environ)
            environment["PGGT_CACHE_DIR"] = str(root / "cache")
            subprocess_result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-table", str(component),
                    "--expression-dir", str(expression_dir),
                    "--fasta-dir", str(fasta_dir),
                    "--gff-dir", str(gff_dir),
                    "--pfam-hmm", str(hmm),
                    "--previous-pfam-results", str(previous),
                    "--output-dir", str(output_dir),
                    "--threads", "2",
                    "--parallel-jobs", "2",
                ],
                check=False,
                capture_output=True,
                text=True,
                env=environment,
            )
            self.assertEqual(
                subprocess_result.returncode,
                0,
                msg=subprocess_result.stderr,
            )
            with (output_dir / "score_tmp_file" / "08.singleton_score.tsv").open(
                newline=""
            ) as handle:
                scores = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(scores), 3)
            lnc = next(row for row in scores if row["gene_id"] == "A_C01g00002")
            self.assertEqual(lnc["decision"], "NOCODING")
            self.assertEqual(lnc["output_gene_id"], "A_C01ng00002")
            scored_table = (
                output_dir / "11.scored_gene_component_table.txt"
            ).read_text()
            self.assertIn("A_C01ng00002", scored_table)
            self.assertIn("A_C01g00001", scored_table)

            no_expression_output = root / "no_expression"
            skipped = subprocess.run(
                ["bash", str(SCRIPT.with_name("run_singleton_score_v2.sh")),
                 "-i", str(component), "-f", str(fasta_dir), "-g", str(gff_dir),
                 "-p", str(hmm), "-o", str(no_expression_output),
                 "--previous-pfam-results", str(previous), "-t", "2", "-j", "2"],
                capture_output=True, text=True,
                env=dict(environment, PYTHON=sys.executable),
            )
            self.assertEqual(skipped.returncode, 0, skipped.stderr)
            with (no_expression_output / "score_tmp_file/08.singleton_score.tsv").open() as handle:
                without = list(csv.DictReader(handle, delimiter="\t"))
            for record in without:
                self.assertEqual(record["expression_status"], "SKIPPED_NO_INPUT")
                self.assertEqual(record["max_FPKM"], "NA")
                self.assertEqual(record["expression_score"], "0.00")
                self.assertAlmostEqual(float(record["total_score"]),
                    sum(float(record[key]) for key in ("CDS_score", "exon_score", "Pfam_score")))
            coding = next(row for row in without if row["gene_id"] == "A_C01g00001")
            self.assertEqual(coding["decision"], "PASS")
            self.assertEqual(lnc["expression_status"], "OBSERVED")
            self.assertIn("expression_enabled=false", (no_expression_output / "score_tmp_file/09.summary.txt").read_text())

    def test_pfam_chunks_are_balanced_by_amino_acid_count(self):
        chunks = MODULE.balance_fasta_records(
            [("p1", "A" * 100), ("p2", "A" * 90),
             ("p3", "A" * 10), ("p4", "A" * 10)],
            2,
        )
        loads = sorted(sum(len(sequence) for _, sequence in chunk) for chunk in chunks)
        self.assertEqual(loads, [100, 110])

    def test_pfam_cache_reuses_identical_protein_sequences(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hmm = root / "Pfam-A.hmm"
            hmm.write_text("fake hmm\n")
            work1 = root / "work1"
            work2 = root / "work2"
            work1.mkdir()
            work2.mkdir()
            calls = []

            def fake_hmmscan(_hmm, query_fasta, domtblout, log_path, *_args):
                calls.append(query_fasta)
                with domtblout.open("w") as handle:
                    for query, _sequence in MODULE.fasta_records(query_fasta):
                        fields = [
                            "PF00001", "-", "100", query, "-", "4",
                            "1e-20", "50", "0", "1", "1", "1e-20",
                            "1e-20", "50", "0", "1", "80", "1", "4",
                            "1", "4", "0.99",
                        ]
                        handle.write(" ".join(fields) + "\n")
                log_path.write_text("fake scan\n")

            environment = {"PGGT_CACHE_DIR": str(root / "cache")}
            with mock.patch.dict(os.environ, environment), \
                 mock.patch.object(MODULE, "prepare_hmm", side_effect=lambda path, _tmp: path), \
                 mock.patch.object(MODULE, "run_hmmscan", side_effect=fake_hmmscan):
                hits1, hashes1, stats1 = MODULE.scan_pfam_with_cache(
                    {"A|g1": "MAAA", "B|g2": "MAAA"}, hmm, work1, 2, 2
                )
                hits2, hashes2, stats2 = MODULE.scan_pfam_with_cache(
                    {"C|g3": "MAAA"}, hmm, work2, 2, 2
                )

            self.assertEqual(len(calls), 1)
            self.assertEqual(stats1["pfam_cache_misses"], 1)
            self.assertEqual(stats2["pfam_cache_hits"], 1)
            self.assertEqual(hashes1["A|g1"], hashes2["C|g3"])
            self.assertEqual(hits1["A|g1"], hits1["B|g2"])
            self.assertEqual(hits1["A|g1"], hits2["C|g3"])

    def test_only_low_scoring_genes_are_written_with_module_scores(self):
        rows = [
            {
                "sample": "A",
                "gene_id": "A_C01g00001",
                "output_gene_id": "A_C01ng00001",
                "CDS_score": "-0.50",
                "exon_score": "0.20",
                "Pfam_score": "0.50",
                "expression_score": "0.10",
                "total_score": "0.30",
                "decision": "NOCODING",
            },
            {
                "sample": "A",
                "gene_id": "gene_pass",
                "output_gene_id": "gene_pass",
                "CDS_score": "0.20",
                "exon_score": "0.50",
                "Pfam_score": "0.50",
                "expression_score": "1.00",
                "total_score": "2.20",
                "decision": "PASS",
            },
        ]

        self.assertEqual(
            MODULE.build_nocoding_rows(rows),
            [{
                "sample": "A",
                "original_gene_id": "A_C01g00001",
                "output_gene_id": "A_C01ng00001",
                "module_scores": (
                    "CDS=-0.50;exon=0.20;Pfam=0.50;"
                    "expression=0.10;expression_status=UNKNOWN;total=0.30"
                ),
            }],
        )

    def test_scored_component_table_marks_noncoding_ids(self):
        fieldnames = ["filtered_component_id", "component_class", "A", "B"]
        rows = [
            {
                "filtered_component_id": "c1",
                "component_class": "singleton",
                "A": "A_C01g00001",
                "B": "NA",
            },
            {
                "filtered_component_id": "c2",
                "component_class": "one_to_one_partial",
                "A": "A_C01g00002",
                "B": "NA",
            },
        ]
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "11.scored_gene_component_table.txt"
            MODULE.write_component_table(
                output,
                fieldnames,
                rows,
                ["A", "B"],
                {
                    "A|A_C01g00001": "A_C01ng00001",
                    "A|A_C01g00002": "A_C01g00002",
                },
            )
            with output.open(encoding="utf-8", newline="") as handle:
                observed = list(csv.DictReader(handle, delimiter="\t"))

        self.assertEqual(observed[0]["A"], "A_C01ng00001")
        self.assertEqual(observed[1]["A"], "A_C01g00002")
        self.assertEqual(len(observed), 2)

    def test_best_pfam_hit_uses_smallest_i_evalue(self):
        hits = [
            ("weak", 1e-6, 0.90),
            ("best_low_cov", 1e-30, 0.50),
            ("best_high_cov", 1e-30, 0.95),
        ]
        self.assertEqual(
            MODULE.best_pfam_hit(hits),
            ("best_high_cov", 1e-30, 0.95),
        )

    def test_every_component_class_is_scored(self):
        rows = [
            {
                "filtered_component_id": "c1",
                "component_class": "one_to_one_allele",
                "A": "A_C01g00001",
                "B": "B_C01g00001",
            },
            {
                "filtered_component_id": "c2",
                "component_class": "one_to_many_supported",
                "A": "A_C01g00002,A_C01g00003",
                "B": "NA",
            },
        ]
        targets, wanted = MODULE.collect_score_targets(rows, ["A", "B"])
        self.assertEqual(len(targets), 4)
        self.assertEqual(wanted["A"], {
            "A_C01g00001", "A_C01g00002", "A_C01g00003"
        })
        self.assertEqual(wanted["B"], {"B_C01g00001"})

    def test_component_specific_score_thresholds(self):
        boundaries = {
            "singleton": (0.99, 1.00),
            "one_to_one_partial": (0.89, 0.90),
            "one_to_one_allele": (0.79, 0.80),
            "one_to_many_supported": (0.79, 0.80),
        }
        for component_class, (below, passing) in boundaries.items():
            with self.subTest(component_class=component_class):
                failed = MODULE.classify_gene(
                    component_class, below, True, "NO_DOMAIN", 200
                )
                passed = MODULE.classify_gene(
                    component_class, passing, True, "NO_DOMAIN", 200
                )
                self.assertEqual(failed[0], "NOCODING")
                self.assertEqual(
                    failed[3], "SCORE_BELOW_COMPONENT_THRESHOLD"
                )
                self.assertEqual(passed[0], "PASS")
                self.assertEqual(
                    passed[3], "SCORE_MEETS_COMPONENT_THRESHOLD"
                )

    def test_strong_coding_rescue_requires_exon_length_over_200(self):
        at_boundary = MODULE.classify_gene(
            "singleton", 0.70, True, "PASS", 200
        )
        rescued = MODULE.classify_gene(
            "singleton", 0.70, True, "PASS", 201
        )
        incomplete = MODULE.classify_gene(
            "singleton", 0.70, False, "PASS", 201
        )
        no_domain = MODULE.classify_gene(
            "singleton", 0.70, True, "NO_DOMAIN", 201
        )

        self.assertEqual(at_boundary[0], "NOCODING")
        self.assertFalse(at_boundary[2])
        self.assertEqual(rescued[0], "PASS")
        self.assertTrue(rescued[2])
        self.assertEqual(rescued[3], "STRONG_CODING_EVIDENCE")
        self.assertEqual(incomplete[0], "NOCODING")
        self.assertEqual(no_domain[0], "NOCODING")

    def test_unknown_component_class_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "unsupported component_class"):
            MODULE.classify_gene("unknown", 2.0, True, "PASS", 1000)

    def test_previous_pfam_table_reuses_matching_sequence_hash(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hmm = root / "Pfam-A.hmm"
            hmm.write_text("fake hmm\n")
            sequence = "MAAA"
            sequence_hash = MODULE.hashlib.sha256(sequence.encode("ascii")).hexdigest()
            fingerprint = MODULE.pfam_hmm_fingerprint(hmm)
            previous = root / "07.pfam_scores.tsv"
            previous.write_text(
                "protein_id\tsequence_sha256\thmm_fingerprint\tstatus\tbest_hit\tdomains\n"
                f"Old|g1\t{sequence_hash}\t{fingerprint}\tPASS\t"
                "PF00001;iE=1e-20;coverage=0.800\tPF00001\n"
            )
            work = root / "work"
            work.mkdir()
            with mock.patch.dict(os.environ, {"PGGT_CACHE_DIR": str(root / "cache")}), \
                 mock.patch.object(MODULE, "run_hmmscan") as hmmscan:
                hits, _hashes, stats = MODULE.scan_pfam_with_cache(
                    {"New|g2": sequence}, hmm, work, 2, 1, previous
                )
            hmmscan.assert_not_called()
            self.assertEqual(stats["pfam_previous_hits"], 1)
            self.assertEqual(hits["New|g2"][0][0], "PF00001")

    def test_legacy_multidomain_best_hit_is_not_reused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hmm = root / "Pfam-A.hmm"
            hmm.write_text("fake hmm\n")
            sequence_hash = "a" * 64
            previous = root / "07.pfam_scores.tsv"
            previous.write_text(
                "protein_id\tsequence_sha256\tstatus\tbest_hit\tdomains\n"
                f"Old|g1\t{sequence_hash}\tPASS\t"
                "PF00002;iE=1e-2;coverage=0.800\tPF00001,PF00002\n"
            )
            (root / "06.pfam.hmmscan.log").write_text(
                f"hmm_fingerprint: {MODULE.pfam_hmm_fingerprint(hmm)}\n"
            )
            hits, table, skipped = MODULE.load_previous_pfam_hits(
                previous, MODULE.pfam_hmm_fingerprint(hmm)
            )
            self.assertEqual(table, previous.resolve())
            self.assertNotIn(sequence_hash, hits)
            self.assertEqual(skipped, 1)


if __name__ == "__main__":
    unittest.main()
