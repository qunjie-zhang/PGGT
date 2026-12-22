#!/usr/bin/env python3
"""Regression tests for PGGT 2.6.0 k-mer Bagging-PU scoring."""

from __future__ import annotations

import importlib.util
import hashlib
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock


ROOT = Path(__file__).resolve().parents[1]
MODULE_DIR = (
    ROOT / "src/pggt/workflow/modules/singleton_score"
)
sys.path.insert(0, str(MODULE_DIR))

ML_SPEC = importlib.util.spec_from_file_location(
    "pggt_ml_coding", MODULE_DIR / "ml_coding.py"
)
ML = importlib.util.module_from_spec(ML_SPEC)
assert ML_SPEC.loader is not None
ML_SPEC.loader.exec_module(ML)

PIPELINE_SPEC = importlib.util.spec_from_file_location(
    "pggt_score_pipeline", MODULE_DIR / "singleton_score_pipeline.py"
)
PIPELINE = importlib.util.module_from_spec(PIPELINE_SPEC)
assert PIPELINE_SPEC.loader is not None
PIPELINE_SPEC.loader.exec_module(PIPELINE)


def complete_cds(codon: str = "GCC") -> str:
    return "ATG" + codon * 28 + "TAA"


def score_row(
    sample: str,
    gene_id: str,
    component: str,
    pfam: str,
    legacy_decision: str = "NOCODING",
) -> dict[str, object]:
    return {
        "sample": sample,
        "gene_id": gene_id,
        "node_id": f"{sample}|{gene_id}",
        "filtered_component_id": component,
        "cds_complete": "True",
        "pfam_status": pfam,
        "decision": legacy_decision,
    }


class MlCodingTests(unittest.TestCase):
    def test_cds_phase_consistency_uses_biological_order(self):
        plus = [
            {"start": 1, "end": 4, "phase": "0"},
            {"start": 10, "end": 20, "phase": "2"},
        ]
        minus = [
            {"start": 1, "end": 11, "phase": "2"},
            {"start": 17, "end": 20, "phase": "0"},
        ]
        self.assertTrue(PIPELINE.cds_phase_consistent(plus, "+"))
        self.assertTrue(PIPELINE.cds_phase_consistent(minus, "-"))
        plus[1]["phase"] = "0"
        self.assertFalse(PIPELINE.cds_phase_consistent(plus, "+"))

    def test_non_maize_gene_ids_receive_portable_noncoding_suffix(self):
        self.assertEqual(
            PIPELINE.mark_noncoding_gene_id("AT1G01010"),
            "AT1G01010.ng",
        )
        self.assertEqual(
            PIPELINE.mark_noncoding_gene_id("B73_C01g00001"),
            "B73_C01ng00001",
        )

    def test_default_pipeline_mode_is_legacy_one(self):
        arguments = [
            "score", "--component-table", "components.tsv",
            "--fasta-dir", "fasta", "--gff-dir", "gff",
            "--pfam-hmm", "Pfam-A.hmm", "--output-dir", "output",
        ]
        with mock.patch.object(sys, "argv", arguments):
            parsed = PIPELINE.parse_args()
        self.assertEqual(parsed.scoring_mode, 1)
        self.assertEqual(parsed.ml_threshold, 0.18)
        self.assertEqual(parsed.swissprot_rescue, "auto")
        self.assertIsNone(parsed.swissprot_db)

    def test_positive_seed_ignores_legacy_decision_and_accepts_short_protein(self):
        sequence = complete_cds()
        self.assertLess((len(sequence) - 3) // 3, 200)
        record = score_row("A", "A_g1", "c1", "PASS", "NOCODING")
        self.assertTrue(
            ML.independent_positive_seed(record, sequence, 90, 10)
        )
        record["decision"] = "PASS"
        self.assertTrue(
            ML.independent_positive_seed(record, sequence, 90, 10)
        )

    def test_same_component_transfer_requires_other_sample_and_kmer_match(self):
        anchor = {
            "node_id": "A|g1", "sample": "A", "component_id": "c1",
            "hexamers": {"ATGGCC": 1.0}, "length": 90,
            "structurally_complete": True,
        }
        candidate = {
            "node_id": "B|g2", "sample": "B", "component_id": "c1",
            "hexamers": {"ATGGCC": 1.0}, "length": 90,
            "structurally_complete": True,
        }
        rescued = ML._component_transfer(
            [anchor, candidate], {"A|g1"}, 0.95
        )
        self.assertEqual(rescued, {"B|g2"})

    def test_bagging_pu_writes_compatible_scores_and_model_audit(self):
        rows = [
            score_row("A", "A_g1", "c1", "PASS"),
            score_row("B", "B_g1", "c2", "PASS"),
            score_row("C", "C_g1", "c3", "PASS"),
            score_row("D", "D_g1", "c4", "NO_DOMAIN"),
            score_row("E", "E_g1", "c5", "NO_DOMAIN"),
            score_row("F", "F_g1", "c6", "NO_DOMAIN"),
        ]
        sequences = {
            "A|A_g1": complete_cds("GCC"),
            "B|B_g1": complete_cds("GCG"),
            "C|C_g1": complete_cds("GCT"),
            "D|D_g1": complete_cds("AAA"),
            "E|E_g1": complete_cds("TTT"),
            "F|F_g1": complete_cds("CCC"),
        }
        with tempfile.TemporaryDirectory() as tmp:
            report = ML.score_with_bagging_pu(
                rows,
                sequences,
                Path(tmp),
                estimators=2,
                random_seed=7,
            )
            self.assertTrue(Path(tmp, "10.ml_model.json").is_file())
            self.assertTrue(Path(tmp, "11.ml_feature_scores.tsv").is_file())
        self.assertEqual(report["positive_seed_count"], 3)
        self.assertTrue(all(row["scoring_mode"] == "2" for row in rows))
        self.assertTrue(all("pu_score" in row for row in rows))
        self.assertTrue(all("decision" in row for row in rows))

    def test_profile_excludes_held_out_positive_seeds(self):
        train = next(f"c{i}" for i in range(100) if ML.component_split(f"c{i}") == "TRAIN")
        held = next(f"c{i}" for i in range(100) if ML.component_split(f"c{i}") == "TEST")
        rows = [score_row("A", "g1", train, "PASS"),
                score_row("B", "g2", train, "NO_DOMAIN"),
                score_row("C", "g3", held, "PASS")]
        seqs = {"A|g1": complete_cds("GCC"), "B|g2": complete_cds("AAA"),
                "C|g3": complete_cds("TTT")}
        with tempfile.TemporaryDirectory() as tmp:
            model = ML.score_with_bagging_pu(rows, seqs, Path(tmp), estimators=1)
        self.assertEqual(model["coding_profile_scope"], "TRAIN")
        self.assertEqual(model["coding_profile"], ML.normalized_counts(seqs["A|g1"], 6)[0])

    def test_wrapper_rejects_invalid_mode(self):
        result = subprocess.run(
            [
                "bash", str(MODULE_DIR / "run_singleton_score_v2.sh"),
                "-i", "x", "-f", "x", "-g", "x", "-p", "x",
                "-o", "x", "-m", "3",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("scoring mode must be 1 or 2", result.stderr)

    def test_mode_two_pipeline_preserves_module_three_contract(self):
        codon_to_aa = {
            "GCC": "A", "GCG": "A", "GCT": "A",
            "AAA": "K", "TTT": "F", "CCC": "P",
        }
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta_dir = root / "fasta"
            gff_dir = root / "gff"
            output_dir = root / "output"
            fasta_dir.mkdir()
            gff_dir.mkdir()
            samples = ("A", "B", "C", "D", "E", "F")
            codons = ("GCC", "GCG", "GCT", "AAA", "TTT", "CCC")
            component_lines = [
                "filtered_component_id\tcomponent_class\t"
                + "\t".join(samples)
            ]
            previous_rows = []
            hmm = root / "Pfam-A.hmm"
            hmm.write_text("fake hmm\n")
            fingerprint = PIPELINE.pfam_hmm_fingerprint(hmm)
            for index, (sample, codon) in enumerate(zip(samples, codons), 1):
                gene_id = f"{sample}_C01g00001"
                sequence = complete_cds(codon)
                fasta = fasta_dir / f"{sample}.fa"
                fasta.write_text(f">chr1\n{sequence}\n")
                (fasta_dir / f"{sample}.fa.fai").write_text(
                    f"chr1\t{len(sequence)}\t6\t{len(sequence)}\t{len(sequence) + 1}\n"
                )
                (gff_dir / f"{sample}.gff3").write_text(
                    f"chr1\ttest\tgene\t1\t90\t.\t+\t.\tID={gene_id}\n"
                    f"chr1\ttest\tmRNA\t1\t90\t.\t+\t.\tID={gene_id}.t1;Parent={gene_id}\n"
                    f"chr1\ttest\texon\t1\t90\t.\t+\t.\tParent={gene_id}.t1\n"
                    f"chr1\ttest\tCDS\t1\t90\t.\t+\t0\tParent={gene_id}.t1\n"
                )
                cells = [gene_id if value == sample else "NA" for value in samples]
                component_lines.append(
                    f"c{index}\tsingleton\t" + "\t".join(cells)
                )
                protein = "M" + codon_to_aa[codon] * 28
                protein_hash = hashlib.sha256(protein.encode("ascii")).hexdigest()
                status = "PASS" if index <= 3 else "NO_DOMAIN"
                best = "PF00001;iE=1e-20;coverage=0.8" if status == "PASS" else "NA"
                domains = "PF00001" if status == "PASS" else "NA"
                previous_rows.append(
                    f"old|p{index}\t{protein_hash}\t{fingerprint}\t{status}\t{best}\t{domains}"
                )
            component = root / "components.tsv"
            component.write_text("\n".join(component_lines) + "\n")
            previous = root / "07.pfam_scores.tsv"
            previous.write_text(
                "protein_id\tsequence_sha256\thmm_fingerprint\tstatus\tbest_hit\tdomains\n"
                + "\n".join(previous_rows) + "\n"
            )
            environment = dict(os.environ, PGGT_CACHE_DIR=str(root / "cache"))
            result = subprocess.run(
                [
                    sys.executable,
                    str(MODULE_DIR / "singleton_score_pipeline.py"),
                    "--component-table", str(component),
                    "--fasta-dir", str(fasta_dir),
                    "--gff-dir", str(gff_dir),
                    "--pfam-hmm", str(hmm),
                    "--previous-pfam-results", str(previous),
                    "--output-dir", str(output_dir),
                    "--scoring-mode", "2",
                    "--ml-estimators", "2",
                    "--threads", "2",
                    "--parallel-jobs", "2",
                ],
                capture_output=True,
                text=True,
                check=False,
                env=environment,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            for relative in (
                "11.scored_gene_component_table.txt",
                "12.nocoding_gene_scores.tsv",
                "13.gene_id_mapping.tsv",
                "score_tmp_file/08.singleton_score.tsv",
                "score_tmp_file/10.ml_model.json",
                "score_tmp_file/11.ml_feature_scores.tsv",
            ):
                self.assertTrue(output_dir.joinpath(relative).is_file(), relative)
            score_header = output_dir.joinpath(
                "score_tmp_file/08.singleton_score.tsv"
            ).read_text().splitlines()[0].split("\t")
            self.assertTrue(
                {"seed_label", "dataset_split", "pu_score", "pu_status"}
                <= set(score_header)
            )


if __name__ == "__main__":
    unittest.main()
