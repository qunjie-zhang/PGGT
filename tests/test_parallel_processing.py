#!/usr/bin/env python3
"""Regression tests for deterministic PGGT multiprocessing paths."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace


ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / "src" / "pggt" / "workflow"
COMPONENT_SCRIPT = (
    WORKFLOW / "modules" / "component_filter"
    / "02_extract_longest_proteins_and_structure.py"
)
SCORE_SCRIPT = (
    WORKFLOW / "modules" / "singleton_score" / "singleton_score_pipeline.py"
)
JOINT_SCRIPT = (
    WORKFLOW
    / "modules"
    / "singleton_cnv"
    / "build_singleton_joint_evidence_v4.py"
)


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


SCORE = load_module("pggt_parallel_score", SCORE_SCRIPT)
JOINT = load_module("pggt_parallel_joint", JOINT_SCRIPT)


def write_sample_inputs(root: Path, sample: str):
    gff_dir = root / "gff"
    fasta_dir = root / "fasta"
    gff_dir.mkdir(exist_ok=True)
    fasta_dir.mkdir(exist_ok=True)
    gff = gff_dir / f"{sample}.renamed.sorted.chr.gff3"
    gff.write_text(
        "##gff-version 3\n"
        f"chr1\ttest\tgene\t1\t9\t.\t+\t.\tID=g{sample}\n"
        f"chr1\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t{sample};Parent=g{sample}\n"
        f"chr1\ttest\texon\t1\t9\t.\t+\t.\tParent=t{sample}\n"
        f"chr1\ttest\tCDS\t1\t9\t.\t+\t0\tParent=t{sample}\n"
    )
    fasta = fasta_dir / f"{sample}.fa"
    fasta.write_text(">chr1\nATGAAATAA\n")
    Path(str(fasta) + ".fai").write_text("chr1\t9\t6\t9\t10\n")
    return gff_dir, fasta_dir


class SampleParallelTests(unittest.TestCase):
    def test_component_structure_workers_match_serial_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gff_dir = fasta_dir = None
            for sample in ("A", "B"):
                gff_dir, fasta_dir = write_sample_inputs(root, sample)
            samples = root / "samples.txt"
            samples.write_text("A\nB\n")
            members = root / "members.tsv"
            members.write_text("sample\tgene_id\nA\tgA\nB\tgB\n")

            outputs = []
            for workers in (1, 2):
                outdir = root / f"out{workers}"
                outdir.mkdir()
                paths = [
                    outdir / "protein.fa",
                    outdir / "structure.tsv",
                    outdir / "missing.tsv",
                ]
                subprocess.run(
                    [
                        sys.executable, str(COMPONENT_SCRIPT),
                        "--members", str(members), "--samples", str(samples),
                        "--gff-dir", str(gff_dir),
                        "--genome-dir", str(fasta_dir),
                        "--out-protein", str(paths[0]),
                        "--out-structure", str(paths[1]),
                        "--out-missing", str(paths[2]),
                        "--workers", str(workers),
                    ],
                    check=True,
                    capture_output=True,
                    text=True,
                )
                outputs.append([path.read_bytes() for path in paths])
            self.assertEqual(outputs[0], outputs[1])

    def test_scoring_sample_extracts_expected_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for sample in ("A", "B"):
                gff_dir, fasta_dir = write_sample_inputs(root, sample)
            with ProcessPoolExecutor(max_workers=2) as executor:
                futures = [
                    executor.submit(
                        SCORE.process_scoring_sample,
                        sample,
                        {f"g{sample}"},
                        gff_dir,
                        fasta_dir,
                    )
                    for sample in ("A", "B")
                ]
                results = [future.result() for future in futures]
            proteins, cds, exons = results[0]
            self.assertEqual(proteins, {"A|gA": "MK"})
            self.assertTrue(cds["A|gA"]["complete"])
            self.assertEqual(exons["A|gA"]["exon_total_length"], "9")
            self.assertEqual(results[1][0], {"B|gB": "MK"})


class PafParallelTests(unittest.TestCase):
    def test_compact_pfam_table_supplies_domain_sets(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "pfam.tsv"
            table.write_text(
                "protein_id\tstatus\tdomains\n"
                "A|a\tPASS\tPF00001,PF00002\n"
                "B|b\tNO_DOMAIN\tNA\n"
            )
            self.assertEqual(
                JOINT.v2.read_pfam_domains(table),
                {"A|a": {"PF00001", "PF00002"}},
            )

    def test_parallel_paf_parsing_matches_serial(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            paf_a = root / "A.paf"
            paf_b = root / "B.paf"
            paf_a.write_text(
                "B|b\t100\t0\t100\t+\tchr1\t1000\t0\t100\t95\t100\t60"
                "\tAS:i:100\tfs:i:0\tst:i:0\n"
            )
            paf_b.write_text(
                "A|a\t100\t0\t100\t+\tchr1\t1000\t0\t100\t95\t100\t60"
                "\tAS:i:100\tfs:i:0\tst:i:0\n"
            )
            samples = ["A", "B"]
            nodes = {"A|a", "B|b"}
            structure = {
                "A|a": {"chr": "chr1", "start": "1", "end": "100", "strand": "+"},
                "B|b": {"chr": "chr1", "start": "1", "end": "100", "strand": "+"},
            }
            blocks = {
                node: {"block_id": "CHR_START>anchor1"} for node in nodes
            }
            anchor_index = {
                (sample, "chr1"): {"positions": [1000], "ids": ["anchor1"]}
                for sample in samples
            }
            node_class = {node: "singleton" for node in nodes}
            sample_paths = {"A": paf_a, "B": paf_b}
            common = dict(
                min_min_cov=0.7,
                min_pident=85.0,
                max_frameshifts=0,
                max_stop_codons=0,
            )
            serial = JOINT.read_miniprot_parallel(
                sample_paths, samples, nodes, structure, blocks, anchor_index,
                node_class, SimpleNamespace(workers=1, **common),
            )
            parallel = JOINT.read_miniprot_parallel(
                sample_paths, samples, nodes, structure, blocks, anchor_index,
                node_class, SimpleNamespace(workers=2, **common),
            )
            self.assertEqual(serial, parallel)


if __name__ == "__main__":
    unittest.main()
