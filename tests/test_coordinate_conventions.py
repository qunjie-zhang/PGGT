#!/usr/bin/env python3
"""Regression tests for PGGT BED coordinate conventions."""

import csv
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from array import array
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / "src" / "pggt" / "workflow"
SEGMENT_SCRIPT = WORKFLOW / "modules/graph/2.segment-pos-threaded-lowmem.py"
PROJECTION_SCRIPT = (
    WORKFLOW / "modules/graph/4.query-segment-find-ref-segment.strict.py"
)
EXTRACT_SCRIPT = WORKFLOW / "modules/graph/fast_extract_w_segments_and_s_parallel.py"


def load_segment_module():
    spec = importlib.util.spec_from_file_location(
        "pggt_segment_positions", SEGMENT_SCRIPT
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class CoordinateConventionTests(unittest.TestCase):
    def test_sparse_numeric_ids_do_not_allocate_by_max_id(self):
        module = load_segment_module()
        with tempfile.TemporaryDirectory() as tmp:
            segments = Path(tmp) / "sparse.s"
            segments.write_text("1\tA\n1000000000\tAAAA\n", encoding="ascii")
            numeric, max_id, count = module.detect_numeric_ids(segments)
            self.assertTrue(numeric)
            self.assertEqual((max_id, count), (1000000000, 2))
            self.assertFalse(module.should_use_numeric_array(max_id, count))

            walks = Path(tmp) / "all.w"
            walks.write_text("A\tchr1\t0\t5\t>1>1000000000\n", encoding="ascii")
            shards = Path(tmp) / "shards"
            subprocess.run(
                [sys.executable, str(SEGMENT_SCRIPT), str(walks), str(segments), "1", "2", str(shards)],
                cwd=tmp, check=True, capture_output=True, text=True,
            )
            self.assertEqual(
                (shards / "A.segments.unsorted.tsv").read_text(encoding="utf-8"),
                "chr1\t0\t1\t+\t1\nchr1\t1\t5\t+\t1000000000\n",
            )

    def test_parallel_segment_extraction_with_many_small_chunks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            walks = root / "all.w"
            walks.write_text("".join(f"A\tchr1\t0\t1\t>{i}\n" for i in range(1, 25)))
            gfa = root / "graph.gfa"
            gfa.write_text("".join(f"S\t{i}\tA\n" for i in range(1, 25)))
            outputs = {name: root / name for name in (
                "segments.s", "ids.txt", "summary.tsv", "source.tsv",
                "coverage.tsv", "missing.txt",
            )}
            subprocess.run(
                [
                    sys.executable, str(EXTRACT_SCRIPT), "--w", str(walks),
                    "--gfa", str(gfa), "--s", str(outputs["segments.s"]),
                    "--ids", str(outputs["ids.txt"]),
                    "--source-summary", str(outputs["summary.tsv"]),
                    "--segment-source", str(outputs["source.tsv"]),
                    "--coverage", str(outputs["coverage.tsv"]),
                    "--missing", str(outputs["missing.txt"]),
                    "--threads", "2", "--chunk-lines", "1",
                ],
                check=True, capture_output=True, text=True,
            )
            self.assertEqual(len(outputs["ids.txt"].read_text().splitlines()), 24)
            self.assertEqual(outputs["coverage.tsv"].read_text().strip(), "missing_segment_in_S\t0")

    def test_one_base_segment_at_zero_is_valid_bed_interval(self):
        module = load_segment_module()
        lengths = array("I", [0, 1, 4])

        with tempfile.TemporaryDirectory() as tmp:
            result = module.process_one_w_line(
                "EIL84 chr09 0 5 >1>2",
                lengths,
                True,
                tmp,
                1,
            )
            rows = Path(result["tmp"]).read_text(encoding="utf-8").splitlines()

        self.assertEqual(result["status"], "OK")
        self.assertEqual(result["calculated_end"], 5)
        self.assertEqual(
            rows,
            [
                "chr09\t0\t1\t+\t1",
                "chr09\t1\t5\t+\t2",
            ],
        )

    def test_segment_main_writes_sample_shards_without_combined_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            walks = root / "all.w"
            segments = root / "all.s"
            shards = root / "shards"
            walks.write_text(
                "A\tchr1\t0\t5\t>1>2\n"
                "B\tchr1\t0\t5\t>1>2\n",
                encoding="ascii",
            )
            segments.write_text("1\tA\n2\tAAAA\n", encoding="ascii")
            subprocess.run(
                [
                    sys.executable,
                    str(SEGMENT_SCRIPT),
                    str(walks),
                    str(segments),
                    "2",
                    "4",
                    str(shards),
                ],
                cwd=root,
                check=True,
                capture_output=True,
                text=True,
            )

            expected = "chr1\t0\t1\t+\t1\nchr1\t1\t5\t+\t2\n"
            self.assertEqual(
                (shards / "A.segments.unsorted.tsv").read_text(),
                expected,
            )
            self.assertEqual(
                (shards / "B.segments.unsorted.tsv").read_text(),
                expected,
            )
            self.assertFalse((root / "sample_segment_all_test.txt").exists())

    def test_projection_length_uses_half_open_interval(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            query = tmp_path / "query.tsv"
            reference = tmp_path / "reference.s"
            output = tmp_path / "projected.tsv"
            skipped = tmp_path / "skipped.tsv"

            query.write_text(
                "gene_id\tgene_strand\tstart_seg_id\tend_seg_id\t"
                "chr\tstart\tend\n"
                "gene1\t+\t1\t2\tchr09\t0\t5\n",
                encoding="utf-8",
            )
            reference.write_text(
                "chr09\t0\t1\t+\t1\n"
                "chr09\t1\t5\t+\t2\n",
                encoding="utf-8",
            )

            subprocess.run(
                [
                    sys.executable,
                    str(PROJECTION_SCRIPT),
                    str(query),
                    str(reference),
                    str(output),
                    "--skipped",
                    str(skipped),
                    "--max-projection-length",
                    "5",
                ],
                check=True,
                capture_output=True,
                text=True,
            )

            with output.open(newline="", encoding="utf-8") as handle:
                row = next(csv.reader(handle, delimiter="\t"))

        self.assertEqual(row[:5], ["chr09", "0", "5", "1", "2"])

    def test_reverse_endpoint_order_keeps_both_complete_segments(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            query = tmp_path / "query.tsv"
            reference = tmp_path / "reference.s"
            output = tmp_path / "projected.tsv"
            skipped = tmp_path / "skipped.tsv"

            query.write_text(
                "gene_id\tgene_strand\tstart_seg_id\tend_seg_id\t"
                "chr\tstart\tend\n"
                "gene_reverse\t-\t1\t2\tchr09\t0\t5\n",
                encoding="utf-8",
            )
            reference.write_text(
                "chr09\t4\t5\t-\t1\n"
                "chr09\t0\t1\t-\t2\n",
                encoding="utf-8",
            )

            subprocess.run(
                [
                    sys.executable,
                    str(PROJECTION_SCRIPT),
                    str(query),
                    str(reference),
                    str(output),
                    "--skipped",
                    str(skipped),
                    "--max-projection-length",
                    "5",
                ],
                check=True,
                capture_output=True,
                text=True,
            )

            with output.open(newline="", encoding="utf-8") as handle:
                row = next(csv.reader(handle, delimiter="\t"))

        self.assertEqual(row[:5], ["chr09", "0", "5", "1", "2"])


if __name__ == "__main__":
    unittest.main()
