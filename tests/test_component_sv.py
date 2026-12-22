"""Regression tests for component SV filtering and VCF genotype parsing."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pggt.workflow.modules.component_sv.component_sv_annotator import (  # noqa: E402
    genotype_has_alt,
    is_sv_record,
    VcfRecord,
    vcf_record_key,
)


class ComponentSvParsingTests(unittest.TestCase):
    def test_dense_numeric_segment_lengths_use_compact_index(self):
        import tempfile
        from pggt.workflow.modules.component_sv.component_sv_annotator import load_sv_segment_lengths

        with tempfile.TemporaryDirectory() as tmp:
            graph = Path(tmp) / "graph.gfa"
            graph.write_text("S\t1\tA\nS\t2\tCCCC\n")
            lengths = load_sv_segment_lengths(graph)
        self.assertTrue(lengths.numeric_array)
        self.assertEqual(lengths.get("1"), 1)
        self.assertEqual(lengths.get("2"), 4)

    def test_snp_svtype_is_not_reported_as_structural_variant(self):
        passed, *_ = is_sv_record("A", "T", "SVTYPE=SNP", 50, "either", 10)
        self.assertFalse(passed)

    def test_small_indel_does_not_pass_just_because_svtype_is_present(self):
        passed, *_ = is_sv_record(
            "A", "AT", "SVTYPE=INDEL;SVLEN=1", 50, "either", 10
        )
        self.assertFalse(passed)

    def test_symbolic_deletion_uses_end_span(self):
        passed, sv_type, *_ = is_sv_record(
            "N", "<DEL>", "SVTYPE=DEL;END=200", 50, "either", 100
        )
        self.assertTrue(passed)
        self.assertEqual(sv_type, "DEL")

    def test_gt_is_read_from_its_format_column(self):
        self.assertTrue(genotype_has_alt("12:0/1", "DP:GT"))
        self.assertFalse(genotype_has_alt("12:0/0", "DP:GT"))

    def test_missing_or_absent_gt_is_not_called_as_alt(self):
        self.assertFalse(genotype_has_alt("12:1", "DP:AD"))
        self.assertFalse(genotype_has_alt("12", "DP:GT"))

    def test_phased_genotype_and_first_column_gt(self):
        self.assertTrue(genotype_has_alt("1|0:12", "GT:DP"))
        self.assertFalse(genotype_has_alt("0|0:12", "GT:DP"))

    def test_records_without_ids_have_distinct_summary_keys(self):
        common = dict(
            chrom="chr1", vcf_id=".", ref="A", alt="<DEL>", qual=".",
            flt="PASS", info="SVTYPE=DEL", fmt="GT", sample_values={},
        )
        first = VcfRecord(pos=100, **common)
        second = VcfRecord(pos=200, **common)
        self.assertNotEqual(vcf_record_key(first), vcf_record_key(second))



class ComponentSvOutputTests(unittest.TestCase):
    def test_summary_counts_all_genes_missing_ids_and_reference_regions(self):
        import csv
        import tempfile
        from pggt.workflow.modules.component_sv.component_sv_annotator import Gene, write_outputs
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            vcf = root / 'test.vcf'
            vcf.write_text(
                '##fileformat=VCFv4.2\n'
                '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR\tA\tB\n'
                'chr1\t100\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-100;AT=>1\tGT\t0/0\t1/1\t0/0\n'
                'chr1\t200\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-100;AT=>2\tGT\t0/0\t1/1\t0/0\n'
            )
            genes = [Gene('c1', 'A', 'a1', 'chr1', 0, 100),
                     Gene('c1', 'A', 'a2', 'chr1', 100, 200),
                     Gene('c1', 'R', 'r1', 'chr1', 0, 100)]
            segments = {('A', 'a1'): ['1'], ('A', 'a2'): ['2'], ('R', 'r1'): ['1']}
            reverse = {'1': {('A', 'a1'), ('R', 'r1')}, '2': {('A', 'a2')}}
            components = {'c1': {'B': [], 'A': ['a1', 'a2'], 'R': ['r1']}}
            write_outputs(root, genes, segments, reverse, components, vcf, 'R', True, 50, 'either')
            with (root / 'component_sv_summary.tsv').open() as h:
                summary = next(csv.DictReader(h, delimiter='\t'))
            self.assertEqual(summary['sv_record_count'], '2')
            self.assertEqual(summary['sv_gene_count'], '3')
            with (root / 'component_gene_sv.tsv').open() as h:
                rows = list(csv.DictReader(h, delimiter='\t'))
            self.assertEqual(next(r for r in rows if r['sample'] == 'R')['genotype'], 'REF_REGION')
            vcf.write_text(vcf.read_text().replace('\tA\tB\n', '\tMISSING_A\tB\n'))
            with self.assertRaisesRegex(ValueError, 'missing from VCF'):
                write_outputs(root, genes, segments, reverse, components, vcf, 'R', True, 50, 'either')


class ComponentSvCliTests(unittest.TestCase):
    def test_real_gfa_gff_vcf_pipeline(self):
        import csv
        import subprocess
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "components.tsv").write_text("component_id\tA\tB\nC1\ta1,a2\tNA\n")
            (root / "A.all_genes.gff3").write_text(
                "chr1\tx\tgene\t1\t100\t.\t+\t.\tID=a1\n"
                "chr1\tx\tgene\t101\t200\t.\t+\t.\tID=a2\n")
            (root / "B.all_genes.gff3").write_text("##gff-version 3\n")
            (root / "graph.gfa").write_text(
                "S\t1\t" + "A" * 100 + "\nS\t2\t" + "A" * 100 +
                "\nS\t3\t" + "A" * 100 +
                "\nW\tA\t0\tchr1\t0\t300\t>1>2>3\n")
            (root / "sv.vcf").write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
                "chr1\t1\t.\tA\t<DEL>\t.\tPASS\tSVLEN=-100;AT=>1\tGT\t1\t0\n"
                "chr1\t101\t.\tA\t<DEL>\t.\tPASS\tSVLEN=-100;AT=>2\tGT\t1\t0\n"
                "chr1\t201\t.\tA\t<DEL>\t.\tPASS\tSVLEN=-100;AT=>3\tGT\t1\t0\n")
            command = [sys.executable, str(ROOT / "src/pggt/workflow/modules/component_sv/component_sv_annotator.py"),
                       "--component-table", str(root / "components.tsv"), "--gff-dir", str(root),
                       "--gfa", str(root / "graph.gfa"), "--vcf", str(root / "sv.vcf"),
                       "--outdir", str(root / "out")]
            run = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(run.returncode, 0, run.stderr)
            with (root / "out/component_sv_summary.tsv").open() as h:
                row = next(csv.DictReader(h, delimiter="\t"))
            self.assertEqual(row["sv_record_count"], "2")
            self.assertEqual(row["sv_gene_count"], "2")
            with (root / "out/all_SV_position.tsv").open() as h:
                positions = list(csv.DictReader(h, delimiter="\t"))
            outside_gene = next(row for row in positions if row["graph_segment"] == "3")
            self.assertEqual(outside_gene["graph_position_status"], "MAPPED")
            self.assertEqual(outside_gene["graph_sample"], "A")
            self.assertEqual(outside_gene["graph_start0"], "200")
            self.assertEqual(outside_gene["graph_end0"], "300")
            self.assertEqual(len({row["sv_key"] for row in positions}), 3)
            (root / "graph.gfa").write_text((root / "graph.gfa").read_text().replace("chr1", "chr2"))
            run = subprocess.run(command, capture_output=True, text=True)
            self.assertNotEqual(run.returncode, 0)
            self.assertIn("no overlapping", run.stderr)


if __name__ == "__main__":
    unittest.main()
