#!/usr/bin/env python3
"""Integrated export, hierarchy, copy-number and recovery regression tests."""

import csv
import os
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / "src/pggt/workflow"
sys.path.insert(0, str(WORKFLOW))
from gene_exports import extract_models, index_gff
from validate_gene_exports import validate_module5, validate_module6


class GeneExportsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.gff = self.root / "gff"
        self.gff.mkdir()
        self.samples = self.root / "samples.txt"
        self.samples.write_text("A\nB\n")
        self.mapping = self.root / "mapping.tsv"
        # The reference sample's c1 member is NG; representative must change
        # in the coding view. B has no coding genes in c2/c3.
        groups = [("c1", [("A", 1, False), ("B", 1, True)]),
                  ("c2", [("A", 2, True)] + [("B", i, False) for i in range(2, 6)]),
                  ("c3", [("B", i, False) for i in range(6, 9)]),
                  ("c4", [("A", i, True) for i in range(3, 5)])]
        mapping_lines = ["sample\toriginal_gene_id\toutput_gene_id\tdecision\n"]
        gff_lines = {s: ["##gff-version 3\n"] for s in ("A", "B")}
        table_lines = ["filtered_component_id\tsource_original_component_ids\ttotal_genes\tspecies_count\tmax_genes_per_species\tsupport_edge_count\tmean_pident\tmin_min_cov\tcomponent_class\tA\tB\n"]
        for component, entries in groups:
            members = {s: [] for s in ("A", "B")}
            for sample, serial, coding in entries:
                original = f"{sample}_C01g{serial:05d}"
                output = original if coding else original.replace("g", "ng")
                members[sample].append(output)
                mapping_lines.append(f"{sample}\t{original}\t{output}\t{'PASS' if coding else 'NOCODING'}\n")
                start = serial * 100
                strand = "-" if serial % 2 == 0 else "+"
                # Child precedes its parent; anonymous CDS and exon rows.
                for feature, attributes in (("exon", f"Parent={original}.t1"),
                                            ("mRNA", f"ID={original}.t1;Parent={original}"),
                                            ("gene", f"ID={original}"),
                                            ("CDS", f"Parent={original}.t1")):
                    gff_lines[sample].append(f"chr1\ttest\t{feature}\t{start}\t{start+50}\t.\t{strand}\t.\t{attributes}\n")
            a, b = members["A"], members["B"]
            table_lines.append(f"{component}\toriginal\t{len(entries)}\t{bool(a)+bool(b)}\t{max(len(a),len(b))}\t0\tNA\tNA\tone_to_many_supported\t{','.join(a) or 'NA'}\t{','.join(b) or 'NA'}\n")
        self.mapping.write_text("".join(mapping_lines))
        self.component = self.root / "component.tsv"
        self.component.write_text("".join(table_lines))
        for sample in ("A", "B"):
            (self.gff / f"{sample}.gff3").write_text("".join(gff_lines[sample]))

    def run_module(self, module, directory, good=True):
        paths = {5: "allele_cnv_pav/run_allele_cnv_pav_module.sh",
                 6: "coding_gene_gff/run_coding_gene_gff_module.sh"}
        command = ["bash", str(WORKFLOW / "modules" / paths[module]),
                   "--samples-file", str(self.samples), "--gene-id-map", str(self.mapping),
                   "--gff-dir", str(self.gff), "--output-dir", str(directory)]
        if module == 5:
            command += ["--component-table", str(self.component)]
        else:
            command += ["--parallel-jobs", "2"]
        result = subprocess.run(command, capture_output=True, text=True,
                                env=dict(os.environ, PYTHON=sys.executable))
        if good:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
        return result

    def test_dual_exports_counts_reselection_and_coverage(self):
        five, six = self.root / "five", self.root / "six"
        self.run_module(5, five)
        self.run_module(6, six)
        validate_module5(five, ["A", "B"])
        validate_module6(six, ["A", "B"])
        with (five / "PAV_CNV.copy_number.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([(r["A"], r["B"]) for r in rows], [("1", "1"), ("1", "4"), ("0", "3"), ("2", "0")])
        with (five / "protein_coding_component_table.txt").open() as handle:
            coding = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(coding[0]["representative_geneID"], "B_C01g00001")
        self.assertNotIn("c3", {r["filtered_component_id"] for r in coding})
        all_gff = (six / "A.all_genes.gff3").read_text()
        self.assertIn("ID=A_C01ng00001", all_gff)
        self.assertIn("ID=A_C01g00001.t1;Parent=A_C01ng00001", all_gff)
        self.assertNotIn("A_C01g00001", (six / "A.protein_coding.gff3").read_text())
        # A truncated coding graph must fail recovery validation.
        (five / "W_gfa/protein_coding/A.protein_coding.W.gfa").write_text("")
        with self.assertRaisesRegex(ValueError, "copy counts mismatch"):
            validate_module5(five, ["A", "B"])

    def test_no_pass_sample_and_entire_empty_coding_view(self):
        text = self.mapping.read_text()
        for line in text.splitlines()[1:]:
            sample, original, output, decision = line.split("\t")
            if decision == "PASS":
                new_output = original.replace("g", "ng")
                text = text.replace(line, f"{sample}\t{original}\t{new_output}\tNOCODING")
                self.component.write_text(self.component.read_text().replace(original, new_output))
        self.mapping.write_text(text)
        five, six = self.root / "five", self.root / "six"
        self.run_module(5, five)
        self.run_module(6, six)
        validate_module5(five, ["A", "B"])
        validate_module6(six, ["A", "B"])
        self.assertEqual((five / "W_gfa/protein_coding/protein_coding.W.gfa").read_text(), "")
        self.assertIn("NO_CODING_GENES", (five / "W_gfa/protein_coding/make_w_gfa.summary.tsv").read_text())
        self.assertEqual(index_gff(six / "A.protein_coding.gff3")[0], {})

    def test_missing_mapping_gene_fails_both_exports(self):
        path = self.gff / "A.gff3"
        path.write_text(path.read_text() + "chr1\ttest\tgene\t2000\t2100\t.\t+\t.\tID=A_C01g99999\n")
        self.run_module(5, self.root / "five", good=False)
        self.run_module(6, self.root / "six", good=False)
        self.assertIn("gff_gene_missing_from_mapping", (self.root / "five/gene_coverage.tsv").read_text())

    def test_shared_feature_parent_filter_and_rename_collision(self):
        path = self.root / "shared.gff3"
        path.write_text("chr1\ttest\texon\t1\t9\t.\t+\t.\tID=ex;Parent=t1,t2\n"
                        "chr1\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t1;Parent=g1\n"
                        "chr1\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t2;Parent=g2\n"
                        "chr1\ttest\tgene\t1\t9\t.\t+\t.\tID=g1\n"
                        "chr1\ttest\tgene\t1\t9\t.\t+\t.\tID=g2\n")
        output = self.root / "selected.gff3"
        extract_models(path, output, {"g1"})
        self.assertIn("ID=ex;Parent=t1\n", output.read_text())
        index_gff(output)
        with self.assertRaisesRegex(ValueError, "conflicts"):
            extract_models(path, self.root / "bad.gff3", {"g1"},
                           {"g1": {"output_gene_id": "t1", "decision": "NOCODING"}})

    def test_gene_region_parent_is_preserved_without_retaining_other_genes(self):
        path = self.root / "region.gff3"
        path.write_text("chr1\ttest\tregion\t1\t100\t.\t+\t.\tID=chr1\n"
                        "chr1\ttest\tgene\t1\t9\t.\t+\t.\tID=g1;Parent=chr1\n"
                        "chr1\ttest\tgene\t10\t20\t.\t+\t.\tID=g2;Parent=chr1\n")
        output = self.root / "region_selected.gff3"
        extract_models(path, output, {"g1"})
        self.assertIn("ID=chr1", output.read_text())
        self.assertIn("ID=g1;Parent=chr1", output.read_text())
        self.assertNotIn("ID=g2", output.read_text())
        self.assertEqual(set(index_gff(output)[0]), {"g1"})

    @unittest.skipUnless(all(shutil.which(tool) for tool in
                         ("bedtools", "diamond", "samtools", "hmmscan", "hmmpress", "miniprot")),
                         "workflow external programs are required")
    def test_main_workflow_without_expression_and_resume_checks(self):
        genomes = self.root / "genomes"
        genomes.mkdir()
        for sample in ("A", "B"):
            (genomes / f"{sample}.fa").write_text(">chr1\n" + "A" * 3000 + "\n")
            (genomes / f"{sample}.fa.fai").write_text("chr1\t3000\t6\t3000\t3001\n")
        graph = self.root / "graph.gfa"
        graph.write_text("S\t1\tA\nW\tA\t0\tchr1\t0\t1\t>1\nW\tB\t0\tchr1\t0\t1\t>1\n")
        hmm = self.root / "Pfam.hmm"
        hmm.write_text("unused fixture for export-only run\n")
        environment = dict(os.environ, PYTHON=sys.executable, PGGT_CACHE_DIR=str(self.root / "cache"))
        expression = self.root / "expression"
        expression.mkdir()
        for sample in ("A", "B"):
            (expression / f"{sample}.FPKM.tsv").write_text("Gene_ID\tleaf_FPKM\n")

        def command(output, extra=()):
            return ["bash", str(WORKFLOW / "run_PGGT.sh"), "-i", str(graph),
                    "-g", str(genomes), "-f", str(self.gff), "-s", str(self.samples),
                    "-p", str(hmm), "-o", str(output), "-t", "2", "-j", "2",
                    "--from-step", "5", "--to-step", "6", *extra]

        def run(args):
            return subprocess.run(args, env=environment, capture_output=True, text=True)

        for enabled in (False, True):
            output = self.root / ("pipeline_expr" if enabled else "pipeline_noexpr")
            extra = ["-e", str(expression)] if enabled else []
            dry = run(command(output, [*extra, "--dry-run"]))
            self.assertEqual(dry.returncode, 0, dry.stdout + dry.stderr)
            self.assertFalse(output.exists())
            score = output / "03.gene_score"
            component_dir = output / "04.component_cnv/04.orthogroup"
            score.mkdir(parents=True)
            component_dir.mkdir(parents=True)
            shutil.copyfile(self.mapping, score / "13.gene_id_mapping.tsv")
            shutil.copyfile(self.component, component_dir / "singleton_orthogroup_component_table.txt")
            result = run(command(output, extra))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual((output / "00.input_view/expression").exists(), enabled)
            resumed = run(command(output, [*extra, "--resume"]))
            self.assertEqual(resumed.returncode, 0, resumed.stdout + resumed.stderr)
            if enabled:
                path = expression / "A.FPKM.tsv"
                path.write_text(path.read_text() + "A_C01g00001\t1\n")
                invalid = run(command(output, [*extra, "--resume"]))
                self.assertNotEqual(invalid.returncode, 0)
                self.assertIn("expression_fingerprint", invalid.stderr)
            else:
                invalid = run(command(output, ["-e", str(expression), "--resume"]))
                self.assertNotEqual(invalid.returncode, 0)
                self.assertIn("parameter mismatch", invalid.stderr)
        bad_path = run(command(self.root / "invalid", ["-e", str(self.root / "absent"), "--dry-run"]))
        self.assertNotEqual(bad_path.returncode, 0)


if __name__ == "__main__":
    unittest.main()
