#!/usr/bin/env python3
"""Validate dual gene exports on completion and resume, including empty views."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import re

from gene_exports import index_gff


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"missing table header: {path}")
        return list(reader)


def members(value):
    return [] if value in {"", "NA"} else value.split(",")


def validate_module5(directory, samples):
    source = table(directory / "allele_CNV_PAV_component_table.txt")
    matrix = table(directory / "PAV_CNV.copy_number.tsv")
    if [r["filtered_component_id"] for r in source] != [r["filtered_component_id"] for r in matrix]:
        raise ValueError("copy-number matrix components do not match member table")
    for row, numbers in zip(source, matrix):
        for sample in samples:
            value = numbers[sample]
            if not re.fullmatch(r"0|[1-9][0-9]*", value) or int(value) != len(members(row[sample])):
                raise ValueError(f"invalid copy number: {row['filtered_component_id']}|{sample}")
    if table(directory / "gene_coverage.tsv"):
        raise ValueError("unresolved gene coverage issues")
    table(directory / "protein_coding_representative_selection.tsv")
    for view, rows in (("all_genes", source), ("protein_coding", table(directory / "protein_coding_component_table.txt"))):
        root = directory / "W_gfa" / view
        for filename in ("component_segment_map.tsv", "gene_segment_map.tsv", "chromosome_w_path_stats.tsv", "missing_or_extra_genes.tsv"):
            table(root / filename)
        summary = {row["sample"]: row for row in table(root / "make_w_gfa.summary.tsv")}
        if set(summary) != set(samples):
            raise ValueError(f"sample mismatch in {view} summary")
        combined = []
        for sample in samples:
            expected = Counter({row["representative_geneID"]: len(members(row[sample])) for row in rows if members(row[sample])})
            path = root / f"{sample}.{view}.W.gfa"
            text = path.read_text(encoding="utf-8")
            combined.append(text)
            observed = Counter()
            for line in text.splitlines():
                fields = line.split("\t")
                if len(fields) != 7 or fields[:3] != ["W", sample, "0"] or fields[4:6] != ["*", "*"]:
                    raise ValueError(f"invalid W record: {path}")
                visits = re.findall(r"[><]([^><]+)", fields[6])
                if not visits or not fields[6].startswith((">", "<")):
                    raise ValueError(f"invalid walk: {path}")
                observed.update(visits)
            if observed != expected:
                raise ValueError(f"W copy counts mismatch: {path}")
            if int(summary[sample]["written_gene_visits"]) != sum(expected.values()):
                raise ValueError(f"W summary mismatch: {path}")
            if view == "all_genes" and (directory / "W_gfa" / f"{sample}.W.gfa").read_text() != text:
                raise ValueError(f"legacy W output mismatch: {sample}")
        joined = "".join(combined)
        if (root / f"{view}.W.gfa").read_text() != joined:
            raise ValueError(f"combined W output mismatch: {view}")
        if view == "all_genes" and (directory / "W_gfa" / "allele_CNV_PAV.W.gfa").read_text() != joined:
            raise ValueError("legacy combined W mismatch")


def validate_module6(directory, samples):
    for view, summary_name in (("all_genes", "all_gene_gff_summary.tsv"), ("protein_coding", "coding_gene_gff_summary.tsv")):
        summary = {row["sample"]: row for row in table(directory / summary_name)}
        if set(summary) != set(samples):
            raise ValueError(f"sample mismatch: {summary_name}")
        for sample in samples:
            if table(directory / f"{sample}.gene_coverage.tsv"):
                raise ValueError(f"unresolved GFF coverage issues: {sample}")
            genes, _, feature_count = index_gff(directory / f"{sample}.{view}.gff3")
            if feature_count != int(summary[sample]["output_feature_rows"]):
                raise ValueError(f"GFF feature count mismatch: {sample}|{view}")
            if len(genes) != int(summary[sample]["output_gene_count"]):
                raise ValueError(f"GFF count mismatch: {sample}|{view}")


def write_manifest(directory):
    destination = directory / "artifact_manifest.tsv"
    temporary = directory / ".artifact_manifest.tsv.tmp"
    with temporary.open("w", encoding="utf-8") as handle:
        handle.write("relative_path\tsize_bytes\n")
        for path in sorted(directory.rglob("*")):
            if path.is_file() and path not in {destination, temporary}:
                handle.write(f"{path.relative_to(directory)}\t{path.stat().st_size}\n")
    temporary.replace(destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--module", choices=["5", "6"], required=True)
    parser.add_argument("--directory", type=Path, required=True)
    parser.add_argument("--samples", nargs="+", required=True)
    parser.add_argument("--write-manifest", action="store_true")
    args = parser.parse_args()
    (validate_module5 if args.module == "5" else validate_module6)(args.directory, args.samples)
    if args.write_manifest:
        write_manifest(args.directory)


if __name__ == "__main__":
    main()
