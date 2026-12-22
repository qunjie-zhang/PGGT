#!/usr/bin/env python3
"""Export copy-number matrix and two classification-aware W-only views."""

import argparse
import csv
from pathlib import Path
import shutil
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gene_exports import read_mapping, index_gff
from build_allele_cnv_pav_table import choose_representative
from make_w_gfa_from_allele_table import read_samples, split_genes, find_gff, write_tsv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-table", type=Path, required=True)
    parser.add_argument("--samples-file", type=Path, required=True)
    parser.add_argument("--gene-id-map", type=Path, required=True)
    parser.add_argument("--gff-dir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    samples = read_samples(args.samples_file)
    mapping = read_mapping(args.gene_id_map, samples)
    by_output = {s: {row["output_gene_id"]: row for row in mapping[s].values()} for s in samples}
    with args.component_table.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames
        required = {"filtered_component_id", "representative_geneID", "total_genes", "species_count", *samples}
        if not required.issubset(fields or []):
            raise ValueError("compact table lacks required columns")
        rows = list(reader)
    outputs = [args.outdir / "PAV_CNV.copy_number.tsv",
               args.outdir / "protein_coding_component_table.txt",
               args.outdir / "protein_coding_representative_selection.tsv",
               args.outdir / "gene_coverage.tsv"]
    if not args.force and any(path.exists() for path in outputs):
        raise ValueError("gene-view output exists; use --force or a new directory")
    args.outdir.mkdir(parents=True, exist_ok=True)
    observed = {sample: set() for sample in samples}
    counts, coding_rows, selections = [], [], []
    components = set()
    for row in rows:
        component = row["filtered_component_id"]
        if not component or component in components:
            raise ValueError(f"duplicate or empty component: {component}")
        components.add(component)
        count_row = {"filtered_component_id": component}
        coding = dict(row)
        for sample in samples:
            genes = split_genes(row[sample])
            for gene in genes:
                if gene in observed[sample]:
                    raise ValueError(f"duplicate component member: {sample}|{gene}")
                if gene not in by_output[sample]:
                    raise ValueError(f"member lacks classification: {sample}|{gene}")
                observed[sample].add(gene)
            count_row[sample] = len(genes)
            coding[sample] = ",".join(g for g in genes if by_output[sample][g]["decision"] == "PASS") or "NA"
        counts.append(count_row)
        coding["total_genes"] = sum(len(split_genes(coding[s])) for s in samples)
        coding["species_count"] = sum(bool(split_genes(coding[s])) for s in samples)
        if not coding["total_genes"]:
            continue
        candidates = {g for sample in samples for g in split_genes(coding[sample])}
        representative = row["representative_geneID"]
        if representative not in candidates:
            _, representative, _, _ = choose_representative(coding, samples, args.seed, component)
        coding["representative_geneID"] = representative
        coding_rows.append(coding)
        selections.append(dict(filtered_component_id=component,
                               all_genes_representative=row["representative_geneID"],
                               protein_coding_representative=representative,
                               random_seed=args.seed))

    issues = []
    for sample in samples:
        genes, _, _ = index_gff(find_gff(args.gff_dir, sample))
        for gene in sorted(genes.keys() - mapping[sample].keys()):
            issues.append(dict(sample=sample, gene_id=gene, reason="gff_gene_missing_from_mapping"))
        for gene in sorted(mapping[sample].keys() - genes.keys()):
            issues.append(dict(sample=sample, gene_id=gene, reason="mapping_gene_missing_from_gff"))
        for gene in sorted(by_output[sample].keys() - observed[sample]):
            issues.append(dict(sample=sample, gene_id=gene, reason="mapping_gene_missing_from_components"))
    write_tsv(outputs[3], ["sample", "gene_id", "reason"], issues)
    if issues:
        raise ValueError(f"incomplete all-gene coverage; see {outputs[3]}")
    write_tsv(outputs[0], ["filtered_component_id", *samples], counts)
    write_tsv(outputs[1], fields, coding_rows)
    write_tsv(outputs[2], ["filtered_component_id", "all_genes_representative",
                           "protein_coding_representative", "random_seed"], selections)
    script = Path(__file__).with_name("make_w_gfa_from_allele_table.py")
    for view, table in (("all_genes", args.component_table), ("protein_coding", outputs[1])):
        directory = args.outdir / "W_gfa" / view
        command = [sys.executable, str(script), "--component-table", str(table),
                   "--samples-file", str(args.samples_file), "--gff-dir", str(args.gff_dir),
                   "--gene-id-map", str(args.gene_id_map), "--outdir", str(directory),
                   "--output-suffix", f".{view}.W.gfa", "--combined-name", f"{view}.W.gfa",
                   "--allow-empty-samples"]
        if args.force:
            command.append("--force")
        subprocess.run(command, check=True)
    # Preserve the original module-5 paths as all-gene compatibility copies.
    wdir = args.outdir / "W_gfa"
    for sample in samples:
        target = wdir / f"{sample}.W.gfa"
        if target.exists() and not args.force:
            raise ValueError(f"output exists: {target}")
        shutil.copyfile(wdir / "all_genes" / f"{sample}.all_genes.W.gfa", target)
    target = wdir / "allele_CNV_PAV.W.gfa"
    if target.exists() and not args.force:
        raise ValueError(f"output exists: {target}")
    shutil.copyfile(wdir / "all_genes" / "all_genes.W.gfa", target)


if __name__ == "__main__":
    main()
