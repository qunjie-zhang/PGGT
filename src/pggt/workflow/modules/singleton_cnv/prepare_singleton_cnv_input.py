#!/usr/bin/env python3
"""Extract singleton genes and their proteins for the CNV family workflow."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


META_COLUMNS = {
    "filtered_component_id",
    "source_original_component_ids",
    "total_genes",
    "species_count",
    "max_genes_per_species",
    "support_edge_count",
    "mean_pident",
    "min_min_cov",
    "component_class",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-table", type=Path, required=True)
    parser.add_argument("--protein-fasta", type=Path, required=True)
    parser.add_argument("--gene-id-map", type=Path)
    parser.add_argument("--out-genes", type=Path, required=True)
    parser.add_argument("--out-protein", type=Path, required=True)
    parser.add_argument("--out-missing-protein", type=Path, required=True)
    return parser.parse_args()


def read_gene_id_map(path: Path | None):
    original_to_output = {}
    if path is None:
        return original_to_output
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample", "original_gene_id", "output_gene_id"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise SystemExit(f"ERROR: invalid gene ID mapping table: {path}")
        for row in reader:
            original = f"{row['sample']}|{row['original_gene_id']}"
            output = f"{row['sample']}|{row['output_gene_id']}"
            if original in original_to_output and original_to_output[original] != output:
                raise SystemExit(f"ERROR: conflicting gene ID mapping: {original}")
            original_to_output[original] = output
    return original_to_output


def read_singletons(path: Path):
    records = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit(f"ERROR: empty component table: {path}")
        samples = [field for field in reader.fieldnames if field not in META_COLUMNS]
        for row in reader:
            if row.get("component_class") != "singleton":
                continue
            present = []
            for sample in samples:
                value = row.get(sample, "NA")
                if value and value != "NA":
                    for gene_id in value.split(","):
                        gene_id = gene_id.strip()
                        if gene_id:
                            present.append((sample, gene_id))
            if len(present) != 1:
                raise SystemExit(
                    f"ERROR: singleton row is not exactly one gene: "
                    f"{row.get('filtered_component_id')}"
                )
            sample, gene_id = present[0]
            key = f"{sample}|{gene_id}"
            records[key] = {
                "sample": sample,
                "gene_id": gene_id,
                "node_id": key,
                "filtered_component_id": row["filtered_component_id"],
            }
    return records


def fasta_records(path: Path):
    name = None
    sequence = []
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(sequence)
                name = line[1:].split()[0]
                sequence = []
            else:
                sequence.append(line.strip())
        if name is not None:
            yield name, "".join(sequence)


def main() -> None:
    args = parse_args()
    for path in (args.component_table, args.protein_fasta):
        if not path.is_file():
            raise SystemExit(f"ERROR: input file does not exist: {path}")
    if args.gene_id_map is not None and not args.gene_id_map.is_file():
        raise SystemExit(f"ERROR: gene ID mapping does not exist: {args.gene_id_map}")

    records = read_singletons(args.component_table)
    original_to_output = read_gene_id_map(args.gene_id_map)
    found = set()
    args.out_genes.parent.mkdir(parents=True, exist_ok=True)
    args.out_protein.parent.mkdir(parents=True, exist_ok=True)
    args.out_missing_protein.parent.mkdir(parents=True, exist_ok=True)

    with args.out_protein.open("w") as protein_out:
        for name, sequence in fasta_records(args.protein_fasta):
            output_name = original_to_output.get(name, name)
            if output_name not in records:
                continue
            found.add(output_name)
            protein_out.write(f">{output_name}\n")
            for start in range(0, len(sequence), 60):
                protein_out.write(sequence[start:start + 60] + "\n")

    with args.out_genes.open("w", newline="") as handle:
        fields = ["sample", "gene_id", "node_id", "filtered_component_id", "protein_found"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for node_id in sorted(records):
            record = records[node_id].copy()
            record["protein_found"] = "True" if node_id in found else "False"
            writer.writerow(record)

    with args.out_missing_protein.open("w", newline="") as handle:
        fields = ["sample", "gene_id", "node_id", "filtered_component_id", "reason"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for node_id in sorted(set(records) - found):
            record = records[node_id]
            writer.writerow({**record, "reason": "missing_from_protein_fasta"})

    print(f"singleton_genes: {len(records)}")
    print(f"proteins_found: {len(found)}")
    print(f"proteins_missing: {len(records) - len(found)}")
    print(f"out_genes: {args.out_genes}")
    print(f"out_protein: {args.out_protein}")
    print(f"out_missing_protein: {args.out_missing_protein}")


if __name__ == "__main__":
    main()
