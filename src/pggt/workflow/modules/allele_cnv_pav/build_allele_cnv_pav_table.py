#!/usr/bin/env python3
"""Build a compact component table with one reproducible representative gene."""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path


DROP_COLUMNS = {
    "source_original_component_ids",
    "max_genes_per_species",
    "support_edge_count",
    "mean_pident",
    "min_min_cov",
}
REPRESENTATIVE_COLUMN = "representative_geneID"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-table", type=Path, required=True)
    parser.add_argument("--samples-file", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--selection-log", type=Path, required=True)
    parser.add_argument(
        "--seed",
        type=int,
        default=1,
        help="Seed used for reproducible random representative selection.",
    )
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def read_samples(path):
    samples = []
    seen = set()
    with path.open() as handle:
        for line_no, line in enumerate(handle, start=1):
            value = line.strip()
            if not value:
                continue
            fields = value.split()
            if len(fields) != 1:
                raise SystemExit(
                    f"ERROR: sample list must have one column at line {line_no}"
                )
            sample = fields[0]
            if sample in seen:
                raise SystemExit(f"ERROR: duplicate sample: {sample}")
            seen.add(sample)
            samples.append(sample)
    if len(samples) < 2:
        raise SystemExit("ERROR: sample list must contain at least two samples")
    return samples


def split_genes(value):
    if value is None:
        return []
    return [
        item.strip()
        for item in value.split(",")
        if item.strip() and item.strip() != "NA"
    ]


def deterministic_choice(candidates, seed, component_id):
    token = f"{seed}\0{component_id}".encode("utf-8")
    index = int.from_bytes(hashlib.sha256(token).digest(), "big")
    return candidates[index % len(candidates)]


def choose_representative(row, samples, seed, component_id):
    reference = samples[0]
    reference_genes = [
        (reference, gene) for gene in split_genes(row.get(reference))
    ]
    if reference_genes:
        pool = reference_genes
        used_reference = "YES"
    else:
        pool = [
            (sample, gene)
            for sample in samples[1:]
            for gene in split_genes(row.get(sample))
        ]
        used_reference = "NO"
    if not pool:
        raise SystemExit(f"ERROR: component has no genes: {component_id}")
    sample, gene = deterministic_choice(pool, seed, component_id)
    return sample, gene, pool, used_reference


def main():
    args = parse_args()
    for path in (args.component_table, args.samples_file):
        if not path.is_file():
            raise SystemExit(f"ERROR: input does not exist: {path}")
    for path in (args.output, args.selection_log):
        if path.exists() and not args.force:
            raise SystemExit(f"ERROR: output exists; use --force: {path}")

    samples = read_samples(args.samples_file)
    reference = samples[0]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.selection_log.parent.mkdir(parents=True, exist_ok=True)

    with args.component_table.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit(
                f"ERROR: empty component table: {args.component_table}"
            )
        if len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise SystemExit("ERROR: duplicate columns in component table")
        required = {"filtered_component_id", "component_class", *samples}
        missing = required - set(reader.fieldnames)
        if missing:
            raise SystemExit(
                "ERROR: component table lacks required columns: "
                + ",".join(sorted(missing))
            )
        missing_drop = DROP_COLUMNS - set(reader.fieldnames)
        if missing_drop:
            raise SystemExit(
                "ERROR: requested columns to remove are absent: "
                + ",".join(sorted(missing_drop))
            )
        output_fields = [
            field
            for field in reader.fieldnames
            if field not in DROP_COLUMNS and field != REPRESENTATIVE_COLUMN
        ]
        class_index = output_fields.index("component_class")
        output_fields.insert(class_index + 1, REPRESENTATIVE_COLUMN)

        output_rows = []
        selection_rows = []
        seen_components = set()
        seen_genes = {}
        seen_representatives = set()
        for row in reader:
            component_id = row["filtered_component_id"]
            if not component_id:
                raise SystemExit("ERROR: empty filtered_component_id")
            if component_id in seen_components:
                raise SystemExit(
                    f"ERROR: duplicate filtered_component_id: {component_id}"
                )
            seen_components.add(component_id)

            for sample in samples:
                for gene in split_genes(row.get(sample)):
                    key = (sample, gene)
                    previous = seen_genes.get(key)
                    if previous:
                        raise SystemExit(
                            "ERROR: gene occurs in multiple components: "
                            f"{sample}|{gene}: {previous},{component_id}"
                        )
                    seen_genes[key] = component_id

            rep_sample, rep_gene, pool, used_reference = (
                choose_representative(
                    row, samples, args.seed, component_id
                )
            )
            if rep_gene in seen_representatives:
                raise SystemExit(
                    f"ERROR: duplicate representative gene ID: {rep_gene}"
                )
            seen_representatives.add(rep_gene)
            compact = {
                field: row.get(field, "NA")
                for field in output_fields
                if field != REPRESENTATIVE_COLUMN
            }
            compact[REPRESENTATIVE_COLUMN] = rep_gene
            output_rows.append(compact)
            selection_rows.append(
                {
                    "filtered_component_id": component_id,
                    "representative_geneID": rep_gene,
                    "representative_sample": rep_sample,
                    "reference_sample": reference,
                    "used_reference_sample": used_reference,
                    "selection_pool_size": len(pool),
                    "selection_pool": ",".join(
                        f"{sample}|{gene}" for sample, gene in pool
                    ),
                    "random_seed": args.seed,
                }
            )

    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=output_fields,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(output_rows)

    selection_fields = [
        "filtered_component_id",
        "representative_geneID",
        "representative_sample",
        "reference_sample",
        "used_reference_sample",
        "selection_pool_size",
        "selection_pool",
        "random_seed",
    ]
    with args.selection_log.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=selection_fields,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(selection_rows)

    print(f"reference_sample: {reference}")
    print(f"random_seed: {args.seed}")
    print(f"component_rows: {len(output_rows)}")
    print(f"unique_genes: {len(seen_genes)}")
    print(f"output: {args.output}")


if __name__ == "__main__":
    main()
