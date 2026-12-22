#!/usr/bin/env python3
"""Validate PGGT component-table sample columns and gene conservation."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--samples", nargs="+", required=True)
    parser.add_argument("--label", default="table")
    parser.add_argument(
        "--compare",
        type=Path,
        help="Require exactly the same sample|gene set as this table",
    )
    parser.add_argument(
        "--gene-id-map",
        type=Path,
        help="Normalize output gene IDs back to original IDs before --compare",
    )
    return parser.parse_args()


def read_output_to_original(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}
    mapping = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample", "original_gene_id", "output_gene_id"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise SystemExit(f"ERROR: invalid gene ID mapping table: {path}")
        for row in reader:
            output = f"{row['sample']}|{row['output_gene_id']}"
            original = f"{row['sample']}|{row['original_gene_id']}"
            if output in mapping and mapping[output] != original:
                raise SystemExit(f"ERROR: conflicting output gene ID mapping: {output}")
            mapping[output] = original
    return mapping


def split_genes(value: str | None) -> list[str]:
    if not value or value == "NA":
        return []
    return [gene.strip() for gene in value.split(",") if gene.strip()]


def read_nodes(
    path: Path,
    samples: list[str],
    output_to_original: dict[str, str] | None = None,
) -> tuple[set[str], Counter[str], int]:
    if not path.is_file() or path.stat().st_size == 0:
        raise SystemExit(f"ERROR: missing or empty table: {path}")
    nodes: set[str] = set()
    classes: Counter[str] = Counter()
    row_count = 0
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit(f"ERROR: table has no header: {path}")
        missing = [sample for sample in samples if sample not in reader.fieldnames]
        if missing:
            raise SystemExit(
                f"ERROR: sample columns missing from {path}: {','.join(missing)}"
            )
        observed_sample_columns = [
            column
            for column in reader.fieldnames
            if column in set(samples)
        ]
        if observed_sample_columns != samples:
            raise SystemExit(
                "ERROR: sample-column order differs from --samples: "
                f"{observed_sample_columns} != {samples}"
            )
        for row_count, row in enumerate(reader, start=1):
            component_class = (row.get("component_class") or "unclassified").strip()
            classes[component_class] += 1
            for sample in samples:
                for gene in split_genes(row.get(sample)):
                    node = f"{sample}|{gene}"
                    if output_to_original:
                        if node not in output_to_original:
                            raise SystemExit(
                                f"ERROR: gene node is absent from ID mapping: {node}"
                            )
                        node = output_to_original[node]
                    if node in nodes:
                        raise SystemExit(
                            f"ERROR: duplicate gene node in {path}: {node}"
                        )
                    nodes.add(node)
    return nodes, classes, row_count


def main() -> None:
    args = parse_args()
    if len(args.samples) != len(set(args.samples)):
        raise SystemExit("ERROR: duplicate values in --samples")
    output_to_original = read_output_to_original(args.gene_id_map)
    nodes, classes, rows = read_nodes(
        args.table, args.samples, output_to_original
    )
    print(f"validation_label\t{args.label}")
    print(f"table\t{args.table}")
    print(f"rows\t{rows}")
    print(f"unique_gene_nodes\t{len(nodes)}")
    for component_class, count in sorted(classes.items()):
        print(f"component_class\t{component_class}\t{count}")
    if args.compare:
        reference_nodes, _reference_classes, _reference_rows = read_nodes(
            args.compare,
            args.samples,
        )
        missing = reference_nodes - nodes
        extra = nodes - reference_nodes
        if missing or extra:
            examples = sorted(missing)[:5] + sorted(extra)[:5]
            raise SystemExit(
                "ERROR: gene-node conservation failed: "
                f"missing={len(missing)}, extra={len(extra)}, "
                f"examples={','.join(examples)}"
            )
        print(f"gene_node_conservation\tPASS\t{len(nodes)}")


if __name__ == "__main__":
    main()
