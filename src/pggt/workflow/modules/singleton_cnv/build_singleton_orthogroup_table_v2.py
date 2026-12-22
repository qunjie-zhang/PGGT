#!/usr/bin/env python3
"""Compatibility helpers shared by the Miniprot-only singleton modules.

This module keeps only table, Pfam and dynamic family-classification helpers
imported by the V3/V4 Miniprot code.
"""

from __future__ import annotations

import csv
from collections import defaultdict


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


def split_genes(value):
    if not value or value == "NA":
        return []
    return [
        item.strip()
        for item in value.split(",")
        if item.strip() and item.strip() != "NA"
    ]


def sample_of(node):
    return node.split("|", 1)[0]


def read_component_table(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit(f"ERROR: empty component table: {path}")
        missing = META_COLUMNS - set(reader.fieldnames)
        if missing:
            raise SystemExit(
                "ERROR: component table lacks required columns: "
                f"{','.join(sorted(missing))}"
            )
        samples = [
            field for field in reader.fieldnames if field not in META_COLUMNS
        ]
        rows = list(reader)
    return reader.fieldnames, samples, rows


def read_singleton_genes(path):
    all_records = {}
    active_records = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "sample",
            "gene_id",
            "node_id",
            "filtered_component_id",
            "protein_found",
        }
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise SystemExit(f"ERROR: invalid singleton gene table: {path}")
        for row in reader:
            node = row["node_id"]
            if node in all_records:
                raise SystemExit(f"ERROR: duplicate singleton node: {node}")
            all_records[node] = row
            if row.get("protein_found") == "True":
                active_records[node] = row
    return all_records, active_records


def read_gene_id_map(path):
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
            original_to_output[original] = output
    return original_to_output


def read_structure(path, gene_id_map=None):
    result = {}
    original_to_output = read_gene_id_map(gene_id_map)
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            original_node = row.get("node_id") or (
                f'{row.get("sample", "")}|{row.get("gene_id", "")}'
            )
            node = original_to_output.get(original_node, original_node)
            if node and node != "|":
                remapped = row.copy()
                if "|" in node:
                    sample, gene_id = node.split("|", 1)
                    remapped["sample"] = sample
                    remapped["gene_id"] = gene_id
                    remapped["node_id"] = node
                result[node] = remapped
    return result


def read_pfam_scores(path):
    status = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            return status
        for row in reader:
            protein_id = row.get("protein_id", "")
            if protein_id:
                status[protein_id] = row.get("status", "NOT_SCANNED")
    return status


def read_pfam_domains(path):
    domains = defaultdict(set)
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "domains" not in reader.fieldnames:
            raise SystemExit(f"ERROR: Pfam score table lacks domains column: {path}")
        for row in reader:
            protein_id = row.get("protein_id", "")
            raw_domains = row.get("domains", "")
            if not protein_id or not raw_domains or raw_domains == "NA":
                continue
            domains[protein_id].update(
                domain for domain in raw_domains.split(",") if domain
            )
    return domains


def pfam_relation(left, right, domains, pfam_status):
    left_status = pfam_status.get(left, "NOT_SCANNED")
    right_status = pfam_status.get(right, "NOT_SCANNED")
    if left_status == "NOT_SCANNED" or right_status == "NOT_SCANNED":
        return "not_scanned"

    left_domains = domains.get(left, set())
    right_domains = domains.get(right, set())
    if left_domains and right_domains and not (left_domains & right_domains):
        return "conflict"
    if left_domains & right_domains:
        return "shared"
    if not left_domains and not right_domains:
        return "both_no_domain"
    return "one_side_domain"


def classify_group(by_sample, sample_count):
    multi_copy_samples = sum(
        len(genes) > 1 for genes in by_sample.values()
    )
    if multi_copy_samples == 0:
        if len(by_sample) == sample_count:
            return "singleton_ortholog_one_to_one_allele"
        return "singleton_ortholog_one_to_one_partial"
    if multi_copy_samples == 1:
        return "singleton_ortholog_one_to_many"
    return "singleton_ortholog_many_to_many"


def write_tsv(path, fields, rows, force):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and not force:
        raise SystemExit(
            f"ERROR: output exists; use --force to overwrite: {path}"
        )
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fields,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
