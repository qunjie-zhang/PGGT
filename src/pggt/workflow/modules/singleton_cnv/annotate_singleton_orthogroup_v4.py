#!/usr/bin/env python3
"""Add Miniprot provenance and projected unannotated loci to V5 reports."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--groups", type=Path, required=True)
    parser.add_argument("--gene-mapping", type=Path, required=True)
    parser.add_argument("--accepted-edges", type=Path, required=True)
    parser.add_argument("--edge-provenance", type=Path, required=True)
    parser.add_argument("--unannotated-loci", type=Path, required=True)
    parser.add_argument("--unannotated-links", type=Path, required=True)
    parser.add_argument("--out-accepted-edge-provenance", type=Path, required=True)
    parser.add_argument("--out-family-summary", type=Path, required=True)
    parser.add_argument("--out-locus-assignments", type=Path, required=True)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def read_rows(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames or [], list(reader)


def write_rows(path, fields, rows, force):
    if path.exists() and not force:
        raise SystemExit(f"ERROR: output exists; use --force: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=fields,
            lineterminator="\n", extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def pair_key(left, right):
    return tuple(sorted((left, right)))


def main():
    args = parse_args()
    inputs = [
        args.groups, args.gene_mapping, args.accepted_edges,
        args.edge_provenance, args.unannotated_loci,
        args.unannotated_links,
    ]
    for path in inputs:
        if not path.is_file():
            raise SystemExit(f"ERROR: input does not exist: {path}")

    group_fields, groups = read_rows(args.groups)
    _, mappings = read_rows(args.gene_mapping)
    edge_fields, accepted = read_rows(args.accepted_edges)
    provenance_fields, provenance = read_rows(args.edge_provenance)
    _, loci = read_rows(args.unannotated_loci)
    _, links = read_rows(args.unannotated_links)

    node_family = {row["node_id"]: row["family_id"] for row in mappings}
    provenance_by_pair = {
        pair_key(row["node_a"], row["node_b"]): row for row in provenance
    }
    accepted_enriched = []
    family_evidence = defaultdict(Counter)
    for edge in accepted:
        support = provenance_by_pair.get(
            pair_key(edge["node_a"], edge["node_b"])
        )
        source = support["evidence_source"] if support else "unknown"
        exact_pass = support.get("miniprot_pass", "NA") if support else "NA"
        copy_set_pass = (
            support.get("miniprot_copy_set_pass", "NA")
            if support else "NA"
        )
        accepted_enriched.append({
            **edge,
            "joint_evidence_source": source,
            "miniprot_pass": exact_pass,
            "miniprot_pident": support.get("miniprot_pident", "NA") if support else "NA",
            "miniprot_copy_set_pass": copy_set_pass,
            "miniprot_copy_set_id": (
                support.get("miniprot_copy_set_id", "NA")
                if support else "NA"
            ),
        })
        if exact_pass == "YES":
            family_evidence[edge["family_id"]]["miniprot_exact_pair"] += 1
        if copy_set_pass == "YES":
            family_evidence[edge["family_id"]]["miniprot_copy_set"] += 1
        if exact_pass != "YES" and copy_set_pass != "YES":
            family_evidence[edge["family_id"]]["unknown"] += 1

    locus_by_id = {row["locus_id"]: row for row in loci}
    locus_queries = defaultdict(set)
    for row in links:
        locus_queries[row["locus_id"]].add(row["query_node"])
    assignments = []
    family_loci = defaultdict(Counter)
    for locus_id in sorted(locus_by_id):
        locus = locus_by_id[locus_id]
        family_counts = Counter(
            node_family[query]
            for query in locus_queries[locus_id]
            if query in node_family
        )
        if not family_counts:
            status = "no_grouped_query_support"
            assigned = "NA"
            support = 0
        else:
            ranked = family_counts.most_common()
            assigned, support = ranked[0]
            tied = len(ranked) > 1 and ranked[1][1] == support
            if tied:
                status = "ambiguous_family_tie"
                assigned = "NA"
            else:
                source_samples = {
                    query.split("|", 1)[0]
                    for query in locus_queries[locus_id]
                    if node_family.get(query) == assigned
                }
                status = (
                    "high_confidence_multi_sample"
                    if len(source_samples) >= 2
                    else "provisional_single_sample"
                )
        if assigned != "NA":
            family_loci[assigned][status] += 1
        assignments.append({
            **locus,
            "assigned_family_id": assigned,
            "assignment_status": status,
            "assigned_family_query_count": support,
            "supported_family_counts": ";".join(
                f"{family}:{count}"
                for family, count in family_counts.most_common()
            ) or "NA",
        })

    extended_fields = group_fields + [
        "miniprot_exact_pair_edge_count", "miniprot_copy_set_edge_count",
        "unknown_source_edge_count",
        "projected_locus_high_confidence_count",
        "projected_locus_provisional_count",
    ]
    extended_groups = []
    for group in groups:
        family = group["family_id"]
        evidence = family_evidence[family]
        locus_counts = family_loci[family]
        extended_groups.append({
            **group,
            "miniprot_exact_pair_edge_count": evidence["miniprot_exact_pair"],
            "miniprot_copy_set_edge_count": evidence["miniprot_copy_set"],
            "unknown_source_edge_count": evidence["unknown"],
            "projected_locus_high_confidence_count": (
                locus_counts["high_confidence_multi_sample"]
            ),
            "projected_locus_provisional_count": (
                locus_counts["provisional_single_sample"]
            ),
        })

    enriched_edge_fields = edge_fields + [
        "joint_evidence_source", "miniprot_pass", "miniprot_pident",
        "miniprot_copy_set_pass", "miniprot_copy_set_id",
    ]
    assignment_fields = list(loci[0].keys()) if loci else [
        "locus_id", "target_sample", "chr", "start", "end", "strand",
        "anchor_block", "support_query_count", "support_source_sample_count",
        "source_samples", "best_identity", "best_query_coverage",
        "max_alignment_score", "support_queries",
    ]
    assignment_fields += [
        "assigned_family_id", "assignment_status",
        "assigned_family_query_count", "supported_family_counts",
    ]
    write_rows(
        args.out_accepted_edge_provenance, enriched_edge_fields,
        accepted_enriched, args.force,
    )
    write_rows(args.out_family_summary, extended_fields, extended_groups, args.force)
    write_rows(
        args.out_locus_assignments, assignment_fields, assignments, args.force
    )
    print(f"accepted_edges_annotated: {len(accepted_enriched)}")
    print(f"families_annotated: {len(extended_groups)}")
    print(f"projected_loci_assessed: {len(assignments)}")
    print(
        "high_confidence_projected_loci: "
        f"{sum(row['assignment_status'] == 'high_confidence_multi_sample' for row in assignments)}"
    )


if __name__ == "__main__":
    main()
