#!/usr/bin/env python3
import argparse
import csv
import os
from collections import defaultdict


class DSU:
    def __init__(self):
        self.parent = {}
        self.rank = {}

    def add(self, x):
        if x not in self.parent:
            self.parent[x] = x
            self.rank[x] = 0

    def find(self, x):
        self.add(x)
        if self.parent[x] != x:
            self.parent[x] = self.find(self.parent[x])
        return self.parent[x]

    def union(self, a, b):
        ra = self.find(a)
        rb = self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if self.rank[ra] == self.rank[rb]:
            self.rank[ra] += 1


def parse_args():
    parser = argparse.ArgumentParser(description="Build filtered component table from kept edges.")
    parser.add_argument("--members", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--keep-edges", required=True)
    parser.add_argument("--out-table", required=True)
    parser.add_argument("--out-trace", required=True)
    return parser.parse_args()


def read_samples(path):
    with open(path) as handle:
        return [line.strip() for line in handle if line.strip()]


def split_node(node):
    sample, gene = node.split("|", 1)
    return sample, gene


def classify(
    total_genes,
    species_count,
    sample_count,
    max_genes_per_species,
    support_edge_count,
    mean_pident,
):
    if total_genes == 1:
        return "singleton"
    if species_count == sample_count and max_genes_per_species == 1:
        return "one_to_one_allele"
    if species_count >= 2 and max_genes_per_species == 1:
        return "one_to_one_partial"
    if max_genes_per_species > 1 and support_edge_count > 0 and mean_pident >= 80:
        return "one_to_many_supported"
    if max_genes_per_species > 1 and support_edge_count > 0:
        return "multi_gene_supported"
    return "unresolved"


def main():
    args = parse_args()
    samples = read_samples(args.samples)
    dsu = DSU()
    node_to_original = defaultdict(set)
    all_nodes = set()

    with open(args.members, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            node = row["node_id"]
            all_nodes.add(node)
            dsu.add(node)
            node_to_original[node].add(row["original_component_id"])

    kept_edges = []
    with open(args.keep_edges, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            a = row["node_a"]
            b = row["node_b"]
            if a in all_nodes and b in all_nodes:
                dsu.union(a, b)
                kept_edges.append(row)

    comp_nodes = defaultdict(list)
    for node in all_nodes:
        comp_nodes[dsu.find(node)].append(node)

    edge_by_comp = defaultdict(list)
    for row in kept_edges:
        root = dsu.find(row["node_a"])
        edge_by_comp[root].append(row)

    rows = []
    for root, nodes in comp_nodes.items():
        by_sample = {sample: [] for sample in samples}
        source_ids = set()
        for node in nodes:
            sample, gene = split_node(node)
            if sample in by_sample:
                by_sample[sample].append(gene)
            source_ids.update(node_to_original[node])
        for sample in samples:
            by_sample[sample].sort()
        total_genes = sum(len(v) for v in by_sample.values())
        species_count = sum(1 for v in by_sample.values() if v)
        max_genes_per_species = max((len(v) for v in by_sample.values()), default=0)
        edges = edge_by_comp[root]
        support_edge_count = len(edges)
        if edges:
            mean_pident = sum(float(e["pident"]) for e in edges) / len(edges)
            min_min_cov = min(float(e["min_cov"]) for e in edges)
        else:
            mean_pident = 0.0
            min_min_cov = 0.0
        component_class = classify(
            total_genes,
            species_count,
            len(samples),
            max_genes_per_species,
            support_edge_count,
            mean_pident,
        )
        rows.append(
            {
                "source_ids": ",".join(sorted(source_ids)),
                "total_genes": total_genes,
                "species_count": species_count,
                "max_genes_per_species": max_genes_per_species,
                "support_edge_count": support_edge_count,
                "mean_pident": mean_pident,
                "min_min_cov": min_min_cov,
                "component_class": component_class,
                "by_sample": by_sample,
            }
        )

    rows.sort(key=lambda r: (-r["total_genes"], r["source_ids"]))
    os.makedirs(os.path.dirname(os.path.abspath(args.out_table)), exist_ok=True)
    with open(args.out_table, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "filtered_component_id",
                "source_original_component_ids",
                "total_genes",
                "species_count",
                "max_genes_per_species",
                "support_edge_count",
                "mean_pident",
                "min_min_cov",
                "component_class",
            ]
            + samples
        )
        for idx, row in enumerate(rows, start=1):
            writer.writerow(
                [
                    f"filtered_component_{idx:07d}",
                    row["source_ids"],
                    row["total_genes"],
                    row["species_count"],
                    row["max_genes_per_species"],
                    row["support_edge_count"],
                    f"{row['mean_pident']:.3f}",
                    f"{row['min_min_cov']:.6f}",
                    row["component_class"],
                ]
                + [
                    ",".join(row["by_sample"][sample]) if row["by_sample"][sample] else "NA"
                    for sample in samples
                ]
            )

    original_to_filtered = defaultdict(set)
    for idx, row in enumerate(rows, start=1):
        filtered_id = f"filtered_component_{idx:07d}"
        for original_id in row["source_ids"].split(","):
            if original_id:
                original_to_filtered[original_id].add(filtered_id)

    with open(args.out_trace, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["original_component_id", "filtered_component_count", "filtered_component_ids"])
        for original_id in sorted(original_to_filtered):
            ids = sorted(original_to_filtered[original_id])
            writer.writerow([original_id, len(ids), ",".join(ids)])


if __name__ == "__main__":
    main()
