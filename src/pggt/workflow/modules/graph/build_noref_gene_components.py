#!/usr/bin/env python3
import argparse
import csv
import os
import re
from collections import Counter, defaultdict


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Build a no-reference all-species gene mapping table from pairwise "
            "QUERY__to__TARGET.txt.4 files."
        )
    )
    parser.add_argument("-i", "--input-dir", required=True, help="Directory containing SAMPLE_gene.txt and QUERY__to__TARGET.txt.4 files.")
    parser.add_argument("-s", "--samples", required=True, help='Sample names, e.g. "B73 EIL02 EIL08 EIL31 EIL37".')
    parser.add_argument("-o", "--output-prefix", required=True, help="Output prefix.")
    parser.add_argument("--multi-sep", default=",", help="Separator for multiple genes in one component cell. Default: comma.")
    return parser.parse_args()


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
            return False
        if self.rank[ra] < self.rank[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if self.rank[ra] == self.rank[rb]:
            self.rank[ra] += 1
        return True


def node(sample, gene):
    return f"{sample}|{gene}"


def split_node(x):
    sample, gene = x.split("|", 1)
    return sample, gene


def read_gene_nodes(input_dir, samples, dsu):
    sample_genes = {sample: [] for sample in samples}
    seen_by_sample = {sample: set() for sample in samples}

    for sample in samples:
        path = os.path.join(input_dir, f"{sample}_gene.txt")
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            raise SystemExit(f"ERROR: missing or empty gene file: {path}")
        with open(path, newline="") as handle:
            for line_no, row in enumerate(csv.reader(handle, delimiter="\t"), start=1):
                if len(row) < 5:
                    continue
                gene = row[4]
                if not gene or gene == "NA":
                    continue
                if gene not in seen_by_sample[sample]:
                    seen_by_sample[sample].add(gene)
                    sample_genes[sample].append(gene)
                    dsu.add(node(sample, gene))
    return sample_genes


def parse_pair_filename(path, valid_samples):
    base = os.path.basename(path)
    m = re.match(r"(.+)__to__(.+)\.txt\.4$", base)
    if not m:
        return None
    query, target = m.group(1), m.group(2)
    if query not in valid_samples or target not in valid_samples:
        return None
    return query, target


def read_pair_edges(input_dir, samples, dsu):
    valid_samples = set(samples)
    edge_rows = []
    pair_file_stats = []
    edge_seen = set()

    for base in sorted(os.listdir(input_dir)):
        path = os.path.join(input_dir, base)
        parsed = parse_pair_filename(path, valid_samples)
        if parsed is None:
            continue
        query, target = parsed
        raw_rows = 0
        added_edges = 0
        duplicate_edges = 0

        with open(path, newline="") as handle:
            for line_no, row in enumerate(csv.reader(handle, delimiter="\t"), start=1):
                raw_rows += 1
                if len(row) < 12:
                    continue
                target_gene = row[4]
                query_gene = row[11]
                if not target_gene or not query_gene or target_gene == "NA" or query_gene == "NA":
                    continue

                a = node(target, target_gene)
                b = node(query, query_gene)
                dsu.add(a)
                dsu.add(b)
                dsu.union(a, b)

                key = tuple(sorted([a, b]))
                if key in edge_seen:
                    duplicate_edges += 1
                    continue
                edge_seen.add(key)
                added_edges += 1
                edge_rows.append(
                    {
                        "sample_a": target,
                        "gene_a": target_gene,
                        "sample_b": query,
                        "gene_b": query_gene,
                        "query_sample": query,
                        "target_sample": target,
                        "source_file": base,
                        "source_line": line_no,
                    }
                )

        pair_file_stats.append(
            {
                "query_sample": query,
                "target_sample": target,
                "source_file": base,
                "raw_rows": raw_rows,
                "unique_edges_added": added_edges,
                "duplicate_edges": duplicate_edges,
            }
        )

    return edge_rows, pair_file_stats


def build_components(dsu):
    comp_nodes = defaultdict(list)
    for x in dsu.parent:
        comp_nodes[dsu.find(x)].append(x)
    return comp_nodes


def component_sort_key(item):
    _root, nodes = item
    samples = []
    genes = []
    for x in nodes:
        sample, gene = split_node(x)
        samples.append(sample)
        genes.append(gene)
    return (-len(nodes), min(samples), min(genes))


def write_component_table(path, comp_nodes, samples, multi_sep):
    rows = []
    for idx, (_root, nodes) in enumerate(sorted(comp_nodes.items(), key=component_sort_key), start=1):
        by_sample = {sample: [] for sample in samples}
        for x in nodes:
            sample, gene = split_node(x)
            if sample in by_sample:
                by_sample[sample].append(gene)
        for sample in samples:
            by_sample[sample].sort()
        total_genes = sum(len(v) for v in by_sample.values())
        species_count = sum(1 for v in by_sample.values() if v)
        max_genes_per_species = max((len(v) for v in by_sample.values()), default=0)
        component_id = f"component_{idx:07d}"
        rows.append((component_id, total_genes, species_count, max_genes_per_species, by_sample))

    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["component_id", "total_genes", "species_count", "max_genes_per_species"] + samples)
        for component_id, total_genes, species_count, max_genes_per_species, by_sample in rows:
            writer.writerow(
                [
                    component_id,
                    total_genes,
                    species_count,
                    max_genes_per_species,
                ]
                + [multi_sep.join(by_sample[sample]) if by_sample[sample] else "NA" for sample in samples]
            )
    return rows


def write_edges(path, edge_rows):
    with open(path, "w", newline="") as handle:
        fieldnames = ["sample_a", "gene_a", "sample_b", "gene_b", "query_sample", "target_sample", "source_file", "source_line"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(edge_rows)


def write_pair_file_stats(path, pair_file_stats):
    with open(path, "w", newline="") as handle:
        fieldnames = ["query_sample", "target_sample", "source_file", "raw_rows", "unique_edges_added", "duplicate_edges"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(pair_file_stats)


def write_summary(path, samples, sample_genes, component_rows, edge_rows):
    component_size_dist = Counter()
    species_count_dist = Counter()
    per_sample_in_multispecies = Counter()
    per_sample_total = {sample: len(sample_genes[sample]) for sample in samples}

    for _component_id, total_genes, species_count, _max_genes_per_species, by_sample in component_rows:
        component_size_dist[total_genes] += 1
        species_count_dist[species_count] += 1
        if species_count >= 2:
            for sample in samples:
                per_sample_in_multispecies[sample] += len(by_sample[sample])

    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "sample", "value"])
        writer.writerow(["total_components", "ALL", len(component_rows)])
        writer.writerow(["total_unique_edges", "ALL", len(edge_rows)])
        for sample in samples:
            writer.writerow(["total_genes", sample, per_sample_total[sample]])
            writer.writerow(["genes_in_multispecies_components", sample, per_sample_in_multispecies[sample]])
        for size in sorted(component_size_dist):
            writer.writerow(["component_size_distribution", str(size), component_size_dist[size]])
        for count in sorted(species_count_dist):
            writer.writerow(["species_count_distribution", str(count), species_count_dist[count]])


def main():
    args = parse_args()
    samples = args.samples.split()
    input_dir = os.path.abspath(args.input_dir)
    output_prefix = os.path.abspath(args.output_prefix)

    dsu = DSU()
    sample_genes = read_gene_nodes(input_dir, samples, dsu)
    edge_rows, pair_file_stats = read_pair_edges(input_dir, samples, dsu)
    comp_nodes = build_components(dsu)

    component_table = output_prefix + ".all_gene_component_table.txt"
    edge_table = output_prefix + ".pair_edges.tsv"
    pair_stats_table = output_prefix + ".pair_file_stats.tsv"
    summary_table = output_prefix + ".summary.tsv"

    component_rows = write_component_table(component_table, comp_nodes, samples, args.multi_sep)
    write_edges(edge_table, edge_rows)
    write_pair_file_stats(pair_stats_table, pair_file_stats)
    write_summary(summary_table, samples, sample_genes, component_rows, edge_rows)

    print(f"Component table: {component_table}")
    print(f"Pair edge table: {edge_table}")
    print(f"Pair file stats: {pair_stats_table}")
    print(f"Summary table: {summary_table}")


if __name__ == "__main__":
    main()
