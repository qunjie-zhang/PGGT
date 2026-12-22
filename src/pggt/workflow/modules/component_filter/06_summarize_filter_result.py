#!/usr/bin/env python3
import argparse
import csv
from collections import Counter, defaultdict


def parse_args():
    parser = argparse.ArgumentParser(description="Summarize DIAMOND and structure filtered component results.")
    parser.add_argument("--members", required=True)
    parser.add_argument("--scores", required=True)
    parser.add_argument("--filtered-table", required=True)
    parser.add_argument("--out", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    raw_genes = Counter()
    with open(args.members, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            raw_genes[row["sample"]] += 1

    decisions = Counter()
    diamond_classes = Counter()
    structure_classes = Counter()
    with open(args.scores, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            decisions[row["final_decision"]] += 1
            diamond_classes[row["diamond_class"]] += 1
            structure_classes[row["structure_class"]] += 1

    component_classes = Counter()
    filtered_genes = Counter()
    total_components = 0
    max_component_size = 0
    with open(args.filtered_table, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        sample_cols = [
            col for col in reader.fieldnames
            if col not in {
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
        ]
        for row in reader:
            total_components += 1
            max_component_size = max(max_component_size, int(row["total_genes"]))
            component_classes[row["component_class"]] += 1
            for sample in sample_cols:
                if row[sample] != "NA":
                    filtered_genes[sample] += len(row[sample].split(","))

    with open(args.out, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "key", "value"])
        writer.writerow(["filtered_total_components", "ALL", total_components])
        writer.writerow(["filtered_max_component_size", "ALL", max_component_size])
        for sample in sorted(raw_genes):
            writer.writerow(["raw_gene_count", sample, raw_genes[sample]])
            writer.writerow(["filtered_gene_count", sample, filtered_genes[sample]])
        for key, value in sorted(decisions.items()):
            writer.writerow(["edge_final_decision", key, value])
        for key, value in sorted(diamond_classes.items()):
            writer.writerow(["diamond_class", key, value])
        for key, value in sorted(structure_classes.items()):
            writer.writerow(["structure_class", key, value])
        for key, value in sorted(component_classes.items()):
            writer.writerow(["component_class", key, value])


if __name__ == "__main__":
    main()
