#!/usr/bin/env python3
import argparse
import csv
import itertools
import os


META_COLUMNS = {"component_id", "total_genes", "species_count", "max_genes_per_species"}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Parse a no-reference component table into gene members and cross-sample candidate pairs."
    )
    parser.add_argument("--component-table", required=True)
    parser.add_argument("--out-members", required=True)
    parser.add_argument("--out-pairs", required=True)
    parser.add_argument("--out-samples", required=True)
    return parser.parse_args()


def split_genes(value):
    if value is None or value == "" or value == "NA":
        return []
    return [x for x in value.split(",") if x and x != "NA"]


def node_id(sample, gene):
    return f"{sample}|{gene}"


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(args.out_members)), exist_ok=True)

    with open(args.component_table, newline="") as handle, \
         open(args.out_members, "w", newline="") as members_out, \
         open(args.out_pairs, "w", newline="") as pairs_out:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit("ERROR: empty component table")

        samples = [x for x in reader.fieldnames if x not in META_COLUMNS]
        if len(samples) < 2:
            raise SystemExit("ERROR: cannot infer at least two sample columns from component table")

        member_writer = csv.writer(members_out, delimiter="\t", lineterminator="\n")
        pair_writer = csv.writer(pairs_out, delimiter="\t", lineterminator="\n")

        member_writer.writerow(["original_component_id", "sample", "gene_id", "node_id"])
        pair_writer.writerow(
            [
                "original_component_id",
                "sample_a",
                "gene_a",
                "node_a",
                "sample_b",
                "gene_b",
                "node_b",
            ]
        )

        seen_members = set()
        seen_pairs = set()
        for row in reader:
            component_id = row["component_id"]
            by_sample = {sample: split_genes(row.get(sample, "NA")) for sample in samples}

            for sample in samples:
                for gene in by_sample[sample]:
                    key = (component_id, sample, gene)
                    if key in seen_members:
                        continue
                    seen_members.add(key)
                    member_writer.writerow([component_id, sample, gene, node_id(sample, gene)])

            for sample_a, sample_b in itertools.combinations(samples, 2):
                for gene_a in by_sample[sample_a]:
                    for gene_b in by_sample[sample_b]:
                        node_a = node_id(sample_a, gene_a)
                        node_b = node_id(sample_b, gene_b)
                        key = (component_id, node_a, node_b)
                        if key in seen_pairs:
                            continue
                        seen_pairs.add(key)
                        pair_writer.writerow(
                            [component_id, sample_a, gene_a, node_a, sample_b, gene_b, node_b]
                        )

    with open(args.out_samples, "w", newline="") as handle:
        for sample in samples:
            handle.write(sample + "\n")


if __name__ == "__main__":
    main()
