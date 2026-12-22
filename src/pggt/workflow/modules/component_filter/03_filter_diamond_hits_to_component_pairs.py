#!/usr/bin/env python3
import argparse
import contextlib
import csv
import os
import sys


def parse_args():
    parser = argparse.ArgumentParser(
        description="Keep DIAMOND hits that correspond to candidate gene pairs from the component table."
    )
    parser.add_argument("--candidate-pairs", required=True)
    parser.add_argument("--diamond-raw", required=True)
    parser.add_argument("--out", required=True)
    return parser.parse_args()


def split_node(node):
    sample, gene = node.split("|", 1)
    return sample, gene


def pair_key(a, b):
    return tuple(sorted((a, b)))


def to_float(x, default=0.0):
    try:
        return float(x)
    except ValueError:
        return default


def main():
    args = parse_args()
    candidates = {}
    with open(args.candidate_pairs, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            key = pair_key(row["node_a"], row["node_b"])
            candidates[key] = row

    best_directed = {}
    input_context = (
        contextlib.nullcontext(sys.stdin)
        if args.diamond_raw == "-"
        else open(args.diamond_raw, newline="")
    )
    with input_context as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if len(row) < 12:
                continue
            qseqid, sseqid = row[0], row[1]
            if qseqid == sseqid:
                continue
            try:
                q_sample, _q_gene = split_node(qseqid)
                s_sample, _s_gene = split_node(sseqid)
            except ValueError:
                continue
            if q_sample == s_sample:
                continue
            key = pair_key(qseqid, sseqid)
            if key not in candidates:
                continue
            bitscore = to_float(row[11])
            directed_key = (qseqid, sseqid)
            if directed_key not in best_directed or bitscore > best_directed[directed_key][11]:
                pident = to_float(row[2])
                length = to_float(row[3])
                qlen = to_float(row[4])
                slen = to_float(row[5])
                qcov = length / qlen if qlen > 0 else 0.0
                scov = length / slen if slen > 0 else 0.0
                min_cov = min(qcov, scov)
                length_ratio = min(qlen, slen) / max(qlen, slen) if max(qlen, slen) > 0 else 0.0
                best_directed[directed_key] = [
                    qseqid,
                    sseqid,
                    pident,
                    int(length),
                    int(qlen),
                    int(slen),
                    row[6],
                    row[7],
                    row[8],
                    row[9],
                    row[10],
                    bitscore,
                    qcov,
                    scov,
                    min_cov,
                    length_ratio,
                ]

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", newline="") as out:
        fieldnames = [
            "original_component_id",
            "sample_a",
            "gene_a",
            "node_a",
            "sample_b",
            "gene_b",
            "node_b",
            "qseqid",
            "sseqid",
            "pident",
            "alignment_length",
            "qlen",
            "slen",
            "qstart",
            "qend",
            "sstart",
            "send",
            "evalue",
            "bitscore",
            "qcov",
            "scov",
            "min_cov",
            "length_ratio",
        ]
        writer = csv.DictWriter(out, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for directed in sorted(best_directed):
            values = best_directed[directed]
            candidate = candidates[pair_key(values[0], values[1])]
            writer.writerow(
                {
                    **candidate,
                    "qseqid": values[0],
                    "sseqid": values[1],
                    "pident": f"{values[2]:.3f}",
                    "alignment_length": values[3],
                    "qlen": values[4],
                    "slen": values[5],
                    "qstart": values[6],
                    "qend": values[7],
                    "sstart": values[8],
                    "send": values[9],
                    "evalue": values[10],
                    "bitscore": f"{values[11]:.3f}",
                    "qcov": f"{values[12]:.6f}",
                    "scov": f"{values[13]:.6f}",
                    "min_cov": f"{values[14]:.6f}",
                    "length_ratio": f"{values[15]:.6f}",
                }
            )


if __name__ == "__main__":
    main()
