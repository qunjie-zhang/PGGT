#!/usr/bin/env python3
import argparse
import csv
import math
import os
from collections import defaultdict


def parse_args():
    parser = argparse.ArgumentParser(description="Score candidate edges using DIAMOND and gene structure evidence.")
    parser.add_argument("--candidate-pairs", required=True)
    parser.add_argument("--diamond-candidates", required=True)
    parser.add_argument("--structure", required=True)
    parser.add_argument("--out-scores", required=True)
    parser.add_argument("--out-keep", required=True)
    parser.add_argument("--out-reject", required=True)
    parser.add_argument("--strong-pident", type=float, default=85.0)
    parser.add_argument("--strong-min-cov", type=float, default=0.80)
    parser.add_argument("--strong-length-ratio", type=float, default=0.70)
    parser.add_argument("--moderate-pident", type=float, default=80.0)
    parser.add_argument("--moderate-min-cov", type=float, default=0.70)
    parser.add_argument("--moderate-length-ratio", type=float, default=0.50)
    parser.add_argument("--weak-pident", type=float, default=50.0)
    parser.add_argument("--weak-min-cov", type=float, default=0.30)
    parser.add_argument("--best-score-ratio", type=float, default=0.90)
    parser.add_argument("--structure-protein-ratio", type=float, default=0.50)
    parser.add_argument("--structure-cds-ratio", type=float, default=0.50)
    return parser.parse_args()


def pair_key(a, b):
    return tuple(sorted((a, b)))


def f(row, key, default=0.0):
    try:
        return float(row.get(key, default))
    except (TypeError, ValueError):
        return default


def ratio(a, b):
    a = float(a)
    b = float(b)
    if a <= 0 or b <= 0:
        return 0.0
    return min(a, b) / max(a, b)


def read_structure(path):
    data = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            data[row["node_id"]] = row
    return data


def read_candidates(path):
    rows = []
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


def read_diamond(path):
    best_directed = {}
    best_undirected = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            q = row["qseqid"]
            s = row["sseqid"]
            bitscore = f(row, "bitscore")
            directed_key = (row["original_component_id"], q, s)
            if directed_key not in best_directed or bitscore > f(best_directed[directed_key], "bitscore"):
                best_directed[directed_key] = row
            undirected_key = (row["original_component_id"],) + pair_key(q, s)
            if undirected_key not in best_undirected or bitscore > f(best_undirected[undirected_key], "bitscore"):
                best_undirected[undirected_key] = row
    return best_directed, best_undirected


def calc_directed_best(candidate_rows, best_directed):
    best = {}
    for row in candidate_rows:
        comp = row["original_component_id"]
        a = row["node_a"]
        b = row["node_b"]
        for q, s in [(a, b), (b, a)]:
            hit = best_directed.get((comp, q, s))
            score = f(hit, "bitscore") if hit else 0.0
            key = (comp, q, s.split("|", 1)[0])
            if key not in best or score > best[key]:
                best[key] = score
    return best


def classify_diamond(hit, rbh, query_ratio, subject_ratio, args):
    if hit is None:
        return "no_hit"
    pident = f(hit, "pident")
    min_cov = f(hit, "min_cov")
    length_ratio = f(hit, "length_ratio")
    reciprocal_or_close = rbh or (query_ratio >= args.best_score_ratio and subject_ratio >= args.best_score_ratio)
    if (
        pident >= args.strong_pident
        and min_cov >= args.strong_min_cov
        and length_ratio >= args.strong_length_ratio
        and rbh
    ):
        return "strong"
    if (
        pident >= args.moderate_pident
        and min_cov >= args.moderate_min_cov
        and length_ratio >= args.moderate_length_ratio
        and reciprocal_or_close
    ):
        return "moderate"
    if pident >= args.weak_pident and min_cov >= args.weak_min_cov:
        return "weak"
    return "no_hit"


def classify_structure(sa, sb, args):
    if not sa or not sb:
        return "missing", {}
    metrics = {
        "gene_length_ratio": ratio(sa.get("gene_length", 0), sb.get("gene_length", 0)),
        "cds_length_ratio": ratio(sa.get("cds_total_length", 0), sb.get("cds_total_length", 0)),
        "protein_length_ratio": ratio(sa.get("protein_length", 0), sb.get("protein_length", 0)),
        "exon_count_diff": abs(int(sa.get("exon_count", 0)) - int(sb.get("exon_count", 0))),
        "cds_exon_count_diff": abs(int(sa.get("cds_exon_count", 0)) - int(sb.get("cds_exon_count", 0))),
    }
    max_exons = max(int(sa.get("exon_count", 0)), int(sb.get("exon_count", 0)))
    consistent_exon_diff = max(2, 0.3 * max_exons)
    acceptable_exon_diff = max(3, 0.5 * max_exons)
    if (
        metrics["protein_length_ratio"] >= 0.70
        and metrics["cds_length_ratio"] >= 0.70
        and metrics["exon_count_diff"] <= consistent_exon_diff
    ):
        return "consistent", metrics
    if (
        metrics["protein_length_ratio"] >= args.structure_protein_ratio
        and metrics["cds_length_ratio"] >= args.structure_cds_ratio
        and metrics["exon_count_diff"] <= acceptable_exon_diff
    ):
        return "acceptable", metrics
    return "conflict", metrics


def decision(diamond_class, structure_class):
    if diamond_class == "strong" and structure_class in {"consistent", "acceptable", "missing"}:
        return "keep_high_confidence", "NA"
    if diamond_class == "moderate" and structure_class in {"consistent", "acceptable"}:
        return "keep_probable", "NA"
    if diamond_class in {"weak", "no_hit"}:
        return "reject_low_similarity", diamond_class
    if structure_class == "conflict":
        return "reject_structure_conflict", structure_class
    return "reject_not_reciprocal_or_low_rank", f"{diamond_class};{structure_class}"


def main():
    args = parse_args()
    structure = read_structure(args.structure)
    candidate_rows = read_candidates(args.candidate_pairs)
    best_directed, best_undirected = read_diamond(args.diamond_candidates)
    directed_best = calc_directed_best(candidate_rows, best_directed)

    os.makedirs(os.path.dirname(os.path.abspath(args.out_scores)), exist_ok=True)
    fieldnames = [
        "original_component_id",
        "node_a",
        "node_b",
        "sample_a",
        "gene_a",
        "sample_b",
        "gene_b",
        "pident",
        "alignment_length",
        "qlen",
        "slen",
        "qcov",
        "scov",
        "min_cov",
        "length_ratio",
        "evalue",
        "bitscore",
        "rbh_within_component",
        "query_best_score_ratio",
        "subject_best_score_ratio",
        "diamond_class",
        "gene_length_ratio",
        "cds_length_ratio",
        "protein_length_ratio",
        "exon_count_diff",
        "cds_exon_count_diff",
        "structure_class",
        "final_decision",
        "reject_reason",
    ]

    with open(args.out_scores, "w", newline="") as scores_out, \
         open(args.out_keep, "w", newline="") as keep_out, \
         open(args.out_reject, "w", newline="") as reject_out:
        score_writer = csv.DictWriter(scores_out, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        keep_writer = csv.DictWriter(keep_out, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        reject_writer = csv.DictWriter(reject_out, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        score_writer.writeheader()
        keep_writer.writeheader()
        reject_writer.writeheader()

        for candidate in candidate_rows:
            comp = candidate["original_component_id"]
            a = candidate["node_a"]
            b = candidate["node_b"]
            sample_a = candidate["sample_a"]
            sample_b = candidate["sample_b"]
            hit = best_undirected.get((comp,) + pair_key(a, b))
            hit_ab = best_directed.get((comp, a, b))
            hit_ba = best_directed.get((comp, b, a))

            best_a_to_b_sample = directed_best.get((comp, a, sample_b), 0.0)
            best_b_to_a_sample = directed_best.get((comp, b, sample_a), 0.0)
            score_ab = f(hit_ab, "bitscore") if hit_ab else 0.0
            score_ba = f(hit_ba, "bitscore") if hit_ba else 0.0
            query_ratio = score_ab / best_a_to_b_sample if best_a_to_b_sample > 0 else 0.0
            subject_ratio = score_ba / best_b_to_a_sample if best_b_to_a_sample > 0 else 0.0
            rbh = query_ratio >= 0.999999 and subject_ratio >= 0.999999

            diamond_class = classify_diamond(hit, rbh, query_ratio, subject_ratio, args)
            structure_class, sm = classify_structure(structure.get(a), structure.get(b), args)
            final_decision, reject_reason = decision(diamond_class, structure_class)

            out_row = {
                "original_component_id": comp,
                "node_a": a,
                "node_b": b,
                "sample_a": sample_a,
                "gene_a": candidate["gene_a"],
                "sample_b": sample_b,
                "gene_b": candidate["gene_b"],
                "pident": hit.get("pident", "0") if hit else "0",
                "alignment_length": hit.get("alignment_length", "0") if hit else "0",
                "qlen": hit.get("qlen", "0") if hit else "0",
                "slen": hit.get("slen", "0") if hit else "0",
                "qcov": hit.get("qcov", "0") if hit else "0",
                "scov": hit.get("scov", "0") if hit else "0",
                "min_cov": hit.get("min_cov", "0") if hit else "0",
                "length_ratio": hit.get("length_ratio", "0") if hit else "0",
                "evalue": hit.get("evalue", "NA") if hit else "NA",
                "bitscore": hit.get("bitscore", "0") if hit else "0",
                "rbh_within_component": "YES" if rbh else "NO",
                "query_best_score_ratio": f"{query_ratio:.6f}",
                "subject_best_score_ratio": f"{subject_ratio:.6f}",
                "diamond_class": diamond_class,
                "gene_length_ratio": f"{sm.get('gene_length_ratio', 0.0):.6f}",
                "cds_length_ratio": f"{sm.get('cds_length_ratio', 0.0):.6f}",
                "protein_length_ratio": f"{sm.get('protein_length_ratio', 0.0):.6f}",
                "exon_count_diff": sm.get("exon_count_diff", "NA"),
                "cds_exon_count_diff": sm.get("cds_exon_count_diff", "NA"),
                "structure_class": structure_class,
                "final_decision": final_decision,
                "reject_reason": reject_reason,
            }
            score_writer.writerow(out_row)
            if final_decision.startswith("keep_"):
                keep_writer.writerow(out_row)
            else:
                reject_writer.writerow(out_row)


if __name__ == "__main__":
    main()
