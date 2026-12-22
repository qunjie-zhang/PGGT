#!/usr/bin/env python3
"""Build synteny-anchored, chromosome- and strand-constrained singleton orthogroups."""

from __future__ import annotations

import argparse
import bisect
import csv
import importlib.util
import statistics
import sys
from collections import defaultdict
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
V2_SCRIPT = SCRIPT_DIR / "build_singleton_orthogroup_table_v2.py"


def load_v2_module():
    spec = importlib.util.spec_from_file_location(
        "build_singleton_orthogroup_table_v2_module",
        V2_SCRIPT,
    )
    if spec is None or spec.loader is None:
        raise SystemExit(f"ERROR: cannot load V2 helper module: {V2_SCRIPT}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


v2 = load_v2_module()


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-table", type=Path, required=True)
    parser.add_argument("--structure", type=Path, required=True)
    parser.add_argument("--gene-id-map", type=Path)
    parser.add_argument("--singleton-genes", type=Path, required=True)
    parser.add_argument(
        "--reciprocal-pairs",
        type=Path,
        required=True,
        help="Synthetic reciprocal exact-pair miniprot evidence",
    )
    parser.add_argument("--miniprot-copy-set-edges", type=Path)
    parser.add_argument("--pfam-scores", type=Path, required=True)
    parser.add_argument("--out-table", type=Path, required=True)
    parser.add_argument("--out-groups", type=Path, required=True)
    parser.add_argument("--out-gene-mapping", type=Path, required=True)
    parser.add_argument("--out-edges", type=Path, required=True)
    parser.add_argument("--out-rejected", type=Path, required=True)
    parser.add_argument("--out-unassigned", type=Path, required=True)
    parser.add_argument("--min-pident", type=float, default=85.0)
    parser.add_argument("--min-min-cov", type=float, default=0.70)
    parser.add_argument("--min-length-ratio", type=float, default=0.50)
    parser.add_argument("--best-score-ratio", type=float, default=0.90)
    parser.add_argument("--min-species", type=int, default=2)
    parser.add_argument("--large-group-size", type=int, default=50)
    parser.add_argument("--family-id-prefix", default="singleton_orthogroup_v3")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def midpoint(info):
    return (int(info["start"]) + int(info["end"])) // 2


def merge_intervals(intervals):
    merged = []
    for start, end in sorted(intervals):
        if start > end:
            start, end = end, start
        if not merged or start > merged[-1][1] + 1:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return sum(end - start + 1 for start, end in merged)


def build_anchor_index(component_rows, samples, structure):
    """Index one_to_one_allele components as ordered synteny anchors."""

    anchors = defaultdict(list)
    anchor_rows = 0
    for row in component_rows:
        if row.get("component_class") != "one_to_one_allele":
            continue
        anchor_id = row["filtered_component_id"]
        valid = True
        parsed = []
        for sample in samples:
            genes = v2.split_genes(row.get(sample, "NA"))
            if len(genes) != 1:
                valid = False
                break
            node = f"{sample}|{genes[0]}"
            info = structure.get(node)
            if not info or info.get("chr") in {"", "NA", None}:
                valid = False
                break
            try:
                position = midpoint(info)
            except (KeyError, TypeError, ValueError):
                valid = False
                break
            parsed.append((sample, info["chr"], position, anchor_id))
        if not valid:
            continue
        anchor_rows += 1
        for item in parsed:
            anchors[(item[0], item[1])].append((item[2], item[3]))

    index = {}
    for key, values in anchors.items():
        values.sort()
        index[key] = {
            "positions": [item[0] for item in values],
            "ids": [item[1] for item in values],
        }
    return index, anchor_rows


def assign_anchor_blocks(nodes, structure, anchor_index):
    blocks = {}
    for node in nodes:
        info = structure.get(node)
        if not info:
            blocks[node] = None
            continue
        sample = v2.sample_of(node)
        chrom = info.get("chr")
        entry = anchor_index.get((sample, chrom))
        if not entry:
            blocks[node] = None
            continue
        try:
            position = midpoint(info)
        except (KeyError, TypeError, ValueError):
            blocks[node] = None
            continue
        insertion = bisect.bisect_left(entry["positions"], position)
        left_anchor = entry["ids"][insertion - 1] if insertion > 0 else "CHR_START"
        right_anchor = (
            entry["ids"][insertion]
            if insertion < len(entry["ids"])
            else "CHR_END"
        )
        blocks[node] = {
            "left_anchor": left_anchor,
            "right_anchor": right_anchor,
            "block_id": f"{left_anchor}>{right_anchor}",
        }
    return blocks


def aggregate_hsps(hsps, args):
    if not hsps:
        return None
    first = hsps[0]
    qlen = first["qlen"]
    slen = first["slen"]
    query_aligned = merge_intervals(
        [(hit["qstart"], hit["qend"]) for hit in hsps]
    )
    subject_aligned = merge_intervals(
        [(hit["sstart"], hit["send"]) for hit in hsps]
    )
    total_hsp_length = sum(hit["length"] for hit in hsps)
    weighted_pident = (
        sum(hit["pident"] * hit["length"] for hit in hsps) / total_hsp_length
        if total_hsp_length else 0.0
    )
    qcov = query_aligned / qlen if qlen else 0.0
    scov = subject_aligned / slen if slen else 0.0
    hit = {
        "query": first["query"],
        "subject": first["subject"],
        "pident": weighted_pident,
        "alignment_length": total_hsp_length,
        "query_aligned_aa": query_aligned,
        "subject_aligned_aa": subject_aligned,
        "qlen": qlen,
        "slen": slen,
        "qcov": qcov,
        "scov": scov,
        "min_cov": min(qcov, scov),
        "length_ratio": min(qlen, slen) / max(qlen, slen) if max(qlen, slen) else 0.0,
        "evalue": min(hit["evalue"] for hit in hsps),
        "bitscore": sum(hit["bitscore"] for hit in hsps),
        "hsp_count": len(hsps),
    }
    if not (
        hit["pident"] >= args.min_pident
        and hit["min_cov"] >= args.min_min_cov
        and hit["length_ratio"] >= args.min_length_ratio
    ):
        return None
    return hit


def read_reciprocal_pairs(path, nodes, args):
    """Read synthetic exact-pair Miniprot records in BLAST-like columns."""

    pair_hits = defaultdict(dict)
    raw_cross_hsps = 0
    directed_pairs = 0
    threshold_pairs = 0
    current_key = None
    current_hsps = []

    def finish_pair():
        nonlocal directed_pairs, threshold_pairs
        if not current_hsps:
            return
        directed_pairs += 1
        hit = aggregate_hsps(current_hsps, args)
        if hit is None:
            return
        threshold_pairs += 1
        key = tuple(sorted((hit["query"], hit["subject"])))
        previous = pair_hits[key].get(hit["query"])
        if previous is None or hit["bitscore"] > previous["bitscore"]:
            pair_hits[key][hit["query"]] = hit

    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            query, subject = fields[0], fields[1]
            if query == subject or query not in nodes or subject not in nodes:
                continue
            if v2.sample_of(query) == v2.sample_of(subject):
                continue
            try:
                hsp = {
                    "query": query,
                    "subject": subject,
                    "pident": float(fields[2]),
                    "length": int(fields[3]),
                    "qlen": int(fields[4]),
                    "slen": int(fields[5]),
                    "qstart": int(fields[6]),
                    "qend": int(fields[7]),
                    "sstart": int(fields[8]),
                    "send": int(fields[9]),
                    "evalue": float(fields[10]),
                    "bitscore": float(fields[11]),
                }
            except ValueError:
                continue
            raw_cross_hsps += 1
            directed_key = (query, subject)
            if current_key is not None and directed_key != current_key:
                finish_pair()
                current_hsps = []
            current_key = directed_key
            current_hsps.append(hsp)
    finish_pair()
    return pair_hits, raw_cross_hsps, directed_pairs, threshold_pairs


def edge_from_pair(key, directions, pfam_state, structure, blocks):
    left, right = key
    left_hit = directions.get(left)
    right_hit = directions.get(right)
    representative = max(directions.values(), key=lambda hit: hit["bitscore"])
    if representative["query"] == left:
        left_cov = representative["qcov"]
        right_cov = representative["scov"]
    else:
        left_cov = representative["scov"]
        right_cov = representative["qcov"]
    left_info = structure.get(left)
    right_info = structure.get(right)
    left_block = blocks.get(left) or {}
    right_block = blocks.get(right) or {}
    return {
        "node_a": left,
        "node_b": right,
        "sample_a": v2.sample_of(left),
        "sample_b": v2.sample_of(right),
        "chr_a": left_info.get("chr", "NA") if left_info else "NA",
        "strand_a": left_info.get("strand", "NA") if left_info else "NA",
        "midpoint_a": midpoint(left_info) if left_info else "NA",
        "chr_b": right_info.get("chr", "NA") if right_info else "NA",
        "strand_b": right_info.get("strand", "NA") if right_info else "NA",
        "midpoint_b": midpoint(right_info) if right_info else "NA",
        "anchor_left_a": left_block.get("left_anchor", "NA"),
        "anchor_right_a": left_block.get("right_anchor", "NA"),
        "anchor_left_b": right_block.get("left_anchor", "NA"),
        "anchor_right_b": right_block.get("right_anchor", "NA"),
        "anchor_block_a": left_block.get("block_id", "NA"),
        "anchor_block_b": right_block.get("block_id", "NA"),
        "pident": representative["pident"],
        "alignment_length": representative["alignment_length"],
        "query_aligned_aa": representative["query_aligned_aa"],
        "subject_aligned_aa": representative["subject_aligned_aa"],
        "hsp_count": representative["hsp_count"],
        "node_a_cov": left_cov,
        "node_b_cov": right_cov,
        "min_cov": representative["min_cov"],
        "length_ratio": representative["length_ratio"],
        "evalue": representative["evalue"],
        "bitscore": representative["bitscore"],
        "bitscore_a_to_b": left_hit["bitscore"] if left_hit else 0.0,
        "bitscore_b_to_a": right_hit["bitscore"] if right_hit else 0.0,
        "pfam_relation": pfam_state,
        "edge_type": "miniprot_exact_pair",
        "copy_set_id": "NA",
        "anchor_relation": (
            "same_anchor_block"
            if left_block.get("block_id") == right_block.get("block_id")
            else "different_anchor_block"
        ),
    }


def reject_edge(edge, reason):
    edge.update({
        "best_ratio_a": edge.get("best_ratio_a", 0.0),
        "best_ratio_b": edge.get("best_ratio_b", 0.0),
        "reciprocal_best": edge.get("reciprocal_best", "NO"),
        "evidence_level": "reject",
        "merge_action": "reject",
        "decision": "reject",
        "reject_reason": reason,
    })
    return edge


def read_miniprot_copy_set_edges(path, nodes, pfam_status, domains,
                                  structure, blocks):
    if path is None:
        return []
    edges = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"copy_set_id", "node_a", "node_b", "pident",
                    "min_query_coverage", "exact_pair_reciprocal"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(
                "ERROR: miniprot copy-set edge table lacks columns: "
                + ",".join(sorted(missing))
            )
        for row in reader:
            left, right = row["node_a"], row["node_b"]
            if left not in nodes or right not in nodes or left == right:
                continue
            left_info, right_info = structure[left], structure[right]
            left_block, right_block = blocks[left], blocks[right]
            pident = float(row["pident"])
            coverage = float(row["min_query_coverage"])
            score_left = float(row.get("score_a_to_b", 0.0) or 0.0)
            score_right = float(row.get("score_b_to_a", 0.0) or 0.0)
            ratio_left = float(row.get("best_ratio_a_to_b", 0.0) or 0.0)
            ratio_right = float(row.get("best_ratio_b_to_a", 0.0) or 0.0)
            left_length = int(left_info["protein_length"])
            right_length = int(right_info["protein_length"])
            edges.append({
                "node_a": left, "node_b": right,
                "sample_a": v2.sample_of(left),
                "sample_b": v2.sample_of(right),
                "chr_a": left_info["chr"], "strand_a": left_info["strand"],
                "midpoint_a": midpoint(left_info),
                "chr_b": right_info["chr"], "strand_b": right_info["strand"],
                "midpoint_b": midpoint(right_info),
                "anchor_left_a": left_block["left_anchor"],
                "anchor_right_a": left_block["right_anchor"],
                "anchor_left_b": right_block["left_anchor"],
                "anchor_right_b": right_block["right_anchor"],
                "anchor_block_a": left_block["block_id"],
                "anchor_block_b": right_block["block_id"],
                "pident": pident,
                "alignment_length": max(1, round(min(left_length, right_length) * coverage)),
                "query_aligned_aa": max(1, round(left_length * coverage)),
                "subject_aligned_aa": max(1, round(right_length * coverage)),
                "hsp_count": 1,
                "node_a_cov": coverage, "node_b_cov": coverage,
                "min_cov": coverage,
                "length_ratio": min(left_length, right_length) / max(left_length, right_length),
                "evalue": 0.0,
                "bitscore": max(score_left, score_right),
                "bitscore_a_to_b": score_left,
                "bitscore_b_to_a": score_right,
                "best_ratio_a": ratio_left, "best_ratio_b": ratio_right,
                "reciprocal_best": row["exact_pair_reciprocal"],
                "pfam_relation": v2.pfam_relation(left, right, domains, pfam_status),
                "evidence_level": "miniprot_copy_set",
                "edge_type": "Miniprot-copy-set",
                "copy_set_id": row["copy_set_id"],
                "anchor_relation": row.get("anchor_relation", "NA"),
            })
    return edges


def members_metrics(members, structure):
    by_sample = defaultdict(list)
    chromosomes = set()
    strands = set()
    for node in members:
        info = structure[node]
        by_sample[v2.sample_of(node)].append(info)
        chromosomes.add(info["chr"])
        strands.add(info["strand"])
    within_spans = {}
    representatives = {}
    for sample, records in by_sample.items():
        if len(records) == 1:
            within_spans[sample] = 0
        else:
            within_spans[sample] = (
                max(int(record["end"]) for record in records)
                - min(int(record["start"]) for record in records)
            )
        representatives[sample] = statistics.median(
            midpoint(record) for record in records
        )
    cross_spread = (
        max(representatives.values()) - min(representatives.values())
        if len(representatives) > 1 else 0
    )
    return {
        "by_sample": by_sample,
        "chromosomes": chromosomes,
        "strands": strands,
        "within_spans": within_spans,
        "max_within_span": max(within_spans.values(), default=0),
        "representatives": representatives,
        "cross_spread": cross_spread,
    }


class ConstrainedDSU:
    def __init__(self, nodes, structure, blocks, args):
        self.parent = {node: node for node in nodes}
        self.members = {node: {node} for node in nodes}
        self.structure = structure
        self.blocks = blocks
        self.args = args

    def find(self, node):
        if self.parent[node] != node:
            self.parent[node] = self.find(self.parent[node])
        return self.parent[node]

    def check_members(self, members, relaxed_copy_set=False):
        metrics = members_metrics(members, self.structure)
        if len(metrics["chromosomes"]) != 1:
            return False, "merge_chromosome_conflict"
        if len(metrics["strands"]) != 1:
            return False, "merge_strand_conflict"
        if relaxed_copy_set:
            return True, "PASS"
        if any(not self.blocks.get(node) for node in members):
            return False, "merge_missing_anchor_block"
        block_ids = {self.blocks[node]["block_id"] for node in members}
        if len(block_ids) != 1:
            return False, "merge_anchor_block_conflict"
        return True, "PASS"

    def union_if_allowed(self, left, right, relaxed_copy_set=False):
        left_root = self.find(left)
        right_root = self.find(right)
        if left_root == right_root:
            return True, "within_existing_group"
        combined = self.members[left_root] | self.members[right_root]
        keep, reason = self.check_members(combined, relaxed_copy_set)
        if not keep:
            return False, reason
        if (len(self.members[left_root]), left_root) < (
            len(self.members[right_root]),
            right_root,
        ):
            left_root, right_root = right_root, left_root
        self.parent[right_root] = left_root
        self.members[left_root] |= self.members[right_root]
        del self.members[right_root]
        return True, "merge_groups"


def edge_priority(edge):
    level = {
        "high_confidence": 3,
        "strong": 2,
        "probable_co_ortholog": 1,
    }[edge["evidence_level"]]
    return (
        level,
        min(edge["best_ratio_a"], edge["best_ratio_b"]),
        edge["bitscore_a_to_b"] + edge["bitscore_b_to_a"],
        edge["pident"],
        edge["min_cov"],
        edge["node_a"],
        edge["node_b"],
    )


def main():
    args = parse_args()
    if not 0 <= args.min_pident <= 100:
        raise SystemExit("ERROR: --min-pident must be in [0, 100]")
    if not 0 <= args.min_min_cov <= 1:
        raise SystemExit("ERROR: --min-min-cov must be in [0, 1]")
    if not 0 <= args.min_length_ratio <= 1:
        raise SystemExit("ERROR: --min-length-ratio must be in [0, 1]")
    if not 0 < args.best_score_ratio <= 1:
        raise SystemExit("ERROR: --best-score-ratio must be in (0, 1]")
    if args.min_species < 2:
        raise SystemExit("ERROR: --min-species must be at least 2")
    if args.large_group_size < 2:
        raise SystemExit("ERROR: --large-group-size must be at least 2")

    input_paths = [
        args.component_table,
        args.structure,
        args.singleton_genes,
        args.reciprocal_pairs,
        args.pfam_scores,
        V2_SCRIPT,
    ]
    if args.miniprot_copy_set_edges is not None:
        input_paths.append(args.miniprot_copy_set_edges)
    for path in input_paths:
        if not path.is_file():
            raise SystemExit(f"ERROR: input file does not exist: {path}")
    output_paths = [
        args.out_table,
        args.out_groups,
        args.out_gene_mapping,
        args.out_edges,
        args.out_rejected,
        args.out_unassigned,
    ]
    for path in output_paths:
        if path.exists() and not args.force:
            raise SystemExit(f"ERROR: output exists; use --force to overwrite: {path}")

    fieldnames, samples, component_rows = v2.read_component_table(args.component_table)
    if args.min_species > len(samples):
        raise SystemExit(
            f"ERROR: --min-species ({args.min_species}) exceeds "
            f"the number of samples ({len(samples)})"
        )
    all_singletons, active_singletons = v2.read_singleton_genes(args.singleton_genes)
    nodes = set(active_singletons)
    structure = v2.read_structure(args.structure, args.gene_id_map)
    missing_structure = nodes - set(structure)
    if missing_structure:
        raise SystemExit(
            f"ERROR: {len(missing_structure)} singleton proteins lack structure records"
        )

    anchor_index, anchor_rows = build_anchor_index(
        component_rows,
        samples,
        structure,
    )
    if anchor_rows == 0:
        raise SystemExit("ERROR: no usable one_to_one_allele synteny anchors")
    blocks = assign_anchor_blocks(nodes, structure, anchor_index)
    nodes_without_blocks = {node for node in nodes if not blocks.get(node)}
    if nodes_without_blocks:
        raise SystemExit(
            f"ERROR: {len(nodes_without_blocks)} singleton genes lack anchor blocks"
        )

    pfam_status = v2.read_pfam_scores(args.pfam_scores)
    domains = v2.read_pfam_domains(args.pfam_scores)
    copy_set_edges = read_miniprot_copy_set_edges(
        args.miniprot_copy_set_edges, nodes, pfam_status, domains,
        structure, blocks,
    )
    pair_hits, raw_records, directed_pairs, threshold_pairs = read_reciprocal_pairs(
        args.reciprocal_pairs,
        nodes,
        args,
    )

    best_to_sample = {}
    eligible_edges = []
    rejected_edges = []
    for key, directions in pair_hits.items():
        pfam_state = v2.pfam_relation(
            key[0],
            key[1],
            domains,
            pfam_status,
        )
        edge = edge_from_pair(
            key,
            directions,
            pfam_state,
            structure,
            blocks,
        )
        if edge["chr_a"] != edge["chr_b"]:
            rejected_edges.append(reject_edge(edge, "different_chr"))
            continue
        if edge["strand_a"] != edge["strand_b"]:
            rejected_edges.append(reject_edge(edge, "different_strand"))
            continue
        if edge["anchor_block_a"] != edge["anchor_block_b"]:
            rejected_edges.append(reject_edge(edge, "different_anchor_block"))
            continue
        if pfam_state == "conflict":
            rejected_edges.append(reject_edge(edge, "pfam_conflict"))
            continue
        if len(directions) < 2:
            rejected_edges.append(
                reject_edge(edge, "missing_reciprocal_miniprot_hit")
            )
            continue
        eligible_edges.append(edge)
        left_best_key = (edge["node_a"], edge["sample_b"])
        right_best_key = (edge["node_b"], edge["sample_a"])
        best_to_sample[left_best_key] = max(
            best_to_sample.get(left_best_key, 0.0),
            edge["bitscore_a_to_b"],
        )
        best_to_sample[right_best_key] = max(
            best_to_sample.get(right_best_key, 0.0),
            edge["bitscore_b_to_a"],
        )

    near_best_edges = []
    for edge in eligible_edges:
        best_a = best_to_sample[(edge["node_a"], edge["sample_b"])]
        best_b = best_to_sample[(edge["node_b"], edge["sample_a"])]
        ratio_a = edge["bitscore_a_to_b"] / best_a if best_a else 0.0
        ratio_b = edge["bitscore_b_to_a"] / best_b if best_b else 0.0
        reciprocal_best = ratio_a >= 0.999999 and ratio_b >= 0.999999
        edge["best_ratio_a"] = ratio_a
        edge["best_ratio_b"] = ratio_b
        edge["reciprocal_best"] = "YES" if reciprocal_best else "NO"
        if ratio_a < args.best_score_ratio or ratio_b < args.best_score_ratio:
            rejected_edges.append(
                reject_edge(edge, "not_reciprocal_near_best")
            )
            continue
        if reciprocal_best and edge["pfam_relation"] == "shared":
            edge["evidence_level"] = "high_confidence"
        elif reciprocal_best:
            edge["evidence_level"] = "strong"
        else:
            edge["evidence_level"] = "probable_co_ortholog"
        near_best_edges.append(edge)

    constrained = ConstrainedDSU(nodes, structure, blocks, args)
    accepted_edges = []
    for edge in sorted(near_best_edges, key=edge_priority, reverse=True):
        keep, action = constrained.union_if_allowed(edge["node_a"], edge["node_b"])
        if not keep:
            rejected_edges.append(reject_edge(edge, action))
            continue
        edge.update({
            "merge_action": action,
            "decision": "keep",
            "reject_reason": "NA",
        })
        accepted_edges.append(edge)

    # Standard reciprocal-pair groups are built first.  Set-level reciprocal
    # Miniprot edges may then bridge anchor blocks; chromosome, strand and Pfam
    # conflict remain hard constraints.
    accepted_by_pair = {
        tuple(sorted((edge["node_a"], edge["node_b"]))): edge
        for edge in accepted_edges
    }
    accepted_copy_set_edges = 0
    for edge in sorted(
        copy_set_edges,
        key=lambda row: (row["copy_set_id"], row["node_a"], row["node_b"]),
    ):
        if edge["pfam_relation"] == "conflict":
            rejected_edges.append(reject_edge(edge, "pfam_conflict"))
            continue
        keep, action = constrained.union_if_allowed(
            edge["node_a"], edge["node_b"], relaxed_copy_set=True
        )
        if not keep:
            rejected_edges.append(reject_edge(edge, action))
            continue
        pair = tuple(sorted((edge["node_a"], edge["node_b"])))
        previous = accepted_by_pair.get(pair)
        if previous is not None:
            previous["edge_type"] = "miniprot_exact_pair+Miniprot-copy-set"
            previous["copy_set_id"] = edge["copy_set_id"]
            previous["anchor_relation"] = edge["anchor_relation"]
        else:
            edge.update({
                "merge_action": action,
                "decision": "keep",
                "reject_reason": "NA",
            })
            accepted_edges.append(edge)
            accepted_by_pair[pair] = edge
        accepted_copy_set_edges += 1

    raw_groups = defaultdict(list)
    for node in nodes:
        raw_groups[constrained.find(node)].append(node)
    groups = []
    for members in raw_groups.values():
        members = sorted(members)
        if len({v2.sample_of(node) for node in members}) >= args.min_species:
            member_set = set(members)
            has_copy_set = any(
                "Miniprot-copy-set" in edge.get("edge_type", "")
                and edge["node_a"] in member_set
                and edge["node_b"] in member_set
                for edge in accepted_edges
            )
            keep, reason = constrained.check_members(
                member_set, relaxed_copy_set=has_copy_set
            )
            if not keep:
                raise SystemExit(
                    f"ERROR: final group constraint check failed: {reason}"
                )
            groups.append(members)
    groups.sort(key=lambda members: (min(members), len(members)))

    node_to_group_key = {
        node: members[0]
        for members in groups
        for node in members
    }
    edges_by_group = defaultdict(list)
    for edge in accepted_edges:
        group_key = node_to_group_key.get(edge["node_a"])
        if group_key is not None:
            edges_by_group[group_key].append(edge)

    node_to_row = {}
    for row in component_rows:
        if row.get("component_class") != "singleton":
            continue
        present = [
            f"{sample}|{gene}"
            for sample in samples
            for gene in v2.split_genes(row.get(sample, "NA"))
        ]
        if len(present) != 1:
            raise SystemExit(
                "ERROR: singleton component does not contain exactly one gene: "
                f'{row.get("filtered_component_id", "NA")}'
            )
        if present[0] in node_to_row:
            raise SystemExit(f"ERROR: duplicate singleton gene: {present[0]}")
        node_to_row[present[0]] = row
    missing_component_rows = nodes - set(node_to_row)
    if missing_component_rows:
        raise SystemExit(
            "ERROR: active singleton genes are absent from singleton component rows: "
            f"{len(missing_component_rows)}"
        )

    family_rows = []
    group_rows = []
    mapping_rows = []
    final_edge_rows = []
    used_nodes = set()

    for family_index, members in enumerate(groups, start=1):
        family_id = f"{args.family_id_prefix}_{family_index:07d}"
        used_nodes.update(members)
        by_sample_genes = defaultdict(list)
        source_ids = set()
        for node in members:
            sample, gene_id = node.split("|", 1)
            by_sample_genes[sample].append(gene_id)
            source_ids.update(
                v2.split_genes(
                    node_to_row[node].get("source_original_component_ids", "")
                )
            )
        for sample in by_sample_genes:
            by_sample_genes[sample].sort()

        member_edges = edges_by_group[members[0]]
        has_copy_set = any(
            "Miniprot-copy-set" in edge.get("edge_type", "")
            for edge in member_edges
        )
        family_class = (
            "Miniprot-copy-set"
            if has_copy_set else v2.classify_group(by_sample_genes, len(samples))
        )
        metrics = members_metrics(members, structure)
        group_blocks = sorted({blocks[node]["block_id"] for node in members})
        if len(group_blocks) == 1:
            group_anchor_left = blocks[members[0]]["left_anchor"]
            group_anchor_right = blocks[members[0]]["right_anchor"]
            group_anchor_block = group_blocks[0]
        else:
            group_anchor_left = "MULTIPLE"
            group_anchor_right = "MULTIPLE"
            group_anchor_block = ",".join(group_blocks)
        group_chromosome = next(iter(metrics["chromosomes"]))
        group_strand = next(iter(metrics["strands"]))

        for node in members:
            sample, gene_id = node.split("|", 1)
            info = structure[node]
            mapping_rows.append({
                "family_id": family_id,
                "family_class": family_class,
                "sample": sample,
                "gene_id": gene_id,
                "node_id": node,
                "chr": info["chr"],
                "start": info["start"],
                "end": info["end"],
                "strand": info["strand"],
                "midpoint": midpoint(info),
                "anchor_left": blocks[node]["left_anchor"],
                "anchor_right": blocks[node]["right_anchor"],
                "anchor_block": blocks[node]["block_id"],
                "old_filtered_component_id": node_to_row[node]["filtered_component_id"],
                "pfam_status": pfam_status.get(node, "NOT_SCANNED"),
            })
        for edge in member_edges:
            final_edge_rows.append({"family_id": family_id, **edge})

        possible_cross_edges = sum(
            len(by_sample_genes.get(left, []))
            * len(by_sample_genes.get(right, []))
            for index, left in enumerate(samples)
            for right in samples[index + 1:]
        )
        edge_density = (
            len(member_edges) / possible_cross_edges
            if possible_cross_edges else 0.0
        )
        qc_flags = []
        if len(members) >= args.large_group_size:
            qc_flags.append("large_group")
        if edge_density < 0.20:
            qc_flags.append("low_edge_density")
        qc_flag = ",".join(qc_flags) if qc_flags else "PASS"
        copy_profile = ";".join(
            f"{sample}:{len(by_sample_genes.get(sample, []))}"
            for sample in samples
        )
        within_profile = ";".join(
            f"{sample}:{metrics['within_spans'].get(sample, 0)}"
            for sample in samples
        )
        group_rows.append({
            "family_id": family_id,
            "family_class": family_class,
            "chromosome": group_chromosome,
            "strand": group_strand,
            "anchor_left": group_anchor_left,
            "anchor_right": group_anchor_right,
            "anchor_block": group_anchor_block,
            "total_genes": len(members),
            "species_count": len(by_sample_genes),
            "max_genes_per_species": max(map(len, by_sample_genes.values())),
            "multi_copy_species_count": sum(
                len(genes) > 1 for genes in by_sample_genes.values()
            ),
            "copy_number_profile": copy_profile,
            "within_sample_span_profile_bp": within_profile,
            "max_within_sample_span_bp": metrics["max_within_span"],
            "cross_sample_position_spread_bp": int(metrics["cross_spread"]),
            "support_edge_count": len(member_edges),
            "reciprocal_best_edge_count": sum(
                edge["reciprocal_best"] == "YES" for edge in member_edges
            ),
            "shared_pfam_edge_count": sum(
                edge["pfam_relation"] == "shared" for edge in member_edges
            ),
            "edge_density": f"{edge_density:.6f}",
            "mean_pident": (
                f"{sum(edge['pident'] for edge in member_edges) / len(member_edges):.3f}"
                if member_edges else "0.000"
            ),
            "min_min_cov": (
                f"{min(edge['min_cov'] for edge in member_edges):.6f}"
                if member_edges else "0.000000"
            ),
            "qc_flag": qc_flag,
            "genes": ",".join(members),
        })

        family_row = {field: "NA" for field in fieldnames}
        family_row.update({
            "filtered_component_id": family_id,
            "source_original_component_ids": ",".join(sorted(source_ids)),
            "total_genes": str(len(members)),
            "species_count": str(len(by_sample_genes)),
            "max_genes_per_species": str(max(map(len, by_sample_genes.values()))),
            "support_edge_count": str(len(member_edges)),
            "mean_pident": (
                f"{sum(edge['pident'] for edge in member_edges) / len(member_edges):.3f}"
                if member_edges else "0.000"
            ),
            "min_min_cov": (
                f"{min(edge['min_cov'] for edge in member_edges):.6f}"
                if member_edges else "0.000000"
            ),
            "component_class": family_class,
        })
        for sample in samples:
            family_row[sample] = (
                ",".join(by_sample_genes.get(sample, [])) or "NA"
            )
        family_rows.append(family_row)

    output_rows = []
    for row in component_rows:
        node = None
        if row.get("component_class") == "singleton":
            present = [
                f"{sample}|{gene}"
                for sample in samples
                for gene in v2.split_genes(row.get(sample, "NA"))
            ]
            if len(present) == 1:
                node = present[0]
        if node in used_nodes:
            continue
        output_rows.append(row)
    output_rows.extend(family_rows)
    output_rows.sort(
        key=lambda row: (
            row.get("component_class", "").startswith("singleton_ortholog_"),
            row["filtered_component_id"],
        )
    )

    unassigned_rows = []
    for node, record in sorted(all_singletons.items()):
        if node in used_nodes:
            continue
        if record.get("protein_found") != "True":
            reason = "missing_protein"
        elif not blocks.get(node):
            reason = "missing_anchor_block"
        else:
            reason = "no_accepted_synteny_chr_strand_constrained_edge"
        info = structure.get(node, {})
        block = blocks.get(node) or {}
        unassigned_rows.append({
            "sample": record["sample"],
            "gene_id": record["gene_id"],
            "node_id": node,
            "old_filtered_component_id": record["filtered_component_id"],
            "protein_found": record["protein_found"],
            "pfam_status": pfam_status.get(node, "NOT_SCANNED"),
            "chr": info.get("chr", "NA"),
            "start": info.get("start", "NA"),
            "end": info.get("end", "NA"),
            "strand": info.get("strand", "NA"),
            "anchor_left": block.get("left_anchor", "NA"),
            "anchor_right": block.get("right_anchor", "NA"),
            "anchor_block": block.get("block_id", "NA"),
            "reason": reason,
        })

    edge_fields = [
        "family_id", "node_a", "node_b", "sample_a", "sample_b",
        "chr_a", "strand_a", "midpoint_a",
        "chr_b", "strand_b", "midpoint_b",
        "anchor_left_a", "anchor_right_a", "anchor_block_a",
        "anchor_left_b", "anchor_right_b", "anchor_block_b",
        "pident", "alignment_length", "query_aligned_aa",
        "subject_aligned_aa", "hsp_count", "node_a_cov", "node_b_cov",
        "min_cov", "length_ratio", "evalue", "bitscore",
        "bitscore_a_to_b", "bitscore_b_to_a",
        "best_ratio_a", "best_ratio_b", "reciprocal_best",
        "pfam_relation", "evidence_level", "merge_action",
        "edge_type", "copy_set_id", "anchor_relation",
        "decision", "reject_reason",
    ]
    group_fields = [
        "family_id", "family_class", "chromosome", "strand",
        "anchor_left", "anchor_right", "anchor_block",
        "total_genes", "species_count", "max_genes_per_species",
        "multi_copy_species_count", "copy_number_profile",
        "within_sample_span_profile_bp", "max_within_sample_span_bp",
        "cross_sample_position_spread_bp", "support_edge_count",
        "reciprocal_best_edge_count", "shared_pfam_edge_count",
        "edge_density", "mean_pident", "min_min_cov", "qc_flag", "genes",
    ]
    mapping_fields = [
        "family_id", "family_class", "sample", "gene_id", "node_id",
        "chr", "start", "end", "strand", "midpoint",
        "anchor_left", "anchor_right", "anchor_block",
        "old_filtered_component_id", "pfam_status",
    ]
    unassigned_fields = [
        "sample", "gene_id", "node_id", "old_filtered_component_id",
        "protein_found", "pfam_status", "chr", "start", "end", "strand",
        "anchor_left", "anchor_right", "anchor_block", "reason",
    ]

    v2.write_tsv(args.out_table, fieldnames, output_rows, args.force)
    v2.write_tsv(args.out_groups, group_fields, group_rows, args.force)
    v2.write_tsv(args.out_gene_mapping, mapping_fields, mapping_rows, args.force)
    v2.write_tsv(args.out_edges, edge_fields, final_edge_rows, args.force)
    v2.write_tsv(
        args.out_rejected,
        edge_fields[1:],
        rejected_edges,
        args.force,
    )
    v2.write_tsv(
        args.out_unassigned,
        unassigned_fields,
        unassigned_rows,
        args.force,
    )

    print(f"one_to_one_anchor_rows: {anchor_rows}")
    print(f"singleton_total: {len(all_singletons)}")
    print(f"singleton_with_protein: {len(active_singletons)}")
    print(f"singleton_with_anchor_block: {len(nodes) - len(nodes_without_blocks)}")
    print(f"miniprot_exact_pair_records: {raw_records}")
    print(f"miniprot_exact_pair_directed_pairs: {directed_pairs}")
    print(f"miniprot_exact_pair_threshold_pairs: {threshold_pairs}")
    print(f"candidate_undirected_pairs: {len(pair_hits)}")
    print(f"near_best_edges_before_chr_strand_clustering: {len(near_best_edges)}")
    print(f"accepted_ortholog_edges: {len(accepted_edges)}")
    print(f"input_miniprot_copy_set_edges: {len(copy_set_edges)}")
    print(f"accepted_miniprot_copy_set_edges: {accepted_copy_set_edges}")
    print(f"rejected_candidate_edges: {len(rejected_edges)}")
    print(f"orthogroups: {len(group_rows)}")
    print(f"grouped_singleton_genes: {len(used_nodes)}")
    print(f"unassigned_singleton_genes: {len(unassigned_rows)}")
    print(f"output_rows: {len(output_rows)}")
    print(f"out_table: {args.out_table}")


if __name__ == "__main__":
    main()
