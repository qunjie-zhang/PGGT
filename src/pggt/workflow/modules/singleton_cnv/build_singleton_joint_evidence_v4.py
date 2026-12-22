#!/usr/bin/env python3
"""Build exact-pair and set-level reciprocal miniprot evidence."""

from __future__ import annotations

import argparse
import bisect
import csv
import importlib.util
import multiprocessing
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
V3_SCRIPT = SCRIPT_DIR / "build_singleton_orthogroup_table_v3.py"


def load_v3():
    spec = importlib.util.spec_from_file_location("singleton_v3_module", V3_SCRIPT)
    if spec is None or spec.loader is None:
        raise SystemExit(f"ERROR: cannot load V3 helper: {V3_SCRIPT}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


v3 = load_v3()
v2 = v3.v2
PAF_WORKER_CONTEXT = None


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-table", type=Path, required=True)
    parser.add_argument("--structure", type=Path, required=True)
    parser.add_argument("--gene-id-map", type=Path)
    parser.add_argument("--singleton-genes", type=Path, required=True)
    parser.add_argument(
        "--miniprot-paf", action="append", required=True,
        help="TARGET_SAMPLE=PAF; provide one file for every sample",
    )
    parser.add_argument("--out-unified-pairs", type=Path, required=True)
    parser.add_argument("--out-edge-provenance", type=Path, required=True)
    parser.add_argument("--out-miniprot-copy-set-edges", type=Path, required=True)
    parser.add_argument("--out-annotated-projections", type=Path, required=True)
    parser.add_argument("--out-non-singleton-projections", type=Path, required=True)
    parser.add_argument("--out-unannotated-loci", type=Path, required=True)
    parser.add_argument("--out-unannotated-links", type=Path, required=True)
    parser.add_argument("--out-summary", type=Path, required=True)
    parser.add_argument("--min-pident", type=float, default=85.0)
    parser.add_argument("--min-min-cov", type=float, default=0.70)
    parser.add_argument("--min-length-ratio", type=float, default=0.50)
    parser.add_argument("--best-score-ratio", type=float, default=0.90)
    parser.add_argument("--min-gene-overlap", type=float, default=0.50)
    parser.add_argument("--max-frameshifts", type=int, default=0)
    parser.add_argument("--max-stop-codons", type=int, default=0)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def parse_sample_paths(values):
    result = {}
    for value in values:
        if "=" not in value:
            raise SystemExit(f"ERROR: invalid --miniprot-paf value: {value}")
        sample, path = value.split("=", 1)
        if sample in result:
            raise SystemExit(f"ERROR: duplicate miniprot target sample: {sample}")
        result[sample] = Path(path)
    return result


def tags_from_paf(fields):
    tags = {}
    for item in fields[12:]:
        parts = item.split(":", 2)
        if len(parts) == 3:
            tags[parts[0]] = parts[2]
    return tags


class GeneIntervalIndex:
    def __init__(self, structure):
        grouped = defaultdict(list)
        for node, info in structure.items():
            try:
                start = int(info["start"]) - 1
                end = int(info["end"])
            except (KeyError, TypeError, ValueError):
                continue
            key = (v2.sample_of(node), info.get("chr"), info.get("strand"))
            grouped[key].append((start, end, node))
        self.data = {}
        for key, records in grouped.items():
            records.sort()
            prefix = []
            maximum = -1
            for _, end, _ in records:
                maximum = max(maximum, end)
                prefix.append(maximum)
            self.data[key] = {
                "records": records,
                "starts": [record[0] for record in records],
                "prefix": prefix,
            }

    def best_overlap(self, sample, chrom, strand, start, end, minimum):
        entry = self.data.get((sample, chrom, strand))
        if not entry:
            return None, 0.0, 0
        index = bisect.bisect_left(entry["starts"], end)
        best = None
        best_key = (0.0, 0)
        i = index - 1
        while i >= 0 and entry["prefix"][i] > start:
            gene_start, gene_end, node = entry["records"][i]
            overlap = max(0, min(end, gene_end) - max(start, gene_start))
            if overlap:
                fraction = overlap / min(end - start, gene_end - gene_start)
                key = (fraction, overlap)
                if key > best_key:
                    best_key = key
                    best = node
            i -= 1
        if best_key[0] < minimum:
            return None, best_key[0], best_key[1]
        return best, best_key[0], best_key[1]


def component_classes(rows, samples):
    result = {}
    for row in rows:
        for sample in samples:
            for gene in v2.split_genes(row.get(sample, "NA")):
                result[f"{sample}|{gene}"] = row.get("component_class", "NA")
    return result


def anchor_at(sample, chrom, position, anchor_index):
    entry = anchor_index.get((sample, chrom))
    if not entry:
        return None
    insertion = bisect.bisect_left(entry["positions"], position)
    left = entry["ids"][insertion - 1] if insertion else "CHR_START"
    right = entry["ids"][insertion] if insertion < len(entry["ids"]) else "CHR_END"
    return {
        "left_anchor": left,
        "right_anchor": right,
        "block_id": f"{left}>{right}",
    }


def projection_row(hit):
    fields = [
        "query_node", "source_sample", "target_sample", "target_node",
        "target_component_class", "target_chr", "target_start", "target_end",
        "target_strand", "query_length_aa", "query_start_aa", "query_end_aa",
        "query_coverage", "identity", "alignment_score", "frameshifts",
        "stop_codons", "gene_overlap_fraction", "gene_overlap_bp",
        "query_anchor_block", "target_anchor_block", "synteny_compatible",
        "best_score_ratio", "copy_set_eligible",
    ]
    return fields, {field: hit.get(field, "NA") for field in fields}


def read_miniprot(sample_paths, samples, nodes, structure, blocks, anchor_index,
                   node_class, args):
    interval_index = GeneIntervalIndex(structure)
    best_target_score = defaultdict(float)
    projections = {}
    non_singleton = {}
    unannotated = []
    counters = defaultdict(int)

    for target_sample, path in sample_paths.items():
        with path.open() as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 12 or fields[5] == "*":
                    counters["miniprot_malformed_or_unmapped"] += 1
                    continue
                query = fields[0]
                if query not in nodes:
                    continue
                source = v2.sample_of(query)
                if source == target_sample:
                    continue
                try:
                    qlen = int(fields[1])
                    qstart = int(fields[2])
                    qend = int(fields[3])
                    chrom = fields[5]
                    tstart = int(fields[7])
                    tend = int(fields[8])
                    matches = int(fields[9])
                    aligned = int(fields[10])
                except ValueError:
                    counters["miniprot_malformed_or_unmapped"] += 1
                    continue
                if chrom.startswith(f"{target_sample}_"):
                    chrom = chrom[len(target_sample) + 1:]
                tags = tags_from_paf(fields)
                score = float(tags.get("AS", matches))
                frameshifts = int(tags.get("fs", 0))
                stops = int(tags.get("st", 0))
                qcov = (qend - qstart) / qlen if qlen else 0.0
                identity = matches / aligned if aligned else 0.0
                counters["miniprot_raw_alignments"] += 1
                if (
                    qcov < args.min_min_cov
                    or identity * 100 < args.min_pident
                    or frameshifts > args.max_frameshifts
                    or stops > args.max_stop_codons
                ):
                    counters["miniprot_quality_rejected"] += 1
                    continue
                best_target_score[(query, target_sample)] = max(
                    best_target_score[(query, target_sample)], score
                )
                # All annotated-gene projection starts from any nucleotide
                # overlap.  The legacy exact-pair rule applies its stricter
                # fractional overlap later; copy sets retain short annotations.
                target_node, overlap_fraction, overlap_bp = interval_index.best_overlap(
                    target_sample, chrom, fields[4], tstart, tend,
                    0.0,
                )
                target_block = anchor_at(
                    target_sample, chrom, (tstart + tend) // 2, anchor_index
                )
                query_info = structure[query]
                query_block = blocks[query]
                compatible = bool(
                    target_block
                    and query_info["chr"] == chrom
                    and query_info["strand"] == fields[4]
                    and query_block["block_id"] == target_block["block_id"]
                )
                hit = {
                    "query_node": query,
                    "source_sample": source,
                    "target_sample": target_sample,
                    "target_node": target_node or "NA",
                    "target_component_class": node_class.get(target_node, "NA"),
                    "target_chr": chrom,
                    "target_start": tstart + 1,
                    "target_end": tend,
                    "target_strand": fields[4],
                    "query_length_aa": qlen,
                    "query_start_aa": qstart + 1,
                    "query_end_aa": qend,
                    "query_coverage": qcov,
                    "identity": identity,
                    "alignment_score": score,
                    "frameshifts": frameshifts,
                    "stop_codons": stops,
                    "gene_overlap_fraction": overlap_fraction,
                    "gene_overlap_bp": overlap_bp,
                    "query_anchor_block": query_block["block_id"],
                    "target_anchor_block": (
                        target_block["block_id"] if target_block else "NA"
                    ),
                    "synteny_compatible": "YES" if compatible else "NO",
                    "best_score_ratio": "NA",
                    "copy_set_eligible": "NO",
                }
                if target_node is None:
                    if compatible:
                        unannotated.append(hit)
                    counters["miniprot_unannotated_alignments"] += 1
                    continue
                key = (query, target_node)
                store = projections if target_node in nodes else non_singleton
                if key not in store or score > store[key]["alignment_score"]:
                    store[key] = hit
                counters["miniprot_annotated_alignments"] += 1
    return projections, non_singleton, unannotated, best_target_score, counters


def read_miniprot_partition(target_sample, path):
    if PAF_WORKER_CONTEXT is None:
        raise RuntimeError("PAF worker context is not initialized")
    samples, nodes, structure, blocks, anchor_index, node_class, args = (
        PAF_WORKER_CONTEXT
    )
    return read_miniprot(
        {target_sample: path},
        samples,
        nodes,
        structure,
        blocks,
        anchor_index,
        node_class,
        args,
    )


def read_miniprot_parallel(
    sample_paths,
    samples,
    nodes,
    structure,
    blocks,
    anchor_index,
    node_class,
    args,
):
    workers = min(args.workers, len(sample_paths))
    if workers <= 1:
        return read_miniprot(
            sample_paths, samples, nodes, structure, blocks, anchor_index,
            node_class, args,
        )

    global PAF_WORKER_CONTEXT
    PAF_WORKER_CONTEXT = (
        samples, nodes, structure, blocks, anchor_index, node_class, args
    )
    ordered_paths = [(sample, sample_paths[sample]) for sample in samples]
    context = multiprocessing.get_context("fork")
    try:
        with ProcessPoolExecutor(
            max_workers=workers,
            mp_context=context,
        ) as executor:
            futures = [
                executor.submit(read_miniprot_partition, sample, path)
                for sample, path in ordered_paths
            ]
            partitions = [future.result() for future in futures]
    finally:
        PAF_WORKER_CONTEXT = None

    projections = {}
    non_singleton = {}
    unannotated = []
    best_target_score = defaultdict(float)
    counters = defaultdict(int)
    for partition in partitions:
        part_projections, part_non_singleton, part_unannotated, part_best, part_counts = partition
        for key, hit in part_projections.items():
            previous = projections.get(key)
            if previous is None or hit["alignment_score"] > previous["alignment_score"]:
                projections[key] = hit
        for key, hit in part_non_singleton.items():
            previous = non_singleton.get(key)
            if previous is None or hit["alignment_score"] > previous["alignment_score"]:
                non_singleton[key] = hit
        unannotated.extend(part_unannotated)
        for key, score in part_best.items():
            best_target_score[key] = max(best_target_score[key], score)
        for key, value in part_counts.items():
            counters[key] += value
    return projections, non_singleton, unannotated, best_target_score, counters


def miniprot_candidates(projections, best_scores, args):
    passed = {}
    for (query, target), forward in projections.items():
        if query >= target:
            continue
        reverse = projections.get((target, query))
        if reverse is None:
            continue
        ratio_forward = forward["alignment_score"] / best_scores[
            (query, v2.sample_of(target))
        ]
        ratio_reverse = reverse["alignment_score"] / best_scores[
            (target, v2.sample_of(query))
        ]
        if min(ratio_forward, ratio_reverse) < args.best_score_ratio:
            continue
        if (
            float(forward["gene_overlap_fraction"]) < args.min_gene_overlap
            or float(reverse["gene_overlap_fraction"]) < args.min_gene_overlap
        ):
            continue
        if forward["synteny_compatible"] != "YES" or reverse["synteny_compatible"] != "YES":
            continue
        length_ratio = min(
            int(forward["query_length_aa"]), int(reverse["query_length_aa"])
        ) / max(int(forward["query_length_aa"]), int(reverse["query_length_aa"]))
        if length_ratio < args.min_length_ratio:
            continue
        passed[(query, target)] = {
            "ratio_a": ratio_forward,
            "ratio_b": ratio_reverse,
            "score_a": forward["alignment_score"],
            "score_b": reverse["alignment_score"],
            "pident": min(forward["identity"], reverse["identity"]) * 100,
            "cov_a": forward["query_coverage"],
            "cov_b": reverse["query_coverage"],
            "min_cov": min(forward["query_coverage"], reverse["query_coverage"]),
        }
    return passed


def miniprot_copy_sets(projections, best_scores, structure, blocks, args):
    """Build reciprocal sample-pair copy sets without exact pair reciprocity."""

    directed = {}
    by_sample_pair = defaultdict(dict)
    for (query, target), hit in projections.items():
        target_sample = v2.sample_of(target)
        best = best_scores.get((query, target_sample), 0.0)
        ratio = hit["alignment_score"] / best if best else 0.0
        hit["best_score_ratio"] = ratio
        query_info = structure[query]
        compatible_chr_strand = (
            query_info.get("chr") == hit["target_chr"]
            and query_info.get("strand") == hit["target_strand"]
        )
        if (
            ratio < args.best_score_ratio
            or int(hit["gene_overlap_bp"]) < 1
            or not compatible_chr_strand
        ):
            continue
        hit["copy_set_eligible"] = "YES"
        directed[(query, target)] = hit
        sample_pair = tuple(sorted((v2.sample_of(query), target_sample)))
        by_sample_pair[sample_pair][(query, target)] = hit

    copy_sets = []
    copy_set_number = 0
    for sample_pair in sorted(by_sample_pair):
        pair_hits = by_sample_pair[sample_pair]
        outgoing = defaultdict(set)
        incoming = defaultdict(set)
        adjacency = defaultdict(set)
        for query, target in pair_hits:
            outgoing[query].add(target)
            incoming[target].add(query)
            adjacency[query].add(target)
            adjacency[target].add(query)

        # Iterative (in>=1, out>=1) core: every retained member has an
        # outgoing and incoming projection within the retained set.  The two
        # counterpart genes need not be the same copy.
        reciprocal_nodes = set(adjacency)
        while True:
            retained = {
                node for node in reciprocal_nodes
                if any(other in reciprocal_nodes for other in outgoing[node])
                and any(other in reciprocal_nodes for other in incoming[node])
            }
            if retained == reciprocal_nodes:
                break
            reciprocal_nodes = retained

        reciprocal_adjacency = {
            node: {other for other in adjacency[node] if other in reciprocal_nodes}
            for node in reciprocal_nodes
        }
        seen = set()
        components = []
        for seed in sorted(reciprocal_nodes):
            if seed in seen:
                continue
            stack = [seed]
            seen.add(seed)
            members = set()
            while stack:
                node = stack.pop()
                members.add(node)
                for other in reciprocal_adjacency[node]:
                    if other not in seen:
                        seen.add(other)
                        stack.append(other)
            if {v2.sample_of(node) for node in members} == set(sample_pair):
                components.append(members)

        for members in sorted(components, key=lambda value: min(value)):
            member_pairs = sorted({
                tuple(sorted((query, target)))
                for query, target in pair_hits
                if query in members and target in members
            })
            if not member_pairs:
                continue
            copy_set_number += 1
            copy_set_id = f"miniprot_copy_set_{copy_set_number:07d}"
            for left, right in member_pairs:
                forward = directed.get((left, right))
                reverse = directed.get((right, left))
                hits = [hit for hit in (forward, reverse) if hit]
                left_block = blocks[left]["block_id"]
                right_block = blocks[right]["block_id"]
                copy_sets.append({
                    "copy_set_id": copy_set_id,
                    "node_a": left,
                    "node_b": right,
                    "sample_a": v2.sample_of(left),
                    "sample_b": v2.sample_of(right),
                    "a_to_b": "YES" if forward else "NO",
                    "b_to_a": "YES" if reverse else "NO",
                    "exact_pair_reciprocal": "YES" if forward and reverse else "NO",
                    "score_a_to_b": forward["alignment_score"] if forward else 0.0,
                    "score_b_to_a": reverse["alignment_score"] if reverse else 0.0,
                    "best_ratio_a_to_b": forward["best_score_ratio"] if forward else 0.0,
                    "best_ratio_b_to_a": reverse["best_score_ratio"] if reverse else 0.0,
                    "pident": min(hit["identity"] for hit in hits) * 100,
                    "min_query_coverage": min(hit["query_coverage"] for hit in hits),
                    "min_gene_overlap_bp": min(int(hit["gene_overlap_bp"]) for hit in hits),
                    "anchor_relation": (
                        "same_anchor_block"
                        if left_block == right_block else "different_anchor_block"
                    ),
                })
    return copy_sets


def cluster_unannotated(hits, anchor_index):
    grouped = defaultdict(list)
    for hit in hits:
        key = (
            hit["target_sample"], hit["target_chr"], hit["target_strand"],
            hit["target_anchor_block"],
        )
        grouped[key].append(hit)
    loci = []
    links = []
    per_sample_number = defaultdict(int)
    for key in sorted(grouped):
        clusters = []
        for hit in sorted(grouped[key], key=lambda row: (
            int(row["target_start"]), int(row["target_end"])
        )):
            start, end = int(hit["target_start"]), int(hit["target_end"])
            chosen = None
            for cluster in reversed(clusters):
                if cluster["end"] < start:
                    break
                overlap = max(0, min(end, cluster["end"]) - max(start, cluster["start"]) + 1)
                if overlap / min(end - start + 1, cluster["end"] - cluster["start"] + 1) >= 0.5:
                    chosen = cluster
                    break
            if chosen is None:
                chosen = {"start": start, "end": end, "hits": []}
                clusters.append(chosen)
            chosen["start"] = min(chosen["start"], start)
            chosen["end"] = max(chosen["end"], end)
            chosen["hits"].append(hit)
        sample, chrom, strand, block = key
        for cluster in clusters:
            per_sample_number[sample] += 1
            locus_id = f"projected_locus_v4_{sample}_{per_sample_number[sample]:07d}"
            queries = sorted({hit["query_node"] for hit in cluster["hits"]})
            source_samples = sorted({hit["source_sample"] for hit in cluster["hits"]})
            loci.append({
                "locus_id": locus_id,
                "target_sample": sample,
                "chr": chrom,
                "start": cluster["start"],
                "end": cluster["end"],
                "strand": strand,
                "anchor_block": block,
                "support_query_count": len(queries),
                "support_source_sample_count": len(source_samples),
                "source_samples": ",".join(source_samples),
                "best_identity": max(hit["identity"] for hit in cluster["hits"]),
                "best_query_coverage": max(hit["query_coverage"] for hit in cluster["hits"]),
                "max_alignment_score": max(hit["alignment_score"] for hit in cluster["hits"]),
                "support_queries": ",".join(queries),
            })
            for hit in cluster["hits"]:
                links.append({
                    "locus_id": locus_id,
                    "query_node": hit["query_node"],
                    "source_sample": hit["source_sample"],
                    "identity": hit["identity"],
                    "query_coverage": hit["query_coverage"],
                    "alignment_score": hit["alignment_score"],
                })
    return loci, links


def main():
    args = parse_args()
    if args.workers < 1:
        raise SystemExit("ERROR: --workers must be positive")
    if not 0 <= args.min_pident <= 100:
        raise SystemExit("ERROR: --min-pident must be in [0,100]")
    for value, name in [
        (args.min_min_cov, "--min-min-cov"),
        (args.min_length_ratio, "--min-length-ratio"),
        (args.best_score_ratio, "--best-score-ratio"),
        (args.min_gene_overlap, "--min-gene-overlap"),
    ]:
        if not 0 < value <= 1:
            raise SystemExit(f"ERROR: {name} must be in (0,1]")
    sample_paths = parse_sample_paths(args.miniprot_paf)
    inputs = [
        args.component_table, args.structure, args.singleton_genes,
        V3_SCRIPT, *sample_paths.values(),
    ]
    for path in inputs:
        if not path.is_file():
            raise SystemExit(f"ERROR: required input does not exist: {path}")
    outputs = [
        args.out_unified_pairs, args.out_edge_provenance,
        args.out_miniprot_copy_set_edges,
        args.out_annotated_projections, args.out_non_singleton_projections,
        args.out_unannotated_loci, args.out_unannotated_links, args.out_summary,
    ]
    for path in outputs:
        if path.exists() and not args.force:
            raise SystemExit(f"ERROR: output exists; use --force: {path}")

    _, samples, component_rows = v2.read_component_table(args.component_table)
    if set(sample_paths) != set(samples):
        raise SystemExit(
            "ERROR: miniprot target samples differ from component-table samples"
        )
    _, active = v2.read_singleton_genes(args.singleton_genes)
    nodes = set(active)
    structure = v2.read_structure(args.structure, args.gene_id_map)
    missing = nodes - set(structure)
    if missing:
        raise SystemExit(f"ERROR: singleton genes missing structure: {len(missing)}")
    anchor_index, anchor_rows = v3.build_anchor_index(
        component_rows, samples, structure
    )
    blocks = v3.assign_anchor_blocks(nodes, structure, anchor_index)
    if any(not blocks.get(node) for node in nodes):
        raise SystemExit("ERROR: one or more singleton genes lack anchor blocks")
    node_class = component_classes(component_rows, samples)

    summary = {}
    projections, non_singleton, unannotated, best_scores, counters = read_miniprot_parallel(
        sample_paths, samples, nodes, structure, blocks, anchor_index,
        node_class, args,
    )
    miniprot = miniprot_candidates(projections, best_scores, args)
    copy_set_rows = miniprot_copy_sets(
        projections, best_scores, structure, blocks, args
    )
    copy_set_by_pair = {
        (row["node_a"], row["node_b"]): row for row in copy_set_rows
    }
    all_pairs = sorted(set(miniprot) | set(copy_set_by_pair))

    provenance_fields = [
        "node_a", "node_b", "evidence_source",
        "miniprot_pass", "miniprot_ratio_a",
        "miniprot_ratio_b", "miniprot_score_a", "miniprot_score_b",
        "miniprot_pident", "miniprot_min_cov", "unified_pident",
        "unified_cov_a", "unified_cov_b", "unified_min_cov",
        "miniprot_copy_set_pass", "miniprot_copy_set_id",
        "exact_pair_reciprocal", "anchor_relation",
    ]
    provenance = []
    unified_rows = []
    for left, right in all_pairs:
        m = miniprot.get((left, right))
        c = copy_set_by_pair.get((left, right))
        source_parts = []
        if m:
            source_parts.append("miniprot")
        if c:
            source_parts.append("Miniprot-copy-set")
        source = "+".join(source_parts)
        copy_selected = None
        if c:
            copy_selected = {
                "ratio_a": c["best_ratio_a_to_b"],
                "ratio_b": c["best_ratio_b_to_a"],
                "score_a": c["score_a_to_b"],
                "score_b": c["score_b_to_a"],
                "pident": c["pident"],
                "cov_a": c["min_query_coverage"],
                "cov_b": c["min_query_coverage"],
                "min_cov": c["min_query_coverage"],
            }
        selected = max(
            [item for item in (m, copy_selected) if item],
            key=lambda item: (item["min_cov"], item["pident"]),
        )
        provenance.append({
            "node_a": left, "node_b": right, "evidence_source": source,
            "miniprot_pass": "YES" if m else "NO",
            "miniprot_ratio_a": m["ratio_a"] if m else "NA",
            "miniprot_ratio_b": m["ratio_b"] if m else "NA",
            "miniprot_score_a": m["score_a"] if m else "NA",
            "miniprot_score_b": m["score_b"] if m else "NA",
            "miniprot_pident": m["pident"] if m else "NA",
            "miniprot_min_cov": m["min_cov"] if m else "NA",
            "unified_pident": selected["pident"],
            "unified_cov_a": selected["cov_a"],
            "unified_cov_b": selected["cov_b"],
            "unified_min_cov": selected["min_cov"],
            "miniprot_copy_set_pass": "YES" if c else "NO",
            "miniprot_copy_set_id": c["copy_set_id"] if c else "NA",
            "exact_pair_reciprocal": c["exact_pair_reciprocal"] if c else "NA",
            "anchor_relation": c["anchor_relation"] if c else "NA",
        })
        if not m:
            continue
        lengths = {
            left: int(structure[left]["protein_length"]),
            right: int(structure[right]["protein_length"]),
        }
        covs = {left: selected["cov_a"], right: selected["cov_b"]}
        for query, subject in ((left, right), (right, left)):
            q_aligned = max(1, round(lengths[query] * covs[query]))
            s_aligned = max(1, round(lengths[subject] * covs[subject]))
            unified_rows.append([
                query, subject, f'{selected["pident"]:.6f}',
                str(min(q_aligned, s_aligned)),
                str(lengths[query]), str(lengths[subject]),
                "1", str(q_aligned), "1", str(s_aligned),
                "0", "1000",
            ])

    projection_fields, _ = projection_row({})
    annotated_rows = [projection_row(hit)[1] for hit in projections.values()]
    non_singleton_rows = [projection_row(hit)[1] for hit in non_singleton.values()]
    loci, links = cluster_unannotated(unannotated, anchor_index)
    locus_fields = [
        "locus_id", "target_sample", "chr", "start", "end", "strand",
        "anchor_block", "support_query_count", "support_source_sample_count",
        "source_samples", "best_identity", "best_query_coverage",
        "max_alignment_score", "support_queries",
    ]
    link_fields = [
        "locus_id", "query_node", "source_sample", "identity",
        "query_coverage", "alignment_score",
    ]

    for path in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)
    with args.out_unified_pairs.open("w") as handle:
        for row in unified_rows:
            handle.write("\t".join(row) + "\n")
    v2.write_tsv(args.out_edge_provenance, provenance_fields, provenance, args.force)
    copy_set_fields = [
        "copy_set_id", "node_a", "node_b", "sample_a", "sample_b",
        "a_to_b", "b_to_a", "exact_pair_reciprocal",
        "score_a_to_b", "score_b_to_a", "best_ratio_a_to_b",
        "best_ratio_b_to_a", "pident", "min_query_coverage",
        "min_gene_overlap_bp", "anchor_relation",
    ]
    v2.write_tsv(
        args.out_miniprot_copy_set_edges, copy_set_fields,
        copy_set_rows, args.force,
    )
    v2.write_tsv(
        args.out_annotated_projections, projection_fields,
        sorted(annotated_rows, key=lambda row: (row["query_node"], row["target_node"])),
        args.force,
    )
    v2.write_tsv(
        args.out_non_singleton_projections, projection_fields,
        sorted(non_singleton_rows, key=lambda row: (row["query_node"], row["target_node"])),
        args.force,
    )
    v2.write_tsv(args.out_unannotated_loci, locus_fields, loci, args.force)
    v2.write_tsv(args.out_unannotated_links, link_fields, links, args.force)

    summary.update({
        "one_to_one_anchor_rows": anchor_rows,
        "singleton_nodes": len(nodes),
        "miniprot_reciprocal_near_best_pairs": len(miniprot),
        "miniprot_copy_set_edges": len(copy_set_rows),
        "miniprot_copy_sets": len({row["copy_set_id"] for row in copy_set_rows}),
        "unified_reciprocal_pairs": len(miniprot),
        "unified_evidence_pairs": len(all_pairs),
        "unannotated_syntenic_loci": len(loci),
    })
    summary.update(counters)
    with args.out_summary.open("w") as handle:
        handle.write("key\tvalue\n")
        for key in sorted(summary):
            handle.write(f"{key}\t{summary[key]}\n")
    for key in sorted(summary):
        print(f"{key}: {summary[key]}")


if __name__ == "__main__":
    main()
