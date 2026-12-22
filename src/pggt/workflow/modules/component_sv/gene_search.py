#!/usr/bin/env python3
"""Map requested gene IDs to their overlapping GFA W-path segments."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterator, List, Sequence, Set, Tuple

from component_sv_annotator import (
    Gene,
    chrom_key,
    load_segment_lengths,
    open_text,
    parse_attributes,
    parse_walk,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Find the GFA W-path segments traversed by requested genes."
    )
    parser.add_argument("--gene-list", required=True, type=Path,
                        help="Text file containing one gene ID per line")
    parser.add_argument("--gff-dir", required=True, type=Path)
    parser.add_argument("--gfa", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path,
                        help="Output TSV path")
    parser.add_argument("--samples-file", type=Path,
                        help="Optional one-column sample list; otherwise infer from GFF filenames")
    parser.add_argument("--gff-suffix", default=".all_genes.gff3",
                        help="GFF suffix after the sample name (default: .all_genes.gff3)")
    parser.add_argument("--id-attribute", default="ID",
                        help="GFF gene attribute for IDs (default: ID)")
    return parser.parse_args()


def read_gene_ids(path: Path) -> List[str]:
    result: List[str] = []
    seen = set()
    with path.open(encoding="utf-8-sig") as handle:
        for line_no, raw in enumerate(handle, 1):
            value = raw.strip()
            if not value or value.startswith("#"):
                continue
            fields = value.split()
            if len(fields) != 1:
                raise ValueError(f"expected one gene ID at {path}:{line_no}")
            if fields[0] not in seen:
                seen.add(fields[0])
                result.append(fields[0])
    if not result:
        raise ValueError(f"gene ID list is empty: {path}")
    return result


def infer_samples(gff_dir: Path, suffix: str) -> List[str]:
    if not suffix:
        raise ValueError("--gff-suffix cannot be empty")
    samples = sorted(
        path.name[:-len(suffix)]
        for path in gff_dir.iterdir()
        if path.is_file() and path.name.endswith(suffix) and path.name != suffix
    )
    if not samples:
        raise ValueError(
            f"cannot infer samples from GFF names ending in {suffix!r}; "
            "provide --samples-file or --gff-suffix"
        )
    return samples


def read_sample_file(path: Path) -> List[str]:
    samples: List[str] = []
    seen = set()
    with path.open(encoding="utf-8-sig") as handle:
        for line_no, raw in enumerate(handle, 1):
            value = raw.strip()
            if not value or value.startswith("#"):
                continue
            fields = value.split()
            if len(fields) != 1:
                raise ValueError(f"expected one sample name at {path}:{line_no}")
            if fields[0] in seen:
                raise ValueError(f"duplicate sample name at {path}:{line_no}: {fields[0]}")
            seen.add(fields[0])
            samples.append(fields[0])
    if not samples:
        raise ValueError(f"sample list is empty: {path}")
    return samples


def find_overlaps(
    genes: Sequence[Gene], walk_cache: Path, lengths: Dict[str, int]
) -> Iterator[Tuple[Tuple[str, str], dict[str, object]]]:
    by_sample_chrom: Dict[Tuple[str, str], List[Gene]] = defaultdict(list)
    for gene in genes:
        by_sample_chrom[(gene.sample, chrom_key(gene.chrom))].append(gene)
    for values in by_sample_chrom.values():
        values.sort(key=lambda gene: (gene.start0, gene.end0, gene.gene_id))

    with walk_cache.open(encoding="utf-8") as handle:
        for line_no, raw in enumerate(handle, 1):
            fields = raw.rstrip("\n").split("\t", 5)
            if len(fields) != 6:
                continue
            sample, haplotype, chrom = fields[0], fields[1], fields[2]
            path_start, path_end, walk = int(fields[3]), int(fields[4]), fields[5]
            current = path_start
            chrom_genes = by_sample_chrom.get((sample, chrom_key(chrom)), [])
            next_gene = 0
            active: List[Gene] = []
            for segment_id, orientation in parse_walk(walk):
                if segment_id not in lengths:
                    raise ValueError(f"missing GFA segment length for {segment_id}")
                segment_start = current
                segment_end = current + lengths[segment_id]
                current = segment_end
                active = [gene for gene in active if gene.end0 > segment_start]
                while next_gene < len(chrom_genes) and chrom_genes[next_gene].start0 < segment_end:
                    gene = chrom_genes[next_gene]
                    next_gene += 1
                    if gene.end0 > segment_start:
                        active.append(gene)
                for gene in active:
                    overlap_start = max(gene.start0, segment_start)
                    overlap_end = min(gene.end0, segment_end)
                    if overlap_start >= overlap_end:
                        continue
                    yield (gene.sample, gene.gene_id), {
                        "graph_sample": sample,
                        "graph_haplotype": haplotype,
                        "graph_chrom": chrom,
                        "path_start0": path_start,
                        "path_end0": path_end,
                        "graph_segment": segment_id,
                        "segment_orientation": orientation,
                        "segment_start0": segment_start,
                        "segment_end0": segment_end,
                        "overlap_start": overlap_start + 1,
                        "overlap_end": overlap_end,
                    }
            if current != path_end:
                raise ValueError(
                    f"GFA W path length mismatch in cached path line {line_no}: "
                    f"declared {path_end}, accumulated {current}"
                )


def load_requested_genes(
    gff_dir: Path, samples: Sequence[str], suffix: str, id_attribute: str,
    wanted: Set[str],
) -> List[Gene]:
    """Retain only queried GFF gene records instead of indexing whole annotations."""
    genes: List[Gene] = []
    seen: Set[Tuple[str, str]] = set()
    for sample in samples:
        path = gff_dir / f"{sample}{suffix}"
        if not path.is_file():
            raise ValueError(f"GFF for sample {sample!r} not found: {path}")
        with open_text(path) as handle:
            for line_no, raw in enumerate(handle, 1):
                if raw.startswith("#"):
                    continue
                fields = raw.rstrip("\n").split("\t")
                if len(fields) < 9 or fields[2] != "gene":
                    continue
                attrs = parse_attributes(fields[8])
                gene_id = attrs.get(id_attribute) or attrs.get("geneID") or attrs.get("Name")
                if not gene_id or gene_id not in wanted:
                    continue
                key = (sample, gene_id)
                if key in seen:
                    raise ValueError(f"duplicate GFF gene: {sample}|{gene_id}")
                try:
                    start0, end0 = int(fields[3]) - 1, int(fields[4])
                except ValueError as exc:
                    raise ValueError(f"invalid GFF gene interval at {path}:{line_no}") from exc
                if start0 < 0 or end0 <= start0:
                    raise ValueError(f"invalid GFF gene interval at {path}:{line_no}")
                seen.add(key)
                genes.append(Gene("NA", sample, gene_id, fields[0], start0, end0))
    return genes


def run(args: argparse.Namespace) -> int:
    for path, label in (
        (args.gene_list, "gene list"), (args.gff_dir, "GFF directory"),
        (args.gfa, "GFA"),
    ):
        if label == "GFF directory":
            if not path.is_dir():
                raise ValueError(f"{label} not found: {path}")
        elif not path.is_file():
            raise ValueError(f"{label} not found: {path}")

    gene_ids = read_gene_ids(args.gene_list)
    samples = (
        read_sample_file(args.samples_file)
        if args.samples_file is not None
        else infer_samples(args.gff_dir, args.gff_suffix)
    )
    wanted = set(gene_ids)
    genes = load_requested_genes(
        args.gff_dir, samples, args.gff_suffix, args.id_attribute, wanted
    )

    protected_inputs = {
        args.gene_list.resolve(),
        args.gfa.resolve(),
        *[(args.gff_dir / f"{sample}{args.gff_suffix}").resolve() for sample in samples],
    }
    if args.output.resolve() in protected_inputs:
        raise ValueError("--output must not overwrite an input file")
    genes_by_key = {(gene.sample, gene.gene_id): gene for gene in genes}

    args.output.parent.mkdir(parents=True, exist_ok=True)
    scratch = args.output.parent / f".{args.output.name}.gene_search_work"
    scratch.mkdir(parents=True, exist_ok=True)
    target_pairs = {(gene.sample, chrom_key(gene.chrom)) for gene in genes}
    walk_cache = scratch / "target_w_paths.tsv"
    needed: Set[str] = set()
    with open_text(args.gfa) as graph, walk_cache.open("w", encoding="utf-8") as cache:
        for raw in graph:
            if not raw.startswith("W\t"):
                continue
            path_fields = raw.rstrip("\n").split("\t")
            if len(path_fields) < 7:
                continue
            sample, haplotype, chrom = path_fields[1], path_fields[2], path_fields[3]
            if (sample, chrom_key(chrom)) not in target_pairs:
                continue
            cache.write(
                f"{sample}\t{haplotype}\t{chrom}\t{path_fields[4]}\t"
                f"{path_fields[5]}\t{path_fields[6]}\n"
            )
            needed.update(segment_id for segment_id, _ in parse_walk(path_fields[6]))
    lengths = load_segment_lengths(args.gfa, needed) if needed else {}
    fields = [
        "gene_id", "sample", "gff_chrom", "gene_start", "gene_end",
        "graph_sample", "graph_haplotype", "graph_chrom", "path_start0",
        "path_end0", "graph_segment", "segment_orientation", "segment_start0",
        "segment_end0", "overlap_start", "overlap_end", "status",
    ]
    tmp_output = args.output.with_name(f".{args.output.name}.tmp")
    found: Set[Tuple[str, str]] = set()
    with tmp_output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for key, hit in find_overlaps(genes, walk_cache, lengths) if genes else ():
            gene = genes_by_key[key]
            base = {
                "gene_id": gene.gene_id,
                "sample": gene.sample,
                "gff_chrom": gene.chrom,
                "gene_start": gene.start0 + 1,
                "gene_end": gene.end0,
            }
            writer.writerow({**base, **hit, "status": "MAPPED"})
            found.add(key)
        found_ids = {gene.gene_id for gene in genes}
        for gene_id in gene_ids:
            if gene_id not in found_ids:
                writer.writerow({"gene_id": gene_id, "sample": "NA", "status": "GENE_ID_NOT_FOUND_IN_GFF"})
        for gene in genes:
            if (gene.sample, gene.gene_id) not in found:
                writer.writerow({
                    "gene_id": gene.gene_id, "sample": gene.sample,
                    "gff_chrom": gene.chrom, "gene_start": gene.start0 + 1,
                    "gene_end": gene.end0, "status": "NO_OVERLAPPING_GFA_W_SEGMENT",
                })
    tmp_output.replace(args.output)
    try:
        (scratch / "target_w_paths.tsv").unlink(missing_ok=True)
        scratch.rmdir()
    except OSError:
        pass
    print(f"gene_count\t{len(gene_ids)}")
    print(f"matched_gff_genes\t{len(genes)}")
    print(f"output\t{args.output}")
    return 0


def main() -> int:
    args = parse_args()
    try:
        return run(args)
    except (OSError, ValueError, csv.Error) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
