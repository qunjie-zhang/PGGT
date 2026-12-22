#!/usr/bin/env python3
"""Annotate PGGT components with graph-supported structural variants.

The module follows the zein gene-segment workflow:

component gene -> GFF gene interval -> GFA W-path segments -> VCF ID/AT nodes.

VCF records are retained only when they pass an SV filter, then summarized at
gene and component level.
"""

from __future__ import annotations

import argparse
from array import array
import csv
import gzip
import json
import os
import re
import sys
import tempfile
from collections import defaultdict
from contextlib import ExitStack
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, TextIO, Tuple


PATH_TOKEN_RE = re.compile(r"[><]([^><,;\s]+)")


@dataclass(frozen=True)
class Gene:
    component_id: str
    sample: str
    gene_id: str
    chrom: str
    start0: int
    end0: int


@dataclass(frozen=True)
class Walk:
    sample: str
    chrom: str
    start0: int
    end0: int
    walk: str


@dataclass
class VcfRecord:
    chrom: str
    pos: int
    vcf_id: str
    ref: str
    alt: str
    qual: str
    flt: str
    info: str
    fmt: str
    sample_values: Dict[str, str]


class SegmentLengthIndex:
    """Compact numeric segment lengths, with a dictionary fallback."""

    def __init__(self, values):
        self.values = values
        self.numeric_array = isinstance(values, array)

    def get(self, segment_id: str):
        if self.numeric_array:
            if not segment_id.isdigit():
                return None
            index = int(segment_id)
            if index >= len(self.values) or self.values[index] == 0:
                return None
            return self.values[index]
        return self.values.get(segment_id)

    def __contains__(self, segment_id: str) -> bool:
        return self.get(segment_id) is not None


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Map PGGT component genes to GFA W-path segments, match VCF ID/AT "
            "graph nodes, filter SV records, and write component summaries."
        )
    )
    parser.add_argument("--component-table", required=True, type=Path)
    parser.add_argument("--gff-dir", required=True, type=Path)
    parser.add_argument("--gfa", required=True, type=Path)
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--samples", type=Path, help="Optional one-column sample list")
    parser.add_argument("--ref-sample", default="", help="Reference sample name, e.g. B73")
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument(
        "--gff-suffix",
        default=".all_genes.gff3",
        help="GFF filename suffix after sample name (default: .all_genes.gff3)",
    )
    parser.add_argument(
        "--id-attribute",
        default="ID",
        help="GFF gene attribute used as gene ID (default: ID)",
    )
    parser.add_argument(
        "--sv-min-len",
        type=int,
        default=50,
        help="Minimum allele length or allele length difference for SV (default: 50)",
    )
    parser.add_argument(
        "--sv-mode",
        choices=("allele_length", "length_difference", "either"),
        default="either",
        help=(
            "SV filter mode. allele_length uses max(len(REF),len(ALT)); "
            "length_difference uses abs(len(ALT)-len(REF)); either accepts either."
        ),
    )
    parser.add_argument(
        "--include-reference-regions",
        action="store_true",
        help="Report ref-sample genes if their reference graph nodes occur in SV records",
    )
    return parser.parse_args()


def open_text(path: Path) -> TextIO:
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def chrom_key(chrom: str) -> str:
    text = chrom.strip()
    if "#" in text:
        text = text.split("#")[-1]
    text = text.lower()
    if text.startswith("chr"):
        text = text[3:]
    if text.isdigit():
        return str(int(text))
    return text


def parse_attributes(text: str) -> Dict[str, str]:
    result: Dict[str, str] = {}
    for item in text.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
        elif " " in item:
            key, value = item.split(" ", 1)
        else:
            continue
        result[key.strip()] = value.strip().strip('"')
    return result


def parse_walk(walk: str) -> Iterable[Tuple[str, str]]:
    for match in re.finditer(r"([><])([^><,\s]+)", walk):
        yield match.group(2), match.group(1)


def segment_tokens(vcf_id: str, info: str) -> Iterable[str]:
    for match in PATH_TOKEN_RE.finditer(vcf_id):
        yield match.group(1)
    for item in info.split(";"):
        if item.startswith("AT="):
            for match in PATH_TOKEN_RE.finditer(item[3:]):
                yield match.group(1)
            break


def read_samples(path: Optional[Path], component_samples: Sequence[str]) -> List[str]:
    if path is None:
        return list(component_samples)
    samples: List[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line:
                samples.append(line.split()[0])
    return samples


def read_component_table(path: Path) -> Tuple[List[str], Dict[str, Dict[str, List[str]]]]:
    with path.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"component table is empty: {path}")
        component_col = "filtered_component_id"
        if component_col not in reader.fieldnames:
            component_col = "component_id"
        if component_col not in reader.fieldnames:
            raise ValueError("component table lacks filtered_component_id/component_id")
        reserved = {
            component_col,
            "total_genes",
            "species_count",
            "component_class",
            "representative_geneID",
        }
        sample_cols = [col for col in reader.fieldnames if col not in reserved]
        components: Dict[str, Dict[str, List[str]]] = {}
        seen_genes: Set[Tuple[str, str]] = set()
        for row in reader:
            component_id = (row.get(component_col) or "").strip()
            if not component_id:
                continue
            sample_genes: Dict[str, List[str]] = {}
            for sample in sample_cols:
                value = (row.get(sample) or "").strip()
                if not value or value.upper() == "NA":
                    sample_genes[sample] = []
                else:
                    sample_genes[sample] = [
                        item.strip() for item in value.split(",") if item.strip()
                    ]
            for sample, gene_ids in sample_genes.items():
                for gene_id in gene_ids:
                    key = (sample, gene_id)
                    if key in seen_genes:
                        raise ValueError(f"duplicate component membership: {key}")
                    seen_genes.add(key)
            if component_id in components:
                raise ValueError(f"duplicate component ID: {component_id}")
            components[component_id] = sample_genes
    return sample_cols, components


def load_gff_genes(
    gff_dir: Path,
    samples: Sequence[str],
    suffix: str,
    id_attribute: str,
) -> Dict[Tuple[str, str], Tuple[str, int, int]]:
    genes: Dict[Tuple[str, str], Tuple[str, int, int]] = {}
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
                if not gene_id:
                    continue
                start = int(fields[3]) - 1
                end = int(fields[4])
                if start < 0 or end <= start:
                    raise ValueError(f"invalid GFF gene interval at {path}:{line_no}")
                if (sample, gene_id) in genes:
                    raise ValueError(f"duplicate GFF gene: {sample}|{gene_id}")
                genes[(sample, gene_id)] = (fields[0], start, end)
    return genes


def component_genes(
    components: Dict[str, Dict[str, List[str]]],
    gff_lookup: Dict[Tuple[str, str], Tuple[str, int, int]],
) -> List[Gene]:
    genes: List[Gene] = []
    missing = 0
    for component_id, sample_map in components.items():
        for sample, gene_ids in sample_map.items():
            for gene_id in gene_ids:
                loc = gff_lookup.get((sample, gene_id))
                if loc is None:
                    missing += 1
                    continue
                chrom, start0, end0 = loc
                genes.append(Gene(component_id, sample, gene_id, chrom, start0, end0))
    if missing:
        raise ValueError(f"{missing} component genes were not found in GFF files")
    return genes


def cache_walks_and_needed_segments(
    gfa: Path,
    target_pairs: Set[Tuple[str, str]],
    outdir: Path,
) -> Tuple[Path, Set[str], int]:
    outdir.mkdir(parents=True, exist_ok=True)
    cache_path = outdir / "target_w_paths.tsv"
    needed: Set[str] = set()
    cached = 0
    with open_text(gfa) as handle, cache_path.open("w", encoding="utf-8") as cache:
        for raw in handle:
            if not raw.startswith("W\t"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) < 7:
                continue
            sample = fields[1]
            chrom = chrom_key(fields[3])
            if (sample, chrom) not in target_pairs:
                continue
            start0 = int(fields[4])
            end0 = int(fields[5])
            walk = fields[6]
            cache.write(f"{sample}\t{fields[3]}\t{start0}\t{end0}\t{walk}\n")
            cached += 1
            for segment_id, _orientation in parse_walk(walk):
                needed.add(segment_id)
    return cache_path, needed, cached


def load_segment_lengths(gfa: Path, needed: Set[str]) -> Dict[str, int]:
    lengths: Dict[str, int] = {}
    with open_text(gfa) as handle:
        for raw in handle:
            if not raw.startswith("S\t"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) < 3 or fields[1] not in needed:
                continue
            length = None
            for tag in fields[3:]:
                if tag.startswith("LN:i:"):
                    length = int(tag[5:])
                    break
            if length is None:
                length = len(fields[2]) if fields[2] != "*" else 0
            if length <= 0:
                raise ValueError(f"GFA segment has no positive length: {fields[1]}")
            lengths[fields[1]] = length
            if len(lengths) == len(needed):
                break
    missing = needed.difference(lengths)
    if missing:
        preview = ",".join(sorted(missing)[:10])
        raise ValueError(f"GFA lacks lengths for {len(missing)} needed segments: {preview}")
    return lengths


def map_gene_segments(
    genes: Sequence[Gene],
    walk_cache: Path,
    lengths: Dict[str, int],
) -> Tuple[Dict[Tuple[str, str], List[str]], Dict[str, Set[Tuple[str, str]]]]:
    by_sample_chrom: Dict[Tuple[str, str], List[Gene]] = defaultdict(list)
    for gene in genes:
        by_sample_chrom[(gene.sample, chrom_key(gene.chrom))].append(gene)
    for values in by_sample_chrom.values():
        values.sort(key=lambda gene: (gene.start0, gene.end0, gene.gene_id))

    gene_segments: Dict[Tuple[str, str], List[str]] = {
        (gene.sample, gene.gene_id): [] for gene in genes
    }
    seen: Dict[Tuple[str, str], Set[str]] = {
        (gene.sample, gene.gene_id): set() for gene in genes
    }
    segment_genes: Dict[str, Set[Tuple[str, str]]] = defaultdict(set)

    with walk_cache.open("r", encoding="utf-8") as handle:
        walk_iter = (
            Walk(fields[0], fields[1], int(fields[2]), int(fields[3]), fields[4])
            for fields in (line.rstrip("\n").split("\t", 4) for line in handle)
            if len(fields) == 5
        )
        for walk in walk_iter:
            chromosome_genes = by_sample_chrom.get((walk.sample, chrom_key(walk.chrom)), [])
            if not chromosome_genes:
                continue
            current = walk.start0
            next_gene = 0
            active: List[Gene] = []
            for segment_id, _orientation in parse_walk(walk.walk):
                seg_start = current
                seg_end = current + lengths[segment_id]
                current = seg_end
                active = [gene for gene in active if gene.end0 > seg_start]
                while next_gene < len(chromosome_genes) and chromosome_genes[next_gene].start0 < seg_end:
                    gene = chromosome_genes[next_gene]
                    next_gene += 1
                    if gene.end0 > seg_start:
                        active.append(gene)
                for gene in active:
                    key = (gene.sample, gene.gene_id)
                    if gene.start0 < seg_end and gene.end0 > seg_start and segment_id not in seen[key]:
                        seen[key].add(segment_id)
                        gene_segments[key].append(segment_id)
                        segment_genes[segment_id].add(key)
            if current != walk.end0:
                raise ValueError(
                    f"W path length mismatch for {walk.sample}:{walk.chrom}; "
                    f"declared {walk.end0}, accumulated {current}"
                )
    unmapped = [key for key, segments in gene_segments.items() if not segments]
    if unmapped:
        raise ValueError(f"{len(unmapped)} genes have no overlapping GFA W segments: {unmapped[:5]}")
    return gene_segments, segment_genes


def alt_alleles(alt: str) -> List[str]:
    return [item for item in alt.split(",") if item]


def info_value(info: str, key: str) -> Optional[str]:
    prefix = key + "="
    for item in info.split(";"):
        if item.startswith(prefix):
            return item[len(prefix):]
    return None


def is_sv_record(
    ref: str,
    alt: str,
    info: str,
    min_len: int,
    mode: str,
    pos: Optional[int] = None,
) -> Tuple[bool, str, int, int]:
    svtype = info_value(info, "SVTYPE")
    alleles = alt_alleles(alt)
    max_alt_len = max((len(a) for a in alleles), default=0)
    ref_len = len(ref)
    max_allele_len = max([ref_len, max_alt_len])
    max_delta = max((abs(len(a) - ref_len) for a in alleles), default=0)
    # SVLEN is the most direct size for symbolic alleles. END provides the
    # reference span for deletions and other interval variants.
    svlen_value = info_value(info, "SVLEN")
    svlen_values: List[int] = []
    if svlen_value:
        for value in svlen_value.split(","):
            try:
                svlen_values.append(abs(int(value)))
            except ValueError:
                continue
    end_value = info_value(info, "END")
    normalized_type = (svtype or "").upper().strip("<>")
    # SNP-like records are never structural variants, even if a caller adds
    # an SVTYPE field. INDEL is retained only when its measured size qualifies.
    if normalized_type in {"SNP", "SNV", "MNP"}:
        return False, normalized_type, ref_len, max_alt_len

    length_pass = max_allele_len >= min_len or any(size >= min_len for size in svlen_values)
    delta_pass = max_delta >= min_len or any(size >= min_len for size in svlen_values)
    if pos is not None and end_value:
        try:
            span = int(end_value) - pos + 1
            length_pass = length_pass or span >= min_len
            delta_pass = delta_pass or span >= min_len
        except ValueError:
            pass
    if mode == "allele_length":
        passed = length_pass
    elif mode == "length_difference":
        passed = delta_pass
    else:
        passed = length_pass or delta_pass
    sv_label = normalized_type or ("LEN" if delta_pass else "LONG_ALLELE")
    return passed, sv_label, ref_len, max_alt_len


def genotype_has_alt(sample_value: str, fmt: str = "GT") -> bool:
    format_fields = fmt.split(":") if fmt else []
    if "GT" not in format_fields:
        return False
    sample_fields = sample_value.split(":")
    gt_index = format_fields.index("GT")
    if gt_index >= len(sample_fields):
        return False
    gt = sample_fields[gt_index]
    if not gt or gt == ".":
        return False
    alleles = re.split(r"[\/|]", gt)
    return any(allele.isdigit() and int(allele) > 0 for allele in alleles)


def parse_vcf(path: Path) -> Iterable[Tuple[List[str], VcfRecord]]:
    header: Optional[List[str]] = None
    samples: List[str] = []
    with open_text(path) as handle:
        for raw in handle:
            if raw.startswith("##"):
                continue
            if raw.startswith("#CHROM"):
                header = raw.rstrip("\n").split("\t")
                samples = header[9:]
                yield samples, None  # type: ignore[misc]
                continue
            if raw.startswith("#"):
                continue
            if header is None:
                raise ValueError("VCF data appeared before #CHROM header")
            fields = raw.rstrip("\n").split("\t")
            sample_values = {
                sample: fields[9 + i] if 9 + i < len(fields) else "."
                for i, sample in enumerate(samples)
            }
            yield samples, VcfRecord(
                chrom=fields[0],
                pos=int(fields[1]),
                vcf_id=fields[2],
                ref=fields[3],
                alt=fields[4],
                qual=fields[5],
                flt=fields[6],
                info=fields[7],
                fmt=fields[8] if len(fields) > 8 else "",
                sample_values=sample_values,
            )


def vcf_end0(record: VcfRecord) -> int:
    end = info_value(record.info, "END")
    if end and end.isdigit():
        return int(end)
    return record.pos - 1 + max(1, len(record.ref))


def vcf_record_key(record: VcfRecord) -> str:
    """Return a stable per-record key even when VCF IDs are missing or reused."""
    return "|".join((record.chrom, str(record.pos), record.ref, record.alt, record.vcf_id))


def segment_length_from_fields(fields: Sequence[str]) -> int:
    length = next(
        (int(tag[5:]) for tag in fields[3:] if tag.startswith("LN:i:")),
        len(fields[2]) if fields[2] != "*" else 0,
    )
    return length


def load_sv_segment_lengths(gfa: Path) -> SegmentLengthIndex:
    """Use a compact array for dense numeric graph IDs, otherwise a dict."""
    numeric = True
    maximum = 0
    count = 0
    with open_text(gfa) as handle:
        for raw in handle:
            if not raw.startswith("S\t"):
                continue
            fields = raw.rstrip("\n").split("\t", 3)
            if len(fields) < 3:
                continue
            segment_id = fields[1]
            count += 1
            if segment_id.isdigit():
                if segment_id != str(int(segment_id)):
                    numeric = False
                maximum = max(maximum, int(segment_id))
            else:
                numeric = False

    slots = maximum + 1
    use_array = (
        numeric and slots <= 256 * 1024 * 1024 // array("Q").itemsize
        and slots <= max(1, count * 4)
    )
    values = array("Q", [0]) * slots if use_array else {}
    with open_text(gfa) as handle:
        for raw in handle:
            if not raw.startswith("S\t"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            length = segment_length_from_fields(fields)
            if length <= 0:
                continue
            segment_id = fields[1]
            if use_array:
                values[int(segment_id)] = length
            else:
                values[segment_id] = length
    return SegmentLengthIndex(values)


def write_all_sv_position(
    outdir: Path,
    gfa: Path,
    vcf: Path,
    min_len: int,
    sv_mode: str,
    records_spool: Optional[Path] = None,
) -> Path:
    """Write every size-filtered VCF SV and all matching GFA W-path positions.

    Rows are emitted per SV graph segment occurrence. SVs with no segment token,
    or whose tokens do not occur on a W path, are retained with a status row so
    the table still accounts for every SV passing the module's SV filter.
    Graph coordinates are 0-based half-open coordinates within each W path.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    needed: Set[str] = set()
    temporary_spool = records_spool is None
    if temporary_spool:
        fd, spool_name = tempfile.mkstemp(prefix="pggt_sv_records_", suffix=".jsonl", dir=str(outdir))
        os.close(fd)
        records_spool = Path(spool_name)
        try:
            with records_spool.open("w", encoding="utf-8") as spool:
                _spool_filtered_sv_records(vcf, min_len, sv_mode, spool, needed)
        except Exception:
            records_spool.unlink(missing_ok=True)
            raise
    else:
        with records_spool.open(encoding="utf-8") as spool:
            for raw in spool:
                item = json.loads(raw)
                needed.update(item["tokens"])

    lengths = load_sv_segment_lengths(gfa) if needed else SegmentLengthIndex({})

    outdir.mkdir(parents=True, exist_ok=True)
    output = outdir / "all_SV_position.tsv"
    fields = [
        "sv_key", "vcf_chrom", "vcf_pos", "vcf_end", "vcf_id", "sv_type",
        "ref", "alt", "ref_len", "max_alt_len", "filter", "info",
        "alt_samples", "genotypes", "graph_segment", "segment_orientation",
        "graph_sample", "graph_haplotype", "graph_chrom", "graph_start0",
        "graph_end0", "graph_position_status",
    ]
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        occurrences: Dict[str, List[Tuple[str, str, str, str, int, int]]] = defaultdict(list)
        if needed and lengths:
            with open_text(gfa) as graph:
                for raw in graph:
                    if not raw.startswith("W\t"):
                        continue
                    parts = raw.rstrip("\n").split("\t")
                    if len(parts) < 7:
                        continue
                    sample, haplotype, chrom = parts[1], parts[2], parts[3]
                    current: Optional[int] = int(parts[4])
                    for segment_id, orientation in parse_walk(parts[6]):
                        length = lengths.get(segment_id)
                        if length is None:
                            current = None
                            continue
                        if current is None:
                            continue
                        start, end = current, current + length
                        if segment_id in needed:
                            occurrences[segment_id].append(
                                (orientation, sample, haplotype, chrom, start, end)
                            )
                        current = end

        with records_spool.open(encoding="utf-8") as spool:
            for raw in spool:
                item = json.loads(raw)
                record = VcfRecord(**item["record"])
                sv_type, ref_len, max_alt_len, tokens = (
                    item["sv_type"], item["ref_len"], item["max_alt_len"], item["tokens"]
                )
                genotype_values = [f"{sample}:{value}" for sample, value in record.sample_values.items()]
                alt_samples = [
                    sample for sample, value in record.sample_values.items()
                    if genotype_has_alt(value, record.fmt)
                ]
                common = {
                    "sv_key": vcf_record_key(record),
                    "vcf_chrom": record.chrom,
                    "vcf_pos": record.pos,
                    "vcf_end": vcf_end0(record),
                    "vcf_id": record.vcf_id,
                    "sv_type": sv_type,
                    "ref": record.ref,
                    "alt": record.alt,
                    "ref_len": ref_len,
                    "max_alt_len": max_alt_len,
                    "filter": record.flt,
                    "info": record.info,
                    "alt_samples": ",".join(alt_samples) if alt_samples else "NA",
                    "genotypes": ";".join(genotype_values) if genotype_values else "NA",
                }
                if not tokens:
                    writer.writerow({**common, "graph_segment": "NA", "graph_position_status": "NO_GRAPH_SEGMENT_TOKEN"})
                    continue
                for token in tokens:
                    hits = occurrences.get(token, [])
                    if not hits:
                        writer.writerow({
                            **common, "graph_segment": token,
                            "graph_position_status": "SEGMENT_NOT_ON_W_PATH" if token in lengths else "SEGMENT_LENGTH_NOT_FOUND",
                        })
                        continue
                    for orientation, sample, haplotype, chrom, start, end in hits:
                        writer.writerow({
                            **common,
                            "graph_segment": token,
                            "segment_orientation": orientation,
                            "graph_sample": sample,
                            "graph_haplotype": haplotype,
                            "graph_chrom": chrom,
                            "graph_start0": start,
                            "graph_end0": end,
                            "graph_position_status": "MAPPED",
                        })
    if temporary_spool:
        records_spool.unlink(missing_ok=True)
    return output


def _spool_filtered_sv_records(vcf: Path, min_len: int, sv_mode: str, spool, needed=None) -> Set[str]:
    token_set = needed if needed is not None else set()
    for _samples, record in parse_vcf(vcf):
        if record is None:
            continue
        passed, sv_type, ref_len, max_alt_len = is_sv_record(
            record.ref, record.alt, record.info, min_len, sv_mode, record.pos
        )
        if not passed:
            continue
        tokens = list(dict.fromkeys(segment_tokens(record.vcf_id, record.info)))
        token_set.update(tokens)
        spool.write(json.dumps({
            "record": record.__dict__, "sv_type": sv_type, "ref_len": ref_len,
            "max_alt_len": max_alt_len, "tokens": tokens,
        }, separators=(",", ":")) + "\n")
    return token_set


def write_outputs(
    outdir: Path,
    genes: Sequence[Gene],
    gene_segments: Dict[Tuple[str, str], List[str]],
    segment_genes: Dict[str, Set[Tuple[str, str]]],
    components: Dict[str, Dict[str, List[str]]],
    vcf: Path,
    ref_sample: str,
    include_reference_regions: bool,
    min_len: int,
    sv_mode: str,
    sv_records_spool: Optional[Path] = None,
) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    gene_by_key = {(gene.sample, gene.gene_id): gene for gene in genes}
    gene_hits: Dict[Tuple[str, str], List[Dict[str, str]]] = defaultdict(list)

    detail_path = outdir / "component_gene_sv.tsv"
    with ExitStack() as stack:
        handle = stack.enter_context(detail_path.open("w", encoding="utf-8", newline=""))
        sv_spool = (
            stack.enter_context(sv_records_spool.open("w", encoding="utf-8"))
            if sv_records_spool is not None else None
        )
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "component_id", "sample", "gene_id", "gene_chr", "gene_start",
            "gene_end", "sv_chrom", "sv_start", "sv_end", "vcf_id", "sv_type",
            "ref_len", "max_alt_len", "genotype", "matched_segments", "info_AT",
        ])
        vcf_samples: List[str] = []
        for samples, record in parse_vcf(vcf):
            if record is None:
                vcf_samples = samples
                missing = {sample for sample_map in components.values() for sample in sample_map} - set(samples) - {ref_sample}
                if missing:
                    raise ValueError(f"non-reference samples missing from VCF: {sorted(missing)}")
                continue
            passed, sv_type, ref_len, max_alt_len = is_sv_record(
                record.ref, record.alt, record.info, min_len, sv_mode, record.pos
            )
            if not passed:
                continue
            if sv_spool is not None:
                tokens = list(dict.fromkeys(segment_tokens(record.vcf_id, record.info)))
                sv_spool.write(json.dumps({
                    "record": record.__dict__, "sv_type": sv_type,
                    "ref_len": ref_len, "max_alt_len": max_alt_len,
                    "tokens": tokens,
                }, separators=(",", ":")) + "\n")
            matched_gene_segments: Dict[Tuple[str, str], Set[str]] = defaultdict(set)
            for segment_id in segment_tokens(record.vcf_id, record.info):
                for gene_key in segment_genes.get(segment_id, set()):
                    sample, _gene_id = gene_key
                    if sample == ref_sample:
                        if not include_reference_regions:
                            continue
                    elif sample not in vcf_samples or not genotype_has_alt(
                        record.sample_values.get(sample, "."), record.fmt
                    ):
                        continue
                    matched_gene_segments[gene_key].add(segment_id)
            if not matched_gene_segments:
                continue
            at = info_value(record.info, "AT") or ""
            sv_start0 = record.pos - 1
            sv_end = vcf_end0(record)
            for gene_key, matched_segments in sorted(matched_gene_segments.items()):
                gene = gene_by_key.get(gene_key)
                if gene is None:
                    continue
                genotype = ("REF_REGION" if gene.sample == ref_sample
                            else record.sample_values[gene.sample])
                row = {
                    "component_id": gene.component_id,
                    "sample": gene.sample,
                    "gene_id": gene.gene_id,
                    "sv_key": vcf_record_key(record),
                }
                gene_hits[gene_key].append(row)
                writer.writerow([
                    gene.component_id,
                    gene.sample,
                    gene.gene_id,
                    gene.chrom,
                    gene.start0 + 1,
                    gene.end0,
                    record.chrom,
                    sv_start0 + 1,
                    sv_end,
                    record.vcf_id,
                    sv_type,
                    ref_len,
                    max_alt_len,
                    genotype,
                    ",".join(sorted(matched_segments)),
                    at,
                ])

    segment_path = outdir / "gene_graph_segments.tsv"
    with segment_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["component_id", "sample", "gene_id", "segment_count", "segments"])
        for gene in genes:
            key = (gene.sample, gene.gene_id)
            segments = gene_segments.get(key, [])
            writer.writerow([
                gene.component_id,
                gene.sample,
                gene.gene_id,
                len(segments),
                ",".join(segments) if segments else "NA",
            ])

    summary_path = outdir / "component_sv_summary.tsv"
    matrix_path = outdir / "component_sv_matrix.tsv"
    sample_names = sorted({sample for sample_map in components.values() for sample in sample_map})
    with summary_path.open("w", encoding="utf-8", newline="") as summary, \
        matrix_path.open("w", encoding="utf-8", newline="") as matrix:
        summary_writer = csv.writer(summary, delimiter="\t")
        matrix_writer = csv.writer(matrix, delimiter="\t")
        summary_writer.writerow([
            "component_id", "total_genes", "sv_gene_count", "sv_samples",
            "sv_gene_ids", "sv_record_count",
        ])
        matrix_writer.writerow(["component_id", *sample_names])
        for component_id, sample_map in components.items():
            total = sum(len(values) for values in sample_map.values())
            sv_gene_ids: List[str] = []
            sv_samples: Set[str] = set()
            sv_records: Set[str] = set()
            matrix_values: List[str] = []
            for sample in sample_names:
                genes_in_sample = sample_map.get(sample, [])
                sample_sv_genes = []
                for gene_id in genes_in_sample:
                    hits = gene_hits.get((sample, gene_id), [])
                    if hits:
                        sample_sv_genes.append(gene_id)
                        sv_gene_ids.append(f"{sample}|{gene_id}")
                        sv_samples.add(sample)
                        sv_records.update(hit["sv_key"] for hit in hits)
                matrix_values.append(",".join(sample_sv_genes) if sample_sv_genes else "no_SV")
            summary_writer.writerow([
                component_id,
                total,
                len(sv_gene_ids),
                ",".join(sorted(sv_samples)) if sv_samples else "NA",
                ",".join(sv_gene_ids) if sv_gene_ids else "NA",
                len(sv_records),
            ])
            matrix_writer.writerow([component_id, *matrix_values])

    metadata_path = outdir / "component_sv_metadata.tsv"
    with metadata_path.open("w", encoding="utf-8") as handle:
        handle.write("key\tvalue\n")
        handle.write(f"sv_min_len\t{min_len}\n")
        handle.write(f"sv_mode\t{sv_mode}\n")
        handle.write(f"ref_sample\t{ref_sample or 'NA'}\n")
        handle.write(f"include_reference_regions\t{include_reference_regions}\n")
        handle.write(f"genes_with_segments\t{sum(1 for v in gene_segments.values() if v)}\n")
        handle.write(f"unique_target_segments\t{len(segment_genes)}\n")
        handle.write(f"detail_table\t{detail_path}\n")
        handle.write(f"all_sv_position_table\t{outdir / 'all_SV_position.tsv'}\n")


def main() -> int:
    args = parse_args()
    try:
        for path, label in (
            (args.component_table, "component table"),
            (args.gff_dir, "GFF directory"),
            (args.gfa, "GFA"),
            (args.vcf, "VCF"),
        ):
            if label.endswith("directory"):
                if not path.is_dir():
                    raise ValueError(f"{label} not found: {path}")
            elif not path.is_file():
                raise ValueError(f"{label} not found: {path}")

        if args.sv_min_len < 1:
            raise ValueError("--sv-min-len must be positive")
        component_samples, components = read_component_table(args.component_table)
        samples = read_samples(args.samples, component_samples)
        if len(samples) != len(set(samples)) or set(samples) != set(component_samples):
            raise ValueError("--samples must contain each component-table sample exactly once")
        if args.ref_sample and args.ref_sample not in samples:
            raise ValueError("--ref-sample is absent from component samples")
        gff_lookup = load_gff_genes(args.gff_dir, samples, args.gff_suffix, args.id_attribute)
        genes = component_genes(components, gff_lookup)
        target_pairs = {(gene.sample, chrom_key(gene.chrom)) for gene in genes}
        walk_cache, needed, cached_walks = cache_walks_and_needed_segments(
            args.gfa, target_pairs, args.outdir
        )
        lengths = load_segment_lengths(args.gfa, needed)
        gene_segments, segment_genes = map_gene_segments(genes, walk_cache, lengths)
        write_outputs(
            args.outdir,
            genes,
            gene_segments,
            segment_genes,
            components,
            args.vcf,
            args.ref_sample,
            args.include_reference_regions,
            args.sv_min_len,
            args.sv_mode,
            args.outdir / ".all_SV_records.jsonl",
        )
        all_sv_path = write_all_sv_position(
            args.outdir, args.gfa, args.vcf, args.sv_min_len, args.sv_mode,
            args.outdir / ".all_SV_records.jsonl",
        )
        (args.outdir / ".all_SV_records.jsonl").unlink(missing_ok=True)
        print(f"component_sv_outdir\t{args.outdir}")
        print(f"component_count\t{len(components)}")
        print(f"gene_count\t{len(genes)}")
        print(f"cached_w_paths\t{cached_walks}")
        print(f"unique_target_segments\t{len(segment_genes)}")
        print(f"all_sv_position\t{all_sv_path}")
        return 0
    except (OSError, ValueError, csv.Error) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
