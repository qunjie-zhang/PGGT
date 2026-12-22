#!/usr/bin/env python3
"""Score every gene, reuse compatible Pfam results, and mark noncoding IDs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import heapq
import json
import math
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from collections import defaultdict
from pathlib import Path


META_COLUMNS = {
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
STOP_CODONS = {"TAA", "TAG", "TGA"}
RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
COMPONENT_SCORE_THRESHOLDS = {
    "singleton": 1.0,
    "one_to_one_partial": 0.9,
    "one_to_one_allele": 0.8,
    "one_to_many_supported": 0.8,
}
STRONG_CODING_MIN_EXON_LENGTH = 200
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-table", type=Path, required=True)
    parser.add_argument("--expression-dir", type=Path, help="Optional FPKM directory; omit to skip expression scoring")
    parser.add_argument("--fasta-dir", type=Path, required=True)
    parser.add_argument("--gff-dir", type=Path, required=True)
    parser.add_argument("--pfam-hmm", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=20)
    parser.add_argument("--parallel-jobs", type=int, default=1)
    parser.add_argument(
        "--scoring-mode",
        choices=(1, 2),
        type=int,
        default=1,
        help="1: legacy rule score; 2: k-mer Bagging-PU score",
    )
    parser.add_argument("--ml-threshold", type=float, default=0.18)
    parser.add_argument("--ml-estimators", type=int, default=10)
    parser.add_argument("--ml-random-seed", type=int, default=20_261_113)
    parser.add_argument("--ml-min-cds-length", type=int, default=90)
    parser.add_argument("--ml-min-hexamers", type=int, default=10)
    parser.add_argument("--ml-component-cosine", type=float, default=0.95)
    parser.add_argument(
        "--swissprot-rescue",
        choices=("auto", "required", "off"),
        default="auto",
        help=(
            "mode-2 curated homology rescue: auto runs when --swissprot-db "
            "is supplied, required fails without it, and off disables it"
        ),
    )
    parser.add_argument(
        "--swissprot-db",
        type=Path,
        help="Swiss-Prot DIAMOND database (.dmnd) for mode-2 rescue",
    )
    parser.add_argument("--swissprot-strict-short-aa", type=int, default=100)
    parser.add_argument("--swissprot-tier-boundary-aa", type=int, default=200)
    parser.add_argument("--swissprot-short-pident", type=float, default=40.0)
    parser.add_argument("--swissprot-short-qcov", type=float, default=0.70)
    parser.add_argument("--swissprot-short-evalue", type=float, default=1e-5)
    parser.add_argument("--swissprot-long-pident", type=float, default=30.0)
    parser.add_argument("--swissprot-long-qcov", type=float, default=0.50)
    parser.add_argument("--swissprot-long-evalue", type=float, default=1e-10)
    parser.add_argument(
        "--swissprot-te-keywords",
        default=(
            "transposon,retrotransposon,transposase,retroviral,gag-pol,"
            "retroelement"
        ),
        help="comma-separated case-insensitive title keywords to reject",
    )
    parser.add_argument(
        "--previous-pfam-results",
        type=Path,
        help=(
            "previous 07.pfam_scores.tsv file or PGGT result directory; "
            "protein SHA256 values are validated and missing sequences are scanned"
        ),
    )
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def mark_noncoding_gene_id(gene_id: str) -> str:
    """Create a deterministic noncoding ID without assuming a species format."""
    output, substitutions = re.subn(r"(?<!n)g(?=\d+$)", "ng", gene_id, count=1)
    return output if substitutions == 1 else f"{gene_id}.ng"


def parse_attrs(text: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in text.strip().split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
        elif " " in item:
            key, value = item.split(" ", 1)
            value = value.strip('"')
        else:
            continue
        attrs[key] = value
    return attrs


def find_gff(gff_dir: Path, sample: str) -> Path:
    candidates = [
        gff_dir / f"{sample}.renamed.sorted.chr.gff3",
        gff_dir / f"{sample}.gff3",
        gff_dir / f"{sample}.gff",
    ]
    for path in candidates:
        if path.is_file() and path.stat().st_size:
            return path
    raise FileNotFoundError(f"cannot find GFF for {sample} in {gff_dir}")


def find_fasta(fasta_dir: Path, sample: str) -> Path:
    extensions = (".fa", ".fasta", ".fna", ".fas")
    candidates = [fasta_dir / f"{sample}{ext}" for ext in extensions]
    for path in candidates:
        if path.is_file() and path.stat().st_size:
            return path
    matches = sorted(
        path for path in fasta_dir.iterdir()
        if path.is_file()
        and sample.lower() in path.name.lower()
        and path.suffix.lower() in extensions
    )
    if matches:
        return matches[0]
    raise FileNotFoundError(f"cannot find FASTA for {sample} in {fasta_dir}")


class IndexedFasta:
    def __init__(self, fasta_path: Path):
        self.fasta_path = fasta_path
        self.index: dict[str, dict[str, int]] = {}
        index_path = Path(str(fasta_path) + ".fai")
        if not index_path.is_file():
            raise FileNotFoundError(f"missing FASTA index: {index_path}")
        with index_path.open() as handle:
            for line in handle:
                chrom, length, offset, line_bases, line_width = line.rstrip("\n").split("\t")[:5]
                self.index[chrom] = {
                    "length": int(length),
                    "offset": int(offset),
                    "line_bases": int(line_bases),
                    "line_width": int(line_width),
                }
        self.handle = fasta_path.open("rb")

    def close(self) -> None:
        self.handle.close()

    def fetch(self, chrom: str, start: int, end: int) -> str:
        if chrom not in self.index or start < 1 or end < start:
            return ""
        info = self.index[chrom]
        start0 = start - 1
        length = end - start + 1
        line_bases = info["line_bases"]
        line_width = info["line_width"]
        offset = info["offset"] + (start0 // line_bases) * line_width + (start0 % line_bases)
        self.handle.seek(offset)
        chunks: list[bytes] = []
        remaining = length
        while remaining > 0:
            chunk = self.handle.read(remaining + remaining // line_bases + 2)
            if not chunk:
                break
            sequence = chunk.replace(b"\n", b"").replace(b"\r", b"")
            if len(sequence) > remaining:
                sequence = sequence[:remaining]
            chunks.append(sequence)
            remaining -= len(sequence)
        return b"".join(chunks).decode("ascii").upper()


def parse_gff(path: Path, wanted_genes: set[str]):
    genes: set[str] = set()
    transcripts: dict[str, dict[str, str]] = {}
    transcript_to_gene: dict[str, str] = {}
    exons: defaultdict[str, list[tuple[int, int]]] = defaultdict(list)
    cds: defaultdict[str, list[dict[str, object]]] = defaultdict(list)
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _source, feature, start, end, _score, strand, phase, attr_text = parts
            start_i, end_i = int(start), int(end)
            attrs = parse_attrs(attr_text)
            if feature == "gene":
                gene_id = attrs.get("ID") or attrs.get("geneID") or attrs.get("Name")
                if gene_id in wanted_genes:
                    genes.add(gene_id)
            elif feature in {"mRNA", "transcript"}:
                transcript_id = attrs.get("ID")
                parent = attrs.get("Parent") or attrs.get("geneID")
                if not transcript_id or not parent:
                    continue
                for gene_id in parent.split(","):
                    if gene_id in wanted_genes:
                        transcripts[transcript_id] = {
                            "gene_id": gene_id,
                            "chrom": chrom,
                            "strand": strand,
                        }
                        transcript_to_gene[transcript_id] = gene_id
                        break
            elif feature == "exon":
                for parent in attrs.get("Parent", "").split(","):
                    if parent in transcript_to_gene:
                        exons[parent].append((start_i, end_i))
            elif feature == "CDS":
                for parent in attrs.get("Parent", "").split(","):
                    if parent in transcript_to_gene:
                        cds[parent].append({
                            "chrom": chrom,
                            "start": start_i,
                            "end": end_i,
                            "strand": strand,
                            "phase": phase,
                        })
    return genes, transcripts, exons, cds


def feature_length(features: list[tuple[int, int]]) -> int:
    return sum(end - start + 1 for start, end in features)


def choose_representatives(genes, transcripts, exons, cds):
    by_gene: defaultdict[str, list[str]] = defaultdict(list)
    for transcript_id, info in transcripts.items():
        by_gene[info["gene_id"]].append(transcript_id)
    result: dict[str, str | None] = {}
    for gene_id in genes:
        candidates = by_gene.get(gene_id, [])
        candidates.sort(
            key=lambda tid: (
                sum(int(seg["end"]) - int(seg["start"]) + 1 for seg in cds.get(tid, [])),
                feature_length(exons.get(tid, [])),
                -len(tid),
                tid,
            ),
            reverse=True,
        )
        result[gene_id] = candidates[0] if candidates else None
    return result


def extract_sequence(fasta: IndexedFasta, transcript: dict[str, str], segments) -> str:
    ordered = sorted(segments, key=lambda segment: int(segment["start"]))
    sequence = "".join(
        fasta.fetch(segment["chrom"], int(segment["start"]), int(segment["end"]))
        for segment in ordered
    )
    if transcript["strand"] == "-":
        sequence = sequence.translate(RC_TABLE)[::-1]
    return sequence.upper()


def cds_phase_consistent(segments, strand: str) -> bool:
    """Validate GFF3 CDS phases in biological transcript order."""
    ordered = sorted(
        segments,
        key=lambda segment: int(segment["start"]),
        reverse=strand == "-",
    )
    if not ordered:
        return False
    cumulative_length = 0
    for index, segment in enumerate(ordered):
        phase = str(segment.get("phase", "."))
        if phase not in {"0", "1", "2"}:
            return False
        expected = 0 if index == 0 else (3 - cumulative_length % 3) % 3
        if int(phase) != expected:
            return False
        cumulative_length += int(segment["end"]) - int(segment["start"]) + 1
    return True


def translate_if_possible(sequence: str) -> str:
    if not sequence or len(sequence) % 3 != 0:
        return ""
    codons = [sequence[index : index + 3] for index in range(0, len(sequence), 3)]
    if any(any(base not in "ACGT" for base in codon) for codon in codons):
        return ""
    if any(codon in STOP_CODONS for codon in codons[:-1]):
        return ""
    protein = "".join(CODON_TABLE[codon] for codon in codons)
    if protein.endswith("*"):
        protein = protein[:-1]
    return protein


def assess_cds(sequence: str) -> tuple[bool, str, str]:
    reasons: list[str] = []
    if not sequence:
        return False, "missing_cds_sequence", ""
    if len(sequence) % 3 != 0:
        reasons.append("length_not_multiple_of_3")
    if sequence[:3] != "ATG":
        reasons.append("missing_atg_start")
    codons = [sequence[index : index + 3] for index in range(0, len(sequence) - 2, 3)]
    if not codons or codons[-1] not in STOP_CODONS:
        reasons.append("missing_terminal_stop")
    if any(codon in STOP_CODONS for codon in codons[:-1]):
        reasons.append("internal_stop")
    if any(base not in "ACGT" for base in sequence):
        reasons.append("ambiguous_base")
    protein = translate_if_possible(sequence)
    if not protein:
        reasons.append("cannot_translate_protein")
    return not reasons, "PASS" if not reasons else ";".join(reasons), protein


def singleton_gene(row: dict[str, str], samples: list[str]) -> tuple[str | None, str | None]:
    present: list[tuple[str, str]] = []
    for sample in samples:
        for raw_gene in (row.get(sample) or "").split(","):
            gene = raw_gene.strip()
            if gene and gene != "NA":
                present.append((sample, gene))
    if len(present) != 1:
        return None, None
    return present[0]


def row_genes(row: dict[str, str], samples: list[str]) -> list[tuple[str, str]]:
    """Return every sample|gene entry present in a component row."""
    present: list[tuple[str, str]] = []
    for sample in samples:
        raw = (row.get(sample) or "NA").strip()
        if not raw or raw == "NA":
            continue
        for gene in raw.split(","):
            gene = gene.strip()
            if gene and gene != "NA":
                present.append((sample, gene))
    return present


def collect_score_targets(
    component_rows: list[dict[str, str]],
    samples: list[str],
) -> tuple[list[dict[str, object]], defaultdict[str, set[str]]]:
    """Collect every unique gene from every component for scoring."""
    score_targets: list[dict[str, object]] = []
    scored_nodes: set[str] = set()
    wanted_genes: defaultdict[str, set[str]] = defaultdict(set)
    for row in component_rows:
        component_class = row.get("component_class")
        component_id = row.get("filtered_component_id", "")
        entries = row_genes(row, samples)
        if not entries:
            raise ValueError(f"component row has no genes: {component_id}")
        na_count, na_fraction = partial_na_fraction(row, samples)
        for sample, gene_id in entries:
            node_id = f"{sample}|{gene_id}"
            if node_id in scored_nodes:
                raise ValueError(f"duplicate scored gene: {node_id}")
            scored_nodes.add(node_id)
            score_targets.append({
                "row": row,
                "component_id": component_id,
                "component_class": component_class,
                "target_kind": component_class,
                "sample": sample,
                "gene_id": gene_id,
                "node_id": node_id,
                "na_count": na_count,
                "na_fraction": na_fraction,
            })
            wanted_genes[sample].add(gene_id)
    return score_targets, wanted_genes


def partial_na_fraction(row: dict[str, str], samples: list[str]) -> tuple[int, float]:
    """Return NA sample count and fraction for a component row."""
    na_count = sum(
        1 for sample in samples
        if not (row.get(sample) or "NA").strip()
        or (row.get(sample) or "NA").strip() == "NA"
    )
    return na_count, na_count / len(samples) if samples else 0.0


def find_expression_file(expression_dir: Path, sample: str) -> Path:
    candidates = [expression_dir / f"{sample}.FPKM.tsv", expression_dir / f"{sample}.expression.tsv"]
    for path in candidates:
        if path.is_file() and path.stat().st_size:
            return path
    raise FileNotFoundError(f"cannot find FPKM table for {sample} in {expression_dir}")


def read_expression(expression_dir: Path, samples: list[str]) -> dict[str, dict[str, float]]:
    result: dict[str, dict[str, float]] = {}
    for sample in samples:
        path = find_expression_file(expression_dir, sample)
        values: dict[str, float] = {}
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not reader.fieldnames or "Gene_ID" not in reader.fieldnames:
                raise ValueError(f"missing Gene_ID column: {path}")
            columns = [column for column in reader.fieldnames if column.endswith("_FPKM")]
            if not columns:
                raise ValueError(f"no *_FPKM columns in {path}")
            for row in reader:
                gene_id = (row.get("Gene_ID") or "").strip()
                if gene_id:
                    values[gene_id] = max(float(row.get(column) or 0.0) for column in columns)
        result[sample] = values
    return result


def expression_score(value: float | None) -> tuple[float, str]:
    if value is None or value <= 0:
        return 0.0, "no_expression"
    if value < 0.1:
        return 0.1, "0<FPKM<0.1"
    if value < 1:
        truncated = math.floor(value * 100.0 + 1e-12) / 100.0
        return truncated, "0.1<=FPKM<1"
    return 1.0, ">=1"


def exon_score(length: int) -> tuple[float, str]:
    if length < 200:
        return 0.0, "<200"
    if length <= 499:
        return 0.1, "200-499"
    if length <= 999:
        return 0.2, "500-999"
    if length <= 1499:
        return 0.3, "1000-1499"
    if length <= 1999:
        return 0.4, "1500-1999"
    return 0.5, ">=2000"


def classify_gene(
    component_class: str,
    total_score: float,
    cds_complete: bool,
    pfam_status: str,
    exon_total_length: int,
) -> tuple[str, float, bool, str]:
    """Classify one gene using component priors and strong coding evidence."""
    try:
        threshold = COMPONENT_SCORE_THRESHOLDS[component_class]
    except KeyError as error:
        supported = ", ".join(sorted(COMPONENT_SCORE_THRESHOLDS))
        raise ValueError(
            f"unsupported component_class {component_class!r}; "
            f"expected one of: {supported}"
        ) from error

    strong_coding_rescue = (
        cds_complete
        and pfam_status == "PASS"
        and exon_total_length > STRONG_CODING_MIN_EXON_LENGTH
    )
    if strong_coding_rescue:
        return "PASS", threshold, True, "STRONG_CODING_EVIDENCE"
    if total_score >= threshold:
        return "PASS", threshold, False, "SCORE_MEETS_COMPONENT_THRESHOLD"
    return "NOCODING", threshold, False, "SCORE_BELOW_COMPONENT_THRESHOLD"


def process_scoring_sample(
    sample: str,
    wanted: set[str],
    gff_dir: Path,
    fasta_dir: Path,
):
    gff_path = find_gff(gff_dir, sample)
    fasta_path = find_fasta(fasta_dir, sample)
    genes, transcripts, exons, cds = parse_gff(gff_path, wanted)
    representatives = choose_representatives(genes, transcripts, exons, cds)
    fasta = IndexedFasta(fasta_path)
    proteins: dict[str, str] = {}
    cds_output: dict[str, dict[str, object]] = {}
    exon_output: dict[str, dict[str, object]] = {}
    try:
        for gene_id in sorted(wanted):
            node_id = f"{sample}|{gene_id}"
            tx = representatives.get(gene_id)
            transcript = transcripts.get(tx) if tx else None
            sequence = (
                extract_sequence(fasta, transcript, cds.get(tx, []))
                if transcript else ""
            )
            complete, cds_reason, protein = assess_cds(sequence)
            phase_complete = cds_phase_consistent(
                cds.get(tx, []), transcript["strand"]
            ) if transcript else False
            if complete and not phase_complete:
                complete = False
                cds_reason = "inconsistent_cds_phase"
            if protein:
                proteins[node_id] = protein
            cds_output[node_id] = {
                "sample": sample,
                "transcript": tx or "NA",
                "_sequence": sequence,
                "cds_length": str(len(sequence)) if sequence else "NA",
                "protein_length": str(len(protein)) if protein else "0",
                "complete": complete,
                "phase_complete": phase_complete,
                "score": 0.2 if complete else -0.5,
                "reason": cds_reason,
            }
            exon_length = feature_length(exons.get(tx, [])) if tx else 0
            exon_points, exon_class = exon_score(exon_length)
            exon_output[node_id] = {
                "sample": sample,
                "transcript": tx or "NA",
                "exon_total_length": str(exon_length),
                "exon_class": exon_class,
                "score": exon_points,
            }
    finally:
        fasta.close()
    return proteins, cds_output, exon_output


def prepare_hmm(hmm_path: Path, tmp_dir: Path) -> Path:
    indexes = [Path(str(hmm_path) + suffix) for suffix in (".h3f", ".h3i", ".h3m", ".h3p")]
    if all(path.is_file() and path.stat().st_size for path in indexes):
        return hmm_path
    if shutil.which("hmmpress") is None:
        raise RuntimeError("hmmpress is required when Pfam index files are missing")
    local_hmm = tmp_dir / hmm_path.name
    shutil.copy2(hmm_path, local_hmm)
    subprocess.run(["hmmpress", str(local_hmm)], check=True)
    return local_hmm


def fasta_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    sequence: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(sequence)))
                name = line[1:].split()[0]
                sequence = []
            elif name is not None:
                sequence.append(line)
    if name is not None:
        records.append((name, "".join(sequence)))
    return records


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_fasta_records(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for index in range(0, len(sequence), 60):
                handle.write(sequence[index : index + 60] + "\n")


def balance_fasta_records(
    records: list[tuple[str, str]],
    jobs: int,
) -> list[list[tuple[str, str]]]:
    """Greedily balance chunks by total amino-acid count."""
    chunks: list[list[tuple[str, str]]] = [[] for _ in range(jobs)]
    heap = [(0, index) for index in range(jobs)]
    heapq.heapify(heap)
    for record in sorted(records, key=lambda item: (-len(item[1]), item[0])):
        load, index = heapq.heappop(heap)
        chunks[index].append(record)
        heapq.heappush(heap, (load + len(record[1]), index))
    for chunk in chunks:
        chunk.sort(key=lambda item: item[0])
    return chunks


def prepare_pfam_work(
    protein_fasta: Path,
    hmm_path: Path,
    tmp_dir: Path,
    parallel_jobs: int,
) -> tuple[Path, Path, int, int]:
    records = fasta_records(protein_fasta)
    if not records:
        raise RuntimeError("no Pfam-eligible protein sequences")

    jobs = min(parallel_jobs, len(records))
    query_sha = sha256_file(protein_fasta)
    hmm_stat = hmm_path.stat()
    work_key = f"{query_sha[:16]}.pfam_{hmm_stat.st_size}_{int(hmm_stat.st_mtime)}.j{jobs}"
    work_dir = tmp_dir / "06.pfam_work" / work_key
    chunk_dir = work_dir / "queries"
    scan_dir = work_dir / "scan"
    work_dir.mkdir(parents=True, exist_ok=True)
    scan_dir.mkdir(parents=True, exist_ok=True)

    complete_marker = chunk_dir / ".complete"
    if chunk_dir.exists() and not complete_marker.exists():
        raise RuntimeError(f"incomplete Pfam query directory exists: {chunk_dir}")
    if not complete_marker.exists():
        temporary_dir = work_dir / f"queries.tmp.{os.getpid()}.{time.time_ns()}"
        temporary_dir.mkdir()
        chunks = balance_fasta_records(records, jobs)
        for index, chunk in enumerate(chunks, start=1):
            write_fasta_records(temporary_dir / f"query.{index:03d}.fa", chunk)
        (temporary_dir / ".complete").write_text(
            f"query_sha256={query_sha}\nquery_count={len(records)}\nchunks={jobs}\n",
            encoding="utf-8",
        )
        temporary_dir.replace(chunk_dir)
    else:
        expected = [chunk_dir / f"query.{index:03d}.fa" for index in range(1, jobs + 1)]
        if any(not path.is_file() or path.stat().st_size == 0 for path in expected):
            raise RuntimeError(f"Pfam query cache is incomplete: {chunk_dir}")
    return chunk_dir, scan_dir, jobs, len(records)


def run_hmmscan_chunk(
    hmm_path: Path,
    chunk: Path,
    domtblout: Path,
    log_path: Path,
    done_file: Path,
    cpu_per_scan: int,
) -> None:
    if domtblout.is_file() and domtblout.stat().st_size > 0 and done_file.is_file():
        return
    tmp_domtblout = Path(f"{domtblout}.tmp.{os.getpid()}")
    tmp_log = Path(f"{log_path}.tmp.{os.getpid()}")
    with tmp_log.open("w") as log:
        result = subprocess.run(
            [
                "hmmscan",
                "--cpu",
                str(cpu_per_scan),
                "--noali",
                "--domE",
                "1e-5",
                "--domtblout",
                str(tmp_domtblout),
                str(hmm_path),
                str(chunk),
            ],
            stdout=subprocess.DEVNULL,
            stderr=log,
            check=False,
        )
    if result.returncode != 0:
        failed_log = Path(f"{log_path}.failed.{os.getpid()}")
        tmp_log.replace(failed_log)
        raise RuntimeError(f"hmmscan failed for {chunk}; see {failed_log}")
    if not tmp_domtblout.is_file() or tmp_domtblout.stat().st_size == 0:
        raise RuntimeError(f"hmmscan produced an empty result for {chunk}")
    tmp_domtblout.replace(domtblout)
    tmp_log.replace(log_path)
    done_file.write_text("completed\n", encoding="utf-8")


def merge_domtblout(paths: list[Path], output: Path) -> None:
    with output.open("w") as merged:
        header_written = False
        for path in paths:
            with path.open() as handle:
                for line in handle:
                    if line.startswith("#"):
                        if not header_written:
                            merged.write(line)
                    else:
                        merged.write(line)
            header_written = True
        merged.write(f"# Merged from {len(paths)} complete hmmscan chunks\n")


def run_hmmscan(
    hmm_path: Path,
    protein_fasta: Path,
    domtblout: Path,
    log_path: Path,
    threads: int,
    parallel_jobs: int,
    tmp_dir: Path,
) -> None:
    if not protein_fasta.stat().st_size:
        domtblout.write_text("", encoding="utf-8")
        log_path.write_text("No Pfam-eligible protein sequences; hmmscan skipped.\n", encoding="utf-8")
        return
    if shutil.which("hmmscan") is None:
        raise RuntimeError("hmmscan not found in PATH")

    chunk_dir, scan_dir, jobs, query_count = prepare_pfam_work(
        protein_fasta, hmm_path, tmp_dir, parallel_jobs
    )
    cpu_per_scan = max(1, threads // jobs)
    chunks = [chunk_dir / f"query.{index:03d}.fa" for index in range(1, jobs + 1)]
    scan_outputs = [scan_dir / f"query.{index:03d}.domtblout" for index in range(1, jobs + 1)]

    with ThreadPoolExecutor(max_workers=jobs) as executor:
        futures = []
        for index, chunk in enumerate(chunks, start=1):
            futures.append(
                executor.submit(
                    run_hmmscan_chunk,
                    hmm_path,
                    chunk,
                    scan_outputs[index - 1],
                    scan_dir / f"query.{index:03d}.stderr.log",
                    scan_dir / f"query.{index:03d}.complete",
                    cpu_per_scan,
                )
            )
        for future in futures:
            future.result()

    merged_tmp = Path(f"{domtblout}.tmp.{os.getpid()}")
    merge_domtblout(scan_outputs, merged_tmp)
    merged_tmp.replace(domtblout)
    summary = (
        f"query_count: {query_count}\n"
        f"parallel_jobs: {jobs}\n"
        f"cpu_per_scan: {cpu_per_scan}\n"
        f"total_cpu_requested: {threads}\n"
        f"work_dir: {scan_dir.parent}\n"
    )
    log_path.write_text(summary, encoding="utf-8")


def parse_pfam_hits(domtblout: Path) -> dict[str, list[tuple[str, float, float]]]:
    hits: defaultdict[str, list[tuple[str, float, float]]] = defaultdict(list)
    with domtblout.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 22:
                continue
            try:
                hmm_name = fields[0]
                hmm_length = int(fields[2])
                query = fields[3]
                i_evalue = float(fields[12])
                hmm_from = int(fields[15])
                hmm_to = int(fields[16])
            except (ValueError, IndexError):
                continue
            coverage = (hmm_to - hmm_from + 1) / hmm_length if hmm_length else 0.0
            if i_evalue <= 1e-5 and coverage >= 0.35:
                hits[query].append((hmm_name, i_evalue, coverage))
    return hits


def best_pfam_hit(
    hits: list[tuple[str, float, float]],
) -> tuple[str, float, float]:
    """Choose the smallest i-Evalue, then largest coverage, deterministically."""
    if not hits:
        raise ValueError("cannot select a best Pfam hit from an empty list")
    return min(hits, key=lambda item: (item[1], -item[2], item[0]))


def pfam_cache_location() -> Path:
    default_root = Path.home() / ".cache" / "pggt"
    cache_root = Path(os.environ.get("PGGT_CACHE_DIR", default_root))
    return cache_root / "pfam" / "pfam_cache.sqlite3"


def pfam_hmm_fingerprint(hmm_path: Path) -> str:
    resolved = hmm_path.resolve()
    stat = resolved.stat()
    payload = (
        f"{resolved}\0{stat.st_size}\0{stat.st_mtime_ns}"
        "\0domE=1e-5\0coverage=0.35"
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def resolve_previous_pfam_results(path: Path) -> Path:
    """Resolve a prior compact Pfam table from a file or PGGT directory."""
    candidates = [path]
    if path.is_dir():
        candidates = [
            path / "07.pfam_scores.tsv",
            path / "score_tmp_file" / "07.pfam_scores.tsv",
            path / "03.gene_score" / "score_tmp_file" / "07.pfam_scores.tsv",
            path / "03.singleton_score" / "score_tmp_file" / "07.pfam_scores.tsv",
        ]
    matches = [candidate for candidate in candidates if candidate.is_file() and candidate.stat().st_size]
    if len(matches) != 1:
        raise ValueError(
            "cannot resolve exactly one previous Pfam table from "
            f"{path}; expected 07.pfam_scores.tsv"
        )
    return matches[0].resolve()


def parse_compact_best_hit(value: str) -> tuple[str, float, float] | None:
    if not value or value == "NA":
        return None
    parts = value.split(";")
    if len(parts) != 3 or not parts[1].startswith("iE=") or not parts[2].startswith("coverage="):
        raise ValueError(f"invalid best_hit in previous Pfam table: {value}")
    return parts[0], float(parts[1][3:]), float(parts[2][9:])


def previous_log_fingerprint(table_path: Path) -> str | None:
    log_path = table_path.with_name("06.pfam.hmmscan.log")
    if not log_path.is_file():
        return None
    with log_path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("hmm_fingerprint:"):
                return line.split(":", 1)[1].strip()
    return None


def load_previous_pfam_hits(
    path: Path | None,
    expected_hmm_fingerprint: str,
) -> tuple[
    dict[str, list[tuple[str, float, float]]],
    Path | None,
    int,
]:
    """Load reusable hits keyed by protein sequence SHA256.

    A 1.1 compact table has no per-row HMM fingerprint and its multi-domain
    best hit may have been selected in the wrong direction.  Such ambiguous
    rows are deliberately skipped so that an exact SQLite hit or a fresh scan
    supplies the corrected best hit.  NO_DOMAIN and one-domain legacy rows are
    unambiguous and remain reusable.
    """
    if path is None:
        return {}, None, 0
    table_path = resolve_previous_pfam_results(path)
    reusable: dict[str, list[tuple[str, float, float]]] = {}
    observed_fingerprints: set[str] = set()
    skipped_legacy_hashes: set[str] = set()
    with table_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sequence_sha256", "status", "best_hit", "domains"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(
                f"previous Pfam table lacks required columns: {table_path}"
            )
        for row in reader:
            sequence_hash = (row.get("sequence_sha256") or "").strip()
            if not re.fullmatch(r"[0-9a-f]{64}", sequence_hash):
                raise ValueError(
                    f"invalid sequence_sha256 in previous Pfam table: {sequence_hash}"
                )
            row_fingerprint = (row.get("hmm_fingerprint") or "").strip()
            if row_fingerprint:
                observed_fingerprints.add(row_fingerprint)
            status = (row.get("status") or "").strip()
            if status == "NO_DOMAIN":
                hits: list[tuple[str, float, float]] = []
            elif status == "PASS":
                best = parse_compact_best_hit((row.get("best_hit") or "").strip())
                if best is None:
                    raise ValueError(
                        f"PASS row has no best_hit in previous Pfam table: {sequence_hash}"
                    )
                domain_names = [
                    item.strip()
                    for item in (row.get("domains") or "").split(",")
                    if item.strip() and item.strip() != "NA"
                ]
                if best[0] not in domain_names:
                    domain_names.append(best[0])
                domain_names = sorted(set(domain_names))
                if "hmm_fingerprint" not in reader.fieldnames and len(domain_names) > 1:
                    skipped_legacy_hashes.add(sequence_hash)
                    continue
                hits = [
                    best if domain == best[0] else (domain, math.inf, 0.0)
                    for domain in domain_names
                ]
            else:
                raise ValueError(
                    f"unsupported status in previous Pfam table: {status}"
                )
            if sequence_hash in reusable and reusable[sequence_hash] != hits:
                raise ValueError(
                    "conflicting reused Pfam rows for protein SHA256: "
                    f"{sequence_hash}"
                )
            reusable[sequence_hash] = hits

    for sequence_hash in skipped_legacy_hashes:
        reusable.pop(sequence_hash, None)

    if not observed_fingerprints:
        log_fingerprint = previous_log_fingerprint(table_path)
        if log_fingerprint:
            observed_fingerprints.add(log_fingerprint)
    if not observed_fingerprints:
        raise ValueError(
            "previous Pfam result has no HMM fingerprint; provide its original "
            "PGGT score_tmp_file directory including 06.pfam.hmmscan.log"
        )
    if observed_fingerprints != {expected_hmm_fingerprint}:
        raise ValueError(
            "previous Pfam HMM fingerprint differs from the current database"
        )
    return reusable, table_path, len(skipped_legacy_hashes)


def open_pfam_cache(path: Path) -> sqlite3.Connection:
    path.parent.mkdir(parents=True, exist_ok=True)
    connection = sqlite3.connect(path, timeout=120)
    connection.execute("PRAGMA busy_timeout = 120000")
    connection.execute(
        """
        CREATE TABLE IF NOT EXISTS pfam_cache (
            hmm_fingerprint TEXT NOT NULL,
            sequence_sha256 TEXT NOT NULL,
            sequence_length INTEGER NOT NULL,
            hits_json TEXT NOT NULL,
            PRIMARY KEY (hmm_fingerprint, sequence_sha256)
        )
        """
    )
    return connection


def load_pfam_cache(
    cache_path: Path,
    hmm_fingerprint: str,
    sequence_hashes: list[str],
) -> dict[str, list[tuple[str, float, float]]]:
    cached: dict[str, list[tuple[str, float, float]]] = {}
    connection = open_pfam_cache(cache_path)
    try:
        for start in range(0, len(sequence_hashes), 500):
            batch = sequence_hashes[start : start + 500]
            placeholders = ",".join("?" for _ in batch)
            if not placeholders:
                continue
            query = (
                "SELECT sequence_sha256, hits_json FROM pfam_cache "
                f"WHERE hmm_fingerprint = ? AND sequence_sha256 IN ({placeholders})"
            )
            for sequence_hash, hits_json in connection.execute(
                query, [hmm_fingerprint, *batch]
            ):
                cached[sequence_hash] = [
                    (str(hit[0]), float(hit[1]), float(hit[2]))
                    for hit in json.loads(hits_json)
                ]
    finally:
        connection.close()
    return cached


def store_pfam_cache(
    cache_path: Path,
    hmm_fingerprint: str,
    records: list[tuple[str, int, list[tuple[str, float, float]]]],
) -> None:
    if not records:
        return
    rows = [
        (
            hmm_fingerprint,
            sequence_hash,
            sequence_length,
            json.dumps(hits, separators=(",", ":"), sort_keys=False),
        )
        for sequence_hash, sequence_length, hits in records
    ]
    connection = open_pfam_cache(cache_path)
    try:
        connection.executemany(
            """
            INSERT OR REPLACE INTO pfam_cache
                (hmm_fingerprint, sequence_sha256, sequence_length, hits_json)
            VALUES (?, ?, ?, ?)
            """,
            rows,
        )
        connection.commit()
    finally:
        connection.close()


def scan_pfam_with_cache(
    proteins: dict[str, str],
    hmm_path: Path,
    tmp_dir: Path,
    threads: int,
    parallel_jobs: int,
    previous_pfam_results: Path | None = None,
) -> tuple[
    dict[str, list[tuple[str, float, float]]],
    dict[str, str],
    dict[str, int],
]:
    sequence_hash_by_protein: dict[str, str] = {}
    sequence_by_hash: dict[str, str] = {}
    for protein_id, sequence in sorted(proteins.items()):
        sequence_hash = hashlib.sha256(sequence.encode("ascii")).hexdigest()
        sequence_hash_by_protein[protein_id] = sequence_hash
        sequence_by_hash.setdefault(sequence_hash, sequence)

    hmm_fingerprint = pfam_hmm_fingerprint(hmm_path)
    cache_path = pfam_cache_location()
    sequence_hashes = sorted(sequence_by_hash)
    previous, previous_table, skipped_legacy = load_previous_pfam_hits(
        previous_pfam_results, hmm_fingerprint
    )
    cached = load_pfam_cache(cache_path, hmm_fingerprint, sequence_hashes)
    reused = {
        sequence_hash: previous[sequence_hash]
        for sequence_hash in sequence_hashes
        if sequence_hash not in cached and sequence_hash in previous
    }
    missing_hashes = [
        value for value in sequence_hashes
        if value not in reused and value not in cached
    ]

    fresh_hits_by_hash: dict[str, list[tuple[str, float, float]]] = {}
    if missing_hashes:
        hmm_for_scan = prepare_hmm(hmm_path, tmp_dir)
        query_to_hash = {
            f"seq_{sequence_hash}": sequence_hash for sequence_hash in missing_hashes
        }
        query_fasta = tmp_dir / "02.pfam_uncached_proteins.fa"
        write_fasta_records(
            query_fasta,
            [
                (query, sequence_by_hash[sequence_hash])
                for query, sequence_hash in sorted(query_to_hash.items())
            ],
        )
        domtblout = tmp_dir / "06.pfam.uncached.domtblout"
        hmmscan_log = tmp_dir / "06.pfam.hmmscan.log"
        run_hmmscan(
            hmm_for_scan,
            query_fasta,
            domtblout,
            hmmscan_log,
            threads,
            parallel_jobs,
            tmp_dir,
        )
        parsed = parse_pfam_hits(domtblout)
        for query, sequence_hash in query_to_hash.items():
            fresh_hits_by_hash[sequence_hash] = parsed.get(query, [])
        store_pfam_cache(
            cache_path,
            hmm_fingerprint,
            [
                (
                    sequence_hash,
                    len(sequence_by_hash[sequence_hash]),
                    fresh_hits_by_hash[sequence_hash],
                )
                for sequence_hash in missing_hashes
            ],
        )
    else:
        (tmp_dir / "06.pfam.hmmscan.log").write_text(
            "All unique protein sequences were restored from the shared cache.\n",
            encoding="utf-8",
        )

    hits_by_hash = {**reused, **cached, **fresh_hits_by_hash}
    hits_by_protein = {
        protein_id: hits_by_hash[sequence_hash]
        for protein_id, sequence_hash in sequence_hash_by_protein.items()
        if hits_by_hash.get(sequence_hash)
    }
    stats = {
        "unique_protein_sequences": len(sequence_hashes),
        "pfam_previous_hits": len(reused),
        "pfam_previous_skipped_ambiguous": skipped_legacy,
        "pfam_cache_hits": len(cached),
        "pfam_cache_misses": len(missing_hashes),
    }
    cache_summary = (
        f"cache_path: {cache_path}\n"
        f"hmm_fingerprint: {hmm_fingerprint}\n"
        f"unique_protein_sequences: {stats['unique_protein_sequences']}\n"
        f"previous_pfam_table: {previous_table or 'NA'}\n"
        f"pfam_previous_hits: {stats['pfam_previous_hits']}\n"
        "pfam_previous_skipped_ambiguous: "
        f"{stats['pfam_previous_skipped_ambiguous']}\n"
        f"pfam_cache_hits: {stats['pfam_cache_hits']}\n"
        f"pfam_cache_misses: {stats['pfam_cache_misses']}\n"
    )
    log_path = tmp_dir / "06.pfam.hmmscan.log"
    with log_path.open("a", encoding="utf-8") as handle:
        handle.write(cache_summary)
    return hits_by_protein, sequence_hash_by_protein, stats


def main() -> int:
    args = parse_args()
    if args.threads < 1:
        raise SystemExit("ERROR: --threads must be positive")
    if args.parallel_jobs < 1:
        raise SystemExit("ERROR: --parallel-jobs must be positive")
    if args.parallel_jobs > args.threads:
        raise SystemExit("ERROR: --parallel-jobs cannot exceed --threads")
    if not 0.0 <= args.ml_threshold <= 1.0:
        raise SystemExit("ERROR: --ml-threshold must be between 0 and 1")
    if args.ml_estimators < 1:
        raise SystemExit("ERROR: --ml-estimators must be positive")
    if args.ml_random_seed < 0:
        raise SystemExit("ERROR: --ml-random-seed must be non-negative")
    if args.ml_min_cds_length < 1 or args.ml_min_hexamers < 1:
        raise SystemExit("ERROR: ML sequence thresholds must be positive")
    if not 0.0 <= args.ml_component_cosine <= 1.0:
        raise SystemExit("ERROR: --ml-component-cosine must be between 0 and 1")
    if args.swissprot_strict_short_aa < 1 or args.swissprot_tier_boundary_aa < 1:
        raise SystemExit("ERROR: Swiss-Prot length boundaries must be positive")
    if not 0.0 <= args.swissprot_short_qcov <= 1.0:
        raise SystemExit("ERROR: --swissprot-short-qcov must be between 0 and 1")
    if not 0.0 <= args.swissprot_long_qcov <= 1.0:
        raise SystemExit("ERROR: --swissprot-long-qcov must be between 0 and 1")
    if not 0.0 <= args.swissprot_short_pident <= 100.0:
        raise SystemExit("ERROR: --swissprot-short-pident must be between 0 and 100")
    if not 0.0 <= args.swissprot_long_pident <= 100.0:
        raise SystemExit("ERROR: --swissprot-long-pident must be between 0 and 100")
    if args.swissprot_short_evalue <= 0 or args.swissprot_long_evalue <= 0:
        raise SystemExit("ERROR: Swiss-Prot E-value thresholds must be positive")
    if args.swissprot_rescue == "required" and args.swissprot_db is None:
        raise SystemExit(
            "ERROR: --swissprot-rescue required needs --swissprot-db"
        )
    if args.swissprot_db is not None and not args.swissprot_db.is_file():
        raise SystemExit(
            f"ERROR: --swissprot-db does not exist: {args.swissprot_db}"
        )
    if args.scoring_mode != 2 and args.swissprot_rescue == "required":
        raise SystemExit("ERROR: Swiss-Prot rescue is available only in mode 2")
    for path in (args.component_table, args.fasta_dir, args.gff_dir, args.pfam_hmm):
        if not path.exists():
            raise SystemExit(f"ERROR: input does not exist: {path}")
    if args.previous_pfam_results is not None and not args.previous_pfam_results.exists():
        raise SystemExit(
            "ERROR: --previous-pfam-results does not exist: "
            f"{args.previous_pfam_results}"
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = args.output_dir / "score_tmp_file"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    output_path = args.output_dir / "11.scored_gene_component_table.txt"
    nocoding_path = args.output_dir / "12.nocoding_gene_scores.tsv"
    mapping_path = args.output_dir / "13.gene_id_mapping.tsv"
    existing_outputs = [
        path for path in (output_path, nocoding_path, mapping_path) if path.exists()
    ]
    if existing_outputs and not args.force:
        raise SystemExit(
            "ERROR: output exists; use --force to overwrite: "
            + ", ".join(str(path) for path in existing_outputs)
        )

    with args.component_table.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "component_class" not in reader.fieldnames:
            raise SystemExit("ERROR: input table must contain component_class")
        fieldnames = reader.fieldnames
        samples = [field for field in fieldnames if field not in META_COLUMNS]
        component_rows = list(reader)

    score_targets, wanted_genes = collect_score_targets(component_rows, samples)

    expression = read_expression(args.expression_dir, samples) if args.expression_dir is not None else None
    representative_proteins: dict[str, str] = {}
    representative_cds: dict[str, str] = {}
    cds_records: dict[str, dict[str, object]] = {}
    exon_records: dict[str, dict[str, object]] = {}
    model_workers = min(args.parallel_jobs, len(samples))
    if model_workers > 1:
        with ProcessPoolExecutor(max_workers=model_workers) as executor:
            futures = [
                executor.submit(
                    process_scoring_sample,
                    sample,
                    wanted_genes[sample],
                    args.gff_dir,
                    args.fasta_dir,
                )
                for sample in samples
            ]
            sample_results = [future.result() for future in futures]
    else:
        sample_results = [
            process_scoring_sample(
                sample, wanted_genes[sample], args.gff_dir, args.fasta_dir
            )
            for sample in samples
        ]
    for proteins, sample_cds, sample_exons in sample_results:
        representative_proteins.update(proteins)
        for node_id, record in sample_cds.items():
            representative_cds[node_id] = str(record.pop("_sequence"))
        cds_records.update(sample_cds)
        exon_records.update(sample_exons)

    pfam_hits, sequence_hash_by_protein, pfam_cache_stats = scan_pfam_with_cache(
        representative_proteins,
        args.pfam_hmm,
        tmp_dir,
        args.threads,
        args.parallel_jobs,
        args.previous_pfam_results,
    )

    singleton_gene_rows = [
        {
            "sample": str(target["sample"]),
            "gene_id": str(target["gene_id"]),
            "filtered_component_id": str(target["component_id"]),
        }
        for target in score_targets
        if target["component_class"] == "singleton"
    ]
    write_tsv(
        tmp_dir / "01.singleton_gene_list.tsv",
        ["sample", "gene_id", "filtered_component_id"],
        singleton_gene_rows,
    )
    write_tsv(
        tmp_dir / "01.scoring_gene_list.tsv",
        [
            "sample", "gene_id", "node_id", "filtered_component_id",
            "component_class", "target_kind", "na_count", "na_fraction",
        ],
        [
            {
                "sample": str(target["sample"]),
                "gene_id": str(target["gene_id"]),
                "node_id": str(target["node_id"]),
                "filtered_component_id": str(target["component_id"]),
                "component_class": str(target["component_class"]),
                "target_kind": str(target["target_kind"]),
                "na_count": target["na_count"],
                "na_fraction": f"{float(target['na_fraction']):.6f}",
            }
            for target in score_targets
        ],
    )
    write_tsv(
        tmp_dir / "03.cds_scores.tsv",
        ["node_id", *cds_records[next(iter(cds_records))].keys()]
        if cds_records else ["node_id"],
        [{"node_id": node, **data} for node, data in cds_records.items()],
    )
    write_tsv(
        tmp_dir / "04.exon_scores.tsv",
        ["node_id", *exon_records[next(iter(exon_records))].keys()]
        if exon_records else ["node_id"],
        [{"node_id": node, **data} for node, data in exon_records.items()],
    )

    expression_records: dict[str, dict[str, object]] = {}
    for target in score_targets:
        sample = str(target["sample"])
        gene_id = str(target["gene_id"])
        node_id = str(target["node_id"])
        max_fpkm = expression[sample].get(gene_id) if expression is not None else None
        if expression is None:
            score, category = 0.0, "SKIPPED_NO_INPUT"
            expression_status = "SKIPPED_NO_INPUT"
        else:
            score, category = expression_score(max_fpkm)
            expression_status = "GENE_NOT_FOUND" if max_fpkm is None else "OBSERVED"
        expression_records[node_id] = {
            "sample": sample,
            "max_FPKM": "NA" if max_fpkm is None else f"{max_fpkm:.6f}",
            "category": category,
            "expression_status": expression_status,
            "score": score,
        }
    write_tsv(
        tmp_dir / "05.expression_scores.tsv",
        ["node_id", "sample", "max_FPKM", "category", "score", "expression_status"],
        [{"node_id": node, **data} for node, data in expression_records.items()],
    )

    score_rows = []
    row_scores: defaultdict[str, list[float]] = defaultdict(list)
    for target in score_targets:
        row = target["row"]
        sample = str(target["sample"])
        gene_id = str(target["gene_id"])
        node_id = str(target["node_id"])
        cds = cds_records[node_id]
        exon = exon_records[node_id]
        expression_data = expression_records[node_id]
        protein_id = node_id
        if protein_id in pfam_hits:
            pfam_status, pfam_points = "PASS", 0.5
            best = best_pfam_hit(pfam_hits[protein_id])
            pfam_detail = f"{best[0]};iE={best[1]:.3g};coverage={best[2]:.3f}"
        elif protein_id in representative_proteins:
            pfam_status, pfam_points, pfam_detail = "NO_DOMAIN", 0.0, "NA"
        else:
            pfam_status, pfam_points, pfam_detail = "NOT_SCANNED", 0.0, "NA"
        total = round(
            float(cds["score"])
            + float(exon["score"])
            + pfam_points
            + float(expression_data["score"]),
            2,
        )
        component_id = str(target["component_id"])
        row_scores[component_id].append(total)
        score_rows.append({
            "sample": sample,
            "gene_id": gene_id,
            "node_id": node_id,
            "filtered_component_id": component_id,
            "component_class": str(target["component_class"]),
            "target_kind": str(target["target_kind"]),
            "na_count": target["na_count"],
            "na_fraction": f"{float(target['na_fraction']):.6f}",
            "cds_complete": str(cds["complete"]),
            "cds_phase_complete": str(cds["phase_complete"]),
            "CDS_score": f"{float(cds['score']):.2f}",
            "cds_reason": cds["reason"],
            "exon_total_length": exon["exon_total_length"],
            "exon_score": f"{float(exon['score']):.2f}",
            "pfam_status": pfam_status,
            "pfam_detail": pfam_detail,
            "Pfam_score": f"{pfam_points:.2f}",
            "max_FPKM": expression_data["max_FPKM"],
            "expression_status": expression_data["expression_status"],
            "expression_score": f"{float(expression_data['score']):.2f}",
            "total_score": f"{total:.2f}",
            "decision": "PENDING",
        })

    ml_model: dict[str, object] | None = None
    swissprot_report: dict[str, object] | None = None
    if args.scoring_mode == 1:
        for record in score_rows:
            decision, threshold, rescue, reason = classify_gene(
                str(record["component_class"]),
                float(record["total_score"]),
                str(record["cds_complete"]) == "True",
                str(record["pfam_status"]),
                int(str(record["exon_total_length"])),
            )
            record["decision"] = decision
            record["component_score_threshold"] = f"{threshold:.2f}"
            record["strong_coding_rescue"] = str(rescue)
            record["decision_reason"] = reason
            record["scoring_mode"] = "1"
    else:
        from ml_coding import score_with_bagging_pu

        ml_model = score_with_bagging_pu(
            score_rows=score_rows,
            cds_sequences=representative_cds,
            output_dir=tmp_dir,
            threshold=args.ml_threshold,
            estimators=args.ml_estimators,
            random_seed=args.ml_random_seed,
            min_cds_length=args.ml_min_cds_length,
            min_hexamers=args.ml_min_hexamers,
            component_cosine=args.ml_component_cosine,
        )
        run_swissprot = (
            args.swissprot_rescue != "off" and args.swissprot_db is not None
        )
        if run_swissprot:
            from swissprot_rescue import rescue_with_swissprot

            te_keywords = tuple(
                keyword.strip().lower()
                for keyword in args.swissprot_te_keywords.split(",")
                if keyword.strip()
            )
            swissprot_report = rescue_with_swissprot(
                score_rows=score_rows,
                cds_sequences=representative_cds,
                proteins=representative_proteins,
                database=args.swissprot_db,
                output_dir=tmp_dir,
                threads=args.threads,
                min_hexamers=args.ml_min_hexamers,
                strict_short_aa=args.swissprot_strict_short_aa,
                tier_boundary_aa=args.swissprot_tier_boundary_aa,
                short_pident=args.swissprot_short_pident,
                short_qcov=args.swissprot_short_qcov,
                short_evalue=args.swissprot_short_evalue,
                long_pident=args.swissprot_long_pident,
                long_qcov=args.swissprot_long_qcov,
                long_evalue=args.swissprot_long_evalue,
                te_keywords=te_keywords,
            )
            swissprot_report["enabled"] = True
            swissprot_report["mode"] = args.swissprot_rescue
            (tmp_dir / "15.swissprot_report.json").write_text(
                json.dumps(swissprot_report, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
        else:
            for record in score_rows:
                record.update({
                    "swissprot_status": "NOT_RUN",
                    "swissprot_id": "NA",
                    "swissprot_pident": "NA",
                    "swissprot_query_coverage": "NA",
                    "swissprot_evalue": "NA",
                    "swissprot_bitscore": "NA",
                    "swissprot_title": "NA",
                })
            write_tsv(
                tmp_dir / "14.swissprot_rescue.tsv",
                [
                    "sample", "gene_id", "node_id", "protein_length",
                    "rescue_tier", "swissprot_id", "pident",
                    "query_coverage", "evalue", "bitscore", "title",
                ],
                [],
            )
            swissprot_report = {
                "enabled": False,
                "mode": args.swissprot_rescue,
                "reason": (
                    "disabled_by_user"
                    if args.swissprot_rescue == "off"
                    else "database_not_supplied"
                ),
                "rescued_gene_count": 0,
            }
            (tmp_dir / "15.swissprot_report.json").write_text(
                json.dumps(swissprot_report, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )

    output_by_node: dict[str, str] = {}
    seen_output_nodes: set[str] = set()
    mapping_rows = []
    for record in score_rows:
        sample = str(record["sample"])
        original_gene_id = str(record["gene_id"])
        output_gene_id = (
            mark_noncoding_gene_id(original_gene_id)
            if record["decision"] == "NOCODING"
            else original_gene_id
        )
        output_node_id = f"{sample}|{output_gene_id}"
        if output_node_id in seen_output_nodes:
            raise ValueError(f"duplicate output gene ID after noncoding marking: {output_node_id}")
        seen_output_nodes.add(output_node_id)
        output_by_node[str(record["node_id"])] = output_gene_id
        record["output_gene_id"] = output_gene_id
        record["output_node_id"] = output_node_id
        mapping_rows.append({
            "sample": sample,
            "original_gene_id": original_gene_id,
            "output_gene_id": output_gene_id,
            "decision": record["decision"],
        })

    score_fields = list(score_rows[0].keys()) if score_rows else ["sample", "gene_id", "decision"]
    write_tsv(tmp_dir / "08.singleton_score.tsv", score_fields, score_rows)
    write_tsv(
        mapping_path,
        ["sample", "original_gene_id", "output_gene_id", "decision"],
        mapping_rows,
    )
    pfam_score_rows = []
    hmm_fingerprint = pfam_hmm_fingerprint(args.pfam_hmm)
    for protein_id in sorted(representative_proteins):
        hits = pfam_hits.get(protein_id, [])
        if hits:
            best = best_pfam_hit(hits)
            best_hit = f"{best[0]};iE={best[1]:.3g};coverage={best[2]:.3f}"
            domains = ",".join(sorted({hit[0] for hit in hits}))
            status = "PASS"
        else:
            best_hit = "NA"
            domains = "NA"
            status = "NO_DOMAIN"
        pfam_score_rows.append({
            "protein_id": (
                f"{protein_id.split('|', 1)[0]}|{output_by_node[protein_id]}"
            ),
            "sequence_sha256": sequence_hash_by_protein[protein_id],
            "hmm_fingerprint": hmm_fingerprint,
            "status": status,
            "best_hit": best_hit,
            "domains": domains,
        })
    write_tsv(
        tmp_dir / "07.pfam_scores.tsv",
        [
            "protein_id", "sequence_sha256", "hmm_fingerprint",
            "status", "best_hit", "domains",
        ],
        pfam_score_rows,
    )

    nocoding_rows = build_nocoding_rows(score_rows)
    write_tsv(
        nocoding_path,
        ["sample", "original_gene_id", "output_gene_id", "module_scores"],
        nocoding_rows,
    )

    write_component_table(
        output_path, fieldnames, component_rows, samples, output_by_node
    )

    singleton_row_ids = {
        str(row["filtered_component_id"])
        for row in component_rows if row.get("component_class") == "singleton"
    }
    partial_row_ids = {
        str(row["filtered_component_id"])
        for row in component_rows if row.get("component_class") == "one_to_one_partial"
    }
    scored_component_ids = set(row_scores)
    singleton_scored = singleton_row_ids & scored_component_ids
    partial_scored = partial_row_ids & scored_component_ids
    passing_genes = sum(record["decision"] == "PASS" for record in score_rows)
    summary = (
        f"scoring_mode={args.scoring_mode}\n"
        f"expression_enabled={str(expression is not None).lower()}\n"
        f"input_rows={len(component_rows)}\n"
        f"output_rows={len(component_rows)}\n"
        f"singleton_total={len(singleton_row_ids)}\n"
        f"singleton_scored={len(singleton_scored)}\n"
        f"partial_total={len(partial_row_ids)}\n"
        f"partial_scored={len(partial_scored)}\n"
        f"scoring_components={len(scored_component_ids)}\n"
        f"scoring_genes={len(score_targets)}\n"
        "component_score_thresholds="
        + (
            ",".join(
                f"{name}:{threshold:.2f}"
                for name, threshold in COMPONENT_SCORE_THRESHOLDS.items()
            )
            if args.scoring_mode == 1
            else f"ml:{args.ml_threshold:.2f}"
        )
        + "\n"
        f"strong_coding_min_exon_length={STRONG_CODING_MIN_EXON_LENGTH}\n"
        "strong_coding_rescues="
        f"{sum(record['strong_coding_rescue'] == 'True' for record in score_rows)}\n"
        "score_threshold_passes="
        f"{sum(record['decision_reason'] == 'SCORE_MEETS_COMPONENT_THRESHOLD' for record in score_rows)}\n"
        "score_threshold_failures="
        f"{sum(record['decision_reason'] == 'SCORE_BELOW_COMPONENT_THRESHOLD' for record in score_rows)}\n"
        f"independent_positive_seeds={0 if ml_model is None else ml_model['positive_seed_count']}\n"
        "pu_positive_like="
        f"{sum(record.get('pu_status') == 'PU_POSITIVE_LIKE' for record in score_rows)}\n"
        "component_coding_transfers="
        f"{sum(record.get('pu_status') == 'COMPONENT_CODING_TRANSFER' for record in score_rows)}\n"
        "swissprot_rescue_mode="
        f"{args.swissprot_rescue if args.scoring_mode == 2 else 'not_applicable'}\n"
        "swissprot_rescue_enabled="
        f"{str(bool(swissprot_report and swissprot_report.get('enabled'))).lower()}\n"
        "swissprot_homology_rescues="
        f"{0 if swissprot_report is None else swissprot_report.get('rescued_gene_count', 0)}\n"
        f"passing_genes={passing_genes}\n"
        f"nocoding_genes={len(nocoding_rows)}\n"
        f"representative_proteins={len(representative_proteins)}\n"
        f"unique_protein_sequences={pfam_cache_stats['unique_protein_sequences']}\n"
        f"pfam_previous_hits={pfam_cache_stats['pfam_previous_hits']}\n"
        "pfam_previous_skipped_ambiguous="
        f"{pfam_cache_stats['pfam_previous_skipped_ambiguous']}\n"
        f"pfam_cache_hits={pfam_cache_stats['pfam_cache_hits']}\n"
        f"pfam_cache_misses={pfam_cache_stats['pfam_cache_misses']}\n"
        f"pfam_pass={sum(1 for row in score_rows if row['pfam_status'] == 'PASS')}\n"
        f"output={output_path}\n"
        f"nocoding_output={nocoding_path}\n"
        f"gene_id_mapping={mapping_path}\n"
    )
    (tmp_dir / "09.summary.txt").write_text(summary, encoding="utf-8")
    print(summary, end="")
    return 0


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def build_nocoding_rows(score_rows: list[dict[str, object]]) -> list[dict[str, object]]:
    rows = []
    for record in score_rows:
        if record["decision"] != "NOCODING":
            continue
        module_scores = ";".join((
            f"CDS={record['CDS_score']}",
            f"exon={record['exon_score']}",
            f"Pfam={record['Pfam_score']}",
            f"expression={record['expression_score']}",
            f"expression_status={record.get('expression_status', 'UNKNOWN')}",
            f"total={record['total_score']}",
        ))
        rows.append({
            "sample": record["sample"],
            "original_gene_id": record["gene_id"],
            "output_gene_id": record["output_gene_id"],
            "module_scores": module_scores,
        })
    return rows


def write_component_table(
    path: Path,
    fieldnames: list[str],
    component_rows: list[dict[str, str]],
    samples: list[str],
    output_by_node: dict[str, str],
) -> None:
    tmp_path = path.with_name(f".{path.name}.tmp")
    with tmp_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for source_row in component_rows:
            row = source_row.copy()
            for sample in samples:
                genes = row_genes(source_row, [sample])
                row[sample] = (
                    ",".join(
                        output_by_node[f"{sample}|{gene_id}"]
                        for _sample, gene_id in genes
                    )
                    if genes else "NA"
                )
            writer.writerow(row)
    tmp_path.replace(path)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, RuntimeError, csv.Error) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(1)
