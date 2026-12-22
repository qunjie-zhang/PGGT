"""Curated Swiss-Prot rescue for structurally complete PGGT mode-2 genes."""

from __future__ import annotations

import csv
import hashlib
import json
import subprocess
from collections import defaultdict
from pathlib import Path

from ml_coding import normalized_counts


DEFAULT_TE_KEYWORDS = (
    "transposon",
    "retrotransposon",
    "transposase",
    "retroviral",
    "gag-pol",
    "retroelement",
)


def strong_swissprot_hit(
    identity: float,
    alignment_length: int,
    query_length: int,
    evalue: float,
    title: str,
    strict_short_aa: int = 100,
    short_pident: float = 40.0,
    short_qcov: float = 0.70,
    short_evalue: float = 1e-5,
    long_pident: float = 30.0,
    long_qcov: float = 0.50,
    long_evalue: float = 1e-10,
    te_keywords: tuple[str, ...] = DEFAULT_TE_KEYWORDS,
) -> bool:
    """Apply the frozen curated-homology rule used by the 139-maize run."""
    lowered = title.lower()
    if any(keyword.lower() in lowered for keyword in te_keywords):
        return False
    query_coverage = alignment_length / query_length if query_length else 0.0
    if query_length < strict_short_aa:
        return (
            identity >= short_pident
            and query_coverage >= short_qcov
            and evalue <= short_evalue
        )
    return (
        identity >= long_pident
        and query_coverage >= long_qcov
        and evalue <= long_evalue
    )


def _database_fingerprint(database: Path) -> dict[str, object]:
    stat = database.stat()
    digest = hashlib.sha256()
    with database.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return {
        "path": str(database.resolve()),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "sha256": digest.hexdigest(),
    }


def _write_queries(
    query_path: Path,
    eligible_nodes: list[str],
    proteins: dict[str, str],
) -> tuple[dict[str, str], dict[str, list[str]]]:
    nodes_by_hash: defaultdict[str, list[str]] = defaultdict(list)
    sequence_by_hash: dict[str, str] = {}
    for node_id in eligible_nodes:
        protein = proteins[node_id]
        digest = hashlib.sha256(protein.encode("ascii")).hexdigest()
        nodes_by_hash[digest].append(node_id)
        sequence_by_hash[digest] = protein
    query_to_hash: dict[str, str] = {}
    with query_path.open("w", encoding="ascii") as handle:
        for index, digest in enumerate(sorted(sequence_by_hash), 1):
            query_id = f"pggt_sp_{index:09d}"
            query_to_hash[query_id] = digest
            handle.write(f">{query_id}\n{sequence_by_hash[digest]}\n")
    return query_to_hash, dict(nodes_by_hash)


def rescue_with_swissprot(
    score_rows: list[dict[str, object]],
    cds_sequences: dict[str, str],
    proteins: dict[str, str],
    database: Path,
    output_dir: Path,
    threads: int,
    min_hexamers: int = 10,
    strict_short_aa: int = 100,
    tier_boundary_aa: int = 200,
    short_pident: float = 40.0,
    short_qcov: float = 0.70,
    short_evalue: float = 1e-5,
    long_pident: float = 30.0,
    long_qcov: float = 0.50,
    long_evalue: float = 1e-10,
    te_keywords: tuple[str, ...] = DEFAULT_TE_KEYWORDS,
) -> dict[str, object]:
    """Run DIAMOND once on unique eligible proteins and update rows in place."""
    output_dir.mkdir(parents=True, exist_ok=True)
    for record in score_rows:
        record["swissprot_status"] = "SKIPPED_ALREADY_PASS"
        record["swissprot_id"] = "NA"
        record["swissprot_pident"] = "NA"
        record["swissprot_query_coverage"] = "NA"
        record["swissprot_evalue"] = "NA"
        record["swissprot_bitscore"] = "NA"
        record["swissprot_title"] = "NA"

    eligible_nodes: list[str] = []
    row_by_node = {str(record["node_id"]): record for record in score_rows}
    for node_id, record in row_by_node.items():
        if record["decision"] != "NOCODING":
            continue
        sequence = cds_sequences.get(node_id, "")
        _profile, valid_hexamers, ambiguous = normalized_counts(sequence, 6)
        if (
            str(record.get("cds_complete")) != "True"
            or str(record.get("cds_phase_complete", "True")) != "True"
            or valid_hexamers < min_hexamers
            or ambiguous != 0
            or node_id not in proteins
        ):
            record["swissprot_status"] = "INELIGIBLE_STRUCTURE"
            continue
        record["swissprot_status"] = "NO_STRONG_HIT"
        eligible_nodes.append(node_id)

    query_path = output_dir / "12.swissprot_queries.faa"
    raw_hits_path = output_dir / "13.swissprot_hits.tsv"
    rescue_path = output_dir / "14.swissprot_rescue.tsv"
    report_path = output_dir / "15.swissprot_report.json"
    query_to_hash, nodes_by_hash = _write_queries(
        query_path, eligible_nodes, proteins
    )

    if query_to_hash:
        command = [
            "diamond", "blastp", "--db", str(database),
            "--query", str(query_path), "--out", str(raw_hits_path),
            "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
            "qlen", "slen", "evalue", "bitscore", "stitle",
            "--threads", str(threads), "--sensitive",
            "--evalue", str(max(short_evalue, long_evalue)),
            "--query-cover", str(100 * min(short_qcov, long_qcov)), "--max-target-seqs", "5",
            "--max-hsps", "1",
        ]
        subprocess.run(command, check=True)
    else:
        raw_hits_path.write_text("", encoding="utf-8")

    best_by_hash: dict[str, dict[str, object]] = {}
    with raw_hits_path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t", 8)
            if len(fields) != 9 or fields[0] not in query_to_hash:
                continue
            query_id, subject_id, pident, alignment_length, query_length, _subject_length, evalue, bitscore, title = fields
            hit = {
                "swissprot_id": subject_id,
                "pident": float(pident),
                "alignment_length": int(alignment_length),
                "query_length": int(query_length),
                "evalue": float(evalue),
                "bitscore": float(bitscore),
                "title": title,
            }
            if not strong_swissprot_hit(
                identity=float(hit["pident"]),
                alignment_length=int(hit["alignment_length"]),
                query_length=int(hit["query_length"]),
                evalue=float(hit["evalue"]),
                title=str(hit["title"]),
                strict_short_aa=strict_short_aa,
                short_pident=short_pident,
                short_qcov=short_qcov,
                short_evalue=short_evalue,
                long_pident=long_pident,
                long_qcov=long_qcov,
                long_evalue=long_evalue,
                te_keywords=te_keywords,
            ):
                continue
            digest = query_to_hash[query_id]
            current = best_by_hash.get(digest)
            if current is None or float(hit["bitscore"]) > float(current["bitscore"]):
                best_by_hash[digest] = hit

    rescue_rows: list[dict[str, object]] = []
    short_count = 0
    long_count = 0
    for digest, hit in best_by_hash.items():
        for node_id in nodes_by_hash[digest]:
            record = row_by_node[node_id]
            protein_length = len(proteins[node_id])
            tier = (
                "HOMOLOGY_RESCUE_SHORT"
                if protein_length < tier_boundary_aa
                else "HOMOLOGY_RESCUE_LONG"
            )
            if tier.endswith("SHORT"):
                short_count += 1
            else:
                long_count += 1
            query_coverage = int(hit["alignment_length"]) / int(hit["query_length"])
            record["decision"] = "PASS"
            record["pu_status"] = tier
            record["strong_coding_rescue"] = "True"
            record["decision_reason"] = "SWISSPROT_STRONG_HOMOLOGY"
            record["swissprot_status"] = tier
            record["swissprot_id"] = hit["swissprot_id"]
            record["swissprot_pident"] = f"{float(hit['pident']):.3f}"
            record["swissprot_query_coverage"] = f"{query_coverage:.6f}"
            record["swissprot_evalue"] = f"{float(hit['evalue']):.6g}"
            record["swissprot_bitscore"] = f"{float(hit['bitscore']):.3f}"
            record["swissprot_title"] = hit["title"]
            rescue_rows.append({
                "sample": record["sample"],
                "gene_id": record["gene_id"],
                "node_id": node_id,
                "protein_length": protein_length,
                "rescue_tier": tier,
                "swissprot_id": hit["swissprot_id"],
                "pident": record["swissprot_pident"],
                "query_coverage": record["swissprot_query_coverage"],
                "evalue": record["swissprot_evalue"],
                "bitscore": record["swissprot_bitscore"],
                "title": hit["title"],
            })

    fields = [
        "sample", "gene_id", "node_id", "protein_length", "rescue_tier",
        "swissprot_id", "pident", "query_coverage", "evalue", "bitscore",
        "title",
    ]
    with rescue_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rescue_rows)

    report = {
        "database": _database_fingerprint(database),
        "eligible_gene_count": len(eligible_nodes),
        "unique_query_count": len(query_to_hash),
        "rescued_gene_count": len(rescue_rows),
        "homology_rescue_short": short_count,
        "homology_rescue_long": long_count,
        "strict_short_aa": strict_short_aa,
        "tier_boundary_aa": tier_boundary_aa,
        "short_rule": {
            "minimum_identity_percent": short_pident,
            "minimum_query_coverage": short_qcov,
            "maximum_evalue": short_evalue,
        },
        "long_rule": {
            "minimum_identity_percent": long_pident,
            "minimum_query_coverage": long_qcov,
            "maximum_evalue": long_evalue,
        },
        "te_keywords": list(te_keywords),
    }
    report_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return report
