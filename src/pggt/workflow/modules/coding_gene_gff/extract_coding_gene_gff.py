#!/usr/bin/env python3
"""Export complete all-gene and PASS-only GFF3 models using PGGT classification."""

from __future__ import annotations

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gene_exports import read_mapping, index_gff, extract_models


VALID_DECISIONS = {"PASS", "NOCODING"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gene-id-map", type=Path, required=True)
    parser.add_argument("--samples-file", type=Path, required=True)
    parser.add_argument("--gff-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--parallel-jobs", type=int, default=1)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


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


def read_samples(path: Path) -> list[str]:
    samples: list[str] = []
    seen: set[str] = set()
    with path.open(encoding="utf-8-sig") as handle:
        for line_no, line in enumerate(handle, start=1):
            fields = line.strip().split()
            if not fields:
                continue
            if len(fields) != 1:
                raise ValueError(
                    f"sample list must have one column at line {line_no}: {path}"
                )
            sample = fields[0]
            if sample in seen:
                raise ValueError(f"duplicate sample in sample list: {sample}")
            seen.add(sample)
            samples.append(sample)
    if not samples:
        raise ValueError(f"sample list is empty: {path}")
    return samples


def find_gff(gff_dir: Path, sample: str) -> Path:
    candidates = [
        gff_dir / f"{sample}.renamed.sorted.chr.gff3",
        gff_dir / f"{sample}.gff3",
        gff_dir / f"{sample}.gff",
    ]
    for path in candidates:
        if path.is_file() and path.stat().st_size:
            return path
    matches = sorted(
        path
        for path in gff_dir.iterdir()
        if path.is_file()
        and sample.lower() in path.name.lower()
        and path.suffix.lower() in {".gff", ".gff3"}
        and path.stat().st_size
    )
    if len(matches) != 1:
        raise FileNotFoundError(
            f"cannot uniquely resolve GFF for {sample} in {gff_dir}; "
            f"matches={len(matches)}"
        )
    return matches[0]


def read_pass_genes(
    mapping_path: Path,
    samples: list[str],
) -> dict[str, set[str]]:
    sample_set = set(samples)
    pass_genes = {sample: set() for sample in samples}
    observed_samples: set[str] = set()
    observed_nodes: set[tuple[str, str]] = set()
    with mapping_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample", "original_gene_id", "output_gene_id", "decision"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(
                f"gene ID mapping lacks required columns {sorted(required)}: "
                f"{mapping_path}"
            )
        for line_no, row in enumerate(reader, start=2):
            sample = (row.get("sample") or "").strip()
            gene_id = (row.get("original_gene_id") or "").strip()
            output_id = (row.get("output_gene_id") or "").strip()
            decision = (row.get("decision") or "").strip()
            if sample not in sample_set:
                raise ValueError(
                    f"unknown sample {sample!r} in mapping line {line_no}"
                )
            if not gene_id or not output_id:
                raise ValueError(f"empty gene ID in mapping line {line_no}")
            if decision not in VALID_DECISIONS:
                raise ValueError(
                    f"invalid decision {decision!r} in mapping line {line_no}"
                )
            node = (sample, gene_id)
            if node in observed_nodes:
                raise ValueError(
                    f"duplicate sample/original_gene_id in mapping: {sample}|{gene_id}"
                )
            observed_nodes.add(node)
            observed_samples.add(sample)
            if decision == "PASS":
                if output_id != gene_id:
                    raise ValueError(
                        "PASS mapping must retain the original gene ID: "
                        f"{sample}|{gene_id} -> {output_id}"
                    )
                pass_genes[sample].add(gene_id)
    missing_samples = sample_set - observed_samples
    if missing_samples:
        raise ValueError(
            "mapping contains no rows for samples: "
            + ", ".join(sorted(missing_samples))
        )
    return pass_genes


def feature_id(attrs: dict[str, str]) -> str:
    return attrs.get("ID") or attrs.get("geneID") or attrs.get("Name") or ""


def extract_sample_gff(
    sample: str,
    selected_genes: set[str],
    gff_path: Path,
    output_path: Path,
) -> dict[str, object]:
    """Retain complete gene models, including children preceding parents."""
    genes, features, source_rows, stopped = extract_models(
        gff_path, output_path, selected_genes
    )
    return {
        "sample": sample,
        "source_gff": str(gff_path.resolve()),
        "output_gff": output_path.name,
        "selected_gene_count": len(selected_genes),
        "output_gene_count": genes,
        "output_feature_rows": features,
        "source_feature_rows": source_rows,
        "embedded_fasta_omitted": str(stopped),
        "id_policy": "original_ids_preserved",
        "order_policy": "source_gff_order_preserved",
    }


def export_sample(sample, mapping, gff_path, output_dir):
    genes, _, _ = index_gff(gff_path)
    missing = set(mapping) - genes.keys()
    extra = genes.keys() - set(mapping)
    report = output_dir / f"{sample}.gene_coverage.tsv"
    with report.open("w", encoding="utf-8") as handle:
        handle.write("sample\toriginal_gene_id\treason\n")
        for gene in sorted(missing):
            handle.write(f"{sample}\t{gene}\tmapping_gene_missing_from_gff\n")
        for gene in sorted(extra):
            handle.write(f"{sample}\t{gene}\tgff_gene_missing_from_mapping\n")
    if missing or extra:
        raise ValueError(f"incomplete gene coverage for {sample}; see {report}")
    selected = {gene for gene, row in mapping.items() if row["decision"] == "PASS"}
    coding = extract_sample_gff(sample, selected, gff_path,
                                output_dir / f"{sample}.protein_coding.gff3")
    all_path = output_dir / f"{sample}.all_genes.gff3"
    count, features, source_rows, stopped = extract_models(
        gff_path, all_path, set(mapping), mapping
    )
    all_row = dict(coding)
    all_row.update(
        output_gff=all_path.name, selected_gene_count=len(mapping),
        output_gene_count=count, output_feature_rows=features,
        source_feature_rows=source_rows, embedded_fasta_omitted=str(stopped),
        id_policy="PASS_original_NOCODING_ng",
        pass_gene_count=len(selected), ng_gene_count=len(mapping) - len(selected),
        uncovered_gene_count=0,
    )
    return coding, all_row


def write_summary(path: Path, rows: list[dict[str, object]]) -> None:
    fields = [
        "sample",
        "source_gff",
        "output_gff",
        "selected_gene_count",
        "output_gene_count",
        "output_feature_rows",
        "source_feature_rows",
        "embedded_fasta_omitted",
        "id_policy",
        "order_policy",
        "pass_gene_count",
        "ng_gene_count",
        "uncovered_gene_count",
    ]
    temporary = path.with_name(f".{path.name}.tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def main() -> int:
    args = parse_args()
    if args.parallel_jobs < 1:
        raise SystemExit("ERROR: --parallel-jobs must be a positive integer")
    samples = read_samples(args.samples_file)
    mapping = read_mapping(args.gene_id_map, samples)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    summary_path = args.output_dir / "coding_gene_gff_summary.tsv"
    output_paths = {
        sample: args.output_dir / f"{sample}.protein_coding.gff3"
        for sample in samples
    }
    existing = [
        path
        for path in [summary_path, args.output_dir / "all_gene_gff_summary.tsv",
                     *output_paths.values(),
                     *(args.output_dir / f"{sample}.all_genes.gff3" for sample in samples),
                     *(args.output_dir / f"{sample}.gene_coverage.tsv" for sample in samples)]
        if path.exists()
    ]
    if existing and not args.force:
        raise SystemExit(
            "ERROR: output exists; use --force to overwrite: "
            + ", ".join(str(path) for path in existing)
        )

    jobs = min(args.parallel_jobs, len(samples))
    tasks = [
        (
            sample,
            mapping[sample],
            find_gff(args.gff_dir, sample),
            args.output_dir,
        )
        for sample in samples
    ]
    if jobs > 1:
        with ProcessPoolExecutor(max_workers=jobs) as executor:
            futures = [executor.submit(export_sample, *task) for task in tasks]
            rows = [future.result() for future in futures]
    else:
        rows = [export_sample(*task) for task in tasks]

    coding_rows = [row[0] for row in rows]
    write_summary(summary_path, coding_rows)
    write_summary(args.output_dir / "all_gene_gff_summary.tsv", [row[1] for row in rows])
    rows = coding_rows
    total_genes = sum(int(row["output_gene_count"]) for row in rows)
    total_features = sum(int(row["output_feature_rows"]) for row in rows)
    from validate_gene_exports import validate_module6, write_manifest
    validate_module6(args.output_dir, samples)
    write_manifest(args.output_dir)
    print(f"samples={len(samples)}")
    print(f"coding_genes={total_genes}")
    print(f"feature_rows={total_features}")
    print(f"summary={summary_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
