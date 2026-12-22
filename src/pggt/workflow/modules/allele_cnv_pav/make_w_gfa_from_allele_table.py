#!/usr/bin/env python3
"""Generate per-sample and combined W-only GFA from the compact table."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path


META_COLUMNS = {
    "filtered_component_id",
    "total_genes",
    "species_count",
    "component_class",
    "representative_geneID",
}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-table", type=Path, required=True)
    parser.add_argument("--samples-file", type=Path, required=True)
    parser.add_argument("--gff-dir", type=Path, required=True)
    parser.add_argument("--gene-id-map", type=Path)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--output-suffix", default=".W.gfa")
    parser.add_argument("--combined-name", default="allele_CNV_PAV.W.gfa")
    parser.add_argument(
        "--allow-missing-gff-genes",
        action="store_true",
        help="Report but do not fail when table genes are absent from GFF.",
    )
    parser.add_argument("--allow-empty-samples", action="store_true",
                        help="Allow a valid sample with no selected genes")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def read_gene_id_map(path):
    original_to_output = {}
    if path is None:
        return original_to_output
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample", "original_gene_id", "output_gene_id"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise SystemExit(f"ERROR: invalid gene ID mapping table: {path}")
        for row in reader:
            key = (row["sample"], row["original_gene_id"])
            output = row["output_gene_id"]
            if key in original_to_output and original_to_output[key] != output:
                raise SystemExit(f"ERROR: conflicting gene ID mapping: {key}")
            original_to_output[key] = output
    return original_to_output


def read_samples(path):
    samples = []
    seen = set()
    with path.open() as handle:
        for line_no, line in enumerate(handle, start=1):
            value = line.strip()
            if not value:
                continue
            fields = value.split()
            if len(fields) != 1:
                raise SystemExit(
                    f"ERROR: sample list must have one column at line {line_no}"
                )
            sample = fields[0]
            if sample in seen:
                raise SystemExit(f"ERROR: duplicate sample: {sample}")
            seen.add(sample)
            samples.append(sample)
    if len(samples) < 2:
        raise SystemExit("ERROR: sample list must contain at least two samples")
    return samples


def split_genes(value):
    if value is None:
        return []
    return [
        item.strip()
        for item in value.split(",")
        if item.strip() and item.strip() != "NA"
    ]


def natural_key(text):
    return [
        int(item) if item.isdigit() else item
        for item in re.split(r"(\d+)", text)
    ]


def parse_attr_id(attributes):
    for item in attributes.split(";"):
        if "=" not in item:
            continue
        key, value = item.split("=", 1)
        if key == "ID":
            return value
    return None


def validate_segment_id(value, component_id):
    if (
        not value
        or value == "NA"
        or any(character.isspace() for character in value)
        or ">" in value
        or "<" in value
    ):
        raise SystemExit(
            "ERROR: representative_geneID cannot be used in a GFA walk: "
            f"{component_id}: {value!r}"
        )


def load_component_map(path, samples):
    gene_to_segment = {}
    gene_to_component = {}
    component_rows = []
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit(f"ERROR: empty component table: {path}")
        required = META_COLUMNS | set(samples)
        missing = required - set(reader.fieldnames)
        if missing:
            raise SystemExit(
                "ERROR: compact table lacks required columns: "
                + ",".join(sorted(missing))
            )
        seen_components = set()
        seen_segments = set()
        for row in reader:
            component_id = row["filtered_component_id"]
            segment_id = row["representative_geneID"]
            if component_id in seen_components:
                raise SystemExit(
                    f"ERROR: duplicate component: {component_id}"
                )
            seen_components.add(component_id)
            validate_segment_id(segment_id, component_id)
            if segment_id in seen_segments:
                raise SystemExit(
                    f"ERROR: duplicate representative_geneID: {segment_id}"
                )
            seen_segments.add(segment_id)
            gene_count = 0
            for sample in samples:
                for gene in split_genes(row.get(sample)):
                    key = (sample, gene)
                    if key in gene_to_segment:
                        raise SystemExit(
                            "ERROR: gene occurs in multiple components: "
                            f"{sample}|{gene}"
                        )
                    gene_to_segment[key] = segment_id
                    gene_to_component[key] = component_id
                    gene_count += 1
            if gene_count == 0:
                raise SystemExit(
                    f"ERROR: component has no genes: {component_id}"
                )
            component_rows.append(
                {
                    "filtered_component_id": component_id,
                    "representative_geneID": segment_id,
                    "component_class": row["component_class"],
                    "total_genes": row["total_genes"],
                    "species_count": row["species_count"],
                }
            )
    return gene_to_segment, gene_to_component, component_rows


def find_gff(directory, sample):
    exact = [
        directory / f"{sample}.renamed.sorted.chr.gff3",
        directory / f"{sample}.gff3",
        directory / f"{sample}.gff",
    ]
    for path in exact:
        if path.is_file() and path.stat().st_size > 0:
            return path
    matches = sorted(
        path
        for path in directory.iterdir()
        if path.is_file()
        and sample.lower() in path.name.lower()
        and path.suffix.lower() in {".gff", ".gff3"}
        and path.stat().st_size > 0
    )
    if len(matches) != 1:
        raise SystemExit(
            f"ERROR: cannot uniquely resolve GFF for {sample}; "
            f"matches={len(matches)}"
        )
    return matches[0]


def read_gff_genes(path, allow_empty=False):
    genes = []
    seen = set()
    with path.open() as handle:
        for line_no, line in enumerate(handle, start=1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            gene_id = parse_attr_id(fields[8])
            if not gene_id:
                continue
            if gene_id in seen:
                raise SystemExit(
                    f"ERROR: duplicate gene ID in {path}: {gene_id}"
                )
            try:
                start = int(fields[3])
                end = int(fields[4])
            except ValueError:
                raise SystemExit(
                    f"ERROR: invalid GFF coordinates at {path}:{line_no}"
                )
            if start < 1 or end < start:
                raise SystemExit(
                    f"ERROR: invalid GFF interval at {path}:{line_no}"
                )
            seen.add(gene_id)
            genes.append(
                {
                    "chrom": fields[0],
                    "start": start,
                    "end": end,
                    "strand": fields[6],
                    "gene_id": gene_id,
                }
            )
    if not genes and not allow_empty:
        raise SystemExit(f"ERROR: no gene records in GFF: {path}")
    return genes


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fields,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    for path in (args.component_table, args.samples_file):
        if not path.is_file():
            raise SystemExit(f"ERROR: input does not exist: {path}")
    if not args.gff_dir.is_dir():
        raise SystemExit(f"ERROR: GFF directory does not exist: {args.gff_dir}")
    if args.gene_id_map is not None and not args.gene_id_map.is_file():
        raise SystemExit(f"ERROR: gene ID mapping does not exist: {args.gene_id_map}")
    samples = read_samples(args.samples_file)
    original_to_output = read_gene_id_map(args.gene_id_map)
    gene_to_segment, gene_to_component, component_rows = load_component_map(
        args.component_table, samples
    )

    outputs = [
        args.outdir / f"{sample}{args.output_suffix}" for sample in samples
    ]
    outputs.extend(
        [
            args.outdir / args.combined_name,
            args.outdir / "component_segment_map.tsv",
            args.outdir / "gene_segment_map.tsv",
            args.outdir / "chromosome_w_path_stats.tsv",
            args.outdir / "missing_or_extra_genes.tsv",
            args.outdir / "make_w_gfa.summary.tsv",
        ]
    )
    for path in outputs:
        if path.exists() and not args.force:
            raise SystemExit(f"ERROR: output exists; use --force: {path}")
    args.outdir.mkdir(parents=True, exist_ok=True)

    write_tsv(
        args.outdir / "component_segment_map.tsv",
        [
            "filtered_component_id",
            "representative_geneID",
            "component_class",
            "total_genes",
            "species_count",
        ],
        component_rows,
    )
    gene_rows = [
        {
            "sample": sample,
            "gene_id": gene,
            "filtered_component_id": gene_to_component[(sample, gene)],
            "representative_geneID": gene_to_segment[(sample, gene)],
        }
        for sample, gene in sorted(
            gene_to_segment,
            key=lambda item: (samples.index(item[0]), natural_key(item[1])),
        )
    ]
    write_tsv(
        args.outdir / "gene_segment_map.tsv",
        [
            "sample",
            "gene_id",
            "filtered_component_id",
            "representative_geneID",
        ],
        gene_rows,
    )

    all_w_lines = []
    stats_rows = []
    issue_rows = []
    summary_rows = []
    total_missing = 0
    for sample in samples:
        gff_path = find_gff(args.gff_dir, sample)
        genes = read_gff_genes(gff_path, args.allow_empty_samples)
        for record in genes:
            record["gene_id"] = original_to_output.get(
                (sample, record["gene_id"]), record["gene_id"]
            )
        gff_ids = {record["gene_id"] for record in genes}
        expected = {
            gene for current_sample, gene in gene_to_segment
            if current_sample == sample
        }
        missing = sorted(expected - gff_ids, key=natural_key)
        extra = sorted(gff_ids - expected, key=natural_key)
        total_missing += len(missing)
        issue_rows.extend(
            {
                "sample": sample,
                "gene_id": gene,
                "reason": "component_gene_missing_from_gff",
            }
            for gene in missing
        )
        issue_rows.extend(
            {
                "sample": sample,
                "gene_id": gene,
                "reason": "gff_gene_not_in_component_table",
            }
            for gene in extra
        )

        by_chrom = defaultdict(list)
        unknown_strand = 0
        for record in genes:
            if record["gene_id"] in expected:
                by_chrom[record["chrom"]].append(record)

        sample_lines = []
        written = set()
        for chrom in sorted(by_chrom, key=natural_key):
            records = sorted(
                by_chrom[chrom],
                key=lambda record: (
                    record["start"],
                    record["end"],
                    record["gene_id"],
                ),
            )
            visits = []
            for record in records:
                gene = record["gene_id"]
                segment = gene_to_segment[(sample, gene)]
                if record["strand"] == "-":
                    orientation = "<"
                else:
                    orientation = ">"
                    if record["strand"] != "+":
                        unknown_strand += 1
                visits.append(f"{orientation}{segment}")
                written.add(gene)
            if not visits:
                continue
            line = (
                f"W\t{sample}\t0\t{chrom}\t*\t*\t"
                + "".join(visits)
                + "\n"
            )
            sample_lines.append(line)
            all_w_lines.append(line)
            segment_counts = Counter(visit[1:] for visit in visits)
            stats_rows.append(
                {
                    "sample": sample,
                    "chromosome": chrom,
                    "gene_visits": len(visits),
                    "unique_components": len(segment_counts),
                    "copy_number_revisits": sum(
                        count - 1
                        for count in segment_counts.values()
                        if count > 1
                    ),
                }
            )

        not_written = sorted(expected - written, key=natural_key)
        issue_rows.extend(
            {
                "sample": sample,
                "gene_id": gene,
                "reason": "component_gene_not_written_to_w_path",
            }
            for gene in not_written
            if gene not in missing
        )
        sample_path = args.outdir / f"{sample}{args.output_suffix}"
        with sample_path.open("w") as handle:
            handle.writelines(sample_lines)
        if not sample_lines and not args.allow_empty_samples:
            raise SystemExit(f"ERROR: no W lines produced for {sample}")
        summary_rows.append(
            {
                "sample": sample,
                "gff_file": str(gff_path.resolve()),
                "gff_genes": len(gff_ids),
                "component_genes": len(expected),
                "written_gene_visits": len(written),
                "w_chromosomes": len(sample_lines),
                "component_genes_missing_from_gff": len(missing),
                "gff_genes_not_in_component_table": len(extra),
                "unknown_strand_records": unknown_strand,
                "gfa_file": sample_path.name,
                "status": "OK" if sample_lines else ("NO_CODING_GENES" if not expected and "protein_coding" in args.combined_name else "NO_GENES"),
            }
        )

    combined_path = args.outdir / args.combined_name
    with combined_path.open("w") as handle:
        handle.writelines(all_w_lines)

    write_tsv(
        args.outdir / "chromosome_w_path_stats.tsv",
        [
            "sample",
            "chromosome",
            "gene_visits",
            "unique_components",
            "copy_number_revisits",
        ],
        stats_rows,
    )
    write_tsv(
        args.outdir / "missing_or_extra_genes.tsv",
        ["sample", "gene_id", "reason"],
        issue_rows,
    )
    write_tsv(
        args.outdir / "make_w_gfa.summary.tsv",
        [
            "sample",
            "gff_file",
            "gff_genes",
            "component_genes",
            "written_gene_visits",
            "w_chromosomes",
            "component_genes_missing_from_gff",
            "gff_genes_not_in_component_table",
            "unknown_strand_records",
            "gfa_file",
            "status",
        ],
        summary_rows,
    )
    if total_missing and not args.allow_missing_gff_genes:
        raise SystemExit(
            "ERROR: component genes are missing from GFF: "
            f"{total_missing}; see missing_or_extra_genes.tsv"
        )
    print(f"samples: {len(samples)}")
    print(f"components: {len(component_rows)}")
    print(f"gene_visits: {len(gene_to_segment)}")
    print(f"W_lines: {len(all_w_lines)}")
    print(f"combined_gfa: {combined_path}")


if __name__ == "__main__":
    main()
