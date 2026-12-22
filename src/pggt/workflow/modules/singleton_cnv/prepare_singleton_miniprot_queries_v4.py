#!/usr/bin/env python3
"""Split singleton proteins into cross-sample query FASTAs for miniprot."""

from __future__ import annotations

import argparse
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protein-fasta", type=Path, required=True)
    parser.add_argument("--samples", nargs="+", required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def fasta_records(path):
    name = None
    sequence = []
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(sequence)
                name = line[1:].split()[0]
                sequence = []
            else:
                sequence.append(line.strip())
        if name is not None:
            yield name, "".join(sequence)


def main():
    args = parse_args()
    if not args.protein_fasta.is_file():
        raise SystemExit(f"ERROR: input FASTA does not exist: {args.protein_fasta}")
    if len(args.samples) != len(set(args.samples)):
        raise SystemExit("ERROR: --samples contains duplicates")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    outputs = {
        sample: args.out_dir / f"query_excluding_{sample}.fa"
        for sample in args.samples
    }
    for path in outputs.values():
        if path.exists() and not args.force:
            raise SystemExit(f"ERROR: output exists; use --force: {path}")

    handles = {sample: path.open("w") for sample, path in outputs.items()}
    counts = {sample: 0 for sample in args.samples}
    seen = set()
    try:
        for node, sequence in fasta_records(args.protein_fasta):
            if "|" not in node:
                raise SystemExit(f"ERROR: FASTA ID lacks sample prefix: {node}")
            source = node.split("|", 1)[0]
            if source not in handles:
                raise SystemExit(f"ERROR: unknown sample prefix in FASTA: {node}")
            if node in seen:
                raise SystemExit(f"ERROR: duplicate FASTA ID: {node}")
            seen.add(node)
            for target, handle in handles.items():
                if target == source:
                    continue
                handle.write(f">{node}\n")
                for start in range(0, len(sequence), 60):
                    handle.write(sequence[start:start + 60] + "\n")
                counts[target] += 1
    finally:
        for handle in handles.values():
            handle.close()

    for sample in args.samples:
        print(f"{sample}_cross_sample_queries: {counts[sample]}")
        print(f"{sample}_query_fasta: {outputs[sample]}")


if __name__ == "__main__":
    main()
