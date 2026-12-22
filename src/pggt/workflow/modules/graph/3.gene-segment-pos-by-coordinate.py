#!/usr/bin/env python3
import csv
import sys


def main():
    if len(sys.argv) != 3:
        print("usage: 3.gene-segment-pos-by-coordinate.py input.intersect.tsv output.tsv", file=sys.stderr)
        sys.exit(1)

    in_file, out_file = sys.argv[1], sys.argv[2]

    genes = {}

    with open(in_file, newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if len(row) < 11:
                continue

            chrom = row[0]
            gene_strand = row[3]
            gene_id = row[4]
            seg_start = int(row[7])
            seg_end = int(row[8])
            seg_id = int(row[10])

            if gene_id not in genes:
                genes[gene_id] = {
                    "strand": gene_strand,
                    "chr": chrom,
                    "start": seg_start,
                    "end": seg_end,
                    "start_seg_id": seg_id,
                    "end_seg_id": seg_id,
                }
                continue

            g = genes[gene_id]
            if seg_start < g["start"]:
                g["start"] = seg_start
                g["start_seg_id"] = seg_id
            if seg_end > g["end"]:
                g["end"] = seg_end
                g["end_seg_id"] = seg_id

    with open(out_file, "w", newline="") as fw:
        fw.write("gene_id\tgene_strand\tstart_seg_id\tend_seg_id\tchr\tstart\tend\n")
        for gene_id in sorted(genes):
            g = genes[gene_id]
            fw.write(
                f"{gene_id}\t{g['strand']}\t{g['start_seg_id']}\t{g['end_seg_id']}\t"
                f"{g['chr']}\t{g['start']}\t{g['end']}\n"
            )


if __name__ == "__main__":
    main()
