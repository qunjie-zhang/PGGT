#!/usr/bin/env python3
import argparse
import csv
from bisect import bisect_left


def parse_args():
    parser = argparse.ArgumentParser(
        description="Project gene segment intervals to reference coordinates with strict filters."
    )
    parser.add_argument("gene_segment_file")
    parser.add_argument("reference_segment_file")
    parser.add_argument("output_file")
    parser.add_argument("--skipped", default=None, help="Skipped-record log. Default: OUTPUT.skipped.tsv")
    parser.add_argument(
        "--max-nearest-id-distance",
        type=int,
        default=1000,
        help="Maximum numeric segment-ID distance allowed when an endpoint is absent in the reference. Default: 1000.",
    )
    parser.add_argument(
        "--max-projection-length",
        type=int,
        default=100000,
        help="Maximum projected reference interval length in bp. Default: 100000.",
    )
    return parser.parse_args()


def load_reference_segments(path):
    seg_map = {}
    seg_ids = []
    with open(path, newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) < 5:
                continue
            chrom, start, end, strand, sid = row[:5]
            sid = int(sid)
            seg_map[sid] = (chrom, int(start), int(end))
            seg_ids.append(sid)
    seg_ids.sort()
    return seg_map, seg_ids


def nearest_seg_id(want, seg_map, seg_ids, max_distance):
    if want in seg_map:
        return want, 0, "exact"

    idx = bisect_left(seg_ids, want)
    candidates = []
    if idx > 0:
        candidates.append(seg_ids[idx - 1])
    if idx < len(seg_ids):
        candidates.append(seg_ids[idx])

    if not candidates:
        return None, None, "missing"

    best = min(candidates, key=lambda sid: abs(sid - want))
    distance = abs(best - want)
    if distance > max_distance:
        return None, distance, "nearest_too_far"
    return best, distance, "nearest"


def write_skip(handle, row, reason, detail):
    gene_id = row.get("gene_id", "NA")
    start_seg = row.get("start_seg_id", "NA")
    end_seg = row.get("end_seg_id", "NA")
    chrom = row.get("chr", "NA")
    start = row.get("start", "NA")
    end = row.get("end", "NA")
    handle.write(
        f"{reason}\t{detail}\t{gene_id}\t{start_seg}\t{end_seg}\t{chrom}\t{start}\t{end}\n"
    )


def main():
    args = parse_args()
    skipped_path = args.skipped or args.output_file + ".skipped.tsv"
    seg_map, seg_ids = load_reference_segments(args.reference_segment_file)

    kept = 0
    skipped = 0

    with open(args.gene_segment_file, newline="") as fg, \
         open(args.output_file, "w", newline="") as out, \
         open(skipped_path, "w", newline="") as skip:

        reader = csv.DictReader(fg, delimiter="\t")
        skip.write("reason\tdetail\tgene_id\tstart_seg_id\tend_seg_id\tchr\tstart\tend\n")

        for row in reader:
            try:
                start_sid = int(row["start_seg_id"])
                end_sid = int(row["end_seg_id"])
            except (KeyError, ValueError):
                skipped += 1
                write_skip(skip, row, "bad_segment_id", "non_integer_or_missing")
                continue

            real_start, dist_start, mode_start = nearest_seg_id(
                start_sid, seg_map, seg_ids, args.max_nearest_id_distance
            )
            real_end, dist_end, mode_end = nearest_seg_id(
                end_sid, seg_map, seg_ids, args.max_nearest_id_distance
            )

            if real_start is None or real_end is None:
                skipped += 1
                detail = (
                    f"start_mode={mode_start};start_dist={dist_start};"
                    f"end_mode={mode_end};end_dist={dist_end}"
                )
                write_skip(skip, row, "missing_reference_endpoint", detail)
                continue

            start_chrom, start_s, start_e = seg_map[real_start]
            end_chrom, end_s, end_e = seg_map[real_end]
            if start_chrom != end_chrom:
                skipped += 1
                detail = f"start_ref={start_chrom}:{real_start};end_ref={end_chrom}:{real_end}"
                write_skip(skip, row, "cross_reference_chromosome", detail)
                continue

            # Reference segment coordinates are BED intervals: 0-based and
            # end-exclusive.
            ref_start = min(start_s, end_s)
            ref_end = max(start_e, end_e)
            projection_len = ref_end - ref_start
            if projection_len <= 0:
                skipped += 1
                detail = (
                    f"ref_start={ref_start};ref_end={ref_end};"
                    f"projection_len={projection_len}"
                )
                write_skip(skip, row, "invalid_projection_interval", detail)
                continue
            if projection_len > args.max_projection_length:
                skipped += 1
                detail = f"projection_len={projection_len};max={args.max_projection_length}"
                write_skip(skip, row, "projection_too_long", detail)
                continue

            out.write(
                f"{start_chrom}\t{ref_start}\t{ref_end}\t{real_start}\t{real_end}\t"
                f"{row['gene_id']}\t{row['gene_strand']}\t{start_sid}\t{end_sid}\t"
                f"{row['chr']}\t{row['start']}\t{row['end']}\n"
            )
            kept += 1

    print(f"kept={kept}")
    print(f"skipped={skipped}")
    print(f"skipped_log={skipped_path}")


if __name__ == "__main__":
    main()
