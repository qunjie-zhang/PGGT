import argparse
import re
import sys
import os
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait

SEG_RE = re.compile(r"[><]([^><\s]+)")


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--w", required=True)
    p.add_argument("--gfa", required=True)
    p.add_argument("--s", required=True)
    p.add_argument("--ids", required=True)
    p.add_argument("--source-summary", required=True)
    p.add_argument("--segment-source", required=True)
    p.add_argument("--coverage", required=True)
    p.add_argument("--missing", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--chunk-lines", type=int, default=20)
    return p.parse_args()


def parse_chunk(lines):
    need = set()
    walk_count = 0
    raw_count = 0

    for line in lines:
        if not line.strip():
            continue

        parts = line.rstrip().split("\t")
        if len(parts) < 5:
            continue

        walk_count += 1
        path = parts[4]

        for m in SEG_RE.finditer(path):
            need.add(m.group(1))
            raw_count += 1

    return need, walk_count, raw_count


def read_chunks(file, chunk_size):
    buf = []
    with open(file, "r") as f:
        for line in f:
            buf.append(line)
            if len(buf) >= chunk_size:
                yield buf
                buf = []
        if buf:
            yield buf


def main():
    args = parse_args()

    need = set()
    total_walk = 0
    total_raw = 0

    # -------- W parsing (parallel) --------
    if args.threads > 1:
        with ProcessPoolExecutor(max_workers=args.threads) as ex:
            futures = set()
            max_inflight = max(args.threads, args.threads * 2)

            def consume(done):
                for future in done:
                    n, w, r = future.result()
                    need.update(n)
                    nonlocal total_walk, total_raw
                    total_walk += w
                    total_raw += r

            for chunk in read_chunks(args.w, args.chunk_lines):
                futures.add(ex.submit(parse_chunk, chunk))
                if len(futures) >= max_inflight:
                    done, futures = wait(futures, return_when=FIRST_COMPLETED)
                    consume(done)
            if futures:
                consume(futures)
    else:
        for chunk in read_chunks(args.w, args.chunk_lines):
            n, w, r = parse_chunk(chunk)
            need.update(n)
            total_walk += w
            total_raw += r

    # -------- write IDs --------
    with open(args.ids, "w") as f:
        for x in sorted(need):
            f.write(x + "\n")

    # -------- scan GFA --------
    found = set()
    counter = Counter()

    with open(args.gfa, "r") as fin, \
         open(args.s, "w") as sout, \
         open(args.segment_source, "w") as segout:

        for line in fin:
            if not line.startswith("S\t"):
                continue

            parts = line.rstrip().split("\t")
            sid = parts[1]

            if sid not in need:
                continue

            seq = parts[2]
            sn = "NO_SN"

            for x in parts:
                if x.startswith("SN:Z:"):
                    sn = x[5:]
                    break

            found.add(sid)
            counter[sn] += 1

            segout.write(sid + "\t" + sn + "\n")
            sout.write(sid + "\t" + seq + "\n")

    # -------- report --------
    missing = need - found

    with open(args.coverage, "w") as f:
        f.write("missing_segment_in_S\t" + str(len(missing)) + "\n")

    with open(args.missing, "w") as f:
        for x in missing:
            f.write(x + "\n")

    with open(args.source_summary, "w") as f:
        for k, v in counter.most_common():
            f.write(k + "\t" + str(v) + "\n")

    sys.stdout.write("DONE\n")
    sys.stdout.write("needed=" + str(len(need)) + "\n")
    sys.stdout.write("found=" + str(len(found)) + "\n")
    sys.stdout.write("missing=" + str(len(missing)) + "\n")


if __name__ == "__main__":
    main()
