#!/usr/bin/env python3
import sys
import os
import re
import time
import tempfile
import shutil
import multiprocessing
import psutil
from array import array
from contextlib import ExitStack
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED


WORKER_LENGTHS = None
WORKER_NUMERIC_MODE = False


def mem_mb():
    return psutil.Process(os.getpid()).memory_info().rss / 1024 / 1024


def parse_walk_iter(walk_str):
    """
    流式解析 W 行路径。
    例如 >19074<19075>19076
    返回:
        ('19074', '+')
        ('19075', '-')
        ('19076', '+')
    """
    for m in re.finditer(r'([><])([^><\s]+)', walk_str):
        strand = '+' if m.group(1) == '>' else '-'
        yield m.group(2), strand


def detect_numeric_ids(s_file):
    """
    检查 segment ID 是否基本都是数字。
    """
    max_id = 0
    segment_count = 0

    with open(s_file, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            seg_id = line.split()[0]
            if not seg_id.isdigit():
                return False, None, None
            max_id = max(max_id, int(seg_id))
            segment_count += 1

    return True, max_id, segment_count


def read_lengths_as_array(s_file, max_id):
    """
    用 array 存 segment 长度。
    仅适合 segment ID 全是数字且最大 ID 不过大的情况。
    """
    lengths = array('I', [0]) * (max_id + 1)
    count = 0

    with open(s_file, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            parts = line.split()
            if len(parts) < 2:
                continue

            seg_id = int(parts[0])
            seq = parts[1]

            if len(parts) >= 3:
                try:
                    length = int(parts[2])
                except ValueError:
                    length = len(seq)
            else:
                length = len(seq)

            lengths[seg_id] = length
            count += 1

            if count % 1000000 == 0:
                print(f"已加载 {count:,} 个 segment 长度，内存 {mem_mb():.2f} MB", flush=True)

    return lengths


def read_lengths_as_dict(s_file):
    """
    fallback：如果 segment ID 不是纯数字，则用 dict。
    """
    lengths = {}
    count = 0

    with open(s_file, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            parts = line.split()
            if len(parts) < 2:
                continue

            seg_id = parts[0]
            seq = parts[1]

            if len(parts) >= 3:
                try:
                    length = int(parts[2])
                except ValueError:
                    length = len(seq)
            else:
                length = len(seq)

            lengths[seg_id] = length
            count += 1

            if count % 1000000 == 0:
                print(f"已加载 {count:,} 个 segment 长度，内存 {mem_mb():.2f} MB", flush=True)

    return lengths


def should_use_numeric_array(max_id, segment_count, max_array_bytes=512 * 1024 * 1024):
    """Avoid arrays dominated by unused slots for sparse numeric IDs."""
    slots = max_id + 1
    array_bytes = slots * array("I").itemsize
    return array_bytes <= max_array_bytes and slots <= max(1, segment_count * 4)


def get_seg_len(seg_id, lengths, numeric_mode):
    if numeric_mode:
        if not seg_id.isdigit():
            return None
        sid = int(seg_id)
        if sid >= len(lengths):
            return None
        length = lengths[sid]
        return length if length > 0 else None
    else:
        return lengths.get(seg_id)


def process_one_w_line(line, lengths, numeric_mode, tmp_dir, line_no, out_handle=None, miss_handle=None):
    """
    处理一条 W 行。
    不返回巨大列表，而是写入一个临时文件。
    """
    line = line.strip()
    if not line:
        return None

    parts = line.split()
    if len(parts) < 5:
        return {
            "tmp": None,
            "line_no": line_no,
            "records": 0,
            "status": "BAD_COLUMNS",
            "sample": "NA",
            "chr": "NA",
        }

    sample_id = parts[0]
    chr_name = parts[1]

    try:
        w_start = int(parts[2])
        w_end = int(parts[3])
    except ValueError:
        return {
            "tmp": None,
            "line_no": line_no,
            "records": 0,
            "status": "BAD_COORD",
            "sample": sample_id,
            "chr": chr_name,
        }

    walk_str = parts[4]
    if not walk_str.startswith(">") and not walk_str.startswith("<"):
        return {
            "tmp": None,
            "line_no": line_no,
            "records": 0,
            "status": "BAD_WALK",
            "sample": sample_id,
            "chr": chr_name,
        }

    tmp_path = os.path.join(tmp_dir, f"wline_{line_no}.tsv") if out_handle is None else None
    miss_path = os.path.join(tmp_dir, f"wline_{line_no}.missing.tsv") if miss_handle is None else None

    current_pos = w_start
    records = 0
    missing = 0

    with ExitStack() as stack:
        out = out_handle or stack.enter_context(open(tmp_path, "w", encoding="utf-8"))
        miss = miss_handle or stack.enter_context(open(miss_path, "w", encoding="utf-8"))

        for seg_id, strand in parse_walk_iter(walk_str):
            seg_len = get_seg_len(seg_id, lengths, numeric_mode)

            if seg_len is None:
                missing += 1
                miss.write(f"{sample_id}\t{chr_name}\t{seg_id}\n")
                continue

            # GFA W coordinates and BED intervals are both 0-based,
            # end-exclusive. Keeping this convention avoids invalid 0-0
            # intervals for one-base segments and makes the output safe for
            # direct use with bedtools.
            seg_start = current_pos
            seg_end = current_pos + seg_len

            out.write(
                f"{chr_name}\t{seg_start}\t{seg_end}\t{strand}\t{seg_id}\n"
            )

            records += 1
            current_pos = seg_end

    if missing > 0:
        status = "MISSING_SEGMENT_LENGTH"
    elif current_pos == w_end:
        status = "OK"
    else:
        status = "LENGTH_MISMATCH"

    return {
        "tmp": tmp_path,
        "missing_tmp": miss_path,
        "line_no": line_no,
        "records": records,
        "missing": missing,
        "status": status,
        "sample": sample_id,
        "chr": chr_name,
        "w_start": w_start,
        "w_end": w_end,
        "calculated_end": current_pos,
    }


def merge_tmp_file(src, out_handle):
    if src and os.path.exists(src) and os.path.getsize(src) > 0:
        with open(src, "r", encoding="utf-8") as f:
            shutil.copyfileobj(f, out_handle)


def initialize_worker(lengths, numeric_mode):
    global WORKER_LENGTHS, WORKER_NUMERIC_MODE
    WORKER_LENGTHS = lengths
    WORKER_NUMERIC_MODE = numeric_mode


def process_w_batch_worker(batch, tmp_dir, batch_id):
    missing_path = os.path.join(tmp_dir, f"batch_{batch_id}.missing.tsv")
    results = []
    output_paths = {}
    output_handles = {}
    with ExitStack() as stack:
        missing = stack.enter_context(open(missing_path, "w", encoding="utf-8"))
        for line_no, line in batch:
            parts = line.strip().split()
            output = None
            if len(parts) >= 5:
                sample = parts[0]
                if sample not in output_paths:
                    path = os.path.join(tmp_dir, f"batch_{batch_id}.{sample}.tsv")
                    output_paths[sample] = path
                    output_handles[sample] = stack.enter_context(
                        open(path, "w", encoding="utf-8")
                    )
                output = output_handles[sample]
            result = process_one_w_line(
                line, WORKER_LENGTHS, WORKER_NUMERIC_MODE, tmp_dir, line_no,
                output, missing,
            )
            if result is not None:
                results.append(result)
    return {"results": results, "outputs": output_paths, "missing_tmp": missing_path}


def collect_batch(result, shard_handles, shard_dir, miss_out, check_out):
    if result is None:
        return 0
    records = 0
    for item in result["results"]:
        records += item.get("records", 0)
        check_out.write(
            f"{item.get('line_no')}\t{item.get('sample')}\t{item.get('chr')}\t"
            f"{item.get('w_start', 'NA')}\t{item.get('w_end', 'NA')}\t"
            f"{item.get('calculated_end', 'NA')}\t{item.get('status')}\t"
            f"{item.get('records', 0)}\t{item.get('missing', 0)}\n"
        )
    for sample, source_path in result.get("outputs", {}).items():
        if sample not in shard_handles:
            shard_handles[sample] = open(
                os.path.join(shard_dir, f"{sample}.segments.unsorted.tsv"),
                "w", encoding="utf-8",
            )
        merge_tmp_file(source_path, shard_handles[sample])
    merge_tmp_file(result.get("missing_tmp"), miss_out)
    for path in [*result.get("outputs", {}).values(), result.get("missing_tmp")]:
        if path:
            try:
                os.unlink(path)
            except FileNotFoundError:
                pass
    return records


def main():
    if len(sys.argv) < 3:
        print(
            "用法: python 2.segment-pos-threaded-lowmem.py "
            "all.w all.s [processes] [max_inflight] [shard_dir]"
        )
        sys.exit(1)

    w_file = sys.argv[1]
    s_file = sys.argv[2]
    threads = int(sys.argv[3]) if len(sys.argv) >= 4 else 4
    max_inflight = int(sys.argv[4]) if len(sys.argv) >= 5 else threads * 2
    shard_dir = sys.argv[5] if len(sys.argv) >= 6 else "segment_shards"
    workers = max(1, min(threads, max_inflight))
    os.makedirs(shard_dir, exist_ok=True)

    print(f"程序开始时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"初始内存: {mem_mb():.2f} MB")
    print(f"W 文件: {w_file}, 大小 {os.path.getsize(w_file)/1024/1024/1024:.2f} GB")
    print(f"S 文件: {s_file}, 大小 {os.path.getsize(s_file)/1024/1024/1024:.2f} GB")
    print(f"请求进程数: {threads}")
    print(f"实际进程数: {workers}")
    print(f"最大待完成任务数: {max_inflight}")
    print(f"物种分片目录: {shard_dir}")

    print("检测 segment ID 类型...")
    numeric_ids, max_id, segment_count = detect_numeric_ids(s_file)

    if numeric_ids and should_use_numeric_array(max_id, segment_count):
        numeric_mode = True
        print(f"segment ID 为密集数字编号，最大 ID = {max_id}")
        print("使用 array('I') 存储长度，减少内存占用")
        lengths = read_lengths_as_array(s_file, max_id)
    else:
        numeric_mode = False
        print("segment ID 为非数字或稀疏数字编号，使用 dict 存储长度")
        lengths = read_lengths_as_dict(s_file)

    print(f"segment 长度加载完成，当前内存: {mem_mb():.2f} MB")

    tmp_dir = tempfile.mkdtemp(prefix="gfa_segpos_")
    print(f"临时目录: {tmp_dir}")

    total_records = 0
    processed_lines = 0
    submitted = 0
    start_time = time.time()

    shard_handles = {}
    initialize_worker(lengths, numeric_mode)
    context = multiprocessing.get_context("fork")
    with open("missing_segment_length.log", "w", encoding="utf-8") as miss_out, \
         open("walk_length_check.log", "w", encoding="utf-8") as check_out, \
         open(w_file, "r", encoding="utf-8") as fin, \
         ProcessPoolExecutor(
             max_workers=workers,
             mp_context=context,
             initializer=initialize_worker,
             initargs=(lengths, numeric_mode),
         ) as executor:

        miss_out.write("sample-id\tchr\tsegment-id\n")
        check_out.write("line-no\tsample-id\tchr\tw_start\tw_end\tcalculated_end\tstatus\trecords\tmissing\n")

        futures = set()
        batch = []
        batch_id = 0

        def collect_done(done):
            nonlocal total_records, processed_lines
            for future in done:
                result = future.result()
                total_records += collect_batch(
                    result, shard_handles, shard_dir, miss_out, check_out
                )
                processed_lines += len(result["results"])
                if processed_lines and processed_lines % 1000 < len(result["results"]):
                    elapsed = time.time() - start_time
                    print(
                        f"已完成 {processed_lines:,} 条 W 行，写出 {total_records:,} 条 segment 记录，"
                        f"耗时 {elapsed/60:.2f} 分钟，内存 {mem_mb():.2f} MB",
                        flush=True,
                    )

        def submit_batch():
            nonlocal batch_id, submitted, batch
            if not batch:
                return
            batch_id += 1
            submitted += len(batch)
            future = executor.submit(process_w_batch_worker, batch, tmp_dir, batch_id)
            futures.add(future)
            batch = []

        for line_no, line in enumerate(fin, start=1):
            batch.append((line_no, line))
            if len(batch) >= 32:
                submit_batch()
                if len(futures) >= max_inflight:
                    done, futures = wait(futures, return_when=FIRST_COMPLETED)
                    collect_done(done)
        submit_batch()
        while futures:
            done, futures = wait(futures, return_when=FIRST_COMPLETED)
            collect_done(done)

    for handle in shard_handles.values():
        handle.close()

    shutil.rmtree(tmp_dir)

    print("\n===== 处理完成 =====")
    print(f"提交 W 行数: {submitted:,}")
    print(f"完成 W 行数: {processed_lines:,}")
    print(f"写出 segment 记录数: {total_records:,}")
    print(f"最终内存: {mem_mb():.2f} MB")
    print(f"结束时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")


if __name__ == "__main__":
    main()
