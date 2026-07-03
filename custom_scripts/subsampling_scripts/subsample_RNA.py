#!/usr/bin/env python3

"""
subsample_fastq.py – 1-mismatch barcode correction, optional whitelist
----------------------------------------------------------------------
R1 layout (selectable):
  default        : [UMI (--umi-length)][cell barcode (--barcode-length)]   (sci-FATE2 / sci-RNA-seq3)
  --barcode-first: [cell barcode (--barcode-length)][UMI (--umi-length)]   (Drop-seq / scNT-seq)

Two modes for defining "real" barcodes:
  (a) --whitelist provided  -> real barcodes = whitelist entries (PASS 1 skipped)
  (b) no whitelist          -> real barcodes = those with >= --min-count raw reads

In both modes:
  Build a 1-substitution neighbor map from the real barcodes only.
  Reservoir-sample, correcting each read's barcode (exact or 1 mismatch);
  ambiguous neighbors are dropped. Write exactly --target-reads per kept barcode.
"""

import gzip
import random
import argparse
import subprocess
import io
from array import array
from pathlib import Path
from collections import defaultdict
from time import time

try:
    import pgzip
    _HAVE_PGZIP = True
except ImportError:
    _HAVE_PGZIP = False


def open_fastq_read(fn, buf=1 << 23):
    fn = str(fn)
    if fn.endswith(".gz"):
        if _HAVE_PGZIP:
            return pgzip.open(fn, "rt", thread=4)
        return io.TextIOWrapper(gzip.open(fn, "rb"), encoding="ascii", errors="replace")
    return open(fn, "rt", buffering=buf)


def open_fastq_write_pigz(path):
    path = str(path)
    try:
        proc = subprocess.Popen(["pigz", "-p", "4", "-c"],
                                stdin=subprocess.PIPE, stdout=open(path, "wb"))
        return io.TextIOWrapper(proc.stdin, encoding="ascii"), proc
    except FileNotFoundError:
        pass
    if _HAVE_PGZIP:
        return pgzip.open(path, "wt", thread=4), None
    return gzip.open(path, "wt"), None


def fastq_pair_generator(r1_file, r2_file):
    with open_fastq_read(r1_file) as f1, open_fastq_read(r2_file) as f2:
        rl1, rl2 = f1.readline, f2.readline
        while True:
            r1_0 = rl1()
            if not r1_0:
                break
            r1 = (r1_0, rl1(), rl1(), rl1())
            r2 = (rl2(), rl2(), rl2(), rl2())
            yield r1, r2


def load_whitelist(fn):
    with open(fn) as f:
        return {line.strip() for line in f if line.strip()}


def build_neighbor_map(real_barcodes):
    """
    Build exact + 1-substitution neighbor map from the real barcodes only.
    neighbor_seq -> canonical real barcode (or None if ambiguous).
    Exact matches always win over 1-mismatch neighbors.
    """
    bases = "ACGTN"
    neighbor_map = {}

    for bc in real_barcodes:
        neighbor_map[bc] = bc

    for bc in real_barcodes:
        bc_list = list(bc)
        for i in range(len(bc_list)):
            orig = bc_list[i]
            for b in bases:
                if b == orig:
                    continue
                bc_list[i] = b
                nb = "".join(bc_list)
                if nb in neighbor_map:
                    if neighbor_map[nb] != bc and neighbor_map[nb] not in real_barcodes:
                        neighbor_map[nb] = None
                else:
                    neighbor_map[nb] = bc
                bc_list[i] = orig

    for bc in real_barcodes:
        neighbor_map[bc] = bc

    return neighbor_map


def main():
    p = argparse.ArgumentParser(
        description="Subsample FASTQ pairs to exactly N reads per cell barcode "
                    "with 1-mismatch correction. Supports [UMI][CB] (default) or "
                    "[CB][UMI] (--barcode-first) R1 layouts. Whitelist optional.")
    p.add_argument("--r1", required=True)
    p.add_argument("--r2", required=True)
    p.add_argument("--barcode-length", type=int, required=True,
                   help="Cell barcode length in R1")
    p.add_argument("--umi-length", type=int, default=8,
                   help="UMI length in R1 (default: 8)")
    p.add_argument("--barcode-first", action="store_true",
                   help="R1 layout is [cell barcode][UMI] (e.g. Drop-seq/scNT-seq). "
                        "Default is [UMI][cell barcode] (sci-FATE2/sci-RNA-seq3).")
    p.add_argument("--target-reads", type=int, default=10000,
                   help="Reads per cell after subsampling")
    p.add_argument("--whitelist", default=None,
                   help="Optional barcode whitelist. If given, defines the 'real' "
                        "barcodes and skips the data-driven identification pass.")
    p.add_argument("--min-count", type=int, default=None,
                   help="(No-whitelist mode) Min raw read count for a barcode to be "
                        "called 'real'. Default: same as --target-reads")
    p.add_argument("--seed", type=int, default=1234)
    p.add_argument("--outdir", default="subsampled")
    p.add_argument("--out-prefix", default=None)
    args = p.parse_args()

    random.seed(args.seed)
    randint = random.randint

    start_time = time()
    r1_path = Path(args.r1).resolve()
    output_dir = r1_path.parent / args.outdir
    output_dir.mkdir(parents=True, exist_ok=True)

    if args.out_prefix is None:
        prefix = r1_path.name
        if prefix.endswith(".fastq.gz"): prefix = prefix[:-9]
        elif prefix.endswith(".fq.gz"):  prefix = prefix[:-6]
        prefix = prefix.replace("_R1", "")
    else:
        prefix = args.out_prefix

    out_r1_path = output_dir / f"{prefix}_R1.fastq.gz"
    out_r2_path = output_dir / f"{prefix}_R2.fastq.gz"
    print(f"Output directory: {output_dir}")

    bc_len   = args.barcode_length
    umi_len  = args.umi_length

    # determine barcode slice based on layout
    if args.barcode_first:
        bc_start = 0
        bc_end   = bc_len                       # CB = R1[0:bc_len]
        umi_desc = f"R1[{bc_len}:{bc_len + umi_len}]"
        layout   = "[CB][UMI]"
    else:
        bc_start = umi_len
        bc_end   = umi_len + bc_len             # CB = R1[umi_len:umi_len+bc_len]
        umi_desc = f"R1[0:{umi_len}]"
        layout   = "[UMI][CB]"

    target    = args.target_reads
    min_count = args.min_count if args.min_count is not None else target

    print(f"\nR1 layout    : {layout}")
    print(f"Cell barcode : R1[{bc_start}:{bc_end}]  (UMI = {umi_desc})")

    # define real barcodes
    if args.whitelist:
        print(f"\nWHITELIST MODE: loading {args.whitelist}")
        real_barcodes = load_whitelist(args.whitelist)
        wl_lens = {len(bc) for bc in real_barcodes}
        print(f"  Whitelist entries : {len(real_barcodes):,}")
        print(f"  Barcode length(s) : {sorted(wl_lens)}")
        if wl_lens != {bc_len}:
            print(f"  WARNING: whitelist length(s) {sorted(wl_lens)} != "
                  f"--barcode-length {bc_len}. Check settings.")
    else:
        t = time()
        print(f"\nNO-WHITELIST MODE: identifying barcodes from data "
              f"(threshold >= {min_count:,} raw reads)")
        print("PASS 1: counting raw barcodes …")
        raw_counts = defaultdict(int)
        total_reads = 0
        for r1, r2 in fastq_pair_generator(args.r1, args.r2):
            bc = r1[1][bc_start:bc_end]
            raw_counts[bc] += 1
            total_reads += 1
            if total_reads % 1_000_000 == 0:
                print(f"  Processed {total_reads:,} reads", flush=True)

        real_barcodes = {bc for bc, c in raw_counts.items() if c >= min_count}
        print(f"\nTotal read pairs        : {total_reads:,}")
        print(f"Distinct raw barcodes   : {len(raw_counts):,}")
        print(f"Identified real barcodes: {len(real_barcodes):,}")
        print(f"Elapsed                 : {time()-t:.1f}s")
        del raw_counts

    if not real_barcodes:
        print("ERROR: no real barcodes defined. Provide a --whitelist or lower --min-count.")
        return
    
    # build 1-mismatch neighbor map
    t = time()
    print("\nBuilding 1-mismatch neighbor map from real barcodes …")
    neighbor_map = build_neighbor_map(real_barcodes)
    print(f"  Neighbor map entries : {len(neighbor_map):,}")
    print(f"  Elapsed              : {time()-t:.1f}s")
    nmap_get = neighbor_map.get

    
    # PASS 2: reservoir-sample with correction
    t = time()
    print("\nPASS 2: reservoir sampling with 1-mismatch correction …")
    reservoirs = {}
    seen = defaultdict(int)
    read_idx = 0
    for r1, r2 in fastq_pair_generator(args.r1, args.r2):
        obs = r1[1][bc_start:bc_end]
        bc  = nmap_get(obs, None)
        if bc is not None:
            seen[bc] += 1
            n = seen[bc]
            res = reservoirs.get(bc)
            if res is None:
                res = reservoirs[bc] = array("l")
            if n <= target:
                res.append(read_idx)
            else:
                j = randint(0, n - 1)
                if j < target:
                    res[j] = read_idx
        read_idx += 1
        if read_idx % 1_000_000 == 0:
            print(f"  Processed {read_idx:,} reads", flush=True)

    eligible = {bc for bc, c in seen.items() if c >= target}
    selected_reads = set()
    for bc in eligible:
        selected_reads.update(reservoirs[bc])
    del reservoirs, seen, neighbor_map

    print(f"\nEligible barcodes    : {len(eligible):,}")
    print(f"Selected read pairs  : {len(selected_reads):,}")
    print(f"Elapsed              : {time()-t:.1f}s")

    # PASS 3: write selected reads
    t = time()
    print("\nPASS 3: writing FASTQ files …")
    sorted_selected = sorted(selected_reads)
    del selected_reads

    out_r1_fh, proc_r1 = open_fastq_write_pigz(out_r1_path)
    out_r2_fh, proc_r2 = open_fastq_write_pigz(out_r2_path)

    sel_iter = iter(sorted_selected)
    next_target = next(sel_iter, None)
    read_idx = 0
    written = 0
    w1, w2 = out_r1_fh.write, out_r2_fh.write

    for r1, r2 in fastq_pair_generator(args.r1, args.r2):
        if read_idx == next_target:
            w1(r1[0]); w1(r1[1]); w1(r1[2]); w1(r1[3])
            w2(r2[0]); w2(r2[1]); w2(r2[2]); w2(r2[3])
            written += 1
            next_target = next(sel_iter, None)
            if next_target is None:
                break
        read_idx += 1
        if read_idx % 1_000_000 == 0:
            print(f"  Processed {read_idx:,} reads", flush=True)

    out_r1_fh.close(); out_r2_fh.close()
    if proc_r1: proc_r1.wait()
    if proc_r2: proc_r2.wait()

    print(f"\nWritten read pairs : {written:,}")
    print(f"Elapsed            : {time()-t:.1f}s")

    print("\nDone")
    print(f"Mode           : {'whitelist' if args.whitelist else 'data-driven'}")
    print(f"R1 layout      : {layout}")
    print(f"R1 output      : {out_r1_path}")
    print(f"R2 output      : {out_r2_path}")
    print(f"Barcodes kept  : {len(eligible):,}")
    print(f"Expected reads : {len(eligible) * target:,}")
    print(f"Total elapsed  : {time()-start_time:.1f}s")

if __name__ == "__main__":
    main()
