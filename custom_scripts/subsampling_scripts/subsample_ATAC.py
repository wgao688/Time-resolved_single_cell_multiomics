#!/usr/bin/env python3

"""
subsample_ATAC.py – 10x Genomics scATAC-seq subsampling with 1-mismatch
barcode correction, optional whitelist
-------------------------------------------------------------------------
10x scATAC-seq read layout (4 synchronized FASTQ files, one record per
read across all files, in the same order):

    I1  : sample index read              (e.g. 8 bp)
    R1  : genomic read, forward mate
    R2  : cell barcode read              (16-24 bp depending on kit)
    R3  : genomic read, reverse mate

The barcode's exact position/orientation within R2 varies by kit:
  - Standard 10x scATAC-seq: R2 is 16 bp, barcode = R2[0:16], forward strand.
  - 10x Multiome ATAC (i5 index read used as "R2"): R2 is 24 bp, with an
    8 bp spacer preceding the 16 bp barcode, i.e. barcode = R2[8:24], and
    it commonly needs to be reverse-complemented to match the standard
    ATAC whitelist orientation (depends on the sequencer's i5 read direction).

This script handles either layout (or any other offset/orientation) via
--barcode-start, --barcode-length, and --barcode-revcomp.

This mirrors subsample_RNA.py's design, adapted for the fact that the
barcode is its own read (R2) rather than a slice of R1:

  (a) --whitelist provided  -> real barcodes = whitelist entries (PASS 1 skipped)
  (b) no whitelist          -> real barcodes = those with >= --min-count raw reads

In both modes:
  Build a 1-substitution neighbor map from the real barcodes only.
  Reservoir-sample using ONLY the R2 barcode file (cheap: it's short reads),
  correcting each read's extracted (and optionally revcomp'd) barcode
  (exact or 1 mismatch); ambiguous neighbors are dropped. Then do a single
  synchronized pass over I1/R1/R2/R3 to write exactly --target-reads reads
  per kept barcode to all provided output files.

--i1 is optional; if omitted, only R1/R2/R3 are read/written.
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


def fastq_record_generator(fn):
    """Yield (line0, line1, line2, line3) 4-tuples from a single FASTQ file."""
    with open_fastq_read(fn) as f:
        rl = f.readline
        while True:
            l0 = rl()
            if not l0:
                break
            yield (l0, rl(), rl(), rl())


def fastq_quad_generator(i1_file, r1_file, r2_file, r3_file):
    """
    Yield (i1, r1, r2, r3) synchronized 4-tuples of FASTQ records.
    i1 is None for every read if i1_file is None.
    """
    r1_gen = fastq_record_generator(r1_file)
    r2_gen = fastq_record_generator(r2_file)
    r3_gen = fastq_record_generator(r3_file)
    if i1_file is not None:
        i1_gen = fastq_record_generator(i1_file)
        for i1, r1, r2, r3 in zip(i1_gen, r1_gen, r2_gen, r3_gen):
            yield i1, r1, r2, r3
    else:
        for r1, r2, r3 in zip(r1_gen, r2_gen, r3_gen):
            yield None, r1, r2, r3


_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(_RC_TABLE)[::-1]


def make_barcode_extractor(start, length, do_revcomp):
    """
    Return a function seq -> barcode string, implementing the requested
    slice (0-indexed start, given length) and optional reverse-complement.
    """
    end = start + length
    if do_revcomp:
        def extract(seq):
            return revcomp(seq[start:end])
    else:
        def extract(seq):
            return seq[start:end]
    return extract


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


def strip_read_suffix(name):
    """Remove a trailing _R1/_R2/_R3/_I1 (with optional _001 lane suffix) token."""
    for tok in ("_R1", "_R2", "_R3", "_I1"):
        if tok in name:
            name = name.replace(tok, "")
    return name


def main():
    p = argparse.ArgumentParser(
        description="Subsample 10x scATAC-seq I1/R1/R2/R3 FASTQs to exactly N "
                    "reads per cell barcode with 1-mismatch correction. "
                    "Barcode is read entirely from R2. Whitelist optional.")
    p.add_argument("--r1", required=True, help="Genomic read, forward mate")
    p.add_argument("--r2", required=True, help="Cell barcode read")
    p.add_argument("--r3", required=True, help="Genomic read, reverse mate")
    p.add_argument("--i1", default=None, help="Sample index read (optional)")
    p.add_argument("--barcode-start", type=int, default=0,
                   help="0-indexed start position of the barcode within R2 "
                        "(default: 0). E.g. 10x Multiome ATAC uses an 8 bp "
                        "spacer before the barcode, so --barcode-start 8.")
    p.add_argument("--barcode-length", type=int, default=16,
                   help="Cell barcode length in R2 (default: 16)")
    p.add_argument("--barcode-revcomp", action="store_true",
                   help="Reverse-complement the extracted barcode before "
                        "correction/matching. Needed e.g. for 10x Multiome "
                        "ATAC, where the barcode is read on the i5 index "
                        "strand and must be revcomp'd to match the standard "
                        "ATAC whitelist orientation. Try both with/without "
                        "this flag and check which yields a higher fraction "
                        "of whitelist-matching barcodes if unsure.")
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
    r2_path = Path(args.r2).resolve()
    output_dir = r2_path.parent / args.outdir
    output_dir.mkdir(parents=True, exist_ok=True)

    if args.out_prefix is None:
        prefix = r2_path.name
        if prefix.endswith(".fastq.gz"): prefix = prefix[:-9]
        elif prefix.endswith(".fq.gz"):  prefix = prefix[:-6]
        prefix = strip_read_suffix(prefix)
    else:
        prefix = args.out_prefix

    out_i1_path = output_dir / f"{prefix}_I1.fastq.gz" if args.i1 else None
    out_r1_path = output_dir / f"{prefix}_R1.fastq.gz"
    out_r2_path = output_dir / f"{prefix}_R2.fastq.gz"
    out_r3_path = output_dir / f"{prefix}_R3.fastq.gz"
    print(f"Output directory: {output_dir}")

    bc_start = args.barcode_start
    bc_len = args.barcode_length
    bc_end = bc_start + bc_len
    do_revcomp = args.barcode_revcomp
    extract_bc = make_barcode_extractor(bc_start, bc_len, do_revcomp)
    target = args.target_reads
    min_count = args.min_count if args.min_count is not None else target

    print(f"\nBarcode read : R2[{bc_start}:{bc_end}]"
          f"{' (reverse-complemented)' if do_revcomp else ''}")
    print(f"I1 provided  : {'yes' if args.i1 else 'no'}")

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
        print("PASS 1: counting raw barcodes (scanning R2 only) …")
        raw_counts = defaultdict(int)
        total_reads = 0
        for r2 in fastq_record_generator(args.r2):
            bc = extract_bc(r2[1])
            raw_counts[bc] += 1
            total_reads += 1
            if total_reads % 1_000_000 == 0:
                print(f"  Processed {total_reads:,} reads", flush=True)

        real_barcodes = {bc for bc, c in raw_counts.items() if c >= min_count}
        print(f"\nTotal reads             : {total_reads:,}")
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

    # PASS 2: reservoir-sample with correction (scanning R2 only)
    t = time()
    print("\nPASS 2: reservoir sampling with 1-mismatch correction (R2 only) …")
    reservoirs = {}
    seen = defaultdict(int)
    read_idx = 0
    for r2 in fastq_record_generator(args.r2):
        obs = extract_bc(r2[1])
        bc = nmap_get(obs, None)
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
    print(f"Selected reads       : {len(selected_reads):,}")
    print(f"Elapsed              : {time()-t:.1f}s")

    # PASS 3: synchronized write across I1/R1/R2/R3
    t = time()
    print("\nPASS 3: writing FASTQ files (I1/R1/R2/R3 synchronized) …")
    sorted_selected = sorted(selected_reads)
    del selected_reads

    out_i1_fh = proc_i1 = None
    if args.i1:
        out_i1_fh, proc_i1 = open_fastq_write_pigz(out_i1_path)
    out_r1_fh, proc_r1 = open_fastq_write_pigz(out_r1_path)
    out_r2_fh, proc_r2 = open_fastq_write_pigz(out_r2_path)
    out_r3_fh, proc_r3 = open_fastq_write_pigz(out_r3_path)

    sel_iter = iter(sorted_selected)
    next_target = next(sel_iter, None)
    read_idx = 0
    written = 0

    for i1, r1, r2, r3 in fastq_quad_generator(args.i1, args.r1, args.r2, args.r3):
        if read_idx == next_target:
            if out_i1_fh is not None and i1 is not None:
                out_i1_fh.write(i1[0]); out_i1_fh.write(i1[1])
                out_i1_fh.write(i1[2]); out_i1_fh.write(i1[3])
            out_r1_fh.write(r1[0]); out_r1_fh.write(r1[1])
            out_r1_fh.write(r1[2]); out_r1_fh.write(r1[3])
            out_r2_fh.write(r2[0]); out_r2_fh.write(r2[1])
            out_r2_fh.write(r2[2]); out_r2_fh.write(r2[3])
            out_r3_fh.write(r3[0]); out_r3_fh.write(r3[1])
            out_r3_fh.write(r3[2]); out_r3_fh.write(r3[3])
            written += 1
            next_target = next(sel_iter, None)
            if next_target is None:
                break
        read_idx += 1
        if read_idx % 1_000_000 == 0:
            print(f"  Processed {read_idx:,} reads", flush=True)

    if out_i1_fh is not None: out_i1_fh.close()
    out_r1_fh.close(); out_r2_fh.close(); out_r3_fh.close()
    for proc in (proc_i1, proc_r1, proc_r2, proc_r3):
        if proc: proc.wait()

    print(f"\nWritten reads : {written:,}")
    print(f"Elapsed       : {time()-t:.1f}s")

    print("\nDone")
    print(f"Mode           : {'whitelist' if args.whitelist else 'data-driven'}")
    if out_i1_path: print(f"I1 output      : {out_i1_path}")
    print(f"R1 output      : {out_r1_path}")
    print(f"R2 output      : {out_r2_path}")
    print(f"R3 output      : {out_r3_path}")
    print(f"Barcodes kept  : {len(eligible):,}")
    print(f"Expected reads : {len(eligible) * target:,}")
    print(f"Total elapsed  : {time()-start_time:.1f}s")


if __name__ == "__main__":
    main()
