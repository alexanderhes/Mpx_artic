#!/usr/bin/env python3
"""Read counts and read-length metrics for one sample, plus a length histogram.

Replaces the zcat | wc -l counting in READ_STATS: one pass over the raw FASTQs
yields both the read count and the length distribution.

Lengths are accumulated as a count-per-length table rather than a list, so memory
is bounded by the longest read, not the number of reads. Median and N50 are
computed exactly from that table.

Writes:
  <prefix>_read_stats.tsv    one data row, for COMBINE_STATS
  <prefix>_read_lengths.tsv  bin_start<TAB>count, for the distribution plot
"""
import argparse
import glob
import gzip
import os
import sys


def iter_lengths(path):
    """Yield sequence lengths from a FASTQ (plain or gzipped)."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                yield len(line.rstrip("\n"))


def tally(paths):
    counts = {}
    for p in paths:
        for ln in iter_lengths(p):
            counts[ln] = counts.get(ln, 0) + 1
    return counts


def metrics(counts):
    """n, bases, min, max, mean, median, N50 from a length->count table."""
    n = sum(counts.values())
    if n == 0:
        return dict(n=0, bases=0, min=0, max=0, mean=0.0, median=0, n50=0)
    bases = sum(ln * c for ln, c in counts.items())
    lengths = sorted(counts)

    # Median: walk the table to the n/2-th read
    half, seen, median = n / 2.0, 0, lengths[-1]
    for ln in lengths:
        seen += counts[ln]
        if seen >= half:
            median = ln
            break

    # N50: longest length L where reads >= L cover half the bases
    target, acc, n50 = bases / 2.0, 0, lengths[0]
    for ln in reversed(lengths):
        acc += ln * counts[ln]
        if acc >= target:
            n50 = ln
            break

    return dict(n=n, bases=bases, min=lengths[0], max=lengths[-1],
                mean=bases / n, median=median, n50=n50)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", required=True, help="directory of raw .fastq.gz")
    ap.add_argument("--filtered", required=True, help="guppyplex-filtered FASTQ")
    ap.add_argument("--mapped-reads", type=int, required=True)
    ap.add_argument("--sample", required=True, help="{barcode}_{sample_id}")
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--bin-width", type=int, default=50)
    args = ap.parse_args()

    raw_paths = sorted(glob.glob(os.path.join(args.raw_dir, "*.fastq.gz")))
    raw_paths += sorted(glob.glob(os.path.join(args.raw_dir, "*.fastq")))
    if not raw_paths:
        print(f"WARNING: no FASTQ files found in {args.raw_dir}", file=sys.stderr)

    raw = tally(raw_paths)
    filt = tally([args.filtered]) if os.path.exists(args.filtered) else {}

    r, f = metrics(raw), metrics(filt)
    mapped = args.mapped_reads
    mapped_pct = (100.0 * mapped / f["n"]) if f["n"] else 0.0

    cols = [
        ("Sample", args.sample),
        ("Raw_Reads", r["n"]),
        ("Filtered_Reads", f["n"]),
        ("Mapped_Reads", mapped),
        ("Mapped_Percentage", f"{mapped_pct:.4f}"),
        ("Raw_Bases", r["bases"]),
        ("RawLen_Min", r["min"]),
        ("RawLen_Median", r["median"]),
        ("RawLen_Mean", f"{r['mean']:.1f}"),
        ("RawLen_N50", r["n50"]),
        ("RawLen_Max", r["max"]),
        ("FilteredLen_Median", f["median"]),
        ("FilteredLen_N50", f["n50"]),
    ]
    with open(f"{args.prefix}_read_stats.tsv", "w") as fh:
        fh.write("\t".join(k for k, _ in cols) + "\n")
        fh.write("\t".join(str(v) for _, v in cols) + "\n")

    # Binned histogram of RAW lengths for the distribution plot
    width = max(1, args.bin_width)
    hist = {}
    for ln, c in raw.items():
        hist[(ln // width) * width] = hist.get((ln // width) * width, 0) + c
    with open(f"{args.prefix}_read_lengths.tsv", "w") as fh:
        fh.write("bin_start\tbin_width\tcount\n")
        for b in sorted(hist):
            fh.write(f"{b}\t{width}\t{hist[b]}\n")

    print(f"{args.sample}: {r['n']} raw reads, median {r['median']} bp, "
          f"N50 {r['n50']} bp, max {r['max']} bp")


if __name__ == "__main__":
    main()
