#!/usr/bin/env python3
"""Decide which MPXV clade a barcode's reads look like, and compare with --clade.

This is advisory. params.clade stays authoritative, so consensus coordinates
never depend on read sampling; this only objects when the reads disagree with
what was declared, which would otherwise surface only after the whole run.

Reads are mapped competitively: both references live in one minimap2 index, so
each read is assigned to whichever it matches better. Mapping against each
reference in turn would not discriminate -- clade I and clade II are ~97%
identical, so almost every read maps to both.
"""
import argparse
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--counts", required=True, help="TSV: reference name, primary alignments")
    ap.add_argument("--reads-checked", type=int, required=True)
    ap.add_argument("--name-clade-i", required=True, help="clade I reference sequence name")
    ap.add_argument("--name-clade-ii", required=True, help="clade II reference sequence name")
    ap.add_argument("--declared", required=True, choices=["I", "II", "auto"])
    ap.add_argument("--sample", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument(
        "--clade-out", required=True,
        help="file to write '<clade>\\t<confident>' to, for the pipeline to read back",
    )
    ap.add_argument(
        "--default-clade", default="II", choices=["I", "II"],
        help="clade to assume when no reads are assigned at all (default: %(default)s)",
    )
    ap.add_argument(
        "--min-ratio", type=float, default=2.0,
        help="how many times more reads the winner needs before the call is "
             "trusted; below this the verdict is 'ambiguous' (default: %(default)s)",
    )
    ap.add_argument(
        "--min-mapped", type=int, default=100,
        help="fewest assigned reads needed to call a clade at all (default: %(default)s)",
    )
    args = ap.parse_args()

    counts = {}
    with open(args.counts) as handle:
        for line in handle:
            parts = line.split()
            if len(parts) == 2:
                counts[parts[0]] = int(parts[1])

    n_i = counts.get(args.name_clade_i, 0)
    n_ii = counts.get(args.name_clade_ii, 0)
    mapped = n_i + n_ii

    if mapped < args.min_mapped:
        called, note = "undetermined", f"only {mapped} reads assigned to either reference"
    else:
        hi, lo = max(n_i, n_ii), min(n_i, n_ii)
        ratio = hi / lo if lo else float("inf")
        if ratio < args.min_ratio:
            called = "ambiguous"
            note = f"margin too small ({ratio:.2f}x, needs {args.min_ratio}x); possible mixed or contaminated sample"
        else:
            called = "I" if n_i > n_ii else "II"
            note = f"{ratio:.1f}x more reads match clade {called}"

    # The clade used for the reference and primer scheme is the LEADING one,
    # even when the margin is too small to trust: a sample still needs some
    # reference to be built against, and the leading clade is a better guess
    # than a fixed default. Confidence is tracked separately, because only a
    # confident call should be placed in a clade's phylogenetic tree -- a
    # sample that is not clearly either clade (a different orthopoxvirus, say)
    # has no meaningful neighbour in either.
    if called in ("I", "II"):
        effective, confident = called, "yes"
    elif n_i == n_ii == 0:
        effective, confident = args.default_clade, "no"
    else:
        effective, confident = ("I" if n_i >= n_ii else "II"), "no"

    with open(args.clade_out, "w") as fh:
        fh.write(f"{effective}\t{confident}\n")

    # In auto mode nothing was declared, so there is nothing to disagree with:
    # the call itself is the decision, and low confidence is reported as such.
    agrees = True if args.declared == "auto" else (called == args.declared)
    pct = lambda n: 100.0 * n / mapped if mapped else 0.0

    with open(args.output, "w") as fh:
        fh.write(
            "sample\tdeclared_clade\treads_clade\teffective_clade\tconfident\t"
            "reads_checked\tassigned_clade_I\t"
            "assigned_clade_II\tpct_clade_I\tpct_clade_II\tagrees\tnote\n"
        )
        fh.write(
            f"{args.sample}\t{args.declared}\t{called}\t{effective}\t{confident}\t"
            f"{args.reads_checked}\t{n_i}\t{n_ii}\t"
            f"{pct(n_i):.2f}\t{pct(n_ii):.2f}\t{'yes' if agrees else 'NO'}\t{note}\n"
        )

    # Also say it here, so it lands in the task log next to the mapping itself.
    print(
        f"{args.sample}: declared clade {args.declared}, reads look like {called} "
        f"(clade I {n_i}, clade II {n_ii}; {note})",
        file=sys.stderr,
    )
    if args.declared == "auto":
        print(
            f"{args.sample}: using clade {effective} assets"
            + ("" if confident == "yes" else
               " (LOW CONFIDENCE -- consensus is built, but the sample is not "
               "placed in either clade's tree)"),
            file=sys.stderr,
        )
    elif not agrees:
        print(
            f"WARNING: {args.sample} was run as clade {args.declared} but its reads "
            f"look like {called}. The reference, primer scheme and tree are all chosen "
            f"from --clade, so this sample's consensus and placement may be wrong.",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
