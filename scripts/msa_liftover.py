#!/usr/bin/env python3
"""Lift BED intervals between two references using a pairwise MSA.

Builds an explicit column map from the MSA and translates each interval's
start/end from source to target coordinates. Positions that fall in a target
gap (i.e. deleted in the target genome) are reported, never silently emitted.

Usage:
  msa_liftover.py --msa MSA --from-id ID --to-id ID --bed BED [--to-chrom NAME]
                  [--keep-cols N] [--report FILE]

Coordinates are 0-based half-open, as in BED.
"""
import argparse
import sys


def load_msa(path):
    recs, cur = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            cur = line[1:].split()[0]
            recs[cur] = []
        elif cur is not None:
            recs[cur].append(line)
    return {k: "".join(v).upper() for k, v in recs.items()}


def build_maps(src_aln, tgt_aln):
    """Return (src_pos -> col) and (col -> tgt_pos) maps.

    tgt_pos is the ungapped index of the target base in that column, or None
    when the target has a gap there.
    """
    if len(src_aln) != len(tgt_aln):
        sys.exit("ERROR: MSA rows differ in length; not an alignment")
    src_to_col = []
    col_to_tgt = []
    s = t = 0
    for i in range(len(src_aln)):
        sc, tc = src_aln[i], tgt_aln[i]
        if tc != "-":
            col_to_tgt.append(t)
            t += 1
        else:
            col_to_tgt.append(None)
        if sc != "-":
            src_to_col.append(i)
            s += 1
    return src_to_col, col_to_tgt


def lift_pos(pos, src_to_col, col_to_tgt):
    """Lift a single 0-based source position. Returns (tgt_pos, status)."""
    if pos < 0 or pos >= len(src_to_col):
        return None, "out_of_range"
    col = src_to_col[pos]
    tgt = col_to_tgt[col]
    if tgt is not None:
        return tgt, "exact"
    # Target has a gap at this column: walk outward to the nearest target base
    left = col - 1
    while left >= 0 and col_to_tgt[left] is None:
        left -= 1
    right = col + 1
    while right < len(col_to_tgt) and col_to_tgt[right] is None:
        right += 1
    lv = col_to_tgt[left] if left >= 0 else None
    rv = col_to_tgt[right] if right < len(col_to_tgt) else None
    if lv is None and rv is None:
        return None, "no_anchor"
    if lv is None:
        return rv, "gap_snapped_right"
    if rv is None:
        return lv + 1, "gap_snapped_left"
    # Prefer the closer anchor; ties go left (keeps intervals from growing)
    if (col - left) <= (right - col):
        return lv + 1, "gap_snapped_left"
    return rv, "gap_snapped_right"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--msa", required=True)
    ap.add_argument("--from-id", required=True)
    ap.add_argument("--to-id", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--to-chrom", help="chrom name to write (default: --to-id)")
    ap.add_argument("--keep-cols", type=int, default=0,
                    help="number of columns to keep after column 6 (0 = drop extras)")
    ap.add_argument("--report", help="write a per-interval status report here")
    args = ap.parse_args()

    msa = load_msa(args.msa)
    for i in (args.from_id, args.to_id):
        if i not in msa:
            sys.exit(f"ERROR: '{i}' not in MSA (have: {', '.join(msa)})")

    src_to_col, col_to_tgt = build_maps(msa[args.from_id], msa[args.to_id])
    to_chrom = args.to_chrom or args.to_id

    out_rows, report, stats = [], [], {}
    header = []
    for line in open(args.bed):
        if line.startswith("#") or not line.strip():
            header.append(line.rstrip("\n"))
            continue
        f = line.rstrip("\n").split("\t")
        # Tolerate a header row with non-numeric start
        if not f[1].lstrip("-").isdigit():
            header.append(line.rstrip("\n"))
            continue
        start, end = int(f[1]), int(f[2])
        name = f[3] if len(f) > 3 else f"{f[0]}:{start}-{end}"

        # Refuse intervals that are wholly deleted in the target: snapping them
        # would silently emit a 1 bp interval at the deletion breakpoint.
        c0, c1 = src_to_col[start], src_to_col[end - 1]
        target_bases = sum(1 for c in range(c0, c1 + 1) if col_to_tgt[c] is not None)
        if target_bases == 0:
            status = "FAILED(deleted_in_target)"
            stats[status] = stats.get(status, 0) + 1
            report.append(f"{name}\t{start}\t{end}\t-\t-\t{status}")
            continue

        # end is exclusive: lift the last included base, then add 1 back
        ns, ss = lift_pos(start, src_to_col, col_to_tgt)
        ne, se = lift_pos(end - 1, src_to_col, col_to_tgt)
        if ns is None or ne is None:
            status = f"FAILED({ss}/{se})"
            stats[status] = stats.get(status, 0) + 1
            report.append(f"{name}\t{start}\t{end}\t-\t-\t{status}")
            continue
        ne += 1
        if ne <= ns:
            status = "FAILED(collapsed)"
            stats[status] = stats.get(status, 0) + 1
            report.append(f"{name}\t{start}\t{end}\t{ns}\t{ne}\t{status}")
            continue

        status = ss if ss == se else f"{ss}+{se}"
        stats[status] = stats.get(status, 0) + 1
        row = [to_chrom, str(ns), str(ne)] + f[3:6]
        if args.keep_cols:
            row += f[6:6 + args.keep_cols]
        out_rows.append("\t".join(row))
        report.append(f"{name}\t{start}\t{end}\t{ns}\t{ne}\t{status}\t"
                      f"len {end - start}->{ne - ns}")

    for h in header:
        print(h)
    for r in out_rows:
        print(r)

    summary = [f"lifted {len(out_rows)} intervals from {args.from_id} to {args.to_id}"]
    for k in sorted(stats):
        summary.append(f"  {k}: {stats[k]}")
    sys.stderr.write("\n".join(summary) + "\n")
    if args.report:
        with open(args.report, "w") as fh:
            fh.write("name\tsrc_start\tsrc_end\ttgt_start\ttgt_end\tstatus\tnote\n")
            fh.write("\n".join(report) + "\n")


if __name__ == "__main__":
    main()
