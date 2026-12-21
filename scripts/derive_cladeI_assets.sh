#!/usr/bin/env bash
# =============================================================================
# Regenerate the clade I assets used by the pipeline.
#
# Everything under assets/schemes/mpox_cladeI/ and the clade I files in
# assets/UShER/ are derived, not hand-edited. This script reproduces them from
# public sources so the provenance is auditable.
#
# Requires: docker, curl, python3 (numpy not needed).
# Run from the repository root:  bash scripts/derive_cladeI_assets.sh
#
# Reference choice: NC_003310.1 (Zaire-96-I-16). This is NOT a free choice --
# the UCSC clade I UShER tree is built in NC_003310.1 coordinates (its VCF has
# #CHROM = NC_003310.1), and the VCF we feed to `usher` must share the tree's
# coordinate system. Using the same reference for the ARTIC step keeps one
# coordinate system, one primer BED and one mask to maintain.
# =============================================================================
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK="${1:-$(mktemp -d)}"
MAFFT="quay.io/biocontainers/mafft:7.525--h031d066_1"
ARTIC="quay.io/biocontainers/artic:1.8.5--pyhdfd78af_0"

echo "Work directory: $WORK"
mkdir -p "$WORK"
cd "$WORK"

# -----------------------------------------------------------------------------
# 1. Source sequences
#    NC_003310.1  clade Ia, Zaire-96-I-16  -- coordinate system of the UShER clade I tree
#    KJ642613.1   clade Ia, Congo_8        -- coordinate system of the Nextstrain clade I mask
#    NC_063383    clade IIb                -- coordinate system of the existing Welkers BED
# -----------------------------------------------------------------------------
fetch() {  # fetch <accession> <output> <header-name>
    curl -sS --fail -m 120 -o "$2.raw" \
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$1&rettype=fasta&retmode=text"
    python3 -I - "$2.raw" "$2" "$3" <<'PY'
import sys
src, dst, name = sys.argv[1:4]
seq = "".join(l.strip() for l in open(src) if not l.startswith(">"))
with open(dst, "w") as fh:
    fh.write(">" + name + "\n")
    for i in range(0, len(seq), 70):
        fh.write(seq[i:i + 70] + "\n")
print(f"{dst}: {name} len={len(seq)}")
PY
}

fetch NC_003310.1 cladeI.fa   NC_003310.1
fetch KJ642613.1  KJ642613.fa KJ642613.1
# The clade II reference the current Welkers BED is written against. Taken from
# the repo so the BED and the sequence are guaranteed to be the same copy.
python3 -I - "$REPO/assets/schemes/mpox/NC_063383.fasta" cladeII.fa NC_063383 <<'PY'
import sys
src, dst, name = sys.argv[1:4]
seq = "".join(l.strip() for l in open(src) if not l.startswith(">"))
with open(dst, "w") as fh:
    fh.write(">" + name + "\n")
    for i in range(0, len(seq), 70):
        fh.write(seq[i:i + 70] + "\n")
PY

# The Nextstrain clade I mask, in KJ642613.1 coordinates (chrom literally "chr")
curl -sS --fail -m 60 -o ns_cladeI_mask.bed \
    "https://raw.githubusercontent.com/nextstrain/mpox/master/phylogenetic/defaults/clade-i/mask.bed"

# -----------------------------------------------------------------------------
# 2. Pairwise alignments used for the two liftovers
# -----------------------------------------------------------------------------
cat cladeII.fa cladeI.fa   > pair_II_I.fa
cat KJ642613.fa cladeI.fa  > pair_KJ_I.fa
docker run --rm -v "$PWD":/d -w /d "$MAFFT" \
    mafft --auto --thread 8 --preservecase pair_II_I.fa  > msa_II_I.fa  2>/dev/null
docker run --rm -v "$PWD":/d -w /d "$MAFFT" \
    mafft --auto --thread 8 --preservecase pair_KJ_I.fa  > msa_KJ_I.fa  2>/dev/null

# -----------------------------------------------------------------------------
# 3. Primer BED: NC_063383 -> NC_003310.1
#
#    Three primers (monkeypox-2500_59_RIGHT, _70_RIGHT, _71_LEFT) fall inside
#    regions deleted in clade I and cannot be lifted. Their partner primers are
#    dropped with them, because align_trim calls
#    primalbedtools.amplicons.create_amplicons(), which raises
#    "Failed to create amplicon ... as no reverse primers found" on a one-ended
#    amplicon. Amplicons 59, 70 and 71 go entirely: 176 -> 170 rows, 85 amplicons.
#    They cannot amplify in clade I regardless.
#
#    Column 7 (oligo sequence) in the source BED is paired to the wrong rows.
#    Each oligo's true position is recovered by exact search in NC_063383 and
#    re-paired here. Coordinates are lifted unchanged, so trimming behaviour
#    matches the clade II scheme (see README for the start off-by-one).
# -----------------------------------------------------------------------------
python3 -I "$REPO/scripts/msa_liftover.py" \
    --msa msa_II_I.fa --from-id NC_063383 --to-id NC_003310.1 \
    --bed "$REPO/assets/schemes/mpox/welkers_primers_v4_2.bed" \
    --report lift_primers_report.tsv > cladeI_primers.lifted.bed

python3 -I - cladeII.fa "$REPO/assets/schemes/mpox/welkers_primers_v4_2.bed" \
    cladeI_primers.lifted.bed cladeI_primers.bed <<'PY'
import sys
COMP = str.maketrans("ACGTNRYKMBDHVWS", "TGCANYRMKVHDBWS")
rc = lambda s: s.translate(COMP)[::-1]
ref_path, src_path, lifted_path, out_path = sys.argv[1:5]
ref = "".join(l.strip() for l in open(ref_path) if not l.startswith(">")).upper()
src = [l.rstrip("\n").split("\t") for l in open(src_path) if l.strip()]

# Re-pair oligos to the row whose coordinates they actually sit at.
rowstart = {int(f[1]): k for k, f in enumerate(src)}
assigned, leftover = {}, []
for f in src:
    o = f[6].strip().upper()
    placed = False
    for strand in ("+", "-"):
        t = rc(o) if strand == "-" else o
        if ref.count(t) != 1:
            continue
        i = ref.find(t)
        for d in (0, -1, 1, 2, -2):
            k = rowstart.get(i + d)
            if k is not None and k not in assigned:
                assigned[k] = o
                placed = True
                break
        if placed:
            break
    if not placed:
        leftover.append(o)
for k, o in zip([k for k in range(len(src)) if k not in assigned], leftover):
    assigned[k] = o

lifted = {}
for l in open(lifted_path):
    if l.strip() and not l.startswith("#"):
        f = l.rstrip("\n").split("\t")
        lifted[f[3]] = f

# An amplicon needs both ends: align_trim's create_amplicons() raises on a
# one-ended amplicon, so drop the whole amplicon when either end was deleted.
import re
def amp_of(name):
    m = re.search(r"_(\d+)_(LEFT|RIGHT)", name)
    return int(m.group(1))

present, missing = set(), set()
for f in src:
    (present if f[3] in lifted else missing).add(amp_of(f[3]))
dropped_amps = sorted(missing)

with open(out_path, "w") as fh:
    n = 0
    for k, f in enumerate(src):
        g = lifted.get(f[3])
        if g is None or amp_of(f[3]) in missing:
            continue
        fh.write("\t".join(g[:6] + [assigned[k]]) + "\n")
        n += 1
print(f"{out_path}: {n} primers, {len(src) - n} dropped "
      f"(amplicons {dropped_amps} removed entirely: one end deleted in clade I)")
PY

# -----------------------------------------------------------------------------
# 4. ITR-masked ARTIC reference + scheme mask.bed
#
#    The 3' terminal inverted repeat is hard-masked so ITR reads map uniquely to
#    the 5' copy -- the same treatment as NC_063383_masked.fasta. The boundary is
#    measured, not assumed: it is the first position where the 5' prefix stops
#    matching the reverse complement of the 3' suffix. On NC_063383 that method
#    returns 6422, exactly the region masked in the existing clade II asset.
# -----------------------------------------------------------------------------
python3 -I - cladeI.fa NC_003310.1_masked.fasta mask.bed <<'PY'
import sys
COMP = str.maketrans("ACGTN", "TGCAN")
src, fa_out, bed_out = sys.argv[1:4]
seq = "".join(l.strip() for l in open(src) if not l.startswith(">")).upper()
rcs = seq.translate(COMP)[::-1]
itr = next(i for i in range(len(seq)) if seq[i] != rcs[i])
start, n = len(seq) - itr, len(seq)
masked = seq[:start] + "N" * itr
assert len(masked) == n and masked.count("N") == itr
with open(fa_out, "w") as fh:
    fh.write(">NC_003310.1\n")
    for i in range(0, n, 70):
        fh.write(masked[i:i + 70] + "\n")
open(bed_out, "w").write(f"NC_003310.1\t{start}\t{n}\n")
print(f"{fa_out}: ITR {itr} bp masked, interval {start}-{n}")
PY

# -----------------------------------------------------------------------------
# 5. UShER query mask: KJ642613.1 -> NC_003310.1
#    Terminal intervals are added for parity with mask_cladeII.bed; the upstream
#    Nextstrain clade I mask has none.
# -----------------------------------------------------------------------------
python3 -I "$REPO/scripts/msa_liftover.py" \
    --msa msa_KJ_I.fa --from-id KJ642613.1 --to-id NC_003310.1 \
    --bed ns_cladeI_mask.bed --keep-cols 2 \
    --report lift_mask_report.tsv > cladeI_mask.lifted.bed

python3 -I - cladeI.fa cladeI_mask.lifted.bed mask_cladeI.bed <<'PY'
import sys
COMP = str.maketrans("ACGTN", "TGCAN")
ref_path, lifted_path, out_path = sys.argv[1:4]
seq = "".join(l.strip() for l in open(ref_path) if not l.startswith(">")).upper()
rcs = seq.translate(COMP)[::-1]
itr = next(i for i in range(len(seq)) if seq[i] != rcs[i])
start, n = len(seq) - itr, len(seq)
lines = [l.rstrip("\n") for l in open(lifted_path) if l.strip()]
header, body = lines[0], lines[1:]
rows = ["NC_003310.1\t0\t1500\t\tmask from beginning (added for parity with mask_cladeII.bed)"]
rows += body
rows.append(f"NC_003310.1\t{start}\t{n}\t\tmask from end ({itr}) - terminal inverted "
            f"repeat (added for parity with mask_cladeII.bed)")
rows.sort(key=lambda r: int(r.split("\t")[1]))
open(out_path, "w").write(header + "\n" + "\n".join(rows) + "\n")
print(f"{out_path}: {len(rows)} intervals")
PY

# -----------------------------------------------------------------------------
# 6. Index and install
# -----------------------------------------------------------------------------
cp cladeI.fa NC_003310.1.fasta
docker run --rm -v "$PWD":/d -w /d "$ARTIC" bash -c \
    'samtools faidx NC_003310.1_masked.fasta && samtools faidx NC_003310.1.fasta'

install -D -m644 NC_003310.1_masked.fasta     "$REPO/assets/schemes/mpox_cladeI/NC_003310.1_masked.fasta"
install -D -m644 NC_003310.1_masked.fasta.fai "$REPO/assets/schemes/mpox_cladeI/NC_003310.1_masked.fasta.fai"
install -D -m644 mask.bed                     "$REPO/assets/schemes/mpox_cladeI/mask.bed"
install -D -m644 cladeI_primers.bed           "$REPO/assets/schemes/mpox_cladeI/welkers_primers_v4_2.bed"
install -D -m644 NC_003310.1.fasta            "$REPO/assets/UShER/NC_003310.1.fasta"
install -D -m644 NC_003310.1.fasta.fai        "$REPO/assets/UShER/NC_003310.1.fasta.fai"
install -D -m644 mask_cladeI.bed              "$REPO/assets/UShER/mask_cladeI.bed"

echo
echo "Installed clade I assets. Liftover reports kept in $WORK:"
echo "  lift_primers_report.tsv  lift_mask_report.tsv"
