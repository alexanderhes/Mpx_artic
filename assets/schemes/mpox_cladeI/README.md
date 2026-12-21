# Clade I assets (Welkers scheme, NC_003310.1 coordinates)

These files are **derived**, not hand-edited. Regenerate with:

```bash
bash scripts/derive_cladeI_assets.sh
```

The script is deterministic: re-running it reproduces every file here byte-for-byte.

## Files

| File | What it is | Used as |
|---|---|---|
| `NC_003310.1_masked.fasta` | NC_003310.1 with the 3′ ITR hard-masked | `params.ref_file` (ARTIC) |
| `mask.bed` | the masked ITR interval | documents the masking above |
| `welkers_primers_v4_2.bed` | Welkers v4.2 primers in NC_003310.1 coordinates | `params.bed_file` (ARTIC) |
| `../../UShER/NC_003310.1.fasta` | unmasked NC_003310.1 | `params.usher_ref` |
| `../../UShER/mask_cladeI.bed` | clade I query-VCF mask | `params.usher_mask` |

## Why NC_003310.1

Not a free choice. The UCSC clade I UShER tree
(`hubs/GCF/000/857/045/GCF_000857045.1/UShER_MPXV_cladeI/`) is built in
NC_003310.1 coordinates — its VCF carries `#CHROM = NC_003310.1` — and the VCF the
pipeline feeds to `usher` must share the tree's coordinate system, or placement
is nonsense and `bedtools intersect` silently matches nothing. Using the same
reference for the ARTIC step keeps one coordinate system, one primer BED and one
mask to maintain.

It is also the closest of the curated clade I options to clade Ib. Against
`PP601219.1` (a clade Ib genome), minimap2 `asm20` gives:

| Reference | Differences (NM) | Identity |
|---|---|---|
| NC_003310.1 (clade Ia) | 1,624 | 99.18% |
| KJ642613.1 (clade Ia) | 1,836 | 99.07% |
| NC_063383.1 (clade IIb) | 5,621 | 97.17% |

## How each file was derived

**Primer BED** — lifted from `../mpox/welkers_primers_v4_2.bed` through a MAFFT
alignment of NC_063383 and NC_003310.1 (`scripts/msa_liftover.py`). Cross-checked
against `primalbedtools remap`: the two agree on 171/173 rows. The two
disagreements (`monkeypox-2500_3_RIGHT`, `monkeypox-2500_76_LEFT`) are indel
sites where `primalbedtools` mis-anchors one end; the lift here follows the
alignment (−6 bp deletion and +1 bp insertion respectively).

**ITR mask** — the boundary is measured, not assumed: the first position where
the 5′ prefix stops matching the reverse complement of the 3′ suffix. On
NC_063383 that method returns 6,422, which is exactly the region masked in the
existing `../mpox/NC_063383_masked.fasta`, so it reproduces the clade II asset.
On NC_003310.1 the ITR is **6,378 bp**, giving the masked interval
`190480–196858`.

**UShER mask** — the 24 intervals come from Nextstrain's clade I mask
(`nextstrain/mpox` `phylogenetic/defaults/clade-i/mask.bed`), which is published
in KJ642613.1 coordinates with the chrom named `chr`. They are lifted to
NC_003310.1 through a MAFFT alignment of those two genomes. Spot checks confirm
the intervals still land on the features their comments describe (homopolymer →
homopolymer, tandem repeat → identical sequence).

## Caveats

**Amplicons 59, 70 and 71 are gone (176 → 170 rows, 85 amplicons).**
`monkeypox-2500_59_RIGHT`, `monkeypox-2500_70_RIGHT` and
`monkeypox-2500_71_LEFT` fall inside regions deleted in clade I, so they have no
clade I coordinates at all — both this liftover and `primalbedtools`
independently refuse them. Their partner primers are dropped with them: ARTIC's
`align_trim` builds amplicons via
`primalbedtools.amplicons.create_amplicons()` (`align_trim/main.py:856`), which
raises `Failed to create amplicon ... as no reverse primers found` on a
one-ended amplicon, so leaving the partners in crashes `artic minion`. These
three amplicons cannot amplify in clade I regardless. Verified: the shipped BED
loads through `Scheme.from_file` and `create_amplicons` (85 amplicons), and
`primalbedtools validate` exits 0.

**Amplicon 9 is 4,467 bp in clade I**, not ~2,500 bp. Clade I carries an
insertion relative to clade IIb at about clade II position 18,901 — 1,953 bp in
clade Ia (NC_003310.1) and 818 bp in clade Ib (PP601219.1). The product size
changes accordingly.

**Clade Ib differs from this clade Ia reference at that locus by ~1.1 kb.** The
insertion is 1,953 bp in NC_003310.1 but 818 bp in clade Ib genomes, so a clade
Ib consensus will legitimately show a large deletion there relative to this
reference. The two large deletions (453 bp at clade II ~133,492 and 2,264 bp at
~156,369) are identical in clade Ia and Ib.

**Column 7 of the source BED was mispaired, and is corrected here.** In
`../mpox/welkers_primers_v4_2.bed` the oligo sequences are paired to the wrong
rows: each oligo sits at some *other* row's coordinates. Every one of the 173
oligos with a unique match in NC_063383 was traced to its true position and
re-paired before lifting. ARTIC trims on coordinates and ignores this column, so
the clade II pipeline was never affected.

**The start coordinates carry a 1 bp offset, preserved here deliberately.**
After re-pairing, all 173 oligos sit at exactly `(start − 1, end)` — unanimously
— so each primer interval in the source BED is 1 bp short at its 5′ end. That
offset is carried through unchanged so trimming behaves identically to the clade
II scheme. Correcting it is a separate decision that should be made for both
clades at once.
