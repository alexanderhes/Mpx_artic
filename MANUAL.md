# MPXV ARTIC Pipeline — Manual

## Overview

This pipeline performs whole-genome analysis of Monkeypox virus (MPXV) sequencing data generated on Oxford Nanopore devices using the Welkers et al. tiling amplicon scheme. It produces consensus genomes, quality metrics, clade/lineage assignments and phylogenetic placement into the UCSC MPXV tree for each sample's clade.

### Clade-dependent assets

Clade I and clade II differ by roughly 5,600 bases and cannot share a coordinate system. The pipeline therefore keeps a complete set of assets per clade and selects between them:

| | clade I | clade II |
|---|---|---|
| Consensus reference | `assets/schemes/mpox_cladeI/NC_003310.1_masked.fasta` | `assets/schemes/mpox/NC_063383_masked.fasta` |
| Primer scheme (Welkers v4.2) | `assets/schemes/mpox_cladeI/welkers_primers_v4_2.bed` | `assets/schemes/mpox/welkers_primers_v4_2.bed` |
| UShER reference | `assets/UShER/NC_003310.1.fasta` | `assets/UShER/NC_063383.fasta` |
| UShER mask | `assets/UShER/mask_cladeI.bed` | `assets/UShER/mask_cladeII.bed` |
| UShER tree | `UShER_MPXV_cladeI` hub, `mpxv.cladeI.latest` | `UShER_hMPXV` hub, `mpxv.latest` |

The clade I primer BED, masked reference and mask BED are derived from the clade II ones; see `assets/schemes/mpox_cladeI/README.md` for the method, the amplicons that had to be dropped, and the caveats.

`NC_003310.1` is not a free choice: the UCSC clade I tree is built in those coordinates, and the VCF handed to `usher` must share the tree's coordinate system. It is a clade **Ia** genome (Zaire-96-I-16) — no mainstream clade Ib mapping reference exists, and squirrel, Nextstrain and the UCSC tree all analyse clade Ib against clade Ia coordinates. A clade Ib consensus therefore carries a genuine ~1.1 kb deletion at the amplicon 9 locus, which is what clade Ib data looks like everywhere.

---

## Pipeline steps

### Step 1 — Read filtering (`GUPPYPLEX`)
Raw ONT reads from each barcode directory are length-filtered using `artic guppyplex`. The bounds follow `params.prep`:

| `--prep` | Library kit | `--min-length` | `--max-length` |
|---|---|---|---|
| `native` (default) | ligation/native barcoding, SQK-NBD | 300 | none |
| `rapid` | rapid/transposase barcoding, SQK-RBK | 100 | none |

Native barcoding leaves the amplicons intact, so reads run up to the full ~2,500 bp product and a 300 bp floor removes fragments without discarding real data. Rapid barcoding fragments the amplicons during transposition, so its reads are much shorter than the product and the floor has to stay low.

There is no upper bound in either case. `align_trim` discards any read whose two ends match primers from different amplicons unless `--allow-mismatched-primers` is set, so concatemers are removed on primer identity rather than on length — and clade I needs the headroom, because the insertion inside amplicon 9 makes its product ~3.3 kb in clade Ib and ~4.5 kb in clade Ia.

**Input:** Per-sample raw FASTQ directories (from samplesheet)  
**Output:** One filtered FASTQ file per sample (`{barcode}_{sample_id}_filtered.fastq`)

---

### Step 2 — Clade determination (`CLADE_CHECK`)
A subsample of each barcode's filtered reads (`params.clade_check_reads`, default 2,000) is mapped with `minimap2 -ax map-ont` against **both** clade references placed in a single index. Each read is therefore assigned to whichever reference it fits better, rather than being scored against each in isolation — at ~97% identity between the clades, separate mappings do not discriminate.

The verdict follows the read counts:

- One clade with at least `--min-mapped` reads and at least `--min-ratio` (2.0×) more than the other: that clade, marked confident.
- Both present but within 2.0×: the leading clade, marked **not** confident, noted as possibly mixed or contaminated. A non-mpox orthopoxvirus looks like this.
- No reads assigned to either reference: `params.clade_default`, marked not confident.

Under `params.clade = 'auto'` (the default) this **decides** the clade each sample is analysed with, so a run may mix clades freely. Under a forced `--clade I` or `--clade II` it is advisory only: the forced clade still drives every asset, and a disagreement is logged as a `CLADE MISMATCH` warning. A non-confident call under `auto` is logged as `LOW CONFIDENCE CLADE`; the sample is still built and placed, so the operator can judge from the result.

This runs concurrently with consensus building and costs no wall time.

**Input:** Filtered FASTQ, both clade references  
**Output:** `{barcode}_{sample_id}_clade_check.tsv` — one row per sample with the clade call, read counts and percentages per reference, whether the call is confident, and a human-readable note

---

### Step 3 — Consensus genome assembly (`ARTIC_MINION`)
Filtered reads are assembled into consensus genomes using `artic minion`, **once per clade** — the process is invoked separately for the clade I and clade II samples, each with its own primer BED and reference. The tool performs:
- Read mapping to that sample's clade reference
- Amplicon normalisation (`--normalise`, default 100 reads per amplicon per pool) and primer trimming
- Variant calling with Clair3 using the selected model
- Consensus FASTA generation, with positions below `--min-depth` (default 20) masked as N

The consensus header records the reference it was built against, e.g. `>barcode01_SAMPLE001 NC_003310.1_artic-network/fieldbioinformatics_1.12.1`, so a genome is self-identifying.

**Clair3 model selection.** With `params.artic_model = null` (the default) the model is read from the basecalling model recorded in the read headers by `bin/choose_clair3_model.py`, and written to `{barcode}_{sample_id}.clair3_model.txt`. ARTIC does this itself when `--model` is omitted, but its own chooser only reads `basecall_model_version_id=` tags; dorado and MinKNOW write the model into a SAM-style `RG:Z:<runid>_<model>_<barcode>` tag, and ARTIC's chooser exits without picking anything on those reads. The script reads both spellings. If the exact model version is not installed in `assets/artic_models/`, it falls back to the closest **older** version with a warning rather than failing mid-run. Setting `params.artic_model` to a model name pins it instead.

**Input:** Filtered FASTQ, clade primer BED, clade reference FASTA, model directory  
**Output:** Per-sample consensus FASTA, primer-trimmed BAM, raw (un-normalised) BAM, per-base coverage TSVs, amplicon depths, and all other artic minion files

---

### Step 4 — Read and mapping statistics (`READ_STATS`, `DEPTH_STATS`)
Two parallel statistics modules run on each sample:

- **READ_STATS**: Counts raw reads, filtered reads, and reads mapped to the reference from the primer-trimmed BAM. It also measures the raw read-length distribution in the same pass (`bin/read_length_stats.py`): minimum, median, mean, N50 and maximum, plus total bases. Lengths accumulate as a count-per-length table, so memory does not grow with read count.
- **DEPTH_STATS**: Calculates average depth and mapping statistics from the un-normalised BAM, reflecting true sequencing depth before amplicon normalisation

**Input:** Raw FASTQ, filtered FASTQ, BAM files  
**Output:** Per-sample TSV statistics files

---

### Step 5 — Per-sample plots (`PLOT_READ_LENGTHS`, `PLOT_COVERAGE`)
Two PNGs per sample, both rendered with R/ggplot2.

- **Read-length distribution** — the raw read-length histogram, with median and N50 marked. A native-barcoding run shows a peak at the amplicon size (~2,500 bp), often with a smaller bump at ~5,100 bp from concatemers; a fragmented library instead decays from zero. The x-axis is truncated at the 99.5th percentile so a few long chimeras do not flatten the plot, with a caption stating how many reads lie beyond. No reads are dropped — the clipping is in the view only.
- **Per-base coverage** — depth across the genome on a log scale, read from artic's own `pre-normalisation.coverage.tsv`, so it answers "did this sample sequence well" rather than "what did Clair3 see". The `--min-depth` threshold is drawn as a reference line, and regions masked in the consensus appear as grey bands. Each plotted window shows its **minimum** depth, not its mean, so a narrow dropout inside an otherwise deep window is still visible.

**Input:** Raw read-length table; per-base coverage TSV and coverage mask  
**Output:** `read_lengths/{barcode}_{sample_id}_read_lengths.png`, `coverage/{barcode}_{sample_id}_coverage.png`

---

### Step 6 — Combine consensus sequences (`COMBINE_FASTA`)
Per-sample consensus FASTAs are concatenated in two ways:

- **One FASTA with every sample in the run**, for Nextclade, which types all clades from a single dataset.
- **One FASTA per clade**, for UShER, which cannot mix coordinate systems within a tree.

In a single-clade run the per-clade FASTA for the other clade is simply absent and nothing runs for it.

**Input:** All per-sample consensus FASTAs for the run, each carrying its clade  
**Output:** `{RunName}_combined_consensus.fasta`, `{RunName}_cladeI_consensus.fasta`, `{RunName}_cladeII_consensus.fasta`

---

### Step 7 — Clade and lineage assignment (`NEXTCLADE`)
The combined consensus FASTA — all clades together — is analysed with Nextclade. The dataset is downloaded fresh at run time with `nextclade dataset get --name MPXV` ("Mpox virus (All clades)"), which types clade Ia, Ib, IIa and IIb from one dataset. Nextclade assigns each sample to an MPXV clade and lineage, and calculates genome coverage.

Nextclade's clade call is independent of the competitive mapping in step 2 and is a useful cross-check on it, but it arrives only after the consensus has been built, which is why it cannot drive asset selection.

**Input:** Combined consensus FASTA  
**Output:** Nextclade results folder including a CSV with per-sample assignments

---

### Step 8 — Download the clade's MPXV tree (`USHER_DOWNLOAD`)
The latest masked phylogenetic tree and metadata for the clade are downloaded fresh from the UCSC UShER hub at the start of each run, ensuring samples are placed in the most up-to-date global context. In a mixed run this happens once per clade present.

**Source (clade II):** `https://hgdownload.gi.ucsc.edu/hubs/GCF/014/621/545/GCF_014621545.1/UShER_hMPXV/` → `mpxv.latest.masked.pb`, `mpxv.latest.metadata.tsv`  
**Source (clade I):** `https://hgdownload.gi.ucsc.edu/hubs/GCF/000/857/045/GCF_000857045.1/UShER_MPXV_cladeI/` → `mpxv.cladeI.latest.masked.pb`, `mpxv.cladeI.latest.metadata.tsv`

---

### Step 9 — Alignment to reference (`USHER_ALIGN`)
The clade's consensus FASTA is aligned to that clade's static UShER reference genome using `minimap2` with assembly-to-reference parameters

**Input:** Per-clade consensus FASTA, clade UShER reference FASTA  
**Output:** SAM alignment file

---

### Step 10 — Multiple sequence alignment (`USHER_MSA`)
The SAM alignment is converted to a padded multiple sequence alignment (MSA) FASTA using `gofasta sam toMultiAlign`. The reference sequence is prepended, which is required for VCF generation in the next step.

**Input:** SAM file, reference FASTA  
**Output:** `aligned.msa.fasta`

---

### Step 11 — VCF generation (`USHER_MAKE_VCF`)
A VCF file of variant positions is generated from the MSA using `faToVcf`.

**Input:** MSA FASTA  
**Output:** `raw.vcf`

---

### Step 12 — VCF masking (`USHER_MASK_VCF`)
Known problematic sites (recombination hotspots, homopolymers, etc.) are removed from the VCF using `bedtools intersect` with that clade's static mask file — `assets/UShER/mask_cladeII.bed` or `assets/UShER/mask_cladeI.bed`. This prevents artefactual placements in the phylogeny.

**Input:** Raw VCF, mask BED  
**Output:** `query.masked.vcf`

---

### Step 13 — Phylogenetic placement and tree export (`USHER_PLACE`)
Samples are placed into their clade's MPXV tree using UShER (Ultrafast Sample placement on Existing tRees):

1. **Global placement** (`usher`): Samples are placed using a global algorithm minimising parsimony score
2. **Tree optimisation** (`matOptimize -r 4`): The tree topology is further optimised with 4 rounds of stochastic nearest-neighbour interchange
3. **Tree export** (`matUtils extract`): Both global and optimised trees are exported in Newick and JSON formats
4. **Context reports**: Per-sample closest-relative reports are generated — one listing the 20 nearest global neighbours per local sample, one listing all neighbours within 10 SNPs

**Input:** Masked VCF, global `.pb` tree, global metadata TSV  
**Output:** See output files section below

---

### Step 14 — Closest-neighbour summary report (`USHER_REPORT`)
An R script calculates the phylogenetic distance from each local sample to all global samples in the optimised tree and produces a human-readable summary. For each local sample it reports:
- Number of equally close global neighbours (ties)
- Parsimony distance to the closest neighbour(s)
- Names of all closest neighbours
- Countries represented among closest neighbours
- Date range of closest neighbours

> **No distance ceiling.** The nearest neighbour is reported with its country and date range however far away it is. A genome that does not belong in the tree it was placed in — a non-mpox orthopoxvirus, say — still gets a confident-looking "closest relative" at hundreds or thousands of SNPs. Read `Phylo_Distance` before trusting the neighbour columns: genuine same-clade matches sit in the tens of SNPs or below.

**Input:** Per-clade consensus FASTA (for tip label extraction), samplesheet (for sample dates), optimised Newick tree, clade metadata TSV  
**Output:** `{RunName}_closest_neighbor_report.tsv`, under `usher/clade{I,II}/`

---

### Step 15 — Final summary report (`R_COMBINE_RESULTS`)
An R script merges all per-run data into a single result table. This is the final step before version collection, combining all molecular and phylogenetic data. In a mixed run the per-clade neighbour reports are merged into one table first, so the summary has one row per sample regardless of clade.

Data merged:
- Read, read-length and mapping statistics (from step 4)
- Nextclade clade/lineage assignments and genome coverage (from step 7)
- UShER closest-neighbour results: distance, number of tied neighbours, countries, and date range (from step 14)
- Sample metadata from the samplesheet

A sequence quality classification is assigned based on genome coverage and lineage assignment status:

| Coverage | Lineage | Quality text |
|---|---|---|
| >80% | Assigned | `High Quality. Lineage and phylogenetic placement high confidence.` |
| >80% | Unassigned/NA | `High Quality genome. Lineage unassigned. Phylogenetic placement high confidence.` |
| 50–80% | Assigned | `Medium Quality. Lineage and phylogenetic placement medium confidence.` |
| 50–80% | Unassigned/NA | `Medium Quality genome. Lineage unassigned. Phylogenetic placement medium confidence.` |
| <50% | Assigned | `Low Quality. Lineage and phylogenetic placement low confidence.` |
| <50% | Unassigned/NA | `Low Quality genome. Lineage unassigned. Phylogenetic placement low confidence.` |

**Input:** Combined read stats TSV, combined depth stats TSV, samplesheet, Nextclade CSV, closest-neighbour report TSV  
**Output:** `{RunName}_final_results.csv`

---

## Consensus mode

Consensus mode (`--fasta`, or `-m consensus` in the wrapper) takes finished genomes instead of raw reads. It skips steps 1–6 and 15 and runs:

1. **Input preparation (`PREPARE_CONSENSUS`)** — validates the inputs, orients each genome to the reference and builds the combined FASTA
2. **Nextclade** — as step 7
3. **UShER placement and closest-neighbour report** — as steps 8–14
4. **Final summary (`CONSENSUS_SUMMARY`)** — Nextclade and UShER results merged with the samplesheet

**The clade must be given explicitly** (`--clade I` or `--clade II`, `-c` in the wrapper). There are no reads to map competitively, so `clade = 'auto'` is rejected before the run starts rather than guessing. Every genome in the run is oriented to, and placed in, the clade you name; a mixed set of finished genomes has to be split into two runs.

### Input rules
- One FASTA file per sample. The file name without extension is the sample ID and must equal **PrøveID** in the samplesheet (`.fasta`, `.fa`, `.fna`, optionally gzipped).
- Original FASTA headers (e.g. SPAdes `NODE_1_length_...`) are ignored and replaced by the sample ID.
- Each file must contain exactly one sequence. Multi-contig assemblies must be scaffolded/merged first.
- Sample IDs must not contain whitespace or any of `: , ( ) ; ' [ ]`, since they become tip labels in the tree.
- The samplesheet needs **PrøveID**, **RunName** (one value for the whole run) and **SampleDate** (DD.MM.YYYY). **barcode** is not required.

The run stops before any analysis if a FASTA has no samplesheet row, a samplesheet row has no FASTA, an ID is duplicated, a file has more than one sequence, or a SampleDate is invalid. All problems are listed at once.

### Orientation
Assemblers may output the genome reverse-complemented relative to the reference. Each sequence is mapped to the clade's UShER reference with `minimap2 -x asm20`, and the aligned bases are summed per strand. Sequences mapping mainly to the minus strand are reverse-complemented. Summing by strand avoids being misled by the inverted terminal repeats, which align to both strands. A sequence that does not align to the reference stops the run.

### Outputs
Same folder layout as ARTIC mode, without `filtering/` and `minion/`:
- `combined/{RunName}_combined_consensus.fasta` — prepared genomes, header = sample ID
- `combined/{RunName}_samplesheet_consensus.csv` — samplesheet used downstream (with `tip_label`)
- `combined/{RunName}_input_check.tsv` — per sample: source file, original header, length, % N, whether it was reverse-complemented
- `nextclade_output/` and `usher/clade{I,II}/` — as in ARTIC mode
- `{RunName}_final_results.csv` — samplesheet columns plus `Clade`, `Lineage`, `Coverage`, `QC_Status` (Nextclade overall QC), `Phylo_Distance`, `N_Tied_Neighbors`, `Neighbor_Countries`, `Neighbor_Date_Range`, `Species` and `Sequence quality` (same classification as step 15). Read and depth statistics are not available in this mode.

---

## Output folder structure

All results are written to `params.output_dir/{RunName}/`:

```
{RunName}/
├── filtering/
│   └── {barcode}_{sample_id}_filtered.fastq       # Length-filtered reads per sample
│
├── minion/
│   ├── {barcode}_{sample_id}/                      # All artic minion output files per sample
│   │   ├── {barcode}_{sample_id}.consensus.fasta   # Consensus genome
│   │   ├── {barcode}_{sample_id}.primertrimmed.rg.sorted.bam  # Primer-trimmed BAM
│   │   ├── {barcode}_{sample_id}.sorted.bam        # Un-normalised BAM
│   │   ├── {barcode}_{sample_id}.clair3_model.txt  # Clair3 model actually used
│   │   ├── {barcode}_{sample_id}.amplicon_depths.tsv          # Mean depth per amplicon
│   │   ├── {barcode}_{sample_id}.pre-normalisation.coverage.tsv   # Per-base depth
│   │   └── ...                                     # Other artic minion intermediates
│   ├── read_stats/
│   │   ├── {barcode}_{sample_id}_read_stats.tsv    # Per-sample read/mapping counts
│   │   └── {RunName}_combined_read_stats.tsv       # All samples combined
│   └── depth_stats/
│       ├── {barcode}_{sample_id}_depth_stats.tsv   # Per-sample depth statistics
│       └── {RunName}_combined_depth_stats.tsv      # All samples combined
│
├── clade_check/
│   └── {barcode}_{sample_id}_clade_check.tsv       # Per-sample clade call and read counts
│
├── read_lengths/
│   └── {barcode}_{sample_id}_read_lengths.png      # Raw read-length distribution
│
├── coverage/
│   └── {barcode}_{sample_id}_coverage.png          # Per-base depth across the genome
│
├── combined/
│   ├── {RunName}_combined_consensus.fasta          # All consensus genomes (input to Nextclade)
│   ├── {RunName}_cladeI_consensus.fasta            # Clade I genomes only (input to the clade I tree)
│   └── {RunName}_cladeII_consensus.fasta           # Clade II genomes only
│
├── nextclade_output/
│   ├── {RunName}.csv                               # Per-sample clade, lineage, coverage
│   └── ...                                         # Full Nextclade output folder
│
├── {RunName}_final_results.csv                     # Master summary (see below)
├── {RunName}_versions.csv                          # Tool versions, parameters and asset checksums
│
└── usher/                                          # One subfolder per clade present in the run
    ├── cladeI/
    └── cladeII/
        ├── {RunName}_full_tree_global.nwk          # Newick: global placement tree
        ├── {RunName}_full_tree_global.json         # JSON: global tree with global metadata
        ├── {RunName}_full_tree_optimized.nwk       # Newick: optimised tree
        ├── {RunName}_full_tree_optimized.json      # JSON: optimised tree with global metadata
        ├── {RunName}_context_tree.nwk              # Newick: context subtree (20 neighbours)
        ├── {RunName}_context_tree.json             # JSON: context subtree with metadata
        ├── {RunName}_final_report.tsv              # Closest global neighbour per sample
        ├── {RunName}_final_report_10SNPs.tsv       # All neighbours within ≤10 SNPs
        └── {RunName}_closest_neighbor_report.tsv   # R summary report (see below)
```

A single-clade run has only that clade's subfolder. `{RunName}_final_results.csv` always covers every sample in the run, whichever clade each ended up in.

---

## Key output files

### `{RunName}_final_results.csv`
Master per-sample summary table produced by the R summary script. Contains:

| Column | Description |
|---|---|
| `LW_id` | Laboratory sample ID |
| `Barcode` | Sequencing barcode |
| `Clade` | MPXV clade (Nextclade) |
| `Lineage` | Pango lineage (Nextclade); blank if unassigned |
| `Coverage` | Genome coverage (%) |
| `RawReads` | Total reads before filtering |
| `TrimmedReads` | Reads after length filtering |
| `MappedReads` | Reads mapped to reference (primer-trimmed BAM) |
| `MappedPercentage` | Mapping rate (%). Measured on the primer-trimmed BAM, which amplicon normalisation has already capped, so on a deeply sequenced sample this reads low (a few percent) while depth is high. `DEPTH_STATS` holds the un-normalised figure. |
| `Raw_Bases` | Total bases in the raw reads |
| `RawLen_Min`, `RawLen_Median`, `RawLen_Mean`, `RawLen_N50`, `RawLen_Max` | Raw read-length distribution. On a native-barcoding run the median should sit near the ~2,500 bp amplicon size; a median in the hundreds means the amplicons fragmented. |
| `FilteredLen_Median`, `FilteredLen_N50` | Read-length distribution after the guppyplex filter |
| `AverageDepth` | Mean sequencing depth (un-normalised BAM) |
| `Phylo_Distance` | Parsimony distance to closest global neighbour(s) |
| `N_Tied_Neighbors` | Number of equally close global neighbours |
| `Neighbor_Countries` | Countries of closest global neighbour(s) |
| `Neighbor_Date_Range` | Collection date range of closest global neighbour(s) |
| `Sequence quality` | Quality classification with lineage and phylogenetic placement confidence (see step 15) |

---

## UShER Output Files (Most Relevant)

The following outputs from the UShER phylogenetic placement workflow are most useful for downstream analysis:

### `{RunName}_full_tree_optimized.nwk`
Optimised phylogenetic tree in Newick format. Contains all of that clade's global MPXV sequences plus the run samples with optimised topology. Recommended for publication-quality phylogenetic figures using R (`ggtree`, `ape`) or other phylogenetic tools.

---

### `{RunName}_context_tree.nwk` and `{RunName}_context_tree.json`
Context subtree retaining the 20 closest global neighbours per local sample. The `.nwk` version is ideal for focused visualisation and figure generation. The `.json` version is compatible with [Taxonium](https://taxonium.org/) or [Auspice](https://auspice.us/) for interactive phylogenetic exploration and visualization of closely related sequences.

---

### `{RunName}_closest_neighbor_report.tsv`
Tab-separated summary table with one row per local sample:

| Column | Description |
|---|---|
| `My_Sample` | Local sample tip label (`{barcode}_{sample_id}`) |
| `Count_Neighbors` | Number of equally close global neighbours (ties) |
| `Distance` | Parsimony distance to closest neighbour(s) |
| `All_Closest_Neighbors` | Semicolon-separated list of closest global strain names |
| `Countries` | Pipe-separated list of countries of closest neighbours |
| `Date_Range` | Date range of closest neighbours (`YYYY-MM-DD` or range) |

---

## Additional UShER Output Files

### `{RunName}_final_report.tsv`
Per-sample closest global neighbour report produced by `matUtils`. Lists the single most parsimonious placement relative in the clade's tree for each local sample, including parsimony distance and strain name.

---

### `{RunName}_final_report_10SNPs.tsv`
Extended nearest-neighbour report listing all global sequences within ≤10 SNPs (parsimony distance) of each local sample. Useful for outbreak cluster investigation.

---

### `{RunName}_full_tree_optimized.json` and `{RunName}_full_tree_global.json`
JSON tree files compatible with [Taxonium](https://taxonium.org/) or [Auspice](https://auspice.us/) for interactive phylogenetic visualisation. The full tree contains all global sequences plus the run samples. Use the optimised version for best topology.

