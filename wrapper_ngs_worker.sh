#!/usr/bin/env bash

# Send all stdout/stderr to the main wrapper log (and to the console when not detached)
exec > >(tee -a /home/ngs/mpx_wrapper.log) 2>&1

# Error/history log file
LOGFILE="/home/ngs/mpx_wrapper_error.log"

# Provide a conservative default STATUS_FILE early so very early failures still write somewhere.
# This will be overwritten with the run-specific file after argument parsing.
STATUS_FILE="$HOME/mpx_artic_unknown_status.txt"
printf '[%s] Initialized (unknown run)\n' "$(date +'%Y-%m-%d %H:%M:%S')" > "$STATUS_FILE"

# Small helper to write status; STATUS_FILE will be updated after args are parsed.
# Writes to LOGFILE (append), wrapper log (append) and updates STATUS_FILE atomically.
set_status() {
    msg="[$(date +'%Y-%m-%d %H:%M:%S')] $1"
    # history
    echo "$msg" >> "$LOGFILE"
    # also write to the main wrapper log for completeness
    echo "$msg" >> /home/ngs/mpx_artic_wrapper.log
    # atomic write of the single-line status file if it's defined
    if [ -n "${STATUS_FILE:-}" ]; then
        tmp="${STATUS_FILE}.tmp"
        if printf '%s\n' "$msg" > "$tmp"; then
            mv "$tmp" "$STATUS_FILE" || echo "[$(date)] Failed to mv $tmp to $STATUS_FILE" >> "$LOGFILE"
        else
            echo "[$(date)] Failed to write status to $tmp" >> "$LOGFILE"
        fi
    fi
}

# Trap for detailed error info: line number and command
trap 'set_status "Error at line $LINENO: \"$BASH_COMMAND\" exited with status $?"' ERR

# Trap for termination signals so we update the status file on graceful termination
trap 'set_status "Received SIGTERM - terminating"; exit 143' SIGTERM
trap 'set_status "Received SIGHUP - terminating"; exit 129' SIGHUP

# Trap for any script exits (success or failure)
trap 'ec=$?;
  if [ $ec -ne 0 ]; then
    set_status "Script exited with error code $ec"
    echo "Script exited with error code $ec" >&2
    echo "Did you remember to change \"RUN_NAME\"?" >&2
  else
    set_status "Script completed successfully."
    echo "Script completed successfully."
  fi' EXIT


# --- 1. INITIALIZATION & ARGUMENTS ---


SCRIPT_NAME=$(basename "$0")

usage() {
    echo "Usage: $SCRIPT_NAME [OPTIONS]"
    echo "Options:"
    echo "  -h, --help        Display this help message"
    echo "  -r, --run         Specify the run name (MPX012)"
    echo "  -a, --agens       Specify agens (MPX)"
    echo "  -y, --year        Specify the year directory of the fastq files on the N-drive"
    echo "  -m, --mode        artic (default): raw fastq -> consensus -> typing + phylogeny"
    echo "                    consensus: finished genomes (one FASTA per sample, file name = PrøveID)"
    echo "                               -> typing + phylogeny"
    echo "  -f, --fasta-dir   N-drive folder with the consensus FASTA files (required with -m consensus),"
    echo "                    relative to the styrt share, e.g. /Virologi/NGS/<folder>/<run>"
    echo "  -c, --clade       auto (default): decide per sample by mapping reads to both"
    echo "                    clade references, so one run may mix clades. Each sample"
    echo "                    gets its own reference, primer scheme and UShER tree."
    echo "                    I:  force clade Ia/Ib,   on NC_003310.1"
    echo "                    II: force clade IIa/IIb, on NC_063383"
    echo "                    Forcing only makes sense when you want a known clade"
    echo "                    applied regardless of the reads. Consensus mode has no"
    echo "                    reads to map and therefore requires I or II."
    echo "  -p, --prep        native (default): ligation/native barcoding (SQK-NBD)"
    echo "                    rapid:            rapid/transposase barcoding (SQK-RBK)"
    echo "                    Sets the guppyplex read-length filter only."
    exit 1
}

# Initialize variables
RUN=""
AGENS=""
YEAR=""
MODE="artic"
FASTA_DIR=""
CLADE="auto"
PREP="native"

while getopts "hr:a:y:m:f:c:p:" opt; do
    case "$opt" in
        h) usage ;;
        r) RUN="$OPTARG" ;;
        a) AGENS="$OPTARG" ;;
        y) YEAR="$OPTARG" ;;
        m) MODE="$OPTARG" ;;
        f) FASTA_DIR="$OPTARG" ;;
        c) CLADE="$OPTARG" ;;
        p) PREP="$OPTARG" ;;
        ?) usage ;;
    esac
done

if [[ -z "$RUN" || -z "$AGENS" || -z "$YEAR" ]]; then
    echo "Error: Missing required arguments."
    usage
fi

if [[ "$MODE" != "artic" && "$MODE" != "consensus" ]]; then
    echo "Error: --mode must be 'artic' or 'consensus', got '$MODE'."
    usage
fi

if [[ "$MODE" = "consensus" && -z "$FASTA_DIR" ]]; then
    echo "Error: -m consensus requires -f with the N-drive folder holding the FASTA files."
    usage
fi

if [[ "$MODE" = "artic" && -n "$FASTA_DIR" ]]; then
    echo "Error: -f is only used with -m consensus."
    usage
fi

if [[ "$CLADE" != "auto" && "$CLADE" != "I" && "$CLADE" != "II" ]]; then
    echo "Error: --clade must be 'auto', 'I' or 'II', got '$CLADE'."
    usage
fi

# Consensus mode starts from finished genomes, so there are no reads to map
# competitively and the clade cannot be inferred. Fail here rather than ~25
# minutes into the run.
if [[ "$MODE" = "consensus" && "$CLADE" = "auto" ]]; then
    echo "Error: -m consensus cannot infer the clade (no reads to map); pass -c I or -c II."
    usage
fi

if [[ "$PREP" != "native" && "$PREP" != "rapid" ]]; then
    echo "Error: --prep must be 'native' or 'rapid', got '$PREP'."
    usage
fi

# Now that arguments are parsed, set a run-specific status file and initialize it.
if [ -n "${RUN:-}" ]; then
    STATUS_FILE="$HOME/mpx_${RUN}_status.txt"
else
    STATUS_FILE="$HOME/mpx_unknown_status.txt"
fi
printf '[%s] Initialized\n' "$(date +'%Y-%m-%d %H:%M:%S')" > "$STATUS_FILE"
set_status "Started wrapper. RUN=$RUN AGENS=$AGENS YEAR=$YEAR MODE=$MODE CLADE=$CLADE PREP=$PREP${FASTA_DIR:+ FASTA_DIR=$FASTA_DIR}"

# Set working directory
cd $HOME

# --- 2. ENVIRONMENT CONFIGURATION ---

# Set up paths
BASE_DIR=/mnt/tempdata/
# TMP_DIR will hold the raw fastq files (artic mode) or consensus FASTA files (consensus mode)
if [ "$MODE" = "consensus" ]; then
    TMP_DIR=/mnt/tempdata/fasta_mpx/raw/${RUN}
else
    TMP_DIR=/mnt/tempdata/fastq_mpx/raw/${RUN}
fi
TMP_RES=/mnt/tempdata/fastq_mpx/analysis/${RUN}
#MAKE SURE CSV FILE PATH IS PARSED CORRECTLY
TMP_SAMPLESHEET_DIR=/mnt/tempdata/fastq_mpx/data/samplesheets/

# SMB Credentials and remote Paths
SMB_AUTH=/home/ngs/.smbcreds
SMB_HOST=//pos1-fhi-svm01.fhi.no/styrt
SMB_DIR=Virologi/NGS/1-NGS-Analyser/1-Rutine/2-Resultater/${AGENS}/${YEAR}
SMB_SAMPLESHEET_REMOTE=/Virologi/NGS/1-NGS-Analyser/1-Rutine/2-Resultater/${AGENS}/${YEAR}/Samplesheets

# Determine Input Directory based on mode and Year/Test status
if [ "$MODE" = "consensus" ]; then
    # Consensus mode: N-drive folder with the finished genome FASTA files (-f)
    SMB_INPUT="$FASTA_DIR"
elif [ "$RUN" = "TEST" ] || [ "$RUN" = "FULL_TEST" ]; then
    SMB_INPUT="NGS/3-Sekvenseringsbiblioteker/TEST/MPX/$RUN/$RUN/"
elif [ "$YEAR" -ge 2026 ]; then
    # -----------------------------------------------------------------------
    # PATH FOR 2026 AND NEWER
    # -----------------------------------------------------------------------
    SMB_INPUT="/Virologi/NGS/0-Sekvenseringsbiblioteker/Nanopore_Grid_Run/$RUN/$RUN"
else 
    # -----------------------------------------------------------------------
    # LEGACY PATH FOR 2025 AND OLDER
    # -----------------------------------------------------------------------
    SMB_INPUT="NGS/3-Sekvenseringsbiblioteker/${YEAR}/Nanopore_Grid_Run/$RUN/$RUN"
fi

# Create directories
mkdir -p "$TMP_RES"
mkdir -p "$TMP_DIR"
mkdir -p "$TMP_SAMPLESHEET_DIR"

# --- 3. VERIFY REMOTE PATH & DOWNLOAD DATA ---

echo "Verifying that remote path exists: $SMB_INPUT"

# Check if the path exists by trying to list it (-c "ls"). 
# If smbclient returns a non-zero exit code, the path is likely invalid.
if ! smbclient "$SMB_HOST" -A "$SMB_AUTH" -D "$SMB_INPUT" -c "ls" >/dev/null 2>&1; then
    set_status "Error: Remote path not found on N-drive: $SMB_INPUT"
    echo "Error: The constructed path does not exist on the server."
    echo "Path attempted: $SMB_INPUT"
    exit 1
fi

if [ "$MODE" = "consensus" ]; then
    echo "Copying consensus FASTA files from the N drive..."
    smbclient "$SMB_HOST" -A "$SMB_AUTH" -D "$SMB_INPUT" <<EOF
prompt OFF
recurse ON
lcd $TMP_DIR
mget *
EOF
else

# Debug: show the SMB_INPUT
echo "Listing directories in: $SMB_INPUT"
smbclient "$SMB_HOST" -A "$SMB_AUTH" -D "$SMB_INPUT" -c "ls"

# Get the unknown subfolder name
SUBFOLDER=$(smbclient "$SMB_HOST" -A "$SMB_AUTH" -D "$SMB_INPUT" -c "ls" \
    | grep " D " \
    | awk '{print $1}' \
    | grep -vE '^\.$|^\.\.$' \
    | head -n1)

if [ -z "$SUBFOLDER" ]; then
    echo "No subfolder found in $SMB_INPUT"
    exit 1
fi

REMOTE_FASTQ="$SMB_INPUT/$SUBFOLDER/fastq_pass"

echo "Copying fastq files from the N drive..."
smbclient "$SMB_HOST" -A "$SMB_AUTH" -D "$REMOTE_FASTQ" <<EOF
prompt OFF
recurse ON
lcd $TMP_DIR
mget *
EOF

fi

echo "Copying samplesheet from the N drive..."
smbclient "$SMB_HOST" -A "$SMB_AUTH" -D "$SMB_SAMPLESHEET_REMOTE" <<EOF
prompt OFF
recurse ON
lcd $TMP_SAMPLESHEET_DIR
get ${RUN}_samplesheet.csv
EOF

# --- 4. POPULATE SAMPLESHEET  ---

RAW_SAMPLESHEET="${TMP_SAMPLESHEET_DIR}/${RUN}_samplesheet.csv"
FINAL_SAMPLESHEET="${TMP_SAMPLESHEET_DIR}/${RUN}_samplesheet_filled.csv"

echo "Processing samplesheet..."
echo "Input: $RAW_SAMPLESHEET"
echo "Base Path for FastQ/FASTA: $TMP_DIR"

if [ ! -f "$RAW_SAMPLESHEET" ]; then
    echo "Error: Downloaded samplesheet not found at $RAW_SAMPLESHEET"
    exit 1
fi

# Remove BOM (Byte Order Mark) if present
sed -i '1s/^\xEF\xBB\xBF//' "$RAW_SAMPLESHEET"


awk -F';' -v OFS=';' -v base="$TMP_DIR" -v mode="$MODE" '
# Helper function to remove spaces AND Windows carriage returns (\r)
function trim(s) {
    gsub(/^[[:space:]]+|[[:space:]]+$/, "", s)
    return s
}
# Make a value safe to use as a sequence name and as a path component.
# Anything outside [A-Za-z0-9._-] is replaced, because such characters are
# silently destructive further down rather than loudly fatal:
#   - minimap2 and gofasta cut sequence names at the first whitespace, so
#     a name like "neg kontroll" reaches UShER as "neg";
#   - R_summary.R splits seqName on the first space, so the sample drops out
#     of the summary join with no error;
#   - Clair3 shlex-splits its input paths, and Clair3 < 2.0.5 responded to a
#     space by calling no variants at all, silently.
# MinKNOW always writes barcode directories as "barcodeNN", whatever the kit.
# Sample sheets name the barcode after the kit instead: native barcoding gives
# NB01, rapid gives RB01, and older sheets simply said Barcode01. Map them all
# onto the directory name by their number, so switching kit does not silently
# point every sample at a directory that does not exist.
function norm_barcode(s,   digits) {
    if (s == "") return ""
    digits = s
    gsub(/[^0-9]/, "", digits)
    if (digits == "") return tolower(s)   # e.g. "unclassified"
    return sprintf("barcode%02d", digits + 0)
}
function safe_id(s,   out) {
    out = s
    gsub(/[^A-Za-z0-9._-]+/, "_", out)
    gsub(/^_+|_+$/, "", out)
    return out
}
#Header processing
NR == 1 {
    #Save number of columns in header
    expected_NF = NF

    # Detect original positions of columns and store column index for relevant columns
    for (i = 1; i <= NF; i++) {
        name = trim($i)
        if (name == "PrøveID")  prove_col   = i
        if (name == "RunName")  runname_col = i
        if (name ~ /^[Bb]arcode$/) barcode_col = i
        if (name == "SampleDate") date_col = i
    }
    #Stop script if columns are not present
    if (mode == "consensus" && (!prove_col || !runname_col || !date_col)) {
        print "ERROR: header must contain PrøveID, RunName, and SampleDate" > "/dev/stderr"
        print "DEBUG: Headers found: " > "/dev/stderr"
        for (i = 1; i <= NF; i++) printf "[%s] ", trim($i) > "/dev/stderr"
        print "" > "/dev/stderr"
        exit 1
    }
    if (mode == "artic" && (!prove_col || !runname_col || !barcode_col)) {
        print "ERROR: header must contain PrøveID, RunName, and Barcode/barcode" > "/dev/stderr"
        print "DEBUG: Headers found: " > "/dev/stderr"
        for (i = 1; i <= NF; i++) printf "[%s] ", trim($i) > "/dev/stderr"
        print "" > "/dev/stderr"
        exit 1
    }

    # Construct new header names and inject new column
    out_idx = 0
    for (i = 1; i <= NF; i++) {
        if (i == prove_col) {
            out[++out_idx] = "sample_id"
            if (mode == "artic") out[++out_idx] = "fastq"
        } else if (i == barcode_col) {
            out[++out_idx] = "barcode"
        } else {
            out[++out_idx] = trim($i)
        }
    }
    #Save new number of fields 
    out_NF = out_idx

    for (i = 1; i <= out_NF; i++) {
        if (i > 1) printf OFS
        printf "%s", out[i]
    }
    printf "\n"

    next
}
#Skip empty lines 
$0 ~ /^[[:space:]]*$/ { next }

{
    #Check if row has same number of columns as header
    if (NF != expected_NF) {
        print "ERROR: line " NR " has wrong number of fields" > "/dev/stderr"
        exit 1
    }
    #Store values using column indices
    sid_raw = trim($prove_col)
    rn_raw  = trim($runname_col)
    sid = safe_id(sid_raw)
    rn  = safe_id(rn_raw)
    if (sid != sid_raw) {
        print "NOTE: line " NR ": sample id \"" sid_raw "\" contains characters that break downstream tools; using \"" sid "\"" > "/dev/stderr"
    }
    if (rn != rn_raw) {
        print "NOTE: line " NR ": run name \"" rn_raw "\" contains characters that break downstream tools; using \"" rn "\"" > "/dev/stderr"
    }
    
    # 1. Get the barcode from the CSV
    raw_bc = trim($barcode_col)
    
    # 2. Map the sheet's barcode name onto MinKNOW's directory name
    #    (NB01 / RB01 / Barcode01 -> barcode01)
    bc = norm_barcode(raw_bc)
    if (bc != tolower(raw_bc)) {
        print "NOTE: line " NR ": barcode \"" raw_bc "\" read as \"" bc "\"" > "/dev/stderr"
    }
    #See if important data is missing
    if (sid == "" || rn == "" || (mode == "artic" && bc == "")) {
        print "ERROR: required field empty at line " NR > "/dev/stderr"
        exit 1
    }

    # 3. Use the lowercase barcode for the path
    fq = base "/" bc

    #Build new row in same order as header
    out_idx = 0
    for (i = 1; i <= NF; i++) {
        if (i == prove_col) {
            out[++out_idx] = sid
            if (mode == "artic") out[++out_idx] = fq
        } else if (i == barcode_col) {
            # 4. Use the lowercase barcode for the column value too
            out[++out_idx] = bc
        } else if (i == runname_col) {
            out[++out_idx] = rn
        } else {
            out[++out_idx] = trim($i)
        }
    }

    for (i = 1; i <= out_idx; i++) {
        if (i > 1) printf OFS
        printf "%s", out[i]
    }
    printf "\n"
}
' "$RAW_SAMPLESHEET" > "$FINAL_SAMPLESHEET"

# Check if AWK succeeded
if [ $? -ne 0 ]; then
    echo "Error processing samplesheet."
    exit 1
fi

echo "Samplesheet created: $FINAL_SAMPLESHEET"


# --- 5. RUN PIPELINE ---

# Activate the conda environment that holds Nextflow
# Temporarily disable set -u because the JAVA_HOME variable is unset
set +u
source ~/miniconda3/etc/profile.d/conda.sh
conda activate NEXTFLOW
set -u

set_status "Activated NEXTFLOW conda environment"

# 1. Set the version (switch back to 'main' once development is complete and merged)
VERSION="main"

# 2. Tell Nextflow to refresh the code from GitHub
nextflow pull alexanderhes/Mpx_artic -r $VERSION || {
    set_status "Error: Nextflow pull failed"
    exit 1
}

# 3. Run it directly from the GitHub handle
# Consensus mode: pass the FASTA files (glob is expanded by Nextflow, not the shell)
NF_ARGS=(--input_dir "$FINAL_SAMPLESHEET" --clade "$CLADE" --prep "$PREP")
if [ "$MODE" = "consensus" ]; then
    NF_ARGS+=(--fasta "${TMP_DIR}/*.{fa,fasta,fna,fa.gz,fasta.gz,fna.gz}")
fi

nextflow run alexanderhes/Mpx_artic -r $VERSION \
    "${NF_ARGS[@]}" || {
    set_status "Error: Nextflow pipeline execution failed"
    exit 1
}


# --- 6. UPLOAD RESULTS AND CLEAN UP ---

echo "Moving results to the N: drive"
mkdir -p "$BASE_DIR/move_MPX"

# Move content to staging folder
mv "$TMP_RES/" "$BASE_DIR/move_MPX"

smbclient "$SMB_HOST" -A "$SMB_AUTH" -D "$SMB_DIR" <<EOF
prompt OFF
recurse ON
lcd $BASE_DIR/move_MPX
mput *
EOF

echo "Cleaning up local files..."
rm -rf "$TMP_DIR" "$TMP_RES" "$BASE_DIR/move_MPX"

nextflow clean -f

echo "Done."
