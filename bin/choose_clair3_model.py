#!/usr/bin/env python3
"""Pick the clair3 model that matches how a FASTQ was basecalled.

ARTIC has its own chooser (artic.utils.choose_model), but it only reads
`basecall_model_version_id=...` style tags.  Dorado/MinKNOW instead write the
basecalling model into a SAM-style `RG:Z:<runid>_<model>_<barcode>` tag, and on
those reads ARTIC's chooser exits 6 without picking anything.  This script reads
both spellings, so `--model` can be left off the pipeline's command line.

Mapping follows ARTIC's rule: dots are stripped from the pore, kit and
basecaller version, so dna_r10.4.1_e8.2_400bps_sup@v5.2.0 becomes
r1041_e82_400bps_sup_v520.

Prints the chosen model directory name on stdout; notes go to stderr.
"""
import argparse
import gzip
import os
import re
import sys

# dna_r10.4.1_e8.2_400bps_sup@v5.2.0, wherever it sits in the header.
MODEL_RE = re.compile(
    r"(?P<molecule>dna|rna)"
    r"_(?P<pore>r[\d.]+)"
    r"_(?:(?P<kit>e[\d.]+)_)?"
    r"(?P<speed>\d+bps)"
    r"_(?P<preset>fast|hac|sup)"
    r"(?:@v(?P<version>[\d.]+))?",
    re.IGNORECASE,
)


def log(message):
    print(message, file=sys.stderr)


def read_headers(path, limit):
    """Yield the header lines of the first `limit` reads."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        for index, line in enumerate(handle):
            if index % 4:
                continue
            if index // 4 >= limit:
                return
            yield line.rstrip("\n")


def find_model(path, limit):
    for header in read_headers(path, limit):
        match = MODEL_RE.search(header)
        if match:
            return match
    return None


def candidate_name(match):
    pore = match.group("pore").replace(".", "")
    kit = (match.group("kit") or "").replace(".", "")
    speed = match.group("speed")
    preset = match.group("preset").lower()
    stem = "_".join(part for part in (pore, kit, speed, preset) if part)
    version = match.group("version")
    if not version:
        return stem, None
    return f"{stem}_v{version.replace('.', '')}", stem


def version_key(name, stem):
    """The trailing numeric version of a model directory, or None."""
    suffix = name[len(stem) + 1:] if name.startswith(stem + "_") else ""
    digits = re.fullmatch(r"v(\d+)", suffix)
    return int(digits.group(1)) if digits else None


def resolve(model_dir, wanted, stem):
    """Exact match if present, else the closest lower version."""
    if os.path.isdir(os.path.join(model_dir, wanted)):
        return wanted

    available = sorted(
        (version_key(name, stem), name)
        for name in os.listdir(model_dir)
        if os.path.isdir(os.path.join(model_dir, name))
        and version_key(name, stem) is not None
    )
    if not available:
        sys.exit(
            f"ERROR: no clair3 model in {model_dir} matches '{stem}'. "
            f"Basecalled model was detected but is unsupported; "
            f"set --artic_model explicitly."
        )

    target = version_key(wanted, stem)
    lower = [item for item in available if item[0] <= target]
    chosen = (lower or available)[-1 if lower else 0]
    log(
        f"WARNING: clair3 model '{wanted}' is not installed in {model_dir}. "
        f"Falling back to '{chosen[1]}', the closest available version. "
        f"Variant calling is tuned for a different basecaller version; "
        f"install '{wanted}' (see scripts/get_clair3_models.sh) to remove this warning."
    )
    return chosen[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fastq", help="FASTQ file, optionally gzipped")
    parser.add_argument("model_dir", help="Directory holding the clair3 models")
    parser.add_argument(
        "--reads", type=int, default=100,
        help="How many read headers to inspect (default: %(default)s)",
    )
    parser.add_argument(
        "--fallback", default=None,
        help="Model to use when the header carries no basecalling model",
    )
    args = parser.parse_args()

    match = find_model(args.fastq, args.reads)
    if not match:
        if args.fallback:
            log(
                f"WARNING: no basecalling model found in the first {args.reads} "
                f"read headers of {args.fastq}; using fallback '{args.fallback}'."
            )
            print(args.fallback)
            return
        sys.exit(
            f"ERROR: no basecalling model found in the first {args.reads} read "
            f"headers of {args.fastq}. Set --artic_model explicitly."
        )

    wanted, stem = candidate_name(match)
    if stem is None:
        # No @version in the header, so the stem is all we can match on.
        stem = wanted
        matches = sorted(
            name for name in os.listdir(args.model_dir)
            if name.startswith(stem + "_")
        )
        if not matches:
            sys.exit(f"ERROR: no clair3 model in {args.model_dir} matches '{stem}'.")
        log(
            f"WARNING: read header gives no basecaller version "
            f"({match.group(0)}); choosing the newest '{stem}' model."
        )
        print(matches[-1])
        return

    chosen = resolve(args.model_dir, wanted, stem)
    log(f"Detected basecalling model '{match.group(0)}' -> clair3 model '{chosen}'")
    print(chosen)


if __name__ == "__main__":
    main()
