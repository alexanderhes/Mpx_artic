process USHER_DOWNLOAD {
    container 'quay.io/biocontainers/usher:0.6.6--hdd55de9_4'
    // The tree is re-downloaded each run, so record which build was used.
    // A run may place samples in both clades' trees, so keep them apart.
    publishDir "${params.output_dir}/${run_name}/usher/clade${clade}", mode: 'copy', pattern: 'usher_tree.version.txt'

    input:
    tuple val(run_name), val(clade)

    output:
    tuple val(run_name), val(clade), path('usher_tree.masked.pb'),    emit: pb_file
    tuple val(run_name), val(clade), path('usher_tree.metadata.tsv'), emit: metadata
    path 'usher_tree.version.txt',  emit: tree_version

    script:
    // Clade-specific UCSC UShER hub. The tree's coordinate system must match
    // the reference the sample's VCF was built against:
    //   clade II -> UShER_hMPXV,       NC_063383.1
    //   clade I  -> UShER_MPXV_cladeI, NC_003310.1
    def base_url = params.clade_assets[clade].usher_tree_url
    def prefix   = params.clade_assets[clade].usher_tree_prefix
    """
    python3 - << 'PYEOF'
import urllib.request, gzip, shutil

base   = "${base_url}"
prefix = "${prefix}"
files = {
    f"{prefix}.masked.pb.gz":    "usher_tree.masked.pb",
    f"{prefix}.metadata.tsv.gz": "usher_tree.metadata.tsv",
}
for gz_name, out_name in files.items():
    url = base + "/" + gz_name
    print(f"Downloading {url}", flush=True)
    with urllib.request.urlopen(url) as response, \
         gzip.open(response) as gz_fh, \
         open(out_name, 'wb') as out_fh:
        shutil.copyfileobj(gz_fh, out_fh)
    print(f"Written: {out_name}", flush=True)

# Record which build of the tree this run used, for the audit trail
try:
    with urllib.request.urlopen(f"{base}/{prefix}.version.txt") as fh:
        version = fh.read().decode().strip()
except Exception as err:
    version = f"unavailable ({err})"
with open("usher_tree.version.txt", "w") as fh:
    fh.write(f"{base}/{prefix}\\n{version}\\n")
print(f"Tree version: {version}", flush=True)
PYEOF
    """
}
