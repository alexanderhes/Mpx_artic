// ─────────────────────────────────────────────────────────────────────────────
// Capture tool versions at runtime for retrospective auditability.
// One lightweight process per container; each emits CSV rows (tool,version,container).
// COLLECT_VERSIONS merges them into {run_name}_versions.csv in the output dir.
// ─────────────────────────────────────────────────────────────────────────────

// Records which clade was analysed and exactly which assets were used. The md5s
// make a run reproducible even if an asset is later regenerated or replaced.
process VERSION_SCHEME {
    container 'quay.io/biocontainers/artic:1.12.1--pyhdfd78af_0'

    input:
    // Both clades' assets are recorded when the clade is decided per sample,
    // since either set may have been used; a forced clade stages only its own.
    // The two clades share file names, so they are staged in separate folders.
    path(assets_I,  stageAs: 'cladeI/*')
    path(assets_II, stageAs: 'cladeII/*')

    output:
    path "versions_scheme.csv"

    script:
    def clades = params.clade == 'auto' ? ['I', 'II'] : [params.clade]
    def tree_lines = clades.collect { c ->
        def a = params.clade_assets[c]
        "        echo \"usher_tree_source_clade${c},${a.usher_tree_url}/${a.usher_tree_prefix},-\""
    }.join('\n')
    """
    {
        echo "pipeline,${workflow.manifest.version},${workflow.revision ?: 'local'}"
        echo "clade,${params.clade},-"
        echo "clade_default,${params.clade_default},-"
        echo "prep,${params.prep},-"
        echo "min_length,${params.min_length},-"
        echo "max_length,${params.max_length},-"
        echo "clair3_model,${params.artic_model ?: 'auto (from read headers)'},-"
        echo "normalise,${params.normalise},-"
        echo "min_depth,${params.min_depth},-"
        echo "clade_check,${params.clade_check},-"
        echo "clade_check_reads,${params.clade_check_reads},-"
${tree_lines}
        for d in cladeI cladeII; do
            [ -d "\$d" ] || continue
            for f in "\$d"/*; do
                [ -e "\$f" ] || continue
                echo "asset:clade\${d#clade}/\$(basename \$f),md5:\$(md5sum \$f | cut -d' ' -f1),-"
            done
        done
    } > versions_scheme.csv
    """
}

process VERSION_ARTIC {
    container 'quay.io/biocontainers/artic:1.12.1--pyhdfd78af_0'

    output:
    path "versions_artic.csv"

    script:
    """
    VER=\$(artic --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    [ -n "\$VER" ] || VER="unknown"
    echo "artic,\${VER},quay.io/biocontainers/artic:1.12.1--pyhdfd78af_0" > versions_artic.csv
    """
}

process VERSION_NEXTCLADE {
    container 'nextstrain/nextclade:3.30.0'

    output:
    path "versions_nextclade.csv"

    script:
    """
    VER=\$(nextclade --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    [ -n "\$VER" ] || VER="unknown"
    echo "nextclade,\${VER},nextstrain/nextclade:3.30.0" > versions_nextclade.csv
    """
}

process VERSION_USHER {
    container 'quay.io/biocontainers/usher:0.6.6--hdd55de9_4'

    output:
    path "versions_usher.csv"

    script:
    """
    VER=\$(usher --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    [ -n "\$VER" ] || VER="unknown"
    echo "usher,\${VER},quay.io/biocontainers/usher:0.6.6--hdd55de9_4" > versions_usher.csv
    """
}

process VERSION_GOFASTA {
    container 'quay.io/biocontainers/gofasta:1.2.3--h9ee0642_0'

    output:
    path "versions_gofasta.csv"

    script:
    """
    VER=\$(gofasta --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    [ -n "\$VER" ] || VER="unknown"
    echo "gofasta,\${VER},quay.io/biocontainers/gofasta:1.2.3--h9ee0642_0" > versions_gofasta.csv
    """
}

process VERSION_BEDTOOLS {
    container 'quay.io/biocontainers/bedtools:2.31.1--h13024bc_3'

    output:
    path "versions_bedtools.csv"

    script:
    """
    VER=\$(bedtools --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    [ -n "\$VER" ] || VER="unknown"
    echo "bedtools,\${VER},quay.io/biocontainers/bedtools:2.31.1--h13024bc_3" > versions_bedtools.csv
    """
}

process VERSION_R {
    container 'rocker/tidyverse:4.4'

    output:
    path "versions_r.csv"

    script:
    """
    R_VER=\$(R --version 2>&1 | head -1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    [ -n "\$R_VER" ] || R_VER="unknown"
    echo "R,\${R_VER},rocker/tidyverse:4.4" > versions_r.csv
    Rscript -e '
        pkgs <- c("tidyverse","dplyr","readr","stringr","lubridate")
        for (p in pkgs) {
            cat(p, as.character(packageVersion(p)), "rocker/tidyverse:4.4", sep=",")
            cat("\\n")
        }
    ' 2>&1 >> versions_r.csv || true
    """
}

process VERSION_R_APE {
    container 'community.wave.seqera.io/library/r-ape_r-base_r-castor_r-lubridate_r-tidyverse:b29271c460ff37dc'

    output:
    path "versions_r_ape.csv"

    script:
    """
    R_VER=\$(R --version 2>&1 | head -1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    [ -n "\$R_VER" ] || R_VER="unknown"
    echo "R,\${R_VER},community.wave.seqera.io/library/r-ape_r-base_r-castor_r-lubridate_r-tidyverse:b29271c460ff37dc" > versions_r_ape.csv
    Rscript -e '
        pkgs <- c("ape","castor","lubridate","tidyverse")
        for (p in pkgs) {
            cat(p, as.character(packageVersion(p)), "community.wave.seqera.io/library/r-ape_r-base_r-castor_r-lubridate_r-tidyverse:b29271c460ff37dc", sep=",")
            cat("\\n")
        }
    ' 2>&1 >> versions_r_ape.csv || true
    """
}

process COLLECT_VERSIONS {
    publishDir "${params.output_dir}/${run_name}", mode: 'copy'

    input:
    val  run_name
    path version_files

    output:
    path "${run_name}_versions.csv"

    script:
    """
    {
        echo "tool,version,container,run_name,date"
        awk -v run="${run_name}" -v date="\$(date +'%Y-%m-%d')" '{print \$0","run","date}' ${version_files}
    } > ${run_name}_versions.csv
    """
}
