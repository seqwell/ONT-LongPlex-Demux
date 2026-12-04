process COMBINE_BARCODES {
    tag "combine_barcodes"

    // publishDir "${params.outdir}/merged_fastq", mode: 'copy'

    input:
    path dummy  // collected fastq_dir paths

    output:
    path("output_fastq/*"), emit: fastq

    script:
    // Searches each *_Demux_fastq dir recursively and accepts .fastq or .fastq.gz,
    // so it works with both the flat (dorado 1.x) and nested output layouts.
    """
    #!/bin/bash
    set -euo pipefail
    shopt -s nullglob
    mkdir -p output_fastq

    dirs=( *_Demux_fastq )
    (( \${#dirs[@]} )) || { echo "No Demux_fastq directories found" >&2; exit 1; }

    find -L "\${dirs[@]}" -type f \\( -name '*.fastq' -o -name '*.fastq.gz' \\) | sort > all_fastq.txt

    for i in \$(seq -w 001 384); do
        mapfile -t files < <(grep -E "_sw_barcode\${i}\\.fastq(\\.gz)?\$" all_fastq.txt || true)
        if (( \${#files[@]} )); then
            for f in "\${files[@]}"; do gzip -cdf "\$f"; done | gzip > "output_fastq/barcode\${i}.fastq.gz"
        fi
    done

    mapfile -t files < <(grep -E "unclassified\\.fastq(\\.gz)?\$" all_fastq.txt || true)
    if (( \${#files[@]} )); then
        for f in "\${files[@]}"; do gzip -cdf "\$f"; done | gzip > "output_fastq/unclassified.fastq.gz"
    fi
    """
}
