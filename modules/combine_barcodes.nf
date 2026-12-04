process COMBINE_BARCODES {
    tag "combine_barcodes"

    // publishDir "${params.outdir}/merged_fastq", mode: 'copy'

    input:
    path dummy  // collected fastq_dir paths

    output:
    path("output_fastq/*"), emit: fastq

    script:
    // Searches each *_Demux_fastq dir recursively and accepts .fastq or .fastq.gz.
    // Matches both dorado output namings (only the path below the *_Demux_fastq
    // dir is matched, so the input file name cannot cause false matches):
    //   1.x flat:   <prefix>_sw_barcode073.fastq
    //   2.x nested: <sample>/<run>/fastq_pass/barcode073/<run>_pass_barcode073_<ids>_0.fastq
    // A barcode can have several chunk files; all are merged.
    """
    #!/bin/bash
    set -euo pipefail
    shopt -s nullglob
    mkdir -p output_fastq

    dirs=( *_Demux_fastq )
    (( \${#dirs[@]} )) || { echo "No Demux_fastq directories found" >&2; exit 1; }

    # column 1 = full path, column 2 = path below the *_Demux_fastq dir
    find -L "\${dirs[@]}" -type f \\( -name '*.fastq' -o -name '*.fastq.gz' \\) | sort \\
        | awk '{ p = \$0; sub(/^[^\\/]*\\//, "", p); print \$0 "\\t" p }' > all_fastq.tsv

    for i in \$(seq -w 001 384); do
        mapfile -t files < <(awk -F'\\t' -v re="(^|/|_)(sw_)?barcode\${i}[/_.]" '\$2 ~ re { print \$1 }' all_fastq.tsv)
        if (( \${#files[@]} )); then
            for f in "\${files[@]}"; do gzip -cdf "\$f"; done | gzip > "output_fastq/barcode\${i}.fastq.gz"
        fi
    done

    mapfile -t files < <(awk -F'\\t' -v re="(^|/|_)unclassified[/_.]" '\$2 ~ re { print \$1 }' all_fastq.tsv)
    if (( \${#files[@]} )); then
        for f in "\${files[@]}"; do gzip -cdf "\$f"; done | gzip > "output_fastq/unclassified.fastq.gz"
    fi
    """
}
