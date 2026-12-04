process COMBINE_BARCODES_BAM {
    tag "combine_barcodes_bam"

    input:
    path dummy  // collected bam_dir paths

    output:
    path("output_bam/*"), emit: bam

    script:
    // Searches each *_Demux_bam dir recursively. Matches both dorado output namings
    // (only the path below the *_Demux_bam dir is matched, so the input file name
    // cannot cause false matches):
    //   1.x flat:   <prefix>_sw_barcode073.bam
    //   2.x nested: <sample>/<run>/bam_pass/barcode073/<run>_pass_barcode073_<ids>_0.bam
    // A barcode can have several chunk files; all are merged.
    """
    #!/bin/bash
    set -euo pipefail
    shopt -s nullglob
    mkdir -p output_bam

    dirs=( *_Demux_bam )
    (( \${#dirs[@]} )) || { echo "No Demux_bam directories found" >&2; exit 1; }

    # column 1 = full path, column 2 = path below the *_Demux_bam dir
    find -L "\${dirs[@]}" -type f -name '*.bam' | sort \\
        | awk '{ p = \$0; sub(/^[^\\/]*\\//, "", p); print \$0 "\\t" p }' > all_bam.tsv

    for i in \$(seq -w 001 384); do
        mapfile -t files < <(awk -F'\\t' -v re="(^|/|_)(sw_)?barcode\${i}[/_.]" '\$2 ~ re { print \$1 }' all_bam.tsv)
        if (( \${#files[@]} )); then
            samtools merge -f "output_bam/barcode\${i}.bam" "\${files[@]}"
            samtools index "output_bam/barcode\${i}.bam"
        fi
    done

    mapfile -t files < <(awk -F'\\t' -v re="(^|/|_)unclassified[/_.]" '\$2 ~ re { print \$1 }' all_bam.tsv)
    if (( \${#files[@]} )); then
        samtools merge -f "output_bam/unclassified.bam" "\${files[@]}"
        samtools index "output_bam/unclassified.bam"
    fi
    """
}
