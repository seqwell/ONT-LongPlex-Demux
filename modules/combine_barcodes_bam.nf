process COMBINE_BARCODES_BAM {
    tag "combine_barcodes_bam"

    input:
    path dummy  // collected bam_dir paths

    output:
    path("output_bam/*"), emit: bam

    script:
    // Searches each *_Demux_bam dir recursively, so it works with both the
    // flat (dorado 1.x) and nested output layouts.
    """
    #!/bin/bash
    set -euo pipefail
    shopt -s nullglob
    mkdir -p output_bam

    dirs=( *_Demux_bam )
    (( \${#dirs[@]} )) || { echo "No Demux_bam directories found" >&2; exit 1; }

    find -L "\${dirs[@]}" -type f -name '*.bam' | sort > all_bam.txt

    for i in \$(seq -w 001 384); do
        mapfile -t files < <(grep -E "_sw_barcode\${i}\\.bam\$" all_bam.txt || true)
        if (( \${#files[@]} )); then
            samtools merge -f "output_bam/barcode\${i}.bam" "\${files[@]}"
            samtools index "output_bam/barcode\${i}.bam"
        fi
    done

    mapfile -t files < <(grep -E "unclassified\\.bam\$" all_bam.txt || true)
    if (( \${#files[@]} )); then
        samtools merge -f "output_bam/unclassified.bam" "\${files[@]}"
        samtools index "output_bam/unclassified.bam"
    fi
    """
}
