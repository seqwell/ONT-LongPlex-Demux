include { CHECK_ME_BBDUK       } from './modules/check_me_bbduk.nf'
include { DORADO_DEMUX         } from './modules/dorado_demux.nf'
include { COMBINE_BARCODES     } from './modules/combine_barcodes.nf'
include { COMBINE_BARCODES_BAM } from './modules/combine_barcodes_bam.nf'
include { BAM_TO_FASTQ as  BAM_TO_FASTQ_for_bbduk        } from './modules/bam_to_fastq.nf'
include { BAM_TO_FASTQ         } from './modules/bam_to_fastq.nf'
include { EXTRACT_HEADER       } from './modules/extract_header.nf'
include { REHEADER_READS       } from './modules/reheader_reads.nf'
include { CUTADAPT_FILTER      } from './modules/cutadapt_filter.nf'
include { FILTER_BAM_BY_FASTQ  } from './modules/filter_bam_by_fastq.nf'
include { FILTER_BAM_BY_FASTQ  as  FILTER_BAM_BY_FASTQ_for_bbduk } from './modules/filter_bam_by_fastq.nf'
include { DEMUX_SUMMARIZE      } from './modules/demux_summarize.nf'
include { NANOSTAT             } from './modules/nanostat.nf'
include { MULTIQC              } from './modules/multiQC.nf'
include { READ_LENGTH          } from './modules/read_length.nf'
include { NANOFILT             } from './modules/nanofilt.nf'

// ---------------------------------------------------------------------
// Run summary: the parameters used are printed once, at the start.
// The end message reports only the result: status, timing, and where the
// outputs are (success) or the error and resume command (failure).
// ---------------------------------------------------------------------
def doradoScoringLines(toml_path) {
    def keys = ['max_barcode_penalty', 'min_barcode_penalty_dist', 'min_separation_only_dist',
                'front_barcode_window', 'rear_barcode_window', 'midstrand_flank_score']
    def out = []
    def f = file(toml_path)
    if (!f.exists()) {
        return out
    }
    f.readLines().each { line ->
        def l = line.trim()
        keys.each { k ->
            if (l.startsWith(k + ' ') || l.startsWith(k + '=')) {
                out.add("    ${k.padRight(26)}: ${l.split('=', 2)[1].trim()}".toString())
            }
        }
    }
    return out
}

// Short error summary for the end message: the failing process and cause,
// plus the last lines of the task's error output (where the real reason
// usually is, after any container download progress).
def errorSummary(report) {
    def all = report.toString().readLines()
    def head = all.takeWhile { l ->
        !(l.trim().startsWith('Command executed') || l.trim().startsWith('Command error') || l.trim().startsWith('Work dir'))
    }.findAll { l -> l.trim() }
    def tail = []
    def i = all.findIndexOf { l -> l.trim().startsWith('Command error') }
    if (i >= 0) {
        def j = all.findIndexOf(i + 1) { l -> l.trim().startsWith('Work dir') }
        def block = all.subList(i + 1, j > i ? j : all.size()).findAll { l -> l.trim() }
        def last = block.size() > 3 ? block.subList(block.size() - 3, block.size()) : block
        if (last) {
            tail = ['Last lines of the task error output:'] + last.collect { l -> '  ' + l.trim() }
        }
    }
    return (head.take(4) + tail).collect { l -> l.toString() }
}

def paramLines() {
    def ctr = workflow.container
    def dorado_img = (ctr instanceof Map) ? ctr['DORADO_DEMUX'] : ctr
    def lines = [
        "  Parameters used",
        "    data_type                 : ${params.data_type}",
        "    input                     : ${params.input}",
        "    outdir                    : ${params.outdir}",
        "    pool_ID                   : ${params.pool_ID}",
        "    barcodes                  : ${params.barcodes}",
        "    arrangement_toml          : ${params.arrangement_toml}",
        "",
        "  Pre-demux filters",
        "    me_filter (BBDuk)         : ${params.me_filter}" + (params.me_filter ? "  (me_hdist = ${params.me_hdist})" : ""),
        "    quality_filter (NanoFilt) : ${params.quality_filter}" + (params.quality_filter ? "  (min_qscore = ${params.min_qscore})" : ""),
        "",
        "  Post-demux filter (CUTADAPT_FILTER)",
        "    length_filter             : ${params.length_filter}",
        "    error_rate (ME/P5)        : ${params.error_rate}",
        "",
        "  Dorado demux",
        "    container                 : ${dorado_img ?: 'n/a'}",
        "    kit / either-end          : sw / barcode at either end assigns the read",
    ] + doradoScoringLines(params.arrangement_toml) + [
        "",
        "  Run",
        "    pipeline revision         : ${workflow.revision ?: workflow.commitId ?: 'local / no git'}",
        "    Nextflow                  : ${nextflow.version}",
        "    profile                   : ${workflow.profile}",
        "    command line              : ${workflow.commandLine}",
    ]
    return lines.collect { l -> l.toString() }
}

workflow {

    // ---------------------------------------------------------------
    // Validate data_type param
    // ---------------------------------------------------------------
    if (!params.data_type) {
        error "Please specify --data_type [bam|fastq]"
    }
    if (!['bam','fastq'].contains(params.data_type)) {
        error "Invalid --data_type '${params.data_type}'. Must be 'bam' or 'fastq'."
    }

    def bar = '=' * 72
    def start_text = (['', bar, '  ONT-LongPlex-Demux  —  run parameters', bar] + paramLines() + [bar, '']).join('\n')
    log.info(start_text)

    // ---------------------------------------------------------------
    // End-of-run message (success or failure). Assigned this way so it
    // works with both the classic and the strict (v2) Nextflow parser.
    // ---------------------------------------------------------------
    workflow.onComplete = {
        def ok = workflow.success
        def out = params.outdir
        def s = workflow.stats
        def lines = [
            '', bar,
            "  ONT-LongPlex-Demux  —  ${ok ? 'COMPLETED SUCCESSFULLY' : 'FAILED'}",
            bar,
            "  Run name                    : ${workflow.runName}",
            "  Started                     : ${workflow.start}",
            "  Finished                    : ${workflow.complete}",
            "  Duration                    : ${workflow.duration}",
            "  Tasks                       : ${s.succeededCount} succeeded, ${s.cachedCount} cached, ${s.failedCount} failed",
            "  (parameters used: start of this log, and pipeline_info/run_parameters.txt)",
        ]
        if (ok) {
            lines = lines + [
                '',
                '  Outputs',
                "    Demux report              : ${out}/demux_summary/${params.pool_ID}_demux_report.csv",
                "    Demuxed FASTQ             : ${out}/demuxed_fastq/  (flat copy: demuxed_fastq_flat/)",
            ] + (params.data_type == 'bam' ? [
                "    Demuxed BAM               : ${out}/demuxed_bam/  (flat copy: demuxed_bam_flat/)",
            ] : []) + [
                "    ME/P5-tagged (removed)    : ${out}/other/",
                "    Read length plots         : ${out}/read_length/",
                "    MultiQC                   : ${out}/multiQC/multiqc_report.html",
            ]
        } else {
            def resume_cmd = workflow.commandLine.contains('-resume') ? workflow.commandLine : "${workflow.commandLine} -resume"
            def err_lines = errorSummary(workflow.errorReport ?: workflow.errorMessage ?: '')
            lines = lines + [
                '',
                '  Error (summary; full details in pipeline_info/run_summary.txt and .nextflow.log):',
            ] + (err_lines ? err_lines.collect { l -> "    ${l}" } : ['    see .nextflow.log']) + [
                "  Work dir                    : ${workflow.workDir}",
                '',
                '  After fixing the problem, resume with:',
                "    ${resume_cmd}",
            ]
        }
        lines = lines + [bar, '']
        def end_text = lines.collect { l -> l.toString() }.join('\n')
        log.info(end_text)

        // Save run information to <outdir>/pipeline_info/ for troubleshooting.
        // Never let a problem here change the run's result.
        try {
            def info_dir = file("${params.outdir}/pipeline_info")
            info_dir.mkdirs()
            file("${info_dir}/run_parameters.txt").text = start_text + '\n'
            def err_full = ok ? '' : ('\n\nFull error report:\n' + (workflow.errorReport ?: workflow.errorMessage ?: 'n/a'))
            file("${info_dir}/run_summary.txt").text = end_text + err_full + '\n'
            def nf_log = file("${workflow.launchDir}/.nextflow.log")
            if (nf_log.exists()) {
                nf_log.copyTo(file("${info_dir}/nextflow.log"))
            }
            log.info("  Run information saved to: ${info_dir}/\n")
        } catch (Exception e) {
            log.warn("Could not write ${params.outdir}/pipeline_info: ${e.message}")
        }
    }

    use_bam = (params.data_type == 'bam')

    barcode_fasta    = file(params.barcodes)
    arrangement_toml = file(params.arrangement_toml)

    // ---------------------------------------------------------------
    // Pre-demux filters (both off by default)
    //   --me_filter true        run BBDuk ME filter
    //   --quality_filter true   run NanoFilt quality filter
    // ---------------------------------------------------------------
    def any_filter = params.me_filter || params.quality_filter

    // ================================================================
    //  BAM INPUT BRANCH — Step 0: raw BAM → FASTQ → [ME filter] → [NANOFILT] → filter raw BAM
    // ================================================================
    if (use_bam) {
        log.info "data_type=bam  →  BAM input: BAM-to-FASTQ → [ME filter] → [nanofilt] → filter raw BAM → dorado demux (BAM) → BAM-to-FASTQ → cutadapt filter → filter demux-BAM by cutadapt-FASTQ read IDs"

        raw_bam_ch = channel.fromPath(params.input + "/*.bam")
                       .map { it -> tuple(it.baseName, it) }

        if (any_filter) {
            // -------------------------------------------------------
            // Step 0a (BAM): Convert raw input BAM → FASTQ for filtering
            // -------------------------------------------------------
            BAM_TO_FASTQ_for_bbduk(raw_bam_ch)
            def pre_fq_ch = BAM_TO_FASTQ_for_bbduk.out.fastq

            // -------------------------------------------------------
            // Step 0b (BAM): [optional] keep only ME-containing reads
            // -------------------------------------------------------
            if (params.me_filter) {
                CHECK_ME_BBDUK(pre_fq_ch)
                pre_fq_ch = CHECK_ME_BBDUK.out.matched
            }

            // -------------------------------------------------------
            // Step 0c (BAM): [optional] quality filter
            // -------------------------------------------------------
            if (params.quality_filter) {
                pre_fq_ch = NANOFILT(pre_fq_ch)
            }

            // -------------------------------------------------------
            // Step 0d (BAM): Filter raw BAM to the read IDs that passed
            //   Reuses FILTER_BAM_BY_FASTQ: tuple(sample_id, bam, passed_fastq)
            // -------------------------------------------------------
            FILTER_BAM_BY_FASTQ_for_bbduk(raw_bam_ch.join(pre_fq_ch, by: 0))

            // Filtered BAM is the input to the rest of the BAM pipeline
            input_ch = FILTER_BAM_BY_FASTQ_for_bbduk.out.seqwell_bam
        } else {
            // No pre-demux filters: raw BAM goes straight to dorado
            input_ch = raw_bam_ch
        }

    // ================================================================
    //  FASTQ INPUT BRANCH — Step 0: [ME filter] → [NANOFILT]
    // ================================================================
    } else {
        log.info "data_type=fastq  →  FASTQ input: [ME filter] → [nanofilt] → extract headers → dorado demux → reheader → cutadapt filter → FASTQ output only (no BAM created)"

        raw_fastq_ch = channel.fromPath(params.input + "/*.fastq.gz")
                         .map { it -> tuple(it.baseName.replace(".fastq", ""), it) }

        input_ch = raw_fastq_ch

        // -----------------------------------------------------------
        // Step 0a (FASTQ): [optional] keep only ME-containing reads
        // -----------------------------------------------------------
        if (params.me_filter) {
            CHECK_ME_BBDUK(input_ch)
            input_ch = CHECK_ME_BBDUK.out.matched
        }

        // -----------------------------------------------------------
        // Step 0b (FASTQ): [optional] quality filter
        // -----------------------------------------------------------
        if (params.quality_filter) {
            input_ch = NANOFILT(input_ch)
        }
    }


    // ---------------------------------------------------------------
    // Step 1: Demux
    //   bam input   → dorado emits BAM dir only (--no-emit-fastq)
    //   fastq input → dorado emits FASTQ dir only (--emit-fastq)
    // ---------------------------------------------------------------
    DORADO_DEMUX(input_ch, barcode_fasta, arrangement_toml)


    // ================================================================
    //  BAM INPUT BRANCH
    // ================================================================
    if (use_bam) {

        // -----------------------------------------------------------
        // Step 2 (BAM): Combine per-sample BAM demux dirs → per-barcode BAMs
        // -----------------------------------------------------------
        COMBINE_BARCODES_BAM(DORADO_DEMUX.out.bam_dir.collect())

        bam_barcode_ch = COMBINE_BARCODES_BAM.out.bam
                           .flatMap { bam -> ( bam in List ) ? bam : [bam] }
                           .filter { bam -> bam.name.endsWith('.bam') }
                           .map { bam -> tuple(bam.baseName, bam) }
        bam_barcode_ch.view()

        // -----------------------------------------------------------
        // Step 3 (BAM): Convert each per-barcode demuxed BAM → FASTQ
        // -----------------------------------------------------------
        BAM_TO_FASTQ(bam_barcode_ch)

        // -----------------------------------------------------------
        // Step 4 (BAM): Cutadapt filter (length + residual ME/P5) on the converted FASTQ
        // -----------------------------------------------------------
        CUTADAPT_FILTER(BAM_TO_FASTQ.out.fastq)

        base_trimmed_ch = CUTADAPT_FILTER.out.fq
                          .flatMap { it -> ( it in List ) ? it : [it] }
                          .filter { fq -> !fq.name.contains('tagged') && fq.size() > 20 }

        trimmed_ch = base_trimmed_ch
                      .map { fq -> tuple(fq.baseName.replace('.seqWell.fastq',''), fq) }

        trimmed_ch_for_nanostat = base_trimmed_ch
                      .map { fq -> tuple(fq.baseName.replace('.fastq',''), fq) }

        // -----------------------------------------------------------
        // Step 5 (BAM): Filter demux-BAM by cutadapt-FASTQ read IDs
        // -----------------------------------------------------------
        bam_fastq_ch = bam_barcode_ch.join(trimmed_ch, by: 0)

        FILTER_BAM_BY_FASTQ(bam_fastq_ch)

        demuxed_ch = trimmed_ch_for_nanostat

    // ================================================================
    //  FASTQ INPUT BRANCH
    // ================================================================
    } else {

        // -----------------------------------------------------------
        // Step 2 (FASTQ): Extract FASTQ headers BEFORE demuxing
        // -----------------------------------------------------------
        EXTRACT_HEADER(input_ch)
        merged_tags = EXTRACT_HEADER.out.collect()

        // -----------------------------------------------------------
        // Step 3 (FASTQ): Combine per-sample FASTQ demux dirs → per-barcode FASTQs
        // -----------------------------------------------------------
        COMBINE_BARCODES(DORADO_DEMUX.out.fastq_dir.collect())

        fastq_barcode_ch = COMBINE_BARCODES.out.fastq
                             .flatMap { it -> ( it in List ) ? it : [it] }
                             .map { fq -> tuple(fq.baseName.replace(".fastq", ""), fq) }

        // -----------------------------------------------------------
        // Step 4 (FASTQ): Restore original header tags into demuxed FASTQs
        // -----------------------------------------------------------
        REHEADER_READS(fastq_barcode_ch, merged_tags)

        // -----------------------------------------------------------
        // Step 5 (FASTQ): Cutadapt filter (length + residual ME/P5) on reheadered FASTQ
        // -----------------------------------------------------------
        CUTADAPT_FILTER(REHEADER_READS.out.fq)

        trimmed_ch = CUTADAPT_FILTER.out.fq
                       .flatMap { it ->  ( it in List ) ? it : [it] }
                       .map { fq -> tuple(fq.baseName.replace(".fastq", ""), fq) }

        demuxed_ch = trimmed_ch
    }


    // ---------------------------------------------------------------
    // Step 6: Downstream QC — runs on filtered FASTQ (both branches)
    // ---------------------------------------------------------------
    DEMUX_SUMMARIZE(CUTADAPT_FILTER.out.fq.collect())

    valid_ids_ch = DEMUX_SUMMARIZE.out
                    .splitCsv()
                    .filter { row ->
                        row[0].startsWith("barcode") || row[0] == "unknown"
                    }
                    .map { row -> tuple(row[0].trim(), true) }

    filtered_ch = demuxed_ch
                    .join(valid_ids_ch, by: 0)
                    .map { it -> tuple(it[0], it[1]) }

    READ_LENGTH(filtered_ch)
    NANOSTAT(filtered_ch)
    MULTIQC(NANOSTAT.out.collect())
}
