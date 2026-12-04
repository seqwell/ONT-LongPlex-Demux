---
output:
  html_document: default
  word_document: default
---
# nextflow-ont-LongPlex-demux


[![Nextflow Workflow Tests](https://github.com/seqwell/ONT-Pacbio-Demux/actions/workflows/nextflow-ci.yml/badge.svg?branch=main)](https://github.com/seqwell/ONT-Pacbio-Demux/actions/workflows/nextflow-ci.yml?query=branch%3Amain)
[![Nextflow](https://img.shields.io/badge/Nextflow_DSL2-%3E%3D22.04.5%20%26%20%3C%3D25.10.4-blue.svg)](https://www.nextflow.io/)



This Nextflow pipeline demultiplexes 96-well LongPlex data run on Oxford Nanopore Technologies (ONT) machines using Dorado. It accepts either **BAM** or **FASTQ** input and follows a branching processing strategy depending on input type, producing cleaned **FASTQ** output files (and filtered **BAM** output for BAM input) with QC reports.

## Pipeline Overview

The pipeline splits into two branches after the input type is determined:

```
                        ┌─────────────────────────────────────────────┐
                        │              BAM INPUT BRANCH               │
                        │                                             │
  *.bam files ─────────→│ BAM_TO_FASTQ  (for ME check, optional)      │
                        │        ↓                                    │
                        │ CHECK_ME_BBDUK  (ME filter, optional)       │
                        │        ↓                                    │
                        │ NANOFILT  (quality filter, optional)        │
                        │        ↓                                    │
                        │ FILTER_BAM_BY_FASTQ  (retain passing        │
                        │   read IDs in raw BAM, optional)            │
                        │        ↓                                    │
                        │ DORADO_DEMUX (--no-emit-fastq)              │
                        │        ↓                                    │
                        │ COMBINE_BARCODES_BAM                        │
                        │        ↓                                    │
                        │  BAM_TO_FASTQ  (samtools)                   │
                        │        ↓                                    │
                        │  CUTADAPT_FILTER                            │
                        │        ↓                                    │
                        │  FILTER_BAM_BY_FASTQ  (samtools)            │
                        │  (subset demux BAM by filtered FASTQ IDs)   │
                        │        ↓                                    │
                        │  FASTQ + filtered BAM outputs               │
                        └─────────────────────────────────────────────┘

                        ┌─────────────────────────────────────────────┐
                        │             FASTQ INPUT BRANCH              │
                        │                                             │
  *.fastq.gz files ────→ CHECK_ME_BBDUK  (ME filter, optional)        │
                        │        ↓                                    │
                        │  NANOFILT  (quality filter, optional)       │
                        │        ↓                                    │
                        │  EXTRACT_HEADER  (awk → uuid_tags.tsv)      │
                        │        ↓                                    │
                        │  DORADO_DEMUX (--emit-fastq)                │
                        │        ↓                                    │
                        │  COMBINE_BARCODES                           │
                        │        ↓                                    │
                        │  REHEADER_READS (restore original ONT tags) │
                        │        ↓                                    │
                        │  CUTADAPT_FILTER                            │
                        │        ↓                                    │
                        │  FASTQ outputs only (no BAM created)        │
                        └─────────────────────────────────────────────┘

                        ┌─────────────────────────────────────────────┐
                        │        SHARED DOWNSTREAM QC (both branches) │
                        │                                             │
                        │  DEMUX_SUMMARIZE → READ_LENGTH → NANOSTAT   │
                        │                                    ↓        │
                        │                                 MULTIQC     │
                        └─────────────────────────────────────────────┘
```

### BAM Input Steps

1. **ME Adapter Pre-filter (BAM)**:
   - **BAM_TO_FASTQ** (for bbduk): Converts the raw input BAM to FASTQ so reads can be checked by the ME and/or quality filters. Runs only when `--me_filter true` or `--quality_filter true`; skipped when both are off (the default).
   - **CHECK_ME_BBDUK** (optional, off by default): Runs BBDuk on the raw FASTQ to identify reads containing the 19 bp ME (Mosaic End) sequence `AGATGTGTATAAGAGACAG`, allowing up to **3 mismatches** by default (`k=19`, `hdist=3`). Only matched reads are carried forward. Turn on with `--me_filter true` (see [Filter settings](#filter-settings)).
   - **NANOFILT** (optional, off by default): Keeps reads with a mean read quality of **Q9 or higher** by default (`NanoFilt -q 9`). Turn on with `--quality_filter true`.
   - **FILTER_BAM_BY_FASTQ** (for bbduk): Filters the raw input BAM to retain only the read IDs that passed the filters above. The filtered BAM is the input to all downstream steps.
   - With both filters off (the default), the raw input BAM goes straight to DORADO_DEMUX and the BAM_TO_FASTQ / FILTER_BAM_BY_FASTQ pre-filter steps are skipped.

2. **DORADO_DEMUX** (BAM mode): Demultiplexes the ME-filtered input BAM using Dorado with the custom seqWell LongPlex 96-barcode kit (`--kit-name sw`, see [Barcode arrangement](#barcode-arrangement)). A read is assigned to a sample when its barcode is found at **either end** of the read (i7 at one end or i5 at the other); both ends are not required. Emits per-sample BAM directories (no FASTQ).

3. **COMBINE_BARCODES_BAM**: Merges per-barcode BAM files from multiple demux directories into one BAM per barcode.

4. **BAM_TO_FASTQ**: Converts each per-barcode demuxed BAM to FASTQ using samtools. This FASTQ is used as input to Cutadapt. No header extraction step is needed for BAM input.

5. **CUTADAPT_FILTER**: Filters the converted FASTQ; no bases are trimmed. Dorado has already trimmed the barcode and its linker+ME flank at the end(s) where it found them.
   - Step 1: Removes reads shorter than `--length_filter` (default 150 bp).
   - Step 2: Reads that still contain ME or P5, in either orientation, anywhere in the read (up to `--error_rate`), are written to `.ME.tagged.fastq.gz` and removed from the final output. Most of these are chimeras, whose second molecule would otherwise be counted under the wrong barcode. Clean reads go to `.seqWell.fastq.gz`.
   - Step 3: Output files with no reads are not written.

6. **FILTER_BAM_BY_FASTQ**: Subsets the demux BAM to retain only reads whose names appear in the filtered FASTQ. This propagates the cutadapt length and ME/P5 filtering back onto the BAM. Keys are matched on bare barcode ID (e.g. `barcode001`).

### FASTQ Input Steps

1. **ME Adapter Pre-filter (FASTQ)**:
   - **CHECK_ME_BBDUK** (optional, off by default): Runs BBDuk on the raw input FASTQ to identify reads containing the 19 bp ME (Mosaic End) sequence `AGATGTGTATAAGAGACAG`, allowing up to **3 mismatches** by default (`k=19`, `hdist=3`). Only matched reads are carried forward. Turn on with `--me_filter true` (see [Filter settings](#filter-settings)).
   - **NANOFILT** (optional, off by default): Keeps reads with a mean read quality of **Q9 or higher** by default (`NanoFilt -q 9`). Turn on with `--quality_filter true`.
   - The output of the last filter that runs (or the raw input FASTQ, if both are off, the default) is the input to all downstream steps.

2. **EXTRACT_HEADER**: Extracts FASTQ header fields (`runid`, `ch`, `start_time`, `basecall_model_version_id`, etc.) using awk **before** demultiplexing. Writes a UUID-keyed TSV lookup used by REHEADER_READS to restore original headers after demux.

3. **DORADO_DEMUX** (FASTQ mode): Demultiplexes the ME-filtered, quality-filtered input FASTQs using Dorado with the custom seqWell LongPlex 96-barcode kit (`--kit-name sw`, see [Barcode arrangement](#barcode-arrangement)). As in BAM mode, a barcode at **either end** of the read is enough to assign it. Emits per-sample FASTQ directories (`--emit-fastq`).

4. **COMBINE_BARCODES**: Merges per-barcode FASTQ files from multiple demux directories into one FASTQ per barcode.

5. **REHEADER_READS**: Restores original ONT read header metadata to each per-barcode FASTQ by joining on read UUID against the TSV from EXTRACT_HEADER.

6. **CUTADAPT_FILTER**: Length and residual ME/P5 filtering on the reheadered FASTQ (same logic as the BAM branch). No BAM files are created for FASTQ input.

### Shared Downstream QC (Both Branches)

7. **DEMUX_SUMMARIZE**: Generates a per-barcode read count summary CSV from the filtered FASTQs. Only barcodes matching `barcode*` or `unknown` are passed forward.

8. **READ_LENGTH**: Calculates and plots read length distributions per barcode.

9. **NANOSTAT**: Produces detailed per-sample sequencing statistics.

10. **MULTIQC**: Aggregates NanoStat results into a single interactive HTML report.


<img src="assets/dorado_ont_workflow.png" alt="96-well ONT PacBio Dorado demux Workflow" width="70%">


## Barcode arrangement

LongPlex libraries are dual-indexed: each molecule carries an i7 barcode at one end and an i5 barcode at the other. The custom Dorado kit is defined by two files in `assets/`:

- `arrangement.toml`: the kit layout (`name = "sw"`)
- `barcodes.96.fa`: the barcode sequences
  - `sw-i7-BC001`–`sw-i7-BC096`: i7 barcodes (10 bp)
  - `sw-i5-BC001`–`sw-i5-BC096`: i5 barcodes (10 bp)

Each sample has a matched i7/i5 pair with the same number. For example, sample 001 uses `sw-i7-BC001` and `sw-i5-BC001`. Dorado assigns a read to sample 001 if it finds either of these barcodes, and the reads are written to `barcode001`.

| Sample | i7 barcode | i5 barcode | Output |
|---|---|---|---|
| 001 | `sw-i7-BC001` | `sw-i5-BC001` | `barcode001` |
| 002 | `sw-i7-BC002` | `sw-i5-BC002` | `barcode002` |
| … | … | … | … |
| 096 | `sw-i7-BC096` | `sw-i5-BC096` | `barcode096` |

Each barcode is located by its flanking sequence, read from the barcode inward toward the insert:

| End | Structure |
|---|---|
| i7 | `[i7 10bp][GTCTCGTGGGCTCGG][AGATGTGTATAAGAGACAG][insert]` |
| i5 | `[i5 10bp][TCGTCGGCAGCGTC][AGATGTGTATAAGAGACAG][insert]` |

A molecule can be read from either end. Dorado checks each barcode as written at the start of the read and as its reverse complement at the end of the read, so no reverse-complement entries are needed in the TOML or barcode FASTA.

**Either-end assignment.** A read is classified when Dorado finds a confident barcode at **either** end. If both ends are found, the better-matching end decides. Because i7 #N and i5 #N belong to the same sample, either end alone is enough to identify it. This also keeps reads that lost one end to truncation or low-quality basecalls, which are common in ONT data.

> Requiring a barcode match at both ends is not currently supported; it may be added as an option in a future release.


## Filter settings

| Step | Tool | Setting | What it does |
|---|---|---|---|
| ME pre-filter (optional) | BBDuk (`CHECK_ME_BBDUK`) | `--me_filter` (default `false`), `--me_hdist` (default `3`); fixed `k=19`, `maskmiddle=f` | Keeps reads containing the full 19 bp ME (`AGATGTGTATAAGAGACAG`) with up to `me_hdist` mismatches, in either orientation. Reads without ME are not library molecules and are dropped before demux. Stats are written to `<sample>.stats.<me_hdist>_error.txt`. |
| Quality filter (optional) | NanoFilt (`NANOFILT`) | `--quality_filter` (default `false`), `--min_qscore` (default `9`) | Keeps reads with mean read quality ≥ `min_qscore`. |
| Barcode assignment | Dorado (`DORADO_DEMUX`) | `max_barcode_penalty = 1`, `min_barcode_penalty_dist = 1`, `min_separation_only_dist = 2`, `midstrand_flank_score = 0.95` | A barcode within 1 edit is assigned if it beats the next-best barcode; a barcode with more errors is assigned only if it beats the next-best by at least 2 edits. Reads with a full internal linker+ME (chimeras) are left unclassified. |
| Length filter | Cutadapt (`CUTADAPT_FILTER`) step 1 | `--length_filter` (default `150`) | Drops reads shorter than the minimum length. No trimming; Dorado has already removed the barcode and its linker+ME flank. |
| Residual ME/P5 removal | Cutadapt (`CUTADAPT_FILTER`) step 2 | `--error_rate` (default `0.12`); fixed `-O 19` | Any read that still contains ME (`AGATGTGTATAAGAGACAG`) or P5 (`AATGATACGGCGACCACCGAGATCTACAC`), in either orientation and anywhere in the read, is moved to `.ME.tagged.fastq.gz` and excluded from the final output. With 0.12, up to 2 errors are allowed in a full ME and 3 in a full P5. |

The two pre-demux filters are off by default and can each be turned on (`--me_filter true`, `--quality_filter true`), and their thresholds set at run time (`--me_hdist`, `--min_qscore`). The Cutadapt minimum length and residual ME/P5 error rate are set with `--length_filter` and `--error_rate`. The Dorado settings are fixed in `assets/arrangement.toml`.


## Dependencies

- **Nextflow** ≥ 22.04.5 and <= 25.10.4
- **Docker**

### Docker Containers

| Process | Container |
|---|---|
| CHECK_ME_BBDUK | `quay.io/biocontainers/bbtools:39.01--h5c4e2a8_1` |
| DORADO_DEMUX | `ontresearch/dorado:sha9809639e07a927bcc0f584dadd5e59674cf59f3f` (dorado 2.1.1) |
| COMBINE_BARCODES | `seqwell/python:v2.1` |
| COMBINE_BARCODES_BAM | `quay.io/biocontainers/samtools:1.21--h50ea8bc_0` |
| EXTRACT_HEADER | `quay.io/biocontainers/pysam:0.22.0--py39hcada746_0` |
| REHEADER_READS | `seqwell/python:v2.1` |
| CUTADAPT_FILTER | `quay.io/biocontainers/cutadapt:5.0--py310h1fe012e_0` |
| BAM_TO_FASTQ | `quay.io/biocontainers/samtools:1.21--h50ea8bc_0` |
| FILTER_BAM_BY_FASTQ | `quay.io/biocontainers/samtools:1.21--h50ea8bc_0` |
| NANOFILT | `quay.io/biocontainers/nanofilt:2.8.0--py_0` |
| DEMUX_SUMMARIZE | `seqwell/python:v2.1` |
| READ_LENGTH | `seqwell/python:v2.1` |
| NANOSTAT | `quay.io/biocontainers/nanostat:1.6.0--pyhdfd78af_0` |
| MULTIQC | `quay.io/biocontainers/multiqc:1.25.1--pyhdfd78af_0` |

## How to Run the Pipeline

### Required Parameters

#### `--input`
Path to a directory containing input files. Must contain either `*.bam` or `*.fastq.gz` files matching the specified `--data_type`. Supports local paths and AWS S3 URIs.

#### `--data_type`
Specifies the input file format. Must be either `bam` or `fastq`.

```bash
--data_type bam      # input directory contains *.bam files
--data_type fastq    # input directory contains *.fastq.gz files
```

BAM input produces both **FASTQ and filtered BAM** outputs. FASTQ input produces **FASTQ outputs only** — no BAM files are created.

#### `--outdir`
Output directory path. Supports local paths and AWS S3 URIs.

#### `--pool_ID`
A unique identifier for the sequencing run. Used in the demux summary report filename.

#### `--barcodes`
Path to the barcode FASTA file. Defaults to `assets/barcodes.96.fa`.

#### `--arrangement_toml`
Path to the barcode arrangement TOML for Dorado. Defaults to `assets/arrangement.toml`.

#### `--length_filter`
Minimum read length to retain after trimming. Default: `150`.

#### `--error_rate`
Error rate used by **CUTADAPT_FILTER** to detect ME or P5 (either orientation) anywhere in a demuxed read; matching reads are set aside as ME-tagged. Default: `0.12`.

### Optional Filter Parameters

#### `--me_filter`
Run the BBDuk ME pre-filter (keep only reads containing the ME). Default: `false`. Use `--me_filter true` to turn it on.

#### `--me_hdist`
Maximum mismatches allowed in the 19 bp ME for the BBDuk pre-filter. Default: `3`.

#### `--quality_filter`
Run the NanoFilt quality pre-filter. Default: `false`. Use `--quality_filter true` to turn it on.

#### `--min_qscore`
Minimum mean read quality for the NanoFilt pre-filter. Default: `9`.

### Profiles

| Profile | Description |
|---|---|
| `standard` | Default. Runs locally with Docker. |
| `docker` | Explicit local Docker run. |
| `test` | Runs with built-in test data (`data_type=bam`). |
| `awsbatch` | Runs on AWS Batch. |

### Example Commands

**BAM input:**
```bash
nextflow run main.nf \
    --data_type bam \
    --input /path/to/bam/directory \
    --outdir /path/to/output \
    --pool_ID my_run \
    -resume -bg
```

**FASTQ input:**
```bash
nextflow run main.nf \
    --data_type fastq \
    --input /path/to/fastq/directory \
    --outdir /path/to/output \
    --pool_ID my_run \
    -resume -bg
```

**Turn on the pre-demux filters** (here both; each can be turned on on its own):
```bash
nextflow run main.nf \
    --data_type fastq \
    --input /path/to/fastq/directory \
    --outdir /path/to/output \
    --pool_ID my_run \
    --me_filter true \
    --quality_filter true \
    -resume -bg
```

**AWS Batch:**
```bash
nextflow run main.nf \
    -profile awsbatch \
    --data_type bam \
    --input s3://bucket/bam/ \
    --outdir s3://bucket/output/ \
    --pool_ID my_run \
    -resume -bg
```



### test run Commands

**BAM input:**
```bash
nextflow run main.nf \
    --data_type bam \
    --input "${PWD}/test_data/bam_pass/" \
    --outdir "${PWD}/bam_test_output" \
    --pool_ID test_bam \
    -resume -bg
```

**FASTQ input:**
```bash
nextflow run main.nf \
    --data_type fastq \
    --input "${PWD}/test_data/fastq_pass/" \
    --outdir "${PWD}/fastq_test_output" \
    --pool_ID test_fastq \
    -resume -bg
```



## Run Messages

The pipeline prints two summaries to the console and to `.nextflow.log`:

- **At the start:** the parameters used. That covers input, output, pool ID, barcode files, the pre-demux filters (on/off and their thresholds), the CUTADAPT_FILTER settings, the Dorado container, and the scoring values read from `arrangement.toml`. It also prints the pipeline revision, Nextflow version, profile and command line.
- **At the end:** whether the run completed or failed, start and finish times, duration and task counts. Parameters are not repeated.
  - On success, it lists where each output is (demux report, FASTQ, BAM, ME/P5-tagged reads, read-length plots, MultiQC).
  - On failure, it shows the first lines of the error, the work directory, and the command to resume with `-resume`.

Both messages are also saved, with a copy of `.nextflow.log` and Nextflow's execution report, timeline, trace and DAG, in `<outdir>/pipeline_info/`. This happens whether the run succeeds or fails.

### Reporting a problem

If a run fails or the results look wrong, zip the `pipeline_info` folder and send it to seqWell:

```bash
cd <outdir>
zip -r pipeline_info.zip pipeline_info
```

It holds the parameters, the error, the full Nextflow log and per-task details. It contains no sequencing reads.

## Expected Outputs

```
output_directory/
├── demuxed_fastq/                          # Per-barcode subdirectories
│   ├── barcode001/
│   │   └── barcode001.seqWell.fastq.gz
│   ├── barcode002/
│   │   └── barcode002.seqWell.fastq.gz
│   └── ...
├── demuxed_fastq_flat/                     # Same files in flat structure
│   ├── barcode001.seqWell.fastq.gz
│   ├── barcode002.seqWell.fastq.gz
│   └── ...
├── demuxed_bam/                            # BAM output (BAM input mode only)
│   ├── barcode001/
│   │   └── barcode001.seqWell.bam          # Demux BAM filtered by filtered FASTQ read IDs
│   ├── barcode002/
│   │   └── barcode002.seqWell.bam
│   └── ...
├── demuxed_bam_flat/                       # Same BAMs in flat structure (BAM input mode only)
│   ├── barcode001.seqWell.bam
│   ├── barcode002.seqWell.bam
│   └── ...
├── demux_summary/
│   └── <pool_ID>_demux_report.csv          # Per-barcode read counts + percentages
├── read_length/
│   ├── barcode001.seqWell.read_length_plot.png
│   ├── barcode001.seqWell.read_length_plot_weighted.png
│   └── ...
├── multiqc/
│   └── multiqc_report.html                 # Aggregated MultiQC report
├── pipeline_info/                          # Run information; send this folder when reporting a problem
│   ├── run_parameters.txt                  # Parameters used (same as the start-of-run message)
│   ├── run_summary.txt                     # End-of-run message; on failure also the full error report
│   ├── nextflow.log                        # Copy of .nextflow.log for this run
│   ├── execution_report.html               # Nextflow execution report (per-task resources)
│   ├── execution_timeline.html             # Nextflow timeline
│   ├── execution_trace.txt                 # Per-task status, exit code, time, memory
│   └── pipeline_dag.html                   # Pipeline graph
└── other/
    └── ME_tagged_fastq/
        ├── barcode001.ME.tagged.fastq.gz   # Reads with residual ME adapter (excluded)
        └── ...
```

## Notes on BAM vs FASTQ Mode

- **Both modes** can start with a BBDuk-based ME adapter pre-filter and a NanoFilt quality filter (step 1). Both are off by default; turn them on with `--me_filter true` and `--quality_filter true`. When on, only reads containing the ME (Mosaic End) adapter and passing the quality threshold are retained, so non-library reads are excluded before demultiplexing.
- **Both modes** use the same Dorado barcode arrangement and either-end barcode assignment (see [Barcode arrangement](#barcode-arrangement)).
- **BAM input** converts the raw BAM to FASTQ for ME checking, then filters the raw BAM by the matched read IDs, and passes the result through NANOFILT quality filtering before handing off to Dorado. After demux, reads are converted back to FASTQ for Cutadapt filtering, then the demux BAM is filtered again by the passing read IDs. This keeps the final BAM consistent with the FASTQ output — reads removed by Cutadapt (too short, ME-tagged) are also removed from the BAM.
- **FASTQ input** runs ME checking and NANOFILT quality filtering before demux. Read headers are extracted from the ME/quality-filtered FASTQ *before* demuxing so that original ONT metadata tags can be restored after Dorado reassigns them during demux. No BAM files are produced in this mode.
- The FASTQ-internal processing approach (converting BAM→FASTQ before Cutadapt) avoids reliance on Cutadapt's unreliable BAM support for unaligned ONT reads.
- Barcode ID matching throughout the pipeline is keyed on the bare barcode label (e.g. `barcode001`), stripped of any filename suffixes, to ensure consistent joins between modules.
