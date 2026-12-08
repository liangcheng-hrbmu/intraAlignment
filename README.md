# intraAlignment

`intraAlignment` is a command-line workflow for profiling intracellular or host-unmapped microbial reads from single-cell and spatial transcriptomics data. It extracts host-unmapped reads from upstream alignment outputs, assigns microbial taxonomy using either Kraken2/Bracken or BLASTN, and generates a per-cell microbial abundance matrix in MetaPhlAn-style (`mpa`) format for downstream integration with host transcriptomes, for example through the companion R package [`intraMisc`](https://github.com/liangcheng-hrbmu/intraMisc).

The workflow currently supports data generated from:

- **10x Genomics** single-cell RNA-seq or Visium/Spatial outputs from Cell Ranger or Space Ranger.
- **DNBelab C4** outputs from DNBC4 tools.
- **MobiDrop** outputs containing a sorted alignment BAM file.

---

## Table of contents

- [Overview](#overview)
- [Workflow summary](#workflow-summary)
- [Input requirements](#input-requirements)
- [Output files](#output-files)
- [Installation](#installation)
- [Reference database preparation](#reference-database-preparation)
- [Quick start](#quick-start)
- [Command-line options](#command-line-options)
- [Detailed examples](#detailed-examples)
- [Recommended workflow](#recommended-workflow)
- [Resuming and cleaning runs](#resuming-and-cleaning-runs)
- [Troubleshooting](#troubleshooting)
- [Citation and acknowledgements](#citation-and-acknowledgements)
- [License](#license)

---

## Overview

Single-cell and spatial transcriptomic libraries can contain reads that do not align to the host genome. `intraAlignment` uses these host-unmapped reads to infer putative intracellular or sample-associated microbial signals at single-cell or spot resolution.

The main tasks performed by the pipeline are:

1. Extract host-unmapped reads from upstream transcriptomic alignment results.
2. Preserve cell barcode (`CB`) and UMI (`UB`) information in read names.
3. Align or classify host-unmapped reads against a microbial reference database.
4. Split global microbial classification output by cell barcode.
5. Deduplicate reads at the UMI level within each cell.
6. Generate single-cell Kraken reports and Bracken abundance estimates, or BLAST-derived taxonomic matrices.
7. Export a combined cell-by-taxon microbial count matrix.

The final output can be imported by `intraMisc::read_Microbe()` or `intraMisc::read_intraMisc()` for joint host-microbe analysis.

---

## Workflow summary

### Kraken2/Bracken mode

```text
Cell Ranger / Space Ranger / DNBC4 / MobiDrop output
        |
        | extract unmapped reads with cell barcode and UMI
        v
possorted_genome_bam_unmapped_noHost.fastq
        |
        | kraken2 classification
        v
unmapped_noHost_kraken2.output + kraken.report.txt
        |
        | keep filtered cell barcodes and classified non-human reads
        v
unmapped_noHost_kraken2_filtered.output
        |
        | split by cell barcode and deduplicate by UMI
        v
singleCell_kraken_output/*.output
        |
        | build per-cell Kraken report
        v
singleCell_kraken_report/*.kraken.report.txt
        |
        | Bracken species-level abundance estimation
        v
singleCell_bracken_report/*.bracken.report.txt
        |
        | convert to mpa format and combine cells
        v
combinedMpa.kraken2.txt.gz
```

### BLAST mode

```text
Cell Ranger / Space Ranger / DNBC4 output
        |
        | extract unmapped reads with cell barcode and UMI
        v
possorted_genome_bam_unmapped_noHost.fasta
        |
        | blastn against nt
        v
unmapped_noHost_blast.tsv
        |
        | barcode/UMI-aware taxon assignment
        v
unmapped_noHost_blast_matrix.tsv.gz
        |
        | taxid to lineage conversion using taxonkit
        v
combinedMpa.blast.txt.gz
```

---

## Input requirements

### 10x Genomics / Cell Ranger / Space Ranger

For the default `10x` mode, provide the `outs` directory from Cell Ranger or Space Ranger:

```text
<sample>/outs/
├── possorted_genome_bam.bam
└── filtered_feature_bc_matrix/
    ├── barcodes.tsv.gz
    ├── features.tsv.gz
    └── matrix.mtx.gz
```

The BAM file must contain cell barcode (`CB:Z:`) and UMI (`UB:Z:`) tags. These are used to assign microbial reads back to individual cells or spots.

### DNBelab C4

For `c4` mode, the C4 output path must contain:

```text
<c4_output_path>/
├── 01.data/
│   └── Unmapped.out.mate1
└── output/
    ├── filtered_feature_bc_matrix/
    │   └── barcodes.tsv.gz
    └── singlecell.csv
```

In addition, the original cDNA R1 FASTQ file is required. Its filename should contain `cDNA_R1`.

### MobiDrop

For `mobi` mode, the pipeline expects a sorted BAM file named:

```text
<mobi_sample_name>_Aligned.sort.bam
```

inside the directory supplied through `--rgPath`. The cell-gene matrix directory is expected to be named:

```text
filtered_cell_gene_matrix
```

---

## Output files

The pipeline writes results under:

```text
<outs>/intraAlignment/<method>/
```

where `<method>` is either `kraken2` or `blast`.

### Important Kraken2 outputs

| File or directory | Description |
|---|---|
| `possorted_genome_bam_unmapped_noHost.fastq` | Extracted host-unmapped reads with cell barcode and UMI information in read IDs. |
| `kraken.report.txt` | Global Kraken2 report for all extracted unmapped reads. |
| `unmapped_noHost_kraken2.output` | Raw Kraken2 classification output. |
| `unmapped_noHost_kraken2_filtered.output` | Kraken2 output restricted to filtered cell barcodes and classified non-human reads. |
| `singleCell_kraken_output/` | Per-cell Kraken2 output files after barcode splitting and UMI deduplication. |
| `singleCell_kraken_report/` | Per-cell Kraken-style reports. |
| `singleCell_bracken_report/` | Per-cell Bracken reports. |
| `singleCell_bracken_result/` | Per-cell Bracken species result tables. |
| `singleCell_mpa_report/` | Per-cell MetaPhlAn-style reports. |
| `combinedMpa.kraken2.txt.gz` | Final cell-by-taxon count matrix in mpa format. This is the main output for downstream analysis. |
| `intraAlignment.log` | JSON step log used for resuming completed runs. |

### Important BLAST outputs

| File | Description |
|---|---|
| `possorted_genome_bam_unmapped_noHost.fasta` | Extracted host-unmapped sequences in FASTA format. |
| `unmapped_noHost_blast.tsv` | BLASTN tabular result. |
| `unmapped_noHost_blast_matrix.tsv.gz` | Cell-by-taxid count matrix before lineage conversion. |
| `unmapped_noHost_blast_matrix.mpa.tsv` | Cell-by-lineage matrix in mpa-like format before final filtering. |
| `combinedMpa.blast.txt.gz` | Final BLAST-derived cell-by-taxon matrix. |

---

## Installation

### Option 1: Conda environment

```bash
git clone https://github.com/liangcheng-hrbmu/intraAlignment.git
cd intraAlignment
conda env create -f intraAlignment.yaml
conda activate intraAlignment
```

The bundled environment file contains the core dependencies:

```yaml
name: intraAlignment
channels:
  - bioconda
  - conda-forge
  - defaults
dependencies:
  - blast
  - bracken=2.9=py310h0dbaff4_0
  - kraken2=2.1.3=pl5321hdcf5f25_0
  - python=3.10.11=h7a1cb2a_2
  - samtools
  - taxonkit
  - pandas
  - tqdm
  - colorama
```

For DNBelab C4 mode, `seqkit` is also required by the current implementation:

```bash
conda install -c bioconda seqkit
```

### Option 2: Docker

```bash
docker pull ghcr.io/liangcheng-hrbmu/intra_alignment:latest
```

Run the container with both data and reference database paths mounted:

```bash
docker run -it --name intraAlignment \
  -v /path/to/data:/path/to/data \
  -v /path/to/ref_db:/path/to/ref_db \
  ghcr.io/liangcheng-hrbmu/intra_alignment:latest
```

---

## Reference database preparation

`intraAlignment` supports two microbial assignment backends: Kraken2/Bracken and BLASTN.

### Kraken2/Bracken database

Download or build a Kraken2 database. Public Kraken2 indexes are available from:

- <https://benlangmead.github.io/aws-indexes/k2>

Example using the standard database:

```bash
mkdir -p /path/to/ref_db
cd /path/to/ref_db
wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_20250402.tar.gz
mkdir -p k2_standard_20250402
tar -zxvf k2_standard_20250402.tar.gz -C k2_standard_20250402
```

The current pipeline expects the Kraken2 database directory to contain Kraken2 index files and a taxonomy table named:

```text
ktaxonomy.tsv
```

The expected `ktaxonomy.tsv` format is tab-separated with `\t|\t` delimiters and contains taxonomic node information used to reconstruct per-cell Kraken reports:

```text
taxid    |    parent_taxid    |    rank    |    level_number    |    name
```

If your Kraken2 database does not include `ktaxonomy.tsv`, generate or copy a compatible taxonomy table before running the pipeline.

### Bracken database files

Bracken requires database files compatible with the selected read length. If you build your own Kraken2 database, run `bracken-build` as appropriate for your sequencing read length.

Example:

```bash
bracken-build -d /path/to/k2_database -t 24 -k 35 -l 100
```

Adjust `-l` to the read length of the extracted unmapped reads.

### BLAST nt database

Install NCBI BLAST+ tools and download the `nt` database:

```bash
mkdir -p /path/to/blast_db
cd /path/to/blast_db
update_blastdb.pl --passive --decompress nt
```

For BLAST mode, the database directory should contain files such as:

```text
nt.000.nsq
nt.000.nhr
nt.000.nin
```

The same directory is also used by `taxonkit`, so it should contain NCBI taxonomy dump files such as:

```text
names.dmp
nodes.dmp
```

---

## Quick start

### 10x data with Kraken2

```bash
python /path/to/intraAlignment.py \
  --platform 10x \
  --rgPath /path/to/cellranger_or_spaceranger/outs \
  --method kraken2 \
  --dbPath /path/to/k2_standard_20250402 \
  --kThread 24 \
  --sThread 20
```

### 10x data with BLASTN

```bash
python /path/to/intraAlignment.py \
  --platform 10x \
  --rgPath /path/to/cellranger_or_spaceranger/outs \
  --method blast \
  --dbPath /path/to/blast_db \
  --bThread 24
```

The main downstream output will be one of:

```text
/path/to/outs/intraAlignment/kraken2/combinedMpa.kraken2.txt.gz
/path/to/outs/intraAlignment/blast/combinedMpa.blast.txt.gz
```

---

## Command-line options

| Option | Default | Description |
|---|---:|---|
| `-rp`, `--rgPath` | required for 10x/MobiDrop | Path to the `outs` directory generated by Cell Ranger or Space Ranger, or the corresponding MobiDrop output directory. |
| `-method`, `--method` | `kraken2` | Microbial assignment backend. Choices: `kraken2`, `blast`. |
| `-p`, `--platform` | `10x` | Sequencing/platform type. Choices: `10x`, `c4`, `mobi`. |
| `-c4_o`, `--c4_output_path` | `None` | DNBelab C4 output path. Required when `--platform c4`. Must contain `01.data` and `output`. |
| `-c4_r1`, `--c4_cdna_r1` | `None` | Absolute path to C4 cDNA R1 FASTQ. Required when `--platform c4`. Filename should contain `cDNA_R1`. |
| `-mobi_sp`, `--mobi_sample_name` | `None` | MobiDrop sample name. Required when `--platform mobi`. Used to locate `<sample>_Aligned.sort.bam`. |
| `-db`, `--dbPath` | required | Kraken2 database path for `kraken2` mode, or BLAST/taxonkit database path for `blast` mode. |
| `-kt`, `--kThread` | `24` | Number of threads used by Kraken2. |
| `-st`, `--sThread` | `20` | Number of worker processes used for per-cell report generation and conversion. |
| `-bt`, `--bThread` | `24` | Number of threads used by BLASTN. |
| `-test`, `--test_mode` | `False` | Test mode. Skips computationally expensive alignment/classification steps. |
| `-clean`, `--clean_mode` | `False` | Remove intermediate files and keep the main combined result. |

---

## Detailed examples

### 1. 10x single-cell RNA-seq using Kraken2/Bracken

```bash
conda activate intraAlignment

python /path/to/intraAlignment.py \
  -p 10x \
  -rp /data/project/sample01/outs \
  -method kraken2 \
  -db /ref/k2_standard_20250402 \
  -kt 32 \
  -st 24
```

Expected final output:

```text
/data/project/sample01/outs/intraAlignment/kraken2/combinedMpa.kraken2.txt.gz
```

### 2. Spatial transcriptomics using Kraken2/Bracken

Space Ranger output has a similar `outs` structure and can be processed with the same 10x mode:

```bash
python /path/to/intraAlignment.py \
  -p 10x \
  -rp /data/spatial/sample01/outs \
  -method kraken2 \
  -db /ref/k2_standard_20250402
```

### 3. DNBelab C4 data using Kraken2/Bracken

```bash
python /path/to/intraAlignment.py \
  -p c4 \
  -c4_o /data/c4/sample01/dnbc4tools/outs \
  -c4_r1 /data/c4/sample01/sample01_cDNA_R1.fq.gz \
  -method kraken2 \
  -db /ref/k2_standard_20250402 \
  -kt 32 \
  -st 24
```

### 4. 10x data using BLASTN

```bash
python /path/to/intraAlignment.py \
  -p 10x \
  -rp /data/project/sample01/outs \
  -method blast \
  -db /ref/blast_nt_taxonomy \
  -bt 32
```

Expected final output:

```text
/data/project/sample01/outs/intraAlignment/blast/combinedMpa.blast.txt.gz
```

### 5. MobiDrop data

```bash
python /path/to/intraAlignment.py \
  -p mobi \
  -rp /data/mobidrop/sample01/output \
  -mobi_sp sample01 \
  -method kraken2 \
  -db /ref/k2_standard_20250402
```

The pipeline will look for:

```text
/data/mobidrop/sample01/output/sample01_Aligned.sort.bam
```

---

## Recommended workflow

1. Process raw single-cell or spatial transcriptomic reads with the standard host pipeline:
   - Cell Ranger for 10x scRNA-seq.
   - Space Ranger for 10x Visium/spatial data.
   - DNBC4 tools for DNBelab C4 data.
   - MobiDrop alignment workflow for MobiDrop data.
2. Confirm that filtered cell barcodes are present.
3. Run `intraAlignment` on each sample independently.
4. Import host and microbe data with `intraMisc`:

```r
library(intraMisc)

outs <- c(
  sample01 = "/data/project/sample01/outs",
  sample02 = "/data/project/sample02/outs"
)

obj <- read_intraMisc(outs, data.type = "sc", align.method = "kraken2")
```

5. Continue with host transcriptome analysis, microbial diversity analysis, taxonomic visualization, host-microbe correlation analysis, or trajectory analysis.

---

## Resuming and cleaning runs

`intraAlignment` writes a step log to:

```text
<outs>/intraAlignment/intraAlignment.log
```

When the pipeline is re-run, completed steps recorded in this log are skipped. This allows partially completed runs to resume without repeating earlier steps.

Use `--clean_mode` to remove intermediate files after successful completion:

```bash
python /path/to/intraAlignment.py \
  -rp /data/project/sample01/outs \
  -db /ref/k2_standard_20250402 \
  -clean
```

In Kraken2 mode, clean mode keeps the combined result and removes large intermediate folders such as per-cell Kraken outputs and per-cell Bracken reports.

---

## Troubleshooting

### `SoftwareNotFoundError`

Make sure the environment is activated and required executables are available:

```bash
which samtools
which kraken2
which bracken
which blastn
which taxonkit
```

For C4 mode, also check:

```bash
which seqkit
```

### `DataNotFoundError: possorted_genome_bam.bam does not exist`

Check that `--rgPath` points to the `outs` directory, not the sample root directory.

Correct:

```bash
-rp /data/sample01/outs
```

Incorrect:

```bash
-rp /data/sample01
```

### Kraken2 database error

The pipeline checks for `ktaxonomy.tsv` and Kraken2 `.k2d` files in the database path. Confirm that the path is the actual Kraken2 database directory:

```bash
ls /path/to/k2_database
```

Expected files include:

```text
hash.k2d
opts.k2d
taxo.k2d
ktaxonomy.tsv
```

### BLAST database error

The BLAST database directory should contain both BLAST nt files and NCBI taxonomy files:

```text
nt.000.nsq
names.dmp
nodes.dmp
```

### Very large output folders

Per-cell Kraken and Bracken reports can be large. Use `--clean_mode` after confirming that `combinedMpa.kraken2.txt.gz` was generated successfully.

### Biological interpretation

The output matrix contains putative microbial signals inferred from host-unmapped reads. These results should be interpreted carefully because ambient RNA, barcode swapping, index hopping, reagent contamination, host read misalignment, and database errors can all contribute to apparent microbial signal. Include negative controls, contamination filtering, and orthogonal validation whenever possible.

---

## Citation and acknowledgements

Parts of the Kraken report conversion logic are based on concepts from KrakenTools, including per-read taxonomic report reconstruction and MetaPhlAn-style report conversion.

If you use this workflow, please cite the relevant tools used in your analysis, including:

- Kraken2
- Bracken
- BLAST+
- Samtools
- TaxonKit
- Cell Ranger, Space Ranger, DNBC4 tools, or other upstream alignment software as appropriate

---

## License

This project is distributed under the terms described in the [`LICENSE`](LICENSE) file.
