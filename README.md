# CRISPR Off-Target Editing Quantification

A Python pipeline for detecting and quantifying off-target CRISPR editing events from amplicon sequencing data. This project analyzes Cas9-treated and control samples to identify indels characteristic of CRISPR-induced double-strand breaks repaired by NHEJ (Non-Homologous End Joining).

## Key Features

- **Sensitive detection**: Identifies low-frequency editing events
- **Robust alignment**: Uses Needleman-Wunsch algorithm optimized for indel detection
- **Editing classification**: Categorizes reads as Unedited, NHEJ-edited, or Other
- **Detailed reporting**: Generates per-sample and aggregated results with visualizations
- **Quality control**: Works with fastp-preprocessed reads; includes a utility to repair
  FASTQ records whose quality string is longer than the read sequence

## Installation

### Requirements

* Python 3.7+
* fastp: (optional, for read quality trimming prior to running the pipeline)
* numpy: Numerical operations
* pandas: Data manipulation and analysis
* matplotlib: Visualization
* openpyxl: Excel file writing
* biopython: Sequence alignment and FASTA parsing

### Setup

```bash
# Clone the repository
git clone https://github.com/natepalmer/CRISPR-ampseq.git
cd CRISPR-ampseq

# Install Python dependencies
pip install -r requirements.txt

# Optional: Install fastp for QC
# See: https://github.com/OpenGene/fastp
```

## Usage

### Input Data

The pipeline requires:

1. FASTQ files: Raw or preprocessed amplicon sequencing reads
2. Reference FASTA file containing:
   * Reference amplicon sequence (header: >Reference)
   * gRNA spacer sequence (header: >Spacer)

### Running the Analysis

Basic command:

```bash
python src/main.py --input-dir <fastq_directory> --reference <reference_file>
```
Command-line options:

| Option | Description |
| --- | --- |
| `--input-dir <directory>` | Directory containing FASTQ files (required) |
| `--reference <file>` | Reference FASTA file (required) |
| `--pattern <glob>` | File pattern to match (default: `*.fq`) |
| `--window-size <int>` | Alignment window half-width around the cut site, in bp (default: 20, i.e. +/- 20 bp) |
| `--results-dir <directory>` | Output directory (default: `results`) |

Example:
```bash
python src/main.py --input-dir data/fastq --reference data/reference_sequences.fa
```

Sample files are grouped for plotting by filename: names containing `treated` or
`control` are collected into the corresponding indel distribution plot.

### FASTQ preprocessing

If a FASTQ file has quality strings longer than their read sequences, repair it first:

```bash
python src/quality_trim_preprocess.py <input.fq> <output.fq>
```

## Output

Results are written to the results/ directory (or as specified by --results-dir):

### Per-Sample Outputs (results/{sample_name}/)

* all_alignments.xlsx: All unique alignments across the full amplicon
* windowed_alignments.xlsx: Unique alignments within the quantification window
* classifications.csv: Read counts by classification category

### Aggregated Outputs (results/)

* alignments_all_samples.xlsx: Combined alignment counts from all samples
* classifications_all_samples.csv: Classification summaries across samples
* indel_rates_all_samples.csv: NHEJ editing rates per sample
* control_indel_distributions.png: Indel distributions for control samples
* treated_indel_distributions.png: Indel distributions for treated samples

## Analysis Workflow

1. Load reference sequences: Parse reference amplicon and gRNA spacer
2. Determine cut site: Calculate SpCas9 cut position (3 bp upstream of PAM)
3. Align reads: Needleman-Wunsch global alignment with parameters optimized for indels
4. Extract quantification window: Focus analysis on ±`--window-size` bp (default 20) around the cut site
5. Classify alignments:
    * Unedited: Perfect match to reference
    * NHEJ edited: Indels within ±2bp of cut site
    * Other: Substitutions, or indels farther than 2bp from the cut site
6. Generate reports: Per-sample and aggregated statistics with visualizations

### Cut Site Determination

The SpCas9 blunt cut falls between the 3rd and 4th bp upstream of the PAM:
```
TCCAGCACCTCTGAGCAC / AGT NGG
                   ^         (blunt cut, 3 bp upstream of the PAM)
```
This assumes a gapless alignment between the cut site and the PAM, which is
required for Cas9 activity.

## Results Interpretation

* NHEJ indel rate: Primary metric for CRISPR editing frequency
* Background rate: Control samples establish baseline sequencing error/natural variation
* Editing enrichment: Difference between treated and control groups indicates off-target activity

## Project Structure
```
CRISPR-ampseq/
├── README.md                       # This file
├── requirements.txt                # Python dependencies
└── src/                            # Source code
    ├── main.py                     # Main analysis pipeline
    └── quality_trim_preprocess.py  # FASTQ preprocessing utility
```

## Algorithm Details

### Alignment Parameters

The pipeline uses Needleman-Wunsch global alignment with parameters optimized for amplicon sequencing:

* Match score: +1
* Mismatch score: -0.8
* Gap opening penalty: -5
* Gap extension penalty: -0.2
* Query end gap score: 0 (reads shorter than the amplicon are not penalized for
  unaligned reference ends)

### Alignment Selection

When multiple equally-scoring alignments exist, the algorithm selects the alignment with edits closest to the predicted cut site (biologically most likely to be CRISPR-induced).

## Limitations

* Optimized for SpCas9 NHEJ editing detection
* Substitutions near the cut site are not included in editing rates (may slightly underestimate true editing)
* Assumes single cut site per amplicon
* Designed for amplicon sequencing, not genome-wide off-target detection
