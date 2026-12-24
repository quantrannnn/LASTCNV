# LASTCNV

LASTCNV is designed for genotyping of multiallelic copy number variations (or duplications) from long-read data, using CNV positions identified by other structural variant calling tools, such as [Sniffles2](https://github.com/fritzsedlazeck/Sniffles).

LASTCNV consists of three independent modules:

1. **LASTCNV-discover:** CNV allele discovery using BAM files and LASTZ sequence alignment.
2. **LASTCNV-genotype:** CNV genotyping based on identified alleles in a population.
3. **LASTCNV-QC:** Reference-based quality control using sequence self-alignment.

## Examples of CNV Duplications

LASTCNV supports the genotyping of tandem and interspersed duplications from long-read sequencing data.

### 1. Tandem Duplication (TR)

![Tandem Duplication](images/Tandem_duplication.png)

**Figure 1.** Example of a tandem duplication.

### 2. Interspersed Duplication (IR)

![Interspersed Duplication](images/Interspersed_duplication.png)

**Figure 2.** Example of an interspersed duplication.

\---

## 1\. Installation

### Install LASTCNV

```bash
bash install.sh
source \\\\\\\~/.bashrc
export PATH="$(pwd)/bin:$PATH"
```

### Verify installation

```bash
LASTCNV-discover -h
LASTCNV-genotype -h
LASTCNV-QC -h
```

\---

## 2\. Dependencies

LASTCNV requires the following software:

* Python3
* pandas
* R
* ggplot2
* dplyr
* ggrepel
* SAMtools
* [LASTZ](https://github.com/lastz/lastz) (1.04)

Make sure SAMtools and LASTZ are available in your PATH.

\---

## Quick Start

LASTCNV provides three independent modules for allele discovery, genotyping, and reference quality control.

### Allele Discovery

Discover CNV alleles from BAM files:

```bash
LASTCNV-discover -b list\\\\\\\_bam.txt -p CNV\\\\\\\_corrected\\\\\\\_position.txt -r reference.fa
```

Use `-C` to specify the minimum duplication coverage within a single alignment required to count as one copy (default: 80).



### CNV Genotyping

Genotype CNVs using a list of available alleles in population for each SV:

```bash
LASTCNV-genotype -a alleles\\\\\\\_list.txt
```

Use `-n` to specify the minimum number of supporting reads required to flag a homozygous genotype as HIGH; otherwise it is flagged as LOW.

**Note:** LASTCNV-genotype also requires `p\\\\\\\_count\\\\\\\_table.txt` (output from LASTCNV-discover) in the current working directory.

### Reference Quality Control

Perform reference sequence self-alignment. Some duplications already contain more than one copy in the reference sequence, while others represent long expansions of STRs/VNTRs. This module visualizes self-alignment and corrects the position of one copy.

```bash
LASTCNV-QC -p list\\\\\\\_SV.txt -r reference.fa
```

Use `-x` to specify the number of artificial tandem copies (default: 3).

Use `-m` to specify the minimum alignment threshold for STR/VNTR classification (default: 30 when `-x 3`). STR/VNTR regions are filtered out and are not visualized.

Results are saved in the `Ref\\\\\\\_QC/` directory.

\---

## Input and Output Files

For detailed input formats and output descriptions, see [INPUT_OUTPUT_FORMATS.pdf](INPUT_OUTPUT_FORMATS.pdf)..

