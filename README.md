<div align="center">
  <img src="https://raw.githubusercontent.com/AI-sandbox/zigo/main/assets/logo.png" alt="Zigo Logo" width="250">
  <h2>Sex Checking by Zigosity Distributions</h2>
  <br>

  <a href="https://www.biorxiv.org/content/10.64898/2026.03.15.711924v1">
    <img src="https://img.shields.io/badge/bioRxiv-preprint-B31B1B.svg?logo=biomed-central" alt="bioRxiv Preprint">
  </a>
  <a href="https://pypi.org/project/zigo/">
    <img src="https://img.shields.io/pypi/v/zigo.svg?logo=pypi&logoColor=white" alt="PyPI version">
  </a>
  <a href="https://github.com/AI-sandbox/zigo/blob/main/LICENSE">
    <img src="https://img.shields.io/github/license/AI-sandbox/zigo.svg?logo=apache&logoColor=white" alt="License">
  </a>
</div>

---

A command-line tool for sex inference from genomic data. This tool predicts genetic sex from the ratio of heterozygous to homozygous-alternative SNP calls on chromosome X and can compare predictions with provided PED files.

## Installation

Zigo requires **Python 3.8 or later**. We highly recommend installing it within an isolated virtual environment to avoid dependency conflicts with other bioinformatics pipelines.

### Standard Installation (PyPI)

The recommended way to install the latest stable release of Zigo is via the Python Package Index (PyPI):

```bash
pip install zigo
```

### Development Version

To install the latest development version directly from the source repository:

```bash
pip install git+https://github.com/AI-sandbox/zigo.git
```

## Key Features

- **Genetic Sex Prediction**: Calls a sample male when its heterozygous / homozygous-alternative ratio on chromosome X is below 0.113, without allele frequencies or a reference panel
- **PED File Integration**: Optional comparison with provided sex information from PED files (requires "Individual ID" and "Gender" columns)
- **Comprehensive Logging**: Detailed logs of the analysis process

## Usage

```bash:sex-check/README.md
zigo -i INPUT_FILE -o OUTPUT_DIR [--ped PED_FILE] [--pass-only] [-t THREADS]
```

### Arguments

- `-i, --input`: Path to the genomic input file (.vcf, .vcf.gz, .bed, .pgen)
- `-o, --output`: Directory for saving results
- `--ped`: (Optional) Path to the PED file containing 'Individual ID' and 'Gender' columns
- `--pass-only`: (Optional) Use only VCF records with `FILTER` = `PASS` or `.`. Recommended for single-sample VCFs, whose low-quality calls (e.g. DeepVariant `RefCall`) are kept with another `FILTER` value. Ignored for BED/PGEN.
- `-t, --threads`: (Optional) Threads for reading VCF files (default: 1). BGZF-compressed VCFs (`bgzip`, the usual `.vcf.gz`) are decompressed in parallel; records are parsed in parallel for any VCF.

### Variant Selection

Zigo always uses only **biallelic SNPs** in the **non-PAR region of chromosome X** (named `X`, `chrX` or `23`): positions 2,781,480-154,931,043, the non-PAR region shared by GRCh37 and GRCh38, so no genome build needs to be specified. Haploid genotypes (hemizygous males) are counted as homozygous. In files with more than one sample, each site is polarized so that its most frequent allele is counted as the reference, which makes the result independent of the REF/ALT assignment (e.g. arrays with provisional reference alleles). The log reports how many records were used and why the rest were excluded.

### Input Format Requirements

- **Genomic Data**: Supports `.bed`, `.pgen`, and includes a high-performance C-based reader for `.vcf` and `.vcf.gz`.
- **PED File**: Tab-separated file with at least two columns:
  - 'Individual ID': Sample identifiers matching those in the genomic data
  - 'Gender': Sex information coded as 1 (male) or 2 (female)



### Output Files

- `results.sexcheck`: Main results file with sex predictions, containing the following columns:
  - `FID`: Family ID (same as IID in this implementation)
  - `IID`: Individual ID
  - `SID`: Sample ID (same as IID in this implementation)
  - `PEDSEX`: Sex as provided in the PED file (1=male, 2=female, NA=not available)
  - `SNPSEX`: Predicted sex from SNP data (1=male, 2=female)
  - `STATUS`: Comparison result ("OK" if PEDSEX matches SNPSEX, "PROBLEM" if they differ)
  - `F`: Score of the rule, P(male) (above 0.5 = male). It is a decision score, not a calibrated probability
  
  Columns related to Y chromosome have been skipped. 
- `results.nosex`: List of samples with no sex information
- `sexcheck.log`: Detailed log of the analysis process

## Scope

Zigo tells whether a sample carries one X haplotype (reported as male) or two different ones (reported as female). It does not read the Y chromosome and does not resolve karyotypes: for example, a 45,X sample is reported as male. Treat a result that disagrees with the recorded sex as a flag for follow-up.

## Reproducing the paper

The code of the benchmark, simulation, tables and figures is in [reproduce/](reproduce/).

## License

This project is licensed under the Apache License 2.0 - see the [LICENSE](LICENSE) file for details.

## Cite

If you use **Zigo** in your research, please cite [our paper](https://www.biorxiv.org/content/10.64898/2026.03.15.711924v1).

**BibTeX:**

```bibtex
@article {zigo2026,
	author = {Molina-Sedano, Oscar and Mas Montserrat, Daniel and Ioannidis, Alexander G.},
	title = {Sex checking by zygosity distributions},
	year = {2026},
	doi = {10.64898/2026.03.15.711924},
	URL = {https://www.biorxiv.org/content/early/2026/03/18/2026.03.15.711924},
	journal = {bioRxiv}
}
