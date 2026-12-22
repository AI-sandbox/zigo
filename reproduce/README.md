# Reproducing the paper

Code behind "X-chromosome zygosity is sufficient to infer genetic sex". The scripts read and write one working folder, `$ZIGO_WORK`; nothing is written here.

## Requirements

| Tool | Version in the paper | Used for |
|---|---|---|
| Zigo | 1.0.0 | rule and VCF reader |
| PLINK | 1.90b6.21 | benchmark, F by population |
| Hail | 0.2.138 | benchmark |
| BCFtools | 1.21 (1.13 for the run times) | benchmark, subsets, frequencies |
| peddy | 0.4.8 (cyvcf2 0.34.0) | benchmark, in its own environment |
| SAMtools, GATK | 1.21, 4.6.1.0 | single-sample calling |
| stdpopsim, msprime, tskit | 0.3.0, 1.3.4, 1.0.3 | simulation |
| PySR | 2.7.2 | symbolic regression |
| numpy, pandas, matplotlib, scikit-learn, pillow | 2.4.6, 3.1.0, 3.11.2, 1.9.1, 13.0.0 | tables and figures |

Tool paths can be set through the environment (`PLINK`, `BCFTOOLS`, `SAMTOOLS`, `GATK`, `PY`, `PEDDY_PY`); see `config.sh`.

## Input data

```
export ZIGO_WORK=/path/to/work
mkdir -p $ZIGO_WORK/data/labels && cp data/labels/*.ped $ZIGO_WORK/data/labels/
```

| File in `$ZIGO_WORK/data` | Content |
|---|---|
| `kgp/test_0.vcf.gz` | 1KGP evaluation set: samples of `data/kgp_evaluation_samples.txt`, sites of `data/kgp_sites.tsv.gz` |
| `kgp/reference_set.vcf.gz` | 1KGP reference frequency set: samples of `data/kgp_reference_samples.txt` |
| `hgdp/hgdp.vcf.gz` | HGDP: samples of `data/labels/hgdp.ped`, sites of `data/hgdp_sites.tsv.gz` |
| `ukb/ukb.vcf.gz`, `labels/ukb.ped` | UK Biobank array genotypes of 3,000 participants; not included, available to approved researchers |

Every VCF needs its index (`.csi` or `.tbi`) next to it.

The 1KGP and HGDP files come from the chromosome X VCF of the gnomAD v3.1.2 HGDP + 1KGP subset (GRCh38), restricted to variants with MAF >= 0.1. In that release the heterozygous calls of samples inferred to be XY are already set to missing outside the pseudoautosomal regions. Label files have the columns `Individual ID` and `Gender` (1 = male, 2 = female). `data/sample_meta.tsv` holds the population, region and gnomAD karyotype of the 2,428 samples of both sets.

## Steps

Run from this folder. Steps marked with * are heavy and should go to a compute node.

```
# 1. Data
for i in $(seq 100); do REF=ref.fa data/call_sample.sh $i; done   # * HGDP-Single, one genome at a time
data/make_freqs.sh                          # 1KGP frequencies for the "ext. AF" runs
python data/make_subsets.py                 # * random and common-variant subsets of 1KGP
data/unmask_reads.sh GNOMAD_CHRX_VCF        # * hets that gnomAD masked in XY samples
python data/genotype_counts.py              # * genotype proportions of every dataset

# 2. Simulation and symbolic regression
simulation/simulate.sh                      # *
python simulation/build_features.py         # *
python symbolic_regression/run_pysr.py      # * reads sample.npz, the profiles used in the paper

# 3. Benchmark
benchmark/run_all.sh                        # * or benchmark/run.sh DATASET METHOD
benchmark/wahlund.sh                        # * F with frequencies per region and population
for d in kgp hgdp ukb; do SUFFIX=v2 THREAD_LIST=8 benchmark/timing.sh $d; done     # * run times
SUFFIX=v2 TOOLS="zigo plink bcftools" benchmark/timing.sh hgdp-single              # *
python benchmark/collect.py                 # results/benchmark.json

# 4. Tables and figures ($ZIGO_WORK/tables, $ZIGO_WORK/figures)
python figures/tables.py
for f in fig1_simplex fig2_overview fig3_sim_vs_real figS; do python figures/$f.py; done
python figures/unmasked_ratio.py            # ratios of the XY samples with the masked hets added back
```

Without the UK Biobank files, run steps 1 and 3 for the other datasets only and remove `ukb` from the lists in `figures/`. The simulation is not seeded and the symbolic regression runs in parallel, so new runs give different genomes and may give slightly different constants.

## Data sources and attribution

The Apache License 2.0 of this repository covers the code, not the third-party data listed here, which keep the terms of their sources. There are no individual genotypes in this folder and no UK Biobank data.

| File in `data` | Content | Source |
|---|---|---|
| `kgp_sites.tsv.gz`, `hgdp_sites.tsv.gz` | positions and variant IDs | gnomAD v3.1.2, HGDP + 1KGP subset |
| `sample_meta.tsv` | population, region, karyotype and ploidies inferred from read depth | gnomAD v3.1.2, HGDP + 1KGP subset |
| `labels/kgp.ped` | recorded sex | 1000 Genomes Project pedigree file |
| `labels/hgdp.ped` | recorded sex | HGDP metadata of Bergstrom et al. 2020; IGSR for samples absent from it |
| `hgdp_single_manifest.tsv` | recorded sex and links to the alignments | IGSR |

`kgp_evaluation_samples.txt` and `kgp_reference_samples.txt` are our split of the 1KGP samples, and `symbolic_regression/sample.npz` contains simulated profiles only.

If you use these data, please cite their sources:

- gnomAD (https://gnomad.broadinstitute.org) and Koenig et al., Genome Research 2024, doi:10.1101/gr.278378.123
- 1000 Genomes Project Consortium, Nature 2015, doi:10.1038/nature15393, and Byrska-Bishop et al., Cell 2022, doi:10.1016/j.cell.2022.08.004
- HGDP: Bergstrom et al., Science 2020, doi:10.1126/science.aay5012
- IGSR: Fairley et al., Nucleic Acids Research 2020, doi:10.1093/nar/gkz836

Users of gnomAD data agree not to attempt to reidentify participants.
