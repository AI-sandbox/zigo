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

The 1KGP and HGDP files come from the chromosome X VCF of the gnomAD v3.1.2 HGDP + 1KGP subset (GRCh38), restricted to variants with MAF >= 0.1. In that release the heterozygous calls of samples inferred to be XY are already set to missing outside the pseudoautosomal regions. Label files have the columns `Individual ID` and `Gender` (1 = male, 2 = female). `data/sample_meta.tsv` holds the population, region and gnomAD karyotype of each 1KGP and HGDP sample.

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
