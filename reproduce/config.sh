# Paths and tools, sourced by the shell scripts. Override any of them in the environment.
: "${ZIGO_WORK:?set ZIGO_WORK to the working folder (inputs, intermediate files and results)}"
export ZIGO_WORK
CODE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DATA=$ZIGO_WORK/data
RESULTS=$ZIGO_WORK/results
FREQ_DIR=$DATA/freqs                         # built by data/make_freqs.sh
SINGLE_VCFS=$DATA/hgdp-single                # built by data/call_sample.sh
ANNOTATED=$ZIGO_WORK/annotated               # VCF copies with INFO/AF_1KGP, only for BCFtools

PY=${PY:-python}                             # Python with zigo and Hail
PEDDY_PY=${PEDDY_PY:-python}                 # Python with peddy
PLINK=${PLINK:-plink}                        # PLINK 1.9
BCFTOOLS=${BCFTOOLS:-bcftools}
SAMTOOLS=${SAMTOOLS:-samtools}
GATK=${GATK:-gatk}
ZIGO="$PY -m zigo.cli"
HAIL="$PY $CODE/benchmark/hail_impute_sex.py"
PEDDY="$PEDDY_PY $CODE/benchmark/peddy_sex_check.py"
