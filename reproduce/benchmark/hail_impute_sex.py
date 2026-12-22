#!/usr/bin/env python3
"""
Runs Hail impute_sex on VCF files.
Usage: hail_impute_sex.py VCF OUT [options]
       hail_impute_sex.py --out-dir DIR VCF [VCF ...] [options]   (one Hail session; each VCF analyzed on its own)
"""

import argparse
import hail as hl
import os
import sys
from pathlib import Path

def load_external_aaf(freq_file, rg):
    """Load external allele frequencies from a TSV file (pos, ref, alt, af) for chromosome X"""
    freq_table = hl.import_table(
        freq_file,
        no_header=True,
        types={'f0': hl.tint32, 'f1': hl.tstr, 'f2': hl.tstr, 'f3': hl.tfloat64}
    )
    contig = 'chrX' if rg == 'GRCh38' else 'X'
    freq_table = freq_table.key_by(
        locus=hl.locus(contig, freq_table.f0, reference_genome=rg),
        alleles=hl.array([freq_table.f1, freq_table.f2])
    )
    return freq_table.select(external_af=freq_table.f3)

def impute_sex_vcf(vcf_file, output_file, external_aaf=None, rg="GRCh38"):
    """Run Hail impute_sex on one VCF, with optional external frequencies (Hail must be initialized)"""
    # Contig names of the VCF ('X' or 'chrX') mapped to those of the reference genome
    recoding = {'X': 'chrX'} if rg == 'GRCh38' else {'chrX': 'X'}
    mt = hl.import_vcf(vcf_file, force_bgz=True, reference_genome=rg, contig_recoding=recoding, skip_invalid_loci=True)
    # impute_sex needs biallelic variants
    mt = hl.split_multi_hts(mt)

    # Convert haploid genotypes to diploid homozygous for X chromosome
    mt = mt.annotate_entries(
        GT=hl.case()
            .when(mt.GT.is_haploid(), hl.call(mt.GT[0], mt.GT[0]))
            .default(mt.GT)
    )

    kwargs = {
        'female_threshold': 0.2,
        'male_threshold': 0.8,
        'include_par': False,
        'aaf_threshold': 0.0
    }

    if external_aaf is not None:
        mt = mt.annotate_rows(external_af=external_aaf[mt.row_key].external_af)
        mt = mt.filter_rows(hl.is_defined(mt.external_af))
        kwargs['aaf'] = 'external_af'

    sex_df = hl.impute_sex(mt.GT, **kwargs).to_pandas()
    Path(output_file).parent.mkdir(parents=True, exist_ok=True)
    sex_df.to_csv(output_file, sep='\t', index=False)

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('paths', nargs='+', help='VCF OUT, or the input VCF.gz files with --out-dir')
    parser.add_argument('--out-dir', help='Write DIR/<VCF name>.txt for each input VCF, in one Hail session')
    parser.add_argument('--freq-file', help='Optional TSV file with external allele frequencies (pos, ref, alt, af)')
    parser.add_argument('--reference-genome', default='GRCh38', choices=['GRCh37', 'GRCh38'])
    parser.add_argument('--log', help='Hail log file (default: hail-*.log in the working directory)')
    parser.add_argument('--cores', type=int, help='Spark local cores (default: all)')
    parser.add_argument('--driver-memory', help='JVM heap of the Spark driver, e.g. 8g (default: Spark\'s 1g)')
    args = parser.parse_args()

    if args.out_dir:
        jobs = [(v, Path(args.out_dir) / f"{Path(v).name.removesuffix('.gz').removesuffix('.vcf')}.txt")
                for v in args.paths]
    elif len(args.paths) == 2:
        jobs = [tuple(args.paths)]
    else:
        parser.error('expected VCF OUT, or --out-dir DIR VCF [VCF ...]')

    if args.driver_memory:
        # Must be set before the JVM starts
        os.environ['PYSPARK_SUBMIT_ARGS'] = f"--driver-memory {args.driver_memory} pyspark-shell"
    # The Spark UI keeps the history of every job, which fills the heap in long sessions
    hl.init(quiet=True, log=args.log, master=f"local[{args.cores}]" if args.cores else None,
            spark_conf={'spark.ui.enabled': 'false'})
    failed = 0
    try:
        external_aaf = load_external_aaf(args.freq_file, args.reference_genome) if args.freq_file else None
        for vcf_file, output_file in jobs:
            try:
                impute_sex_vcf(vcf_file, output_file, external_aaf, args.reference_genome)
            except Exception as e:
                print(f"Error in {vcf_file}: {e}", file=sys.stderr)
                failed += 1
    finally:
        hl.stop()

    if failed:
        sys.exit(1)

if __name__ == "__main__":
    main()
