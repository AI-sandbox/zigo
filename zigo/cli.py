import argparse
import csv
import os
import sys
import time
import logging
from typing import Dict

from zigo.reader import read_vcf, read_bed_pgen
from zigo.inference import run_inference

MODEL_PATH = os.path.join(os.path.dirname(__file__), "models", "zigo_ratio.json")

def setup_logging(output_dir: str) -> logging.Logger:
    """
    Configures the logging system.
    
    Parameters:
        output_dir: Directory where log file will be saved
    
    Returns:
        Configured logger instance
    """
    log_file = os.path.join(output_dir, "sexcheck.log")
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler(sys.stdout)
        ]
    )
    return logging.getLogger(__name__)

def process_ped(ped_path: str, logger: logging.Logger) -> Dict[str, str]:
    """
    Processes the PED file, ensuring required columns exist.
    
    Parameters:
        ped_path: Path to the PED file
        logger: Logger instance for logging messages
    
    Returns:
        Dictionary mapping sample IDs to sex labels (1 or 2)
    """
    logger.info(f"Reading PED file: {ped_path}")
    try:
        with open(ped_path, newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        required_columns = ["Individual ID", "Gender"]
        
        if not rows or not all(col in rows[0] for col in required_columns):
            logger.error("The PED file must contain 'Individual ID' and 'Gender' columns.")
            sys.exit(1)
        
        return {r["Individual ID"]: r["Gender"] for r in rows if r["Gender"] in ["1", "2"]}
    
    except OSError as e:
        logger.error(f"Error processing PED file: {e}")
        sys.exit(1)

def log_variant_stats(stats: dict, pass_only: bool, logger: logging.Logger) -> None:
    """
    Logs how many records were used and why the rest were excluded.
    """
    logger.info(f"Read {stats['num_records']} records and {stats['num_samples']} samples.")
    logger.info(
        f"Excluded {stats['not_chrx']} records outside chrX, {stats['par']} in the PAR "
        f"and {stats['not_snp']} that are not biallelic SNPs."
    )
    if pass_only:
        logger.info(f"Excluded {stats['not_pass']} records with FILTER other than PASS or '.'.")
    elif stats["not_pass"] > 0:
        logger.warning(
            f"{stats['not_pass']} records used have FILTER other than PASS or '.'; "
            f"use --pass-only to exclude them."
        )
    logger.info(f"Using {stats['num_snps_input']} SNPs.")

def main() -> None:
    """
    Main entry point for the sex-check command-line tool.
    """
    parser = argparse.ArgumentParser(
        description="Sex inference from genomic data using zygosity distributions"
    )
    
    parser.add_argument(
        "-i", "--input", 
        required=True, 
        help="Path to the genomic input file (.vcf, .vcf.gz, .bed, .pgen)"
    )
    parser.add_argument(
        "-o", "--output", 
        required=True, 
        help="Directory for saving results"
    )
    parser.add_argument(
        "--ped", 
        required=False, 
        help="Path to the PED file containing 'Individual ID' and 'Gender'"
    )
    parser.add_argument(
        "--pass-only",
        action="store_true",
        help="Use only VCF records with FILTER = PASS or '.'"
    )
    parser.add_argument(
        "-t", "--threads",
        type=int,
        default=1,
        help="Threads for reading VCF files (default: 1)"
    )
    
    args = parser.parse_args()

    output_dir = os.path.abspath(args.output)
    os.makedirs(output_dir, exist_ok=True)
    logger = setup_logging(output_dir)

    # Use fast C-based VCF processor with normalization
    input_file = args.input
    start_time = time.time()
    
    try:
        logger.info(f"Reading input file: {input_file}...")
        if input_file.endswith((".vcf", ".vcf.gz")):
            transformed_data, vcf_data, stats = read_vcf(input_file, pass_only=args.pass_only, threads=args.threads)
        else:
            if args.pass_only:
                logger.warning("--pass-only is ignored: BED/PGEN files have no FILTER column.")
            transformed_data, vcf_data, stats = read_bed_pgen(input_file)
    except Exception as e:
        logger.error(f"Failed to process input file: {e}")
        sys.exit(1)
    
    logger.info(f"File processed in {time.time() - start_time:.4f} seconds.")
    log_variant_stats(stats, args.pass_only, logger)
    if stats["num_snps_input"] == 0:
        logger.error("No biallelic SNPs left in the non-PAR region of chrX (chromosome X, chrX or 23).")
        sys.exit(1)
    
    sample_ids = vcf_data.samples
    ped_sex = process_ped(args.ped, logger) if args.ped else None

    start_time = time.time()

    sexcheck, nosex = run_inference(data=transformed_data, model_path=MODEL_PATH, sample_ids=sample_ids, pedsex=ped_sex)
    logger.info(f"Inference completed in {time.time() - start_time:.4f} seconds.")

    sexcheck_file = os.path.join(output_dir, "results.sexcheck")
    with open(sexcheck_file, "w") as f:
        f.write(sexcheck + "\n")
    logger.info(f"Results saved to: {sexcheck_file}")

    nosex_file = os.path.join(output_dir, "results.nosex")
    with open(nosex_file, "w") as f:
        f.write(nosex + "\n" if nosex else "")
    logger.info(f"No sex information saved to: {nosex_file}")

if __name__ == '__main__':
    main()
