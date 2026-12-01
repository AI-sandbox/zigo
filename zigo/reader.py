import os
import json
import numpy as np
import subprocess
import tempfile
import logging
from typing import Tuple, Dict, List

logger = logging.getLogger(__name__)

# Same selection as native/vcf_reader.c. Non-PAR region of chrX shared by hg19 (2699521-154931043) and hg38 (2781480-155701382)
NONPAR = (2781480, 154931043)
CHRX = ["X", "chrX", "23"]
PLINK_PAR = ["XY", "25", "PAR1", "PAR2"]  # PLINK codes for the PAR after --split-x / --split-par

class VCFData:
    """
    Container for VCF file metadata.
    
    Attributes:
        samples: List of sample identifiers
        n_samples: Number of samples
        n_snps: Number of SNPs processed
        variants_id: List of variant IDs (reserved for future use)
        variants_ref: List of reference alleles (reserved for future use)
    """
    
    def __init__(self, samples: List[str], n_samples: int, n_snps: int):
        self.samples = samples
        self.n_samples = n_samples
        self.n_snps = n_snps
        self.variants_id = []
        self.variants_ref = []

def _ensure_processor_compiled() -> str:
    """
    Ensures the VCF processor C binary is compiled.
    
    Compiles the source if binary doesn't exist or is outdated.
    
    Returns:
        Path to the compiled binary
    """
    native_dir = os.path.join(os.path.dirname(__file__), "native")
    os.makedirs(native_dir, exist_ok=True)
    source = os.path.join(native_dir, "vcf_reader.c")
    binary = os.path.join(native_dir, "vcf_reader")

    if os.path.exists(binary) and os.path.exists(source):
        if os.path.getmtime(binary) >= os.path.getmtime(source):
            return binary

    if not os.path.exists(source):
        raise RuntimeError(f"Could not find {source}")

    cmd = ["gcc", "-O2", source, "-o", binary, "-lz", "-pthread"]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        raise RuntimeError(f"Failed to compile vcf_reader.c: {e.stderr}") from e
    return binary

def read_vcf(vcf_path: str, pass_only: bool = False, threads: int = 1) -> Tuple[np.ndarray, VCFData, Dict]:
    """
    Fast VCF processing using C implementation.
    
    Processes VCF file into a normalized zygosity histogram, using only biallelic SNPs
    in the non-PAR region of chrX, each site polarized to its most frequent allele.
    
    Parameters:
        vcf_path: Path to VCF or VCF.gz file
        pass_only: Use only records with FILTER = PASS or "."
        threads: Threads for BGZF decompression and parsing
    
    Returns:
        Tuple of (histogram, vcf_data, stats) where:
            - histogram: Normalized zygosity counts (n_samples, 3)
            - vcf_data: VCFData object with sample information
            - stats: Dictionary with num_samples, num_snps_input and excluded record counts
    """
    if not os.path.exists(vcf_path):
        raise FileNotFoundError(vcf_path)

    processor = _ensure_processor_compiled()

    with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as fcsv:
        data_file = fcsv.name
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json", delete=False) as fjs:
        stats_file = fjs.name

    try:
        mode = "zot"
        normalize = "1"
        cmd = [processor, "-t", str(threads)] + (["-p"] if pass_only else []) + [mode, normalize, data_file, stats_file, vcf_path]
        proc = subprocess.run(cmd, capture_output=True)
        if proc.returncode != 0:
            raise RuntimeError(proc.stderr.decode("utf-8") if proc.stderr else "Error executing VCF processor")

        with open(data_file, "r") as f:
            lines = [ln.strip() for ln in f if ln.strip()]
        if len(lines) < 2:
            raise ValueError("No data after processing VCF")

        header = lines[0].split(",")
        samples, rows = [], []
        for ln in lines[1:]:
            parts = ln.split(",")
            if len(parts) != len(header):
                continue
            samples.append(parts[0])
            rows.append([float(x) for x in parts[1:]])
        hist = np.array(rows, dtype=np.float32)

        with open(stats_file, "r") as f:
            stats = json.load(f)

        vcf_data = VCFData(samples=samples, n_samples=len(samples), n_snps=stats["num_snps_input"])
        return hist, vcf_data, stats

    finally:
        for path in (data_file, stats_file):
            try:
                os.unlink(path)
            except OSError:
                pass

def read_bed_pgen(path: str) -> Tuple[np.ndarray, VCFData, Dict]:
    """
    Processes a BED or PGEN fileset into a normalized zygosity histogram,
    with the same variant selection and polarization as read_vcf.
    """
    if not os.path.exists(path):
        raise FileNotFoundError(path)

    from snputils.snp.io import read_snp  # only needed here; slow to import
    snpobj = read_snp(path)
    if snpobj.calldata_gt is None or snpobj.samples is None:
        raise ValueError(f"No genotypes or samples found in {path}")
    chrom = np.asarray(snpobj.variants_chrom).astype(str)
    pos = np.asarray(snpobj.variants_pos).astype(np.int64)
    ref = np.char.upper(np.asarray(snpobj.variants_ref).astype(str))
    alt = np.char.upper(np.asarray(snpobj.variants_alt).astype(str))

    # Each variant is counted in the first criterion that excludes it
    is_x = np.isin(chrom, CHRX)
    is_plink_par = np.isin(chrom, PLINK_PAR)
    is_nonpar = is_x & (pos >= NONPAR[0]) & (pos <= NONPAR[1])
    keep = is_nonpar & np.isin(ref, list("ACGT")) & np.isin(alt, list("ACGT"))

    # Dosage (variants, samples) with missing as NaN; phased reads come as (variants, samples, 2)
    X = snpobj.calldata_gt[keep].astype(np.float32)
    if X.ndim == 3:
        X = np.where((X == 0) | (X == 1), X, np.nan).sum(axis=2)
    X[(X < 0) | (X > 2)] = np.nan

    n_samples = X.shape[1]
    if n_samples > 1:
        # Polarize each site so that allele 0 is the most frequent one
        n1 = np.nansum(X, axis=1)
        n_called = 2 * np.sum(~np.isnan(X), axis=1)
        flip = n1 > n_called - n1
        X[flip] = 2 - X[flip]

    counts = np.stack([(X == k).sum(axis=0) for k in range(3)], axis=1).astype(np.float32)
    total = counts.sum(axis=1, keepdims=True)
    hist = np.divide(counts, total, out=np.zeros_like(counts), where=total > 0)

    samples = list(snpobj.samples)
    stats = {
        "num_samples": n_samples,
        "num_snps_input": int(keep.sum()),
        "num_records": len(chrom),
        "not_chrx": int((~is_x & ~is_plink_par).sum()),
        "par": int((is_x & ~is_nonpar).sum() + is_plink_par.sum()),
        "not_snp": int((is_nonpar & ~keep).sum()),
        "not_pass": 0,
    }
    
    vcf_data = VCFData(samples=samples, n_samples=n_samples, n_snps=stats["num_snps_input"])
    
    return hist, vcf_data, stats
