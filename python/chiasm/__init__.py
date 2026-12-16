"""CHIASM: Unified zero-tuning variant and structural variant calling."""
from __future__ import annotations

from ._core import (
    AlleleScore,
    ChannelModel,
    calibrate_channel,
    convex_rl_deconvolve,
    log_betabinom,
    log_sfbb_null,
    rle_forward_loglik,
    run_call,
    score_locus,
)
from .cuda_backend import batch_log_sfbb_null, cuda_available

__version__ = "1.2.0"

__all__ = [
    "__version__",
    "AlleleScore",
    "ChannelModel",
    "call_variants",
    "calibrate_channel",
    "convex_rl_deconvolve",
    "log_betabinom",
    "log_sfbb_null",
    "rle_forward_loglik",
    "score_locus",
    "batch_log_sfbb_null",
    "cuda_available",
]


def call_variants(
    bam_path: str,
    ref_path: str,
    out_vcf: str,
    *,
    region: str = "",
    sample_name: str = "SAMPLE",
    threads: int = 4,
    paradigm: str = "unified",
    verbose: bool = False,
) -> int:
    """Call SNPs, indels, mosaic variants, and structural variants (DEL, INS, INV, DUP) into VCF v4.3.

    Zero sequencing-platform flags are accepted or required: read length, insert-size
    geometry, base-quality recalibration, strand-factored Beta-Binomial overdispersion,
    and homopolymer slippage kernels are inferred automatically from the input BAM.
    """
    return run_call(
        bam_path=str(bam_path),
        ref_path=str(ref_path),
        out_vcf=str(out_vcf),
        region=str(region),
        sample_name=str(sample_name),
        threads=int(threads),
        paradigm=str(paradigm),
        verbose=bool(verbose),
    )
