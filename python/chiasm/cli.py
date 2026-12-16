"""Command-line interface for CHIASM."""
from __future__ import annotations

import argparse
import json
import sys

from . import __version__, calibrate_channel, call_variants, cuda_available


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="chiasm",
        description="CHIASM: Zero-tuning unified SNP, indel, mosaic, and structural variant caller.",
    )
    parser.add_argument("--version", action="version", version=f"chiasm {__version__}")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_call = sub.add_parser("call", help="Call SNPs, indels, mosaics, and SVs (VCF v4.3) with zero platform flags.")
    p_call.add_argument("-b", "--bam", required=True, help="Indexed input BAM/CRAM file.")
    p_call.add_argument("-f", "--ref", required=True, help="Indexed reference FASTA file.")
    p_call.add_argument("-o", "--out", required=True, help="Output VCF v4.3 file path.")
    p_call.add_argument("-r", "--region", default="", help="Optional genomic region (chrom or chrom:start-end).")
    p_call.add_argument("-s", "--sample", default="SAMPLE", help="Sample name written to VCF header.")
    p_call.add_argument("-t", "--threads", type=int, default=4, help="OpenMP worker threads.")
    p_call.add_argument("--paradigm", default="unified", choices=["unified", "mdl", "flow", "cavity"],
                        help="Inference engine mode (default: unified).")
    p_call.add_argument("-v", "--verbose", action="store_true", help="Print Pass-0 calibration and E-gate diagnostics.")

    p_cal = sub.add_parser("calibrate", help="Run Pass-0 zero-flag channel self-calibration and print JSON.")
    p_cal.add_argument("-b", "--bam", required=True, help="Indexed input BAM/CRAM file.")
    p_cal.add_argument("-f", "--ref", required=True, help="Indexed reference FASTA file.")
    p_cal.add_argument("-r", "--region", default="", help="Optional genomic region.")

    sub.add_parser("info", help="Print CHIASM build and hardware acceleration status.")

    args = parser.parse_args(argv)
    if args.cmd == "call":
        return call_variants(
            bam_path=args.bam,
            ref_path=args.ref,
            out_vcf=args.out,
            region=args.region,
            sample_name=args.sample,
            threads=args.threads,
            paradigm=args.paradigm,
            verbose=args.verbose,
        )
    if args.cmd == "calibrate":
        cm = calibrate_channel(args.bam, args.ref, args.region)
        print(json.dumps(cm.to_dict(), indent=2))
        return 0
    if args.cmd == "info":
        print(json.dumps({"version": __version__, "backend": "C++20/OpenMP", "cuda_available": cuda_available()}, indent=2))
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
