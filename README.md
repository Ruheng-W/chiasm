# CHIASM

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/chiasm/blob/main/paper/CHIASM.pdf)

**Unified, zero-tuning SNP, indel, mosaic, and structural variant calling across Illumina, PacBio HiFi, and Oxford Nanopore reads — with zero platform flags.**

CHIASM (`chiasm` v1.1.0) replaces fragmented multi-tool pipelines (`bcftools`, `FreeBayes`, `Sniffles2`, `cuteSV`) with a single native C++20/OpenMP streaming engine (`htslib`-backed, BAM and CRAM) that infers sequencing error physics directly from the input alignments and jointly emits read-phased SNPs, indels (1–49 bp), subclonal mosaics, and structural variants (`DEL`, `INS`, `INV`, `DUP` $\ge 50$ bp) in VCF v4.3.

---

## Method Overview

![CHIASM v1.1.0 architecture, linear streaming scaling, and optional CUDA batch kernel](figures/fig3_architecture_and_scaling.png)

1. **Pass-0 Zero-Flag Channel Self-Calibration:** From strided covered windows, CHIASM fits per-strand Pool-Adjacent-Violators (PAVA) isotonic base-quality recalibration, strand-factored independent Beta-Binomial site overdispersion ($\kappa_+ \perp \kappa_-$), left-normalized homopolymer-length indel error kernels (`L = 1` through `10+`), paired-end template geometry (auto-detected from `FLAG & 0x1`), chimeric/soft-clip escape rates, and empirical artifact-to-variant prior odds directly from the reads.
2. **Unified Multi-Scale Evidence & Native Banded RLE-Forward Haplotype Realignment:** One OpenMP-parallel streaming pass collects base pileups, left-normalized 1–49 bp indels, query-ordered multi-segment split reads (`SA:Z:` for `DEL`, `INS`, `INV`, inverted-duplication `INS`, and tandem `DUP`), discordant paired-end orientation/insert signatures (with truncated-normal Mills-ratio deletion-length de-biasing), soft-clip suffix-prefix overlap assemblies, and disjoint read-start depth bins. Active indel envelopes and clustered SNP-near-indel windows use full physically spanning read denominators; reads with soft-clips, local mismatches, or multi-gap alignments are realigned natively via banded Run-Length-Encoded Forward Pair-HMM likelihoods (`rle_forward_loglik`) with $\pm 1$ bp homopolymer neighbor competitors.
3. **Leave-One-Locus-Out Cavity Phasing & Two-Sided Kirchhoff Depth Coupling:** A sparse read–locus factor graph computes strictly leave-one-locus-out haplotype posteriors $q_r^{(-b)}(h)$ across both mates of paired-end templates and long reads. For structural variants (`DEL`, `DUP`, `INV`), two-sided local-flank AR(1) Negative-Binomial depth ratios (seamless across base-level and bin-level scales) couple copy-number conservation directly into genotype likelihoods.
4. **Dependence-Robust Global E-Gate & Empirical-Bayes `lfdr`:** Smooth composite mixture Bayes factors pass through class-stratified component-level global E-value gates ($\bar{E}_t \ge 1/\alpha_0$, controlling false positives on variant-free reads under arbitrary genomic dependence) followed by concave Empirical-Bayes local FDR scoring and strict VCF v4.3 emission (`PL[GT] == 0` and `GQ <= floor(QUAL)` across 100% of germline, mosaic, and SV calls, Dirichlet-Multinomial 6-element multiallelic `PL`, and read-backed `PS`).

---

## Benchmarks

All benchmarks evaluate **one identical zero-flag invocation** (`chiasm call -b in.bam -f ref.fa -o out.vcf`) against real installed incumbents (`bcftools 1.25` with explicit `-X pacbio-ccs`/`-X ont` presets and `QUAL>=20`, `FreeBayes v1.0.2`, `Sniffles2 2.8.1`, and `cuteSV 2.1.4`) scored with `rtg vcfeval` (NIST GIAB v4.2.1 small variants) and `truvari bench` (NIST GIAB T2T-Q100 v0.9 SVs $\ge 50$ bp). `HG002 chr22:20–30 Mb` and `HG003 chr20:10–20 Mb` were strictly sealed during `v1.0.0` development and re-evaluated on the locked `v1.1.0` engine after removing all binary platform switches and adding unified local haplotype realignment.

![Unified GIAB benchmarks across development and held-out sets](figures/fig1_giab_unified_benchmark.png)

### Real NIST GIAB Benchmarks (`10 Mbp` slices, GRCh38, Zero Platform Flags)

| Split | Platform | Caller | SNP F1 | Indel F1 | SV F1 | SV GT Conc. | Time (s) |
|---|---|---|---:|---:|---:|---:|---:|
| **Dev `HG002 chr20`** | Illumina (60×) | **CHIASM v1.1** | 0.9951 | **0.9700** | 0.1616 | 0.8750 | **3.45** |
| | | `bcftools` | **0.9956** | 0.9600 | — | — | 78.52 |
| | | `FreeBayes` | 0.9809 | 0.9285 | — | — | 129.19 |
| | PacBio HiFi (48×) | **CHIASM v1.1** | **0.9991** | **0.9592** | **0.8730** | **0.8545** | **4.81** |
| | | `bcftools -X pacbio-ccs` | 0.9982 | 0.9305 | — | — | 56.94 |
| | | `Sniffles2` / `cuteSV` | — | — | 0.8254 / 0.8167 | 0.8269 / 0.7959 | 5.69 / 1.41 |
| | ONT UL R9.4.1 (45×) | **CHIASM v1.1** | **0.9554** | **0.3409** | **0.7969** | 0.8431 | **49.99** |
| | | `bcftools -X ont` | 0.8840 | 0.0000* | — | — | 52.06 |
| | | `Sniffles2` / `cuteSV` | — | — | 0.7833 / 0.7805 | 0.8298 / **0.8542** | 22.81 / 5.05 |
| **Held-out `HG002 chr22`** | Illumina (60×) | **CHIASM v1.1** | 0.9878 | **0.9534** | 0.1613 | **1.0000** | **3.61** |
| | | `bcftools` | **0.9886** | 0.9521 | — | — | 79.58 |
| | | `FreeBayes` | 0.9689 | 0.9053 | — | — | 128.43 |
| | PacBio HiFi (48×) | **CHIASM v1.1** | 0.9970 | **0.9272** | 0.6806 | **0.9077** | **4.88** |
| | | `bcftools -X pacbio-ccs` | **0.9977** | 0.9199 | — | — | 53.45 |
| | | `Sniffles2` / `cuteSV` | — | — | **0.7059** / 0.6784 | 0.8788 / 0.8276 | 5.06 / 1.20 |
| | ONT UL R9.4.1 (45×) | **CHIASM v1.1** | **0.9539** | **0.3262** | 0.6596 | **0.9516** | 58.09 |
| | | `bcftools -X ont` | 0.8825 | 0.0000* | — | — | 55.05 |
| | | `Sniffles2` / `cuteSV` | — | — | **0.6897** / 0.5904 | 0.8667 / 0.8163 | 24.38 / 4.78 |
| **Held-out `HG003 chr20`** | Illumina (60×) | **CHIASM v1.1** | 0.9951 | 0.9672 | — | — | **3.37** |
| | | `bcftools` | **0.9953** | **0.9679** | — | — | 69.79 |
| | | `FreeBayes` | 0.9803 | 0.9156 | — | — | 117.30 |
| | PacBio HiFi (46×) | **CHIASM v1.1** | **0.9969** | **0.9556** | — | — | **5.64** |
| | | `bcftools -X pacbio-ccs` | 0.9962 | 0.9464 | — | — | 57.20 |
| | ONT UL R9.4.1 | **CHIASM v1.1** | **0.9711** | **0.3806** | — | — | 95.80 |
| | | `bcftools -X ont` | 0.9157 | 0.0000* | — | — | 81.18 |

*\*`bcftools mpileup -X ont` disables indel calling by default; `FreeBayes v1.0.2` produces `0.012–0.024` SNP F1 and `0` indels on PacBio HiFi under default settings.*

### Honest v1.0.0 → v1.1.0 Delta Summary (Removing Platform Switches & Adding Unified Realignment)

`v1.1.0` removes all binary error-rate switches, disguised read-length cutoffs, hardcoded ONT homopolymer overrides, and multi-exit SV ladders from `v1.0.0`, replacing them with one unified per-read alignment + Pair-HMM model and strict `PL[GT] == 0` / `GQ <= floor(QUAL)` semantics:

- **Gains vs `v1.0.0`:** Illumina indel F1 rises across all three sets (`0.9543 -> 0.9700` dev, `0.9495 -> 0.9534` chr22, `0.9604 -> 0.9672` HG003, beating `bcftools` on dev and chr22 at `21–23×` speed); Illumina SNP F1 rises on dev (`0.9943 -> 0.9951`) and HG003 (`0.9946 -> 0.9951`); Illumina SV F1 rises `0.0000 -> 0.1616` (dev) and `0.0367 -> 0.1613` (chr22, `15` TPs at `100%` GT concordance vs `3` TPs, though precision dropped from `0.33` to `0.18` with `68` FPs); HiFi SNP F1 rises across all three sets (`0.9983 -> 0.9991`, `0.9966 -> 0.9970`, `0.9967 -> 0.9969`); dev HiFi SV F1 rises `0.8640 -> 0.8730`; held-out chr22 SV GT concordance rises to `0.9077` (HiFi) and `0.9516` (ONT); ONT indel recall rises across all three sets (`24.4% -> 30.3%`, `24.7% -> 28.1%`, `32.6% -> 35.8%`); and `40×` synthetic ONT small-variant F1 rises `0.936 -> 0.9494`.
- **Honest reductions vs `v1.0.0`:** Running one unified local realignment across all read lengths without a read-length switch lowers HiFi indel F1 (`0.9747 -> 0.9592` dev, `0.9619 -> 0.9272` chr22, `0.9770 -> 0.9556` HG003; still ahead of `bcftools` on all three sets); removing the hardcoded ONT homopolymer override lowers ONT indel F1 (`0.3447 -> 0.3409` dev, `0.3413 -> 0.3262` chr22, `0.4035 -> 0.3806` HG003); replacing the 3-exit SV ladder with a single unified SV gate slightly lowers chr22 HiFi SV F1 (`0.6952 -> 0.6806`) and ONT SV F1 (`0.8031 -> 0.7969` dev, `0.6703 -> 0.6596` chr22); and `40×` synthetic Illumina SV FPs rose `1 -> 5` (`INS 5/5 -> 4/5`).

### Ablation, Null Calibration & Adversarial Stress Suite

![Paradigm ablation, null calibration, depth stress tests, and GQ calibration](figures/fig2_paradigm_ablation_and_adversarial.png)

- **Zero False Positives on Pure Error-Only Nulls (with 25% strand-bias & read-end traps):** `0` FPs on `null_illumina`, `0` FPs on `null_hifi`, and `0` FPs on `null_ont` (vs `bcftools` `6 / 3 / 1` FPs and `FreeBayes` `6` FPs).
- **100× Somatic Mosaic & Artifact Traps:** `5/5` at 15% VAF and `3/5` at 10% VAF on both Illumina and HiFi, plus `4/5` at **5% VAF** on phased HiFi, with **`0/20` (Illumina) and `0/5` (HiFi) strand/read-end artifact trap FPs**.
- **All Four SV Classes (`40×` stress panel):** Illumina recovers `6/6 DEL`, `4/5 INS`, `3/3 INV`, `3/3 DUP` (`5` FPs); HiFi recovers `6/6 DEL`, `5/5 INS`, `3/3 INV`, `2/3 DUP` (`3` FPs); ONT recovers `6/6 DEL`, `5/5 INS`, `2/3 INV`, `2/3 DUP` (`2` FPs) alongside `1.0000` (Illumina/HiFi) and `0.9494` (ONT) small-variant F1.
- **Systems Contracts:** Bit-exact thread determinism (`threads = 1, 4, 16`), bit-exact BAM==CRAM parity, bit-exact read-order permutation invariance (verified up to `160×` depth), bit-exact read-name invariance, and **`0` VCF v4.3, `0` `PL[GT] != 0`, and `0` `GQ > floor(QUAL)` violations across all 161,045 records in the 9 GIAB callsets**.

---

## Installation

CHIASM is **pure-CPU installable with zero hard GPU dependency** (requires a C++20 compiler with OpenMP and `htslib` headers/library):

```bash
pip install chiasm
```

Optional CUDA batch-scoring kernel (`chiasm.batch_log_sfbb_null`, matched to C++20 CPU within `max |err| = 1.27e-11`, `28.0x` speedup over per-site CPU Python loops for 200k loci on NVIDIA GPUs):

```bash
pip install "chiasm[cuda]"
```

## Quickstart

```bash
# Identical zero-flag command across Illumina, PacBio HiFi, and Oxford Nanopore BAM/CRAM
chiasm call -b sample.bam -f GRCh38.fa -o calls.vcf -t 16

# Inspect Pass-0 self-calibrated channel model as JSON
chiasm calibrate -b sample.bam -f GRCh38.fa

# Check build & optional CUDA status
chiasm info
```

```python
import chiasm

channel = chiasm.calibrate_channel("sample.bam", "GRCh38.fa")
chiasm.call_variants("sample.bam", "GRCh38.fa", "calls.vcf", threads=16)
```

---

## Principal Fixed Structural Constants

CHIASM exposes **zero dataset-specific tuning knobs or platform presets**; all sequencing error rates, dispersion parameters, base-quality curves, read/insert geometries, and empirical-Bayes priors are estimated directly from the input alignments. The table below summarizes the **principal** fixed structural constants in `src/chiasm_core/` (additional internal numerical bounds, candidate pre-filter floors, and algorithmic window caps live in the headers under `src/chiasm_core/`):

| Component | Principal Constant(s) | Role |
|---|---|---|
| Global null control (`stats.hpp`, `caller.hpp`) | $\alpha_0 = 10^{-3}$; `PASS` `QUAL >= 13` (germline/SV), `>= 25` (mosaic) | Decision-theoretic FWER gate & reporting threshold |
| Overdispersed likelihoods (`stats.hpp`) | `NQ = 32` Chebyshev nodes; $k_{\text{het}} = 45$, $k_{\text{hom}} \in [12, 35]$, $k_{\text{mos}} \in [25, 80]$, $k_{\text{dm}} = 45$ | Beta-Binomial / Dirichlet-Multinomial dispersion |
| Pass-0 calibration (`channel.hpp`) | `MAX_BQ = 61`, `N_HPB = 8` run-length buckets, $\kappa \in [8, 5000]$, $\pi_{\text{null}} \in [0.98, 0.9999]$ | Discretization & numerical stability bounds |
| Local realignment (`rle_align.hpp`, `caller.hpp`) | `flank = 16` bp, core margin `6` bp, Pair-HMM band `[8, 64]`, MAP margin `0.5` nats | Local alignment window geometry & DP truncation |
| Cavity BP & SV calling (`cavity_phase.hpp`, `sv_flow.hpp`) | 3 BP sweeps, `|cav_logit| >= 1.5`, SV floor `50` bp, `sup >= 3`, `log_bf_tot >= 6.5` | Graph convergence & minimum SV definition |

---

## Honest Limitations & Scope Notes

- **Short-Read SVs on Repetitive Benchmarks:** On the real GIAB T2T-Q100 SV truth set (dominated by tandem-repeat insertions exceeding 150 bp read length), Illumina SV F1 is `0.161–0.162` (`87.5%–100%` genotype concordance on matched deletions and sequence-assembled insertions, with `22` FPs on `chr20` and `68` FPs on `chr22`, precision `0.27` / `0.18`). Long-read HiFi/ONT data remains essential for comprehensive repeat-rich insertion discovery.
- **Legacy ONT R9.4.1 Indels:** The public GIAB ONT UL BAM used here is legacy R9.4.1 (`12.6%` empirical error, inflated nominal Q29.8 base qualities). One unified zero-branch-creep model yields `32.6%–38.1%` ONT indel F1 (`28.1%–35.8%` recall) vs `bcftools -X ont` (`0%`), while modern ONT R10.4.1 / deep-learning callers (`Clair3`/`DeepVariant`) remain substantially higher on legacy ONT indels.
- **Margins vs Specialist Callers:** `bcftools` edges CHIASM by `0.02–0.08` pp on Illumina SNPs (`0.9886` vs `0.9878` on `chr22`, `0.9953` vs `0.9951` on `HG003`) and `0.07` pp on HG003 Illumina indels (while CHIASM beats `bcftools` on dev & chr22 Illumina indels, all HiFi indels, all ONT SNPs, and runs `10–23×` faster than `bcftools` on Illumina/HiFi). `Sniffles2` leads by `2.5–3.0` pp on held-out `chr22` SV F1 while CHIASM leads on dev `chr20` SV F1 and achieves the highest held-out `chr22` SV genotype concordance (`90.8%` HiFi, `95.2%` ONT).
- **GQ Calibration & Optional CUDA Kernel:** Reported `GQ` rises monotonically with empirical accuracy on Illumina (`54.5% -> 99.4%`) and ONT (`61.3% -> 99.8%`) and reaches `99.9%` at `GQ 80–100` on HiFi while strictly preserving `PL[GT] == 0` and `GQ <= floor(QUAL)`, though intermediate bins remain optimistic relative to nominal Phred expectations. The optional CUDA `batch_log_sfbb_null` kernel is an independent batch-scoring primitive rather than executing inside the main CPU/OpenMP BAM streaming loop.

## License & Citation

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See `LICENSE` and `CITATION.cff`.
