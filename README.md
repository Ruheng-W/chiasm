# CHIASM

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/chiasm/blob/main/paper/CHIASM.pdf)


https://github.com/user-attachments/assets/ba9e2815-7965-4fe7-ad53-b75e775531ba

**Unified, zero-tuning SNP, indel, mosaic, and structural variant calling across Illumina, PacBio HiFi, and Oxford Nanopore reads — with zero platform flags.**

CHIASM (`chiasm` v1.3.0) replaces fragmented multi-tool pipelines (`bcftools`, `FreeBayes`, `Sniffles2`, `cuteSV`) with a single native C++20/OpenMP streaming engine (`htslib`-backed, BAM and CRAM) that infers sequencing error physics directly from the input alignments and jointly emits read-phased SNPs, indels (1–49 bp), subclonal mosaics, and structural variants (`DEL`, `INS`, `INV`, `DUP` $\ge 50$ bp) in VCF v4.3.

---

## Method Overview

![CHIASM v1.2.1 architecture, linear streaming scaling, and optional CUDA batch kernel](figures/fig3_architecture_and_scaling.png)

1. **Pass-0 Zero-Flag Channel Self-Calibration:** From strided covered windows, CHIASM fits per-strand Pool-Adjacent-Violators (PAVA) isotonic base-quality recalibration, strand-factored independent Beta-Binomial site overdispersion ($\kappa_+ \perp \kappa_-$), base-stratified left-normalized homopolymer-length indel error and dispersion kernels (`L = 1` through `10+`, per nucleotide base with pooled warm-start and length-monotonicity regularization), paired-end template geometry (auto-detected from `FLAG & 0x1`), chimeric/soft-clip escape rates, and empirical artifact-to-variant prior odds directly from the reads.
2. **Unified Multi-Scale Evidence & Native Banded RLE-Forward Haplotype Realignment:** One OpenMP-parallel streaming pass collects continuous base-quality and mapping-quality information-weighted pileups ($e_{\mathrm{eff}} = e_{\mathrm{bq}} + (1 - e_{\mathrm{bq}})\,\frac{1}{3}10^{-\mathrm{MQ}/10}$), left-normalized 1–49 bp indels (via flat cache-friendly sorted aggregation and continuous MAPQ weighting), query-ordered multi-segment split reads (`SA:Z:` for `DEL`, `INS`, `INV`, inverted-duplication `INS`, and tandem `DUP`), discordant paired-end orientation/insert signatures (with truncated-normal Mills-ratio deletion-length de-biasing and separate paired-end insert-tail null calibration strictly for discordant-pair-only clusters), soft-clip suffix-prefix overlap assemblies, and disjoint read-start depth bins. Active indel envelopes and clustered SNP-near-indel windows (including compound multi-indel haplotypes) use full physically spanning read denominators and `O(log C)` CIGAR-checkpoint-indexed zero-allocation banded Run-Length-Encoded Forward Pair-HMM likelihoods (`rle_forward_loglik`) with $\pm 1$ bp homopolymer neighbor competitors.
3. **Leave-One-Locus-Out Cavity Phasing & Two-Sided Kirchhoff Depth Coupling:** A sparse read–locus factor graph computes strictly leave-one-locus-out haplotype posteriors $q_r^{(-b)}(h)$ across both mates of paired-end templates and long reads, folding opposite-haplotype phasing evidence directly into multiallelic Dirichlet-Multinomial `PL`s and SV genotype likelihoods. For structural variants (`DEL`, `DUP`, `INV`), two-sided local-flank AR(1) Negative-Binomial depth ratios couple copy-number conservation directly into genotype likelihoods.
4. **Class-Stratified Global E-Gates & Empirical-Bayes `lfdr`:** Smooth composite mixture Bayes factors pass through separate class-stratified component-level global E-value gates for SNPs, indels, mosaics, and SVs ($\bar{E}_c \ge 1/\alpha_0$, controlling false positives on variant-free reads under arbitrary genomic dependence) followed by concave Empirical-Bayes local FDR scoring and strict VCF v4.3 emission (`PL[GT] == 0` and `GQ <= floor(QUAL)` across 100% of germline, mosaic, and SV calls, Dirichlet-Multinomial 6-element multiallelic `PL`, and read-backed `PS`).

---

## Benchmarks

All 10 Mbp GIAB benchmark rows below were generated with one identical zero-flag CHIASM command per slice (`chiasm call -b in.bam -f ref.fa -r chr20:10000000-20000000 -o out.vcf -t 16`, or `-r chr22:20000000-30000000` for `chr22`) compared against real installed incumbents (`bcftools 1.25` with explicit `-X pacbio-ccs`/`-X ont` presets, `--threads 8` compression/I/O with single-threaded calling, and `QUAL>=20`; `FreeBayes v1.0.2` single-threaded; `Sniffles2 2.8.1` with `-t 8`; and `cuteSV 2.1.4` with `-t 8`), scored with `rtg vcfeval` (NIST GIAB v4.2.1 small variants) and `truvari bench` (NIST GIAB T2T-Q100 v0.9 SVs $\ge 50$ bp). `HG002 chr22:20–30 Mb` and `HG003 chr20:10–20 Mb` were strictly sealed during `v1.0.0` development and re-evaluated on locked `v1.2.1` after unified Pareto optimization (zero per-dataset tuning or platform switches). Median depths shown below are the exact Pass-0 measured depths.

![Unified GIAB benchmarks across development and held-out sets](figures/fig1_giab_unified_benchmark.png)

### Real NIST GIAB Benchmarks (`10 Mbp` slices, GRCh38, Zero Platform Flags)

| Split | Platform | Caller | SNP F1 | Indel F1 | SV F1 | SV GT Conc. | Time (s) |
|---|---|---|---:|---:|---:|---:|---:|
| **Dev `HG002 chr20`** | Illumina (61×) | **CHIASM v1.2.1** | **0.9956** | **0.9700** | 0.1905 | 0.8750 | **3.84** |
| | | `bcftools` | **0.9956** | 0.9600 | — | — | 78.52 |
| | | `FreeBayes` | 0.9809 | 0.9285 | — | — | 129.19 |
| | PacBio HiFi (50×) | **CHIASM v1.2.1** | **0.9991** | **0.9637** | **0.8730** | **0.8545** | **2.94** |
| | | `bcftools -X pacbio-ccs` | 0.9982 | 0.9305 | — | — | 56.94 |
| | | `Sniffles2` / `cuteSV` | — | — | 0.8254 / 0.8167 | 0.8269 / 0.7959 | 5.69 / 1.41 |
| | ONT UL R9.4.1 (44×) | **CHIASM v1.2.1** | **0.9581** | **0.3786** | **0.7969** | 0.8431 | **8.65** |
| | | `bcftools -X ont` | 0.8840 | 0.0000* | — | — | 52.06 |
| | | `Sniffles2` / `cuteSV` | — | — | 0.7833 / 0.7805 | 0.8298 / **0.8542** | 22.81 / 5.05 |
| **Held-out `HG002 chr22`** | Illumina (59×) | **CHIASM v1.2.1** | 0.9874 | **0.9666** | 0.2154 | **1.0000** | **3.50** |
| | | `bcftools` | **0.9886** | 0.9521 | — | — | 79.58 |
| | | `FreeBayes` | 0.9689 | 0.9053 | — | — | 128.43 |
| | PacBio HiFi (43×) | **CHIASM v1.2.1** | **0.9983** | **0.9258** | 0.6736 | **0.9231** | **2.97** |
| | | `bcftools -X pacbio-ccs` | 0.9977 | 0.9199 | — | — | 53.45 |
| | | `Sniffles2` / `cuteSV` | — | — | **0.7059** / 0.6784 | 0.8788 / 0.8276 | 5.06 / 1.20 |
| | ONT UL R9.4.1 (43×) | **CHIASM v1.2.1** | **0.9592** | **0.3311** | 0.6596 | **0.9516** | **9.46** |
| | | `bcftools -X ont` | 0.8825 | 0.0000* | — | — | 55.05 |
| | | `Sniffles2` / `cuteSV` | — | — | **0.6897** / 0.5904 | 0.8667 / 0.8163 | 24.38 / 4.78 |
| **Held-out `HG003 chr20`** | Illumina (53×) | **CHIASM v1.2.1** | 0.9952 | **0.9714** | — | — | **3.43** |
| | | `bcftools` | **0.9953** | 0.9679 | — | — | 69.79 |
| | | `FreeBayes` | 0.9803 | 0.9156 | — | — | 117.30 |
| | PacBio HiFi (48×) | **CHIASM v1.2.1** | **0.9985** | **0.9650** | — | — | **3.00** |
| | | `bcftools -X pacbio-ccs` | 0.9962 | 0.9464 | — | — | 57.20 |
| | ONT UL R9.4.1 (83×) | **CHIASM v1.2.1** | **0.9699** | **0.3743** | — | — | **14.16** |
| | | `bcftools -X ont` | 0.9157 | 0.0000* | — | — | 81.18 |

*\*`bcftools mpileup -X ont` disables indel calling by default; `FreeBayes v1.0.2` produces `0.012–0.024` SNP F1 and `0` indels on PacBio HiFi under default settings.*

### Honest v1.1.0 / v1.2.0 → v1.2.1 Pareto Upgrade Summary

- **Precompiled Self-Contained Binary Wheels (v1.2.1):** Ships `cibuildwheel` binary wheels across Linux (`x86_64`, `aarch64`, `manylinux_2_28`) and macOS (`arm64`, `x86_64`) for Python `3.10–3.13` with statically linked `htslib 1.21` (SHA-256 verified, zero runtime `libhts.so` or C++ compiler required).
- **Short-Read SV Precision Upgrade (v1.2.0 → v1.2.1):** Separating the discordant paired-end insert-tail null model (`e_pe = 0.015`, `kappa_pe = 35`) strictly for discordant-pair-only SV clusters (`n_pe_sig == sup`) from direct breakpoint/soft-clip clusters cuts short-read SV false positives by 70–85% with **bit-exact parity on all 6 HiFi and ONT GIAB datasets**: Element 30× `HG001 chr20` precision rises **`0.250 -> 0.700`** (`7` TP, `3` FP), dev `HG002 chr20` Illumina SV precision rises **`0.267 -> 0.533`** (`8/8` TPs preserved, `FP 22 -> 7`, `F1 0.1616 -> 0.1905`), held-out `HG002 chr22` Illumina SV precision rises **`0.181 -> 0.519`** (`FP 68 -> 13`, `F1 0.1613 -> 0.2154`, `100%` GT concordance), and `40×` / `10×` simulated Illumina SV FPs drop to **`0`** (`5 -> 0` and `1 -> 0`).
- **5.8–6.8× Faster on ONT & 1.6–1.9× Faster on HiFi vs v1.1.0 (Pure C++20 Systems Optimization):** `O(1)` integer `lgamma` lookup, an internal Pass-1 early-rejection pre-filter skipping 32-point Gauss-Chebyshev quadratures on overwhelming hom-ref noise sites, flat sorted-vector indel aggregation, stack-allocated zero-malloc Pair-HMM DP, and `O(log C)` CIGAR checkpoint indexing cut 10 Mbp ONT wall time from `50.0–95.8 s` down to **`8.65–14.16 s`** (`5.7–6.0×` faster than `bcftools` and `2.6–2.6×` faster than SV-only `Sniffles2`) and HiFi from `4.81–5.64 s` down to **`2.94–3.00 s`** (`18.0–19.4×` faster than `bcftools`, `1.7–1.9×` faster than `Sniffles2`). Illumina wall time is **`3.43–3.84 s`** (`20.3–22.7×` faster than `bcftools`).
- **Accuracy Gains vs `v1.1.0`:** PacBio HiFi SNPs beat `bcftools` outright on all three datasets (`0.9991`, `0.9983` vs `0.9977` on `chr22`, `0.9985` vs `0.9962` on `HG003`); Illumina indels beat `bcftools` outright on all three datasets (`0.9700`, `0.9666`, `0.9714`); Illumina SNPs match `bcftools` on dev (`0.9956`) and narrow `HG003` to `0.01 pp` (`0.9952` vs `0.9953`, with higher precision `0.9972` vs `0.9964`); ONT SNPs rise on dev (`0.9554 -> 0.9581`) and `chr22` (`0.9539 -> 0.9592`); ONT indel precision and F1 jump sharply on dev (`Prec 0.390 -> 0.562`, `F1 0.3409 -> 0.3786`, beating `v1.0.0 0.3447`) and `chr22` (`Prec 0.388 -> 0.471`, `F1 0.3262 -> 0.3311`); HiFi indels rise on dev (`0.9592 -> 0.9637`) and `HG003` (`0.9556 -> 0.9650`); held-out `chr22` HiFi SV GT concordance rises `0.9077 -> 0.9231`; Illumina `100×` 10% mosaic recall rises `3/5 -> 4/5`; and `chr22` HiFi `GQ 60–80` accuracy rises `87.5% -> 95.6%`.
- **Honest Trade-Offs vs `v1.2.0` / `v1.1.0` / `v1.0.0`:** Tightening discordant-pair-only SV calibration in `v1.2.1` trades a small amount of short-read SV sensitivity for a 3–5× reduction in FPs (`chr22` Illumina SV TP `15 -> 14` while FP `68 -> 13`; `40×` simulated DEL `6/6 -> 5/6` while FP `5 -> 0`; `10×` simulated DUP `3/3 -> 2/3` while FP `1 -> 0`). Relative to `v1.1.0`, `chr22` Illumina SNP F1 sits `0.04 pp` lower (`0.9878 -> 0.9874`), `chr22` HiFi indel F1 sits `0.14 pp` lower (`0.9272 -> 0.9258`), `chr22` HiFi SV F1 sits `0.70 pp` lower (`0.6806 -> 0.6736`), `HG003` ONT SNP F1 sits `0.12 pp` lower (`0.9711 -> 0.9699`), `HG003` ONT indel F1 sits `0.63 pp` lower (`0.3806 -> 0.3743`, with precision `0.4060`), and `40×` synthetic ONT small-variant F1 is `0.9292` vs `0.9494`. Relative to `v1.0.0`'s read-length-switched model (`0.9747 / 0.9619 / 0.9770`), HiFi indel F1 (`0.9637 / 0.9258 / 0.9650`) remains modestly lower while beating `bcftools` on all three sets.

### Ablation, Null Calibration & Adversarial Stress Suite

![Paradigm ablation, null calibration, depth stress tests, and GQ calibration](figures/fig2_paradigm_ablation_and_adversarial.png)

- **Zero False Positives on Pure Error-Only Nulls:** Spiked with 20 active traps on Illumina (10 forward-strand-only substitution traps at 45% rate + 10 read-end traps at 85% rate within 6 bp of read ends) and 3 active strand-bias traps at 45% rate on HiFi and ONT, CHIASM emits **`0 / 0 / 0` FPs** (vs `bcftools` `6 / 3 / 1` FPs and `FreeBayes` `6` FPs).
- **100× Somatic Mosaic & Artifact Traps:** Illumina recalls `4/5` at 10% VAF and `5/5` at 15% VAF (`0/5` unphased 5%) with **`0/20` trap FPs**; phased HiFi recalls **`4/5` at 5% VAF**, `3/5` at 10% VAF, and `5/5` at 15% VAF with **`0/3` active trap FPs**.
- **All Four SV Classes (`40×` stress panel):** Illumina recovers `5/6 DEL`, `4/5 INS`, `3/3 INV`, `3/3 DUP` (**`0` FPs**); HiFi recovers `6/6 DEL`, `5/5 INS`, `3/3 INV`, `2/3 DUP` (`3` FPs); ONT recovers `6/6 DEL`, `5/5 INS`, `2/3 INV`, `2/3 DUP` (`2` FPs) alongside `1.0000` (Illumina/HiFi) and `0.9292` (ONT) small-variant F1.
- **Systems Contracts:** Bit-exact thread determinism (`threads = 1, 4, 16`), bit-exact BAM==CRAM parity, bit-exact read-order permutation invariance (verified up to `160×` depth), bit-exact read-name invariance, and **`0` VCF v4.3, `0` `PL[GT] != 0`, `0` `GQ > floor(QUAL)`, and `0` mosaic-indel violations across all 158,225 records in the 9 GIAB callsets**.

---

## Installation

CHIASM ships **precompiled pure-CPU binary wheels** (Linux `x86_64`/`aarch64` `manylinux_2_28` and macOS `arm64`/`x86_64`, Python 3.10–3.13) with statically linked `htslib 1.21` — zero C++ compiler, zero system `libhts`, and zero GPU dependency required (source installs via sdist use a C++20/OpenMP compiler + `htslib`):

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

# Region-scoped invocation (exact form used for the 10 Mbp GIAB benchmark slices above)
chiasm call -b sample.bam -f GRCh38.fa -r chr20:10000000-20000000 -o calls.vcf -t 16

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


### Native C++20 Lift-Over & 36-State Mendelian Trio Joint Calling (v1.3.0)

`CHIASM v1.3.0` adds two native C++20/OpenMP primitives directly into the package with **bit-exact parity across all 21 single-sample benchmarks and small-reference runs** (on sparse un-regioned BAMs where `< 4` default grid windows contain reads, Pass-0 now places up to 4 non-overlapping calibration windows across observed primary reads):

- **Native Minimizer-Chaining Lift-Over (`chiasm.align_to_bam`, `chiasm.align_batch_to_bam`):** Aligns raw FASTQ/FASTA/uBAM reads or phased diploid assembly contigs (`is_assembly=True`, which switches chaining parameters for long contigs vs reads) directly to coordinate-sorted, `.bai`-indexed BAMs using a shared reference minimizer index.
- **Unified Assembly + Read 36-State Mendelian Joint Caller (`chiasm.call_trio_joint`):** Reconciles phased haplotype assemblies and proband/parental read alignments through an exact 36-state Mendelian inheritance model (proband phased genotype × maternal × paternal genotypes), outputting phased multi-sample bgzipped + `.tbi`-indexed VCF v4.3 calls with `INHERITANCE` (`PATERNAL`, `MATERNAL`, `BOTH`, `DE_NOVO`, `MENDELIAN_VIOLATION`, `UNTRANSMITTED`) and strictly disjoint assembly vs read-backed `PS` phase-block IDs in proband-only mode.

```python
import chiasm

# Lift haplotype assemblies and trio reads sharing one reference index
chiasm.align_batch_to_bam(
    "GRCh38.fa",
    [
        ("hap1.fa", "h1.bam", "PROBAND", 1, True),
        ("hap2.fa", "h2.bam", "PROBAND", 2, True),
        ("proband.fq.gz", "proband.bam", "PROBAND", 0, False),
        ("maternal.fq.gz", "maternal.bam", "MATERNAL", 0, False),
        ("paternal.fq.gz", "paternal.bam", "PATERNAL", 0, False),
    ],
    threads=16,
)

# Joint assembly + read 36-state Mendelian calling -> bgzipped + tabix VCF v4.3
summary = chiasm.call_trio_joint(
    ref_path="GRCh38.fa",
    hap1_bam="h1.bam",
    hap2_bam="h2.bam",
    proband_bam="proband.bam",
    maternal_bam="maternal.bam",
    paternal_bam="paternal.bam",
    out_vcf="trio.vcf.gz",
    assembly_is_trio_binned=True,
    threads=16,
)
```

---

## Principal Fixed Structural Constants

CHIASM exposes **zero dataset-specific tuning knobs or sequencing-platform presets** (`is_assembly=True` in `align_to_bam` distinguishes assembled contigs from raw reads); all sequencing error rates, dispersion parameters, base-quality curves, read/insert geometries, and empirical-Bayes priors are estimated directly from the input alignments. The table below summarizes the **principal** fixed structural constants in `src/chiasm_core/` (additional internal numerical bounds, candidate pre-filter floors, and algorithmic window caps live in the headers under `src/chiasm_core/`):

| Component | Principal Constant(s) | Role |
|---|---|---|
| Global null control (`stats.hpp`, `caller.hpp`) | $\alpha_0 = 10^{-3}$; `PASS` `QUAL >= 13` (SNP/indel/SV), `>= 25` (mosaic) | Decision-theoretic FWER gate & reporting threshold |
| Overdispersed likelihoods (`stats.hpp`) | `NQ = 32` Chebyshev nodes; $k_{\text{het}} = 45$, $k_{\text{hom}} \in [12, 35]$, $k_{\text{mos}} \in [25, 80]$, $k_{\text{dm}} = 120$ | Beta-Binomial / Dirichlet-Multinomial dispersion |
| Pass-0 calibration (`channel.hpp`) | `MAX_BQ = 61`, `N_HPB = 8` run-length buckets, $\kappa \in [8, 5000]$, adaptive $\pi_{\text{null}} \in [0.80, 0.9999]$ | Discretization & numerical stability bounds |
| Local realignment (`rle_align.hpp`, `caller.hpp`) | `flank = 16` bp, core margin `6` bp, Pair-HMM band `[8, 64]`, MAP argmax | Local alignment window geometry & DP truncation |
| Cavity BP & SV calling (`cavity_phase.hpp`, `sv_flow.hpp`) | 3 BP sweeps, `|cav_logit| >= 1.5`, SV floor `50` bp, `sup >= 3`, `log_bf_tot >= 6.5`, PE-only tail $e_{\text{pe}} = 0.015$, $\kappa_{\text{pe}} = 35$ | Graph convergence, minimum SV size & PE-only tail null |
| Trio joint calling (`trio_joint.hpp`) | De novo rate $1.2\times 10^{-8}$, parental prior $\{0.64, 0.32, 0.04\}$, assembly error floor $10^{-3}$, assembly-only `QUAL >= 13` / $\ge 2$ alt reads, SV merge `250` bp / `70%` | Mendelian prior, assembly-read reconciliation & SV deduplication |
| Native minimizer lift-over (`native_align.hpp`) | Minimizer `k = 19`, `w = 10`, match/mismatch/gap alignment scores, `is_assembly` contig-chaining mode | Seed density, base-level alignment & contig chaining |

---

## Honest Limitations & Scope Notes

- **Short-Read SVs on Repetitive Benchmarks:** On the real GIAB T2T-Q100 SV truth set (dominated by tandem-repeat insertions exceeding 150 bp read length), Illumina SV F1 is `0.191–0.215` (`87.5%–100%` genotype concordance on matched deletions and sequence-assembled insertions, with `7` FPs on `chr20` and `13` FPs on `chr22`, precision `0.53` / `0.52`; and `0.70` precision on Element 30× `HG001 chr20`). Long-read HiFi/ONT data remains essential for comprehensive repeat-rich insertion discovery.
- **Legacy ONT R9.4.1 Indels:** The public GIAB ONT UL BAMs used here are legacy R9.4.1 (`7.9%–9.1%` Pass-0 empirical error rate, inflated nominal base qualities). One unified zero-tuning model yields `33.1%–37.9%` ONT indel F1 (`40.6%–56.2%` precision) vs `bcftools -X ont` (`0%`), while modern ONT R10.4.1 / deep-learning callers (`Clair3`/`DeepVariant`) remain substantially higher on legacy ONT indels.
- **Margins vs Specialist Callers:** `bcftools` matches CHIASM on dev Illumina SNPs (`0.9956` vs `0.9956`) and edges CHIASM by `0.01–0.12 pp` on held-out Illumina SNPs (`0.9886` vs `0.9874` chr22, `0.9953` vs `0.9952` HG003), while CHIASM beats `bcftools` on all Illumina and HiFi indels, all HiFi and ONT SNPs, and runs `5.7–23×` faster than `bcftools` across all three platforms. `Sniffles2` leads by `3.0–3.2 pp` on held-out `chr22` SV F1 while CHIASM leads on dev `chr20` SV F1 and achieves the highest held-out `chr22` SV genotype concordance (`92.3%` HiFi, `95.2%` ONT).
- **GQ Calibration & Optional CUDA Kernel:** Reported `GQ` rises monotonically with empirical accuracy on Illumina (`58.5% -> 99.3%`) and ONT (`63.7% -> 99.8%`) and reaches `95.6%` at `GQ 60–80` / `99.9%` at `GQ 80–100` on HiFi while strictly preserving `PL[GT] == 0` and `GQ <= floor(QUAL)`, though intermediate bins remain optimistic relative to nominal Phred expectations. The optional CUDA `batch_log_sfbb_null` kernel is an independent batch-scoring primitive rather than executing inside the main CPU/OpenMP BAM streaming loop.

## License & Citation

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See `LICENSE` and `CITATION.cff`.
