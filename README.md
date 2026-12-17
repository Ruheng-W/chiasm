# CHIASM

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/chiasm/blob/main/paper/CHIASM.pdf)


https://github.com/user-attachments/assets/ba9e2815-7965-4fe7-ad53-b75e775531ba

**Unified, zero-tuning SNP, indel, mosaic, structural variant, and Mendelian trio calling across Illumina, PacBio HiFi, and Oxford Nanopore reads — with zero sequencing-platform flags.**

CHIASM (`chiasm` v1.5.0) replaces fragmented multi-tool pipelines (`bcftools`, `FreeBayes`, `Sniffles2`, `cuteSV`) with a single native C++20/OpenMP streaming engine (`htslib`-backed, BAM and CRAM) that infers sequencing error physics, per-contig ploidy, and genotype overdispersion directly from the input alignments and jointly emits read-phased SNPs, indels (1–49 bp), subclonal mosaics, and structural variants (`DEL`, `INS`, `INV`, `DUP` $\ge 50$ bp) in VCF v4.3.

---

## Method Overview

![CHIASM architecture, linear streaming scaling, and optional CUDA batch kernel](figures/fig3_architecture_and_scaling.png)

1. **Pass-0 Zero-Flag Channel, Ploidy & Dispersion Self-Calibration:** From interior windows stratified across covered contigs (avoiding subtelomeric boundaries, with automatic primary-read target discovery for exomes/panels), CHIASM fits per-strand Pool-Adjacent-Violators (PAVA) isotonic base-quality recalibration, strand-factored independent Beta-Binomial site overdispersion ($\kappa_+ \perp \kappa_-$), EM-weighted base-stratified homopolymer indel error, dispersion, and Dirichlet-shrunk run-length transition kernels (`p_rl_base`, `L = 1` through `10+`, fixed 20-read prior toward the pooled kernel), sample-fitted heterozygous/homozygous genotype dispersions (`k_het_emp`, `k_hom_emp`, e.g., `43.6/101.1` on `chr22` Illumina, `18.0/25.7` on `chr22` HiFi, `23.4/62.1` on `dev` ONT, and clamping at `250/150` on `dev` Illumina/HiFi and `30×` Illumina), paired-end template geometry & empirical discordant-tail null (`eps_pe_tail`, `kappa_pe_tail`, floored at `0.015` on clean libraries), covered-base-depth per-contig ploidy (`ploidy_for`, invariant to breadth of coverage and auto-detecting hemizygous `chrX`/`chrY` with zero contig-name rules), RNA-seq splice detection (`BAM_CREF_SKIP`), and empirical artifact prior odds directly from the reads.
2. **Unified Multi-Scale Evidence, Local de Bruijn Micro-Assembly & Native Banded RLE-Forward Realignment:** One OpenMP-parallel streaming pass (using thread-local persistent `htslib` handles, strand-balanced `BAM_FREAD2` overlapping-mate deduplication, and `uint32_t` saturation-free counters) collects continuous BQ+MAPQ information-weighted pileups, left-normalized 1–49 bp indels, query-ordered multi-segment split reads (`SA:Z:`), discordant paired-end signatures (auto-guarded against spliced RNA-seq `N` junctions), soft-clip suffix-prefix assemblies, and depth bins. Active soft-clip clusters run a compact local de Bruijn graph micro-assembler (`k = 21`/`31`, ingesting all overlapping clipped reads `>= 25 bp` via `CigarIndex` and decomposing haplotypes with banded affine-gap Needleman-Wunsch so indels co-occurring with nearby SNPs are preserved) to propose soft-clipped `1–49 bp` and compound-het `1/2` indels. Every candidate is recounted through `O(log C)` `CigarIndex`-indexed adaptive-band RLE-Forward Pair-HMM realignment (`rle_forward_loglik`, with semi-global glocal alignment on outer-padded haplotypes for soft-clipped reads, exact 1-bp RLE split/merge transitions, and run-length-scaled gap/mismatch emissions), and pure homopolymers (`L >= 3`, `|delta| <= 3`) are scored with full 7-state Dirichlet-Multinomial histogram convolution. Realigned read-support sets (`alt_reads`, `alt2_reads`, `is_strong_het`) are synchronized back before phasing, and insertion sequences use deterministic, frame-shift-free `k`-mer Jaccard medoid consensus (`k = 7`/`9`) with oriented reverse-strand split-read extraction.
3. **Gauge-Invariant Edge-Message Cavity BP & Exact Conditional Phased Likelihood:** A sparse read–locus factor graph runs self-stopping, gauge-isolated leave-one-locus-out Ising edge-message belief propagation (`max |delta v| < 1e-3`, exact `atanh(tanh(J) * tanh(h))` updates with distinct phase blocks kept strictly separated so independent $\mathbb{Z}_2$ gauges never mix). Phased genotype scoring folds in the exact conditional haplotype-split log-likelihood ratio $\log P(a_0 \mid a_{\text{tot}}, t_0, t_1, G) - \log P_{\text{HG}}(a_0 \mid a_{\text{tot}}, t_0, t_1)$ (strictly orthogonal to marginal `(k, n)`, eliminating marginal double-counting and guaranteeing $\mathbb{E}_{\text{exch}}[\exp(\Delta) \mid a_{\text{tot}}] = 1$), with an integrated Jeffreys `Beta(0.5, 0.5)` cis-haplotype mosaic marginal (no plug-in MLE) and adaptive local-refinement Gauss-Chebyshev quadrature for deep-coverage mosaic integration. For SVs, breakpoint support and discordant paired-end support are scored independently on their own calibrated channels with full per-contig ploidy propagation (haploid `1` / 2-element `PL` on `ploidy = 1` contigs) and coupled with two-sided local-flank AR(1) Negative-Binomial depth ratios.
4. **Dependence-Robust Global E-Gate & Empirical-Bayes `lfdr`:** Smooth composite mixture Bayes factors pass through class-stratified global E-value gates ($\bar{E}_t \ge 1/\alpha_0$, $\alpha_0 = 10^{-3}$) followed by concave Empirical-Bayes local FDR scoring and strict VCF v4.3 emission (`PL[GT] == 0` and `GQ <= floor(QUAL)` across 100% of calls, haploid `1` / 2-element `PL` on `ploidy = 1` contigs, and exact 6-element multiallelic `PL`).

### Native C++20 Streaming Lift-Over & Ploidy-Aware 36-State Mendelian Trio Joint Calling (v1.4.0)

- **Bounded-RAM Streaming Minimizer Lift-Over (`chiasm.align_to_bam`, `chiasm.align_batch_to_bam`):** Streams FASTQ/FASTA/uBAM inputs in bounded 64 Mb batches with multi-pass bounded-fan-in (`<= 64` open files) external `htslib` k-way sorted BAM merging (cutting peak RSS on 240 Mb 4%-error ONT reads from `970 MB -> 295 MB`, flat `O(1)` in depth, and restoring ONT 4%-error mean MAPQ from `33 -> 60`), uniform anchor thinning above `1M` minimizers for full-contig chromosome-scale alignment (`is_assembly=True`), and auto-CSI indexing for contigs `> 512 Mb`.
- **Ploidy-Aware 36-State Mendelian Trio Joint Caller (`chiasm.call_trio_joint`):** Reconciles phased haplotype assemblies and proband/parental read alignments using `CigarIndex`-accelerated genotyping, `O(N log N)` spatial-bin SV merging/NMS, unified `ChannelModel` indel likelihoods, EM-fitted parental genotype priors, auto-inferred per-contig ploidy (handling male `chrX` and `chrY` with `0` false Mendelian violations and VCF v4.3 2-element haploid `PL`s), and pure Bayesian `DE_NOVO` posteriors (tolerating sequencing-error reads at high parental depth), emitting bgzipped + `.tbi`-indexed VCF v4.3 with `INHERITANCE` (`PATERNAL`, `MATERNAL`, `BOTH`, `DE_NOVO`, `MENDELIAN_VIOLATION`, `UNTRANSMITTED`) and disjoint assembly vs read `PS` IDs.

---

## Benchmarks

![CHIASM v1.4.0 reference benchmark plate across Illumina, PacBio HiFi, and Oxford Nanopore (see table below for latest v1.5.0 metrics)](figures/fig1_giab_unified_benchmark.png)

All GIAB benchmarks evaluate **one identical zero-flag invocation** (`chiasm call -b in.bam -f ref.fa -r <region> -o out.vcf -t 16`, 16 threads) against real installed incumbents (`bcftools 1.25` single-threaded with `-X pacbio-ccs`/`-X ont` presets, `FreeBayes v1.0.2` single-threaded, `Sniffles2 2.8.1` `-t 16`, `cuteSV 2.1.4` `-t 16`) scored with `rtg vcfeval` (NIST GIAB v4.2.1 small variants, excluding `INFO/VCLASS="SV"`) and `truvari bench` (NIST GIAB T2T-Q100 v0.9 SVs $\ge 50$ bp). `HG002 chr22:20–30 Mb` and `HG003 chr20:10–20 Mb` were initially sealed in `v1.0.0` and re-evaluated across subsequent releases.

### Real NIST GIAB Benchmarks (`10 Mbp` slices, GRCh38, Zero Platform Flags)

| Split | Platform | Caller | SNP F1 | Indel F1 | SV F1 | SV GT Conc. | Time (s) |
|---|---|---|---:|---:|---:|---:|---:|
| **Dev `HG002 chr20`** | Illumina (61×) | **CHIASM v1.5** | **0.9956** | **0.9763** | 0.1928 | 0.8750 | **12.00**† |
| | | `bcftools` / `FreeBayes` | **0.9956** / 0.9809 | 0.9600 / 0.9285 | — | — | 78.5 / 129.2 |
|  | PacBio HiFi (50×) | **CHIASM v1.5** | **0.9990** | **0.9680** | **0.8730** | **0.8545** | **6.49**† |
| | | `bcftools` / `Sniffles2` / `cuteSV` | 0.9982 | 0.9305 | 0.8254 / 0.8167 | 0.8269 / 0.7959 | 56.9 / 5.7 / 1.4 |
|  | ONT UL R9.4.1 (44×) | **CHIASM v1.5** | **0.9596** | **0.3933** | **0.8062** | **0.8654** | **20.53**† |
| | | `bcftools` / `Sniffles2` / `cuteSV` | 0.8840 | —* | 0.7833 / 0.7805 | 0.8298 / 0.8542 | 52.1 / 22.8 / 5.0 |
| **Held-out `HG002 chr22`** | Illumina (59×) | **CHIASM v1.5** | 0.9879 | **0.9637** | 0.2137 | 0.8571 | **6.81** |
| | | `bcftools` / `FreeBayes` | **0.9886** / 0.9689 | 0.9521 / 0.9053 | — | — | 79.6 / 128.4 |
|  | PacBio HiFi (43×) | **CHIASM v1.5** | **0.9982** | **0.9425** | 0.6701 | **0.9077** | **4.64** |
| | | `bcftools` / `Sniffles2` / `cuteSV` | 0.9977 | 0.9199 | **0.7059** / 0.6784 | 0.8788 / 0.8276 | 53.5 / 5.1 / 1.2 |
|  | ONT UL R9.4.1 (43×) | **CHIASM v1.5** | **0.9618** | **0.3466** | **0.6961** | **0.9365** | **15.12** |
| | | `bcftools` / `Sniffles2` / `cuteSV` | 0.8825 | —* | 0.6897 / 0.5904 | 0.8667 / 0.8163 | 55.0 / 24.4 / 4.8 |
| **Held-out `HG003 chr20`** | Illumina (53×) | **CHIASM v1.5** | 0.9951 | **0.9757** | — | — | **6.38** |
| | | `bcftools` / `FreeBayes` | **0.9953** / 0.9803 | 0.9679 / 0.9156 | — | — | 69.8 / 117.3 |
|  | PacBio HiFi (48×) | **CHIASM v1.5** | **0.9987** | **0.9811** | — | — | **4.30** |
| | | `bcftools` | 0.9962 | 0.9464 | — | — | 57.2 |
|  | ONT UL R9.4.1 (83×) | **CHIASM v1.5** | **0.9720** | **0.3867** | — | — | **24.88** |
| | | `bcftools` | 0.9157 | —* | — | — | 81.2 |

*\*`bcftools -X ont` disables indel calling by default. All table timings are single-run cold-cache wall-clock seconds (`-t 16` for CHIASM, `Sniffles2`, `cuteSV`; single-threaded for `bcftools` and `FreeBayes`): vs single-threaded `bcftools`, CHIASM (`-t 16`) runs `6.5–11.7×` faster on Illumina (`6.38–12.00 s`), `8.8–13.3×` faster on HiFi (`4.30–6.49 s`), and `2.5–3.6×` faster on ONT (`15.12–24.88 s`). †Separate warm-cache single-run `dev HG002 chr20` timings (peak RSS): Illumina `5.61 s` (`900 MB`), HiFi `3.47 s` (`793 MB`), ONT `12.35 s` (`2.97 GB`).*

### Key `v1.5.0` Improvements & Honest Trade-Offs vs `v1.4.0`
- **Exact probabilistic, realignment, and consensus gains:**
  - **ONT R9.4.1 gains across all 3 splits:** `dev chr20` SNP `0.9589 -> 0.9596`, indel `0.3845 -> 0.3933` (`+0.88 pp`), SV `0.8000 -> 0.8062` (`+0.62 pp`), GT `0.8600 -> 0.8654`; held-out `chr22` SNP `0.9549 -> 0.9618` (`+0.69 pp`), indel `0.3393 -> 0.3466` (`+0.73 pp`), SV `0.6742 -> 0.6961` (`+2.19 pp`, surpassing `Sniffles2` `0.6897`); held-out `HG003` SNP `0.9714 -> 0.9720`, indel `0.3808 -> 0.3867` (`+0.59 pp`).
  - **Held-out `chr22` HiFi SV & Illumina 30× indels:** `chr22` HiFi SV `0.6632 -> 0.6701` (`+0.69 pp`), GT `0.9062 -> 0.9077`; `30×` Illumina `HG002 chr20` indel `0.9540 -> 0.9569` (`+0.29 pp`, `16–49 bp` indel false negatives cut `16 -> 9`), SNP `0.9932 -> 0.9933`; `61×` `dev` Illumina indel `0.9753 -> 0.9763` (`+0.10 pp`).
  - **Held-out `chr22` SNP GQ calibration (`0–20 -> 80–100` bins):** HiFi mid-range inversion resolved (`100.0% -> 100.0% -> 92.5% -> 96.2% -> 99.9%` in v1.4.0 to **`71.4% -> 86.0% -> 100.0% -> 99.9% -> 99.9%`** in v1.5.0); ONT `80.6% -> 94.3% -> 99.6% -> 99.9% -> 99.8%`; Illumina `65.0% -> 82.7% -> 94.3% -> 96.9% -> 99.3%`.
  - **Speed & peak RSS (`10 Mbp`, `-t 16`):** Cold `dev` times were `12.00 s` (Illumina), `6.49 s` (HiFi), and `20.53 s` (ONT); warm-cache `dev` times (peak RSS) were `5.61 s` (`900 MB`), `3.47 s` (`793 MB`), and `12.35 s` (`2.97 GB`); cold `HG003` 83× ONT dropped `48.70 s -> 24.88 s`.
  - **Structural & edge-case fixes:** Synchronized realigned `alt_reads`/`alt2_reads`/`is_strong_het` into Cavity BP; raised stale `300 kb` split-read SV guard to `50 Mb`; propagated `chrom_ploidy` into SV scoring and haploid `1` / 2-element `PL` emission; restored reverse-strand (`p_rev == 1`) split-read insertion extraction; replaced frame-shifting proportional rescaling with deterministic `k`-mer Jaccard medoid consensus; fixed `native_align` base-level AS `MAPQ` override on long segmental duplications; skipped the absent parent's prior/transmission marginal in mother–son `chrX` and father–son `chrY` duo genotype posteriors with normalized haploid parental priors (duo inheritance labels unchanged from v1.4.0); fixed trio coalesced multiallelic `PL` arguments (`k_het_emp`, signed indel length, HP flag).
  - **Nulls & adversarial contracts:** `0 / 0 / 0` pure-null FPs; `0/20` tested mosaic-trap FPs on both Illumina (`20` active) and HiFi (`3` active; `4/5` recalled at 5% HiFi, `5/5` at 15% both); Element 30× short-read SV maintained at `7/10` (`P = 0.700`, `3` FP); `40×` ONT stress SM F1 `0.9086 -> 0.9518` (`+4.32 pp`); `10×` Illumina stress SM F1 `0.8810 -> 0.8876` (`+0.66 pp`); `0` `PL[GT] != 0` and `0` `GQ > floor(QUAL)` across all `157,362` GIAB records.
- **Honest trade-offs & deferred items vs `v1.4.0`:**
  - Removing marginal `(k, n)` double-counting from the phased `0/1` likelihood (and switching from confidence-weighted to raw posterior soft counts) reduced marginal 1-bp homopolymer recall on PacBio HiFi (`dev` indel `0.9725 -> 0.9680`, `chr22` `0.9527 -> 0.9425`, `HG003` `0.9837 -> 0.9811`) and slightly on `chr22` Illumina (`0.9664 -> 0.9637`) and `HG003` Illumina (`0.9760 -> 0.9757`); held-out `chr22` ONT SV GT concordance shifted `0.9500 -> 0.9365`; `40×` Illumina stress SM F1 shifted `0.9944 -> 0.9889` and `10×` HiFi stress `0.9205 -> 0.9174`.
  - Three candidate changes were empirically evaluated and **not** adopted in `v1.5.0`: (1) full-spectrum 4-component Pass-0 BB-EM and BB-EM null-tail weighting (lifted ONT indel F1 to `0.4227`, but collapsed `L10+` dispersion on HiFi/Illumina when mixing J-shaped `alpha < 1` nulls with polymorphic repeats; `k_het_emp`/`k_hom_emp` therefore remain clamped at `250/150` on clean `dev` Illumina/HiFi); (2) truncated-normal PE SV ascertainment with breakpoint-spanning fragment counts (lifted Illumina SV GT to `1.0000` and ONT SV GT to `0.9020`, but dropped `dev` Illumina SV F1 `0.1928 -> 0.1519` and Element 30× precision `0.700 -> 0.636`); and (3) `150 bp` net-indel VNTR merging (dropped `dev` HiFi SV F1 `0.8730 -> 0.8413`).

### Key `v1.4.0` Improvements & Honest Trade-Offs vs `v1.3.0`
- **Canonicalization & scale gains (after removing legacy thresholded phasing/MAPQ/read-end/multiallelic/mosaic/PE ladders):**
  - **Indel F1 gains across platforms (driven by exact symmetric `p_het`, orthogonal phased likelihoods, EM-weighted Pass-0 `p_rl`, and symmetric 6-state phased multiallelic `PL`):** `dev chr20` Illumina `0.9700 -> 0.9753`, HiFi `0.9637 -> 0.9725`, ONT `0.3786 -> 0.3845`; `chr22` HiFi `0.9258 -> 0.9527` (`+2.69 pp`), ONT `0.3311 -> 0.3393`; `HG003` Illumina `0.9714 -> 0.9760`, HiFi `0.9650 -> 0.9837` (`+1.87 pp`), ONT `0.3743 -> 0.3808`.
  - **30× Illumina `HG002 chr20` indel gain:** `0.9426 -> 0.9540` (`P=0.9658`, `R=0.9425`; SNP `0.9932`).
  - **Element 30× short-read SV precision maintained at `0.700`** (`7/10`, `3` FP) and `dev` Illumina SV rose `0.1905 -> 0.1928` (`P=0.571`), while `dev` ONT SV reached `0.8000` and `chr22` ONT SV jumped `0.6596 -> 0.6742`.
  - **Held-out `chr22` SNP GQ calibration (`0-20 -> 80-100` bins, sample-fitted `k_het_emp`/`k_hom_emp`):** Illumina `65.8% -> 84.1% -> 94.3% -> 96.3% -> 99.3%`, ONT `78.5% -> 95.4% -> 99.7% -> 99.6% -> 99.8%`, HiFi `100.0% -> 100.0% -> 92.5% -> 96.2% -> 99.9%`.
  - **Scale & all-settings fixes:** `native_align` 240 Mb peak RSS `970 MB -> 295 MB` (flat `O(1)` in depth, `<= 64`-FD multi-pass k-way merge) + ONT 4%-error MAPQ `33 -> 60` + exact 12 Mb contig alignment; covered-base auto-ploidy (male `chrX`/`chrY` trio `0` false Mendelian violations, half-covered diploid contigs preserved); RNA-seq `5000N` splice guard `0` false `DEL` SVs; 50/50 strand-balanced FR overlapping-mate deduplication; pure Bayesian de novo calling tolerating `1/100` parental error reads.
- **Honest trade-offs vs `v1.3.0`:**
  - `chr22` Illumina indel `0.9666 -> 0.9664`, `chr22` Illumina SV `0.2154 -> 0.2137`, `chr22` HiFi SV `0.6736 -> 0.6632`, `chr22` ONT SNP `0.9592 -> 0.9549` (while `chr22` ONT indel/SV both improved).
  - `10×` Illumina synthetic stress SM F1 `0.8836 -> 0.8810` (DEL `5 -> 4/6`, `0` FP), `40×` synthetic stress SM F1 `1.0000 -> 0.9944` (Illumina) and `0.9292 -> 0.9086` (ONT), and `100×` Illumina 10% mosaic recall `4/5 -> 2/5` (from using the exact derived FWER bar `ln(N) + ln(1/1e-3)`).
  - `10 Mbp` wall time increased vs `v1.3.0` (`7.28–8.07 s` Illumina, `4.80–5.65 s` HiFi, `15.19–48.70 s` ONT) due to `uint32_t` saturation-free counters and `CigarIndex`-sliced local micro-assembly.

### Nulls, Adversarial Stress & Strict VCF v4.3 Contracts

![CHIASM v1.4.0 4-arm paradigm ablation, mosaic traps, stress tests, and GQ calibration](figures/fig2_paradigm_ablation_and_adversarial.png)

- **Pure variant-free nulls:** **`0 / 0 / 0`** false positives across Illumina, HiFi, and ONT.
- **100× Somatic mosaics & artifact traps (`v1.5.0`):** **`0/20`** tested artifact-trap FPs on both Illumina (`20` active) and HiFi (`3` active) (`5/5` at 15% on both platforms, `4/5` phased HiFi at 5%).
- **40× synthetic stress (`v1.5.0`):** Small-variant F1 **`0.9889`** (Illumina), **`1.0000`** (HiFi), **`0.9518`** (ONT); `0` false SVs across all three `10×` platforms; on `40×` Illumina, `0` false SVs when matching partial short-read assembled `INS` calls by position (`3` partial-length `INS` calls are counted as FP under a strict `>= 0.5` reciprocal-size rule, identical to `v1.4.0` on the same evaluator; `40×` HiFi `3` FP, ONT `2` FP, also identical to `v1.4.0`).
- **VCF v4.3 semantic audit across all `157,362` GIAB records (`v1.5.0`):** `0` `PL[GT] != 0`, `0` `GQ > floor(QUAL)`, `0` format/padding/bounds violations; bit-exact thread determinism (`1/4/16`), read-order permutation invariance (up to `160×+`), and read-name invariance.

---

## Installation & Quick Start

Precompiled wheels (`manylinux_2_28` `x86_64`/`aarch64` and macOS `arm64`/`x86_64` with statically linked `htslib 1.21`) install without a C++ compiler:

```bash
pip install chiasm
chiasm call -b sample.bam -f reference.fa -o calls.vcf -t 16
```

```python
import chiasm

# Single-sample calling (BAM or CRAM)
summary = chiasm.call_variants("sample.bam", "reference.fa", "calls.vcf", threads=16)

# Bounded-RAM streaming lift-over (FASTQ / FASTA / uBAM -> sorted indexed BAM)
st = chiasm.align_to_bam("reference.fa", "reads.fq.gz", "sample.bam", sample_name="PROBAND", threads=16)

# Ploidy-aware 36-state Mendelian trio joint calling (proband + optional phased assemblies + parents)
trio = chiasm.call_trio_joint(
    ref_path="reference.fa",
    proband_bam="proband.bam",
    maternal_bam="mother.bam",
    paternal_bam="father.bam",
    out_vcf="trio.vcf.gz",
    threads=16,
)
```

---

## Principal Fixed Structural Constants

CHIASM exposes **zero dataset-specific tuning knobs or sequencing-platform presets** (`is_assembly=True` in `align_to_bam` switches contig-chaining parameters vs reads); sequencing error rates, per-contig covered-base ploidy, genotype dispersions (`k_het_emp`, `k_hom_emp`), and discordant-pair tail nulls (`eps_pe_tail`, `kappa_pe_tail`) are self-calibrated directly from the input alignments. Principal fixed structural constants remaining in `src/chiasm_core/`:

| Component | Principal Fixed Constants | Role |
|---|---|---|
| Global E-value gates (`stats.hpp`, `caller.hpp`) | $\alpha_0 = 10^{-3}$, germline `QUAL >= 13` ($\text{lfdr} \le 0.05$), mosaic `QUAL >= 25` & `ln(N) + ln(1/alpha_0)` | Genome-wide FWER & local-FDR reporting bounds |
| Pass-0 calibration (`channel.hpp`) | `<= 16` interior `25 kb` windows, `N_HPB = 8` HP buckets (`1..10+`), `kappa in [8, 5000]`, `k_het in [18, 250]`, `k_hom in [12, 150]`, ploidy `8 × 4 kb` depth ratio `< 0.72` + `4 × 8 kb` het guard (`dp >= 12`, VAF `0.30–0.70` het / `>= 0.85` hom, `>= 4` hets & `>= 25%` of variant sites) | Stratified sampling, numerical regularization & hemizygous detection |
| Realignment & DBG (`rle_align.hpp`, `caller.hpp`) | DBG `k = 21`/`31` (`min_kmer >= 2`, min slice `25 bp`, slice cap `380 bp`, clip pads `55`/`+20`/`+12 bp`, NW scores `+2/−4/−6/−1`, max `3` indels/path), Pair-HMM gap-extend `0.45`, adaptive band `[10, 128]`, window flank `16 bp`, `CigarIndex` stride `16`, DM-eligible HP pass-1 realignment gate `2.0` (vs `4.5`), DM activation `hn >= 6`, DM strand-artifact `κ = 3.5`, fixed `p_rl_base` shrinkage prior `20` reads, medoid `k = 7`/`9` (cap `64` reads) | Local micro-assembly, semi-global RLE-Forward DP, DM scoring & consensus |
| Cavity BP & SV calling (`cavity_phase.hpp`, `sv_flow.hpp`) | Self-stopping edge-message BP (`tol = 1e-3`, damping `0.5`, max `15` sweeps, phase-vote floor `|h| >= 0.15`), exact full-support conditional LLR sum (no node cap), SV floor `50 bp`, split-read cap `50 Mb`, `sup >= 3`, `log_bf_tot >= 6.5`, multiallelic `GQ >= 6` | Factor-graph convergence & community SV threshold |
| Trio joint calling (`trio_joint.hpp`) | Human germline de novo prior $1.2 \times 10^{-8}$ (default), assembly error floor $10^{-3}$, SV merge `250 bp` / `70%` | Mendelian prior, assembly-read reconciliation & SV deduplication |
| Streaming lift-over (`native_align.hpp`) | `64 Mb` streaming batch size, `<= 64` merge fan-in, `1M` minimizer thinning cap, minimizer `k = 19, w = 10`, CSI threshold `512 Mb` | Bounded-RAM external sort & seed indexing |

---

## Honest Limitations

- **Real-world whole-genome scale:** Single-sample `caller.hpp` still aggregates genome-wide candidate summaries in memory before final VCF emission (though moved-from chunk buffers are freed immediately and `htslib` handles are persistent per thread); full-scale 3.1 Gb 30–50× WGS benchmarks against `GATK HaplotypeCaller`, `DeepVariant`, `Clair3`, and `Manta` (including **ONT R10.4.1**) remain ongoing validation work. Note also `paper/CHIASM.pdf` reflects the earlier manuscript build; the latest verified `v1.4.0` numbers and refreshed plates are shown above.
- **Short-read SVs & legacy ONT R9.4.1 indels:** Short-read SV F1 on T2T-Q100 (`0.19–0.21`) is bounded by repeat-rich insertions exceeding 150 bp read length, and legacy 2020 ONT R9.4.1 indels (`34–38%` F1 vs `bcftools 0%`) remain below deep-learning R10.4.1 callers.
- **SV scope & utility exports:** Split-read SVs are currently intra-chromosomal (`<= 50 Mb`); `convex_rl_deconvolve` and the optional CUDA `batch_log_sfbb_null` kernel are exposed as standalone library utilities rather than executing inside the main CPU/OpenMP BAM calling loop.

---

## Citation & License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See `CITATION.cff` and `LICENSE`.
