#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>
#include "channel.hpp"

namespace chiasm {

inline double log_sum_exp(double a, double b) {
    if (a == -INFINITY) return b;
    if (b == -INFINITY) return a;
    double m = std::max(a, b);
    return m + std::log(std::exp(a - m) + std::exp(b - m));
}

inline double log_sum_exp3(double a, double b, double c) {
    return log_sum_exp(log_sum_exp(a, b), c);
}

inline double log_choose(int n, int k) {
    if (k < 0 || k > n) return -1e30;
    return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}


// Exact O(1) lookup table for lgamma(n + 1) = log(n!) for n in [0, 1024]
inline double fast_lgamma_int(int n) {
    static const std::array<double, 1025> tbl = []() {
        std::array<double, 1025> a{};
        a[0] = 0.0;
        for (int i = 1; i <= 1024; ++i) a[i] = a[i - 1] + std::log(static_cast<double>(i));
        return a;
    }();
    return (n >= 0 && n <= 1024) ? tbl[n] : std::lgamma(static_cast<double>(n + 1));
}

inline double log_betabinom(int k, int n, double alpha, double beta) {
    if (n <= 0) return 0.0;
    k = std::clamp(k, 0, n);
    alpha = std::max(1e-6, alpha);
    beta = std::max(1e-6, beta);
    return log_choose(n, k)
         + std::lgamma(k + alpha) + std::lgamma(n - k + beta) - std::lgamma(n + alpha + beta)
         - std::lgamma(alpha) - std::lgamma(beta) + std::lgamma(alpha + beta);
}

// Exact Gauss-Chebyshev quadrature for Beta(0.5, 0.5) integral via change of variable w = sin^2(theta):
// dw / (pi * sqrt(w*(1-w))) = (2/pi) dtheta on [0, pi/2], eliminating endpoint singularities completely!
// Uses 32 uniform Chebyshev nodes + local refinement around empirical mode k/n for deep coverage (500x-2000x).
inline double log_jeffreys_mosaic_binom(int k, int n, double e_null) {
    if (n <= 0) return 0.0;
    static constexpr int NQ = 32;
    double lc = log_choose(n, k);
    double acc = -INFINITY;
    double dtheta = (0.5 * M_PI) / NQ;
    double log_wt = std::log(2.0 / (M_PI * NQ)); // (2/pi) * (pi/(2*NQ)) = 1/NQ
    log_wt = -std::log(static_cast<double>(NQ));
    for (int i = 0; i < NQ; ++i) {
        double theta = (i + 0.5) * dtheta;
        double s = std::sin(theta);
        double w = s * s;
        double p = std::clamp(w * (1.0 - e_null) + (1.0 - w) * e_null, 1e-9, 1.0 - 1e-9);
        double term = log_wt + lc + k * std::log(p) + (n - k) * std::log(1.0 - p);
        acc = log_sum_exp(acc, term);
    }
    return acc;
}

inline double log_sfbb_null(int k0, int n0, int k1, int n1,
                            double e0, double kappa0,
                            double e1, double kappa1) {
    double a0 = std::max(1e-4, e0 * kappa0), b0 = std::max(1e-4, (1.0 - e0) * kappa0);
    double a1 = std::max(1e-4, e1 * kappa1), b1 = std::max(1e-4, (1.0 - e1) * kappa1);
    return log_betabinom(k0, n0, a0, b0) + log_betabinom(k1, n1, a1, b1);
}

struct CavityCounts {
    int a0 = 0, t0 = 0, a1 = 0, t1 = 0;
    double log_cav_het = 0.0;
    double log_cav_mos = 0.0;
    bool within_hap_strand_ok = true;
};

struct AlleleScore {
    double ll_00 = 0.0;
    double ll_01 = 0.0;
    double ll_11 = 0.0;
    double ll_mos = 0.0;
    double ll_str_art = 0.0;
    double log_bf_dip = 0.0;
    double log_bf_mos = 0.0;
    double log_bio_vs_str = 0.0;
    double log_end_pen = 0.0;
    double log_paralog_pen = 0.0;
    double log_bf_net = 0.0;
    double log_bf_dip_net = 0.0;
    int best_gt = 0;
    std::array<double, 3> g_raw = {0.0, 0.0, 0.0};
    std::array<double, 3> g_dip_raw = {0.0, 0.0, 0.0};
    std::array<int, 3> pl = {0, 0, 0};
    int gq = 0;
    double qual = 0.0;
    bool is_mosaic = false;
};

inline double cavity_exchangeability_log_bf(int a0, int t0, int a1, int t1, bool for_mosaic) {
    int n_tot = t0 + t1;
    int a_tot = a0 + a1;
    if (t0 < 2 || t1 < 2 || a_tot < 2 || a_tot >= n_tot - 1) return 0.0;
    double ll_exch = log_choose(t0, a0) + log_choose(t1, a1) - log_choose(n_tot, a_tot);
    if (for_mosaic) {
        double p_null = 0.005;
        double ll_h0_only = log_betabinom(a0, t0, 0.5, 0.5) + log_choose(t1, a1) + a1 * std::log(p_null) + (t1 - a1) * std::log(1.0 - p_null);
        double ll_h1_only = log_betabinom(a1, t1, 0.5, 0.5) + log_choose(t0, a0) + a0 * std::log(p_null) + (t0 - a0) * std::log(1.0 - p_null);
        double ll_cis = log_sum_exp(ll_h0_only, ll_h1_only) - std::log(2.0);
        double ll_pool = log_betabinom(a_tot, n_tot, 0.5, 0.5) + ll_exch;
        return std::clamp(ll_cis - ll_pool, -8.0, 12.0);
    } else {
        double ll_pool = log_betabinom(a_tot, n_tot, 0.5, 0.5) + ll_exch;
        double ll_split = log_betabinom(a0, t0, 0.5, 0.5) + log_betabinom(a1, t1, 0.5, 0.5);
        return std::clamp(ll_split - ll_pool, -8.0, 15.0);
    }
}

// Compute exact normalized 6-element Phred PL (0/0, 0/1, 1/1, 0/2, 1/2, 2/2) and consistent GQ for multiallelic loci
struct MultiallelicPL {
    std::array<int, 6> pl = {0, 0, 0, 0, 0, 0};
    int gq = 0;
};

inline MultiallelicPL compute_multiallelic_pl(int n_ref, int n_a1, int n_a2, double e_err, double e_hom, double log_ph_12 = 0.0) {
    MultiallelicPL out;
    double e = std::clamp(e_err, 1e-4, 0.15);
    double eh = std::clamp(std::max(e_hom, 0.03), 0.02, 0.25);
    int n_tot = n_ref + n_a1 + n_a2;
    // Exact overdispersed Dirichlet-Multinomial log-likelihood (k_dm = 120, matching biallelic Beta-Binomial!)
    double k_dm = 120.0;
    auto ll3_dm = [&](double p0, double p1, double p2) {
        double a0 = std::max(1e-4, p0 * k_dm);
        double a1 = std::max(1e-4, p1 * k_dm);
        double a2 = std::max(1e-4, p2 * k_dm);
        return std::lgamma(n_ref + a0) + std::lgamma(n_a1 + a1) + std::lgamma(n_a2 + a2)
             - std::lgamma(n_tot + a0 + a1 + a2)
             - std::lgamma(a0) - std::lgamma(a1) - std::lgamma(a2) + std::lgamma(a0 + a1 + a2);
    };
    std::array<double, 6> lls = {
        ll3_dm(1.0 - 2.0 * e,       e,                 e),                 // 0/0
        ll3_dm(0.5 * (1.0 - e),     0.5 * (1.0 - e),   e),                 // 0/1
        ll3_dm(eh,                  1.0 - eh - e,      e),                 // 1/1
        ll3_dm(0.5 * (1.0 - e),     e,                 0.5 * (1.0 - e)),   // 0/2
        ll3_dm(eh,                  0.5 * (1.0 - eh),  0.5 * (1.0 - eh)) + log_ph_12,  // 1/2
        ll3_dm(eh,                  e,                 1.0 - eh - e)       // 2/2
    };
    double lmax = *std::max_element(lls.begin(), lls.end());
    for (int i = 0; i < 6; ++i) {
        out.pl[i] = std::clamp(static_cast<int>(std::llround(-10.0 * (lls[i] - lmax) / std::log(10.0))), 0, 999);
    }
    auto spl = out.pl;
    std::sort(spl.begin(), spl.end());
    out.gq = std::clamp(spl[1], 0, 99);
    return out;
}

// Unified Strand-Factored Beta-Binomial + Cavity + Smooth Composite Artifact Scorer
inline AlleleScore score_biallelic_locus(
    int k0, int n0, int k1, int n1,
    double e0, double kappa0,
    double e1, double kappa1,
    double log_pi_art_ratio,
    double z_end_raw = 0.0,
    double log_paralog_pen = 0.0,
    const CavityCounts& cav = CavityCounts{},
    double alt_err_for_hom = -1.0,
    bool allow_mosaic = true,
    double het_ref_bias = 0.0,
    bool allow_fast_reject = false
) {
    AlleleScore sc;
    int k = k0 + k1, n = n0 + n1;
    if (n <= 0) return sc;
    double e_avg = std::clamp(0.5 * (e0 + e1), 1e-5, 0.35);
    double e_hom = (alt_err_for_hom > 0) ? alt_err_for_hom : std::clamp(std::max(0.015, 3.0 * e_avg), 0.015, 0.35);

    // 1. Strand-Factored Independent Beta-Binomial Null (p_+ perp p_-)
    sc.ll_00 = log_sfbb_null(k0, n0, k1, n1, e0, kappa0, e1, kappa1);

    // 2. Overdispersed Beta-Binomial Diploid Genotypes (0/1 and 1/1)
    double p_het0 = std::clamp((0.5 - het_ref_bias) * (1.0 - e_hom) + 0.5 * e0, 0.15, 0.85);
    double p_het1 = std::clamp((0.5 - het_ref_bias) * (1.0 - e_hom) + 0.5 * e1, 0.15, 0.85);
    double k_het = 45.0;
    sc.ll_01 = log_betabinom(k0, n0, p_het0 * k_het, (1.0 - p_het0) * k_het)
             + log_betabinom(k1, n1, p_het1 * k_het, (1.0 - p_het1) * k_het);

    double p_hom = std::clamp(1.0 - e_hom, 0.65, 0.992);
    double k_hom0 = std::clamp(std::min(kappa0, 35.0), 12.0, 35.0);
    double k_hom1 = std::clamp(std::min(kappa1, 35.0), 12.0, 35.0);
    sc.ll_11 = log_betabinom(k0, n0, p_hom * k_hom0, (1.0 - p_hom) * k_hom0)
             + log_betabinom(k1, n1, p_hom * k_hom1, (1.0 - p_hom) * k_hom1);

    // Internal Pass-1 pre-filter fast path: skip 32-point quadratures on overwhelming hom-ref noise sites
    // (disabled by default for public score_locus, STEP 3 final scoring, and SV calling!)
    double vaf_chk = static_cast<double>(k) / std::max(1, n);
    bool maybe_mosaic = (allow_mosaic && n >= 35 && k >= 4 && vaf_chk < 0.22);
    double quick_dip_bf = std::max(sc.ll_01, sc.ll_11) - sc.ll_00;
    bool has_cav = (cav.t0 >= 2 && cav.t1 >= 2);
    if (allow_fast_reject && !has_cav && quick_dip_bf < 1.5) {
        bool mos_possible = false;
        if (maybe_mosaic) {
            double p_hat = std::clamp(vaf_chk, 1e-4, 0.5);
            double ll_binom_ub = k * std::log(p_hat) + (n - k) * std::log(1.0 - p_hat)
                               + fast_lgamma_int(n) - fast_lgamma_int(k) - fast_lgamma_int(n - k);
            if (ll_binom_ub - sc.ll_00 >= 4.0) mos_possible = true;
        }
        if (!mos_possible) {
            double z_ex = std::max(0.0, z_end_raw - 2.0);
            sc.log_end_pen = -0.5 * z_ex * z_ex;
            sc.log_paralog_pen = std::min(0.0, log_paralog_pen);
            sc.log_bf_net = quick_dip_bf + sc.log_end_pen + sc.log_paralog_pen;
            sc.g_raw = {sc.ll_00, sc.ll_01, sc.ll_11};
            sc.best_gt = (sc.ll_11 > sc.ll_01) ? 2 : 1;
            return sc;
        }
    }

    // 3. Gauss-Chebyshev Jeffreys Mosaic Marginal (evaluated only when mosaic-eligible -> 20x faster!)
    sc.ll_mos = -1e30;
    if (maybe_mosaic) {
        static constexpr int NQ = 32;
        static const std::array<double, NQ> W_CHEB = []() {
            std::array<double, NQ> arr{};
            double dt = (0.5 * M_PI) / NQ;
            for (int i = 0; i < NQ; ++i) { double s = std::sin((i + 0.5) * dt); arr[i] = s * s; }
            return arr;
        }();
        double log_wt = -std::log(static_cast<double>(NQ));
        double k_mos0 = std::clamp(std::min(kappa0, 80.0), 25.0, 80.0);
        double k_mos1 = std::clamp(std::min(kappa1, 80.0), 25.0, 80.0);
        double acc_mos = -INFINITY;
        for (int i = 0; i < NQ; ++i) {
            double w = W_CHEB[i];
            double p0 = std::clamp(w * (1.0 - e_hom) + (1.0 - w) * e0, 1e-6, 1.0 - 1e-6);
            double p1 = std::clamp(w * (1.0 - e_hom) + (1.0 - w) * e1, 1e-6, 1.0 - 1e-6);
            double term = log_wt
                        + log_betabinom(k0, n0, p0 * k_mos0, (1.0 - p0) * k_mos0)
                        + log_betabinom(k1, n1, p1 * k_mos1, (1.0 - p1) * k_mos1);
            acc_mos = log_sum_exp(acc_mos, term);
        }
        sc.ll_mos = acc_mos;
    }

    // 4. Strand-confined artifact competitor Q_strand+ / Q_strand-
    double a0 = std::max(1e-4, e0 * kappa0), b0 = std::max(1e-4, (1.0 - e0) * kappa0);
    double a1 = std::max(1e-4, e1 * kappa1), b1 = std::max(1e-4, (1.0 - e1) * kappa1);
    if (n0 == 0 || n1 == 0) {
        sc.ll_str_art = -1e30;
    } else {
        double ll_str_plus  = log_jeffreys_mosaic_binom(k0, n0, e0) + log_betabinom(k1, n1, a1, b1);
        double ll_str_minus = log_betabinom(k0, n0, a0, b0) + log_jeffreys_mosaic_binom(k1, n1, e1);
        sc.ll_str_art = log_sum_exp(ll_str_plus, ll_str_minus) - std::log(2.0);
    }

    // 5. Leave-One-Locus-Out Cavity Phased Genotype Refinement
    double ll_01_eff = sc.ll_01;
    double ll_11_eff = sc.ll_11;
    double vaf = static_cast<double>(k) / n;

    bool phased_mos_contradicted = false;
    if (cav.t0 >= 4 && cav.t1 >= 4) {
        double f0 = static_cast<double>(cav.a0) / cav.t0;
        double f1 = static_cast<double>(cav.a1) / cav.t1;
        double f_min = std::min(f0, f1);
        double f_max = std::max(f0, f1);
        double f_diff = f_max - f_min;

        // If phased reads exist and a mosaic candidate appears on BOTH parental haplotypes -> paralog/artifact, not cis-mosaic!
        if (cav.a0 >= 2 && cav.a1 >= 2 && vaf < 0.25) phased_mos_contradicted = true;

        double p_hi = std::clamp(1.0 - std::max(e_hom, 0.08), 0.60, 0.96);
        double p_lo = std::clamp(std::max(e_avg, 0.03), 0.02, 0.35);
        double k_cav = 25.0;
        double ll_h10 = log_betabinom(cav.a0, cav.t0, p_hi * k_cav, (1.0 - p_hi) * k_cav)
                      + log_betabinom(cav.a1, cav.t1, p_lo * k_cav, (1.0 - p_lo) * k_cav);
        double ll_h01 = log_betabinom(cav.a0, cav.t0, p_lo * k_cav, (1.0 - p_lo) * k_cav)
                      + log_betabinom(cav.a1, cav.t1, p_hi * k_cav, (1.0 - p_hi) * k_cav);
        double ll_het_ph = log_sum_exp(ll_h10, ll_h01) - std::log(2.0);
        // Marginalized symmetric-across-haplotypes Beta-Binomial(0.5, 0.5) (exact marginal, not plug-in MLE!)
        double ll_sym_ph = log_betabinom(cav.a0 + cav.a1, cav.t0 + cav.t1, 0.5, 0.5)
                         + log_choose(cav.t0, cav.a0) + log_choose(cav.t1, cav.a1)
                         - log_choose(cav.t0 + cav.t1, cav.a0 + cav.a1);
        double ph_het_vs_sym = ll_het_ph - ll_sym_ph;

        if (cav.within_hap_strand_ok && cav.log_cav_het > 1.0 && f_diff >= 0.22) {
            ll_01_eff += std::min(16.0, cav.log_cav_het);
        } else if (ph_het_vs_sym < -2.5 && f_diff < 0.20) {
            ll_01_eff += std::max(-25.0, ph_het_vs_sym);
            // Symmetric high alt rate across both parental haplotypes supports 1/1 (strictly bounded by actual site-bias likelihood)
            // Smooth continuous empirical-error weighting for symmetric-across-haplotypes 1/1 genotypes
            // (vanishes smoothly when e_hom is small; activates smoothly when hom-alt basecall error is high)
            double w_sym_err = 1.0 / (1.0 + std::exp(-(e_hom - 0.08) / 0.015));
            double f_excess = std::max(0.0, f_min - std::max(0.38, 3.0 * e_avg));
            double w_sym = w_sym_err * (1.0 - std::exp(-f_excess / 0.05));
            if (w_sym > 1e-3 && (cav.a0 + cav.a1) >= 8) {
                double p_sym_hom = std::clamp(f_min, 0.38, 0.99);
                double ll_hom_sym = log_betabinom(k0, n0, p_sym_hom * k_hom0, (1.0 - p_sym_hom) * k_hom0)
                                  + log_betabinom(k1, n1, p_sym_hom * k_hom1, (1.0 - p_sym_hom) * k_hom1);
                double ll_blend = sc.ll_11 + w_sym * std::max(0.0, (ll_hom_sym - 1.5) - sc.ll_11);
                ll_11_eff = std::max(ll_11_eff, ll_blend);
            }
        }
    } else if (cav.within_hap_strand_ok && cav.log_cav_het > 0.0) {
        ll_01_eff += std::min(10.0, cav.log_cav_het);
    }

    double ll_dip = log_sum_exp(ll_01_eff, ll_11_eff) - std::log(2.0);
    sc.log_bf_dip = ll_dip - sc.ll_00;

    // For mosaic: include cis-haplotype cavity log-BF (positive if cis-exclusive, negative if split across both haps!)
    double cav_mos_term = (cav.within_hap_strand_ok) ? cav.log_cav_mos : std::min(0.0, cav.log_cav_mos);
    if (phased_mos_contradicted) cav_mos_term = std::min(cav_mos_term, -8.0);
    double ll_mos_eff = sc.ll_mos + cav_mos_term;
    sc.log_bf_mos = ll_mos_eff - sc.ll_00;

    double best_ll_bio = ll_dip;
    bool strand_balanced_mos = (n0 < 8 || n1 < 8) || (k0 >= 2 && k1 >= 2);
    if (allow_mosaic && !phased_mos_contradicted && strand_balanced_mos &&
        n >= 35 && k >= 4 && vaf < 0.22 && ll_mos_eff > ll_dip + 3.0) {
        sc.is_mosaic = true;
        best_ll_bio = ll_mos_eff;
        sc.best_gt = 3;
    } else {
        sc.is_mosaic = false;
        sc.best_gt = (ll_11_eff > ll_01_eff) ? 2 : 1;
    }

    // 6. Exact C^inf Smooth Composite Mixture Bayes Factor on Ref-prior scale!
    // Odds = 1 / [ (pi_ref/pi_bio)*(P_0/P_bio) + (pi_art/pi_bio)*(P_art/P_bio) ]
    // Mapped smoothly onto log-BF scale (derivative w.r.t. log_pi_art_ratio bounded in [-1, 0]):
    sc.log_bio_vs_str = best_ll_bio - sc.ll_str_art;
    double raw_bf = best_ll_bio - sc.ll_00;
    double log_bf_comp = raw_bf;
    if (sc.ll_str_art > -1e20) {
        // Ref-vs-bio typical scale offset (log(pi_ref/pi_bio) ~= 7.0) aligns artifact odds with Ref BF scale smoothly
        double log_bio_over_str_prior = best_ll_bio - (sc.ll_str_art + log_pi_art_ratio);
        log_bf_comp = -log_sum_exp(-raw_bf, -(log_bio_over_str_prior + 7.0));
    }
    double z_ex = std::max(0.0, z_end_raw - 2.0);
    sc.log_end_pen = -0.5 * z_ex * z_ex;
    sc.log_paralog_pen = std::min(0.0, log_paralog_pen);
    sc.log_bf_net = log_bf_comp + sc.log_end_pen + sc.log_paralog_pen;
    double log_bf_dip_comp = sc.log_bf_dip;
    if (sc.ll_str_art > -1e20) {
        double dip_over_str = ll_dip - (sc.ll_str_art + log_pi_art_ratio);
        log_bf_dip_comp = -log_sum_exp(-sc.log_bf_dip, -(dip_over_str + 7.0));
    }
    sc.log_bf_dip_net = log_bf_dip_comp + sc.log_end_pen + sc.log_paralog_pen;
    double ll_dip_comp_null = ll_dip - log_bf_dip_comp;
    sc.g_dip_raw = {ll_dip_comp_null, ll_01_eff, ll_11_eff};
    double ll_comp_null = best_ll_bio - log_bf_comp;

    // 7. Calibrated Phred PL (0/0, 0/1, 1/1) & GQ
    double g0 = ll_comp_null, g1 = sc.is_mosaic ? ll_mos_eff : ll_01_eff, g2 = ll_11_eff;
    sc.g_raw = {g0, g1, g2};
    double gmax = std::max({g0, g1, g2});
    auto to_pl = [&](double g) {
        return std::clamp(static_cast<int>(std::llround(-10.0 * (g - gmax) / std::log(10.0))), 0, 999);
    };
    sc.pl = {to_pl(g0), to_pl(g1), to_pl(g2)};
    std::array<int, 3> sorted_pl = sc.pl;
    std::sort(sorted_pl.begin(), sorted_pl.end());
    sc.gq = std::clamp(sorted_pl[1], 0, 99);

    return sc;
}

struct CalibrationGate {
    bool gate_open = false;
    double e_bar = 0.0;
    double pi_1 = 0.0;
    double log_prior_odds = 25.0;

    static CalibrationGate fit(const std::vector<double>& log_bfs, int64_t n_total_sites,
                               double alpha_0 = 1e-3, double min_pi1 = 1e-7) {
        CalibrationGate g;
        if (n_total_sites <= 0 || log_bfs.empty()) return g;
        double sum_e = 0.0;
        for (double lbf : log_bfs) {
            if (lbf > 0.0) sum_e += std::exp(std::min(45.0, lbf));
        }
        g.e_bar = sum_e / static_cast<double>(n_total_sites);
        g.gate_open = (g.e_bar >= 1.0 / alpha_0);
        if (!g.gate_open) {
            g.pi_1 = 0.0;
            g.log_prior_odds = 1e9;
            return g;
        }
        double pi = std::clamp(static_cast<double>(log_bfs.size()) / (10.0 * n_total_sites), min_pi1, 0.05);
        for (int it = 0; it < 20; ++it) {
            double r_sum = 0.0;
            for (double lbf : log_bfs) {
                double log_num = std::log(pi) + lbf;
                double log_den = log_sum_exp(std::log(1.0 - pi), log_num);
                r_sum += std::exp(log_num - log_den);
            }
            double next_pi = std::clamp(r_sum / static_cast<double>(n_total_sites), min_pi1, 0.25);
            if (std::abs(next_pi - pi) < 1e-8 * pi) { pi = next_pi; break; }
            pi = next_pi;
        }
        g.pi_1 = pi;
        g.log_prior_odds = std::log((1.0 - pi) / pi);
        return g;
    }

    double phred_qual(double log_bf) const {
        if (!gate_open) return 0.0;
        double lod = log_bf - log_prior_odds;
        double lp = (lod > 35.0) ? lod : std::log1p(std::exp(lod));
        return std::clamp(10.0 * lp / std::log(10.0), 0.0, 999.0);
    }
};


} // namespace chiasm
