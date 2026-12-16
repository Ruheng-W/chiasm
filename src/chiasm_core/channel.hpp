#pragma once
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <htslib/sam.h>
#include <htslib/faidx.h>

namespace chiasm {

// RAII deleters for htslib handles (zero leaks on error/exception paths)
struct SamFileDeleter { void operator()(samFile* p) const { if (p) sam_close(p); } };
struct BamHdrDeleter  { void operator()(bam_hdr_t* p) const { if (p) bam_hdr_destroy(p); } };
struct HtsIdxDeleter  { void operator()(hts_idx_t* p) const { if (p) hts_idx_destroy(p); } };
struct HtsItrDeleter  { void operator()(hts_itr_t* p) const { if (p) hts_itr_destroy(p); } };
struct Bam1Deleter    { void operator()(bam1_t* p) const { if (p) bam_destroy1(p); } };
struct FaidxDeleter   { void operator()(faidx_t* p) const { if (p) fai_destroy(p); } };

using SamFilePtr = std::unique_ptr<samFile, SamFileDeleter>;
using BamHdrPtr  = std::unique_ptr<bam_hdr_t, BamHdrDeleter>;
using HtsIdxPtr  = std::unique_ptr<hts_idx_t, HtsIdxDeleter>;
using HtsItrPtr  = std::unique_ptr<hts_itr_t, HtsItrDeleter>;
using Bam1Ptr    = std::unique_ptr<bam1_t, Bam1Deleter>;
using FaidxPtr   = std::unique_ptr<faidx_t, FaidxDeleter>;

inline SamFilePtr open_alignment_file(const std::string& bam_path, const std::string& ref_path) {
    SamFilePtr fp(sam_open(bam_path.c_str(), "r"));
    if (!fp) throw std::runtime_error("Cannot open alignment file: " + bam_path);
    if (!ref_path.empty()) {
        // Enables native CRAM decoding using the provided FASTA reference
        if (hts_set_fai_filename(fp.get(), ref_path.c_str()) != 0) {
            throw std::runtime_error("Cannot attach reference FASTA for CRAM/BAM decoding: " + ref_path);
        }
    }
    return fp;
}

inline int base2idx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline char idx2base(int i) {
    static const char B[4] = {'A', 'C', 'G', 'T'};
    return (i >= 0 && i < 4) ? B[i] : 'N';
}

inline int bam_base2idx(uint8_t code) {
    switch (code) {
        case 1: return 0;
        case 2: return 1;
        case 4: return 2;
        case 8: return 3;
        default: return -1;
    }
}

// Strict VCF v4.3 ACGTN base decoder (never emits '=' or IUPAC ambiguity codes)
inline char bam_base2acgtn(uint8_t code) {
    switch (code & 15) {
        case 1: return 'A';
        case 2: return 'C';
        case 4: return 'G';
        case 8: return 'T';
        default: return 'N';
    }
}

inline std::vector<uint8_t> compute_hp_lengths(const std::string& ref) {
    size_t n = ref.size();
    std::vector<uint8_t> hp(n, 1);
    size_t i = 0;
    while (i < n) {
        size_t j = i + 1;
        char b = std::toupper(static_cast<unsigned char>(ref[i]));
        while (j < n && std::toupper(static_cast<unsigned char>(ref[j])) == b) ++j;
        uint8_t len = static_cast<uint8_t>(std::min<size_t>(255, j - i));
        for (size_t k = i; k < j; ++k) hp[k] = len;
        i = j;
    }
    return hp;
}

inline int local_tandem_repeat_len(const std::string& ref, size_t anchor_idx) {
    size_t n = ref.size();
    size_t p = anchor_idx + 1;
    if (p >= n) return 1;
    int max_rep = 1;
    for (size_t unit = 1; unit <= 4 && p + unit < n; ++unit) {
        size_t k = p + unit;
        while (k < n && k - p < 60 &&
               std::toupper(static_cast<unsigned char>(ref[k])) ==
               std::toupper(static_cast<unsigned char>(ref[p + ((k - p) % unit)]))) {
            ++k;
        }
        int copies = static_cast<int>((k - p) / unit);
        if (unit == 1) max_rep = std::max(max_rep, copies);
        else if (copies >= 3) max_rep = std::max(max_rep, copies + 2);
    }
    return max_rep;
}

inline int hp_bucket(int hp_len) {
    if (hp_len <= 1) return 0;
    if (hp_len == 2) return 1;
    if (hp_len == 3) return 2;
    if (hp_len == 4) return 3;
    if (hp_len == 5) return 4;
    if (hp_len <= 7) return 5;
    if (hp_len <= 9) return 6;
    return 7;
}

inline void left_normalize_allele(const std::string& chrom_ref, int64_t chrom_offset,
                                  int64_t& pos0, std::string& ref_a, std::string& alt_a) {
    while (ref_a.size() > 1 && alt_a.size() > 1 && ref_a.back() == alt_a.back()) {
        ref_a.pop_back();
        alt_a.pop_back();
    }
    while (pos0 > chrom_offset && !ref_a.empty() && !alt_a.empty() && ref_a.back() == alt_a.back()) {
        ref_a.pop_back();
        alt_a.pop_back();
        --pos0;
        char prev_b = std::toupper(static_cast<unsigned char>(chrom_ref[pos0 - chrom_offset]));
        if (base2idx(prev_b) < 0) prev_b = 'N';
        ref_a.insert(ref_a.begin(), prev_b);
        alt_a.insert(alt_a.begin(), prev_b);
    }
    while (ref_a.size() > 1 && alt_a.size() > 1 && ref_a.front() == alt_a.front()) {
        ref_a.erase(ref_a.begin());
        alt_a.erase(alt_a.begin());
        ++pos0;
    }
}

inline std::vector<double> pava_nonincreasing(const std::vector<double>& y, const std::vector<double>& w) {
    struct Block { double sum_wy; double sum_w; size_t start; size_t end; };
    std::vector<Block> st;
    for (size_t i = 0; i < y.size(); ++i) {
        if (w[i] <= 0.0) continue;
        st.push_back({y[i] * w[i], w[i], i, i});
        while (st.size() >= 2) {
            auto& b2 = st.back();
            auto& b1 = st[st.size() - 2];
            if (b1.sum_wy / b1.sum_w < b2.sum_wy / b2.sum_w) {
                b1.sum_wy += b2.sum_wy;
                b1.sum_w += b2.sum_w;
                b1.end = b2.end;
                st.pop_back();
            } else {
                break;
            }
        }
    }
    if (st.empty()) return y;
    std::vector<double> out(y.size(), 0.0);
    size_t bi = 0;
    for (size_t i = 0; i < y.size(); ++i) {
        while (bi + 1 < st.size() && i > st[bi].end) ++bi;
        out[i] = st[bi].sum_wy / st[bi].sum_w;
    }
    return out;
}

struct ChannelModel {
    static constexpr int MAX_BQ = 61;
    static constexpr int N_HPB = 8;

    bool is_paired = false;
    double mean_rlen = 150.0;
    double p99_rlen = 150.0;
    double ins_mean = 500.0;
    double ins_sd = 100.0;
    double ins_p995 = 900.0;
    double median_depth = 30.0;
    double mean_depth = 30.0;
    double phi_depth = 0.05;
    int depth_bin_size = 500;

    std::array<std::array<double, MAX_BQ>, 2> e_sub_bq{};
    std::array<double, 2> e_sub_mean = {0.002, 0.002};
    std::array<double, 2> e_ins_mean = {0.0005, 0.0005};
    std::array<double, 2> e_del_mean = {0.0005, 0.0005};
    double total_err_rate = 0.003;

    std::array<double, 2> kappa_sub = {2000.0, 2000.0};
    std::array<std::array<double, N_HPB>, 2> e_del_hp{};
    std::array<std::array<double, N_HPB>, 2> e_ins_hp{};
    std::array<std::array<std::array<double, 4>, N_HPB>, 2> e_del_hp_base{};
    std::array<std::array<std::array<double, 4>, N_HPB>, 2> e_ins_hp_base{};
    std::array<std::array<std::array<double, 4>, N_HPB>, 2> kappa_del_hp_base{};
    std::array<std::array<std::array<double, 4>, N_HPB>, 2> kappa_ins_hp_base{};
    std::array<std::array<double, N_HPB>, 2> kappa_del_hp{};
    std::array<std::array<double, N_HPB>, 2> kappa_ins_hp{};
    std::array<std::array<std::array<double, 7>, N_HPB>, 2> p_rl{};

    double eps_chim = 0.002;
    double eps_mq_floor = 1e-4;
    double mu_nm_rate = 0.003;
    double sd_nm_rate = 0.005;
    double sigma_pos = 5.0;
    double log_pi_art_ratio = -3.0;
    double e_hom_sub_emp = 0.02;

    ChannelModel() {
        for (int s = 0; s < 2; ++s) {
            for (int q = 0; q < MAX_BQ; ++q) e_sub_bq[s][q] = std::clamp(std::pow(10.0, -0.1 * q), 1e-4, 0.30);
            for (int hb = 0; hb < N_HPB; ++hb) {
                e_del_hp[s][hb] = 0.0005; e_ins_hp[s][hb] = 0.0005;
                for (int b4 = 0; b4 < 4; ++b4) { e_del_hp_base[s][hb][b4] = 0.0005; e_ins_hp_base[s][hb][b4] = 0.0005; kappa_del_hp_base[s][hb][b4] = 1000.0; kappa_ins_hp_base[s][hb][b4] = 1000.0; }
                kappa_del_hp[s][hb] = 1000.0; kappa_ins_hp[s][hb] = 1000.0;
                p_rl[s][hb] = {0.0005, 0.0015, 0.008, 0.980, 0.008, 0.0015, 0.0005};
            }
        }
    }

    // Continuous decay factor derived smoothly from empirical indel error rate (no binary platform switch)
    inline double indel_len_decay() const {
        double e_ind = 0.5 * (e_ins_mean[0] + e_ins_mean[1] + e_del_mean[0] + e_del_mean[1]);
        return std::clamp(0.30 + 0.50 * std::tanh(e_ind / 0.03), 0.30, 0.60);
    }

    // Missing BQ (0xFF) falls back to empirical strand mean instead of Q60
    inline double sub_alt_err(int strand, int bq) const {
        int s = strand ? 1 : 0;
        if (bq == 255 || bq < 0) return std::clamp(e_sub_mean[s] / 3.0, 1e-5, 0.25);
        int q = std::clamp(bq, 0, MAX_BQ - 1);
        return std::clamp(e_sub_bq[s][q] / 3.0, 1e-5, 0.25);
    }

    inline double hp_slip_rate(int hp_len) const {
        int b = hp_bucket(hp_len);
        double p0 = 0.5 * (p_rl[0][b][3] + p_rl[1][b][3]);
        return std::clamp(1.0 - p0, 0.0, 0.40);
    }

    inline double indel_err(int strand, int hp_len, int indel_len, bool is_pure_hp = false, int hp_base = -1) const {
        int s = strand ? 1 : 0;
        int b = hp_bucket(hp_len);
        double base_e = (indel_len < 0)
            ? ((hp_base >= 0 && hp_base < 4) ? e_del_hp_base[s][b][hp_base] : e_del_hp[s][b])
            : ((hp_base >= 0 && hp_base < 4) ? e_ins_hp_base[s][b][hp_base] : e_ins_hp[s][b]);
        int abs_l = std::max(1, std::abs(indel_len));
        double decay = indel_len_decay();
        if (is_pure_hp && hp_len >= 3) {
            int d_idx = std::clamp(3 + indel_len, 0, 6);
            double prl = p_rl[s][b][d_idx];
            double hp_decay = std::clamp(decay + 0.20, 0.45, 0.80);
            double floor_e = (abs_l == 1) ? base_e : (base_e * std::pow(hp_decay, std::min(6, abs_l - 1)));
            return std::clamp(std::max(prl, floor_e), 1e-5, 0.48);
        }
        if (abs_l == 1) return std::clamp(base_e, 1e-5, 0.45);
        return std::clamp(base_e * std::pow(decay, std::min(8, abs_l - 1)), 1e-5, 0.30);
    }

    inline double indel_kappa(int strand, int hp_len, int indel_len, int hp_base = -1) const {
        int s = strand ? 1 : 0;
        int b = hp_bucket(hp_len);
        if (hp_base >= 0 && hp_base < 4) {
            return (indel_len < 0) ? kappa_del_hp_base[s][b][hp_base] : kappa_ins_hp_base[s][b][hp_base];
        }
        return (indel_len < 0) ? kappa_del_hp[s][b] : kappa_ins_hp[s][b];
    }

    inline double mapq_err(int mapq) const {
        if (mapq <= 0) return 0.5;
        double p = std::pow(10.0, -0.1 * std::min(60, mapq));
        return std::clamp(p, eps_mq_floor, 0.5);
    }

    void print_summary(std::ostream& os) const {
        os << "[CHIASM Pass-0 Self-Calibrated Channel]\n"
           << "  Geometry: paired=" << (is_paired ? "yes" : "no")
           << " mean_rlen=" << mean_rlen << " p99_rlen=" << p99_rlen;
        if (is_paired) os << " ins=" << ins_mean << "+/-" << ins_sd;
        os << " median_dp=" << median_depth << " phi_dp=" << phi_depth << "\n"
           << "  Errors:   total=" << total_err_rate
           << " sub(+/-)=" << e_sub_mean[0] << "/" << e_sub_mean[1]
           << " ins(+/-)=" << e_ins_mean[0] << "/" << e_ins_mean[1]
           << " del(+/-)=" << e_del_mean[0] << "/" << e_del_mean[1] << "\n"
           << "  HP-DEL:   L1=" << e_del_hp[0][0] << "(k=" << kappa_del_hp[0][0] << ")"
           << " L4=" << e_del_hp[0][3] << "(k=" << kappa_del_hp[0][3] << ")"
           << " L6-7=" << e_del_hp[0][5] << "(k=" << kappa_del_hp[0][5] << ")"
           << " L10+=" << e_del_hp[0][7] << "(k=" << kappa_del_hp[0][7] << ")\n"
           << "  SF-BB:    kappa_sub(+/-)=" << kappa_sub[0] << "/" << kappa_sub[1]
           << " PAVA(Q20/Q30/Q38)=" << e_sub_bq[0][20] << "/" << e_sub_bq[0][30] << "/" << e_sub_bq[0][38] << "\n"
           << "  Physics:  eps_chim=" << eps_chim << " sigma_pos=" << sigma_pos
           << " log_pi_art=" << log_pi_art_ratio << "\n";
    }
};

// Method-of-Moments Beta-Binomial concentration with exact unbiased finite-sample denominator
inline double estimate_bb_kappa(const std::vector<std::pair<int, int>>& kn, double& out_mu, double default_mu = 0.002) {
    if (kn.size() < 15) { out_mu = default_mu; return 500.0; }
    double mu = std::clamp(default_mu, 1e-4, 0.25);
    double pi_null = 0.95;
    std::vector<double> resp(kn.size(), 1.0);
    for (int it = 0; it < 6; ++it) {
        // Smoothly vanish the 0.50 het competitor as null error mu approaches 0.25 so high-slippage
        // hom-ref repeats are never mistaken for 0/1 hets, while low-error polymorphic repeats separate cleanly!
        double w_het_comp = std::clamp(1.0 - 4.0 * mu, 0.0, 1.0);
        double num = 0.0, den = 0.0, rsum = 0.0;
        for (size_t i = 0; i < kn.size(); ++i) {
            int k = kn[i].first, n = kn[i].second;
            if (n < 6) { resp[i] = 0.0; continue; }
            double p0 = std::clamp(mu, 1e-5, 0.40);
            double ll0 = k * std::log(p0) + (n - k) * std::log(1.0 - p0);
            double ll_hom = k * std::log(0.92) + (n - k) * std::log(0.08);
            double ll1 = ll_hom;
            if (w_het_comp > 1e-3) {
                double ll_het = k * std::log(0.5) + (n - k) * std::log(0.5);
                double l_h = std::log(0.5 * w_het_comp) + ll_het;
                double l_m = std::log(1.0 - 0.5 * w_het_comp) + ll_hom;
                ll1 = std::max(l_h, l_m) + std::log(1.0 + std::exp(-std::abs(l_h - l_m)));
            }
            double a0 = std::log(std::clamp(pi_null, 0.5, 0.9999)) + ll0;
            double a1 = std::log(std::clamp(1.0 - pi_null, 1e-4, 0.5)) + ll1;
            double m = std::max(a0, a1);
            double r = std::exp(a0 - m) / (std::exp(a0 - m) + std::exp(a1 - m));
            resp[i] = r;
            num += r * k;
            den += r * n;
            rsum += r;
        }
        if (den > 0) mu = std::clamp(num / den, 1e-5, 0.40);
        double pi_floor = 0.80 + 0.18 * (1.0 - w_het_comp);
        pi_null = std::clamp(rsum / kn.size(), pi_floor, 0.9999);
    }
    out_mu = mu;

    double wsum_eff = 0.0, v_obs = 0.0, v_bin = 0.0;
    for (size_t i = 0; i < kn.size(); ++i) {
        double r = resp[i];
        int k = kn[i].first, n = kn[i].second;
        if (r < 0.5 || n < 8) continue;
        double f = static_cast<double>(k) / n;
        double w = r * n;
        wsum_eff += w * (static_cast<double>(n - 1) / n);
        v_obs += w * (f - mu) * (f - mu);
        v_bin += w * (mu * (1.0 - mu) / n);
    }
    if (wsum_eff <= 0.0) return 500.0;
    double excess = (v_obs - v_bin) / wsum_eff;
    double denom_var = mu * (1.0 - mu);
    if (excess <= 1e-8 * denom_var) return 5000.0;
    double rho = std::clamp(excess / denom_var, 1e-4, 0.30);
    double kappa = (1.0 - rho) / rho;
    return std::clamp(kappa, 8.0, 5000.0);
}

inline ChannelModel calibrate_channel(const std::string& bam_path,
                                      const std::string& ref_path,
                                      const std::string& region_str = "") {
    ChannelModel cm;
    SamFilePtr fp = open_alignment_file(bam_path, ref_path);
    BamHdrPtr hdr(sam_hdr_read(fp.get()));
    if (!hdr) throw std::runtime_error("Cannot read alignment header: " + bam_path);
    HtsIdxPtr idx(sam_index_load(fp.get(), bam_path.c_str()));
    if (!idx) throw std::runtime_error("Missing alignment index (.bai/.crai) for: " + bam_path);
    FaidxPtr fai(fai_load(ref_path.c_str()));
    if (!fai) throw std::runtime_error("Cannot load reference FASTA index (.fai): " + ref_path);

    struct Win { std::string chrom; int tid; int64_t beg; int64_t end; };
    std::vector<Win> wins;

    int shared_contigs = 0;
    for (int t = 0; t < hdr->n_targets; ++t) {
        if (faidx_has_seq(fai.get(), hdr->target_name[t])) ++shared_contigs;
    }
    if (shared_contigs == 0) {
        throw std::runtime_error("No contigs in alignment header match reference FASTA: " + ref_path);
    }

    if (!region_str.empty()) {
        int tid = -1; hts_pos_t beg = 0, end = 0;
        if (!sam_parse_region(hdr.get(), region_str.c_str(), &tid, &beg, &end, 0) || tid < 0) {
            throw std::runtime_error("Invalid genomic region: " + region_str);
        }
        std::string cname = hdr->target_name[tid];
        if (!faidx_has_seq(fai.get(), cname.c_str())) {
            throw std::runtime_error("Contig not found in reference FASTA: " + cname);
        }
        int64_t ref_len = faidx_seq_len(fai.get(), cname.c_str());
        int64_t clen = std::min<int64_t>({static_cast<int64_t>(hdr->target_len[tid]), static_cast<int64_t>(end), ref_len});
        int64_t b0 = std::max<int64_t>(0, beg);
        if (clen > b0) {
            int64_t span = clen - b0;
            int nwin = std::min<int>(16, std::max<int>(1, static_cast<int>(span / 25000)));
            int64_t wlen = std::min<int64_t>(25000, span);
            for (int i = 0; i < nwin; ++i) {
                int64_t s = b0 + (nwin > 1 ? (i * (span - wlen)) / (nwin - 1) : 0);
                wins.push_back({cname, tid, s, s + wlen});
            }
        }
    } else {
        for (int t = 0; t < hdr->n_targets && wins.size() < 16; ++t) {
            std::string cname = hdr->target_name[t];
            if (!faidx_has_seq(fai.get(), cname.c_str())) continue;
            uint64_t mapped = 0, unmapped = 0;
            int st_rc = hts_idx_get_stat(idx.get(), t, &mapped, &unmapped);
            if (st_rc == 0 && mapped == 0 && unmapped > 0) continue;
            int64_t ref_len = faidx_seq_len(fai.get(), cname.c_str());
            int64_t clen = std::min<int64_t>(hdr->target_len[t], ref_len);
            if (clen <= 0) continue;
            int nwin = std::min<int>(12, std::max<int>(1, static_cast<int>(clen / 25000)));
            int64_t wlen = std::min<int64_t>(25000, clen);
            for (int i = 0; i < nwin && wins.size() < 16; ++i) {
                int64_t s = (nwin > 1) ? (i * (clen - wlen)) / (nwin - 1) : 0;
                HtsItrPtr probe(sam_itr_queryi(idx.get(), t, s, s + wlen));
                Bam1Ptr pb(bam_init1());
                int pr = probe ? sam_itr_next(fp.get(), probe.get(), pb.get()) : -1;
                if (pr < -1) throw std::runtime_error("Corrupt or truncated alignment stream during calibration");
                if (pr >= 0) wins.push_back({cname, t, s, s + wlen});
            }
        }
        if (wins.size() < 4) {
            // Sparse/regional/targeted BAM: scan actual primary mapped reads to place calibration windows where data lives!
            for (int t = 0; t < hdr->n_targets && wins.size() < 8; ++t) {
                std::string cname = hdr->target_name[t];
                if (!faidx_has_seq(fai.get(), cname.c_str())) continue;
                int64_t ref_len = faidx_seq_len(fai.get(), cname.c_str());
                int64_t clen = std::min<int64_t>(hdr->target_len[t], ref_len);
                if (clen <= 0) continue;
                HtsItrPtr it(sam_itr_queryi(idx.get(), t, 0, clen));
                Bam1Ptr pb(bam_init1());
                std::vector<int64_t> primary_pos;
                primary_pos.reserve(2000);
                int pr = 0;
                while (it && (pr = sam_itr_next(fp.get(), it.get(), pb.get())) >= 0) {
                    if (pb->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
                    if (pb->core.qual < 20) continue;
                    primary_pos.push_back(pb->core.pos);
                    if (primary_pos.size() >= 2000) break;
                }
                if (pr < -1) throw std::runtime_error("Corrupt or truncated alignment stream during calibration");
                if (!primary_pos.empty()) {
                    // Place up to 4 non-overlapping 25 kb windows across observed primary-read quantiles (20%, 40%, 60%, 80%)
                    const double qs[4] = {0.20, 0.40, 0.60, 0.80};
                    int64_t last_end = -1;
                    for (double q : qs) {
                        if (wins.size() >= 8) break;
                        size_t qi = std::min(primary_pos.size() - 1, (size_t)(q * (double)primary_pos.size()));
                        int64_t s0 = std::clamp<int64_t>(primary_pos[qi], 0, clen - 1);
                        if (s0 < last_end) continue;
                        int64_t wlen = std::min<int64_t>(25000, clen - s0);
                        bool overlaps_existing = false;
                        for (const auto& w0 : wins) {
                            if (w0.tid == t && s0 < w0.end && s0 + wlen > w0.beg) { overlaps_existing = true; break; }
                        }
                        if (overlaps_existing) continue;
                        if (wlen > 0) {
                            wins.push_back({cname, t, s0, s0 + wlen});
                            last_end = s0 + wlen;
                        }
                    }
                }
            }
        }
    }

    int64_t n_reads = 0, n_paired = 0, n_chim = 0;
    std::vector<int> rlens, ins_sizes, depths_all, bin_starts;
    std::vector<double> nm_rates;

    std::array<std::array<double, ChannelModel::MAX_BQ>, 2> bq_mm{}, bq_tot{};
    std::array<std::vector<std::pair<int,int>>, 2> sub_kn;
    std::array<std::array<std::vector<std::pair<int,int>>, ChannelModel::N_HPB>, 2> del_kn, ins_kn;
    std::array<std::array<std::array<std::vector<std::pair<int, int>>, 4>, ChannelModel::N_HPB>, 2> del_kn_b, ins_kn_b;
    std::array<std::array<std::array<double, 7>, ChannelModel::N_HPB>, 2> rl_counts{};
    std::array<double, 2> tot_sub_mm = {0, 0}, tot_ins = {0, 0}, tot_del = {0, 0}, tot_bases = {0, 0};
    int64_t n_highdp_bio = 0, n_highdp_str_art = 0;
    std::vector<double> hom_bleeds;

    Bam1Ptr b(bam_init1());
    for (const auto& w : wins) {
        if (w.end <= w.beg) continue;
        int rlen_fetched = 0;
        char* rseq_raw = faidx_fetch_seq(fai.get(), w.chrom.c_str(), w.beg, w.end - 1, &rlen_fetched);
        if (!rseq_raw || rlen_fetched <= 1) { free(rseq_raw); continue; }
        std::string ref(rseq_raw, rlen_fetched);
        free(rseq_raw);
        size_t W = ref.size();
        // Strictly clamp effective window end to fetched FASTA length (prevents OOB on truncated FASTA!)
        int64_t w_end_eff = w.beg + static_cast<int64_t>(W);
        auto hp = compute_hp_lengths(ref);

        std::vector<uint16_t> dp_s0(W, 0), dp_s1(W, 0), mm_s0(W, 0), mm_s1(W, 0);
        std::vector<uint16_t> del_s0(W, 0), del_s1(W, 0), ins_s0(W, 0), ins_s1(W, 0);
        std::vector<int> starts_500((W + 499) / 500, 0);
        // Per-anchor run-length shift counts on identical anchor set (consistent numerator & denominator!)
        std::vector<std::array<uint16_t, 7>> anchor_rl_s0(W), anchor_rl_s1(W);

        HtsItrPtr it(sam_itr_queryi(idx.get(), w.tid, w.beg, w_end_eff));
        int ret = 0;
        while (it && (ret = sam_itr_next(fp.get(), it.get(), b.get())) >= 0) {
            uint16_t flg = b->core.flag;
            if (flg & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
            int qlen = b->core.l_qseq;
            if (qlen <= 0 || b->core.pos < 0) continue; // Guard missing SEQ='*'!
            ++n_reads;
            if (flg & BAM_FPAIRED) ++n_paired;
            if (rlens.size() < 200000) rlens.push_back(qlen);
            if ((flg & BAM_FPROPER_PAIR) && b->core.isize > 0 && b->core.isize < 5000 && ins_sizes.size() < 100000) {
                ins_sizes.push_back(b->core.isize);
            }
            uint32_t* cigar = bam_get_cigar(b.get());
            int n_cig = b->core.n_cigar;
            int max_clip = 0;
            for (int k = 0; k < n_cig; ++k) {
                int op = bam_cigar_op(cigar[k]);
                int ol = bam_cigar_oplen(cigar[k]);
                if (op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) max_clip = std::max(max_clip, ol);
            }
            if (max_clip >= 20 || bam_aux_get(b.get(), "SA") != nullptr) ++n_chim;
            if (b->core.pos >= w.beg && b->core.pos < w_end_eff) {
                starts_500[(b->core.pos - w.beg) / 500]++;
            }
            if (b->core.qual < 20) continue;

            int strand = (flg & BAM_FREVERSE) ? 1 : 0;
            uint8_t* seq = bam_get_seq(b.get());
            int64_t rpos = b->core.pos;
            int qpos = 0;
            int read_edits = 0, read_aligned = 0;

            for (int k = 0; k < n_cig; ++k) {
                int op = bam_cigar_op(cigar[k]);
                int ol = bam_cigar_oplen(cigar[k]);
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                    int64_t sbeg = std::max(rpos, w.beg);
                    int64_t send = std::min(rpos + ol, w_end_eff);
                    for (int64_t rp = sbeg; rp < send; ++rp) {
                        int qp = qpos + static_cast<int>(rp - rpos);
                        if (qp < 0 || qp >= qlen) break;
                        size_t idx_w = static_cast<size_t>(rp - w.beg);
                        int rb = base2idx(ref[idx_w]);
                        int qb = bam_base2idx(bam_seqi(seq, qp));
                        if (rb >= 0 && qb >= 0) {
                            ++read_aligned;
                            if (strand == 0) {
                                if (dp_s0[idx_w] < 65000) dp_s0[idx_w]++;
                                if (qb != rb) { if (mm_s0[idx_w] < 65000) mm_s0[idx_w]++; ++read_edits; }
                            } else {
                                if (dp_s1[idx_w] < 65000) dp_s1[idx_w]++;
                                if (qb != rb) { if (mm_s1[idx_w] < 65000) mm_s1[idx_w]++; ++read_edits; }
                            }
                        }
                    }
                    rpos += ol; qpos += ol;
                } else if (op == BAM_CINS && ol <= 10 && qpos + ol <= qlen) {
                    read_edits += ol;
                    int64_t anchor = rpos - 1;
                    if (anchor >= w.beg && anchor < w_end_eff - 1) {
                        char anc = std::toupper(static_cast<unsigned char>(ref[anchor - w.beg]));
                        std::string ra(1, anc), aa(1, anc);
                        for (int j = 0; j < ol; ++j) aa.push_back(bam_base2acgtn(bam_seqi(seq, qpos + j)));
                        left_normalize_allele(ref, w.beg, anchor, ra, aa);
                        size_t idx_w = static_cast<size_t>(anchor - w.beg);
                        int d_idx = std::clamp(3 + ol, 0, 6);
                        if (strand == 0) {
                            if (ins_s0[idx_w] < 65000) ins_s0[idx_w]++;
                            if (anchor_rl_s0[idx_w][d_idx] < 65000) anchor_rl_s0[idx_w][d_idx]++;
                        } else {
                            if (ins_s1[idx_w] < 65000) ins_s1[idx_w]++;
                            if (anchor_rl_s1[idx_w][d_idx] < 65000) anchor_rl_s1[idx_w][d_idx]++;
                        }
                    }
                    qpos += ol;
                } else if (op == BAM_CDEL && ol <= 10) {
                    read_edits += ol;
                    int64_t anchor = rpos - 1;
                    if (anchor >= w.beg && anchor + 1 + ol <= w_end_eff) {
                        char anc = std::toupper(static_cast<unsigned char>(ref[anchor - w.beg]));
                        std::string ra = ref.substr(anchor - w.beg, ol + 1);
                        for (char& c : ra) c = std::toupper(static_cast<unsigned char>(c));
                        std::string aa(1, anc);
                        left_normalize_allele(ref, w.beg, anchor, ra, aa);
                        size_t idx_w = static_cast<size_t>(anchor - w.beg);
                        int d_idx = std::clamp(3 - ol, 0, 6);
                        if (strand == 0) {
                            if (del_s0[idx_w] < 65000) del_s0[idx_w]++;
                            if (anchor_rl_s0[idx_w][d_idx] < 65000) anchor_rl_s0[idx_w][d_idx]++;
                        } else {
                            if (del_s1[idx_w] < 65000) del_s1[idx_w]++;
                            if (anchor_rl_s1[idx_w][d_idx] < 65000) anchor_rl_s1[idx_w][d_idx]++;
                        }
                    }
                    rpos += ol;
                } else if (op == BAM_CINS) {
                    read_edits += ol; qpos += ol;
                } else if (op == BAM_CDEL) {
                    read_edits += ol; rpos += ol;
                } else if (op == BAM_CSOFT_CLIP) {
                    qpos += ol;
                } else if (op == BAM_CREF_SKIP) {
                    rpos += ol;
                }
            }
            if (read_aligned >= 50 && nm_rates.size() < 100000) {
                nm_rates.push_back(static_cast<double>(read_edits) / read_aligned);
            }
        }
        if (ret < -1) throw std::runtime_error("Corrupt or truncated alignment stream during Pass-0 calibration");

        std::vector<uint8_t> is_bulk_ref(W, 0);
        for (size_t i = 0; i + 1 < W; ++i) {
            int d0 = dp_s0[i], d1 = dp_s1[i], dp = d0 + d1;
            int m0 = mm_s0[i], m1 = mm_s1[i], mm = m0 + m1;
            int dl0 = del_s0[i], dl1 = del_s1[i], in0 = ins_s0[i], in1 = ins_s1[i];
            if (dp > 0) depths_all.push_back(dp);
            if (dp < 8) continue;

            bool is_run_start = (std::toupper((unsigned char)ref[i]) != std::toupper((unsigned char)ref[i + 1]));
            int run_l = is_run_start ? hp[i + 1] : 1;
            int hb = hp_bucket(run_l);

            if ((i & 3) == 0) {
                if (d0 >= 6) sub_kn[0].push_back({m0, d0});
                if (d1 >= 6) sub_kn[1].push_back({m1, d1});
            }
            bool bulk_site = (static_cast<double>(mm) / dp < 0.22 && static_cast<double>(dl0 + dl1 + in0 + in1) / dp < 0.28);
            if (bulk_site) is_bulk_ref[i] = 1;

            if (is_run_start || (i & 3) == 0) {
                int b_next = is_run_start ? base2idx(ref[i + 1]) : -1;
                if (d0 >= 6) {
                    int dk0 = std::min(dl0, d0), ik0 = std::min(in0, d0);
                    del_kn[0][hb].push_back({dk0, d0});
                    ins_kn[0][hb].push_back({ik0, d0});
                    if (b_next >= 0 && del_kn_b[0][hb][b_next].size() < 4000) {
                        del_kn_b[0][hb][b_next].push_back({dk0, d0});
                        ins_kn_b[0][hb][b_next].push_back({ik0, d0});
                    }
                }
                if (d1 >= 6) {
                    int dk1 = std::min(dl1, d1), ik1 = std::min(in1, d1);
                    del_kn[1][hb].push_back({dk1, d1});
                    ins_kn[1][hb].push_back({ik1, d1});
                    if (b_next >= 0 && del_kn_b[1][hb][b_next].size() < 4000) {
                        del_kn_b[1][hb][b_next].push_back({dk1, d1});
                        ins_kn_b[1][hb][b_next].push_back({ik1, d1});
                    }
                }
                // Consistent p_rl numerator & denominator over all non-fixed-alt run anchors
                // (never trims high-slippage homopolymers < 0.75, avoiding null-tail bias!)
                bool non_fixed_indel = (static_cast<double>(dl0 + dl1 + in0 + in1) / dp < 0.75);
                if (non_fixed_indel) {
                    for (int d = 0; d < 7; ++d) {
                        if (d == 3) continue;
                        rl_counts[0][hb][d] += anchor_rl_s0[i][d];
                        rl_counts[1][hb][d] += anchor_rl_s1[i][d];
                    }
                    rl_counts[0][hb][3] += std::max(0, d0 - dl0 - in0);
                    rl_counts[1][hb][3] += std::max(0, d1 - dl1 - in1);
                }
            }
            if (d0 >= 12 && d1 >= 12) {
                double f0 = static_cast<double>(m0) / d0;
                double f1 = static_cast<double>(m1) / d1;
                if (f0 >= 0.30 && f1 >= 0.30) ++n_highdp_bio;
                else if (d0 >= 16 && d1 >= 16 && hp[i] <= 2 && ((f0 >= 0.35 && f1 < 0.02) || (f1 >= 0.35 && f0 < 0.02))) ++n_highdp_str_art;
                if (f0 >= 0.72 && f1 >= 0.72 && hom_bleeds.size() < 5000) {
                    hom_bleeds.push_back(1.0 - static_cast<double>(m0 + m1) / dp);
                }
            }
        }
        for (int c : starts_500) bin_starts.push_back(c);

        HtsItrPtr it2(sam_itr_queryi(idx.get(), w.tid, w.beg, w_end_eff));
        int ret2 = 0;
        while (it2 && (ret2 = sam_itr_next(fp.get(), it2.get(), b.get())) >= 0) {
            uint16_t flg = b->core.flag;
            if (flg & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
            int qlen = b->core.l_qseq;
            if (qlen <= 0 || b->core.pos < 0 || b->core.qual < 20) continue;
            int strand = (flg & BAM_FREVERSE) ? 1 : 0;
            uint32_t* cigar = bam_get_cigar(b.get());
            uint8_t* seq = bam_get_seq(b.get());
            uint8_t* qual = bam_get_qual(b.get());
            int64_t rpos = b->core.pos;
            int qpos = 0;
            for (int k = 0; k < (int)b->core.n_cigar; ++k) {
                int op = bam_cigar_op(cigar[k]);
                int ol = bam_cigar_oplen(cigar[k]);
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                    int64_t sbeg = std::max(rpos, w.beg);
                    int64_t send = std::min(rpos + ol, w_end_eff);
                    for (int64_t rp = sbeg; rp < send; ++rp) {
                        int qp = qpos + static_cast<int>(rp - rpos);
                        if (qp < 0 || qp >= qlen) break;
                        size_t idx_w = static_cast<size_t>(rp - w.beg);
                        if (!is_bulk_ref[idx_w]) continue;
                        int rb = base2idx(ref[idx_w]);
                        int qb = bam_base2idx(bam_seqi(seq, qp));
                        if (rb >= 0 && qb >= 0) {
                            tot_bases[strand] += 1.0;
                            if (qb != rb) tot_sub_mm[strand] += 1.0;
                            if (qual[qp] != 255) { // Skip missing QUAL='*' from PAVA BQ table!
                                int qv = std::clamp<int>(qual[qp], 0, ChannelModel::MAX_BQ - 1);
                                bq_tot[strand][qv] += 1.0;
                                if (qb != rb) bq_mm[strand][qv] += 1.0;
                            }
                        }
                    }
                    rpos += ol; qpos += ol;
                } else if (op == BAM_CINS) {
                    if (rpos >= w.beg && rpos < w_end_eff && is_bulk_ref[rpos - w.beg]) tot_ins[strand] += 1.0;
                    qpos += ol;
                } else if (op == BAM_CDEL) {
                    if (rpos >= w.beg && rpos < w_end_eff && is_bulk_ref[rpos - w.beg]) tot_del[strand] += 1.0;
                    rpos += ol;
                } else if (op == BAM_CSOFT_CLIP) {
                    qpos += ol;
                } else if (op == BAM_CREF_SKIP) {
                    rpos += ol;
                }
            }
        }
        if (ret2 < -1) throw std::runtime_error("Corrupt or truncated alignment stream during Pass-0 BQ calibration");
    }

    if (n_reads == 0) return cm; // Clean default channel on empty region/BAM

    cm.is_paired = (static_cast<double>(n_paired) / n_reads > 0.5);
    if (!rlens.empty()) {
        std::sort(rlens.begin(), rlens.end());
        cm.mean_rlen = std::accumulate(rlens.begin(), rlens.end(), 0.0) / rlens.size();
        cm.p99_rlen = rlens[static_cast<size_t>(0.99 * (rlens.size() - 1))];
    }
    if (!ins_sizes.empty()) {
        std::sort(ins_sizes.begin(), ins_sizes.end());
        double med = ins_sizes[ins_sizes.size() / 2];
        std::vector<double> adev(ins_sizes.size());
        for (size_t i = 0; i < ins_sizes.size(); ++i) adev[i] = std::abs(ins_sizes[i] - med);
        std::sort(adev.begin(), adev.end());
        cm.ins_mean = med;
        cm.ins_sd = std::max(15.0, 1.4826 * adev[adev.size() / 2]);
        cm.ins_p995 = ins_sizes[static_cast<size_t>(0.995 * (ins_sizes.size() - 1))];
    }
    if (!depths_all.empty()) {
        std::sort(depths_all.begin(), depths_all.end());
        cm.median_depth = std::max(1.0, static_cast<double>(depths_all[depths_all.size() / 2]));
        cm.mean_depth = std::accumulate(depths_all.begin(), depths_all.end(), 0.0) / depths_all.size();
    }
    if (!bin_starts.empty()) {
        double m = std::accumulate(bin_starts.begin(), bin_starts.end(), 0.0) / bin_starts.size();
        double v = 0.0;
        for (int c : bin_starts) v += (c - m) * (c - m);
        v /= std::max<size_t>(1, bin_starts.size());
        cm.phi_depth = (m > 1.0 && v > m) ? std::clamp((v - m) / (m * m), 0.01, 2.0) : 0.05;
    }
    cm.depth_bin_size = std::clamp(static_cast<int>(25.0 * cm.mean_rlen / std::max(1.0, cm.median_depth)), 250, 2500);
    cm.eps_chim = std::clamp(static_cast<double>(n_chim) / std::max<int64_t>(1, n_reads), 1e-4, 0.25);

    if (!nm_rates.empty()) {
        std::sort(nm_rates.begin(), nm_rates.end());
        double med = nm_rates[nm_rates.size() / 2];
        std::vector<double> adev(nm_rates.size());
        for (size_t i = 0; i < nm_rates.size(); ++i) adev[i] = std::abs(nm_rates[i] - med);
        std::sort(adev.begin(), adev.end());
        cm.mu_nm_rate = med;
        cm.sd_nm_rate = std::max(0.004, 1.4826 * adev[adev.size() / 2]);
    }

    for (int s = 0; s < 2; ++s) {
        cm.e_sub_mean[s] = std::clamp((tot_sub_mm[s] + 1.0) / (tot_bases[s] + 500.0), 1e-4, 0.25);
        cm.e_ins_mean[s] = std::clamp((tot_ins[s] + 1.0) / (tot_bases[s] + 2000.0), 5e-5, 0.25);
        cm.e_del_mean[s] = std::clamp((tot_del[s] + 1.0) / (tot_bases[s] + 2000.0), 5e-5, 0.25);

        std::vector<double> y(ChannelModel::MAX_BQ, cm.e_sub_mean[s]);
        std::vector<double> w(ChannelModel::MAX_BQ, 0.0);
        double tot_bq_seen = 0.0;
        for (int q = 0; q < ChannelModel::MAX_BQ; ++q) {
            tot_bq_seen += bq_tot[s][q];
            if (bq_tot[s][q] > 0) {
                y[q] = (bq_mm[s][q] + 20.0 * cm.e_sub_mean[s]) / (bq_tot[s][q] + 20.0);
                w[q] = bq_tot[s][q] + 20.0;
            }
        }
        if (tot_bq_seen > 0.0) {
            auto cal = pava_nonincreasing(y, w);
            for (int q = 0; q < ChannelModel::MAX_BQ; ++q) {
                cm.e_sub_bq[s][q] = std::clamp(cal[q], 1e-4, 0.30);
            }
        } else {
            for (int q = 0; q < ChannelModel::MAX_BQ; ++q) cm.e_sub_bq[s][q] = cm.e_sub_mean[s];
        }
    }
    cm.total_err_rate = 0.5 * (cm.e_sub_mean[0] + cm.e_sub_mean[1] +
                               cm.e_ins_mean[0] + cm.e_ins_mean[1] +
                               cm.e_del_mean[0] + cm.e_del_mean[1]);

    for (int s = 0; s < 2; ++s) {
        double mu_s = cm.e_sub_mean[s];
        cm.kappa_sub[s] = estimate_bb_kappa(sub_kn[s], mu_s, cm.e_sub_mean[s]);
        double prev_d = cm.e_del_mean[s], prev_i = cm.e_ins_mean[s];
        std::array<double, 4> prev_d_b = {prev_d, prev_d, prev_d, prev_d};
        std::array<double, 4> prev_i_b = {prev_i, prev_i, prev_i, prev_i};
        for (int hb = 0; hb < ChannelModel::N_HPB; ++hb) {
            double mu_d = prev_d, mu_i = prev_i;
            cm.kappa_del_hp[s][hb] = std::clamp(estimate_bb_kappa(del_kn[s][hb], mu_d, prev_d), 8.0, 5000.0);
            cm.kappa_ins_hp[s][hb] = std::clamp(estimate_bb_kappa(ins_kn[s][hb], mu_i, prev_i), 8.0, 5000.0);
            cm.e_del_hp[s][hb] = std::clamp(std::max(prev_d * 0.85, mu_d), 1e-4, 0.45);
            cm.e_ins_hp[s][hb] = std::clamp(std::max(prev_i * 0.85, mu_i), 1e-4, 0.45);
            prev_d = cm.e_del_hp[s][hb];
            prev_i = cm.e_ins_hp[s][hb];

            for (int b4 = 0; b4 < 4; ++b4) {
                if (del_kn_b[s][hb][b4].size() >= 15) {
                    double init_d = std::max(prev_d_b[b4], cm.e_del_hp[s][hb]);
                    double dm_b = init_d;
                    double dk_b = estimate_bb_kappa(del_kn_b[s][hb][b4], dm_b, init_d);
                    cm.e_del_hp_base[s][hb][b4] = std::clamp(std::max(prev_d_b[b4] * 0.85, dm_b), 1e-4, 0.45);
                    cm.kappa_del_hp_base[s][hb][b4] = std::clamp(dk_b, 8.0, 5000.0);
                } else {
                    cm.e_del_hp_base[s][hb][b4] = std::clamp(std::max(prev_d_b[b4] * 0.85, cm.e_del_hp[s][hb]), 1e-4, 0.45);
                    cm.kappa_del_hp_base[s][hb][b4] = cm.kappa_del_hp[s][hb];
                }
                prev_d_b[b4] = cm.e_del_hp_base[s][hb][b4];

                if (ins_kn_b[s][hb][b4].size() >= 15) {
                    double init_i = std::max(prev_i_b[b4], cm.e_ins_hp[s][hb]);
                    double im_b = init_i;
                    double ik_b = estimate_bb_kappa(ins_kn_b[s][hb][b4], im_b, init_i);
                    cm.e_ins_hp_base[s][hb][b4] = std::clamp(std::max(prev_i_b[b4] * 0.85, im_b), 1e-4, 0.45);
                    cm.kappa_ins_hp_base[s][hb][b4] = std::clamp(ik_b, 8.0, 5000.0);
                } else {
                    cm.e_ins_hp_base[s][hb][b4] = std::clamp(std::max(prev_i_b[b4] * 0.85, cm.e_ins_hp[s][hb]), 1e-4, 0.45);
                    cm.kappa_ins_hp_base[s][hb][b4] = cm.kappa_ins_hp[s][hb];
                }
                prev_i_b[b4] = cm.e_ins_hp_base[s][hb][b4];
            }

            double rsum = 0.0;
            for (int d = 0; d < 7; ++d) rsum += rl_counts[s][hb][d] + 0.5;
            for (int d = 0; d < 7; ++d) cm.p_rl[s][hb][d] = (rl_counts[s][hb][d] + 0.5) / rsum;
        }
    }

    // Both-strand symmetric empirical positional jitter
    double e_ind_both = 0.5 * (cm.e_ins_mean[0] + cm.e_ins_mean[1] + cm.e_del_mean[0] + cm.e_del_mean[1]);
    cm.sigma_pos = std::clamp(5.0 + 300.0 * e_ind_both, 5.0, 60.0);

    if (n_highdp_bio < 5) {
        cm.log_pi_art_ratio = 0.0;
    } else {
        double pi_art_rel = (static_cast<double>(n_highdp_str_art) + 1.0) / (static_cast<double>(n_highdp_bio) + 20.0);
        cm.log_pi_art_ratio = std::clamp(std::log(pi_art_rel), -3.5, 0.0);
    }

    if (hom_bleeds.size() >= 10) {
        std::sort(hom_bleeds.begin(), hom_bleeds.end());
        double med_b = hom_bleeds[hom_bleeds.size() / 2];
        cm.e_hom_sub_emp = std::clamp(med_b + 0.015, 0.015, 0.20);
    } else {
        cm.e_hom_sub_emp = std::clamp(0.5 * (cm.e_sub_mean[0] + cm.e_sub_mean[1]) + 0.015, 0.015, 0.20);
    }
    return cm;
}

} // namespace chiasm
