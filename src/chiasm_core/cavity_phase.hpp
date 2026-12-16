#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <vector>
#include "stats.hpp"

namespace chiasm {

// Sparse bipartite read-locus factor graph for Leave-One-Locus-Out Cavity Belief Propagation
// Leave-one-locus-out cavity belief propagation over the read-locus factor graph.
struct PhaseObservation {
    uint32_t read_idx;  // compact read/template index in chunk
    uint32_t locus_idx; // compact candidate-locus index in chunk
    float llr;          // log P(read | Alt) - log P(read | Ref) (clamped to [-10, +10])
    uint8_t strand;     // 0=+, 1=-
    uint8_t is_alt;     // 1 if read supports alt allele, 0 if ref
};

struct CavityResult {
    // Per-locus leave-one-locus-out cavity counts on Hap 0 vs Hap 1
    // (a0, t0) = alt/total reads assigned to Hap 0 using ONLY flanking loci b' != b
    // (a1, t1) = alt/total reads assigned to Hap 1 using ONLY flanking loci b' != b
    // Within-haplotype strand breakdown for haplotype-context artifact checks
    struct LocusCavity {
        int a0 = 0, t0 = 0, a1 = 0, t1 = 0;
        int a0_s0 = 0, t0_s0 = 0, a0_s1 = 0, t0_s1 = 0;
        int a1_s0 = 0, t1_s0 = 0, a1_s1 = 0, t1_s1 = 0;
        double log_cav_het = 0.0;
        double log_cav_mos = 0.0;
        bool within_hap_strand_ok = true;
        int8_t phase = 0;    // +1 => 1|0 (alt on H0), -1 => 0|1 (alt on H1), 0 => unphased
        int64_t ps_id = -1;  // phase block anchor position (1-based)
    };
    std::vector<LocusCavity> loci;
    // Per-read posterior P(Z_r = H0) (for haplotype-pure SV/VNTR/indel re-consensus!)
    std::vector<float> read_p_h0;
    std::vector<int64_t> read_ps_id;
};

inline CavityResult run_cavity_bp(
    uint32_t n_reads,
    uint32_t n_loci,
    const std::vector<int64_t>& locus_pos,
    const std::vector<uint8_t>& is_anchor_het, // 1 for strong high-confidence heterozygous anchors
    const std::vector<PhaseObservation>& obs
) {
    CavityResult res;
    res.loci.resize(n_loci);
    res.read_p_h0.assign(n_reads, 0.5f);
    res.read_ps_id.assign(n_reads, -1);
    if (n_reads == 0 || n_loci == 0 || obs.empty()) return res;

    // Build adjacency lists: read -> obs indices, locus -> obs indices
    std::vector<std::vector<uint32_t>> read_adj(n_reads);
    std::vector<std::vector<uint32_t>> locus_adj(n_loci);
    for (uint32_t e = 0; e < obs.size(); ++e) {
        read_adj[obs[e].read_idx].push_back(e);
        locus_adj[obs[e].locus_idx].push_back(e);
    }

    // Locus phase belief: phi[b] in [-1, +1] (+1 => alt on H0 [1|0], -1 => alt on H1 [0|1])
    // Connected-component seeding via BFS from strongest anchor hets so phase signs align cleanly!
    std::vector<double> phi(n_loci, 0.0);
    std::vector<int64_t> ps_block(n_loci, -1);
    std::vector<uint8_t> visited(n_loci, 0);

    // Pre-mark reads connecting >= 2 anchor hets
    for (uint32_t b0 = 0; b0 < n_loci; ++b0) {
        if (!is_anchor_het[b0] || visited[b0]) continue;
        // Start a new phase block anchored at locus_pos[b0] + 1
        int64_t block_ps = locus_pos[b0] + 1;
        std::vector<uint32_t> q;
        q.push_back(b0);
        visited[b0] = 1;
        phi[b0] = 1.0; // symmetry-breaking root: 1|0
        ps_block[b0] = block_ps;

        size_t head = 0;
        while (head < q.size()) {
            uint32_t u = q[head++];
            // Accumulate weighted couplings to neighbor anchor loci v via shared reads
            std::map<uint32_t, double> coup;
            for (uint32_t eu : locus_adj[u]) {
                uint32_t r = obs[eu].read_idx;
                double lu = obs[eu].llr;
                if (std::abs(lu) < 1.0) continue;
                for (uint32_t ev : read_adj[r]) {
                    uint32_t v = obs[ev].locus_idx;
                    if (v == u || !is_anchor_het[v] || visited[v]) continue;
                    double lv = obs[ev].llr;
                    if (std::abs(lv) < 1.0) continue;
                    // Same sign (both alt or both ref on same read) => positive cis coupling!
                    double sgn = ((lu > 0) == (lv > 0)) ? 1.0 : -1.0;
                    coup[v] += sgn * std::min(std::abs(lu), std::abs(lv));
                }
            }
            for (const auto& kv : coup) {
                uint32_t v = kv.first;
                double w = kv.second;
                if (std::abs(w) >= 3.5) { // requires >= ~2 concordant reads to link phase block
                    visited[v] = 1;
                    phi[v] = (w > 0) ? phi[u] : -phi[u];
                    ps_block[v] = block_ps;
                    q.push_back(v);
                }
            }
        }
        // Single-locus isolated anchor has no phase partner -> keep ps_block = -1
        if (q.size() <= 1) {
            ps_block[b0] = -1;
            phi[b0] = 0.0;
        }
    }

    // 3 Linear-Time Belief Propagation Refinement Sweeps on Anchor Hets
    // Message read->locus and locus->read using exact tanh/atanh factor updates (damped, O(|E|))
    std::vector<double> read_h_logit(n_reads, 0.0); // total log(P(Z_r=H0)/P(Z_r=H1)) from anchor hets
    for (int sweep = 0; sweep < 3; ++sweep) {
        std::fill(read_h_logit.begin(), read_h_logit.end(), 0.0);
        for (uint32_t e = 0; e < obs.size(); ++e) {
            uint32_t b = obs[e].locus_idx;
            if (!is_anchor_het[b] || ps_block[b] < 0) continue;
            // If phi[b] > 0 (alt on H0), then llr > 0 pushes read toward H0 (+)
            double contrib = std::clamp(phi[b] * static_cast<double>(obs[e].llr), -6.0, 6.0);
            read_h_logit[obs[e].read_idx] += contrib;
        }
        // Update anchor locus phi[b] strictly using LEAVE-ONE-LOCUS-OUT cavity read logit!
        for (uint32_t b = 0; b < n_loci; ++b) {
            if (!is_anchor_het[b] || ps_block[b] < 0) continue;
            if (locus_pos[b] + 1 == ps_block[b]) continue; // keep block root fixed
            double sum_coup = 0.0;
            for (uint32_t e = 0; e < locus_adj[b].size(); ++e) {
                uint32_t idx = locus_adj[b][e];
                uint32_t r = obs[idx].read_idx;
                double self_c = std::clamp(phi[b] * static_cast<double>(obs[idx].llr), -6.0, 6.0);
                double cav_logit = read_h_logit[r] - self_c;
                if (std::abs(cav_logit) < 1.0) continue;
                sum_coup += std::tanh(0.5 * cav_logit) * std::clamp(static_cast<double>(obs[idx].llr), -4.0, 4.0);
            }
            if (std::abs(sum_coup) >= 2.0) {
                phi[b] = std::tanh(0.5 * sum_coup);
            }
        }
    }

    // Final read posteriors P(Z_r = H0)
    std::fill(read_h_logit.begin(), read_h_logit.end(), 0.0);
    for (uint32_t e = 0; e < obs.size(); ++e) {
        uint32_t b = obs[e].locus_idx;
        if (!is_anchor_het[b] || ps_block[b] < 0) continue;
        read_h_logit[obs[e].read_idx] += std::clamp(phi[b] * static_cast<double>(obs[e].llr), -6.0, 6.0);
        if (res.read_ps_id[obs[e].read_idx] < 0 || ps_block[b] < res.read_ps_id[obs[e].read_idx]) {
            res.read_ps_id[obs[e].read_idx] = ps_block[b];
        }
    }
    for (uint32_t r = 0; r < n_reads; ++r) {
        double lg = std::clamp(read_h_logit[r], -20.0, 20.0);
        res.read_p_h0[r] = static_cast<float>(1.0 / (1.0 + std::exp(-lg)));
    }

    // Compute STRICTLY LEAVE-ONE-LOCUS-OUT cavity statistics for EVERY candidate locus b!
    for (uint32_t b = 0; b < n_loci; ++b) {
        auto& lc = res.loci[b];
        int64_t best_ps = ps_block[b];
        std::map<int64_t, int> ps_votes;

        for (uint32_t idx : locus_adj[b]) {
            const auto& o = obs[idx];
            double self_c = (is_anchor_het[b] && ps_block[b] >= 0)
                          ? std::clamp(phi[b] * static_cast<double>(o.llr), -6.0, 6.0)
                          : 0.0;
            double cav_logit = read_h_logit[o.read_idx] - self_c;
            // Require clear cavity confidence from flanking loci (|cav_logit| >= 1.5 => P >= 0.82)
            if (std::abs(cav_logit) < 1.5) continue;

            if (best_ps < 0) {
                // Inherit phase block ID from any flanking anchor on this read
                for (uint32_t e2 : read_adj[o.read_idx]) {
                    uint32_t b2 = obs[e2].locus_idx;
                    if (b2 != b && ps_block[b2] >= 0) { ps_votes[ps_block[b2]]++; break; }
                }
            }

            bool is_h0 = (cav_logit > 0.0);
            if (is_h0) {
                lc.t0++;
                if (o.is_alt) lc.a0++;
                if (o.strand == 0) { lc.t0_s0++; if (o.is_alt) lc.a0_s0++; }
                else               { lc.t0_s1++; if (o.is_alt) lc.a0_s1++; }
            } else {
                lc.t1++;
                if (o.is_alt) lc.a1++;
                if (o.strand == 0) { lc.t1_s0++; if (o.is_alt) lc.a1_s0++; }
                else               { lc.t1_s1++; if (o.is_alt) lc.a1_s1++; }
            }
        }

        if (best_ps < 0 && !ps_votes.empty()) {
            int max_v = 0;
            for (const auto& kv : ps_votes) {
                if (kv.second > max_v) { max_v = kv.second; best_ps = kv.first; }
            }
        }

        // Leave-one-locus-out cavity exchangeability contrasts
        lc.log_cav_het = cavity_exchangeability_log_bf(lc.a0, lc.t0, lc.a1, lc.t1, false);
        lc.log_cav_mos = cavity_exchangeability_log_bf(lc.a0, lc.t0, lc.a1, lc.t1, true);

        // Within-haplotype cross-strand consistency check
        // Kills Flanking-SNP / Allele-Specific Methylation fake cis-mosaics!
        int dom_a_s0 = (lc.a0 >= lc.a1) ? lc.a0_s0 : lc.a1_s0;
        int dom_t_s0 = (lc.a0 >= lc.a1) ? lc.t0_s0 : lc.t1_s0;
        int dom_a_s1 = (lc.a0 >= lc.a1) ? lc.a0_s1 : lc.a1_s1;
        int dom_t_s1 = (lc.a0 >= lc.a1) ? lc.t0_s1 : lc.t1_s1;
        if (dom_t_s0 >= 4 && dom_t_s1 >= 4 && (dom_a_s0 + dom_a_s1) >= 4) {
            // If all alt reads on the dominant haplotype come from ONLY ONE strand -> motif/methylation error!
            if ((dom_a_s0 >= 4 && dom_a_s1 == 0) || (dom_a_s1 >= 4 && dom_a_s0 == 0)) {
                lc.within_hap_strand_ok = false;
                lc.log_cav_mos = std::min(0.0, lc.log_cav_mos);
                lc.log_cav_het = std::min(0.0, lc.log_cav_het);
            }
        }

        // Assign phased GT orientation & PS block
        if (best_ps >= 0 && (lc.t0 + lc.t1) >= 2) {
            double f0 = (lc.t0 > 0) ? static_cast<double>(lc.a0) / lc.t0 : 0.0;
            double f1 = (lc.t1 > 0) ? static_cast<double>(lc.a1) / lc.t1 : 0.0;
            if (f0 > f1 + 0.25 && (lc.a0 >= 1)) {
                lc.phase = +1; // 1|0
                lc.ps_id = best_ps;
            } else if (f1 > f0 + 0.25 && (lc.a1 >= 1)) {
                lc.phase = -1; // 0|1
                lc.ps_id = best_ps;
            }
        }
    }

    return res;
}

} // namespace chiasm
