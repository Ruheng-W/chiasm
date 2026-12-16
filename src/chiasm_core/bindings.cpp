#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "channel.hpp"
#include "stats.hpp"
#include "rle_align.hpp"
#include "cavity_phase.hpp"
#include "sv_flow.hpp"
#include "caller.hpp"

namespace py = pybind11;

PYBIND11_MODULE(_core, m) {
    m.doc() = "CHIASM native C++20/OpenMP unified variant and structural variant calling core";

    py::class_<chiasm::ChannelModel>(m, "ChannelModel")
        .def(py::init<>())
        .def_readonly("is_paired", &chiasm::ChannelModel::is_paired)
        .def_readonly("mean_rlen", &chiasm::ChannelModel::mean_rlen)
        .def_readonly("p99_rlen", &chiasm::ChannelModel::p99_rlen)
        .def_readonly("ins_mean", &chiasm::ChannelModel::ins_mean)
        .def_readonly("ins_sd", &chiasm::ChannelModel::ins_sd)
        .def_readonly("median_depth", &chiasm::ChannelModel::median_depth)
        .def_readonly("mean_depth", &chiasm::ChannelModel::mean_depth)
        .def_readonly("phi_depth", &chiasm::ChannelModel::phi_depth)
        .def_readonly("total_err_rate", &chiasm::ChannelModel::total_err_rate)
        .def_readonly("eps_chim", &chiasm::ChannelModel::eps_chim)
        .def_readonly("sigma_pos", &chiasm::ChannelModel::sigma_pos)
        .def_readonly("log_pi_art_ratio", &chiasm::ChannelModel::log_pi_art_ratio)
        .def_readonly("e_hom_sub_emp", &chiasm::ChannelModel::e_hom_sub_emp)
        .def("sub_alt_err", &chiasm::ChannelModel::sub_alt_err)
        .def("indel_err", &chiasm::ChannelModel::indel_err,
             py::arg("strand"), py::arg("hp_len"), py::arg("indel_len"), py::arg("is_pure_hp") = false, py::arg("hp_base") = -1)
        .def("to_dict", [](const chiasm::ChannelModel& cm) {
            py::dict d;
            d["is_paired"] = cm.is_paired;
            d["mean_rlen"] = cm.mean_rlen;
            d["p99_rlen"] = cm.p99_rlen;
            d["ins_mean"] = cm.ins_mean;
            d["ins_sd"] = cm.ins_sd;
            d["median_depth"] = cm.median_depth;
            d["mean_depth"] = cm.mean_depth;
            d["phi_depth"] = cm.phi_depth;
            d["total_err_rate"] = cm.total_err_rate;
            d["e_sub_mean"] = std::vector<double>{cm.e_sub_mean[0], cm.e_sub_mean[1]};
            d["e_ins_mean"] = std::vector<double>{cm.e_ins_mean[0], cm.e_ins_mean[1]};
            d["e_del_mean"] = std::vector<double>{cm.e_del_mean[0], cm.e_del_mean[1]};
            d["kappa_sub"] = std::vector<double>{cm.kappa_sub[0], cm.kappa_sub[1]};
            d["eps_chim"] = cm.eps_chim;
            d["sigma_pos"] = cm.sigma_pos;
            d["log_pi_art_ratio"] = cm.log_pi_art_ratio;
            d["e_hom_sub_emp"] = cm.e_hom_sub_emp;
            return d;
        });

    py::class_<chiasm::AlleleScore>(m, "AlleleScore")
        .def_readonly("ll_00", &chiasm::AlleleScore::ll_00)
        .def_readonly("ll_01", &chiasm::AlleleScore::ll_01)
        .def_readonly("ll_11", &chiasm::AlleleScore::ll_11)
        .def_readonly("ll_mos", &chiasm::AlleleScore::ll_mos)
        .def_readonly("ll_str_art", &chiasm::AlleleScore::ll_str_art)
        .def_readonly("log_bf_dip", &chiasm::AlleleScore::log_bf_dip)
        .def_readonly("log_bf_mos", &chiasm::AlleleScore::log_bf_mos)
        .def_readonly("log_bio_vs_str", &chiasm::AlleleScore::log_bio_vs_str)
        .def_readonly("log_bf_net", &chiasm::AlleleScore::log_bf_net)
        .def_readonly("best_gt", &chiasm::AlleleScore::best_gt)
        .def_readonly("gq", &chiasm::AlleleScore::gq)
        .def_readonly("is_mosaic", &chiasm::AlleleScore::is_mosaic);

    m.def("calibrate_channel", &chiasm::calibrate_channel,
          py::arg("bam_path"), py::arg("ref_path"), py::arg("region") = "");

    m.def("run_call", [](const std::string& bam_path,
                         const std::string& ref_path,
                         const std::string& out_vcf,
                         const std::string& region,
                         const std::string& sample_name,
                         int threads,
                         const std::string& paradigm,
                         bool verbose) {
        chiasm::CallConfig cfg;
        cfg.bam_path = bam_path;
        cfg.ref_path = ref_path;
        cfg.out_vcf = out_vcf;
        cfg.region = region;
        cfg.sample_name = sample_name;
        cfg.threads = threads;
        cfg.verbose = verbose;
        if (paradigm == "unified") cfg.paradigm = chiasm::Paradigm::UNIFIED;
        else if (paradigm == "mdl") cfg.paradigm = chiasm::Paradigm::MDL;
        else if (paradigm == "flow") cfg.paradigm = chiasm::Paradigm::FLOW;
        else if (paradigm == "cavity") cfg.paradigm = chiasm::Paradigm::CAVITY;
        else throw std::invalid_argument("Unknown paradigm: " + paradigm);
        py::gil_scoped_release release;
        return chiasm::run_chiasm_call(cfg);
    }, py::arg("bam_path"), py::arg("ref_path"), py::arg("out_vcf"),
       py::arg("region") = "", py::arg("sample_name") = "SAMPLE",
       py::arg("threads") = 4, py::arg("paradigm") = "unified", py::arg("verbose") = false);

    m.def("log_betabinom", &chiasm::log_betabinom);
    m.def("log_sfbb_null", &chiasm::log_sfbb_null);
    m.def("score_locus", [](int k0, int n0, int k1, int n1,
                            double e0, double kappa0, double e1, double kappa1,
                            double log_pi_art_ratio, double z_end_raw,
                            int a0, int t0, int a1, int t1) {
        chiasm::CavityCounts cc;
        cc.a0 = a0; cc.t0 = t0; cc.a1 = a1; cc.t1 = t1;
        if (t0 >= 2 && t1 >= 2) {
            cc.log_cav_het = chiasm::cavity_exchangeability_log_bf(a0, t0, a1, t1, false);
            cc.log_cav_mos = chiasm::cavity_exchangeability_log_bf(a0, t0, a1, t1, true);
        }
        return chiasm::score_biallelic_locus(k0, n0, k1, n1, e0, kappa0, e1, kappa1,
                                             log_pi_art_ratio, z_end_raw, 0.0, cc);
    }, py::arg("k0"), py::arg("n0"), py::arg("k1"), py::arg("n1"),
       py::arg("e0"), py::arg("kappa0"), py::arg("e1"), py::arg("kappa1"),
       py::arg("log_pi_art_ratio") = -3.0, py::arg("z_end_raw") = 0.0,
       py::arg("a0") = 0, py::arg("t0") = 0, py::arg("a1") = 0, py::arg("t1") = 0);

    m.def("rle_forward_loglik", [](const std::string& read_seq, const std::string& hap_seq,
                                   const chiasm::ChannelModel& cm, int strand) {
        auto r = chiasm::rle_encode(read_seq);
        auto h = chiasm::rle_encode(hap_seq);
        return chiasm::rle_forward_loglik(r, h, cm, strand);
    }, py::arg("read_seq"), py::arg("hap_seq"), py::arg("channel"), py::arg("strand") = 0);

    m.def("convex_rl_deconvolve", &chiasm::convex_rl_deconvolve);
}
