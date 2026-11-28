/**
 * @file fes_solved_tables.h
 * @brief FES rates from a non-product-form solve of the isolated subnetwork.
 *
 * Port of the local functions `fes_solved_tables`, `fes_isolated_network` and
 * `fes_check_copyable` of MATLAB `@ModelAdapter/aggregateFES.m`.
 *
 * The subset is rebuilt as a closed network with its original stations (so a
 * priority or a non-exponential FCFS station keeps the behaviour that breaks
 * product form) and the stochastic-complement routing, and solved once per
 * population state by `options.solver`. The rate is reported per unit visit
 * with the normalisation `fes_build_isolated` applies to the demands (visits
 * relative to the first subset station), so it is interchangeable with the
 * 'mva' table and the Norton escape factor applies to it unchanged.
 *
 * This header is the DEFINITION of `fes::fes_solved_tables`, declared in
 * `fes_aggregate.h`. It needs the CTMC analyzer, which is itself a client of
 * `fes_aggregate.h`; see the include notes there.
 *
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

// Its SSA and LDES clients reach `solver_ctmc_waitq.h`, which includes the CTMC
// analyzer before its own declarations: read from inside that header, this one
// would see an empty waitq. It is then skipped (its guard left undefined) and
// `solver_ctmc_waitq.h` includes it from its bottom, once complete; a function
// template only needs its definition somewhere in the translation unit.
#if defined(LINE_SOLVERS_CTMC_SOLVER_CTMC_WAITQ_H) && !defined(LINE_SOLVERS_CTMC_SOLVER_CTMC_WAITQ_DONE)
#elif !defined(LINE_API_FES_FES_SOLVED_TABLES_H)
#define LINE_API_FES_FES_SOLVED_TABLES_H

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

#include "line/api/fes/fes_aggregate.h"
#include "line/api/fes/ljd_linearize.h"
#include "line/lang/qn/network_builder.h"
#include "line/lang/qn/network_struct.h"
#include "line/solvers/ctmc/solver_ctmc_analyzer.h"
#include "line/solvers/ldes/ldes_engine.h"
#include "line/solvers/ssa/ssa_dispatch.h"
#include "line/solvers/ssa/ssa_types.h"
#include "line/solvers/wrappers/jmt/solver_jmt.h"
#include "line/solvers/wrappers/ldes/ldes_options.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace fes {

namespace detail {

/**
 * `fes_check_copyable`: refuse a station whose behaviour the isolated rebuild
 * would not reproduce. Dropping the feature would give the FES the rates of a
 * different subnetwork, so it is refused by name instead.
 *
 * @param ist 1-based station index in `sn`
 */
template <class T>
void fes_check_copyable(const qn::NetworkStruct<T>& sn, std::size_t ist) {
    const qn::Station<T>& st = sn.stations[ist - 1];
    const std::size_t K = sn.nclasses;
    std::string bad;
    bool par = false;
    for (std::size_t p : st.server_parallelism) par = par || p > 1;
    bool feedback = false;
    for (bool f : st.immfeed) feedback = feedback || f;
    if (st.sched == lang::SchedStrategy::POLLING) {
        bad = "polling";
    } else if (st.svc_rate_fun) {
        bad = "a pass-and-swap service rate function";
    } else if (!st.server_types.empty()) {
        bad = "heterogeneous servers";
    } else if (par) {
        bad = "server parallelism";
    } else if (feedback) {
        bad = "immediate feedback";
    } else if (sn.breakdownparam.find(ist) != sn.breakdownparam.end()) {
        bad = "breakdowns";
    } else {
        const auto rit = sn.retrialparam.find(ist);
        const auto sit = sn.setupparam.find(ist);
        for (std::size_t k = 0; k < K && bad.empty(); ++k) {
            const bool patience =
                (k < st.impatience.size() && st.impatience[k] != lang::ImpatienceType::NONE) ||
                (k < st.patience.size() && !st.patience[k].disabled);
            const bool balking =
                k < st.balking.size() && st.balking[k].strategy != lang::BalkingStrategy::NONE;
            const bool retrial = rit != sn.retrialparam.end() &&
                                 k < rit->second.retrial_proc.size() &&
                                 !rit->second.retrial_proc[k].disabled;
            if (patience || balking || retrial)
                bad = "impatience, balking or retrial";
            else if (sit != sn.setupparam.end() && k < sit->second.setup.size() &&
                     !sit->second.setup[k].disabled)
                bad = "setup times";
        }
    }
    if (!bad.empty())
        throw UnsupportedError(ErrorKind{"Structure"},
                               "Station " + st.name + " has " + bad +
                                   ", which the isolated subnetwork rebuilt for options.solver "
                                   "does not carry; aggregate it with a measured "
                                   "options.throughputTable instead.");
}

/**
 * `fes_isolated_network`: the subset as a closed network holding population
 * `nvec`. Every class is kept (a class with no job here has population zero),
 * so class indices, and with them any class- or joint-dependent rate handle,
 * carry over unchanged.
 */
template <class T>
qn::NetworkStruct<T> fes_isolated_network(const qn::NetworkStruct<T>& sn,
                                          const std::vector<std::size_t>& subsetIndices,
                                          const std::vector<Matrix<T>>& Pk, const Matrix<T>& visits,
                                          const std::vector<int>& nvec) {
    const std::size_t K = sn.nclasses;
    const std::size_t M_sub = subsetIndices.size();
    qn::Network<T> iso(sn.name + "_FESsub");
    std::vector<std::size_t> nodes(M_sub, 0);
    for (std::size_t a = 0; a < M_sub; ++a) {
        const std::size_t ist = subsetIndices[a];
        fes_check_copyable(sn, ist);
        const qn::Station<T>& st = sn.stations[ist - 1];
        if (st.nodetype == lang::NodeType::Delay && st.sched == lang::SchedStrategy::INF) {
            nodes[a] = iso.add_delay(st.name);
        } else if (st.nodetype == lang::NodeType::Queue || st.nodetype == lang::NodeType::Delay) {
            nodes[a] = iso.add_queue(st.name, st.sched);
            if (!std::isinf(st.nservers)) iso.set_number_of_servers(nodes[a], st.nservers);
            if (std::isfinite(st.cap)) iso.set_capacity(nodes[a], st.cap);
        } else {
            throw UnsupportedError(ErrorKind{"Node"},
                                   "Unsupported station type at station " + st.name + ".");
        }
    }
    std::vector<std::size_t> isoClasses(K, 0);
    for (std::size_t k = 0; k < K; ++k) {
        // the first station with the largest visit ratio, as MATLAB's max
        std::size_t ref = 0;
        for (std::size_t a = 1; a < M_sub; ++a)
            if (visits(a, k) > visits(ref, k)) ref = a;
        isoClasses[k] = iso.add_closed_class(sn.classes[k].name, static_cast<double>(nvec[k]),
                                             nodes[ref], sn.classes[k].prio);
    }
    for (std::size_t a = 0; a < M_sub; ++a) {
        const std::size_t ist = subsetIndices[a];
        const qn::Station<T>& st = sn.stations[ist - 1];
        const bool isDelayNode = st.nodetype == lang::NodeType::Delay && st.sched == lang::SchedStrategy::INF;
        for (std::size_t k = 0; k < K; ++k) {
            const bool have = ist - 1 < sn.service.size() && k < sn.service[ist - 1].size();
            if (!have || sn.service[ist - 1][k].disabled) {
                iso.set_service(nodes[a], isoClasses[k], lang::Distrib<T>::disabled_dist());
                continue;
            }
            iso.set_service(nodes[a], isoClasses[k], sn.service[ist - 1][k]);
            // the DPS / GPS weight, or the SEPT / LEPT rank, of a queue
            if (!isDelayNode && k < st.schedparam.size() &&
                st.schedparam[k] > num_traits<T>::from_int(0))
                iso.set_sched_param(nodes[a], isoClasses[k], st.schedparam[k]);
        }
        if (!st.lldscaling.empty()) iso.set_limited_load_dependence(nodes[a], st.lldscaling);
        if (st.cdscaling) iso.set_class_dependence(nodes[a], st.cdscaling, st.cdscalingpeak);
        if (st.jdscaling) iso.set_joint_dependence(nodes[a], st.jdscaling, st.jdscalingpeak);
    }
    qn::RoutingMatrix<T> P = iso.init_routing_matrix();
    for (std::size_t k = 0; k < K; ++k)
        for (std::size_t a = 0; a < M_sub; ++a)
            for (std::size_t b = 0; b < M_sub; ++b)
                if (Pk[k](a, b) != num_traits<T>::from_int(0))
                    P.set(isoClasses[k], isoClasses[k], nodes[a], nodes[b], Pk[k](a, b));
    iso.link(P);
    return iso.get_struct();
}

/** The (M_sub x K) Q, U and T of one isolated solve, as doubles. */
struct FesIsoAvg {
    Matrix<double> Q, U, T;
};

template <class T>
Matrix<double> fes_to_double(const Matrix<T>& A) {
    Matrix<double> B(A.rows(), A.cols(), 0.0);
    for (std::size_t i = 0; i < A.rows(); ++i)
        for (std::size_t j = 0; j < A.cols(); ++j) B(i, j) = num_traits<T>::to_double(A(i, j));
    return B;
}

template <class T>
FesIsoAvg fes_solve_isolated(const qn::NetworkStruct<T>& isoSn, const FesOptions& options) {
    FesIsoAvg r;
    if (options.solver == "ctmc") {
        ctmc::CtmcOptions o;
        o.seed = options.seed;
        const mva::AvgResult<T> a = ctmc::solver_ctmc_run_analyzer(isoSn, o);
        r.Q = fes_to_double(a.QN);
        r.U = fes_to_double(a.UN);
        r.T = fes_to_double(a.TN);
    } else if (options.solver == "ssa") {
        ssa::SsaOptions o;
        o.seed = static_cast<unsigned long>(options.seed);
        o.verbose = false;
        // unqualified: found by argument-dependent lookup at instantiation,
        // where the SSA dispatcher is complete whatever the include order
        const ssa::SsaSolution a = solver_ssa(isoSn, o);
        r.Q = a.QN;
        r.U = a.UN;
        r.T = a.TN;
    } else if (options.solver == "jmt") {
        jmt::JmtOptions o;
        o.seed = options.seed;
        o.verbose = false;
        const jmt::JmtResult<T> a = jmt::solver_jmt_run_analyzer(isoSn, o);
        r.Q = fes_to_double(a.avg.QN);
        r.U = fes_to_double(a.avg.UN);
        r.T = fes_to_double(a.avg.TN);
    } else if (options.solver == "ldes") {
        ldes::LdesOptions o;
        o.seed = options.seed;
        const ldes::LdesResult a = ldes::ldes_engine_solve(isoSn, o);
        r.Q = a.QN;
        r.U = a.UN;
        r.T = a.TN;
    } else {
        throw InputError(ErrorKind{"Option"},
                         "aggregateFES: options.solver '" + options.solver +
                             "' is not supported: use 'mva', 'ctmc', 'ssa', 'jmt' or 'ldes'.");
    }
    return r;
}

}  // namespace detail

template <class T>
FesSolvedTables<T> fes_solved_tables(const qn::NetworkStruct<T>& sn,
                                     const std::vector<std::size_t>& subsetIndices,
                                     const std::vector<Matrix<T>>& Pk, const Matrix<T>& visits,
                                     const std::vector<int>& cutoffs, const FesOptions& options) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t K = cutoffs.size();
    const std::size_t M_sub = subsetIndices.size();
    std::size_t tableSize = 1;
    for (int c : cutoffs) tableSize *= static_cast<std::size_t>(c + 1);
    // visits relative to the first subset station, as fes_build_isolated
    // normalises the demands
    std::vector<double> vnormSum(K, 0.0);
    for (std::size_t k = 0; k < K; ++k) {
        const double v1 = num_traits<T>::to_double(visits(0, k));
        for (std::size_t a = 0; a < M_sub; ++a) {
            const double v = num_traits<T>::to_double(visits(a, k));
            vnormSum[k] += v1 > 0.0 ? v / v1 : v;
        }
    }
    FesSolvedTables<T> out;
    out.scalingTable.assign(K, std::vector<T>(tableSize, zero));
    out.Qtab.assign(tableSize, Matrix<T>(M_sub, K, zero));
    out.Utab.assign(tableSize, Matrix<T>(M_sub, K, zero));
    for (std::size_t idx = 0; idx < tableSize; ++idx) {
        const std::vector<int> nvec = ljd_delinearize(idx + 1, cutoffs);
        int tot = 0;
        for (int n : nvec) tot += n;
        if (tot == 0) continue;  // an empty subnetwork holds nothing and serves nothing
        const qn::NetworkStruct<T> isoSn =
            detail::fes_isolated_network(sn, subsetIndices, Pk, visits, nvec);
        const detail::FesIsoAvg a = detail::fes_solve_isolated(isoSn, options);
        auto fin = [](const Matrix<double>& A, std::size_t i, std::size_t k) {
            if (i >= A.rows() || k >= A.cols()) return 0.0;
            return std::isfinite(A(i, k)) ? A(i, k) : 0.0;
        };
        std::vector<double> tsum(K, 0.0);
        for (std::size_t i = 0; i < M_sub; ++i)
            for (std::size_t k = 0; k < K; ++k) {
                out.Qtab[idx](i, k) = num_traits<T>::from_double(fin(a.Q, i, k));
                out.Utab[idx](i, k) = num_traits<T>::from_double(fin(a.U, i, k));
                tsum[k] += fin(a.T, i, k);
            }
        for (std::size_t k = 0; k < K; ++k)
            if (nvec[k] > 0 && vnormSum[k] > 0.0)
                out.scalingTable[k][idx] = num_traits<T>::from_double(tsum[k] / vnormSum[k]);
        if (options.verbose) {
            std::string ns = "[", xs = "[";
            for (std::size_t k = 0; k < K; ++k) {
                char buf[64];
                std::snprintf(buf, sizeof(buf), "%.4g",
                              num_traits<T>::to_double(out.scalingTable[k][idx]));
                ns += (k ? " " : "") + std::to_string(nvec[k]);
                xs += (k ? " " : "") + std::string(buf);
            }
            std::printf("FES %s solve at population %s]: X = %s]\n", options.solver.c_str(),
                        ns.c_str(), xs.c_str());
        }
    }
    return out;
}

}  // namespace fes
}  // namespace line

#endif  // LINE_API_FES_FES_SOLVED_TABLES_H (deferred while solver_ctmc_waitq.h is open)
