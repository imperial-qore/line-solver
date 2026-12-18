/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_NC_SOLVER_NC_MATCHING_H
#define LINE_SOLVERS_NC_SOLVER_NC_MATCHING_H

/**
 * SolverNC route for a Matching (SchedStrategy::FCFM) node: the exact analysis
 * of an open model Source -> Matching -> Sink, the FCFM stochastic matching
 * model of Comte (2022), through `qsys_match_fcfm`.
 *
 * Twins of MATLAB `sn_is_matching_model.m`, `sn_matching_refusal.m` and
 * `solver_nc_matching_analyzer.m`, and of Java `Solver_nc_matching_analyzer`.
 */

#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "line/api/qsys/qsys_match_fcfm.h"
#include "line/lang/qn/matching_station.h"
#include "line/lang/qn/network_struct.h"
#include "line/solvers/nc/nc_types.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace nc {

namespace matching_detail {

/** 1-based index of the first Matching (FCFM) station, 0 when there is none. */
template <class T>
std::size_t matching_station(const qn::NetworkStruct<T>& sn) {
    for (std::size_t i = 1; i <= sn.stations.size(); ++i)
        if (qn::matching::is_matching(sn, i)) return i;
    return 0;
}

/** 1-based index of the Source station, 0 when there is none. */
template <class T>
std::size_t source_station(const qn::NetworkStruct<T>& sn) {
    for (std::size_t i = 1; i <= sn.stations.size(); ++i) {
        const std::size_t ind = sn.node_of_station(i);
        if (ind != 0 && sn.nodes[ind - 1].nodetype == qn::NodeType::Source) return i;
    }
    return 0;
}

}  // namespace matching_detail

/** True when the model has a Matching (FCFM) station. */
template <class T>
bool sn_is_matching_model(const qn::NetworkStruct<T>& sn) {
    return matching_detail::matching_station(sn) != 0;
}

/**
 * "" when a model with a Matching node fits the exact product-form route,
 * otherwise the reason it does not: open classes only with Poisson arrivals,
 * the Matching node as the only station besides the Source, Source -> Matching
 * -> Sink routing without class switching, no patience, and every visiting
 * class compatible with some class.
 */
template <class T>
std::string sn_matching_refusal(const qn::NetworkStruct<T>& sn) {
    const std::size_t qist = matching_detail::matching_station(sn);
    if (qist == 0) return "The model has no Matching node.";
    const std::size_t K = sn.nclasses;
    for (std::size_t r = 0; r < K; ++r)
        if (!std::isinf(sn.classes[r].population)) return "A Matching node accepts open classes only.";
    const std::size_t srcist = matching_detail::source_station(sn);
    std::size_t nfcfm = 0;
    bool others = false;
    for (std::size_t i = 1; i <= sn.stations.size(); ++i) {
        if (qn::matching::is_matching(sn, i)) ++nfcfm;
        if (i != srcist && i != qist) others = true;
    }
    if (others || nfcfm > 1 || srcist == 0)
        return "SolverNC solves a Matching node in isolation (Source -> Matching -> Sink); "
               "other stations in the same model are not supported. Use SolverCTMC.";
    if (sn.nchains != sn.nclasses) return "SolverNC does not support class switching around a Matching node.";
    const std::vector<double> lam = qn::matching::source_rates(sn);
    for (std::size_t r = 0; r < K; ++r)
        if (lam[r] > 0 && sn.procid(srcist, r + 1) != qn::ProcessType::EXP)
            return "The Matching node product form needs Poisson arrivals; class " + sn.classes[r].name +
                   " has a non-exponential arrival process. Use SolverCTMC.";
    // sn.rt is indexed by stateful node; an exit to the Sink folds back onto the Source,
    // and a pass-through Router on the way is folded out (`rt_dynamics`)
    const Matrix<T> rtd = sn.rt_dynamics();
    const std::size_t qsf = sn.stateful_of_station(qist);
    const std::size_t ssf = sn.stateful_of_station(srcist);
    for (std::size_t r = 0; r < K; ++r) {
        if (!(lam[r] > 0)) continue;
        if (std::fabs(num_traits<T>::to_double(rtd((qsf - 1) * K + r, (ssf - 1) * K + r)) - 1.0) > 1e-12)
            return "Class " + sn.classes[r].name +
                   " does not leave the Matching node to the Sink; SolverNC requires Source -> Matching -> "
                   "Sink routing.";
        if (std::fabs(num_traits<T>::to_double(rtd((ssf - 1) * K + r, (qsf - 1) * K + r)) - 1.0) > 1e-12)
            return "Class " + sn.classes[r].name +
                   " is not routed from the Source to the Matching node with probability 1.";
    }
    const qn::Station<T>& st = sn.stations[qist - 1];
    for (std::size_t r = 0; r < st.impatience.size(); ++r)
        if (st.impatience[r] != lang::ImpatienceType::NONE)
            return "Patience at a Matching node breaks the product form; use SolverCTMC (with setCap).";
    const std::vector<std::vector<bool>> G = qn::matching::compatibility(sn, qist);
    for (std::size_t r = 0; r < K; ++r) {
        if (!(lam[r] > 0)) continue;
        bool any = false;
        for (std::size_t s = 0; s < K; ++s) any = any || G[r][s];
        if (!any)
            return "Class " + sn.classes[r].name +
                   " has no compatible class at the Matching node, so its jobs are never matched.";
    }
    return std::string();
}

/**
 * Exact analysis of Source -> Matching -> Sink by `qsys_match_fcfm`. At the
 * Matching station QN is the mean number waiting, TN the matched rate, RN QN
 * over the accepted arrival rate, UN 0. When the node has no capacity and NCond
 * fails, QN and RN are Inf, TN is NaN and lG is Inf, with a warning.
 */
template <class T>
NcSolution<T> solver_nc_matching_analyzer(const qn::NetworkStruct<T>& sn) {
    const std::string why = sn_matching_refusal(sn);
    if (!why.empty()) throw UnsupportedError(ErrorKind{"Structure"}, why);
    const std::size_t qist = matching_detail::matching_station(sn);
    const std::size_t srcist = matching_detail::source_station(sn);
    const std::size_t M = sn.nstations, K = sn.nclasses;
    const std::vector<double> lam = qn::matching::source_rates(sn);
    const std::vector<std::vector<bool>> Gb = qn::matching::compatibility(sn, qist);
    std::vector<std::vector<double>> G(K, std::vector<double>(K, 0.0));
    for (std::size_t r = 0; r < K; ++r)
        for (std::size_t s = 0; s < K; ++s) G[r][s] = Gb[r][s] ? 1.0 : 0.0;
    const double cap = qist <= sn.cap.size() ? sn.cap[qist - 1] : std::numeric_limits<double>::infinity();
    const qsys::MatchFcfmResult match = qsys::qsys_match_fcfm(lam, G, cap);

    const T zero = num_traits<T>::from_int(0);
    NcSolution<T> out;
    mva::MvaSolution<T>& s = out.sol;
    s.Q = Matrix<T>(M, K, zero);
    s.U = Matrix<T>(M, K, zero);
    s.R = Matrix<T>(M, K, zero);
    s.Tp = Matrix<T>(M, K, zero);
    s.X.assign(K, zero);
    s.C.assign(K, zero);
    s.method = "matching";
    s.iter = 1;
    for (std::size_t r = 0; r < K; ++r) s.Tp(srcist - 1, r) = num_traits<T>::from_double(lam[r]);
    if (match.stable) {
        for (std::size_t r = 0; r < K; ++r) {
            s.Q(qist - 1, r) = num_traits<T>::from_double(match.Q[r]);
            s.Tp(qist - 1, r) = num_traits<T>::from_double(match.X[r]);
            s.R(qist - 1, r) = num_traits<T>::from_double(match.W[r]);
        }
        s.lG = std::log(match.Z);
    } else {
        if constexpr (num_traits<T>::is_exact) {
            throw NumericError(ErrorKind{"Unstable"},
                "The Matching node is unstable: the arrival rates violate NCond (lambda(I) < lambda(N(I)) "
                "for every independent set I of classes). Set a capacity with setCap.");
        } else {
            const double inf = std::numeric_limits<double>::infinity();
            const double nan = std::numeric_limits<double>::quiet_NaN();
            for (std::size_t r = 0; r < K; ++r)
                if (lam[r] > 0) {
                    s.Q(qist - 1, r) = num_traits<T>::from_double(inf);
                    s.R(qist - 1, r) = num_traits<T>::from_double(inf);
                    s.Tp(qist - 1, r) = num_traits<T>::from_double(nan);
                }
            s.lG = inf;
            out.warning =
                "The Matching node is unstable: the arrival rates violate NCond (lambda(I) < lambda(N(I)) for "
                "every independent set I of classes). Set a capacity with setCap.";
        }
    }
    for (std::size_t r = 0; r < K; ++r) {
        s.X[r] = s.Tp(qist - 1, r);
        s.C[r] = s.R(qist - 1, r);
    }
    out.actualmethod = "matching";
    return out;
}

}  // namespace nc
}  // namespace line

#endif  // LINE_SOLVERS_NC_SOLVER_NC_MATCHING_H
