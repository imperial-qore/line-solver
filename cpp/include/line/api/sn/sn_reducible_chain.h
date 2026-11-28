#pragma once
/**
 * @file sn_reducible_chain.h
 * @brief Port of `sn_reducible_chain_refusal.m`: refusal of a closed chain whose
 *        (station,class) routing is reducible.
 *
 * A chain is a set of CLASSES (a connected component of class switching), but a
 * job moves over (stateful node, class) PAIRS. Class switching can join two
 * classes into one chain while splitting their pairs into disjoint closed sets;
 * jobs then never cross between the sets, so each set holds a population fixed
 * by the initial state, whereas the product-form solvers normalize the whole
 * chain population over every set at once and return a stationary mixture that
 * no initial state produces (test_CQN_Reduc_1: X = 0.48327 in every cell
 * against the exact 0.282609 and 0.695652). The exact answer is the product
 * form with one chain per closed set, which the class-based chain cannot
 * express, so SolverMVA and SolverNC refuse the model instead.
 *
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "line/api/mc/stronglyconncomp.h"
#include "line/lang/qn/network_struct.h"
#include "line/num/number.h"
#include "line/util/matrix.h"

namespace line {
namespace api {

/**
 * The by-name refusal of the first closed chain whose (station,class) routing
 * has more than one closed communicating class reachable from the reference
 * stations, or "" when there is none. The pairs searched are those reachable
 * from (refstat(r), r) over the classes r of the chain that hold jobs; a closed
 * set counts only if it carries routing. A chain holding a single job is never
 * refused (absorption-weighted mixture, exact). Chains are numbered from 1.
 */
template <class T>
std::string sn_reducible_chain_refusal(const qn::NetworkStruct<T>& sn) {
    const std::size_t K = sn.nclasses;
    const std::size_t n = sn.rt.rows();
    if (n == 0 || sn.rt.cols() != n || sn.chains.empty()) return std::string();
    const T zero = num_traits<T>::from_int(0);
    const std::vector<double> njobs = sn.njobs();
    const std::vector<double> st2sf = sn.station_to_stateful();
    for (std::size_t c = 0; c < sn.nchains && c < sn.chains.size(); ++c) {
        bool any = false, closed = true;
        for (std::size_t r = 0; r < K && r < sn.chains[c].size(); ++r)
            if (sn.chains[c][r]) {
                any = true;
                if (!std::isfinite(njobs[r])) closed = false;
            }
        if (!any || !closed) continue;  // open or mixed chain: populations are not conserved
        // One job has no population to split: its time average is the mixture of
        // the closed sets weighted by its absorption probabilities from the
        // reference pair, which the visit ratios already hold (cs_transient_class).
        double pop = 0.0;
        for (std::size_t r = 0; r < K && r < sn.chains[c].size(); ++r)
            if (sn.chains[c][r]) pop += njobs[r];
        if (pop <= 1.0) continue;
        std::vector<bool> reach(n, false);
        std::vector<std::size_t> frontier;
        for (std::size_t r = 0; r < K && r < sn.chains[c].size(); ++r) {
            if (!sn.chains[c][r] || !(njobs[r] > 0)) continue;
            const double isf = st2sf[sn.classes[r].refstat - 1];
            const std::size_t v = (static_cast<std::size_t>(isf) - 1) * K + r;
            if (v < n && !reach[v]) {
                reach[v] = true;
                frontier.push_back(v);
            }
        }
        if (frontier.empty()) continue;
        while (!frontier.empty()) {
            std::vector<std::size_t> next;
            for (std::size_t u : frontier)
                for (std::size_t w = 0; w < n; ++w)
                    if (!reach[w] && sn.rt(u, w) != zero) {
                        reach[w] = true;
                        next.push_back(w);
                    }
            frontier.swap(next);
        }
        std::vector<std::size_t> idx;
        for (std::size_t v = 0; v < n; ++v)
            if (reach[v]) idx.push_back(v);
        const std::size_t m = idx.size();
        Matrix<double> sub(m, m);
        std::vector<bool> routed(m, false);
        for (std::size_t a = 0; a < m; ++a) {
            for (std::size_t w = 0; w < n; ++w)
                if (sn.rt(idx[a], w) != zero) {
                    routed[a] = true;
                    break;
                }
            for (std::size_t b = 0; b < m; ++b) sub(a, b) = (sn.rt(idx[a], idx[b]) != zero) ? 1.0 : 0.0;
        }
        const mc::SccResult scc = mc::stronglyconncomp(sub);
        std::size_t nclosed = 0;
        for (std::size_t s = 0; s < scc.numSCC(); ++s) {
            if (!scc.recurrent[s]) continue;
            for (std::size_t a : scc.members[s])
                if (routed[a]) {
                    ++nclosed;
                    break;
                }
        }
        if (nclosed > 1)
            return "Chain " + std::to_string(c + 1) + " splits into " + std::to_string(nclosed) +
                   " closed sets of (station,class) pairs that jobs cannot move between, so each set "
                   "holds a population fixed by the initial state, while a chain is a set of classes "
                   "whose population is normalized over all of them. A reducible class-switching chain "
                   "is not supported by the solver; use SolverCTMC, SolverSSA or SolverJMT.";
    }
    return std::string();
}

}  // namespace api
}  // namespace line
