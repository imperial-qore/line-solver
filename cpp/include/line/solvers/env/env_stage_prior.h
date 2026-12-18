/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_ENV_ENV_STAGE_PRIOR_H
#define LINE_SOLVERS_ENV_ENV_STAGE_PRIOR_H

/**
 * @file
 * @ingroup line_solvers
 * Mean-preserving entry prior of a discrete (CTMC) stage under the SolverENV
 * mean-field coupling.
 *
 * Twin of MATLAB `SolverENV.dependentRoundingPrior` (owner decision
 * 2026-12-06): a discrete stage cannot start from the fractional entry marginal
 * the coupling hands it, so it starts from a prior over lattice states whose
 * mean IS that marginal, and its transient is the prior mixture of the
 * transients from those states (a CTMC transient is linear in its initial law).
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "line/lang/qn/network_struct.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace env {

/** A prior over lattice states: `states[s][i][r]` jobs of class r at station i, with probability `probs[s]`. */
struct EnvStagePrior {
    std::vector<std::vector<std::vector<std::size_t>>> states;
    std::vector<double> probs;
};

/**
 * SYSTEMATIC DEPENDENT ROUNDING of the station x class marginal `Q` (Madow,
 * Ann. Math. Stat. 20, 1949; the systematic member of the dependent-rounding
 * family of Srinivasan, FOCS 2001).
 *
 * Within each chain the cells are laid out station-major, class-minor, as
 * `roundMarginalPreservingChains` lays them out; their fractional parts f are
 * cumulated into S_k, and cell k is rounded up iff an integer lies in
 * (S_{k-1}-U, S_k-U] for ONE uniform U shared by all chains. The prior is the
 * exact law of the resulting state, enumerated over the intervals between the
 * breakpoints frac(S_k): nothing is sampled and nothing needs a seed.
 * E[n(i,r)] = Q(i,r) for every cell, and a closed chain holds exactly its
 * population in every state.
 */
template <class T>
EnvStagePrior env_dependent_rounding_prior(const qn::NetworkStruct<T>& sn, const Matrix<double>& Q) {
    const std::size_t M = Q.rows();
    const std::size_t K = Q.cols();
    std::vector<std::vector<double>> F(M, std::vector<double>(K, 0.0));
    std::vector<std::vector<double>> f(M, std::vector<double>(K, 0.0));
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k) {
            const double q = std::max(0.0, Q(i, k));
            F[i][k] = std::floor(q);
            f[i][k] = q - F[i][k];
        }
    const std::vector<double> nj = sn.njobs();
    // The chains of the stage struct; a struct that was never refreshed carries
    // none, and then every class is its own chain, which is the per-class rule
    // the integer rounding this replaces applied.
    std::vector<std::vector<bool>> chains = sn.chains;
    if (chains.empty()) {
        chains.assign(K, std::vector<bool>(K, false));
        for (std::size_t k = 0; k < K; ++k) chains[k][k] = true;
    }
    const std::size_t nch = chains.size();
    std::vector<std::vector<std::size_t>> cellRow(nch), cellCol(nch);
    std::vector<std::vector<double>> cums(nch);
    std::vector<long> targets(nch, 0);
    std::vector<bool> closed(nch, false);
    std::vector<double> bps;
    bps.push_back(0.0);
    bps.push_back(1.0);
    for (std::size_t c = 0; c < nch; ++c) {
        std::vector<std::size_t> cls;
        double N = 0.0;
        for (std::size_t k = 0; k < K && k < chains[c].size(); ++k)
            if (chains[c][k]) {
                cls.push_back(k);
                N += (k < nj.size()) ? nj[k] : 0.0;
            }
        if (cls.empty()) continue;
        std::vector<double> fc;
        double floorSum = 0.0, qSum = 0.0;
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t k : cls) {
                cellRow[c].push_back(i);
                cellCol[c].push_back(k);
                fc.push_back(f[i][k]);
                floorSum += F[i][k];
                qSum += F[i][k] + f[i][k];
            }
        if (std::isfinite(N)) {
            // The entry marginal is a mixture of transient means, so its chain
            // total carries the integrator's drift; the fractional parts are
            // rescaled onto the integer residual the chain must hold.
            closed[c] = true;
            targets[c] = static_cast<long>(std::llround(N - floorSum));
            double s = 0.0;
            for (double v : fc) s += v;
            if (targets[c] < 0 || targets[c] > static_cast<long>(fc.size()) || (s <= 0.0 && targets[c] > 0))
                throw InternalError(ErrorKind("Invariant"),
                    "SolverENV: the entry marginal of chain " + std::to_string(c + 1) + " holds " +
                    std::to_string(qSum) + " jobs and cannot be placed on a lattice state of population " +
                    std::to_string(N) + ".");
            if (s > 0.0)
                for (double& v : fc) v = std::min(v * (static_cast<double>(targets[c]) / s), 1.0);
        }
        double acc = 0.0;
        for (double v : fc) {
            acc += v;
            cums[c].push_back(acc);
            bps.push_back(acc - std::floor(acc));
        }
    }
    for (double& b : bps) b = std::min(std::max(b, 0.0), 1.0);
    std::sort(bps.begin(), bps.end());
    EnvStagePrior out;
    for (std::size_t m = 0; m + 1 < bps.size(); ++m) {
        const double len = bps[m + 1] - bps[m];
        if (len <= 1e-9) continue;  // a repeated breakpoint, or one split by rounding noise
        const double U = 0.5 * (bps[m] + bps[m + 1]);
        std::vector<std::vector<double>> n = F;
        for (std::size_t c = 0; c < nch; ++c) {
            if (cums[c].empty()) continue;
            long ups = 0;
            for (std::size_t j = 0; j < cums[c].size(); ++j) {
                const double prev = (j == 0) ? 0.0 : cums[c][j - 1];
                const double up = std::ceil(cums[c][j] - U) - std::ceil(prev - U);
                n[cellRow[c][j]][cellCol[c][j]] += up;
                ups += static_cast<long>(std::llround(up));
            }
            if (closed[c] && ups != targets[c])
                throw InternalError(ErrorKind("Invariant"),
                    "SolverENV: dependent rounding lost the population of chain " + std::to_string(c + 1) + ".");
        }
        std::vector<std::vector<std::size_t>> ns(M, std::vector<std::size_t>(K, 0));
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t k = 0; k < K; ++k)
                ns[i][k] = static_cast<std::size_t>(std::llround(n[i][k]));
        out.states.push_back(ns);
        out.probs.push_back(len);
    }
    double tot = 0.0;
    for (double p : out.probs) tot += p;
    for (double& p : out.probs) p /= tot;
    return out;
}

}  // namespace env
}  // namespace line

#endif  // LINE_SOLVERS_ENV_ENV_STAGE_PRIOR_H
