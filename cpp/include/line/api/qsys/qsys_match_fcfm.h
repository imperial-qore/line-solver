/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MATCH_FCFM_H
#define LINE_API_QSYS_QSYS_MATCH_FCFM_H

/**
 * @file
 * @ingroup api_qsys
 * Exact analysis of the first-come-first-matched (FCFM) stochastic matching
 * model (Comte 2022).
 *
 * Port of matlab/src/api/qsys/qsys_match_fcfm.m (twin of the JAR
 * `Qsys_match_fcfm` and python `qsys_match_fcfm`). Items of class i = 0..R-1
 * arrive as independent Poisson processes of rate lambda[i]. G is the
 * symmetric 0/1 compatibility graph between classes, with a zero diagonal. An
 * arriving class-i item is matched at once with the OLDEST waiting item whose
 * class is a neighbour of i in G, and both leave. When no compatible item is
 * waiting, the arrival joins the queue, or is lost when the queue already
 * holds K items (K = Inf: no limit).
 *
 * The ordered queue (c_1..c_m), oldest first, has the order-independent
 * product form pi(c_1..c_m) = (1/Z) prod_p lambda[c_p] / mu(V_p), with
 * mu(A) = lambda(N(A)) and V_p = {c_1..c_p}. With K = Inf this requires
 * NCond: lambda(A) < lambda(N(A)) for every non-empty independent set A; when
 * it fails the result is flagged unstable (Q = W = Inf, X = NaN, Z = Inf).
 *
 * References: Comte (2022), Stochastic non-bipartite matching models and
 * order-independent loss queues, Stochastic Models 38(1):1-36. Berezner,
 * Krzesinski (1996), Order independent loss queues, Queueing Systems
 * 23:331-335.
 */

#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "line/util/error.h"

namespace line {
namespace qsys {

/** Return value of qsys_match_fcfm. Vectors have R entries, matrices R x R. */
struct MatchFcfmResult {
    std::vector<double> Q;       ///< mean number of waiting items per class
    std::vector<double> W;       ///< mean wait per accepted arrival (0 if none accepted)
    std::vector<double> X;       ///< rate at which class-i items leave matched
    std::vector<double> omega;   ///< P(a class-i arrival finds no compatible item)
    std::vector<double> pblock;  ///< P(a class-i arrival is lost), 0 when K = Inf
    /** pmatch[i][j]: P(a class-i arrival waits and is later matched by a class j). */
    std::vector<std::vector<double>> pmatch;
    /** rmatch[i][j]: rate of matches of the edge {i,j} (symmetric). */
    std::vector<std::vector<double>> rmatch;
    double P0 = 0.0;             ///< probability of the empty queue
    double Z = 0.0;              ///< normalizing constant
    std::vector<double> piSet;   ///< P(set of waiting classes = A), indexed by bitmask A
    bool stable = true;          ///< false when K = Inf and NCond fails
};

namespace detail {
inline int match_ctz(unsigned x) {
    int n = 0;
    while (!(x & 1u)) {
        x >>= 1;
        ++n;
    }
    return n;
}
inline int match_popcount(unsigned x) {
    int n = 0;
    for (; x; x &= x - 1) ++n;
    return n;
}
}  // namespace detail

/**
 * @brief Exact FCFM matching model.
 *
 * @param lam  (R) arrival rates (finite, >= 0)
 * @param Gm   R x R symmetric 0/1 compatibility graph, zero diagonal
 * @param Kcap capacity on the total number of waiting items (+Inf: none)
 */
inline MatchFcfmResult qsys_match_fcfm(const std::vector<double>& lam,
                                       const std::vector<std::vector<double>>& Gm,
                                       double Kcap = std::numeric_limits<double>::infinity()) {
    const ErrorKind arg{"Argument"};
    const std::size_t R = lam.size();
    for (std::size_t i = 0; i < R; ++i)
        if (!(lam[i] >= 0) || std::isinf(lam[i]))
            throw InputError(arg, "Arrival rates must be finite and non-negative.");
    bool shape = Gm.size() == R;
    for (std::size_t i = 0; shape && i < R; ++i) shape = Gm[i].size() == R;
    if (!shape)
        throw InputError(arg, "The compatibility graph must be a " + std::to_string(R) + "x" +
                                  std::to_string(R) + " matrix.");
    std::vector<std::vector<bool>> G(R, std::vector<bool>(R, false));
    for (std::size_t i = 0; i < R; ++i)
        for (std::size_t j = 0; j < R; ++j) G[i][j] = Gm[i][j] != 0;
    for (std::size_t i = 0; i < R; ++i) {
        if (G[i][i]) throw InputError(arg, "The compatibility graph must be symmetric with a zero diagonal.");
        for (std::size_t j = 0; j < R; ++j)
            if (G[i][j] != G[j][i])
                throw InputError(arg, "The compatibility graph must be symmetric with a zero diagonal.");
    }
    if (R > 24)
        throw InputError(arg, "qsys_match_fcfm enumerates the 2^R class sets; R > 24 classes is not supported.");
    const bool infK = std::isinf(Kcap) || std::isnan(Kcap) || Kcap >= 2147483647.0;
    if (!infK && !(Kcap >= 0 && Kcap == std::floor(Kcap)))
        throw InputError(arg, "The capacity K must be a non-negative integer or Inf.");

    const unsigned nS = 1u << R;
    std::vector<unsigned> nbmask(R, 0);
    for (std::size_t i = 0; i < R; ++i)
        for (std::size_t j = 0; j < R; ++j)
            if (G[i][j]) nbmask[i] |= 1u << j;
    std::vector<bool> indep(nS, false);
    std::vector<double> muA(nS, 0.0), lamA(nS, 0.0);
    indep[0] = true;
    for (unsigned A = 1; A < nS; ++A) {
        const int low = detail::match_ctz(A);
        const unsigned Ar = A ^ (1u << low);
        indep[A] = indep[Ar] && (Ar & nbmask[low]) == 0;
        if (indep[A]) {
            unsigned nbA = 0;
            for (std::size_t i = 0; i < R; ++i)
                if ((A >> i) & 1u) {
                    nbA |= nbmask[i];
                    lamA[A] += lam[i];
                }
            for (std::size_t j = 0; j < R; ++j)
                if ((nbA >> j) & 1u) muA[A] += lam[j];
        }
    }
    std::vector<unsigned> sets;  // subsets precede supersets
    for (unsigned A = 0; A < nS; ++A)
        if (indep[A]) sets.push_back(A);

    MatchFcfmResult res;
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> L(R, 0.0), pblock(R, 0.0), piSet(nS, 0.0);
    double Z = 0.0;
    std::vector<double> Gs, F;
    std::vector<std::vector<double>> Gk, Fk;
    const int K = infK ? -1 : static_cast<int>(Kcap);

    if (infK) {
        std::vector<double> den(nS, 0.0);
        for (unsigned A = 0; A < nS; ++A) den[A] = muA[A] - lamA[A];
        for (unsigned A = 1; A < nS; ++A) {
            if (indep[A] && den[A] <= 0) {
                res.stable = false;
                res.Q.assign(R, inf);
                res.W.assign(R, inf);
                res.X.assign(R, nan);
                res.omega.assign(R, nan);
                res.pblock.assign(R, 0.0);
                res.pmatch.assign(R, std::vector<double>(R, nan));
                res.rmatch.assign(R, std::vector<double>(R, nan));
                res.P0 = 0.0;
                res.Z = inf;
                res.piSet.assign(nS, nan);
                return res;
            }
        }
        Gs.assign(nS, 0.0);
        std::vector<std::vector<double>> H(nS, std::vector<double>(R, 0.0));
        Gs[0] = 1.0;
        for (std::size_t s = 1; s < sets.size(); ++s) {
            const unsigned A = sets[s];
            double g = 0.0;
            std::vector<double> h(R, 0.0);
            for (std::size_t c = 0; c < R; ++c) {
                if (!((A >> c) & 1u)) continue;
                const unsigned Ac = A ^ (1u << c);
                g += lam[c] * Gs[Ac];
                for (std::size_t i = 0; i < R; ++i) h[i] += lam[c] * H[Ac][i];
            }
            Gs[A] = g / den[A];
            for (std::size_t i = 0; i < R; ++i)
                if ((A >> i) & 1u) h[i] += lam[i] * (Gs[A] + Gs[A ^ (1u << i)]);
            for (std::size_t i = 0; i < R; ++i) H[A][i] = h[i] / den[A];
        }
        F.assign(nS, 0.0);
        for (std::size_t s = sets.size(); s-- > 0;) {
            const unsigned B = sets[s];
            double f = 1.0;
            for (std::size_t c = 0; c < R; ++c) {
                if ((B >> c) & 1u) continue;
                const unsigned Bc = B | (1u << c);
                if (indep[Bc]) f += lam[c] / muA[Bc] * F[Bc];
            }
            if (B > 0) f /= (1.0 - lamA[B] / muA[B]);
            F[B] = f;
        }
        for (unsigned A = 0; A < nS; ++A) Z += Gs[A];
        for (unsigned A = 0; A < nS; ++A) {
            for (std::size_t i = 0; i < R; ++i) L[i] += H[A][i];
            piSet[A] = Gs[A] / Z;
        }
        for (std::size_t i = 0; i < R; ++i) L[i] /= Z;
    } else {
        const std::size_t K1 = static_cast<std::size_t>(K) + 1;
        Gk.assign(nS, std::vector<double>(K1, 0.0));
        std::vector<std::vector<std::vector<double>>> Hm(
            nS, std::vector<std::vector<double>>(K1, std::vector<double>(R, 0.0)));
        Gk[0][0] = 1.0;
        for (int m = 1; m <= K; ++m) {
            for (std::size_t s = 1; s < sets.size(); ++s) {
                const unsigned A = sets[s];
                if (muA[A] <= 0) continue;
                double g = lamA[A] * Gk[A][m - 1];
                std::vector<double> h(R, 0.0);
                for (std::size_t i = 0; i < R; ++i) h[i] = lamA[A] * Hm[A][m - 1][i];
                for (std::size_t c = 0; c < R; ++c) {
                    if (!((A >> c) & 1u)) continue;
                    const unsigned Ac = A ^ (1u << c);
                    g += lam[c] * Gk[Ac][m - 1];
                    for (std::size_t i = 0; i < R; ++i) h[i] += lam[c] * Hm[Ac][m - 1][i];
                    h[c] += lam[c] * (Gk[A][m - 1] + Gk[Ac][m - 1]);
                }
                Gk[A][m] = g / muA[A];
                for (std::size_t i = 0; i < R; ++i) Hm[A][m][i] = h[i] / muA[A];
            }
        }
        for (std::size_t s = 1; s < sets.size(); ++s) {
            const unsigned A = sets[s];
            if (muA[A] <= 0 && K >= detail::match_popcount(A))
                throw InputError(arg,
                                 "A class with no compatible neighbour is never matched; remove it or give it a neighbour.");
        }
        for (unsigned A = 0; A < nS; ++A)
            for (int m = 0; m <= K; ++m) {
                Z += Gk[A][m];
                piSet[A] += Gk[A][m];
                for (std::size_t i = 0; i < R; ++i) L[i] += Hm[A][m][i];
            }
        for (unsigned A = 0; A < nS; ++A) piSet[A] /= Z;
        for (std::size_t i = 0; i < R; ++i) L[i] /= Z;
        Fk.assign(nS, std::vector<double>(K1, 0.0));
        for (unsigned B = 0; B < nS; ++B) Fk[B][0] = 1.0;
        for (int k = 1; k <= K; ++k) {
            for (std::size_t s = sets.size(); s-- > 0;) {
                const unsigned B = sets[s];
                double f = 1.0;
                if (B > 0) f += lamA[B] / muA[B] * Fk[B][k - 1];
                for (std::size_t c = 0; c < R; ++c) {
                    if ((B >> c) & 1u) continue;
                    const unsigned Bc = B | (1u << c);
                    if (indep[Bc]) f += lam[c] / muA[Bc] * Fk[Bc][k - 1];
                }
                Fk[B][k] = f;
            }
        }
        for (std::size_t i = 0; i < R; ++i) {
            for (unsigned A : sets)
                if ((A & nbmask[i]) == 0) pblock[i] += Gk[A][K];
            pblock[i] /= Z;
        }
    }

    std::vector<double> omega(R, 0.0);
    std::vector<std::vector<double>> pmatch(R, std::vector<double>(R, 0.0));
    for (std::size_t i = 0; i < R; ++i) {
        for (unsigned A : sets) {
            if ((A & nbmask[i]) != 0) continue;
            if (infK) {
                omega[i] += Gs[A];
            } else {
                for (int m = 0; m <= K; ++m) omega[i] += Gk[A][m];
            }
            for (std::size_t j = 0; j < R; ++j) {
                if (!G[i][j]) continue;
                const unsigned Aj = A | (1u << j);
                if (!indep[Aj]) continue;
                if (infK) {
                    pmatch[i][j] += Gs[A] * lam[j] / muA[Aj] * F[Aj];
                } else {
                    for (int m = 0; m < K; ++m)
                        pmatch[i][j] += Gk[A][m] * lam[j] / muA[Aj] * Fk[Aj][K - m - 1];
                }
            }
        }
    }
    for (std::size_t i = 0; i < R; ++i) {
        omega[i] /= Z;
        for (std::size_t j = 0; j < R; ++j) pmatch[i][j] /= Z;
    }
    res.rmatch.assign(R, std::vector<double>(R, 0.0));
    res.X.assign(R, 0.0);
    for (std::size_t i = 0; i < R; ++i)
        for (std::size_t j = 0; j < R; ++j) {
            const double fij = lam[i] * pmatch[i][j];
            const double fji = lam[j] * pmatch[j][i];
            res.rmatch[i][j] = fij + fji;
            res.X[i] += fij + fji;
        }
    res.Q = L;
    res.W.assign(R, 0.0);
    for (std::size_t i = 0; i < R; ++i) {
        const double acc = lam[i] * (1.0 - pblock[i]);
        res.W[i] = acc > 0 ? L[i] / acc : 0.0;
    }
    res.omega = omega;
    res.pblock = pblock;
    res.pmatch = pmatch;
    res.P0 = 1.0 / Z;
    res.Z = Z;
    res.piSet = piSet;
    return res;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MATCH_FCFM_H
