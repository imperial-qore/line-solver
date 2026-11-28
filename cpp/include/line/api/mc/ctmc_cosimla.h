/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_MC_CTMC_COSIMLA_H
#define LINE_API_MC_CTMC_COSIMLA_H

/**
 * @file
 * @ingroup api_mc
 * COSIMLA (COmbined SIMulation and Linear Algebra) estimate of a stationary
 * expectation of a Markov chain with a large or infinite state space, with a
 * general finite regeneration set (Glynn and Zheng, WSC 2023, extending Zheng,
 * Infanger and Glynn, WSC 2022).
 *
 * Port of matlab/src/api/mc/private/cosimla_core.m behind ctmc_cosimla.m and
 * dtmc_cosimla.m. With K a subset of the finite center A, linear algebra on A
 * gives the reward and the transitions of the chain watched on K up to its
 * first exit from A, and simulated excursions from every boundary state (the
 * states outside A one step away from A) back to K supply the rest. A CTMC is
 * analysed through its embedded jump chain with reward r/q and holding weight
 * 1/q, q the total outgoing rate.
 *
 * The simulation draws from MT19937 through genrand_res53, the stream of
 * MATLAB's RandStream('mt19937ar'): with the same seed and transition function
 * the sample paths, and so the results, coincide with MATLAB, JAR and Python.
 * The center is solved with dense LU, so it suits centers of up to a few
 * thousand states.
 */

#include <chrono>
#include <cmath>
#include <cstddef>
#include <functional>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "line/api/mc/ctmc_solve.h"
#include "line/api/mc/dtmc_solve.h"
#include "line/api/sim/sim_dist.h"
#include "line/util/error.h"
#include "line/util/lu.h"
#include "line/util/matrix.h"

namespace line {
namespace mc {

/** Successor states and their weights (probabilities for a DTMC, rates for a CTMC). */
struct CosimlaSuccessors {
    std::vector<std::vector<double>> states;
    std::vector<double> weights;
};

/** One-step transition function; it must accept any state the chain can reach. */
using CosimlaTransition = std::function<CosimlaSuccessors(const std::vector<double>&)>;

/** Reward function returning one or more rewards per state. */
using CosimlaReward = std::function<std::vector<double>(const std::vector<double>&)>;

/** Options, with the MATLAB defaults. */
struct CosimlaOptions {
    std::size_t nsamples = 1000;   ///< paths per boundary state (at least 2)
    unsigned seed = 23000u;        ///< seed of the MT19937 stream
    double maxsteps = 1e7;         ///< cap on one excursion; reaching it is an error
    double conflevel = 0.95;       ///< confidence level of the interval
};

/** Estimate, confidence interval and diagnostics. */
struct CosimlaResult {
    std::vector<double> alpha;              ///< estimate of pi*r, one entry per reward
    std::vector<std::vector<double>> ci;    ///< R rows of [lower, upper]
    std::vector<double> halfwidth;
    std::vector<double> stderr_;            ///< standard error (trailing _ avoids the stdio macro)
    double conflevel = 0.0;
    std::vector<double> piK;                ///< stationary law of the chain watched on K
    Matrix<double> PK;                      ///< estimated transition matrix on K
    std::vector<std::vector<double>> D;     ///< boundary states, in discovery order
    std::size_t nA = 0, nK = 0, nD = 0, nsamples = 0;
    std::size_t steps = 0;                  ///< simulated transitions in total
    std::vector<double> alphaTrunc;         ///< plain truncation on the same center
    double latime = 0.0, simtime = 0.0;
};

namespace detail {

inline std::string cosimla_str(const std::vector<double>& x) {
    std::ostringstream os;
    os << '[';
    for (std::size_t i = 0; i < x.size(); ++i) os << (i ? " " : "") << x[i];
    os << ']';
    return os.str();
}

inline std::vector<double> cosimla_key(const std::vector<double>& x) {
    std::vector<double> k(x);
    for (double& v : k) v += 0.0;  // folds -0 onto 0
    return k;
}

struct CosimlaStep {
    std::vector<std::vector<double>> Y;
    std::vector<double> p, w, cum, r;
    double h = 1.0;
};

inline std::vector<double> cosimla_reward(const CosimlaReward& reward, const std::vector<double>& x,
                                          const std::string& caller) {
    std::vector<double> rx = reward(x);
    bool ok = !rx.empty();
    for (double v : rx) ok = ok && std::isfinite(v);
    if (!ok)
        throw InputError(ErrorKind{"Argument"},
                         caller + ": the reward function returned an empty or non-finite value at state " +
                             cosimla_str(x) + ".");
    return rx;
}

inline CosimlaStep cosimla_step(const CosimlaTransition& trans, const std::vector<double>& x, bool isctmc,
                                const std::string& caller) {
    const CosimlaSuccessors s = trans(x);
    if (s.states.size() != s.weights.size())
        throw InputError(ErrorKind{"Argument"}, caller + ": the transition function must return one successor row of width " +
                                                    std::to_string(x.size()) + " per weight.");
    const std::vector<double> kx = cosimla_key(x);
    CosimlaStep st;
    double q = 0.0;
    for (std::size_t j = 0; j < s.weights.size(); ++j) {
        if (s.states[j].size() != x.size())
            throw InputError(ErrorKind{"Argument"}, caller + ": the transition function must return one successor row of width " +
                                                        std::to_string(x.size()) + " per weight.");
        const double w = s.weights[j];
        if (!(w >= 0.0) || !std::isfinite(w))
            throw InputError(ErrorKind{"Argument"}, caller + ": the transition function returned a negative or non-finite weight at state " +
                                                        cosimla_str(x) + ".");
        if (w > 0.0 && !(isctmc && cosimla_key(s.states[j]) == kx)) {
            st.Y.push_back(s.states[j]);
            st.w.push_back(w);
            q += w;
        }
    }
    const std::size_t m = st.w.size();
    st.p.resize(m);
    if (isctmc) {
        if (!(q > 0.0))
            throw InputError(ErrorKind{"Argument"}, caller + ": state " + cosimla_str(x) +
                                                        " is absorbing (zero total outgoing rate): the chain is not irreducible.");
        for (std::size_t j = 0; j < m; ++j) st.p[j] = st.w[j] / q;
        st.h = 1.0 / q;
    } else {
        if (std::fabs(q - 1.0) > 1e-8) {
            std::ostringstream os;
            os << caller << ": the transition probabilities out of state " << cosimla_str(x) << " sum to " << q << ", not 1.";
            throw InputError(ErrorKind{"Argument"}, os.str());
        }
        st.p = st.w;
        st.h = 1.0;
    }
    st.cum.resize(m);
    double acc = 0.0;
    for (std::size_t j = 0; j < m; ++j) {
        acc += st.p[j];
        st.cum[j] = acc;
    }
    return st;
}

inline CosimlaResult cosimla_core(const std::vector<std::vector<double>>& A, const std::vector<std::size_t>& K,
                                  const CosimlaTransition& trans, const CosimlaReward& reward,
                                  const CosimlaOptions& options, bool isctmc, const std::string& caller) {
    using clock = std::chrono::steady_clock;
    const std::size_t n = options.nsamples;
    if (n < 2)
        throw InputError(ErrorKind{"Option"}, caller + ": options.nsamples must be an integer >= 2 (it sets the variance estimate of every boundary state).");
    if (!(options.conflevel > 0.0 && options.conflevel < 1.0))
        throw InputError(ErrorKind{"Option"}, caller + ": options.conflevel must lie in (0,1).");
    if (!(options.maxsteps >= 1.0))
        throw InputError(ErrorKind{"Option"}, caller + ": options.maxsteps must be a positive number.");
    if (A.empty())
        throw InputError(ErrorKind{"Argument"}, caller + ": the center set A must be non-empty, one state per row.");
    const std::size_t nA = A.size(), dim = A[0].size();
    if (K.empty())
        throw InputError(ErrorKind{"Argument"}, caller + ": the regeneration set K must be a non-empty set of row indices of A.");
    std::vector<char> isK(nA, 0);
    for (std::size_t k : K) {
        if (k >= nA)
            throw InputError(ErrorKind{"Argument"}, caller + ": the regeneration set K must be a non-empty set of row indices of A.");
        isK[k] = 1;
    }
    std::vector<std::size_t> kList, apList;
    std::vector<std::size_t> posK(nA, 0);
    for (std::size_t i = 0; i < nA; ++i) {
        if (isK[i]) {
            posK[i] = kList.size();
            kList.push_back(i);
        } else {
            apList.push_back(i);
        }
    }
    const std::size_t nK = kList.size(), nAp = apList.size();

    std::map<std::vector<double>, std::size_t> Amap;
    for (std::size_t i = 0; i < nA; ++i) {
        if (A[i].size() != dim)
            throw InputError(ErrorKind{"Argument"}, caller + ": every state of the center set A must have the same width.");
        if (!Amap.emplace(cosimla_key(A[i]), i).second)
            throw InputError(ErrorKind{"Argument"}, caller + ": the center set A contains the state " + cosimla_str(A[i]) + " twice.");
    }

    // one-step transitions out of every state of A, boundary set D
    const auto tla = clock::now();
    std::map<std::vector<double>, std::size_t> Dmap;
    std::vector<std::vector<double>> Dlist;
    std::size_t R = 0;
    std::vector<std::vector<double>> rA(nA), rrA(nA);
    std::vector<double> hA(nA);
    struct Arc { std::size_t i, j; double p, w; };
    std::vector<Arc> aa, ad;
    for (std::size_t i = 0; i < nA; ++i) {
        const CosimlaStep st = cosimla_step(trans, A[i], isctmc, caller);
        const std::vector<double> rx = cosimla_reward(reward, A[i], caller);
        if (i == 0) R = rx.size();
        else if (rx.size() != R)
            throw InputError(ErrorKind{"Argument"}, caller + ": the reward function must return the same number of rewards in every state.");
        rA[i] = rx;
        rrA[i].resize(R);
        for (std::size_t k = 0; k < R; ++k) rrA[i][k] = rx[k] * st.h;
        hA[i] = st.h;
        for (std::size_t j = 0; j < st.Y.size(); ++j) {
            const std::vector<double> key = cosimla_key(st.Y[j]);
            auto ia = Amap.find(key);
            if (ia != Amap.end()) {
                aa.push_back({i, ia->second, st.p[j], st.w[j]});
            } else {
                auto d = Dmap.find(key);
                std::size_t di;
                if (d == Dmap.end()) {
                    di = Dlist.size();
                    Dmap.emplace(key, di);
                    Dlist.push_back(st.Y[j]);
                } else {
                    di = d->second;
                }
                ad.push_back({i, di, st.p[j], st.w[j]});
            }
        }
    }
    const std::size_t nD = Dlist.size();
    Matrix<double> PAA(nA, nA, 0.0), WAA(nA, nA, 0.0), PAD(nA, nD ? nD : 1, 0.0);
    for (const Arc& a : aa) {
        PAA(a.i, a.j) += a.p;
        WAA(a.i, a.j) += a.w;
    }
    for (const Arc& a : ad) PAD(a.i, a.j) += a.p;

    // linear algebra on the center (Section 3 of the paper)
    Matrix<double> ar(nK, R, 0.0), Atil(nK, nK, 0.0), F(nK, nD ? nD : 1, 0.0);
    std::vector<double> ae(nK, 0.0);
    for (std::size_t a = 0; a < nK; ++a) {
        const std::size_t i = kList[a];
        for (std::size_t k = 0; k < R; ++k) ar(a, k) = rrA[i][k];
        ae[a] = hA[i];
        for (std::size_t b = 0; b < nK; ++b) Atil(a, b) = PAA(i, kList[b]);
        for (std::size_t d = 0; d < nD; ++d) F(a, d) = PAD(i, d);
    }
    if (nAp > 0) {
        const std::size_t ncol = R + 1 + nK + nD;
        Matrix<double> M(nAp, nAp, 0.0);
        for (std::size_t a = 0; a < nAp; ++a) {
            M(a, a) = 1.0;
            for (std::size_t b = 0; b < nAp; ++b) M(a, b) -= PAA(apList[a], apList[b]);
        }
        const std::vector<std::size_t> piv = lu_factor(M);
        Matrix<double> X(nAp, ncol, 0.0);
        std::vector<double> col(nAp);
        for (std::size_t c = 0; c < ncol; ++c) {
            for (std::size_t a = 0; a < nAp; ++a) {
                const std::size_t i = apList[a];
                if (c < R) col[a] = rrA[i][c];
                else if (c == R) col[a] = hA[i];
                else if (c < R + 1 + nK) col[a] = PAA(i, kList[c - R - 1]);
                else col[a] = PAD(i, c - R - 1 - nK);
            }
            lu_solve(M, piv, col);
            for (std::size_t a = 0; a < nAp; ++a) X(a, c) = col[a];
        }
        for (std::size_t a = 0; a < nK; ++a) {
            const std::size_t i = kList[a];
            for (std::size_t c = 0; c < nAp; ++c) {
                const double p12 = PAA(i, apList[c]);
                if (p12 == 0.0) continue;
                for (std::size_t k = 0; k < R; ++k) ar(a, k) += p12 * X(c, k);
                ae[a] += p12 * X(c, R);
                for (std::size_t b = 0; b < nK; ++b) Atil(a, b) += p12 * X(c, R + 1 + b);
                for (std::size_t d = 0; d < nD; ++d) F(a, d) += p12 * X(c, R + 1 + nK + d);
            }
        }
    }
    const double latime = std::chrono::duration<double>(clock::now() - tla).count();

    // simulation of the excursions from D back to K
    const auto tsim = clock::now();
    std::mt19937 mt(options.seed);
    const auto res53 = [&mt]() -> double {
        const double a = static_cast<double>(mt() >> 5);
        const double b = static_cast<double>(mt() >> 6);
        return (a * 67108864.0 + b) / 9007199254740992.0;
    };
    Matrix<double> wr(nD ? nD : 1, R, 0.0), Hn(nD ? nD : 1, nK, 0.0);
    std::vector<double> we(nD, 0.0);
    std::vector<double> pathR(nD * n * R), pathE(nD * n);
    std::vector<std::size_t> pathHit(nD * n);
    std::map<std::vector<double>, CosimlaStep> cache;
    std::size_t totsteps = 0;
    for (std::size_t d = 0; d < nD; ++d) {
        for (std::size_t s = 0; s < n; ++s) {
            std::vector<double> key = cosimla_key(Dlist[d]);
            std::vector<double> Rsum(R, 0.0);
            double Esum = 0.0;
            double steps = 0.0;
            std::size_t ia = 0;
            while (true) {
                auto it = cache.find(key);
                if (it == cache.end()) {
                    CosimlaStep c = cosimla_step(trans, key, isctmc, caller);
                    const std::vector<double> rc = cosimla_reward(reward, key, caller);
                    if (rc.size() != R)
                        throw InputError(ErrorKind{"Argument"}, caller + ": the reward function must return the same number of rewards in every state.");
                    c.r.resize(R);
                    for (std::size_t k = 0; k < R; ++k) c.r[k] = rc[k] * c.h;
                    it = cache.emplace(key, std::move(c)).first;
                }
                const CosimlaStep& c = it->second;
                for (std::size_t k = 0; k < R; ++k) Rsum[k] += c.r[k];
                Esum += c.h;
                const double target = res53() * c.cum.back();
                std::size_t j = c.cum.size() - 1;
                for (std::size_t t = 0; t < c.cum.size(); ++t)
                    if (c.cum[t] > target) {
                        j = t;
                        break;
                    }
                key = cosimla_key(c.Y[j]);
                steps += 1.0;
                auto hit = Amap.find(key);
                if (hit != Amap.end() && isK[hit->second]) {
                    ia = hit->second;
                    break;
                }
                if (steps >= options.maxsteps) {
                    std::ostringstream os;
                    os << caller << ": an excursion from boundary state " << cosimla_str(Dlist[d])
                       << " did not return to the regeneration set within options.maxsteps = " << options.maxsteps
                       << " steps; the chain may not be positive recurrent, or K should be enlarged.";
                    throw NumericError(ErrorKind{"NonConvergence"}, os.str());
                }
            }
            totsteps += static_cast<std::size_t>(steps);
            for (std::size_t k = 0; k < R; ++k) pathR[(d * n + s) * R + k] = Rsum[k];
            pathE[d * n + s] = Esum;
            pathHit[d * n + s] = posK[ia];
        }
        for (std::size_t s = 0; s < n; ++s) {
            for (std::size_t k = 0; k < R; ++k) wr(d, k) += pathR[(d * n + s) * R + k];
            we[d] += pathE[d * n + s];
            Hn(d, pathHit[d * n + s]) += 1.0;
        }
        for (std::size_t k = 0; k < R; ++k) wr(d, k) /= static_cast<double>(n);
        we[d] /= static_cast<double>(n);
        for (std::size_t b = 0; b < nK; ++b) Hn(d, b) /= static_cast<double>(n);
    }
    const double simtime = std::chrono::duration<double>(clock::now() - tsim).count();

    // estimator (1)
    Matrix<double> PK(nK, nK, 0.0);
    for (std::size_t a = 0; a < nK; ++a)
        for (std::size_t b = 0; b < nK; ++b) {
            double v = Atil(a, b);
            for (std::size_t d = 0; d < nD; ++d) v += F(a, d) * Hn(d, b);
            PK(a, b) = v;
        }
    std::vector<double> piK = dtmc_solve(PK);
    double tot = 0.0;
    for (double v : piK) tot += v;
    for (double& v : piK) v /= tot;
    std::vector<double> num(R, 0.0);
    double den = 0.0;
    for (std::size_t a = 0; a < nK; ++a) {
        double e = ae[a];
        for (std::size_t d = 0; d < nD; ++d) e += F(a, d) * we[d];
        den += piK[a] * e;
        for (std::size_t k = 0; k < R; ++k) {
            double v = ar(a, k);
            for (std::size_t d = 0; d < nD; ++d) v += F(a, d) * wr(d, k);
            num[k] += piK[a] * v;
        }
    }
    std::vector<double> alpha(R);
    for (std::size_t k = 0; k < R; ++k) alpha[k] = num[k] / den;

    // delta-method confidence interval (linearization after (1))
    const double z = sim::sim_norminv((1.0 + options.conflevel) / 2.0);
    std::vector<double> se(R, 0.0);
    if (nD > 0) {
        Matrix<double> Gin(nK, nK, 0.0);
        for (std::size_t a = 0; a < nK; ++a)
            for (std::size_t b = 0; b < nK; ++b) Gin(a, b) = (a == b ? 1.0 : 0.0) - PK(a, b) + piK[b];
        const std::vector<std::size_t> gpiv = lu_factor(Gin);
        std::vector<double> f(nD, 0.0);
        for (std::size_t d = 0; d < nD; ++d)
            for (std::size_t a = 0; a < nK; ++a) f[d] += piK[a] * F(a, d);
        for (std::size_t k = 0; k < R; ++k) {
            std::vector<double> cv(nK, 0.0);
            for (std::size_t a = 0; a < nK; ++a) {
                double v = ar(a, k) - alpha[k] * ae[a];
                for (std::size_t d = 0; d < nD; ++d) v += F(a, d) * (wr(d, k) - alpha[k] * we[d]);
                cv[a] = v;
            }
            lu_solve(Gin, gpiv, cv);
            double var = 0.0;
            std::vector<double> Z(n);
            for (std::size_t d = 0; d < nD; ++d) {
                double mean = 0.0;
                for (std::size_t s = 0; s < n; ++s) {
                    Z[s] = pathR[(d * n + s) * R + k] - alpha[k] * pathE[d * n + s] + cv[pathHit[d * n + s]];
                    mean += Z[s];
                }
                mean /= static_cast<double>(n);
                double ss = 0.0;
                for (std::size_t s = 0; s < n; ++s) ss += (Z[s] - mean) * (Z[s] - mean);
                var += f[d] * f[d] * (ss / static_cast<double>(n - 1)) / static_cast<double>(n);
            }
            se[k] = std::sqrt(var) / den;
        }
    }

    // plain truncation at the same center, for comparison
    std::vector<double> piT;
    if (isctmc) {
        Matrix<double> QA(nA, nA, 0.0);
        for (std::size_t i = 0; i < nA; ++i) {
            double out = 0.0;
            for (std::size_t j = 0; j < nA; ++j) {
                QA(i, j) = WAA(i, j);
                out += WAA(i, j);
            }
            QA(i, i) -= out;
        }
        piT = ctmc_solve(QA);
    } else {
        Matrix<double> PT(nA, nA, 0.0);
        for (std::size_t i = 0; i < nA; ++i) {
            double lost = 0.0;
            for (std::size_t d = 0; d < nD; ++d) lost += PAD(i, d);
            for (std::size_t j = 0; j < nA; ++j) PT(i, j) = PAA(i, j);
            PT(i, i) += lost;
        }
        piT = dtmc_solve(PT);
    }

    CosimlaResult res;
    res.alpha = alpha;
    res.stderr_ = se;
    res.halfwidth.resize(R);
    res.ci.assign(R, std::vector<double>(2));
    for (std::size_t k = 0; k < R; ++k) {
        res.halfwidth[k] = z * se[k];
        res.ci[k][0] = alpha[k] - res.halfwidth[k];
        res.ci[k][1] = alpha[k] + res.halfwidth[k];
    }
    res.alphaTrunc.assign(R, 0.0);
    for (std::size_t i = 0; i < nA; ++i)
        for (std::size_t k = 0; k < R; ++k) res.alphaTrunc[k] += piT[i] * rA[i][k];
    res.conflevel = options.conflevel;
    res.piK = piK;
    res.PK = PK;
    res.D = Dlist;
    res.nA = nA;
    res.nK = nK;
    res.nD = nD;
    res.nsamples = n;
    res.steps = totsteps;
    res.latime = latime;
    res.simtime = simtime;
    return res;
}

}  // namespace detail

/**
 * COSIMLA estimate of a stationary expectation of a DTMC.
 *
 * @param A       center set, one state per row
 * @param K       0-based row indices of A forming the regeneration set
 * @param trans   successors of a state and their probabilities (summing to 1)
 * @param reward  one or more rewards per state
 * @param options nsamples, seed, maxsteps, conflevel
 * @return estimate, delta-method confidence interval and diagnostics; the
 *         field alphaTrunc is the estimate under plain truncation to A
 * @throws InputError (LINE:input:Argument / LINE:input:Option) on bad input,
 *         NumericError (LINE:numerical:NonConvergence) when an excursion
 *         exceeds options.maxsteps
 */
inline CosimlaResult dtmc_cosimla(const std::vector<std::vector<double>>& A, const std::vector<std::size_t>& K,
                                  const CosimlaTransition& trans, const CosimlaReward& reward,
                                  const CosimlaOptions& options = CosimlaOptions()) {
    return detail::cosimla_core(A, K, trans, reward, options, false, "dtmc_cosimla");
}

/**
 * COSIMLA estimate of a stationary expectation of a CTMC, through its
 * embedded jump chain; trans returns transition rates (a successor equal to
 * the state itself is ignored). alphaTrunc drops the arcs leaving A, as
 * SolverCTMC does under a cutoff. Otherwise as dtmc_cosimla.
 */
inline CosimlaResult ctmc_cosimla(const std::vector<std::vector<double>>& A, const std::vector<std::size_t>& K,
                                  const CosimlaTransition& trans, const CosimlaReward& reward,
                                  const CosimlaOptions& options = CosimlaOptions()) {
    return detail::cosimla_core(A, K, trans, reward, options, true, "ctmc_cosimla");
}

}  // namespace mc
}  // namespace line

#endif  // LINE_API_MC_CTMC_COSIMLA_H
