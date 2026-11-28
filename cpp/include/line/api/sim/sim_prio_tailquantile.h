/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_SIM_SIM_PRIO_TAILQUANTILE_H
#define LINE_API_SIM_SIM_PRIO_TAILQUANTILE_H

/**
 * @file
 * @ingroup api_sim
 * Tail quantile of the sojourn time in a non-preemptive priority M/M/1 queue.
 *
 * Port of matlab/src/api/sim/sim_prio_tailquantile.m, cross-checked against
 * jar/src/main/java/jline/api/sim/Sim_prio_tailquantile.java and
 * python/line_solver/api/sim/prio_tailquantile.py.
 *
 * K classes, Poisson arrivals lambda[k], exponential service mu[k], one server,
 * NON-PREEMPTIVE priority (class index 0 highest), FCFS within a class. For p
 * close to 1 the p-quantile Q_k(p) of each class's steady-state response time
 * is estimated with Algorithm 1 of Guang et al.:
 *  1. m2 plain regenerative cycles estimate E[alpha_k];
 *  2. adaptive cross-entropy learns exponential importance rates, raising the
 *     level gamma_t ((1-rho) sample quantile of the per-cycle maximum class-k
 *     response time) until it passes Q_k(p) (Remark 1) or reaches gammaMax;
 *     without gammaMax the CE cycles stay under the importance rates for their
 *     whole length while those are stable (sum lambda~/mu~ < 0.95), and the
 *     switching level of step 3 is the eq. (8) pilot quantile of the last CE batch;
 *  3. m1 cycles under a SWITCHING change of measure: importance rates until
 *     the first class-k arrival whose lower bound R' (own service + queued
 *     class <= k work + residual service) exceeds gammaMax, original rates
 *     after; each class-k job carries L at its enter-service epoch;
 *  4. Q^ = R_(n_p), n_p = min{n : sum_{i>=n} L_(i) <= (1-p)(m1/m2) sum alpha_k}
 *     (eq. 8), with the batching interval of Section 4 built on the Student-t
 *     quantile with r - 1 degrees of freedom (the printed 1.96 is the r -> inf
 *     limit and covers only 92% at r = 10).
 *
 * RANDOM NUMBERS. One MRG32k3a stream (line::rng::Mrg32k3a, L'Ecuyer's
 * double-precision form), seeded by the same affine map and consumed in the
 * same order as the other three codebases, so a seed gives the same estimate
 * everywhere up to last-ulp differences of log().
 *
 * WARNINGS BECOME FIELDS. Where MATLAB line_warning()s that the CE loop hit
 * maxIter, the result carries ceConverged = false and the message in warnings.
 *
 * Reference: J. Guang, G. Hong, X. Chen, X. Peng, L. Chen, B. Bai, G. Zhang,
 * "Tail quantile estimation for non-preemptive priority queues", Proc. Winter
 * Simulation Conference 2022, 85-96.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

#include "line/api/sim/sim_dist.h"
#include "line/util/error.h"
#include "line/util/rng_ssj.h"

namespace line {
namespace sim {

/** Options of sim_prio_tailquantile; defaults as in the MATLAB reference. */
struct PrioTailQuantileOptions {
    int cycles = 10000;          ///< m1 = m2 when neither is set
    int m1 = 0;                  ///< importance-sampled cycles, 0 = cycles
    int m2 = 0;                  ///< plain cycles, 0 = cycles
    int ceSamples = 10000;       ///< N, cycles per CE iteration
    double rho = 0.1;            ///< CE elite fraction
    int maxIter = 50;            ///< CE iteration cap
    std::vector<double> gammaMax;            ///< empty, one value, or one per target class
    std::string importance = "ce";           ///< "ce" or "none"
    std::vector<std::vector<double>> isRates;  ///< [lambda~, mu~] rows; needs gammaMax
    std::vector<int> classes;    ///< 1-based target classes, empty = all
    int batches = 10;            ///< r, batches for the interval
    double confidence = 0.95;    ///< interval level
    long long seed = 23000;      ///< in [0, 2^31)
};

/** Estimate for one target class. */
struct PrioTailQuantileResult {
    int classIndex = 0;          ///< 1-based
    double p = 0;
    double quantile = 0;
    double ciLower = 0;
    double ciUpper = 0;
    double halfWidth = 0;
    double tailProb = 0;         ///< estimated P(R > quantile)
    std::vector<double> batchQuantiles;
    std::vector<double> lambdaIS;
    std::vector<double> muIS;
    double gammaMax = 0;         ///< switching level of the importance-sampled cycles
    int ceIterations = 0;
    std::vector<double> ceLevels;
    bool ceConverged = true;
    int numSamples = 0;          ///< class-k jobs in the m1 cycles
    double meanAlpha = 0;        ///< estimate of E[alpha_k]
    int m1 = 0;
    int m2 = 0;
    std::string importance;
    std::vector<std::string> warnings;
};

namespace detail_prio_tq {

inline void seed_stream(rng::Mrg32k3a& g, long long seed) {
    const long long a[6] = {1, 65539, 69069, 1, 65539, 69069};
    const long long b[6] = {12345, 54321, 98765, 13579, 24680, 11111};
    long long s[6];
    for (int i = 0; i < 6; ++i) {
        const long long m = (i < 3) ? 4294967087LL : 4294944443LL;
        s[i] = 1 + (seed * a[i] + b[i]) % (m - 1);
    }
    g.set_seed(s);
}

/** One regenerative cycle; buffers are reused across cycles. */
struct Cycle {
    int K;
    std::vector<double> R, logL;
    std::vector<int> nArr, nA, nS;
    std::vector<double> sS;
    double T = 0;
    std::vector<double> na;
    std::vector<std::vector<double>> qa, qs;
    std::vector<std::size_t> head;

    explicit Cycle(int K_)
        : K(K_), nArr(K_), nA(K_), nS(K_), sS(K_), na(K_), qa(K_), qs(K_), head(K_) {}

    void run(const std::vector<double>& lam, const std::vector<double>& mu,
             const std::vector<double>& lamIS, const std::vector<double>& muIS,
             int k, double gsw, bool useIS, rng::Mrg32k3a& g) {
        R.clear();
        logL.clear();
        std::fill(nArr.begin(), nArr.end(), 0);
        std::fill(nA.begin(), nA.end(), 0);
        std::fill(nS.begin(), nS.end(), 0);
        std::fill(sS.begin(), sS.end(), 0.0);
        for (int l = 0; l < K; ++l) {
            qa[l].clear();
            qs[l].clear();
            head[l] = 0;
        }
        T = 0;
        bool isOn = useIS;
        double logJ = 0;
        double c = 0;
        for (int l = 0; l < K; ++l) c += lamIS[l] - lam[l];
        double logFrozen = 0;
        for (int l = 0; l < K; ++l) {
            const double rate = isOn ? lamIS[l] : lam[l];
            na[l] = -std::log(g.next_double()) / rate;
        }
        bool busy = false;
        double dep = std::numeric_limits<double>::infinity();
        int svcCls = -1;
        double svcArr = 0, svcLogL = 0, work = 0;
        int nqk = 0;
        while (true) {
            double tmin = na[0];
            int l = 0;
            for (int j = 1; j < K; ++j) {
                if (na[j] < tmin) {
                    tmin = na[j];
                    l = j;
                }
            }
            if (busy && dep <= tmin) {
                const double t = dep;
                if (svcCls == k) {
                    R.push_back(t - svcArr);
                    logL.push_back(svcLogL);
                }
                int j = -1;
                for (int jj = 0; jj < K; ++jj) {
                    if (head[jj] < qa[jj].size()) {
                        j = jj;
                        break;
                    }
                }
                if (j < 0) {
                    if (isOn) T = t;
                    return;
                }
                const double arr = qa[j][head[j]];
                double S = qs[j][head[j]];
                ++head[j];
                if (j <= k) {
                    work -= S;
                    --nqk;
                    if (nqk == 0) work = 0;
                }
                if (j > k) {
                    const double rate = isOn ? muIS[j] : mu[j];
                    S = -std::log(g.next_double()) / rate;
                    if (isOn) {
                        ++nS[j];
                        sS[j] += S;
                        logJ += std::log(mu[j] / muIS[j]) - (mu[j] - muIS[j]) * S;
                    }
                }
                dep = t + S;
                svcCls = j;
                svcArr = arr;
                if (j == k) svcLogL = isOn ? logJ + c * t : logFrozen;
            } else {
                const double t = tmin;
                ++nArr[l];
                if (isOn) {
                    ++nA[l];
                    logJ += std::log(lam[l] / lamIS[l]);
                }
                double S = 0;
                if (l <= k) {
                    const double rate = isOn ? muIS[l] : mu[l];
                    S = -std::log(g.next_double()) / rate;
                    if (isOn) {
                        ++nS[l];
                        sS[l] += S;
                        logJ += std::log(mu[l] / muIS[l]) - (mu[l] - muIS[l]) * S;
                    }
                }
                bool switched = false;
                if (l == k && isOn) {
                    const double rp = busy ? dep - t + work + S : work + S;
                    if (rp > gsw) {
                        // tau_k: freeze L; the memoryless arrival clocks restart
                        // under the original rates.
                        isOn = false;
                        switched = true;
                        T = t;
                        logFrozen = logJ + c * t;
                        for (int j = 0; j < K; ++j) na[j] = t - std::log(g.next_double()) / lam[j];
                    }
                }
                if (!switched) {
                    const double rate = isOn ? lamIS[l] : lam[l];
                    na[l] = t - std::log(g.next_double()) / rate;
                }
                if (!busy) {
                    if (l > k) {
                        const double rate = isOn ? muIS[l] : mu[l];
                        S = -std::log(g.next_double()) / rate;
                        if (isOn) {
                            ++nS[l];
                            sS[l] += S;
                            logJ += std::log(mu[l] / muIS[l]) - (mu[l] - muIS[l]) * S;
                        }
                    }
                    busy = true;
                    dep = t + S;
                    svcCls = l;
                    svcArr = t;
                    if (l == k) svcLogL = isOn ? logJ + c * t : logFrozen;
                } else {
                    qa[l].push_back(t);
                    qs[l].push_back(S);
                    if (l <= k) {
                        work += S;
                        ++nqk;
                    }
                }
            }
        }
    }
};

inline double sample_var(const std::vector<double>& x) {
    const std::size_t n = x.size();
    if (n < 2) return 0.0;
    double s = 0;
    for (double v : x) s += v;
    const double mx = s / static_cast<double>(n);
    double acc = 0;
    for (double v : x) acc += (v - mx) * (v - mx);
    return acc / static_cast<double>(n - 1);
}

/** Eq. (8) over R[from, to); returns {estimate, tail weight above it}. */
inline std::pair<double, double> quantile(const std::vector<double>& R, const std::vector<double>& L,
                                          std::size_t from, std::size_t to, double p,
                                          int m1, int m2, double sumAlpha) {
    const std::size_t n = to - from;
    std::vector<std::size_t> ord(n);
    std::iota(ord.begin(), ord.end(), from);
    std::stable_sort(ord.begin(), ord.end(), [&R](std::size_t a, std::size_t b) { return R[a] < R[b]; });
    const double thr = (1 - p) * m1 / m2 * sumAlpha;
    double suf = 0;
    std::size_t np = n + 1;
    for (std::size_t i = n; i >= 1; --i) {
        suf += L[ord[i - 1]];
        if (suf <= thr) {
            np = i;
        } else {
            break;
        }
    }
    if (np > n) np = n;
    const double q = R[ord[np - 1]];
    double tail = 0;
    for (std::size_t i = n; i >= 1; --i) {
        if (R[ord[i - 1]] > q) {
            tail += L[ord[i - 1]];
        } else {
            break;
        }
    }
    return {q, tail};
}

}  // namespace detail_prio_tq

/**
 * Tail quantile of the steady-state response time per class in a
 * non-preemptive priority M/M/1 queue, with its batching confidence interval.
 *
 * @param lambda arrival rates (index 0 = highest priority)
 * @param mu     service rates
 * @param p      quantile level in (0,1)
 * @param opt    procedure options
 * @return one result per target class
 */
inline std::vector<PrioTailQuantileResult> sim_prio_tailquantile(
        const std::vector<double>& lambda, const std::vector<double>& mu, double p,
        const PrioTailQuantileOptions& opt = PrioTailQuantileOptions()) {
    using detail_prio_tq::Cycle;
    const int K = static_cast<int>(lambda.size());
    if (K < 1 || static_cast<int>(mu.size()) != K)
        throw InputError("sim_prio_tailquantile: lambda and mu must be nonempty vectors of equal length");
    double util = 0;
    for (int l = 0; l < K; ++l) {
        if (!(lambda[l] > 0) || std::isinf(lambda[l]) || !(mu[l] > 0) || std::isinf(mu[l]))
            throw InputError("sim_prio_tailquantile: the arrival and service rates must be positive and finite");
        util += lambda[l] / mu[l];
    }
    if (util >= 1) throw InputError("sim_prio_tailquantile: the queue must be stable, utilization >= 1");
    if (!(p > 0 && p < 1)) throw InputError("sim_prio_tailquantile: p must lie in (0,1)");
    const int m1 = opt.m1 > 0 ? opt.m1 : opt.cycles;
    const int m2 = opt.m2 > 0 ? opt.m2 : opt.cycles;
    const int N = opt.ceSamples;
    const int r = opt.batches;
    if (r < 2) throw InputError("sim_prio_tailquantile: batches must be an integer >= 2");
    if (m1 < r || m2 < r)
        throw InputError("sim_prio_tailquantile: m1 and m2 must be no smaller than the number of batches");
    if (N < 1) throw InputError("sim_prio_tailquantile: ceSamples must be positive");
    if (!(opt.rho > 0 && opt.rho < 1)) throw InputError("sim_prio_tailquantile: rho must lie in (0,1)");
    if (opt.maxIter < 1) throw InputError("sim_prio_tailquantile: maxIter must be positive");
    if (!(opt.confidence > 0 && opt.confidence < 1))
        throw InputError("sim_prio_tailquantile: confidence must lie in (0,1)");
    if (opt.seed < 0 || opt.seed >= (1LL << 31))
        throw InputError("sim_prio_tailquantile: seed must be an integer in [0, 2^31)");
    std::vector<int> classes = opt.classes;
    if (classes.empty())
        for (int l = 1; l <= K; ++l) classes.push_back(l);
    for (int c : classes)
        if (c < 1 || c > K) throw InputError("sim_prio_tailquantile: classes must be indices in 1..K");
    const int nc = static_cast<int>(classes.size());
    std::string importance = opt.importance;
    std::transform(importance.begin(), importance.end(), importance.begin(), ::tolower);
    if (importance != "ce" && importance != "none")
        throw InputError("sim_prio_tailquantile: importance must be 'ce' or 'none'");
    std::vector<double> gmax;
    if (!opt.gammaMax.empty()) {
        gmax = opt.gammaMax.size() == 1 ? std::vector<double>(nc, opt.gammaMax[0]) : opt.gammaMax;
        if (static_cast<int>(gmax.size()) != nc)
            throw InputError("sim_prio_tailquantile: gammaMax must be a scalar or one value per target class");
        for (double gv : gmax)
            if (!(gv > 0)) throw InputError("sim_prio_tailquantile: gammaMax must be positive");
    }
    std::vector<std::vector<double>> isr;
    if (!opt.isRates.empty()) {
        if (!(opt.isRates.size() == 1 || static_cast<int>(opt.isRates.size()) == nc))
            throw InputError("sim_prio_tailquantile: isRates must be 1 x 2K or one row per target class");
        for (const auto& row : opt.isRates) {
            if (static_cast<int>(row.size()) != 2 * K)
                throw InputError("sim_prio_tailquantile: isRates must be 1 x 2K or one row per target class");
            for (double v : row)
                if (!(v > 0) || std::isinf(v))
                    throw InputError("sim_prio_tailquantile: isRates must be positive and finite");
        }
        if (gmax.empty())
            throw InputError("sim_prio_tailquantile: isRates needs gammaMax, the level at which the measure switches back");
        for (int i = 0; i < nc; ++i) isr.push_back(opt.isRates[opt.isRates.size() == 1 ? 0 : i]);
        importance = "given";
    }
    const double z = sim_norminv((1 + opt.confidence) / 2);                              // Remark 1 test
    const double tcrit = sim_tinv((1 + opt.confidence) / 2, static_cast<double>(r - 1));  // batching interval
    const double inf = std::numeric_limits<double>::infinity();

    rng::Mrg32k3a g;
    detail_prio_tq::seed_stream(g, opt.seed);
    Cycle cyc(K);
    std::vector<std::vector<int>> alphaAll(m2);
    for (int i = 0; i < m2; ++i) {
        cyc.run(lambda, mu, lambda, mu, 0, inf, false, g);
        alphaAll[i] = cyc.nArr;
    }

    std::vector<PrioTailQuantileResult> results;
    for (int ci = 0; ci < nc; ++ci) {
        const int kk = classes[ci];
        const int k = kk - 1;
        PrioTailQuantileResult res;
        std::vector<double> alpha(m2);
        double sumAlpha = 0;
        for (int i = 0; i < m2; ++i) {
            alpha[i] = alphaAll[i][k];
            sumAlpha += alpha[i];
        }
        const double abar = sumAlpha / m2;
        if (abar <= 0)
            throw InputError("sim_prio_tailquantile: no class-" + std::to_string(kk) +
                             " job was seen in the plain cycles; increase m2");
        std::vector<double> lamIS = lambda, muIS = mu;
        double gsw = inf;
        bool useIS = false;
        if (importance == "given") {
            lamIS.assign(isr[ci].begin(), isr[ci].begin() + K);
            muIS.assign(isr[ci].begin() + K, isr[ci].end());
            gsw = gmax[ci];
            useIS = true;
        } else if (importance == "ce") {
            useIS = true;
            double gPrev = inf;
            bool reached = false;
            const bool hasTarget = !gmax.empty();
            const double gTarget = hasTarget ? gmax[ci] : 0.0;
            std::vector<std::vector<double>> jobsR, jobsL;
            for (int it = 1; it <= opt.maxIter; ++it) {
                // CE-stage switching level: with a known target switch there; otherwise
                // keep the whole cycle under the importance rates while they are stable,
                // so the CE statistics see the full excursion, else use the last level.
                double loadIS = 0;
                for (int l = 0; l < K; ++l) loadIS += lamIS[l] / muIS[l];
                const double gswCE = hasTarget ? gTarget : (loadIS < 0.95 ? inf : gPrev);
                std::vector<double> maxR(N, 0.0), T(N);
                std::vector<std::vector<int>> nA(N), nS(N);
                std::vector<std::vector<double>> sS(N);
                jobsR.assign(N, {});
                jobsL.assign(N, {});
                for (int i = 0; i < N; ++i) {
                    cyc.run(lambda, mu, lamIS, muIS, k, gswCE, true, g);
                    jobsR[i] = cyc.R;
                    jobsL[i].resize(cyc.logL.size());
                    for (std::size_t j = 0; j < cyc.logL.size(); ++j) jobsL[i][j] = std::exp(cyc.logL[j]);
                    for (double v : cyc.R)
                        if (v > maxR[i]) maxR[i] = v;
                    T[i] = cyc.T;
                    nA[i] = cyc.nA;
                    nS[i] = cyc.nS;
                    sS[i] = cyc.sS;
                }
                std::vector<double> srt = maxR;
                std::sort(srt.begin(), srt.end());
                double gl = srt[static_cast<std::size_t>(std::ceil((1 - opt.rho) * N)) - 1];
                if (hasTarget) gl = std::min(gl, gTarget);
                std::vector<double> w(N, 0.0);
                for (int i = 0; i < N; ++i) {
                    double acc = 0;
                    for (std::size_t j = 0; j < jobsR[i].size(); ++j)
                        if (jobsR[i][j] > gl) acc += jobsL[i][j];
                    w[i] = acc;
                }
                // Closed-form CE solution, eqs. (5)-(6).
                double wT = 0;
                for (int i = 0; i < N; ++i) wT += w[i] * T[i];
                for (int l = 0; l < K; ++l) {
                    double na = 0, ns = 0, ws = 0;
                    for (int i = 0; i < N; ++i) {
                        na += w[i] * nA[i][l];
                        ns += w[i] * nS[i][l];
                        ws += w[i] * sS[i][l];
                    }
                    if (na > 0 && wT > 0) lamIS[l] = na / wT;
                    if (ns > 0 && ws > 0) muIS[l] = ns / ws;
                }
                res.ceIterations = it;
                res.ceLevels.push_back(gl);
                bool stop;
                if (hasTarget) {
                    stop = gl >= gTarget;
                } else {
                    double sw = 0;
                    for (double v : w) sw += v;
                    const double ghat = (sw / N) / abar;
                    const double se = std::sqrt(detail_prio_tq::sample_var(w) / N +
                                                ghat * ghat * detail_prio_tq::sample_var(alpha) / m2) / abar;
                    stop = ghat + z * se < 1 - p;
                }
                gPrev = gl;
                if (stop) {
                    reached = true;
                    break;
                }
            }
            if (!reached) {
                char buf[256];
                std::snprintf(buf, sizeof(buf),
                              "class %d: the CE level did not pass Q(p) in %d iterations (last level %g); "
                              "the estimate stays unbiased but may be inefficient.", kk, opt.maxIter, gPrev);
                res.ceConverged = false;
                res.warnings.push_back(buf);
            }
            gsw = gPrev;
            if (!hasTarget && reached) {
                // Pilot switching level: the eq. (8) quantile of the last CE batch.
                std::vector<double> Rp, Lp;
                for (int i = 0; i < N; ++i) {
                    Rp.insert(Rp.end(), jobsR[i].begin(), jobsR[i].end());
                    Lp.insert(Lp.end(), jobsL[i].begin(), jobsL[i].end());
                }
                if (!Rp.empty())
                    gsw = detail_prio_tq::quantile(Rp, Lp, 0, Rp.size(), p, N, m2, sumAlpha).first;
            }
        }

        std::vector<double> Rall, Lall;
        std::vector<std::size_t> cycEnd(m1 + 1, 0);
        for (int i = 0; i < m1; ++i) {
            cyc.run(lambda, mu, lamIS, muIS, k, gsw, useIS, g);
            for (std::size_t j = 0; j < cyc.R.size(); ++j) {
                Rall.push_back(cyc.R[j]);
                Lall.push_back(std::exp(cyc.logL[j]));
            }
            cycEnd[i + 1] = Rall.size();
        }
        if (Rall.empty())
            throw InputError("sim_prio_tailquantile: no class-" + std::to_string(kk) +
                             " job was seen in the importance-sampled cycles; increase m1");
        const auto qt = detail_prio_tq::quantile(Rall, Lall, 0, Rall.size(), p, m1, m2, sumAlpha);
        const double q = qt.first;
        std::vector<double> qb(r);
        for (int b = 0; b < r; ++b) {
            const int i1 = static_cast<int>(static_cast<long long>(b) * m1 / r);
            const int i2 = static_cast<int>(static_cast<long long>(b + 1) * m1 / r);
            const int j1 = static_cast<int>(static_cast<long long>(b) * m2 / r);
            const int j2 = static_cast<int>(static_cast<long long>(b + 1) * m2 / r);
            if (cycEnd[i2] <= cycEnd[i1])
                throw InputError("sim_prio_tailquantile: batch " + std::to_string(b + 1) + " holds no class-" +
                                 std::to_string(kk) + " job; increase m1 or reduce batches");
            double sa = 0;
            for (int j = j1; j < j2; ++j) sa += alpha[j];
            qb[b] = detail_prio_tq::quantile(Rall, Lall, cycEnd[i1], cycEnd[i2], p, i2 - i1, j2 - j1, sa).first;
        }
        double ss = 0;
        for (double v : qb) ss += (v - q) * (v - q);
        const double hw = tcrit * std::sqrt(ss / (r - 1)) / std::sqrt(static_cast<double>(r));

        res.classIndex = kk;
        res.p = p;
        res.quantile = q;
        res.ciLower = q - hw;
        res.ciUpper = q + hw;
        res.halfWidth = hw;
        res.tailProb = (qt.second / m1) / abar;
        res.batchQuantiles = qb;
        res.lambdaIS = lamIS;
        res.muIS = muIS;
        res.gammaMax = gsw;
        res.numSamples = static_cast<int>(Rall.size());
        res.meanAlpha = abar;
        res.m1 = m1;
        res.m2 = m2;
        res.importance = importance;
        results.push_back(res);
    }
    return results;
}

}  // namespace sim
}  // namespace line

#endif  // LINE_API_SIM_SIM_PRIO_TAILQUANTILE_H
