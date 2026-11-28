/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_MC_CTMC_HITTING_DIST_H
#define LINE_API_MC_CTMC_HITTING_DIST_H

/**
 * @file
 * @ingroup api_mc
 * Distribution of the hitting time of a rarely visited set by regenerative
 * simulation of a continuous-time Markov chain, with the five estimators of
 * Glynn, Nakayama and Tuffin (WSC 2020): exponential, convolution, corrected
 * convolution, gamma and bootstrap.
 *
 * Port of matlab/src/api/mc/ctmc_hitting_dist.m, cross-checked against
 * python/line_solver/api/mc/hitting_dist.py.
 *
 * METHOD. The chain starts in the regeneration state x0, and a cycle ends at
 * its first return to x0. With T the hitting time of the target set A and tau
 * the cycle length, T = S + V, where S is the geometric sum of the M cycles
 * completed before the first one that reaches A and V is the time to reach A
 * inside that cycle. Every estimator needs p = P(T < tau), which is small, and
 * some cycle statistics under the original law. They come from measure-specific
 * importance sampling (Goyal et al. 1992): nCS = floor(gamma*n + 0.5) cycles of
 * crude simulation estimate the cycle statistics, and the other nIS = n - nCS
 * cycles, run under the change of measure, estimate p and the law H of V.
 *
 *   "exp"    F(t) = 1 - exp(-t/mu), mu = E[T ^ tau]/p                 (eq. 6)
 *   "conv"   exponential law of S, mean eta, convolved with H         (eq. 10)
 *   "corr"   Blanchet-Glynn corrected exponential law of S with H     (Est. 3)
 *   "gamma"  gamma law with the first two moments of T, E[T^2] from
 *            Proposition 1                                            (Est. 4)
 *   "boot"   semi-parametric bootstrap of S + V                       (Est. 5)
 *
 * The convolutions are evaluated as E[I(V <= t) G(t - V)]. The printed form of
 * Estimator 3 writes G((t - V)^+) without the indicator, which is the same thing
 * only for a law of S with no mass at 0; the corrected law has some. The change
 * of measure acts on the embedded jump chain only: holding times are drawn from
 * the original total rate, so the likelihood ratio of a path is the product of
 * P(x,y)/P'(x,y) over its jumps. A field is NaN when its estimator is undefined
 * on the sample: corr needs a crude cycle that returned before reaching A,
 * gamma a positive variance estimate.
 *
 * TWO FORMS. In function form a state is a vector of doubles, the transition
 * function returns its successors and their rates (successors equal to the
 * state and zero rates are dropped, keeping the order of the rest), the target
 * is a predicate and the change of measure is HittingDistOptions::istrans. In
 * generator form a state is a 0-BASED row index of a dense generator Q, its
 * successors are the columns with a positive off-diagonal rate in ASCENDING
 * column order, the target is a list of 0-based row indices or a mask over the
 * rows, and the change of measure is the importance generator
 * HittingDistOptions::isgen of the same size.
 *
 * RANDOM NUMBERS. All draws come from one MRG32k3a stream (line::rng::Mrg32k3a,
 * L'Ecuyer's double-precision form, SSJ's nextValue), seeded from options.seed
 * by the affine map of sim_prio_tailquantile and consumed in a fixed order:
 * crude cycles, then importance cycles, then the bootstrap; in a cycle each jump
 * takes the holding time first and the successor second. MATLAB, Python and the
 * JAR consume the same stream in the same order, so a seed gives the same
 * estimates everywhere up to last-ulp differences of log() and exp().
 *
 * Reference: P. W. Glynn, M. K. Nakayama, B. Tuffin, "Comparing regenerative-
 * simulation-based estimators of the distribution of the hitting time to a
 * rarely visited set", Proc. Winter Simulation Conference 2020, 421-432.
 */

#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include <boost/math/special_functions/gamma.hpp>

#include "line/api/sim/sim_dist.h"
#include "line/util/error.h"
#include "line/util/matrix.h"
#include "line/util/rng_ssj.h"

namespace line {
namespace mc {

/** Successor states of a state and their rates (function form). */
struct HittingDistSuccessors {
    std::vector<std::vector<double>> states;
    std::vector<double> rates;
};

/** Transition function of the function form. */
using HittingDistTransition = std::function<HittingDistSuccessors(const std::vector<double>&)>;

/** Target-set predicate of the function form. */
using HittingDistTarget = std::function<bool(const std::vector<double>&)>;

/**
 * Change of measure of the function form: given the state x, the successors Y
 * and their rates as the transition function gave them (after dropping zero
 * rates and self-loops), the importance rate of each successor.
 */
using HittingDistImportance = std::function<std::vector<double>(
    const std::vector<double>&, const std::vector<std::vector<double>>&, const std::vector<double>&)>;

/** Options, with the MATLAB defaults. */
struct HittingDistOptions {
    std::string method = "conv";   ///< "exp", "conv", "corr", "gamma" or "boot": which estimate F holds
    long long nsamples = 10000;    ///< total number of cycles n (>= 4)
    double gamma = 0.5;            ///< fraction of the n cycles run by crude simulation, in (0,1)
    long long nboot = -1;          ///< bootstrap replications n'; -1 means nsamples
    double maxbootdraws = 1e8;     ///< cap on the expected bootstrap cycle draws n'(1-p)/p
    double maxsteps = 1e7;         ///< jumps allowed in one cycle
    std::vector<double> q;         ///< quantile levels for quantile and cte (may be empty)
    double conflevel = 0.95;       ///< level of the intervals
    long long seed = 23000;        ///< in [0, 2^31)
    HittingDistImportance istrans; ///< function form: importance rates (empty = none)
    Matrix<double> isgen;          ///< generator form: importance generator (empty = none)
};

/** Estimates and diagnostics; every vector over t has one entry per time. */
struct HittingDistResult {
    std::vector<double> F;         ///< the estimate of P(T <= t) selected by options.method
    std::string method;
    double mu = 0;                 ///< E[T] estimate, zeta/p
    std::array<double, 2> muci{{0, 0}};  ///< delta-method interval for mu
    double p = 0;                  ///< P(T < tau) estimate
    double zeta = 0;               ///< E[T ^ tau] estimate
    double eta = 0;                ///< E[S] estimate
    double theta = std::numeric_limits<double>::quiet_NaN();  ///< corrected law (NaN if undefined)
    double r = std::numeric_limits<double>::quiet_NaN();      ///< corrected law (NaN if undefined)
    double shape = std::numeric_limits<double>::quiet_NaN();  ///< gamma law (NaN if undefined)
    double rate = std::numeric_limits<double>::quiet_NaN();   ///< gamma law (NaN if undefined)
    long long nCS = 0, nIS = 0;    ///< crude and importance-sampled cycles
    long long hitsCS = 0, hitsIS = 0;  ///< cycles of each kind that reached the target
    std::vector<double> Fexp, Fconv, Fcorr, Fgamma;
    std::vector<double> Fboot;     ///< empty unless method is "boot"
    std::vector<double> q;         ///< the quantile levels (empty when options.q is)
    std::vector<double> quantile;  ///< -log(1-q) mu, eq. (7)
    std::vector<std::array<double, 2>> quantileci;
    std::vector<double> cte;       ///< (1 - log(1-q)) mu, eq. (7)
    std::vector<std::array<double, 2>> cteci;
};

namespace detail_hit {

[[noreturn]] inline void input(const char* kind, const std::string& msg) {
    throw InputError(ErrorKind{kind}, std::string("ctmc_hitting_dist: ") + msg);
}

[[noreturn]] inline void numerical(const char* kind, const std::string& msg) {
    throw NumericError(ErrorKind{kind}, std::string("ctmc_hitting_dist: ") + msg);
}

inline std::string fmt_g(double v) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%g", v);
    return buf;
}

/** Six MRG32k3a seeds from one integer, the affine map of sim_prio_tailquantile. */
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

inline double vsum(const std::vector<double>& x) {
    double s = 0.0;
    for (double v : x) s += v;
    return s;
}

/** Index drawn from the weights w by the uniform u, by a left-to-right scan; -1 if none is positive. */
inline long long pick(const std::vector<double>& w, double u) {
    const double target = u * vsum(w);
    double acc = 0.0;
    long long j = -1;
    for (std::size_t k = 0; k < w.size(); ++k) {
        if (w[k] > 0) {
            acc += w[k];
            j = static_cast<long long>(k);
            if (target < acc) return j;
        }
    }
    return j;
}

/** Sample variance with the n - 1 denominator. */
inline double var(const std::vector<double>& x) {
    const double n = static_cast<double>(x.size());
    const double m = vsum(x) / n;
    double acc = 0.0;
    for (double v : x) acc += (v - m) * (v - m);
    return acc / (n - 1.0);
}

struct Checked {
    std::string method;
    long long nCS = 0, nIS = 0, nboot = 0;
};

/** The option and time checks MATLAB runs before looking at the chain, in its order. */
inline Checked check_options(const std::vector<double>& t, const HittingDistOptions& opt) {
    Checked c;
    c.method = opt.method;
    for (char& ch : c.method) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    if (c.method != "exp" && c.method != "conv" && c.method != "corr" && c.method != "gamma" &&
        c.method != "boot")
        input("Option", "options.method must be one of exp, conv, corr, gamma, boot.");
    if (opt.nsamples < 4) input("Option", "options.nsamples must be an integer >= 4.");
    if (!(opt.gamma > 0.0 && opt.gamma < 1.0)) input("Option", "options.gamma must lie in (0,1).");
    c.nCS = static_cast<long long>(std::floor(opt.gamma * static_cast<double>(opt.nsamples) + 0.5));
    c.nIS = opt.nsamples - c.nCS;
    if (c.nCS < 2 || c.nIS < 2)
        input("Option", "options.gamma leaves fewer than 2 cycles to crude or importance sampling.");
    c.nboot = opt.nboot == -1 ? opt.nsamples : opt.nboot;
    if (c.nboot < 1) input("Option", "options.nboot must be a positive integer.");
    if (!(opt.maxsteps >= 1.0)) input("Option", "options.maxsteps must be a positive number.");
    if (!(opt.maxbootdraws >= 1.0)) input("Option", "options.maxbootdraws must be a positive number.");
    if (!(opt.conflevel > 0.0 && opt.conflevel < 1.0)) input("Option", "options.conflevel must lie in (0,1).");
    if (opt.seed < 0 || opt.seed >= (1LL << 31)) input("Option", "options.seed must be an integer in [0, 2^31).");
    for (double v : opt.q)
        if (!(v > 0.0 && v < 1.0)) input("Option", "options.q must lie in (0,1).");
    bool tok = !t.empty();
    for (double v : t) tok = tok && std::isfinite(v) && v >= 0.0;
    if (!tok) input("Argument", "T must be a non-empty vector of finite nonnegative times.");
    return c;
}

/**
 * One regenerative cycle from x0: a = T ^ tau, hit = I(T < tau) and L the
 * likelihood ratio of the path (1 without a change of measure).
 *
 * Step:    void(const State& x, std::vector<State>& Y, std::vector<double>& rt)
 * IsRates: void(const State& x, const std::vector<State>& Y, const std::vector<double>& rt,
 *               std::vector<double>& ri)
 * Target:  bool(const State& x)
 */
template <class State, class Step, class IsRates, class Target>
void run_cycle(const Step& step, const IsRates& isr, bool useIS, const Target& target, const State& x0,
               double maxsteps, rng::Mrg32k3a& g, double& a, bool& hit, double& L) {
    State x = x0;
    a = 0.0;
    L = 1.0;
    hit = false;
    double nsteps = 0.0;
    std::vector<State> Y;
    std::vector<double> rt, ri;
    while (true) {
        step(x, Y, rt);
        const double q = vsum(rt);
        if (!(q > 0.0))
            input("Argument", "The chain reached an absorbing state outside the target set, so the cycle never ends.");
        double u = g.next_double();
        a = a - std::log(u) / q;
        long long j;
        if (!useIS) {
            u = g.next_double();
            j = pick(rt, u);
        } else {
            isr(x, Y, rt, ri);
            bool ok = ri.size() == rt.size();
            for (double v : ri) ok = ok && std::isfinite(v) && v >= 0.0;
            if (!ok) input("Option", "options.istrans must return one finite nonnegative rate per successor.");
            for (std::size_t k = 0; k < rt.size(); ++k)
                if (rt[k] > 0.0 && ri[k] <= 0.0)
                    input("Option", "The change of measure gives zero rate to a transition the chain can take.");
            const double qi = vsum(ri);
            u = g.next_double();
            j = pick(ri, u);
            if (j >= 0) L = L * (rt[j] / q) / (ri[j] / qi);
        }
        if (j < 0) throw InternalError("ctmc_hitting_dist: no successor could be drawn from a positive total rate.");
        x = Y[static_cast<std::size_t>(j)];
        if (target(x)) {
            hit = true;
            return;
        }
        if (x == x0) return;
        nsteps += 1.0;
        if (nsteps >= maxsteps)
            numerical("MaxIter", "A cycle took more than options.maxsteps = " + fmt_g(maxsteps) + " jumps.");
    }
}

/** The cycles and the five estimators, common to both forms. */
template <class State, class Step, class IsRates, class Target>
HittingDistResult estimate(const Step& step, const IsRates& isr, bool hasIS, const Target& target, const State& x0,
                           const std::vector<double>& t, const Checked& c, const HittingDistOptions& opt) {
    rng::Mrg32k3a g;
    seed_stream(g, opt.seed);
    const long long nCS = c.nCS, nIS = c.nIS;
    const double dCS = static_cast<double>(nCS), dIS = static_cast<double>(nIS);

    // cycles: crude first, then importance-sampled
    std::vector<double> aCS(static_cast<std::size_t>(nCS), 0.0);
    std::vector<char> hitCS(static_cast<std::size_t>(nCS), 0);
    for (long long i = 0; i < nCS; ++i) {
        double a = 0.0, L = 1.0;
        bool hit = false;
        run_cycle(step, isr, false, target, x0, opt.maxsteps, g, a, hit, L);
        aCS[static_cast<std::size_t>(i)] = a;
        hitCS[static_cast<std::size_t>(i)] = hit ? 1 : 0;
    }
    std::vector<double> aIS(static_cast<std::size_t>(nIS), 0.0), LIS(static_cast<std::size_t>(nIS), 1.0);
    std::vector<char> hitIS(static_cast<std::size_t>(nIS), 0);
    for (long long i = 0; i < nIS; ++i) {
        double a = 0.0, L = 1.0;
        bool hit = false;
        run_cycle(step, isr, hasIS, target, x0, opt.maxsteps, g, a, hit, L);
        aIS[static_cast<std::size_t>(i)] = a;
        hitIS[static_cast<std::size_t>(i)] = hit ? 1 : 0;
        LIS[static_cast<std::size_t>(i)] = L;
    }

    // moment estimators
    std::vector<double> wIS(static_cast<std::size_t>(nIS));
    for (std::size_t i = 0; i < wIS.size(); ++i) wIS[i] = LIS[i] * (hitIS[i] ? 1.0 : 0.0);  // I(T' < tau') L'
    const double p = vsum(wIS) / dIS;
    if (!(p > 0.0))
        numerical("NoSample",
                  "No importance-sampled cycle reached the target set; increase options.nsamples or supply "
                  "options.istrans.");
    const double zeta = vsum(aCS) / dCS;
    const double mu = zeta / p;
    double s1 = 0.0, s2 = 0.0, s3 = 0.0, sq = 0.0;
    for (std::size_t i = 0; i < aCS.size(); ++i) {
        const double ret = hitCS[i] ? 0.0 : 1.0;  // crude cycles with tau < T
        s1 += aCS[i] * ret;
        s2 += std::pow(aCS[i], 2) * ret;
        s3 += std::pow(aCS[i], 3) * ret;
    }
    for (double v : aCS) sq += std::pow(v, 2);
    s1 /= dCS;  // E[tau I(tau < T)]
    s2 /= dCS;
    s3 /= dCS;
    const double eta = s1 / p;

    // delta-method interval for mu (independent crude and importance samples)
    const double z = sim::sim_norminv(1.0 - (1.0 - opt.conflevel) / 2.0);
    const double varzeta = var(aCS) / dCS;
    const double varp = var(wIS) / dIS;
    const double semu = std::sqrt(varzeta / std::pow(p, 2) + std::pow(zeta, 2) * varp / std::pow(p, 4));

    // law of V: atoms aIS(j) of weight wIS(j)/sum(wIS) over the hitting importance cycles
    std::vector<double> vval, vw;
    for (std::size_t i = 0; i < aIS.size(); ++i) {
        if (hitIS[i]) {
            vval.push_back(aIS[i]);
            vw.push_back(wIS[i]);
        }
    }
    const double swv = vsum(vw);
    for (double& v : vw) v = v / swv;

    const std::size_t nt = t.size();
    HittingDistResult res;
    res.method = c.method;
    res.Fexp.resize(nt);
    for (std::size_t k = 0; k < nt; ++k) res.Fexp[k] = 1.0 - std::exp(-t[k] / mu);

    res.Fconv.assign(nt, 0.0);
    for (std::size_t k = 0; k < nt; ++k) {
        double acc = 0.0;
        for (std::size_t j = 0; j < vval.size(); ++j) {
            const double x = t[k] - vval[j];
            if (x >= 0.0) {
                const double gv = eta > 0.0 ? 1.0 - std::exp(-x / eta) : 1.0;  // eta = 0: S = 0 a.s.
                acc += vw[j] * gv;
            }
        }
        res.Fconv[k] = acc;
    }

    res.Fcorr.assign(nt, std::numeric_limits<double>::quiet_NaN());
    if (p < 1.0 && s1 > 0.0) {
        const double m1 = s1 / (1.0 - p), m2 = s2 / (1.0 - p), m3 = s3 / (1.0 - p);
        const double chi1 = 1.0 / m1;
        const double chi2 = (2.0 * std::pow(m1, 2) - m2) / (2.0 * std::pow(m1, 3));
        const double chi3 = (3.0 * std::pow(m2, 2) - 6.0 * m2 * std::pow(m1, 2) + 6.0 * std::pow(m1, 4) - m1 * m3) /
                            (6.0 * std::pow(m1, 5));
        const double del1 = (2.0 * std::pow(m1, 2) - m2) / (2.0 * std::pow(m1, 2));
        const double del2 = (12.0 * std::pow(m1, 4) - 12.0 * m2 * std::pow(m1, 2) + 15.0 * std::pow(m2, 2) -
                             8.0 * m3 * m1) /
                            (24.0 * std::pow(m1, 4));
        res.theta = chi1 * p + chi2 * std::pow(p, 2) + chi3 * std::pow(p, 3);
        res.r = del1 * p + del2 * std::pow(p, 2);
        for (std::size_t k = 0; k < nt; ++k) {
            double acc = 0.0;
            for (std::size_t j = 0; j < vval.size(); ++j) {
                const double x = t[k] - vval[j];
                if (x >= 0.0) acc += vw[j] * (1.0 - (1.0 - p) * std::exp(-res.theta * x + res.r));
            }
            res.Fcorr[k] = acc;
        }
    }

    const double ET2 = (sq / dCS + 2.0 * s1 * mu) / p;  // Proposition 1
    const double sigma2 = ET2 - std::pow(mu, 2);
    if (sigma2 > 0.0) {
        res.shape = std::pow(mu, 2) / sigma2;
        res.rate = mu / sigma2;
        res.Fgamma.resize(nt);
        for (std::size_t k = 0; k < nt; ++k) res.Fgamma[k] = boost::math::gamma_p(res.shape, res.rate * t[k]);
    } else {
        res.Fgamma.assign(nt, std::numeric_limits<double>::quiet_NaN());
    }

    if (c.method == "boot") {
        if (p >= 1.0)
            numerical("Infeasible", "The estimate of p is " + fmt_g(p) +
                                        " >= 1, so the geometric number of cycles of the bootstrap is undefined.");
        const double nb = static_cast<double>(c.nboot);
        if (nb * (1.0 - p) / p > opt.maxbootdraws)
            input("Option", "The bootstrap would draw about " + fmt_g(nb * (1.0 - p) / p) + " cycles (p = " +
                                fmt_g(p) + "); use another method or raise options.maxbootdraws.");
        std::vector<double> kval;
        for (std::size_t i = 0; i < aCS.size(); ++i)
            if (!hitCS[i]) kval.push_back(aCS[i]);
        if (kval.empty())
            numerical("NoSample",
                      "No crude cycle returned before reaching the target set, so the bootstrap has no cycle "
                      "length to resample.");
        const double nK = static_cast<double>(kval.size());
        const double lq = std::log(1.0 - p);
        std::vector<double> Tb(static_cast<std::size_t>(c.nboot), 0.0);
        for (std::size_t l = 0; l < Tb.size(); ++l) {
            double u = g.next_double();
            const double M = std::floor(std::log(u) / lq);
            double S = 0.0;
            for (double j = 0.0; j < M; j += 1.0) {
                u = g.next_double();
                S = S + kval[static_cast<std::size_t>(std::floor(u * nK))];
            }
            u = g.next_double();
            const long long jv = pick(vw, u);
            Tb[l] = S + vval[static_cast<std::size_t>(jv)];
        }
        res.Fboot.assign(nt, 0.0);
        for (std::size_t k = 0; k < nt; ++k) {
            double cnt = 0.0;
            for (double v : Tb)
                if (v <= t[k]) cnt += 1.0;
            res.Fboot[k] = cnt / nb;
        }
    }

    if (c.method == "exp") res.F = res.Fexp;
    else if (c.method == "conv") res.F = res.Fconv;
    else if (c.method == "corr") res.F = res.Fcorr;
    else if (c.method == "gamma") res.F = res.Fgamma;
    else res.F = res.Fboot;

    res.mu = mu;
    res.muci = {{mu - z * semu, mu + z * semu}};
    res.p = p;
    res.zeta = zeta;
    res.eta = eta;
    res.nCS = nCS;
    res.nIS = nIS;
    for (char h : hitCS) res.hitsCS += h ? 1 : 0;
    for (char h : hitIS) res.hitsIS += h ? 1 : 0;
    if (!opt.q.empty()) {
        res.q = opt.q;
        for (double qv : opt.q) {
            const double cq = -std::log(1.0 - qv);
            res.quantile.push_back(cq * mu);
            res.quantileci.push_back({{cq * res.muci[0], cq * res.muci[1]}});
            res.cte.push_back((1.0 + cq) * mu);
            res.cteci.push_back({{(1.0 + cq) * res.muci[0], (1.0 + cq) * res.muci[1]}});
        }
    }
    return res;
}

/** Generator form after the target has been turned into a mask by makeMask(n). */
inline HittingDistResult generator_form(const Matrix<double>& Q, int x0,
                                        const std::function<std::vector<char>(std::size_t)>& makeMask,
                                        const std::vector<double>& t, const HittingDistOptions& opt) {
    const Checked c = check_options(t, opt);
    const std::size_t n = Q.rows();
    if (Q.cols() != n || n < 2) input("Argument", "A generator TRANS must be a square matrix of order >= 2.");
    if (x0 < 0 || static_cast<std::size_t>(x0) >= n) input("Argument", "X0 must be a row index of the generator.");
    const std::vector<char> isA = makeMask(n);
    std::vector<std::vector<int>> succ(n);
    std::vector<std::vector<double>> srate(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (j == i) continue;
            const double v = Q(i, j);
            if (!(v >= 0.0) || !std::isfinite(v))
                input("Argument", "The off-diagonal rates of the generator must be finite and nonnegative.");
        }
        for (std::size_t j = 0; j < n; ++j) {  // ascending column order
            if (j != i && Q(i, j) > 0.0) {
                succ[i].push_back(static_cast<int>(j));
                srate[i].push_back(Q(i, j));
            }
        }
    }
    if (opt.istrans)
        input("Option", "With a generator TRANS, options.istrans must be a generator of the same size.");
    const bool hasIS = opt.isgen.rows() > 0 || opt.isgen.cols() > 0;
    if (hasIS && (opt.isgen.rows() != n || opt.isgen.cols() != n))
        input("Option", "With a generator TRANS, options.istrans must be a generator of the same size.");
    if (isA[static_cast<std::size_t>(x0)]) input("Argument", "The regeneration state X0 lies in the target set.");

    const Matrix<double>& Qis = opt.isgen;
    auto step = [&succ, &srate](const int& x, std::vector<int>& Y, std::vector<double>& rt) {
        Y = succ[static_cast<std::size_t>(x)];
        rt = srate[static_cast<std::size_t>(x)];
    };
    auto isr = [&Qis](const int& x, const std::vector<int>& Y, const std::vector<double>&, std::vector<double>& ri) {
        ri.resize(Y.size());
        for (std::size_t k = 0; k < Y.size(); ++k)
            ri[k] = Qis(static_cast<std::size_t>(x), static_cast<std::size_t>(Y[k]));
    };
    auto target = [&isA](const int& x) { return isA[static_cast<std::size_t>(x)] != 0; };
    return estimate<int>(step, isr, hasIS, target, x0, t, c, opt);
}

inline Matrix<double> to_matrix(const std::vector<std::vector<double>>& Q) {
    const std::size_t n = Q.size();
    std::size_t m = 0;
    for (const auto& row : Q) m = row.size() > m ? row.size() : m;
    for (const auto& row : Q)
        if (row.size() != m) input("Argument", "A generator TRANS must be a square matrix of order >= 2.");
    Matrix<double> A(n, m, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < m; ++j) A(i, j) = Q[i][j];
    return A;
}

inline std::function<std::vector<char>(std::size_t)> index_mask(const std::vector<int>& target) {
    return [target](std::size_t n) {
        if (target.empty()) input("Argument", "TARGET must be a non-empty set of row indices of the generator.");
        std::vector<char> isA(n, 0);
        for (int v : target)
            if (v < 0 || static_cast<std::size_t>(v) >= n)
                input("Argument", "TARGET must be a non-empty set of row indices of the generator.");
        for (int v : target) isA[static_cast<std::size_t>(v)] = 1;
        return isA;
    };
}

inline std::function<std::vector<char>(std::size_t)> bool_mask(const std::vector<bool>& target) {
    return [target](std::size_t n) {
        if (target.size() != n) input("Argument", "A logical TARGET must have one entry per state.");
        std::vector<char> isA(n, 0);
        for (std::size_t i = 0; i < n; ++i) isA[i] = target[i] ? 1 : 0;
        return isA;
    };
}

}  // namespace detail_hit

/**
 * Hitting-time distribution of a target set, function form.
 *
 * @param trans  successors of a state and their rates; zero rates and
 *               successors equal to the state are ignored
 * @param x0     regeneration state; must not be in the target set
 * @param target predicate, true on the target set A
 * @param t      times at which P(T <= t) is evaluated (finite, >= 0)
 * @param opt    options; the change of measure is opt.istrans
 * @return the selected estimate in F, the other estimates and diagnostics
 * @throws InputError LINE:input:Option / LINE:input:Argument on bad input,
 *         NumericError LINE:numerical:NoSample when no importance cycle (or,
 *         for "boot", no crude cycle returning first) is available,
 *         LINE:numerical:Infeasible when "boot" meets p >= 1, and
 *         LINE:numerical:MaxIter when a cycle exceeds opt.maxsteps jumps
 */
inline HittingDistResult ctmc_hitting_dist(const HittingDistTransition& trans, const std::vector<double>& x0,
                                           const HittingDistTarget& target, const std::vector<double>& t,
                                           const HittingDistOptions& opt = HittingDistOptions()) {
    using detail_hit::input;
    const detail_hit::Checked c = detail_hit::check_options(t, opt);
    if (!trans) input("Argument", "TRANS must be a function handle or a generator matrix.");
    if (!target) input("Argument", "With a function TRANS, TARGET must be a function handle.");
    if (x0.empty()) input("Argument", "X0 must be a 1-by-d state.");
    if (opt.isgen.rows() > 0 || opt.isgen.cols() > 0)
        input("Option", "With a function TRANS, options.istrans must be a function handle.");
    const bool hasIS = static_cast<bool>(opt.istrans);
    auto step = [&trans](const std::vector<double>& x, std::vector<std::vector<double>>& Y,
                         std::vector<double>& rt) {
        const HittingDistSuccessors s = trans(x);
        if (s.states.size() != s.rates.size())
            detail_hit::input("Argument", "TRANS must return one rate per successor row.");
        for (const auto& y : s.states)
            if (y.size() != x.size())
                detail_hit::input("Argument", "TRANS must return successor states of the width of the state.");
        for (double v : s.rates)
            if (!std::isfinite(v) || v < 0.0)
                detail_hit::input("Argument", "TRANS must return finite nonnegative rates.");
        Y.clear();
        rt.clear();
        for (std::size_t j = 0; j < s.rates.size(); ++j) {
            if (s.rates[j] > 0.0 && !(s.states[j] == x)) {  // self-loops removed
                Y.push_back(s.states[j]);
                rt.push_back(s.rates[j]);
            }
        }
    };
    const HittingDistImportance& istrans = opt.istrans;
    auto isr = [&istrans](const std::vector<double>& x, const std::vector<std::vector<double>>& Y,
                          const std::vector<double>& rt, std::vector<double>& ri) { ri = istrans(x, Y, rt); };
    auto tf = [&target](const std::vector<double>& x) { return static_cast<bool>(target(x)); };
    if (tf(x0)) input("Argument", "The regeneration state X0 lies in the target set.");
    return detail_hit::estimate<std::vector<double>>(step, isr, hasIS, tf, x0, t, c, opt);
}

/**
 * Hitting-time distribution of a target set, generator form.
 *
 * @param Q      dense generator (off-diagonal rates finite and >= 0; the
 *               diagonal is ignored); a state is a 0-based row index and its
 *               successors are taken in ascending column order
 * @param x0     0-based regeneration state; must not be in the target set
 * @param target non-empty list of 0-based row indices forming A
 * @param t      times at which P(T <= t) is evaluated
 * @param opt    options; the change of measure is the importance generator opt.isgen
 */
inline HittingDistResult ctmc_hitting_dist(const Matrix<double>& Q, int x0, const std::vector<int>& target,
                                           const std::vector<double>& t,
                                           const HittingDistOptions& opt = HittingDistOptions()) {
    return detail_hit::generator_form(Q, x0, detail_hit::index_mask(target), t, opt);
}

/** Generator form with the target given as a mask over the rows. */
inline HittingDistResult ctmc_hitting_dist(const Matrix<double>& Q, int x0, const std::vector<bool>& target,
                                           const std::vector<double>& t,
                                           const HittingDistOptions& opt = HittingDistOptions()) {
    return detail_hit::generator_form(Q, x0, detail_hit::bool_mask(target), t, opt);
}

/** Generator form with Q as nested rows and the target as 0-based row indices. */
inline HittingDistResult ctmc_hitting_dist(const std::vector<std::vector<double>>& Q, int x0,
                                           const std::vector<int>& target, const std::vector<double>& t,
                                           const HittingDistOptions& opt = HittingDistOptions()) {
    detail_hit::check_options(t, opt);
    return detail_hit::generator_form(detail_hit::to_matrix(Q), x0, detail_hit::index_mask(target), t, opt);
}

/** Generator form with Q as nested rows and the target as a mask over the rows. */
inline HittingDistResult ctmc_hitting_dist(const std::vector<std::vector<double>>& Q, int x0,
                                           const std::vector<bool>& target, const std::vector<double>& t,
                                           const HittingDistOptions& opt = HittingDistOptions()) {
    detail_hit::check_options(t, opt);
    return detail_hit::generator_form(detail_hit::to_matrix(Q), x0, detail_hit::bool_mask(target), t, opt);
}

}  // namespace mc
}  // namespace line

#endif  // LINE_API_MC_CTMC_HITTING_DIST_H
