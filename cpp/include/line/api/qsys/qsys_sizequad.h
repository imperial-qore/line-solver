/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_SIZEQUAD_H
#define LINE_API_QSYS_QSYS_SIZEQUAD_H

/**
 * @file
 * @ingroup api_qsys
 * Per-class mean response time of an M/G/1 queue under FB, PSJF or SRPT for
 * general job sizes.
 *
 * Port of matlab/src/api/qsys/private/qsys_mg1_sizequad.m; the JAR twin is
 * jline.api.qsys.QsysSizeQuad and the native Python one
 * line_solver.api.qsys.scheduling._sizequad.
 *
 * Each class size law is the two-moment fit used by qsys_mg1_srpt
 * (exponential, balanced-means H2, Tijms Erlang mixture) plus a point mass for
 * cs = 0. With that law fixed the result is exact: the inner truncated moments
 * are closed forms in the regularized incomplete gamma function, and the outer
 * integral against each class density is a composite 20-point Gauss-Legendre
 * rule on panels no wider than the smallest standard deviation of the
 * components active there.
 *
 *   FB:   E[T(x)] = lambda E[min(S,x)^2]/(2(1-rho_x)^2) + x/(1-rho_x)
 *   PSJF: E[T(x)] = x/(1-rho-(x)) + lambda E[S^2;S<=x]/(2(1-rho-(x))(1-rho+(x)))
 *   SRPT: E[T(x)] = lambda E[min(S,x)^2]/(2(1-rho-(x))(1-rho+(x))) + int_0^x dt/(1-rho-(t))
 *   SJF:  Wq(x)   = lambda E[S^2]/(2(1-rho-(x))(1-rho+(x)))   (Mode::SJF; Mode::SJFX gives x Wq(x))
 *
 * For SJF an atom of the size law is a non-preemptive priority class served
 * FCFS (Cobham); elsewhere it is Phipps' (1-rho(x))^2 form.
 *
 * The SRPT residence integral is a 20-point Gauss-Legendre rule on panels with
 * breakpoints at every atom and Erlang window edge, no wider than the smallest
 * active standard deviation (ResGrid).
 *
 * ARITHMETIC. Double precision: the callers convert at the boundary, since
 * the fitted law, not the arithmetic, bounds what the result means.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <vector>

#include <boost/math/special_functions/gamma.hpp>

namespace line {
namespace qsys {
namespace sizequad {

struct Comp {
    double w;  ///< weight (lambda-weighted when used as a load component)
    int n;     ///< Erlang order, 0 for a point mass
    double a;  ///< Erlang rate, or the atom location when n == 0
};

inline std::vector<Comp> sizefit(double mu, double cs) {
    const double c2 = cs * cs, m = 1.0 / mu;
    if (cs == 0.0) return {{1.0, 0, m}};
    if (std::abs(c2 - 1.0) < 1e-9) return {{1.0, 1, mu}};
    if (c2 > 1.0) {
        const double p = 0.5 * (1.0 + std::sqrt((c2 - 1.0) / (c2 + 1.0)));
        return {{p, 1, 2.0 * p * mu}, {1.0 - p, 1, 2.0 * (1.0 - p) * mu}};
    }
    const int k = static_cast<int>(std::ceil(1.0 / c2));
    const double p = (1.0 / (1.0 + c2)) * (k * c2 - std::sqrt(k * (1.0 + c2) - double(k) * k * c2));
    const double a = (k - p) / m;
    if (p > 0) return {{p, k - 1, a}, {1.0 - p, k, a}};
    return {{1.0, k, a}};
}

inline double gq(double n, double z) { return z <= 0.0 ? 1.0 : boost::math::gamma_q(n, z); }
inline double gp(double n, double z) { return z <= 0.0 ? 0.0 : boost::math::gamma_p(n, z); }

enum class Mode { FB, PSJF, SRPT, SJF, SJFX };

static const double kGlx[10] = {0.07652652113349734, 0.22778585114164507, 0.37370608871541955,
                                0.5108670019508271,  0.636053680726515,   0.7463319064601508,
                                0.8391169718222188,  0.912234428251326,   0.9639719272779138,
                                0.993128599185095};
static const double kGlw[10] = {0.15275338713072628, 0.14917298647260424, 0.1420961093183824,
                                0.1316886384491769,  0.1181945319615186,  0.1019301198172407,
                                0.08327674157670471, 0.06267204833410879, 0.040601429800386446,
                                0.017614007139150893};

inline std::array<double, 3> window(double n, double a) {
    const double sd = std::sqrt(n) / a, mn = n / a;
    return {std::max(0.0, mn - 15.0 * sd), mn + 15.0 * sd + 40.0 / a, sd};
}

/** rho-(t) = lambda E[S; S < t] for the lambda-weighted components. */
inline double rho_minus(const std::vector<Comp>& comps, double t) {
    double r = 0.0;
    for (const Comp& c : comps) {
        if (c.n == 0) {
            if (c.a < t) r += c.w * c.a;
        } else {
            r += c.w * c.n / c.a * gp(c.n + 1.0, c.a * t);
        }
    }
    return r;
}

/** int_u^v dt/(1-rho-(t)), 20-point Gauss-Legendre. */
inline double gl_sum(const std::vector<Comp>& comps, double u, double v) {
    const double hw = (v - u) / 2.0, ctr = (u + v) / 2.0;
    double I = 0.0;
    for (int g = 0; g < 10; ++g) {
        I += kGlw[g] * hw / (1.0 - rho_minus(comps, ctr - hw * kGlx[g]));
        I += kGlw[g] * hw / (1.0 - rho_minus(comps, ctr + hw * kGlx[g]));
    }
    return I;
}

/**
 * Panel edges P and R(P) = int_0^P dt/(1-rho-(t)) for the SRPT residence
 * integral: breakpoints at every atom and Erlang window edge, panels no wider
 * than the smallest standard deviation of the Erlang components active there
 * (one panel where none is, rho- being constant between atoms).
 */
struct ResGrid {
    std::vector<double> P, C;

    explicit ResGrid(const std::vector<Comp>& comps) {
        std::vector<double> bp{0.0};
        std::vector<std::array<double, 3>> erl;
        for (const Comp& c : comps) {
            if (c.n == 0) {
                bp.push_back(c.a);
            } else {
                const auto w = window(c.n, c.a);
                erl.push_back(w);
                bp.push_back(w[0]);
                bp.push_back(w[1]);
            }
        }
        std::sort(bp.begin(), bp.end());
        bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
        P.push_back(bp[0]);
        for (std::size_t s = 0; s + 1 < bp.size(); ++s) {
            const double u = bp[s], v = bp[s + 1];
            double sc = std::numeric_limits<double>::infinity();
            for (const auto& e : erl)
                if (e[0] < v && e[1] > u) sc = std::min(sc, e[2]);
            const int npan = std::isinf(sc) ? 1 : std::max(1, static_cast<int>(std::ceil((v - u) / sc)));
            for (int p = 1; p <= npan; ++p) P.push_back(u + (v - u) * p / npan);
        }
        C.assign(P.size(), 0.0);
        for (std::size_t i = 1; i < P.size(); ++i) C[i] = C[i - 1] + gl_sum(comps, P[i - 1], P[i]);
    }

    /** R(x): cumulative value at the start of the panel holding x plus a rule up to x. */
    double residence(const std::vector<Comp>& comps, double x) const {
        if (!(x > 0.0)) return 0.0;
        std::size_t i = 0;
        while (i + 2 < P.size() && P[i + 1] < x) ++i;
        return C[i] + gl_sum(comps, P[i], x);
    }
};

inline double response(Mode mode, const std::vector<Comp>& comps, double x, const ResGrid* grid) {
    double I0 = 0, I1 = 0, M1m = 0, M1p = 0, M2p = 0, Tl = 0;
    double W0 = 0;  // lambda E[S^2]/2, the mean residual work (SJF)
    for (const Comp& c : comps) {
        const double lw = c.w, a = c.a;
        if (c.n == 0) {
            const double t = std::min(x, a);
            I0 += lw * t;
            I1 += lw * t * t / 2.0;
            if (a < x) M1m += lw * a;
            if (a <= x) {
                M1p += lw * a;
                M2p += lw * a * a;
            }
            if (a > x) Tl += lw;
            W0 += lw * a * a / 2.0;
        } else {
            const double n = c.n, z = a * x;
            const double Q = gq(n, z), p1 = gp(n + 1, z), p2 = gp(n + 2, z);
            I0 += lw * (x * Q + n / a * p1);
            I1 += lw * (x * x / 2.0 * Q + n * (n + 1) / (2.0 * a * a) * p2);
            M1m += lw * n / a * p1;
            M1p += lw * n / a * p1;
            M2p += lw * n * (n + 1) / (a * a) * p2;
            Tl += lw * Q;
            W0 += lw * n * (n + 1) / (2.0 * a * a);
        }
    }
    if (mode == Mode::FB) return I1 / ((1.0 - I0) * (1.0 - I0)) + x / (1.0 - I0);
    if (mode == Mode::SJF) return W0 / ((1.0 - M1m) * (1.0 - M1p));
    if (mode == Mode::SJFX) return x * W0 / ((1.0 - M1m) * (1.0 - M1p));
    if (mode == Mode::SRPT)
        return (M2p + x * x * Tl) / (2.0 * (1.0 - M1m) * (1.0 - M1p)) + grid->residence(comps, x);
    return x / (1.0 - M1m) + M2p / (2.0 * (1.0 - M1m) * (1.0 - M1p));
}

inline double outer(Mode mode, const std::vector<Comp>& comps, int n, double a, const ResGrid* grid) {
    const double* glx = kGlx;
    const double* glw = kGlw;
    const auto win = window(n, a);
    const double lo = win[0], hi = win[1];
    std::vector<double> bp{lo, hi};
    std::vector<std::array<double, 3>> erl;
    for (const Comp& c : comps) {
        if (c.n == 0) {
            if (c.a > lo && c.a < hi) bp.push_back(c.a);
        } else {
            const auto w = window(c.n, c.a);
            erl.push_back(w);
            if (w[0] > lo && w[0] < hi) bp.push_back(w[0]);
            if (w[1] > lo && w[1] < hi) bp.push_back(w[1]);
        }
    }
    std::sort(bp.begin(), bp.end());
    bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
    const double lg = std::lgamma(double(n));
    double W = 0.0;
    for (std::size_t s = 0; s + 1 < bp.size(); ++s) {
        const double u = bp[s], v = bp[s + 1];
        double sc = std::numeric_limits<double>::infinity();
        for (const auto& e : erl)
            if (e[0] < v && e[1] > u) sc = std::min(sc, e[2]);
        const int npan = std::max(1, static_cast<int>(std::ceil((v - u) / sc)));
        const double h = (v - u) / npan, hw = h / 2.0;
        for (int p = 0; p < npan; ++p) {
            const double ctr = u + (p + 0.5) * h;
            for (int g = 0; g < 10; ++g) {
                for (int sgn = -1; sgn <= 1; sgn += 2) {
                    const double xs = ctr + sgn * hw * glx[g];
                    const double f = a * std::exp((n - 1) * std::log(a * xs) - a * xs - lg);
                    W += glw[g] * hw * response(mode, comps, xs, grid) * f;
                }
            }
        }
    }
    return W;
}

inline std::vector<double> solve(const std::vector<double>& lambda, const std::vector<double>& mu,
                                 const std::vector<double>& cs, Mode mode) {
    const std::size_t K = lambda.size();
    std::vector<std::vector<Comp>> fits(K);
    std::vector<Comp> comps;
    for (std::size_t i = 0; i < K; ++i) {
        fits[i] = sizefit(mu[i], cs[i]);
        for (const Comp& c : fits[i]) comps.push_back({lambda[i] * c.w, c.n, c.a});
    }
    std::unique_ptr<ResGrid> grid;
    if (mode == Mode::SRPT) grid.reset(new ResGrid(comps));
    std::vector<double> W(K, 0.0);
    for (std::size_t i = 0; i < K; ++i)
        for (const Comp& c : fits[i])
            W[i] += c.w * (c.n == 0 ? response(mode, comps, c.a, grid.get())
                                    : outer(mode, comps, c.n, c.a, grid.get()));
    return W;
}

/** fb = true for FB, false for PSJF. */
inline std::vector<double> solve(const std::vector<double>& lambda, const std::vector<double>& mu,
                                 const std::vector<double>& cs, bool fb) {
    return solve(lambda, mu, cs, fb ? Mode::FB : Mode::PSJF);
}

}  // namespace sizequad
}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_SIZEQUAD_H
