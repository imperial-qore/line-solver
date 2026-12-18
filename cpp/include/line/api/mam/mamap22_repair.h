/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_MAM_MAMAP22_REPAIR_H
#define LINE_API_MAM_MAMAP22_REPAIR_H

/**
 * @file
 * @ingroup api_mam
 * The exact global repair of the MAMAP(2,2) moment-plus-sigma inverse, shared by
 * `mamap22_fit_fs.h` and `mamap22_fit_bs.h`.
 *
 * Port of `_real_roots`, `_polymul`, `_polysub`, `_bilinear_repair` and
 * `_hybrid_repair` in python/line_solver/lib/m3a/mamap22.py.
 *
 * When the closed-form inverse lands outside the unit box, the MATLAB reference
 * repairs it by solving (`mamap22_bilinear_repair.m`; YALMIP `bmibnb` until
 * 2026-11-29) the NONCONVEX program
 *
 *     min  wx (x/X - 1)^2 + ws (s/St - 1)^2
 *     s.t. q (d1 x + d0) = n2 x^2 + n1 x + n0 + c s
 *          0 <= alpha_i + beta_i x + gamma_i q <= 1   (i = 1, 2)
 *          0 <= q <= 1,  0 <= s <= 1,  xlo <= x <= xhi
 *
 * over x (the forward or backward moment), q (the free marking probability) and
 * s (the sigma entry S11), on the two sides of the map mean, and keeps the better
 * side or the trivial marking. This is solved EXACTLY here, without a branch and
 * bound: for fixed x the equality makes s affine in q, so the inner problem is a
 * convex quadratic in q over an interval, minimized by clamping the unconstrained
 * minimizer (s = St). Every interval end is a ratio P(x)/Q(x) with deg P <= 2,
 * deg Q <= 1, so the outer function of x is continuous and piecewise smooth, its
 * pieces delimited by real roots of P_i Q_j - P_j Q_i (degree <= 3). On a piece
 * where q sits at an affine bound the objective is a quartic in x with
 * stationary points at the roots of a cubic; elsewhere it is wx (x/X - 1)^2 plus a
 * constant, minimized at X. The global minimum is attained at one of finitely
 * many candidates, all of which are enumerated and evaluated.
 *
 * ARITHMETIC: double. The repair selects (x, s); the callers then evaluate the
 * closed-form inverse at that point in their own scalar type, as the other
 * one-variable repairs of these fitters do.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace line {
namespace mam {
namespace mamap22detail {

/** The bilinear program's data: (q_a, q_b) = alpha + beta x + gamma q_free, and
 *  q_free (d1 x + d0) = n2 x^2 + n1 x + n0 + c s. */
struct Mamap22RepairCoef {
    double alpha[2];
    double beta[2];
    double gamma[2];
    double d0, d1, n0, n1, n2, c;
};

/** The optimum of one side of the repair. */
struct Mamap22RepairSide {
    bool feasible = false;
    double obj = std::numeric_limits<double>::quiet_NaN();
    double x = std::numeric_limits<double>::quiet_NaN();
    double s = std::numeric_limits<double>::quiet_NaN();
};

/** What the hybrid selector chose: the trivial marking q1 = q2 = q3 = p, or the
 *  closed-form inverse evaluated at (x, s). */
struct Mamap22RepairChoice {
    bool trivial = true;
    double x = std::numeric_limits<double>::quiet_NaN();
    double s = std::numeric_limits<double>::quiet_NaN();
};

/**
 * Real roots of c[0] + c[1] x + c[2] x^2 + c[3] x^3 (degree <= 3; shorter inputs
 * are zero padded). Leading coefficients negligible against the largest one are
 * dropped; the cubic is solved by Cardano/Viete and every root polished by two
 * Newton steps. Empty for the zero (or constant) polynomial.
 */
inline std::vector<double> real_roots(const std::vector<double>& cin) {
    double c[4] = {0.0, 0.0, 0.0, 0.0};
    for (std::size_t i = 0; i < cin.size() && i < 4; ++i) c[i] = cin[i];
    double scale = 0.0;
    for (int i = 0; i < 4; ++i) scale = std::max(scale, std::fabs(c[i]));
    std::vector<double> roots;
    if (scale == 0.0) return roots;
    int d = 3;
    while (d > 0 && std::fabs(c[d]) <= 1e-14 * scale) --d;
    if (d == 0) return roots;
    if (d == 1) {
        roots.push_back(-c[0] / c[1]);
    } else if (d == 2) {
        const double a = c[2], b = c[1], k = c[0];
        double disc = b * b - 4.0 * a * k;
        if (disc < 0.0) {
            if (disc < -1e-12 * b * b) return roots;
            disc = 0.0;
        }
        const double sq = std::sqrt(disc);
        const double qq = -0.5 * (b + (b >= 0.0 ? sq : -sq));
        roots.push_back(qq / a);
        if (qq != 0.0) roots.push_back(k / qq);
    } else {
        const double a = c[2] / c[3], b = c[1] / c[3], k = c[0] / c[3];
        // depressed cubic t^3 + P t + Q with x = t - a/3
        const double P = b - a * a / 3.0;
        const double Q = 2.0 * a * a * a / 27.0 - a * b / 3.0 + k;
        const double disc = (Q / 2.0) * (Q / 2.0) + (P / 3.0) * (P / 3.0) * (P / 3.0);
        if (disc > 0.0) {
            const double sq = std::sqrt(disc);
            roots.push_back(std::cbrt(-Q / 2.0 + sq) + std::cbrt(-Q / 2.0 - sq) - a / 3.0);
        } else if (P == 0.0) {
            roots.push_back(-a / 3.0);
        } else {
            const double pi = 3.14159265358979323846;
            const double m = 2.0 * std::sqrt(-P / 3.0);
            const double arg = 3.0 * Q / (P * m);
            const double th = std::acos(std::min(1.0, std::max(-1.0, arg))) / 3.0;
            for (int j = 0; j < 3; ++j) roots.push_back(m * std::cos(th - 2.0 * pi * j / 3.0) - a / 3.0);
        }
    }
    for (std::size_t r = 0; r < roots.size(); ++r) {
        double x = roots[r];
        for (int it = 0; it < 2; ++it) {
            const double f = c[0] + x * (c[1] + x * (c[2] + x * c[3]));
            const double df = c[1] + x * (2.0 * c[2] + x * 3.0 * c[3]);
            if (df == 0.0) break;
            x -= f / df;
        }
        roots[r] = x;
    }
    return roots;
}

/** Product of two coefficient vectors (lowest degree first). */
inline std::vector<double> polymul(const std::vector<double>& a, const std::vector<double>& b) {
    std::vector<double> out(a.size() + b.size() - 1, 0.0);
    for (std::size_t i = 0; i < a.size(); ++i)
        for (std::size_t j = 0; j < b.size(); ++j) out[i + j] += a[i] * b[j];
    return out;
}

/** Difference of two coefficient vectors (lowest degree first). */
inline std::vector<double> polysub(const std::vector<double>& a, const std::vector<double>& b) {
    const std::size_t n = std::max(a.size(), b.size());
    std::vector<double> out(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        out[i] = (i < a.size() ? a[i] : 0.0) - (i < b.size() ? b[i] : 0.0);
    return out;
}

/** Inner problem of the repair at a fixed x; false when x is infeasible. */
inline bool repair_evaluate(const Mamap22RepairCoef& k, double X, double St, double wx, double ws,
                            double xlo, double xhi, double xin, double* obj, double* xout,
                            double* sout) {
    const double tiny = 1e-14, feastol_inner = 1e-10;
    if (!(xin >= xlo - feastol_inner * std::max(1.0, std::fabs(xlo)) &&
          xin <= xhi + feastol_inner * std::max(1.0, std::fabs(xhi))))
        return false;
    const double x = std::min(std::max(xin, xlo), xhi);
    const double Dx = k.d0 + k.d1 * x;
    const double Nx = k.n0 + x * (k.n1 + x * k.n2);
    double lo = 0.0, hi = 1.0;
    for (int i = 0; i < 2; ++i) {
        const double a = k.alpha[i] + k.beta[i] * x;
        if (std::fabs(k.gamma[i]) <= tiny) {
            if (a < -feastol_inner || a > 1.0 + feastol_inner) return false;
            continue;
        }
        const double u = -a / k.gamma[i], v = (1.0 - a) / k.gamma[i];
        lo = std::max(lo, std::min(u, v));
        hi = std::min(hi, std::max(u, v));
    }
    double q = 0.0, s = 0.0;
    if (std::fabs(k.c) <= tiny) {
        // s does not enter the equality: q is pinned, s is free
        if (std::fabs(Dx) <= tiny) return false;
        q = Nx / Dx;
        if (q < lo - feastol_inner || q > hi + feastol_inner) return false;
        s = std::min(std::max(St, 0.0), 1.0);
    } else if (std::fabs(Dx) <= tiny) {
        // q drops out of the equality: s is pinned, q is free in [lo, hi]
        s = -Nx / k.c;
        if (lo > hi + feastol_inner || s < -feastol_inner || s > 1.0 + feastol_inner) return false;
        s = std::min(std::max(s, 0.0), 1.0);
        q = std::min(std::max(0.5 * (lo + hi), lo), hi);  // unused: q is free here
    } else {
        const double u = Nx / Dx, v = (Nx + k.c) / Dx;  // q at s = 0 and at s = 1
        lo = std::max(lo, std::min(u, v));
        hi = std::min(hi, std::max(u, v));
        if (lo > hi + feastol_inner) return false;
        q = std::min(std::max((Nx + k.c * St) / Dx, lo), hi);
        s = (q * Dx - Nx) / k.c;
    }
    *obj = wx * (x / X - 1.0) * (x / X - 1.0) + ws * (s / St - 1.0) * (s / St - 1.0);
    *xout = x;
    *sout = s;
    return true;
}

/**
 * Global optimum of the hybrid-space repair on xlo <= x <= xhi (xhi may be
 * +infinity). See the file comment for the program and why the candidate set
 * below contains its minimizer.
 */
inline Mamap22RepairSide bilinear_repair(const Mamap22RepairCoef& k, double X, double St,
                                         double wx, double ws, double xlo, double xhi) {
    const double tiny = 1e-14;
    const std::vector<double> D = {k.d0, k.d1};
    const std::vector<double> N = {k.n0, k.n1, k.n2};

    // the rational functions of x that q is compared against: (P, Q)
    std::vector<std::vector<double>> fP, fQ;
    std::vector<double> affA, affB;  // q = a + b x for the box ends
    fP.push_back({0.0}); fQ.push_back({1.0});
    fP.push_back({1.0}); fQ.push_back({1.0});
    affA.push_back(0.0); affB.push_back(0.0);
    affA.push_back(1.0); affB.push_back(0.0);
    for (int i = 0; i < 2; ++i) {
        if (std::fabs(k.gamma[i]) > tiny) {
            for (int kk = 0; kk < 2; ++kk) {
                const double bnd = kk;
                const double a = (bnd - k.alpha[i]) / k.gamma[i], b = -k.beta[i] / k.gamma[i];
                fP.push_back({a, b}); fQ.push_back({1.0});
                affA.push_back(a); affB.push_back(b);
            }
        }
    }
    const double svals[3] = {0.0, 1.0, St};
    for (int j = 0; j < 3; ++j) {
        fP.push_back({k.n0 + k.c * svals[j], k.n1, k.n2});
        fQ.push_back(D);
    }

    std::vector<double> cand = {X, xlo};
    auto append = [&](const std::vector<double>& r) { cand.insert(cand.end(), r.begin(), r.end()); };
    if (std::isfinite(xhi)) cand.push_back(xhi);
    if (std::fabs(k.d1) > tiny) cand.push_back(-k.d0 / k.d1);
    for (int i = 0; i < 2; ++i) {
        if (std::fabs(k.beta[i]) > tiny) {
            cand.push_back(-k.alpha[i] / k.beta[i]);
            cand.push_back((1.0 - k.alpha[i]) / k.beta[i]);
        }
    }
    for (int kk = 0; kk < 2; ++kk) append(real_roots({k.n0 + k.c * kk, k.n1, k.n2}));
    for (std::size_t i = 0; i < fP.size(); ++i)
        for (std::size_t j = i + 1; j < fP.size(); ++j)
            append(real_roots(polysub(polymul(fP[i], fQ[j]), polymul(fP[j], fQ[i]))));
    if (std::fabs(k.c) <= tiny) {
        for (int i = 0; i < 2; ++i) {
            for (int kk = 0; kk < 2; ++kk) {
                // alpha + beta x + gamma N/D = k  <=>  (alpha - k + beta x) D + gamma N = 0
                std::vector<double> gN(3);
                for (int t = 0; t < 3; ++t) gN[t] = -k.gamma[i] * N[t];
                append(real_roots(polysub(polymul({k.alpha[i] - kk, k.beta[i]}, D), gN)));
            }
        }
    } else {
        const double A = ws / (St * St);
        const double Bw = wx / (X * X);
        for (std::size_t t = 0; t < affA.size(); ++t) {
            const double a = affA[t], b = affB[t];
            const double s2 = (b * k.d1 - k.n2) / k.c;
            const double s1 = (a * k.d1 + b * k.d0 - k.n1) / k.c;
            const double s0 = (a * k.d0 - k.n0) / k.c - St;
            append(real_roots({A * s1 * s0 - Bw * X, A * (s1 * s1 + 2.0 * s2 * s0) + Bw,
                               A * 3.0 * s1 * s2, A * 2.0 * s2 * s2}));
        }
    }

    Mamap22RepairSide best;
    for (std::size_t i = 0; i < cand.size(); ++i) {
        if (!std::isfinite(cand[i])) continue;
        double obj, x, s;
        if (repair_evaluate(k, X, St, wx, ws, xlo, xhi, cand[i], &obj, &x, &s) &&
            (!best.feasible || obj < best.obj)) {
            best.feasible = true;
            best.obj = obj;
            best.x = x;
            best.s = s;
        }
    }
    return best;
}

/**
 * The reference's `solve_nonlinear('hybrid')`: trivial vs left vs right. The left
 * side keeps the moment in [0, M1 - tol], the right side in [M1 + tol, +inf), and
 * the trivial marking (all p0: moment M1, sigma p0^2) wins ties. An infeasible
 * side scores +infinity, so a feasible side is never preferred over a better
 * trivial marking merely because the other side is infeasible.
 */
inline Mamap22RepairChoice hybrid_repair(const Mamap22RepairCoef& k, double X, double St,
                                         double wx, double ws, double M1, double p0) {
    const double tol = 1e-6, inf = std::numeric_limits<double>::infinity();
    const double eobj = wx * (M1 / X - 1.0) * (M1 / X - 1.0) +
                        ws * (p0 * p0 / St - 1.0) * (p0 * p0 / St - 1.0);
    const Mamap22RepairSide l = bilinear_repair(k, X, St, wx, ws, 0.0, M1 - tol);
    const Mamap22RepairSide r = bilinear_repair(k, X, St, wx, ws, M1 + tol, inf);
    const double lobj = l.feasible ? l.obj : inf;
    const double robj = r.feasible ? r.obj : inf;
    Mamap22RepairChoice out;
    if (eobj <= lobj && eobj <= robj) return out;
    out.trivial = false;
    if (lobj <= robj) {
        out.x = l.x;
        out.s = l.s;
    } else {
        out.x = r.x;
        out.s = r.s;
    }
    return out;
}

}  // namespace mamap22detail
}  // namespace mam
}  // namespace line

#endif  // LINE_API_MAM_MAMAP22_REPAIR_H
