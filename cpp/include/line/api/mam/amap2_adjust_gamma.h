/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_MAM_AMAP2_ADJUST_GAMMA_H
#define LINE_API_MAM_AMAP2_ADJUST_GAMMA_H

/**
 * @file
 * @ingroup api_mam
 * Nearest AMAP(2)-feasible (M2, M3, GAMMA)
 * (matlab/lib/m3a/m3a/amap2/amap2_adjust_gamma.m).
 *
 * M1 is always feasible on its own, so only the second and third moments and
 * the autocorrelation decay rate GAMMA are adjusted. The reference offers four
 * methods, which trade fidelity between the three characteristics:
 *
 *   1  joint search over (M2, M3, GAMMA) minimizing the weighted relative
 *      deviation, subject to the theoretical AMAP(2) feasibility region;
 *   2  M2 forced feasible in closed form, then a search over (M3, GAMMA);
 *   3  (the reference default) strict priority M2 > M3 > GAMMA: apply the
 *      closed-form APH(2) adjustment of aph2_adjust to (M2, M3), then clamp
 *      GAMMA into the interval that pair admits. No optimizer at all;
 *   4  strict priority M2 > GAMMA > M3: M2 is forced feasible, then M3 is
 *      chosen inside its feasible interval to minimize a weighted objective in
 *      which GAMMA is always clamped to the interval implied by M3.
 *
 * The feasibility region and the GAMMA interval are those of Casale, Zhang
 * and Smirni's AMAP(2) characterization, transcribed from the reference's
 * compute_gamma_bounds and nonlcon_theoretical.
 *
 * ONE SEARCH IN FOUR CODEBASES. Methods 1, 2 and 4 used to run patternsearch
 * and PSwarm in MATLAB and a different optimizer in each port. They now run
 * one hand-written deterministic search, transcribed expression by expression
 * in MATLAB, the JAR, Python and here, so the four agree up to floating-point
 * rounding (fitdetail::amap2_golden1d and its callers below):
 *   - for fixed (M2, M3) the feasible GAMMA set is an interval and the
 *     objective is separable, so the optimal GAMMA is the target clamped into
 *     it; GAMMA is eliminated exactly;
 *   - method 2 and 4 then search M3 in one dimension; method 1 searches M2
 *     and, for every M2, M3 (nested);
 *   - every 1-D search evaluates 101 equispaced points (strict < keeps the
 *     earliest on ties), then runs 60 golden-section steps in the bracket of
 *     the best grid point's neighbours and keeps the golden point only if it
 *     is strictly better;
 *   - unbounded or wide intervals are cut with the objective F of a
 *     closed-form feasible incumbent: no point whose own term exceeds F can be
 *     optimal (1% margin). Incumbents: the method-3 point (method 1), the
 *     reference start FM3 (method 2), M3_lb + tol (method 4).
 * An already-feasible triple is returned unchanged (its incumbent objective
 * is zero, so the intervals collapse onto the targets). An infeasible point is
 * an ok=false value, never a sentinel number, since T may be multiprecision.
 *
 * ON THE `constraints` ARGUMENT. constraints = 2 (default) is the theoretical
 * region above. constraints = 1, for methods 1 and 2, additionally rejects a
 * point at which amap2_fitall_gamma returns no AMAP(2). The reference used to
 * call amap2_fit_decay there, which exists in no codebase, so the option was
 * unusable in MATLAB; all four codebases now apply the same filter on top of
 * the theoretical region. Methods 3 and 4 never read it.
 *
 * Gated on transcendental arithmetic: square roots in the bounds and
 * tolerance-driven optimization.
 */

#include <cstddef>
#include <vector>

#include "line/api/mam/amap2_fitall_gamma.h"
#include "line/api/mam/aph2_adjust.h"
#include "line/api/mam/map_fit_detail.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace mam {

/** Result of amap2_adjust_gamma. */
template <class T>
struct Amap2AdjustGammaResult {
    T M2a;
    T M3a;
    T GAMMAa;
    T objective;  ///< the reference's weighted relative deviation at the answer
    bool feasible;///< the returned triple satisfies the AMAP(2) conditions
};

namespace fitdetail {

/** The interval of feasible GAMMA for a given (M1, M2a, M3a); compute_gamma_bounds. */
template <class T>
void amap2_gamma_bounds(const T& M1, const T& M2a, const T& M3a, const T& tol, T& lb, T& ub) {
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T three = num_traits<T>::from_int(3);
    const T six = num_traits<T>::from_int(6);
    const T nine = num_traits<T>::from_int(9);
    const T twelve = num_traits<T>::from_int(12);
    const T eighteen = num_traits<T>::from_int(18);
    const T twentyfour = num_traits<T>::from_int(24);
    const T twentyseven = num_traits<T>::from_int(27);
    const T half = num_traits<T>::from_rational(1, 2);
    const T zero = num_traits<T>::from_int(0);

    const T N2a = M2a / (M1 * M1);
    const T N3a = M3a / (M2a * M1);

    if (N2a < two) {
        lb = -(N2a * (N3a - six) + six) / (three * N2a - six);
        const T disc = N2a * N2a - two * N2a * N3a / three;
        const T root = disc > zero ? num_sqrt(disc) : zero;
        const T inner = half * (N2a - two) + half * root;
        ub = -(two * inner * inner) / (N2a - two);
        ub = ub * (one - tol);
    } else if (N3a < nine - twelve / N2a) {
        lb = -(N2a * (N3a - six) + six) / (three * N2a - six);
        ub = one - tol;
    } else {
        const T inner = N2a * (eighteen * N2a + N3a * (N3a - eighteen) - twentyseven) +
                        twentyfour * N3a;
        const T arg = N2a * inner;
        const T x1 = arg > zero ? num_sqrt(arg) : zero;
        const T x2 = N2a * (N3a - nine);
        lb = (x2 - x1 + twelve) / (x2 + x1 + twelve);
        ub = one - tol;
    }
}

/**
 * The reference's nonlcon_theoretical: five inequalities c <= 0 expressing
 * AMAP(2) feasibility of (M2, M3, GAMMA) at a fixed M1. Rows 2 and 3 are the
 * third-moment bounds, whose form differs on either side of N2 = 2; rows 4 and
 * 5 are the GAMMA interval.
 *
 * The third-moment bounds are evaluated at n2 CLAMPED into the region,
 * max(n2, 3/2), with the n2 > 2 form used at n2 = 2 as well, so the rows are
 * defined everywhere and continuous across both junctions; row 1 still
 * carries n2 >= 3/2 itself. Do not leave rows 2 and 3 at zero outside
 * 3/2 <= n2 < 2: the third moment is then unconstrained once row 1 is met to
 * solver tolerance, and the search returns n2 = 3/2 - 1.3e-11 with n3 = 0.795
 * where the only admissible n3 is 2.
 */
template <class T>
std::vector<T> amap2_feasibility(const T& M1, const T& xM2, const T& xM3, const T& xGAMMA) {
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T three = num_traits<T>::from_int(3);
    const T six = num_traits<T>::from_int(6);
    const T nine = num_traits<T>::from_int(9);
    const T twelve = num_traits<T>::from_int(12);
    const T eighteen = num_traits<T>::from_int(18);
    const T twentyfour = num_traits<T>::from_int(24);
    const T twentyseven = num_traits<T>::from_int(27);
    const T half = num_traits<T>::from_rational(1, 2);
    const T threehalf = num_traits<T>::from_rational(3, 2);
    const T eps = num_traits<T>::from_double(1e-8);

    const T n2 = xM2 / (M1 * M1);
    const T n3 = xM3 / (M1 * xM2);

    std::vector<T> c(5, zero);
    c[0] = threehalf - n2;

    // n2 clamped into the region, so that rows 1 and 2 below are defined for
    // every argument; see the reference-defect note above
    const T n2c = n2 < threehalf ? threehalf : n2;
    if (n2c < two) {
        // the reference's p2, a2, l2, u2; all real only for n2 < 2, which is
        // why they are evaluated inside this branch alone
        const T p2 = three * (n2c - two) / (three * n2c) *
                     (-two * num_sqrt(three) / num_sqrt(T(twelve - six * n2c)) - one);
        const T inner = p2 * p2 + two * p2 * (n2c - two);
        const T a2 = (n2c - two) / (p2 * (one - n2c) + (inner > zero ? num_sqrt(inner) : zero));
        const T l2 = three * (a2 + one) / (a2 * p2 + one) -
                     six * a2 / (two + a2 * p2 * (two * a2 + two));
        const T u2 = six * (n2c - one) / n2c;
        c[1] = l2 - n3;
        c[2] = n3 - u2;
    } else {
        c[1] = threehalf * n2c - n3 + eps;
        c[2] = zero;
    }

    const T lb1 = -(n2 * (n3 - six) + six) / (three * n2 - six);
    const T disc = n2 * n2 - two * n2 * n3 / three;
    const T root1 = disc > zero ? num_sqrt(disc) : zero;
    const T innerub = half * (n2 - two) + half * root1;
    const T ub1 = -(two * innerub * innerub) / (n2 - two);
    const T tmp1 = n2 * (n3 - nine);
    const T arg2 = n2 * (n2 * (eighteen * n2 + n3 * (n3 - eighteen) - twentyseven) +
                         twentyfour * n3);
    const T tmp2 = arg2 > zero ? num_sqrt(arg2) : zero;
    const T lb2 = (tmp1 - tmp2 + twelve) / (tmp1 + tmp2 + twelve);

    if (n2 < two) {
        c[3] = lb1 - xGAMMA;
        c[4] = xGAMMA - ub1;
    } else if (n3 < nine - twelve / n2) {
        c[3] = lb1 - xGAMMA;
        c[4] = xGAMMA - one;
    } else {
        c[3] = lb2 - xGAMMA;
        c[4] = xGAMMA - one;
    }
    return c;
}

}  // namespace fitdetail

/**
 * Is (M1, M2, M3, GAMMA) AMAP(2)-feasible? The predicate behind the
 * acceptance criterion of every method here; it is the reference's own
 * nonlcon_theoretical, evaluated rather than optimized.
 */
template <class T>
bool amap2_gamma_feasible(const T& M1, const T& M2, const T& M3, const T& GAMMA, const T& slack) {
    const std::vector<T> c = fitdetail::amap2_feasibility(M1, M2, M3, GAMMA);
    for (std::size_t i = 0; i < c.size(); ++i)
        if (c[i] > slack) return false;
    return true;
}

namespace fitdetail {

/** An objective value; ok = false stands for +Inf (an infeasible point). */
template <class T>
struct Amap2Val {
    bool ok;
    T f;
};

/** a < b, with ok = false read as +Inf. */
template <class T>
inline bool amap2_lt(const Amap2Val<T>& a, const Amap2Val<T>& b) {
    return a.ok && (!b.ok || a.f < b.f);
}

/** a <= b, with ok = false read as +Inf. */
template <class T>
inline bool amap2_le(const Amap2Val<T>& a, const Amap2Val<T>& b) {
    return !b.ok || (a.ok && a.f <= b.f);
}

constexpr int AMAP2_GRID = 100;
constexpr int AMAP2_GOLDEN = 60;

template <class T>
inline T amap2_gridpt(const T& a, const T& b, int k) {
    if (k == AMAP2_GRID) return b;
    return a + ((b - a) * num_traits<T>::from_int(k)) / num_traits<T>::from_int(AMAP2_GRID);
}

template <class T>
inline T amap2_max(const T& a, const T& b) {
    return b > a ? b : a;
}

template <class T>
inline T amap2_min(const T& a, const T& b) {
    return b < a ? b : a;
}

template <class T>
inline T amap2_clamp(const T& x, const T& lo, const T& hi) {
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

/**
 * Deterministic bounded 1-D minimization shared with the MATLAB, JAR and
 * Python ports: 101-point grid scan, then 60 golden-section steps around the
 * best grid point. Ties keep the earlier point. Returns the argmin in x.
 */
template <class T, class H>
Amap2Val<T> amap2_golden1d(const H& h, const T& a, const T& b, T& x) {
    const Amap2Val<T> fa = h(a);
    if (!(b > a)) {
        x = a;
        return fa;
    }
    int kbest = 0;
    Amap2Val<T> fgrid = fa;
    for (int k = 1; k <= AMAP2_GRID; ++k) {
        const Amap2Val<T> fk = h(amap2_gridpt(a, b, k));
        if (amap2_lt(fk, fgrid)) {
            fgrid = fk;
            kbest = k;
        }
    }
    const T xgrid = amap2_gridpt(a, b, kbest);
    if (!fgrid.ok) {
        x = xgrid;
        return fgrid;
    }
    T lo = amap2_gridpt(a, b, kbest > 0 ? kbest - 1 : 0);
    T hi = amap2_gridpt(a, b, kbest < AMAP2_GRID ? kbest + 1 : AMAP2_GRID);
    const T r = (num_traits<T>::from_int(3) - num_sqrt(num_traits<T>::from_int(5))) /
                num_traits<T>::from_int(2);
    T c = lo + r * (hi - lo);
    T d = hi - r * (hi - lo);
    Amap2Val<T> fc = h(c);
    Amap2Val<T> fd = h(d);
    for (int it = 0; it < AMAP2_GOLDEN; ++it) {
        if (amap2_le(fc, fd)) {
            hi = d;
            d = c;
            fd = fc;
            c = lo + r * (hi - lo);
            fc = h(c);
        } else {
            lo = c;
            c = d;
            fc = fd;
            d = hi - r * (hi - lo);
            fd = h(d);
        }
    }
    const bool takec = amap2_le(fc, fd);
    const T xg = takec ? c : d;
    const Amap2Val<T> fg = takec ? fc : fd;
    if (amap2_lt(fg, fgrid)) {
        x = xg;
        return fg;
    }
    x = xgrid;
    return fgrid;
}

/**
 * Cut [lo, hi] (hi_finite = false for an unbounded interval) to the points
 * whose own term c*(x/target-1)^2 does not exceed the incumbent objective F,
 * with a 1% margin; without a finite incumbent an unbounded interval is cut at
 * ten times its scale. The result is always finite.
 */
template <class T>
void amap2_trim(T& lo, T& hi, bool hi_finite, const T& target, const Amap2Val<T>& F,
                const T& c) {
    const T one = num_traits<T>::from_int(1);
    if (F.ok) {
        const T s = num_traits<T>::from_double(1.01) * num_sqrt(T(F.f / c));
        lo = amap2_max(lo, T(target * (one - s)));
        hi = hi_finite ? amap2_min(hi, T(target * (one + s))) : T(target * (one + s));
    } else if (!hi_finite) {
        hi = num_traits<T>::from_int(10) * amap2_max(lo, target);
    }
}

/** Normalized third-moment interval [l2, u2] of an AMAP(2), 3/2 <= n2 < 2. */
template <class T>
void amap2_m3_bounds(const T& n2, T& l2, T& u2) {
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T three = num_traits<T>::from_int(3);
    const T six = num_traits<T>::from_int(6);
    const T twelve = num_traits<T>::from_int(12);
    const T p2 = three * (n2 - two) / (three * n2) *
                 (-two * num_sqrt(three) / num_sqrt(T(twelve - six * n2)) - one);
    const T a2 = (n2 - two) / (p2 * (one - n2) + num_sqrt(T(p2 * p2 + (two * p2 * (n2 - two)))));
    l2 = three * (a2 + one) / (a2 * p2 + one) - (six * a2) / (two + a2 * p2 * (two * a2 + two));
    u2 = six * (n2 - one) / n2;
}

/**
 * Theoretical GAMMA interval (rows 4-5 of the feasibility region) intersected
 * with [-1, 1-tol]; false when it is empty or a square-root argument is
 * negative.
 */
template <class T>
bool amap2_gamma_interval(const T& n2, const T& n3, const T& tol, T& lo, T& hi) {
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T three = num_traits<T>::from_int(3);
    const T six = num_traits<T>::from_int(6);
    const T nine = num_traits<T>::from_int(9);
    const T twelve = num_traits<T>::from_int(12);
    const T eighteen = num_traits<T>::from_int(18);
    const T twentyfour = num_traits<T>::from_int(24);
    const T twentyseven = num_traits<T>::from_int(27);
    const T half = num_traits<T>::from_rational(1, 2);
    T lb, ub;
    if (n2 < two) {
        lb = -(n2 * (n3 - six) + six) / (three * n2 - six);
        const T disc = n2 * n2 - ((two * n2) * n3) / three;
        if (disc < zero) return false;
        const T t = half * (n2 - two) + half * num_sqrt(disc);
        ub = -(two * t * t) / (n2 - two);
    } else if (n2 > two) {
        if (n3 < nine - twelve / n2) {
            lb = -(n2 * (n3 - six) + six) / (three * n2 - six);
        } else {
            const T arg = n2 * (n2 * (eighteen * n2 + n3 * (n3 - eighteen) - twentyseven) +
                                twentyfour * n3);
            if (arg < zero) return false;
            const T x1 = num_sqrt(arg);
            const T x2 = n2 * (n3 - nine);
            lb = (x2 - x1 + twelve) / (x2 + x1 + twelve);
        }
        ub = one;
    } else {
        lb = -one;
        ub = one;
    }
    lo = amap2_max(lb, T(-one));
    hi = amap2_min(ub, T(one - tol));
    return lo <= hi;
}

/**
 * GAMMA interval of methods 3 and 4 (upper end shrunk by tol), with the same
 * expressions as amap2_gamma_bounds; false when a square-root argument is
 * negative, in which case lb and ub are not set.
 */
template <class T>
bool amap2_gamma_bounds_checked(const T& M1, const T& M2a, const T& M3a, const T& tol, T& lb,
                                T& ub) {
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T three = num_traits<T>::from_int(3);
    const T six = num_traits<T>::from_int(6);
    const T nine = num_traits<T>::from_int(9);
    const T twelve = num_traits<T>::from_int(12);
    const T eighteen = num_traits<T>::from_int(18);
    const T twentyfour = num_traits<T>::from_int(24);
    const T twentyseven = num_traits<T>::from_int(27);
    const T half = num_traits<T>::from_rational(1, 2);
    const T N2a = M2a / (M1 * M1);
    const T N3a = M3a / (M2a * M1);
    if (N2a < two) {
        const T disc = N2a * N2a - ((two * N2a) * N3a) / three;
        if (disc < zero) return false;
        lb = -(N2a * (N3a - six) + six) / (three * N2a - six);
        const T t = half * (N2a - two) + half * num_sqrt(disc);
        ub = -(two * t * t) / (N2a - two);
        ub = ub * (one - tol);
    } else if (N3a < nine - twelve / N2a) {
        lb = -(N2a * (N3a - six) + six) / (three * N2a - six);
        ub = one - tol;
    } else {
        const T arg = N2a * (N2a * (eighteen * N2a + N3a * (N3a - eighteen) - twentyseven) +
                             twentyfour * N3a);
        if (arg < zero) return false;
        const T x1 = num_sqrt(arg);
        const T x2 = N2a * (N3a - nine);
        lb = (x2 - x1 + twelve) / (x2 + x1 + twelve);
        ub = one - tol;
    }
    return true;
}

/** Targets and options of a method 1 or 2 search. */
template <class T>
struct Amap2Search12 {
    T M1, M2, M3, GAMMA, w0, w1, w2, tol;
    int constraints;

    T gamma12(const T& M2x, const T& M3x) const {
        T lo = num_traits<T>::from_int(0), hi = lo;
        amap2_gamma_interval(T(M2x / (M1 * M1)), T(M3x / (M1 * M2x)), tol, lo, hi);
        return amap2_clamp(GAMMA, lo, hi);
    }

    /** Squared objective of methods 1 and 2 with GAMMA eliminated. */
    Amap2Val<T> eval(const T& M2x, const T& M3x, bool withM2) const {
        Amap2Val<T> v;
        v.ok = false;
        v.f = num_traits<T>::from_int(0);
        T lo = v.f, hi = v.f;
        if (!amap2_gamma_interval(T(M2x / (M1 * M1)), T(M3x / (M1 * M2x)), tol, lo, hi)) return v;
        const T G = amap2_clamp(GAMMA, lo, hi);
        if (constraints == 1 && amap2_fitall_gamma<T>(M1, M2x, M3x, G).empty()) return v;
        const T d3 = (M3x - M3) / M3 * w1;
        const T dg = (G - GAMMA) / GAMMA * w2;
        if (withM2) {
            const T d2 = (M2x - M2) / M2 * w0;
            v.f = (d2 * d2 + d3 * d3) + dg * dg;
        } else {
            v.f = d3 * d3 + dg * dg;
        }
        v.ok = true;
        return v;
    }
};

}  // namespace fitdetail

/**
 * Nearest AMAP(2)-feasible characteristics.
 *
 * @param M1,M2,M3,GAMMA the requested characteristics
 * @param weights        the three weights on (M2, M3, GAMMA); the reference
 *                       default is (10, 1, 10). Ignored by method 3; the M2
 *                       weight is ignored by methods 2 and 4. Method 1 needs
 *                       the M2 and M3 weights positive, method 2 the M3 one
 * @param method         1..4, see the header comment; the reference default 3
 * @param constraints    2 for the theoretical region, 1 to also require
 *                       amap2_fitall_gamma to admit the point (methods 1, 2)
 * @param tol            the strict-inequality slack, the reference's 1e-2
 */
template <class T>
Amap2AdjustGammaResult<T> amap2_adjust_gamma(const T& M1, const T& M2, const T& M3, const T& GAMMA,
                                             const std::vector<T>& weights, int method,
                                             int constraints, const T& tol) {
    static_assert(num_traits<T>::has_transcendental,
                  "amap2_adjust_gamma requires transcendental arithmetic");
    using std::sqrt;
    using fitdetail::Amap2Val;
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T three = num_traits<T>::from_int(3);
    const T six = num_traits<T>::from_int(6);
    const T half = num_traits<T>::from_rational(1, 2);
    const T threehalf = num_traits<T>::from_rational(3, 2);

    if (M1 <= zero) throw InputError("amap2_adjust_gamma: non-positive first moment");
    if (weights.size() != 3) throw InputError("amap2_adjust_gamma: three weights are required");
    if (constraints != 1 && constraints != 2) throw InputError("amap2_adjust_gamma: constraints must be 1 or 2");
    if (method < 1 || method > 4) throw InputError("amap2_adjust_gamma: method must be 1, 2, 3 or 4");

    // the objectives divide by the targets
    if (method != 3 && (M2 == zero || M3 == zero || GAMMA == zero))
        throw InputError(
            "amap2_adjust_gamma: methods 1, 2 and 4 minimize a RELATIVE deviation, which is "
            "undefined when a target is zero; use method 3");

    const auto no_feasible = []() {
        return NumericError(ErrorKind{"Infeasible"}, "amap2_adjust_gamma: no feasible point found");
    };

    Amap2AdjustGammaResult<T> r;
    fitdetail::Amap2Search12<T> P;
    P.M1 = M1;
    P.M2 = M2;
    P.M3 = M3;
    P.GAMMA = GAMMA;
    P.w0 = weights[0];
    P.w1 = weights[1];
    P.w2 = weights[2];
    P.tol = tol;
    P.constraints = constraints;

    if (method == 3) {
        // priorities M2 > M3 > GAMMA; entirely closed form
        const Aph2AdjustResult<T> ad = aph2_adjust(M1, M2, M3);
        r.M2a = ad.M2a;
        r.M3a = ad.M3a;
        T lb = zero, ub = zero;
        fitdetail::amap2_gamma_bounds(M1, r.M2a, r.M3a, tol, lb, ub);
        r.GAMMAa = GAMMA < lb ? lb : (GAMMA > ub ? ub : GAMMA);
    } else if (method == 1) {
        if (!(P.w0 > zero) || !(P.w1 > zero))
            throw InputError("amap2_adjust_gamma: method 1 requires positive weights on M2 and M3");
        // incumbent: the closed-form method 3 point
        const Aph2AdjustResult<T> ad = aph2_adjust(M1, M2, M3);
        const Amap2Val<T> F = P.eval(ad.M2a, ad.M3a, true);
        const T c2 = P.w1 * P.w1;
        const T n2top = two - num_traits<T>::from_double(1e-12);
        const T eps = num_traits<T>::from_double(1e-8);
        // best M3 at fixed M2: its value, and the argmin in x
        auto inner1 = [&](const T& M2x, T& x) -> Amap2Val<T> {
            Amap2Val<T> bad;
            bad.ok = false;
            bad.f = zero;
            const T n2 = M2x / (M1 * M1);
            if (n2 < threehalf) {
                x = M2x;
                return bad;
            }
            T lo, hi;
            bool hi_finite;
            if (n2 <= two) {
                T l2, u2;
                fitdetail::amap2_m3_bounds(fitdetail::amap2_min(n2, n2top), l2, u2);
                lo = l2 * M1 * M2x;
                hi = u2 * M1 * M2x;
                hi_finite = true;
            } else {
                lo = (threehalf * n2 + eps) * M1 * M2x;
                hi = lo;
                hi_finite = false;
            }
            fitdetail::amap2_trim(lo, hi, hi_finite, M3, F, c2);
            if (hi < lo) {
                x = lo;
                return bad;
            }
            return fitdetail::amap2_golden1d(
                [&](const T& y) { return P.eval(M2x, y, true); }, lo, hi, x);
        };
        T M2lo = threehalf * (M1 * M1);
        T M2hi = M2lo;
        fitdetail::amap2_trim(M2lo, M2hi, false, M2, F, T(P.w0 * P.w0));
        T M2a = zero;
        const Amap2Val<T> f = fitdetail::amap2_golden1d(
            [&](const T& M2x) {
                T unused = zero;
                return inner1(M2x, unused);
            },
            M2lo, M2hi, M2a);
        if (!f.ok) throw no_feasible();
        T M3a = zero;
        inner1(M2a, M3a);
        r.M2a = M2a;
        r.M3a = M3a;
        r.GAMMAa = P.gamma12(M2a, M3a);
    } else if (method == 2) {
        if (!(P.w1 > zero))
            throw InputError("amap2_adjust_gamma: method 2 requires a positive weight on M3");
        // force feasibility of the second moment
        const T M2a = fitdetail::amap2_max(T(threehalf * (M1 * M1)), M2);
        // the M3 interval comes from the ADJUSTED M2a: the unadjusted M2 can invert it
        const T n2 = M2a / (M1 * M1);
        T FM3, M3_LB, M3_UB;
        bool ub_finite;
        if (threehalf <= n2 && n2 < two) {
            T l2, u2;
            fitdetail::amap2_m3_bounds(n2, l2, u2);
            FM3 = (l2 + (u2 - l2) / two) * M1 * M2a;
            M3_LB = l2 * M1 * M2a;
            M3_UB = u2 * M1 * M2a;
            ub_finite = true;
        } else {
            FM3 = threehalf * M2a * M2a / M1 + tol;
            M3_LB = FM3;
            M3_UB = FM3;
            ub_finite = false;
        }
        const Amap2Val<T> F = P.eval(M2a, FM3, false);
        fitdetail::amap2_trim(M3_LB, M3_UB, ub_finite, M3, F, T(P.w1 * P.w1));
        T M3a = zero;
        const Amap2Val<T> f = fitdetail::amap2_golden1d(
            [&](const T& x) { return P.eval(M2a, x, false); }, M3_LB, M3_UB, M3a);
        if (!f.ok) throw no_feasible();
        r.M2a = M2a;
        r.M3a = M3a;
        r.GAMMAa = P.gamma12(M2a, M3a);
    } else {
        // method 4: priorities M2 > GAMMA > M3
        const T M1sq = M1 * M1;
        const T scv = ((M2 - M1sq) / M1sq);
        T scva;
        if (scv < half) {
            r.M2a = threehalf * M1sq;
            scva = ((r.M2a - M1sq) / M1sq);
        } else {
            r.M2a = M2;
            scva = scv;
        }
        const T M1cu = M1 * M1 * M1;
        T M3_lb, M3_ub;
        bool ub_finite;
        if (scva <= one) {
            const T d = one - scva;
            M3_lb = three * M1cu *
                    (three * scva - one + fitdetail::num_sqrt(two) * d * fitdetail::num_sqrt(d));
            M3_ub = six * M1cu * scva;
            ub_finite = true;
        } else {
            M3_lb = threehalf * M1cu * (one + scva) * (one + scva);
            M3_ub = M3_lb;
            ub_finite = false;
        }

        if (ub_finite && num_abs(T(M3_lb - M3_ub)) < tol) {
            // exponential
            r.M3a = (M3_lb + M3_ub) / two;
            r.GAMMAa = zero;
        } else {
            const T M2a = r.M2a;
            const T w1 = weights[1], w2 = weights[2];
            auto eval4 = [&](const T& M3x) -> Amap2Val<T> {
                Amap2Val<T> v;
                v.ok = false;
                v.f = zero;
                T lb = zero, ub = zero;
                if (!fitdetail::amap2_gamma_bounds_checked(M1, M2a, M3x, tol, lb, ub)) return v;
                const T G = fitdetail::amap2_max(lb, fitdetail::amap2_min(GAMMA, ub));
                const T dd = M3x / M3 - one;
                const T e = G / GAMMA - one;
                v.f = w1 * (dd * dd) + w2 * (e * e);
                v.ok = true;
                return v;
            };
            T lo = M3_lb + tol;
            T hi = M3_ub;
            const Amap2Val<T> F = eval4(lo);
            fitdetail::amap2_trim(lo, hi, ub_finite, M3, F, w1);
            T M3a = zero;
            const Amap2Val<T> f = fitdetail::amap2_golden1d(eval4, lo, hi, M3a);
            if (!f.ok) throw no_feasible();
            r.M3a = M3a;
            T lb = zero, ub = zero;
            fitdetail::amap2_gamma_bounds_checked(M1, M2a, M3a, tol, lb, ub);
            r.GAMMAa = fitdetail::amap2_max(lb, fitdetail::amap2_min(GAMMA, ub));
        }
    }

    // the reference's own objective, reported for comparison
    if (M2 == zero || M3 == zero || GAMMA == zero) {
        r.objective = zero;
    } else {
        const T a0 = (r.M2a - M2) / M2 * weights[0];
        const T a1 = (r.M3a - M3) / M3 * weights[1];
        const T a2 = (r.GAMMAa - GAMMA) / GAMMA * weights[2];
        r.objective = sqrt(T(a0 * a0 + a1 * a1 + a2 * a2));
    }
    r.feasible = amap2_gamma_feasible(M1, r.M2a, r.M3a, r.GAMMAa,
                                      T(num_traits<T>::from_double(1e-8)));
    return r;
}

/** amap2_adjust_gamma with the reference defaults: weights (10,1,10), method 3, constraints 2. */
template <class T>
Amap2AdjustGammaResult<T> amap2_adjust_gamma(const T& M1, const T& M2, const T& M3,
                                             const T& GAMMA) {
    std::vector<T> w(3);
    w[0] = num_traits<T>::from_int(10);
    w[1] = num_traits<T>::from_int(1);
    w[2] = num_traits<T>::from_int(10);
    return amap2_adjust_gamma(M1, M2, M3, GAMMA, w, 3, 2, T(num_traits<T>::from_double(1e-2)));
}

/** amap2_adjust_gamma with a chosen method and the remaining reference defaults. */
template <class T>
Amap2AdjustGammaResult<T> amap2_adjust_gamma(const T& M1, const T& M2, const T& M3, const T& GAMMA,
                                             int method) {
    std::vector<T> w(3);
    w[0] = num_traits<T>::from_int(10);
    w[1] = num_traits<T>::from_int(1);
    w[2] = num_traits<T>::from_int(10);
    return amap2_adjust_gamma(M1, M2, M3, GAMMA, w, method, 2,
                              T(num_traits<T>::from_double(1e-2)));
}

}  // namespace mam
}  // namespace line

#endif  // LINE_API_MAM_AMAP2_ADJUST_GAMMA_H
