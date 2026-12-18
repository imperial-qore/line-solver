/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_AOI_TYPES_H
#define LINE_API_AOI_TYPES_H

/**
 * @file
 * @ingroup api_aoi
 * Shared return types and arithmetic helpers for the templated Age of
 * Information port.
 *
 * The MATLAB AoI family in matlab/src/api/aoi/ returns one of two triples:
 * [meanAoI, varAoI, peakAoI] for the fully parameterized queues (M/M/1,
 * M/D/1, D/M/1) and [meanAoI, lstAoI, peakAoI] for the ones taking a
 * Laplace-Stieltjes transform as input (M/GI/1, GI/M/1). Both live here,
 * mirroring jline.api.aoi.AoiResult and jline.api.aoi.AoiLstResult; each
 * ported function lives in its own header named after the MATLAB file, as
 * required by the port convention.
 *
 * An LST is represented as a callable `Lst<T>` rather than a distribution
 * object, exactly as MATLAB represents it as a function handle and the JAR as
 * a LstFunction. Nothing in the family inverts an LST, and where MATLAB needs
 * a derivative it takes a central difference with a fixed step. Like the
 * MATLAB handles, an `Lst<T>` evaluates at a real point, at a complex point
 * and elementwise over a vector of either; complex points are evaluated in
 * `double` arithmetic, by the factories and by every returned `lstAoI` at
 * `T = double`. A transform built from a plain real callable, or at another
 * arithmetic, is real-only: off the real axis it refuses by name
 * (`LINE:unsupported:ComplexArgument`).
 */

#include <cmath>
#include <complex>
#include <functional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace aoi {

/**
 * A Laplace-Stieltjes transform: a real evaluation in T, and optionally a
 * complex evaluation in double.
 *
 * Implicitly constructible from any callable T(const T&), so a lambda still
 * defines an LST. `set_complex` attaches the complex evaluation; without one,
 * a complex point on the real axis is answered through the real evaluation and
 * any other complex point is refused.
 */
template <class T>
class Lst {
public:
    using Real = std::function<T(const T&)>;
    using Complex = std::complex<double>;
    using Cplx = std::function<Complex(const Complex&)>;

    Lst() = default;

    template <class F, class = typename std::enable_if<
                           !std::is_same<typename std::decay<F>::type, Lst>::value>::type>
    Lst(F f) : re_(std::move(f)) {}

    /** Attach the evaluation at complex points. */
    void set_complex(Cplx cx) { cx_ = std::move(cx); }

    /** True when the transform evaluates off the real axis. */
    bool has_complex() const { return static_cast<bool>(cx_); }

    explicit operator bool() const { return static_cast<bool>(re_); }

    /** The transform at a real point. */
    T operator()(const T& s) const { return re_(s); }

    /** The transform at a complex point, in double arithmetic. */
    Complex operator()(const Complex& s) const {
        if (cx_) return cx_(s);
        if (s.imag() == 0.0)
            return Complex(num_traits<T>::to_double(re_(num_traits<T>::from_double(s.real()))), 0.0);
        throw UnsupportedError(ErrorKind{"ComplexArgument"},
                               "aoi: this transform defines only its real evaluation, so it cannot be "
                               "evaluated at a complex point off the real axis");
    }

    /** Elementwise over a vector of real points. */
    std::vector<T> operator()(const std::vector<T>& s) const {
        std::vector<T> out;
        out.reserve(s.size());
        for (std::size_t i = 0; i < s.size(); ++i) out.push_back(re_(s[i]));
        return out;
    }

    /** Elementwise over a vector of complex points. */
    std::vector<Complex> operator()(const std::vector<Complex>& s) const {
        std::vector<Complex> out;
        out.reserve(s.size());
        for (std::size_t i = 0; i < s.size(); ++i) out.push_back((*this)(s[i]));
        return out;
    }

private:
    Real re_;
    Cplx cx_;
};

/** [meanAoI, varAoI, peakAoI], mirroring jline.api.aoi.AoiResult. */
template <class T>
struct AoiResult {
    T meanAoI;
    T varAoI;
    T peakAoI;
};

/**
 * [meanAoI, lstAoI, peakAoI], mirroring jline.api.aoi.AoiLstResult.
 *
 * has_lst is true whenever MATLAB returns a transform handle, which every
 * LST-input function in the family now does (the LCFS-D and LCFS-S transforms
 * are Theorem 35 of Inoue et al. 2019).
 */
template <class T>
struct AoiLstResult {
    T meanAoI;
    T peakAoI;
    Lst<T> lstAoI;
    bool has_lst;
};

namespace detail {

/**
 * Solve A x = b over the complex numbers by Gaussian elimination with partial
 * pivoting (the complex evaluation of aoi_lst_ph, MATLAB's `(s*I - T) \ t`).
 */
inline std::vector<std::complex<double>> complex_solve(std::vector<std::vector<std::complex<double>>> A,
                                                       std::vector<std::complex<double>> b) {
    const std::size_t n = b.size();
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t piv = c;
        for (std::size_t r = c + 1; r < n; ++r)
            if (std::abs(A[r][c]) > std::abs(A[piv][c])) piv = r;
        if (std::abs(A[piv][c]) == 0.0)
            throw NumericError(ErrorKind{"Singular"}, "aoi: singular matrix in a complex transform evaluation");
        std::swap(A[c], A[piv]);
        std::swap(b[c], b[piv]);
        for (std::size_t r = c + 1; r < n; ++r) {
            const std::complex<double> f = A[r][c] / A[c][c];
            for (std::size_t k = c; k < n; ++k) A[r][k] -= f * A[c][k];
            b[r] -= f * b[c];
        }
    }
    std::vector<std::complex<double>> x(n);
    for (std::size_t i = n; i-- > 0;) {
        std::complex<double> v = b[i];
        for (std::size_t k = i + 1; k < n; ++k) v -= A[i][k] * x[k];
        x[i] = v / A[i][i];
    }
    return x;
}

/** exp(v), resolved by ADL so double, cpp_bin_float and mpfr all work. */
template <class T>
inline T num_exp(const T& v) {
    using std::exp;
    return exp(v);
}

/** Guard on positivity of a rate or a time. */
template <class T>
inline void require_positive(const T& v, const char* fn, const char* what) {
    if (v <= num_traits<T>::from_int(0))
        throw InputError(std::string(fn) + ": " + what + " must be positive");
}

/** Guard on stability; every function in the family requires rho < 1. */
template <class T>
inline void require_stable(const T& rho, const char* fn) {
    if (rho >= num_traits<T>::from_int(1))
        throw NumericError(ErrorKind{"Instability"}, std::string(fn) + ": unstable system, rho >= 1");
}

/**
 * Central difference of an LST at s with MATLAB's step, h = 1e-6 max(1,|s|).
 *
 * Every MATLAB file in the family that needs d/ds H*(s) uses exactly this
 * step; reproducing it, rather than improving on it, is what makes the port
 * agree with MATLAB to the twelfth digit. The approximation is the reason
 * these functions require transcendental arithmetic even when the transform
 * itself is rational: the answer is step-dependent, so an exact field would
 * return an exact value of the wrong quantity.
 */
template <class T>
inline T lst_derivative(const Lst<T>& f, const T& s) {
    const T one = num_traits<T>::from_int(1);
    const T mag = s < num_traits<T>::from_int(0) ? T(-s) : s;
    const T scale = mag > one ? mag : one;
    const T h = num_traits<T>::from_double(1e-6) * scale;
    return (f(T(s + h)) - f(T(s - h))) / (num_traits<T>::from_int(2) * h);
}

/**
 * Second derivative of an LST at s by the five-point central stencil,
 *   f'' ~ (-f(s+2h) + 16 f(s+h) - 30 f(s) + 16 f(s-h) - f(s-2h)) / (12 h^2),
 * with h = 5e-3 max(1,|s|). The stencil is O(h^4), so a step this wide keeps
 * both the truncation and the eps/h^2 roundoff near 1e-10, where a three-point
 * difference cannot get below 1e-8. MATLAB, the JAR and Python use the same
 * stencil and step (aoi_lcfsd_gim1).
 */
template <class T>
inline T lst_second_derivative(const Lst<T>& f, const T& s) {
    const T one = num_traits<T>::from_int(1);
    const T mag = s < num_traits<T>::from_int(0) ? T(-s) : s;
    const T scale = mag > one ? mag : one;
    const T h = num_traits<T>::from_double(5e-3) * scale;
    const T two = num_traits<T>::from_int(2);
    const T num = T(-f(T(s + two * h)) + num_traits<T>::from_int(16) * f(T(s + h)) -
                    num_traits<T>::from_int(30) * f(s) + num_traits<T>::from_int(16) * f(T(s - h)) -
                    f(T(s - two * h)));
    return num / (num_traits<T>::from_int(12) * h * h);
}

/**
 * Bisection on a bracketed sign change, the replacement for MATLAB's fzero.
 *
 * MATLAB brackets every sigma root in this family on [0.001, 0.999] and calls
 * fzero (Brent); the JAR replaces it with bisection (Aoi_fcfs_dm1). This port
 * follows the JAR. With max_iter = 200 the bracket collapses below the
 * representable resolution of double and of the 50-digit real type alike.
 */
template <class T, class F>
inline T bisect(const F& f, T lo, T hi, const char* fn, unsigned max_iter = 200) {
    const T zero = num_traits<T>::from_int(0);
    T flo = f(lo);
    const T fhi = f(hi);
    if ((flo > zero && fhi > zero) || (flo < zero && fhi < zero))
        throw NumericError(ErrorKind{"NonConvergence"}, std::string(fn) + ": the root is not bracketed by [0.001, 0.999]");
    for (unsigned it = 0; it < max_iter; ++it) {
        const T mid = (lo + hi) / num_traits<T>::from_int(2);
        if (mid == lo || mid == hi) break;
        const T fm = f(mid);
        if (fm == zero) return mid;
        if ((fm > zero) == (flo > zero)) { lo = mid; flo = fm; }
        else { hi = mid; }
    }
    return (lo + hi) / num_traits<T>::from_int(2);
}

/**
 * The sigma of a GI/M/1 queue: the unique root in (0,1) of Y*(mu - mu s) = s,
 * the probability an arriving job finds the server busy.
 */
template <class T>
inline T gim1_sigma(const Lst<T>& Y_lst, const T& mu, const char* fn) {
    return bisect<T>([&](const T& s) { return T(Y_lst(T(mu - mu * s)) - s); },
                     num_traits<T>::from_double(0.001), num_traits<T>::from_double(0.999), fn);
}

}  // namespace detail

}  // namespace aoi
}  // namespace line

#endif  // LINE_API_AOI_TYPES_H
