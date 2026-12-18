/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_TRACE_TRACE_SUMMARY_H
#define LINE_API_TRACE_TRACE_SUMMARY_H

/**
 * @file
 * @ingroup api_trace
 * Descriptive summary of a trace: moments, shape, order statistics,
 * autocorrelation and burstiness.
 *
 * Templated port of `jar/src/main/java/jline/api/trace/Trace_var.java#trace_summary`,
 * cross-checked against matlab/lib/kpctoolbox/trace/trace_summary.m. The
 * MATLAB version prints its result to a file id and returns the same
 * quantities as separate outputs; the JAR returns them packed in a vector.
 * This port returns a struct, so nothing is printed and nothing is positional.
 *
 * DIVERGENCES, MATLAB vs JAR, resolved as follows:
 *  - MAD: MATLAB uses mad(m,1), the median absolute deviation about the
 *    median, and so does the JAR since 2026-12-03 (it formerly took element
 *    n/2 of the sorted deviations, not the median for even n). The true
 *    median is used here.
 *  - SKEW: MATLAB calls skewness(m), the biased estimator m3/m2^{3/2} with
 *    population moments, which the JAR also reports; this port reported
 *    trace_skew's bias-corrected value until 2026-12-05.
 *  - KURT: MATLAB's kurtosis is m4/m2^2 with nothing subtracted, and since
 *    2026-12-05 the JAR and native Python trace_summary report the same (the
 *    JAR used to subtract 3). This struct alone keeps the excess form: the
 *    field is named kurt_excess (m4/m2^2 - 3) to make that explicit, and the
 *    --api dispatcher adds 3 back, so its KURT is MATLAB's.
 *  - SCV / IDC: the JAR uses the population variance everywhere, MATLAB the
 *    unbiased one; MATLAB is the reference (see trace_var.h).
 *  - percentiles: MATLAB's prctile rule, as the JAR since 2026-12-03 and
 *    this port and native Python since 2026-12-05: the i-th smallest value
 *    is the 100*(i-0.5)/n percentile ("type 5"), percentiles in between are
 *    interpolated linearly and those outside [100*0.5/n, 100*(n-0.5)/n]
 *    take the extreme values. This port used the linear-interpolation
 *    ("type 7") rule before, which differs from prctile on short traces.
 *
 * ARITHMETIC: the skewness and the standard deviation take square roots.
 *   static_assert(num_traits<T>::has_transcendental)
 */

#include <algorithm>
#include <cstddef>
#include <vector>

#include "line/api/trace/trace_acf.h"
#include "line/api/trace/trace_idc.h"
#include "line/api/trace/trace_mean.h"
#include "line/api/trace/trace_scv.h"
#include "line/api/trace/trace_skew.h"
#include "line/api/trace/trace_types.h"
#include "line/api/trace/trace_var.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace trace {

namespace detail {

/** Median of an already sorted sample. */
template <class T>
inline T sorted_median(const std::vector<T>& x) {
    const std::size_t n = x.size();
    if (n % 2 == 1) return x[n / 2];
    return (x[n / 2 - 1] + x[n / 2]) / num_traits<T>::from_int(2);
}

/**
 * MATLAB prctile of an already sorted sample, at p = p_num/p_den percent:
 * the 1-based position r = n*p/100 + 1/2 is interpolated linearly between
 * its neighbours, and r <= 1 or r >= n gives the smallest or largest value.
 */
template <class T>
inline T sorted_percentile(const std::vector<T>& x, long p_num, long p_den) {
    const long n = static_cast<long>(x.size());
    // r = num/den kept as an exact rational position (1-based)
    const long den = 200 * p_den;
    const long num = 2 * p_num * n + 100 * p_den;
    if (num <= den) return x.front();
    if (num >= n * den) return x.back();
    const long lower = num / den;  // 1 <= lower <= n-1
    const long rem = num - lower * den;
    if (rem == 0) return x[static_cast<std::size_t>(lower - 1)];
    const T w = num_traits<T>::from_rational(rem, den);
    return x[static_cast<std::size_t>(lower - 1)] * (num_traits<T>::from_int(1) - w) +
           x[static_cast<std::size_t>(lower)] * w;
}

}  // namespace detail

/** Return value of trace_summary. */
template <class T>
struct TraceSummary {
    T mean;
    T scv;
    T mad;           ///< median absolute deviation about the median
    T skew;          ///< MATLAB skewness(m): m3/m2^{3/2}, population moments
    T kurt_excess;   ///< population kurtosis minus 3
    T q25, q50, q75, p95;
    T min, max, iqr;
    std::vector<T> acf;  ///< lags 1..4
    T idc;
    T idc_scv_ratio;
};

/**
 * @brief Descriptive summary of a trace: moments, shape, order statistics,
 *        autocorrelation and burstiness.
 *
 * @param S the trace, at least 6 samples so that the lag-4 acf exists.
 */
template <class T>
TraceSummary<T> trace_summary(const std::vector<T>& S) {
    static_assert(num_traits<T>::has_transcendental,
                  "trace_summary requires transcendental arithmetic");
    detail::require_nonempty(S, "trace_summary");
    if (S.size() < 6) throw InputError("trace_summary: at least six samples are required");

    TraceSummary<T> out;
    out.mean = trace_mean(S);
    out.scv = trace_scv(S);

    std::vector<T> x = S;
    std::sort(x.begin(), x.end());
    out.min = x.front();
    out.max = x.back();
    out.q25 = detail::sorted_percentile(x, 25, 1);
    out.q50 = detail::sorted_percentile(x, 50, 1);
    out.q75 = detail::sorted_percentile(x, 75, 1);
    out.p95 = detail::sorted_percentile(x, 95, 1);
    out.iqr = out.q75 - out.q25;

    std::vector<T> dev(S.size());
    for (std::size_t i = 0; i < S.size(); ++i) dev[i] = num_abs(T(S[i] - out.q50));
    std::sort(dev.begin(), dev.end());
    out.mad = detail::sorted_median(dev);

    const T varp = trace_var(S, false);
    if (varp == num_traits<T>::from_int(0))
        throw NumericError(ErrorKind{"Degenerate"}, "trace_summary: the trace is constant");
    T k3 = num_traits<T>::from_int(0);
    T k4 = num_traits<T>::from_int(0);
    for (std::size_t i = 0; i < S.size(); ++i) {
        const T d = S[i] - out.mean;
        k3 += d * d * d;
        k4 += d * d * d * d;
    }
    k3 /= num_traits<T>::from_int(static_cast<long>(S.size()));
    k4 /= num_traits<T>::from_int(static_cast<long>(S.size()));
    // trace_summary.m calls skewness(m), whose default flag 1 is the biased
    // (population-moment) estimator, not trace_skew's bias-corrected one.
    out.skew = k3 / (varp * detail::num_sqrt(varp));
    out.kurt_excess = k4 / (varp * varp) - num_traits<T>::from_int(3);

    std::vector<int> lags;
    for (int l = 1; l <= 4; ++l) lags.push_back(l);
    out.acf = trace_acf(S, lags);

    out.idc = trace_idc(S);
    out.idc_scv_ratio = out.idc / out.scv;
    return out;
}

}  // namespace trace
}  // namespace line

#endif  // LINE_API_TRACE_TRACE_SUMMARY_H
