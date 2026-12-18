/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_TRACE_TRACE_IDI_H
#define LINE_API_TRACE_TRACE_IDI_H

/**
 * @file
 * @ingroup api_trace
 * Index of dispersion for intervals,
 *
 *   IDI(k) = k * var(S_t + ... + S_{t+k-1}) / mean(S_t + ... + S_{t+k-1})^2,
 *
 * the standard burstiness descriptor of Sriram and Whitt (JSAC 6, 1986).
 *
 * Templated port of matlab/lib/kpctoolbox/trace/trace_idi.m, cross-checked
 * against `jar/src/main/java/jline/api/trace/Trace_var.java#trace_idi`.
 *
 * THE AGGREGATED SAMPLE has length(S)-k-1 entries, the windows the reference
 * loop fills (S_t + ... + S_{t+k-1} for t = 1..length(S)-k-1), which is also
 * the `support` it reports; with 'aggregate', length(S)-keff-1. Until
 * 2026-12-05 every codebase allocated one entry more (length(S)-k) and left it
 * ZERO, so a spurious zero sample entered the variance and the mean; ruled a
 * defect and fixed in all four codebases (the former `drop_trailing_zero`
 * flag, which computed the fixed statistic, is gone).
 *
 * DIVERGENCE, MATLAB vs JAR: MATLAB's var uses the n-1 denominator, the JAR's
 * trace_var uses n; MATLAB is the reference. The 'aggregate-mix' branch of
 * trace_idi.m is not ported -- it partitions the trace by a per-sample
 * aggregation-count vector that no caller in LINE supplies, and its MATLAB
 * implementation overwrites Sk on every outer iteration, so what it returns
 * is the statistic of the last partition only.
 *
 * ARITHMETIC: sums, a variance and a division, exact in Rational.
 */

#include <cstddef>
#include <vector>

#include "line/api/trace/trace_mean.h"
#include "line/api/trace/trace_types.h"
#include "line/api/trace/trace_var.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace trace {

/** Return value of trace_idi, mirroring [IDIk, support]. */
template <class T>
struct TraceIdiResult {
    std::vector<T> idi;       ///< one value per requested k
    std::vector<long> support;  ///< the number of points each value rests on
};

/**
 * @brief Index of dispersion for intervals, IDI(k) = k * var(S_t + ... +
 *        S_{t+k-1}) / mean(S_t + ... + S_{t+k-1})^2, the standard burstiness
 *        descriptor of Sriram and Whitt (JSAC 6, 1986).
 *
 * @param k_set               aggregation levels
 * @param aggregate_n         0 for raw samples; n > 0 when S is already the
 *                            sum of n inter-arrivals, which uses k/n windows
 *                            (MATLAB's 'aggregate' option)
 * @param S the interarrival-time trace
 */
template <class T>
TraceIdiResult<T> trace_idi(const std::vector<T>& S, const std::vector<long>& k_set,
                            long aggregate_n = 0) {
    detail::require_nonempty(S, "trace_idi");
    const long n = static_cast<long>(S.size());
    TraceIdiResult<T> out;
    for (std::size_t a = 0; a < k_set.size(); ++a) {
        const long k = k_set[a];
        if (k <= 0) throw InputError("trace_idi: the aggregation level must be positive");
        long keff = k;
        long support = n - k - 1;
        if (aggregate_n > 0) {
            keff = k / aggregate_n;
            if (keff <= 0) throw InputError("trace_idi: the aggregation level is below n");
            support = n / keff;
        }
        const long filled = n - keff - 1;  // windows filled, and the sample length
        if (filled < 1) throw InputError("trace_idi: the aggregation level exceeds the trace length");
        std::vector<T> Sk(static_cast<std::size_t>(filled), num_traits<T>::from_int(0));
        for (long t = 0; t < filled; ++t) {
            T s = num_traits<T>::from_int(0);
            for (long j = t; j < t + keff; ++j) s += S[static_cast<std::size_t>(j)];
            Sk[static_cast<std::size_t>(t)] = s;
        }
        const T mu = trace_mean(Sk);
        if (mu == num_traits<T>::from_int(0))
            throw NumericError(ErrorKind{"Degenerate"}, "trace_idi: the aggregated samples have zero mean");
        // MATLAB's var of a single sample is 0, so one window gives IDI = 0
        const T v = filled < 2 ? T(num_traits<T>::from_int(0)) : T(trace_var(Sk));
        out.idi.push_back(T(num_traits<T>::from_int(k) * v / (mu * mu)));
        out.support.push_back(support);
    }
    return out;
}

}  // namespace trace
}  // namespace line

#endif  // LINE_API_TRACE_TRACE_IDI_H
