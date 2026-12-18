/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_TRACE_MTRACE_COUNT_H
#define LINE_API_TRACE_MTRACE_COUNT_H

/**
 * @file
 * @ingroup api_trace
 * Per-class count process of a marked trace on a fixed resolution: the number
 * of events of each class in the successive windows of length `t` that start
 * at the first arrival epoch.
 *
 * Templated port of matlab/lib/m3a/m3a/mtrace/mtrace_count.m.
 *
 * REFERENCE DEFECT (MATLAB): the class test is `A == c` with c the LOOP INDEX
 * 1..length(unique(A)), not the label unique(A)(c). Every trace whose labels
 * are not exactly 1..C is therefore counted against the wrong classes, and
 * labels outside that range are never counted at all -- with 0/1 labels, for
 * instance, all the zeros are dropped and the class-1 column is reported as
 * class 1 while column 2 stays empty. This port compares against the label,
 * which is what the header comment of the function describes.
 *
 * DIVERGENCE, MATLAB vs JAR: Mtrace_count.java is not `mtrace_count`. It
 * computes windowed count STATISTICS (mean, variance, index of dispersion and
 * skewness of the count process, plus a multiscale sweep) over
 * floor(total/window) windows. `mtrace_count_stats` below is that function with
 * the counts DEFINED CORRECTLY, and it DELIBERATELY DIFFERS from the JAR as the
 * JAR was written: its `generateCountProcess` incremented every window from the
 * previous event's window up to the current one, so its "counts" were partial
 * cumulative sums (an event after a long gap credited every window it skipped),
 * and it folded the trailing partial window into the last complete one. A count
 * process credits an event to the one window that holds it, so both are fixed
 * here and the JAR was corrected the same way (2026-11-29); do not compare the
 * result with a JAR build older than that.
 *
 * ARITHMETIC: comparisons of cumulative sums, exact in Rational.
 */

#include <cmath>
#include <cstddef>
#include <vector>

#include "line/api/trace/trace_types.h"
#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace trace {

/** Return value of mtrace_count. */
template <class T>
struct MtraceCountResult {
    std::vector<int> labels;  ///< the distinct labels, increasing
    Matrix<long> counts;      ///< (periods x C) events per window and class
};

/**
 * @brief Per-class count process of a marked trace on a fixed resolution: the
 *        number of events of each class in the successive windows of length
 *        `t` that start at the first arrival epoch.
 *
 * @param Tv inter-arrival times
 * @param A  class labels
 * @param t  window length (the resolution)
 */
template <class T>
MtraceCountResult<T> mtrace_count(const std::vector<T>& Tv, const std::vector<int>& A,
                                  const T& t) {
    detail::require_marked(Tv, A, "mtrace_count");
    if (t <= num_traits<T>::from_int(0))
        throw InputError("mtrace_count: the resolution must be positive");
    const std::size_t n = Tv.size();

    T span = num_traits<T>::from_int(0);
    for (std::size_t i = 1; i < n; ++i) span += Tv[i];
    long periods = 0;
    while (num_traits<T>::from_int(periods) * t < span) ++periods;  // ceil(span/t)

    MtraceCountResult<T> out;
    out.labels = detail::unique_labels(A);
    const std::size_t C = out.labels.size();
    out.counts = Matrix<long>(static_cast<std::size_t>(periods), C, 0);
    const std::vector<T> cs = detail::cumsum0(Tv);

    for (long i = 1; i <= periods; ++i) {
        const T tstart = Tv[0] + num_traits<T>::from_int(i - 1) * t;
        const T tend = Tv[0] + num_traits<T>::from_int(i) * t;
        for (std::size_t k = 0; k < n; ++k) {
            const T& epoch = cs[k + 1];
            if (!(epoch > tstart) || !(epoch <= tend)) continue;
            for (std::size_t c = 0; c < C; ++c)
                if (A[k] == out.labels[c]) out.counts(static_cast<std::size_t>(i - 1), c) += 1;
        }
    }
    return out;
}

/** Statistics of one class's count process. */
struct CountProcessStats {
    double mean = 0.0;
    double variance = 0.0;  ///< population variance (divisor = number of windows)
    double idc = 0.0;       ///< index of dispersion, variance / mean (0 when the mean is 0)
    double skewness = 0.0;  ///< third central moment / variance^1.5 (0 unless variance > 0 and > 2 windows)
    std::vector<long> counts;
};

/** Return value of mtrace_count_stats: one entry per class label, increasing. */
template <class T>
struct MtraceCountStatsResult {
    std::vector<int> labels;
    T window;
    std::size_t windows = 0;  ///< complete windows, max(1, floor(total / window))
    T total;                  ///< total time, the sum of every inter-arrival time
    std::vector<CountProcessStats> stats;
};

/**
 * @brief Windowed count statistics of a marked trace: for each class, the
 *        number of its events in each of the floor(total/window) consecutive
 *        windows [k w, (k+1) w) from time ZERO, with their mean, variance, index
 *        of dispersion and skewness (`Mtrace_count.mtrace_count`).
 *
 * Unlike `mtrace_count` the windows start at the time origin and the first
 * epoch is Tv[0] (the JAR's convention). An event in the trailing partial
 * window is not counted. The statistics are doubles: the counts are integers,
 * and the skewness needs a power 3/2 that has no meaning in `Rational`.
 */
template <class T>
MtraceCountStatsResult<T> mtrace_count_stats(const std::vector<T>& Tv, const std::vector<int>& A,
                                             const T& window) {
    detail::require_marked(Tv, A, "mtrace_count_stats");
    if (!(window > num_traits<T>::from_int(0)))
        throw InputError("mtrace_count_stats: the window must be positive");
    T total = num_traits<T>::from_int(0);
    for (std::size_t i = 0; i < Tv.size(); ++i) total += Tv[i];
    std::size_t nw = 0;
    while (!(total < num_traits<T>::from_int(static_cast<long>(nw + 1)) * window)) ++nw;  // floor(total/window)
    if (nw == 0) nw = 1;

    MtraceCountStatsResult<T> out;
    out.labels = detail::unique_labels(A);
    out.window = window;
    out.windows = nw;
    out.total = total;
    const std::size_t C = out.labels.size();
    out.stats.assign(C, CountProcessStats());
    for (std::size_t c = 0; c < C; ++c) out.stats[c].counts.assign(nw, 0);

    T epoch = num_traits<T>::from_int(0);
    std::size_t k = 0;  // the window holding `epoch`; epochs are nondecreasing
    for (std::size_t i = 0; i < Tv.size(); ++i) {
        epoch += Tv[i];
        while (!(epoch < num_traits<T>::from_int(static_cast<long>(k + 1)) * window)) ++k;
        if (k >= nw) break;  // the trailing partial window
        for (std::size_t c = 0; c < C; ++c)
            if (A[i] == out.labels[c]) out.stats[c].counts[k] += 1;
    }

    for (std::size_t c = 0; c < C; ++c) {
        CountProcessStats& s = out.stats[c];
        const double n = static_cast<double>(nw);
        double sum = 0.0;
        for (long v : s.counts) sum += static_cast<double>(v);
        s.mean = sum / n;
        if (nw > 1) {
            double sq = 0.0;
            for (long v : s.counts) sq += (static_cast<double>(v) - s.mean) * (static_cast<double>(v) - s.mean);
            s.variance = sq / n;
        }
        s.idc = s.mean > 0.0 ? s.variance / s.mean : 0.0;
        if (s.variance > 0.0 && nw > 2) {
            double th = 0.0;
            for (long v : s.counts) {
                const double d = static_cast<double>(v) - s.mean;
                th += d * d * d;
            }
            s.skewness = (th / n) / (s.variance * std::sqrt(s.variance));
        }
    }
    return out;
}

/**
 * @brief The same statistics at several window lengths (`mtrace_count_multiscale`).
 */
template <class T>
std::vector<MtraceCountStatsResult<T>> mtrace_count_multiscale(const std::vector<T>& Tv,
                                                               const std::vector<int>& A,
                                                               const std::vector<T>& windows) {
    std::vector<MtraceCountStatsResult<T>> out;
    for (std::size_t i = 0; i < windows.size(); ++i) out.push_back(mtrace_count_stats(Tv, A, windows[i]));
    return out;
}

}  // namespace trace
}  // namespace line

#endif  // LINE_API_TRACE_MTRACE_COUNT_H
