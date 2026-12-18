/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_TRACE_MTRACE_BACKWARD_MOMENT_H
#define LINE_API_TRACE_MTRACE_BACKWARD_MOMENT_H

/**
 * @file
 * @ingroup api_trace
 * Backward moments of a marked trace: the moments of the inter-arrival time
 * that PRECEDES an event of each class,
 *
 *   B(c,k) = (1/N) sum_{i: A_i = c} T_i^k,
 *
 * normalized by N/count_c when norm is set, so that M_k = sum_c B(c,k) p_c.
 *
 * Templated port of matlab/lib/m3a/m3a/mtrace/mtrace_backward_moment.m. In
 * MATLAB this is mtrace_moment(T,A,orders,0,NORM) with NORM defaulting to on,
 * since T_i is by construction the interval ending at event i.
 *
 * DIVERGENCE, MATLAB vs JAR: Mtrace_backward_moment.java computes a
 * DIFFERENT statistic. It accumulates absolute arrival epochs and, for each
 * class, forms the intervals between CONSECUTIVE EVENTS OF THAT SAME CLASS
 * (the class-c recurrence times, with the first one measured from the origin)
 * and returns their raw moments, indexed by the raw label 0..max(A) rather
 * than by the position in unique(A). That is the per-class inter-event time,
 * i.e. what mtrace_split feeds to a single-class estimator, not the backward
 * moment of the marked process, and it agrees with MATLAB only when every
 * event belongs to the same class. Its second entry point,
 * mtrace_backward_moment_conditional, has no MATLAB counterpart; it is ported
 * below from the JAR, whose definition is sound (see there). MATLAB is the
 * reference for everything else here.
 *
 * ARITHMETIC: sums of integer powers and a division, exact in Rational.
 */

#include <cstddef>
#include <vector>

#include "line/api/trace/mtrace_moment.h"
#include "line/api/trace/trace_types.h"
#include "line/num/number.h"
#include "line/util/matrix.h"

namespace line {
namespace trace {

/**
 * @brief Backward moments of a marked trace: the moments of the inter-arrival
 *        time that PRECEDES an event of each class, B(c,k) = (1/N) sum_{i:
 *        A_i = c} T_i^k, normalized by N/count_c when norm is set, so that
 *        M_k = sum_c B(c,k) p_c.
 *
 * @param Tv     inter-arrival times
 * @param A      class labels
 * @param orders moment orders
 * @param norm   normalize by N/count_c (the MATLAB default)
 */
template <class T>
Matrix<T> mtrace_backward_moment(const std::vector<T>& Tv, const std::vector<int>& A,
                                 const std::vector<unsigned>& orders, bool norm = true) {
    return mtrace_moment(Tv, A, orders, false, norm);
}

/**
 * @brief Conditional backward moment (`Mtrace_backward_moment.mtrace_backward_moment_conditional`
 *        of the JAR): the `order`-th raw moment of the time since the most recent event of
 *        each OTHER class, observed at the epochs of events of `conditioning_class`.
 *
 * For every event of the conditioning class at epoch t and every other class that has
 * an event strictly before t, the sample is t minus that class's latest epoch below t;
 * the result is the mean of the samples' `order`-th powers. Epochs are the cumulative
 * sums of the inter-arrival times, T_0 included, as the JAR takes them. It returns zero
 * when the class has no event or no sample exists, as the JAR does (a zero meaning "no
 * data", which is why the second value reports how many samples there were).
 *
 * @param Tv    inter-arrival times
 * @param A     class labels, one per inter-arrival time
 * @param conditioning_class the class whose event epochs are the observation
 *              points
 * @param order the order of the raw moment
 * @param count out (optional): the number of (event, class) samples averaged
 */
template <class T>
T mtrace_backward_moment_conditional(const std::vector<T>& Tv, const std::vector<int>& A,
                                     int conditioning_class, unsigned order,
                                     std::size_t* count = nullptr) {
    detail::require_marked(Tv, A, "mtrace_backward_moment_conditional");
    const T zero = num_traits<T>::from_int(0);
    if (count) *count = 0;
    const std::vector<int> labels = detail::unique_labels(A);
    std::vector<std::vector<T>> epochs(labels.size());
    std::vector<T> cond;
    T t = zero;
    for (std::size_t i = 0; i < Tv.size(); ++i) {
        t += Tv[i];
        for (std::size_t c = 0; c < labels.size(); ++c)
            if (A[i] == labels[c]) epochs[c].push_back(t);
        if (A[i] == conditioning_class) cond.push_back(t);
    }
    if (cond.empty()) return zero;
    T acc = zero;
    std::size_t n = 0;
    for (std::size_t e = 0; e < cond.size(); ++e) {
        for (std::size_t c = 0; c < labels.size(); ++c) {
            if (labels[c] == conditioning_class) continue;
            const std::vector<T>& ep = epochs[c];  // nondecreasing
            // the latest epoch strictly below cond[e]
            std::size_t lo = 0, hi = ep.size();
            while (lo < hi) {
                const std::size_t mid = (lo + hi) / 2;
                if (ep[mid] < cond[e]) lo = mid + 1;
                else hi = mid;
            }
            if (lo == 0) continue;
            T d = cond[e] - ep[lo - 1];
            T pw = num_traits<T>::from_int(1);
            for (unsigned k = 0; k < order; ++k) pw = pw * d;
            acc += pw;
            ++n;
        }
    }
    if (count) *count = n;
    if (n == 0) return zero;
    return acc / num_traits<T>::from_int(static_cast<long>(n));
}

}  // namespace trace
}  // namespace line

#endif  // LINE_API_TRACE_MTRACE_BACKWARD_MOMENT_H
