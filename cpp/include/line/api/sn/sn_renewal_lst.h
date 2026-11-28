/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_SN_SN_RENEWAL_LST_H
#define LINE_API_SN_SN_RENEWAL_LST_H

/**
 * @file
 * @ingroup api_sn
 * Port of matlab/src/api/sn/sn_renewal_lst.m.
 *
 * The Laplace-Stieltjes transform of the inter-arrival law of class 1 at
 * station `ist`, when that law is a renewal process; empty otherwise.
 *
 * A Markovian law (D0, D1) is renewal when D1 has rank at most one; then
 * LA(s) = pie (sI - D0)^{-1} D1 e with pie = map_pie. A Markovian law whose D1
 * has a higher rank (a correlated MAP) has no renewal transform and answers
 * empty, as the reference returns there without looking further. A
 * non-Markovian law answers its `sn.lst` handle, when it has one.
 *
 * ARITHMETIC: the transform is evaluated in double (it feeds the GI/M/c root
 * search, which is double), whatever the struct's arithmetic.
 */

#include <complex>
#include <cstddef>
#include <functional>
#include <vector>

#include "line/api/mam/map_moment.h"
#include "line/lang/distribution.h"
#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"
#include "line/num/number.h"
#include "line/util/eig.h"
#include "line/util/lu.h"
#include "line/util/matrix.h"

namespace line {
namespace api {

/** A real-argument Laplace-Stieltjes transform; empty when there is none. */
using RenewalLst = std::function<double(double)>;

/**
 * @brief Renewal inter-arrival LST of class 1 at station `ist` (1-based).
 * @return the transform s -> LA(s), or an empty function when there is none
 */
template <class T>
RenewalLst sn_renewal_lst(const qn::NetworkStruct<T>& sn, std::size_t ist) {
    if (ist < 1 || ist > sn.service.size() || sn.service[ist - 1].empty()) return {};
    const lang::Distrib<T>& d = sn.service[ist - 1][0];
    if (lang::process_is_markovian(sn.procid(ist, 1))) {
        if (d.disabled || d.is_prior()) return {};
        Matrix<T> D0, D1;
        if (d.has_map()) {
            D0 = d.D0;
            D1 = d.D1;
        } else {
            const mam::Map<T> m = lang::dist_to_map(d);
            D0 = m.D0;
            D1 = m.D1;
        }
        const std::size_t n = D0.rows();
        if (n == 0 || D0.cols() != n || D1.rows() != n || D1.cols() != n) return {};
        Matrix<double> D0d(n, n), D1d(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                D0d(i, j) = num_traits<T>::to_double(D0(i, j));
                D1d(i, j) = num_traits<T>::to_double(D1(i, j));
            }
        if (matrix_rank(D1d) > 1) return {};
        mam::Map<double> md;
        md.D0 = D0d;
        md.D1 = D1d;
        const std::vector<double> pie = mam::map_pie(md);
        std::vector<double> e1(n, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) e1[i] += D1d(i, j);
        return [pie, D0d, e1, n](double s) {
            Matrix<double> A(n, n);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) A(i, j) = (i == j ? s : 0.0) - D0d(i, j);
            const std::vector<double> x = solve(A, e1);
            double v = 0.0;
            for (std::size_t i = 0; i < n; ++i) v += pie[i] * x[i];
            return v;
        };
    }
    const auto handles = sn.lst();
    if (ist - 1 < handles.size() && !handles[ist - 1].empty() && handles[ist - 1][0]) {
        const auto h = handles[ist - 1][0];
        return [h](double s) { return h(std::complex<double>(s, 0.0)).real(); };
    }
    return {};
}

}  // namespace api
}  // namespace line

#endif  // LINE_API_SN_SN_RENEWAL_LST_H
