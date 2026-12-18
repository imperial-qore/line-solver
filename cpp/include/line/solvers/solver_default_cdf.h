/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#pragma once

/**
 * @file
 * @ingroup line_solvers
 * The base-class fallback for a response-time CDF.
 *
 * At a delay station the sojourn equals the configured service time. For other
 * stations the base solver fits an exponential distribution to the solved mean.
 */

#include <cmath>
#include <vector>

#include "line/lang/qn/network_struct.h"
#include "line/lang/distribution.h"
#include "line/solvers/avg_table.h"
#include "line/num/number.h"

namespace line {
namespace solvers {

/** One [F(t), t] curve of the base-class response-time CDF fallback. */
using DefaultCdfCurve = ::line::CdfCurve;

template <class T>
std::vector<std::vector<DefaultCdfCurve>> solver_default_cdf_respt(
    const qn::NetworkStruct<T>& sn, const Matrix<T>& RN, const std::vector<double>& percentiles = {}) {
    const std::size_t M = sn.nstations;
    const std::size_t K = sn.nclasses;
    std::vector<std::vector<DefaultCdfCurve>> RD(M, std::vector<DefaultCdfCurve>(K));
    const std::size_t npts = percentiles.empty() ? 100 : percentiles.size();
    for (double p : percentiles)
        if (!(p > 0 && p < 100)) throw InputError("percentiles must lie in (0,100)");
    for (std::size_t i = 0; i < M; ++i) {
        if (sn.stations[i].nodetype == lang::NodeType::Source) continue;
        for (std::size_t c = 0; c < K; ++c) {
            const double rn = (i < static_cast<std::size_t>(RN.rows()) &&
                               c < static_cast<std::size_t>(RN.cols()))
                                  ? num_traits<T>::to_double(RN(i, c))
                                  : 0.0;
            DefaultCdfCurve& cell = RD[i][c];
            if (std::isfinite(rn) && rn > 0.0) {
                const bool delay = sn.stations[i].nodetype == lang::NodeType::Delay &&
                    std::abs(num_traits<T>::to_double(sn.service[i][c].mean) - rn) <= 1e-8 * rn;
                cell.method = delay ? "service-law" : "exponential-fit";
                cell.t.reserve(npts);
                cell.F.reserve(npts);
                for (std::size_t j = 0; j < npts; ++j) {
                    const double q =
                        percentiles.empty() ? 0.001 + 0.998 * j / (npts - 1) : percentiles[j] / 100.0;
                    cell.F.push_back(q);
                    double t = -std::log1p(-q) * rn;
                    if (delay) {
                        const auto& law = sn.service[i][c];
                        if (law.type == lang::ProcessType::DET) t = num_traits<T>::to_double(law.mean);
                        else if (law.type == lang::ProcessType::EXP) t = -std::log1p(-q) * num_traits<T>::to_double(law.mean);
                        else t = num_traits<T>::to_double(lang::dist_quantile(law, num_traits<T>::from_double(q)));
                    }
                    cell.t.push_back(t);
                }
            } else if (percentiles.empty()) {
                cell.F.push_back(1.0);
                cell.t.push_back(0.0);
            }
        }
    }
    return RD;
}

}  // namespace solvers
}  // namespace line
