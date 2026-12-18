#pragma once
/**
 * @file fluid_sys_resptime.h
 * @ingroup line_solvers
 * @brief System response time of an OPEN class, as the fluid analyzers report it.
 *
 * Port of `matlab/src/solvers/FLD/fluid_sys_resptime.m` (2026-12-05). An OPEN
 * class reports the SUM OF ITS RESIDENCE TIMES over the stations, as the other
 * solvers report the system response time of an open class. The reference used
 * to divide the infinite population by the throughput and report +inf for every
 * open class, and this port reproduced that on purpose in `fluid_cacheqn.h`.
 *
 * The residence time is the one `sn_get_residt_from_respt` defines and the
 * solver reports as ResidT: the per-visit response time weighted by the
 * station's visits, normalized by the visits of the class's CHAIN at its
 * reference station,
 *
 *     CN(k) = sum_{i != refstat(k)} RN(i,k) * V(i,k) / sum_s V(refstat(k), s)
 *
 * with s the chain's reference class when it names one, else every class of the
 * chain. Summed over the classes of an open chain this is the chain system
 * response time getAvgSys returns.
 *
 * CLOSED classes are left as the caller computed them (their cycle time).
 */

#include <cmath>
#include <cstddef>
#include <vector>

#include "line/lang/qn/network_struct.h"
#include "line/solvers/fluid/solver_fluid.h"

namespace line {
namespace fluid {
namespace detail {

/**
 * Overwrite `CN[k]` of every open class k of `sn` with the sum of its residence
 * times, read from the per-visit response times `RN` (nstations x nclasses).
 * `sn` must be the struct whose visits the reported ResidT is read against.
 */
template <class T>
void fluid_open_sys_resptime(const qn::NetworkStruct<T>& sn, const Matrix<double>& RN,
                             std::vector<double>& CN) {
    const std::size_t M = sn.nstations, K = sn.nclasses;
    if (RN.rows() != M || RN.cols() != K || CN.size() != K || sn.classes.size() < K) return;
    bool any_open = false;
    for (std::size_t k = 0; k < K; ++k)
        if (!std::isfinite(sn.classes[k].population)) any_open = true;
    if (!any_open) return;
    // station-indexed visits summed over the chains, as the reference's
    // cellsum(sn.visits) followed by statefulToStation
    std::vector<double> V(M * K, 0.0);
    for (std::size_t c = 0; c < sn.nchains && c < sn.visits.size(); ++c)
        for (std::size_t i = 0; i < M; ++i) {
            const std::size_t sf = sn.stateful_of_station(i + 1);
            for (std::size_t k = 0; k < K; ++k)
                V[i * K + k] += num_traits<T>::to_double(sn.visits[c](sf - 1, k));
        }
    for (std::size_t k = 0; k < K; ++k) {
        if (std::isfinite(sn.classes[k].population)) continue;
        CN[k] = 0.0;
        const std::size_t rs = sn.classes[k].refstat;
        if (rs < 1 || rs > M) continue;
        std::size_t c = sn.nchains;
        for (std::size_t cc = 0; cc < sn.nchains; ++cc) {
            if (sn.chains[cc][k]) {
                c = cc;
                break;
            }
        }
        if (c == sn.nchains) continue;
        double vref = 0.0;
        if (sn.refclass[c] > 0) {
            vref = V[(rs - 1) * K + (sn.refclass[c] - 1)];
        } else {
            for (std::size_t r : sn.inchain[c]) vref += V[(rs - 1) * K + (r - 1)];
        }
        // a chain with no arrivals at its reference station has no residence
        // time per arrival to report
        if (!(vref > 0.0)) continue;
        double cn = 0.0;
        for (std::size_t i = 0; i < M; ++i) {
            if (i == rs - 1) continue;
            const double v = V[i * K + k];
            if (v > 0.0) cn += RN(i, k) * v / vref;
        }
        CN[k] = cn;
    }
}

}  // namespace detail
}  // namespace fluid
}  // namespace line
