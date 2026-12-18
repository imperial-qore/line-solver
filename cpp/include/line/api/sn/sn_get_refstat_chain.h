/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_SN_SN_GET_REFSTAT_CHAIN_H
#define LINE_API_SN_SN_GET_REFSTAT_CHAIN_H

/**
 * @file
 * @ingroup api_sn
 * The visit-normalization anchor station of each chain.
 *
 * Port of matlab/src/api/sn/sn_get_refstat_chain.m.
 *
 * TWO NOTIONS THAT USED TO BE ONE. Classes within a chain may each declare
 * their own reference station, `classes[k].refstat`: the station at which that
 * CLASS's throughput X(k) = T(refstat(k),k) and cycle time C(k) = N(k)/X(k) are
 * observed. Chain-level quantities, by contrast, need a single station to gauge
 * the chain visit ratios against, because Vchain is defined only up to a scale
 * factor. This function fixes that gauge, so that every consumer of Vchain,
 * Lchain, Xchain and Cchain agrees on where the chain is being measured.
 *
 * The anchor is the reference class's station when the chain declares a
 * reference class (`refclass[c] > 0`), and otherwise the station of the chain's
 * first class. Per-station metrics (Q, U, R, T) are invariant to this choice;
 * the chain system throughput Xchain and cycle time Cchain are reported at it.
 *
 * INDEXING: every index here is 1-based, as the struct stores them -- class
 * indices in `inchain`, the class in `refclass` (0 = none) and the stations in
 * `refstat` and in the result. An empty chain yields 0, as the reference does.
 *
 * The header is included by network_struct.h itself (the visit refresh
 * normalizes at the anchor), so it only forward-declares the struct.
 */

#include <cstddef>
#include <vector>

namespace line {
namespace qn {
template <class T>
class NetworkStruct;
}  // namespace qn

namespace api {

/**
 * @brief Anchor station of each chain, from plain per-class/per-chain vectors.
 *
 * @param refstat  (K) 1-based reference station of each class
 * @param refclass (C) 1-based reference class of each chain, 0 = none; may be
 *                 shorter than `inchain` (missing entries read as none)
 * @param inchain  (C) 1-based class indices of each chain
 * @return (C) 1-based anchor station of each chain, 0 for an empty chain
 */
inline std::vector<std::size_t> sn_get_refstat_chain(const std::vector<std::size_t>& refstat,
                                                     const std::vector<std::size_t>& refclass,
                                                     const std::vector<std::vector<std::size_t> >& inchain) {
    const std::size_t C = inchain.size();
    std::vector<std::size_t> out(C, 0);
    for (std::size_t c = 0; c < C; ++c) {
        if (inchain[c].empty()) continue;
        const std::size_t k = (c < refclass.size() && refclass[c] > 0) ? refclass[c] : inchain[c][0];
        out[c] = (k >= 1 && k <= refstat.size()) ? refstat[k - 1] : 0;
    }
    return out;
}

/**
 * @brief Anchor station of each chain, port of `sn_get_refstat_chain(sn, inchain)`.
 *
 * @param sn      the network structure (its `classes[k].refstat` and `refclass` are read)
 * @param inchain (C) 1-based class indices per chain; the struct's own when omitted
 * @return (C) 1-based anchor station of each chain, 0 for an empty chain
 */
template <class T>
std::vector<std::size_t> sn_get_refstat_chain(const qn::NetworkStruct<T>& sn,
                                              const std::vector<std::vector<std::size_t> >& inchain) {
    std::vector<std::size_t> refstat(sn.classes.size(), 0);
    for (std::size_t k = 0; k < sn.classes.size(); ++k) refstat[k] = sn.classes[k].refstat;
    return sn_get_refstat_chain(refstat, sn.refclass, inchain);
}

/** @overload, over the struct's own `inchain`. */
template <class T>
std::vector<std::size_t> sn_get_refstat_chain(const qn::NetworkStruct<T>& sn) {
    return sn_get_refstat_chain(sn, sn.inchain);
}

}  // namespace api
}  // namespace line

#endif  // LINE_API_SN_SN_GET_REFSTAT_CHAIN_H
