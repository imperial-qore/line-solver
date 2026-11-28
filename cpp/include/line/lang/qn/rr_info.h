/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_QN_RR_INFO_H
#define LINE_LANG_QN_RR_INFO_H

/**
 * @file
 * @ingroup line_lang
 * `State.rrInfo`: the quantum-phase block of a round-robin station.
 *
 * Round robin with a finite quantum (Haverkort 1998, Sect. 6.4) is FCFS with a
 * time slice: the job in service runs until its service completes or its
 * quantum expires; on expiry it is preempted (resume, its service phase kept)
 * and rejoins the TAIL of the queue, and a fresh quantum starts at every entry
 * into service. There is no switch overhead.
 *
 * An RR station keeps the FCFS preempt-resume layout [buffer | server | vars]
 * (the buffer holds right-aligned (class, phase) pairs, the oldest job on the
 * right) and adds, in the shared node-block column group `nvars[ind-1][2R]`,
 * the joint counts m(r,k,q) of the class-r jobs IN SERVICE whose service is in
 * phase k and whose current quantum is in phase q:
 *
 *   col(r,k,q) = off[r] + k*Q[r] + q   (0-based),  off[r] = sum_{s<r} K[s]*Q[s]
 *
 * The server counts of the layout are sum_q m(r,k,q); the block refines them.
 *
 * IT LIVES IN ITS OWN HEADER for the reason `polling_info.h` does: `from_marginal`
 * (state.h) enumerates the block and the event handlers (state_events.h) move
 * it, and neither header can include the other.
 */

#include <cstddef>
#include <vector>

#include "line/api/mam/map_moment.h"
#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace qn {

/**
 * The derived description of an RR station's quantum block, MATLAB's `rinfo`.
 *
 *   K, Q       per-class service and quantum phase counts
 *   qT, qt     quantum sub-generator D0 (Q x Q) and exit-rate vector -D0*1
 *   qa         quantum initial probability vector
 *   markovian  false for a quantum with no renewal phase-type form (Det,
 *              Uniform, MAP, ME, ...), sized as one placeholder phase so the
 *              model still builds; the state-space handlers refuse it
 *   off        0-based block offset of each class, width the block width
 *   boff       0-based column of the block inside the local-variable block,
 *              the sum of the modulation and routing columns
 */
template <class T>
struct RrInfo {
    std::vector<std::size_t> K, Q, off;
    std::vector<Matrix<T>> qT;
    std::vector<std::vector<T>> qt, qa;
    std::vector<bool> markovian;
    std::size_t width = 0;
    std::size_t boff = 0;
    bool valid = false;

    /** 0-based column of m(r,k,q) inside the block; r, k, q 0-based. */
    std::size_t col(std::size_t r, std::size_t k, std::size_t q) const { return off[r] + k * Q[r] + q; }
};

/** True for the renewal phase-type families a quantum can be walked in. */
inline bool rr_quantum_is_ph(lang::ProcessType p) {
    switch (p) {
        case lang::ProcessType::EXP:
        case lang::ProcessType::ERLANG:
        case lang::ProcessType::HYPEREXP:
        case lang::ProcessType::PH:
        case lang::ProcessType::APH:
        case lang::ProcessType::COXIAN:
        case lang::ProcessType::COX2:
            return true;
        default:
            return false;
    }
}

/**
 * Port of `State.rrInfo`. Returns an invalid description for a node that is
 * not an RR station. A class with no quantum raises LINE:input:Model, as the
 * reference does: the slice sizes the state and has no meaningful default.
 */
template <class T>
RrInfo<T> rr_info(const NetworkStruct<T>& sn, std::size_t ind) {
    RrInfo<T> ri;
    if (ind == 0 || ind > sn.nodes.size()) return ri;
    const std::size_t ist = sn.nodes[ind - 1].station;
    if (ist == 0 || sn.stations[ist - 1].sched != lang::SchedStrategy::RR) return ri;
    const std::size_t R = sn.nclasses;
    const Station<T>& st = sn.stations[ist - 1];
    ri.valid = true;
    ri.K.assign(R, 1);
    ri.Q.assign(R, 1);
    ri.off.assign(R, 0);
    ri.qT.resize(R);
    ri.qt.resize(R);
    ri.qa.resize(R);
    ri.markovian.assign(R, true);
    const T one = num_traits<T>::from_int(1), zero = num_traits<T>::from_int(0);
    for (std::size_t r = 0; r < R; ++r) {
        ri.K[r] = sn.phasessz_of(ist, r + 1);
        // Raises LINE:input:Model for a class with no quantum.
        (void)sn.rr_quantum_phases(ist, r + 1);
        const lang::Distrib<T>& d = st.quantum[r];
        // Only a renewal phase-type quantum has a state-space form: a MAP or
        // MMPP2 would carry a phase across quanta, and ME/RAP have no
        // probabilistic phases.
        if (!rr_quantum_is_ph(d.type) || d.D0.rows() == 0) {
            ri.markovian[r] = false;
            ri.Q[r] = 1;
            ri.qT[r] = Matrix<T>(1, 1, -one);
            ri.qt[r] = std::vector<T>(1, one);
            ri.qa[r] = std::vector<T>(1, one);
            continue;
        }
        const std::size_t Q = d.D0.rows();
        ri.Q[r] = Q;
        ri.qT[r] = d.D0;
        ri.qt[r].assign(Q, zero);
        for (std::size_t i = 0; i < Q; ++i) {
            T s = zero;
            for (std::size_t j = 0; j < Q; ++j) s += d.D0(i, j);
            ri.qt[r][i] = -s;
        }
        mam::Map<T> mp;
        mp.D0 = d.D0;
        mp.D1 = d.D1;
        ri.qa[r] = mam::map_pie(mp);
    }
    std::size_t c = 0;
    for (std::size_t r = 0; r < R; ++r) {
        ri.off[r] = c;
        c += ri.K[r] * ri.Q[r];
    }
    ri.width = c;
    if (ind <= sn.nvars.size())
        for (std::size_t j = 0; j < 2 * R && j < sn.nvars[ind - 1].size(); ++j) ri.boff += sn.nvars[ind - 1][j];
    return ri;
}

/** Refuses an RR station whose quantum is not phase-type (LINE:unsupported:Det). */
template <class T>
void rr_require_ph(const RrInfo<T>& ri) {
    for (bool b : ri.markovian)
        if (!b)
            throw UnsupportedError(ErrorKind{"Det"},
                                   "Round-robin with a non-phase-type quantum (e.g. Det) has no state-space form; "
                                   "use a phase-type quantum (Exp, Erlang, HyperExp, APH, Coxian, PH) or a "
                                   "simulation solver.");
}

}  // namespace qn
}  // namespace line

#endif  // LINE_LANG_QN_RR_INFO_H
