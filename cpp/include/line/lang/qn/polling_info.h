/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_QN_POLLING_INFO_H
#define LINE_LANG_QN_POLLING_INFO_H

/**
 * @file
 * @ingroup line_lang
 * `State.pollingInfo` and the controller description it returns.
 *
 * IT LIVES IN ITS OWN HEADER because both sides of the State package need it
 * and neither can include the other: `from_marginal` (state.h) has to ENUMERATE
 * the controller configurations a station can occupy, and the event handlers
 * (state_events.h) have to MOVE between them. Leaving it in state_events.h left
 * `from_marginal` unable to emit the controller columns at all, so a polling
 * station's states were built one block too narrow and the enumerated space
 * contained no controller -- the station then behaved as a capacity-one queue.
 */

#include <algorithm>
#include <cstddef>
#include <string>
#include <vector>

#include "line/api/mam/map_moment.h"
#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace qn {

using lang::ProcessType;
using lang::SchedStrategy;

/**
 * Port of `State.pollingInfo`: the derived description of a polling controller.
 *
 * The controller lives in the shared node block of the local variables and
 * holds, in order, [pos, swk, ctr]. Each column is materialized ONLY when the
 * discipline needs it, so a polling station never carries state its dynamics
 * cannot distinguish:
 *
 *   pos  the buffer the server is at or heading to. Needed only when some
 *        switchover is non-immediate: while a job is in service pos equals
 *        that job's class, and while the station is empty with immediate
 *        switchovers the position is unobservable.
 *   swk  0 when the server sits at pos, else the phase of the switchover into
 *        it. Same condition as pos.
 *   ctr  the visit budget. Every discipline except EXHAUSTIVE bounds a visit.
 *
 * An Immediate switchover is deliberately NOT a state: its rate is ~1e8, and
 * taking that literally would make the generator stiff and add a spurious
 * state per buffer. `polling_next` folds it into the enclosing transition.
 *
 * EVERY POLLING STATION HAS A CONTROLLER, whichever API declared it and even
 * when none did. The reference returns [] only for a node that is not a polling
 * station and otherwise defaults to EXHAUSTIVE with every switchover immediate,
 * so `NetworkStruct::effective_polling` resolves the two C++ spellings --
 * `set_polling` writing `sn.pollingparam`, and setPollingType / setSwitchover
 * writing the Station fields -- into one description.
 *
 * BUILDING NO CONTROLLER WAS NOT A DEGRADED MODEL BUT A CRASH. Reading only
 * `pollingparam` left every station declared the other way (the JSON reader
 * included) with `valid = false` and, with it, an EMPTY `polled`. `polling_next`
 * indexes `polled[pos-1]` with no size test, and an empty std::vector<bool>
 * holds a NULL word pointer, so that index segfaults rather than returning a
 * garbage bit -- which is why the failure surfaced as a SIGSEGV inside
 * `after_event_station_arv` and not as a wrong number.
 */
template <class T>
struct PollingInfo {
    lang::PollingType ptype = lang::PollingType::EXHAUSTIVE;
    std::size_t pk = 1;
    std::vector<bool> polled, has_sw;
    std::vector<std::size_t> ksw;
    std::vector<Matrix<T>> sw_d0, sw_d1;
    std::vector<std::vector<T>> sw_pie;
    // True where the switchover INTO the buffer is not phase-type: sized as one
    // placeholder phase with no sw_d0/sw_d1 (see polling_require_ph).
    std::vector<bool> non_ph;
    std::size_t off = 0, width = 0;
    // 0-based columns inside the local-variable block, or npos when absent.
    std::size_t ipos = static_cast<std::size_t>(-1);
    std::size_t iswk = static_cast<std::size_t>(-1);
    std::size_t ictr = static_cast<std::size_t>(-1);
    bool valid = false;

    // The extensions (`State.pollingInfo` beyond the cyclic controller). The
    // FULL controller vector is [pos, swk, ctr, src, tht, trt_1..trt_R]; `keep`
    // says which of its 5+R entries are materialized, `loc[k]` the column (0
    // based within the controller block) of full entry k, or npos.
    lang::PollingOrder order = lang::PollingOrder::CYCLIC;
    std::size_t thr_class = 0;  ///< 1-based THRESHOLD class, 0 when none
    long thr_l = 0;
    lang::PollingTimer tmode = lang::PollingTimer::NONE;
    bool tpreempt = false;
    bool table = false, ld = false, repeats = false, ext = false;
    std::vector<std::size_t> ring;  ///< 1-based classes, length M
    std::size_t M = 0;
    std::vector<std::size_t> tk;    ///< timer phases per class (0 = none)
    std::vector<Matrix<T>> t_d0, t_d1;
    std::vector<std::vector<T>> t_pie;
    std::vector<bool> t_nonph;
    std::vector<bool> swclass;      ///< the class drives a SWITCH event
    std::vector<std::size_t> pos_of;  ///< 1-based first position of each class
    std::size_t canon_pos = 0, src_default = 0;
    std::vector<bool> keep;
    std::vector<std::size_t> loc;
    std::size_t isrc = static_cast<std::size_t>(-1);
    std::size_t itht = static_cast<std::size_t>(-1);
    std::vector<std::size_t> itrt;
};

/**
 * Refuses a polling station whose switchover legs are not all phase-type.
 * Called by the state-space walkers (the event functions of state_events.h and
 * the SSA NRM engine) before they read sw_d0/sw_d1: polling_info sizes a
 * non-Markovian leg as one placeholder phase and has no matrices to walk.
 */
template <class T>
void polling_require_ph(const PollingInfo<T>& pi) {
    for (bool b : pi.non_ph)
        if (b)
            throw UnsupportedError(ErrorKind{"NonExponential"},
                                   "Polling switchover distributions must be phase-type or Markovian.");
    for (bool b : pi.t_nonph)
        if (b)
            throw UnsupportedError(
                ErrorKind{"NonExponential"},
                "Polling visit timers must be phase-type or Markovian in a state-space solver; approximate a "
                "deterministic timer by an Erlang (e.g. Erlang.fitMeanAndOrder(T, 10)), or use LDES.");
}

template <class T>
PollingInfo<T> polling_info(const NetworkStruct<T>& sn, std::size_t ind) {
    const std::size_t R = sn.nclasses;
    PollingInfo<T> pi;
    const std::size_t ist = sn.nodes[ind - 1].station;
    if (ist == 0 || sn.stations[ist - 1].sched != SchedStrategy::POLLING) return pi;
    // Whichever API declared the controller, and a default when neither did.
    const typename NetworkStruct<T>::PollingParam pp = sn.effective_polling(ist);
    pi.valid = true;
    pi.ptype = pp.ptype;
    pi.pk = pp.pk;

    // A class disabled at this station can never hold a job, so it is dropped
    // from the cyclic order rather than polled forever.
    // `NetworkStruct::polling_polled`, the same set `refresh_local_vars` sizes
    // the controller columns over.
    pi.polled = sn.polling_polled(ist);
    bool any = false;
    for (std::size_t r = 0; r < R; ++r) any = any || pi.polled[r];
    if (!any)
        throw InputError("polling_info: the polling station has no class with an enabled service");

    pi.order = pp.order;
    pi.tmode = pp.timer_scope;
    pi.tpreempt = pp.timer_preempt;
    std::vector<std::size_t> polled_list;
    for (std::size_t r = 1; r <= R; ++r)
        if (pi.polled[r - 1]) polled_list.push_back(r);
    if (pi.order == lang::PollingOrder::THRESHOLD) {
        pi.thr_class = pp.order_class;
        pi.thr_l = pp.order_threshold;
    }
    pi.table = !pp.table.empty();
    pi.ld = pi.order != lang::PollingOrder::CYCLIC;
    if (pi.table && pi.ld)
        throw InputError(ErrorKind{"Model"},
                         "A polling table cannot be combined with a load-dependent polling order.");
    if (pi.table) {
        for (std::size_t c : pp.table)
            if (c < 1 || c > R || !pi.polled[c - 1])
                throw InputError(ErrorKind{"Model"}, "The polling table of station " + std::to_string(ist) +
                                                         " lists a class that is not served there.");
        for (std::size_t q : polled_list)
            if (std::find(pp.table.begin(), pp.table.end(), q) == pp.table.end())
                throw InputError(ErrorKind{"Model"}, "The polling table of station " + std::to_string(ist) +
                                                         " must list every class served there at least once.");
        pi.ring = pp.table;
    } else {
        for (std::size_t r = 1; r <= R; ++r) pi.ring.push_back(r);
    }
    pi.M = pi.ring.size();
    if (pi.table) {
        std::vector<std::size_t> u = pi.ring;
        std::sort(u.begin(), u.end());
        pi.repeats = std::unique(u.begin(), u.end()) != u.end();
    }
    if (pi.order == lang::PollingOrder::THRESHOLD &&
        (pi.thr_class < 1 || pi.thr_class > R || !pi.polled[pi.thr_class - 1]))
        throw InputError(ErrorKind{"Model"}, "The THRESHOLD polling order of station " + std::to_string(ist) +
                                                 " names a class that is not served there.");

    // Legs: indexed by the position arrived at (cyclic/table) or by the class
    // left (load-dependent order), `NetworkStruct::polling_leg`.
    const std::size_t L = pi.ld ? R : pi.M;
    pi.has_sw.assign(L, false);
    pi.ksw.assign(L, 0);
    pi.sw_d0.assign(L, Matrix<T>());
    pi.sw_d1.assign(L, Matrix<T>());
    pi.sw_pie.assign(L, std::vector<T>());
    pi.non_ph.assign(L, false);
    std::vector<const lang::Distrib<T>*> legs(L, nullptr);
    for (std::size_t l = 1; l <= L; ++l) {
        const lang::Distrib<T>* d = sn.polling_leg(ist, pp, l);
        legs[l - 1] = d;
        if (d == nullptr) continue;  // folded, never a state
        pi.has_sw[l - 1] = true;
        if (!lang::process_is_markovian(d->type)) {
            pi.ksw[l - 1] = 1;
            pi.sw_pie[l - 1] = std::vector<T>(1, T(1));
            pi.non_ph[l - 1] = true;
            continue;
        }
        pi.ksw[l - 1] = d->D0.rows();
        pi.sw_d0[l - 1] = d->D0;
        pi.sw_d1[l - 1] = d->D1;
        mam::Map<T> mp;
        mp.D0 = d->D0;
        mp.D1 = d->D1;
        pi.sw_pie[l - 1] = mam::map_pie(mp);
    }
    bool anysw = false;
    for (std::size_t l = 0; l < L; ++l) anysw = anysw || pi.has_sw[l];

    pi.tk.assign(R, 0);
    pi.t_d0.assign(R, Matrix<T>());
    pi.t_d1.assign(R, Matrix<T>());
    pi.t_pie.assign(R, std::vector<T>());
    pi.t_nonph.assign(R, false);
    if (pi.tmode != lang::PollingTimer::NONE) {
        for (std::size_t r : polled_list) {
            if (pp.timer.size() < r || pp.timer[r - 1].disabled)
                throw InputError(ErrorKind{"Model"}, "Polling station " + std::to_string(ist) +
                                                         " declares a visit timer without a law for class " +
                                                         std::to_string(r) + ".");
            const lang::Distrib<T>& d = pp.timer[r - 1];
            if (!lang::process_is_markovian(d.type) || d.D0.rows() == 0) {
                pi.tk[r - 1] = 1;
                pi.t_pie[r - 1] = std::vector<T>(1, T(1));
                pi.t_nonph[r - 1] = true;
                continue;
            }
            pi.tk[r - 1] = d.D0.rows();
            pi.t_d0[r - 1] = d.D0;
            pi.t_d1[r - 1] = d.D1;
            mam::Map<T> mp;
            mp.D0 = d.D0;
            mp.D1 = d.D1;
            pi.t_pie[r - 1] = mam::map_pie(mp);
        }
        if (pi.tmode == lang::PollingTimer::GLOBAL) {
            if (pi.ld)
                throw InputError(ErrorKind{"Model"},
                                 "A GLOBAL (timed-token) polling timer needs a fixed visit order; it cannot be "
                                 "combined with a load-dependent polling order.");
            if (!anysw)
                throw InputError(ErrorKind{"Model"},
                                 "A GLOBAL (timed-token) polling timer needs at least one timed switchover: with "
                                 "zero walk times the token would rotate in zero time.");
        }
    }

    pi.swclass.assign(R, false);
    for (std::size_t r : polled_list) {
        if (pi.ld) {
            pi.swclass[r - 1] = anysw;
        } else {
            for (std::size_t p = 0; p < pi.M; ++p)
                if (pi.ring[p] == r && pi.has_sw[p]) pi.swclass[r - 1] = true;
        }
        if (pi.tmode != lang::PollingTimer::NONE) pi.swclass[r - 1] = true;
    }
    pi.pos_of.assign(R, 0);
    for (std::size_t r : polled_list)
        for (std::size_t p = 0; p < pi.M; ++p)
            if (pi.ring[p] == r) {
                pi.pos_of[r - 1] = p + 1;
                break;
            }
    pi.canon_pos = pi.pos_of[polled_list[0] - 1];

    bool distinct = false;
    if (pi.ld) {
        std::size_t first = 0;
        for (std::size_t l = 1; l <= L; ++l) {
            if (!pi.has_sw[l - 1]) continue;
            if (first == 0) {
                first = l;
                pi.src_default = l;
                continue;
            }
            if (!distinct) distinct = NetworkStruct<T>::polling_leg_differs(*legs[first - 1], *legs[l - 1]);
        }
    }
    pi.ext = pi.table || pi.ld || pi.tmode != lang::PollingTimer::NONE;

    pi.keep.assign(5 + R, false);
    pi.keep[0] = anysw || pi.repeats;
    pi.keep[1] = anysw;
    pi.keep[2] = pi.ptype != lang::PollingType::EXHAUSTIVE;
    pi.keep[3] = distinct;
    pi.keep[4] = pi.tmode != lang::PollingTimer::NONE;
    for (std::size_t r = 0; r < R; ++r)
        pi.keep[5 + r] = pi.tmode == lang::PollingTimer::GLOBAL && pi.polled[r];
    pi.loc.assign(5 + R, static_cast<std::size_t>(-1));
    std::size_t c = 0;
    for (std::size_t k = 0; k < 5 + R; ++k)
        if (pi.keep[k]) pi.loc[k] = c++;
    pi.ipos = pi.loc[0];
    pi.iswk = pi.loc[1];
    pi.ictr = pi.loc[2];
    pi.isrc = pi.loc[3];
    pi.itht = pi.loc[4];
    pi.itrt.assign(pi.loc.begin() + 5, pi.loc.end());
    pi.width = c;
    std::size_t off = 0;
    if (ind <= sn.nvars.size())
        for (std::size_t j = 0; j < 2 * R && j < sn.nvars[ind - 1].size(); ++j)
            off += sn.nvars[ind - 1][j];
    pi.off = off;
    return pi;
}
}  // namespace qn
}  // namespace line

#endif  // LINE_LANG_QN_POLLING_INFO_H
