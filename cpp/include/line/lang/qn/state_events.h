/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_QN_STATE_EVENTS_H
#define LINE_LANG_QN_STATE_EVENTS_H

/**
 * @file
 * @ingroup line_lang
 * Port of the event half of MATLAB's `+State` package: the successor states an
 * event produces at one node, with their rates and probabilities. This is what
 * turns the enumerated state space of `state.h` into a generator.
 *
 * THE ACTIVE / PASSIVE CONVENTION. An event is ACTIVE at the node that
 * schedules it and PASSIVE at the node that receives it -- a DEP at one station
 * IS the ARV at the next. Only the active half knows a rate, so the passive
 * half returns the sentinel -1 and the generator assembly substitutes the
 * active rate. The sentinel is unambiguous because a rate is never negative.
 *
 * WHY PROBABILITIES ARE SEPARATE FROM RATES. One event can have several
 * successors: an entering job picks its service phase, a signal picks the job
 * it removes, a random-order queue picks whom to serve. The rate belongs to the
 * event and the probability to the choice, so a single (state, event) pair
 * yields a ROW of successors and the generator entry is rate * prob.
 */

#include <cmath>
#include <cstddef>
#include <limits>
#include <algorithm>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"
#include "line/api/sn/sn_patience_handles.h"
#include "line/api/mam/map_moment.h"
#include "line/lang/qn/ctmc_blocks.h"
#include "line/lang/qn/polling_info.h"
#include "line/lang/qn/rr_info.h"
#include "line/lang/qn/state.h"
#include "line/util/error.h"

namespace line {
namespace qn {

using lang::EventType;

/**
 * What one event produces at one node: the successor rows, their rates and
 * their probabilities, all three the same length.
 */
template <class T>
struct EventOutcome {
    std::vector<std::vector<T>> space;  ///< successor local state rows
    std::vector<T> rate;                ///< per-row rate, -1 on a passive half
    std::vector<T> prob;                ///< per-row probability of the choice
    /// START annotation: the 1-based classes that BEGIN or RESUME holding a
    /// server on each successor row. An instantaneous tag on the arc the row
    /// already carries, never an event of its own, so no rate, probability or
    /// state depends on it. Usually empty; kept as a list so one arc can start
    /// several jobs (a region release cascade does).
    std::vector<std::vector<std::size_t>> start;
    /// PREEMPT annotation: the 1-based classes pushed back into the buffer.
    std::vector<std::vector<std::size_t>> preempt;
    bool empty() const { return space.empty(); }
};

/**
 * Tag the successor row just appended to OUT: START_CLS begins service on it
 * and PREEMPT_CLS is displaced by it, either 0 for none. The tag vectors are
 * grown to match `space`, so only the arcs that carry a tag need to say
 * anything and every other row is an empty list.
 */
template <typename T>
inline void tag_last(EventOutcome<T>& out, std::size_t start_cls, std::size_t preempt_cls) {
    if (out.space.empty()) return;
    out.start.resize(out.space.size());
    out.preempt.resize(out.space.size());
    if (start_cls) out.start.back().push_back(start_cls);
    if (preempt_cls) out.preempt.back().push_back(preempt_cls);
}

/**
 * Bring the tag vectors up to one entry per successor, so a caller can index
 * them exactly like `space`.
 */
template <typename T>
inline void pad_tags(EventOutcome<T>& out) {
    out.start.resize(out.space.size());
    out.preempt.resize(out.space.size());
}

/**
 * Port of `State.toMarginalAggr`: the job counts of one node's state row,
 * without the per-phase detail `to_marginal` also computes.
 *
 * It is NOT simply a projection of `to_marginal`: it accepts stateful
 * non-stations (whose row is a plain per-class count ahead of the local
 * variables), and it leaves the preemptive families out of its buffer switch,
 * so for those it reports only the jobs IN SERVICE. That asymmetry is the
 * reference's, and it is load-bearing -- the arrival branch uses this to test
 * for room, where counting a preempted job twice would refuse a valid arrival.
 *
 * @param sn      the network struct
 * @param ind     NODE index (1-based), as in the reference
 * @param state_i the node's state row
 * @return (ni, nir): total jobs and jobs per class
 */
template <class T>
std::pair<T, std::vector<T>> to_marginal_aggr(const NetworkStruct<T>& sn, std::size_t ind,
                                              const std::vector<T>& state_i) {
    const std::size_t R = sn.nclasses;
    const T zero = num_traits<T>::from_int(0);
    std::vector<T> nir(R, zero);
    if (ind == 0 || ind > sn.nodes.size())
        throw InputError("to_marginal_aggr: node index is out of range");
    const NodeDef& nd = sn.nodes[ind - 1];
    const std::size_t ist = nd.station;
    const std::size_t nvar = sn.nvars_of(ind);

    // A Join of an FJ-augmented struct is a station whose row is a bare per-class
    // count: it holds jobs waiting to synchronize, with no buffer/phase split and
    // no service at all, so the station path below would read its counts as
    // buffer tags.
    if (sn.isfjaugmented && nd.nodetype == NodeType::Join && state_i.size() >= R) {
        T ni = zero;
        for (std::size_t r = 0; r < R; ++r) {
            nir[r] = state_i[state_i.size() - R + r];
            ni += nir[r];
        }
        return std::make_pair(ni, nir);
    }

    // A stateful non-station carries a per-class count ahead of its local
    // variables. A node with nothing but bookkeeping (a Router's round-robin
    // pointer) still has to report R zeros, so callers can index nir[r].
    if (ist == 0) {
        const std::size_t bufw = state_i.size() > nvar ? state_i.size() - nvar : 0;
        for (std::size_t r = 0; r < R && r < bufw; ++r) nir[r] = state_i[r];
        T ni = zero;
        for (std::size_t r = 0; r < R; ++r) ni += nir[r];
        return std::make_pair(ni, nir);
    }

    // A Source reports zero, not Inf: its jobs are external, and the EXT
    // sentinel `to_marginal` returns describes the encoding, not a count that
    // an arrival branch could compare against a capacity.
    if (nd.nodetype == NodeType::Source) return std::make_pair(zero, nir);

    // Matching (FCFM): count the class tags of the ordered (class, phase) word.
    if (sn.stations[ist - 1].sched == SchedStrategy::FCFM) {
        nir = matching::count_waiting(sn, ind, state_i);
        T ni = zero;
        for (std::size_t r = 0; r < R; ++r) ni += nir[r];
        return std::make_pair(ni, nir);
    }

    std::vector<std::size_t> K(R, 1), Ks(R, 0);
    std::size_t srvw = 0;
    for (std::size_t r = 0; r < R; ++r) {
        K[r] = sn.phasessz_of(ist, r + 1);
        Ks[r] = srvw;
        srvw += K[r];
    }
    if (state_i.size() < nvar + srvw)
        throw InputError("to_marginal_aggr: state row is narrower than its server block");
    const std::size_t srv0 = state_i.size() - nvar - srvw;

    for (std::size_t r = 0; r < R; ++r)
        for (std::size_t k = 0; k < K[r]; ++k) nir[r] += state_i[srv0 + Ks[r] + k];

    const SchedStrategy sched = sn.stations[ist - 1].sched;
    if (sched == SchedStrategy::EXT) {
        // Reached only by an EXT station that is not a Source node, since the
        // Source returns zero above. It carries the same clamp as `to_marginal`
        // and for the same reason: an exact type has no infinity, and building
        // one from a double Inf throws rather than saturating.
        const T ext = num_traits<T>::is_exact
                          ? num_traits<T>::from_double(GlobalConstants::MaxInt)
                          : num_traits<T>::from_double(
                                std::numeric_limits<double>::infinity());
        for (std::size_t r = 0; r < R; ++r) nir[r] = ext;
    } else if (state_detail::buffer_is_class_tag(sched)) {
        for (std::size_t r = 0; r < R; ++r) {
            const T tag = num_traits<T>::from_int(static_cast<long>(r + 1));
            for (std::size_t b = 0; b < srv0; ++b)
                if (state_i[b] == tag) nir[r] += num_traits<T>::from_int(1);
        }
    } else if (state_detail::buffer_is_tag_phase_pairs(sched)) {
        // Only the EVEN positions are class tags; the odd ones record the phase
        // each preempted job was interrupted in. Without this arm a preempted
        // job was invisible here and nir counted the server alone, unlike
        // `to_marginal`, which has carried the paired decode all along.
        if (srv0 > 1)
            for (std::size_t r = 0; r < R; ++r) {
                const T tag = num_traits<T>::from_int(static_cast<long>(r + 1));
                for (std::size_t b = 0; b < srv0; b += 2)
                    if (state_i[b] == tag) nir[r] += num_traits<T>::from_int(1);
            }
    } else if (state_detail::buffer_is_per_class_count(sched)) {
        for (std::size_t r = 0; r < R && r < srv0; ++r) nir[r] += state_i[r];
    } else if (sched == SchedStrategy::PAS || sched == SchedStrategy::OI) {
        // A PAS / OI row is the ORDERED JOB LIST and nothing else: entry `b` is
        // the 1-based class of the job in position b, 0 for an empty slot, which
        // is the encoding `after_event_station_pas` reads and writes. It has no
        // buffer/server split at all, so the server-block sum taken above
        // counted the LAST LIST POSITION as a phase occupancy -- it is discarded
        // here and the whole row is scanned instead.
        //
        // WITHOUT THIS BRANCH the station reports a queue length of about zero
        // while the jobs are demonstrably in it, in EVERY solver that reduces a
        // state through this function (SolverCTMC's `solver_ctmc_avg_from_pi`
        // and SolverSSA's serial analyzer both do), and the capacity filter in
        // `after_event_station_arv` compares that zero against the station's
        // bound. A wrong NUMBER, never an error.
        for (std::size_t r = 0; r < R; ++r) nir[r] = zero;
        const std::size_t w = state_i.size() > nvar ? state_i.size() - nvar : 0;
        for (std::size_t b = 0; b < w; ++b) {
            const double v = num_traits<T>::to_double(state_i[b]);
            const long tag = static_cast<long>(v + 0.5);
            if (tag >= 1 && static_cast<std::size_t>(tag) <= R)
                nir[tag - 1] += num_traits<T>::from_int(1);
        }
    }

    // A disabled class holds no jobs whatever the row says. A Place is exempt:
    // its tokens are not services, so it has no rate to be disabled.
    if (nd.nodetype != NodeType::Place)
        for (std::size_t r = 0; r < R; ++r)
            if (sn.disabled[ist - 1][r]) nir[r] = zero;

    T ni = zero;
    for (std::size_t r = 0; r < R; ++r) ni += nir[r];
    return std::make_pair(ni, nir);
}

/**
 * Port of `State.isPhysicalCapacity`: true when the bound at (ist, class) is a
 * PHYSICAL capacity rather than a state-space CUTOFF on an open class.
 *
 * The distinction decides what a refused arrival means. The producer's
 * capacity arguments have the cutoff folded in -- `solver_ssa` overwrites
 * cap/classcap with min(cutoff, physical) -- so at a cutoff boundary they read
 * finite even with no physical cap. Treating that as physical would turn a
 * state-space TRUNCATION into a self-loop loss, which reports a wrong arrival
 * rate and perturbs the sample path.
 *
 * The in-producer signal is the DROP RULE: `refreshCapacity` sets a non-WAITQ
 * rule exactly when the capacity is physical, and a cutoff-bounded open class
 * keeps the WAITQ default.
 */
template <class T>
bool is_physical_capacity(const NetworkStruct<T>& sn, std::size_t ist, std::size_t cls) {
    if (sn.droprule.size() < ist || sn.droprule[ist - 1].size() < cls) return false;
    const DropStrategy dr = sn.droprule[ist - 1][cls - 1];
    return dr != DropStrategy::WAITQ && static_cast<int>(dr) != 0;
}

/**
 * Port of `State.arrivalIsLost`: true when an arrival that finds no room is
 * LOST, false when it must BLOCK the upstream instead. Every refusal path
 * branches on this, and the two outcomes are encoded differently:
 *
 *   LOST    -> leave the state UNCHANGED, a self-loop. The event still fires,
 *              so the OFFERED job reaches the arrival-rate statistic and the
 *              loss appears as ArvR - Tput. A self-loop cancels on the
 *              generator diagonal, so it cannot move the stationary law.
 *   BLOCKED -> return NO rows. That disables the upstream departure until room
 *              frees, which is what the become-blocked edge tests for.
 *
 * The rule is the CLASS TYPE, not the drop rule: a closed network's population
 * is a defining invariant, so a closed job can never be dropped. An explicit
 * BAS/BBS/RSRD rule asks for blocking for any class.
 */
template <class T>
bool arrival_is_lost(const NetworkStruct<T>& sn, std::size_t ist, std::size_t cls) {
    if (sn.droprule.size() >= ist && sn.droprule[ist - 1].size() >= cls) {
        const DropStrategy dr = sn.droprule[ist - 1][cls - 1];
        if (dr == DropStrategy::BAS || dr == DropStrategy::BBS || dr == DropStrategy::RSRD)
            return false;  // the user asked for blocking explicitly
    }
    // The rule above sees only THIS station's declaration. Under the upstream
    // declaration form the BAS rule sits on the blocking station, not on the
    // destination where the refusal happens, so the destination side is recorded
    // separately by `refresh_bas_blocking`. Without this branch an open class
    // refused here would be declared lost, the become-blocked edge would never
    // fire, and the blocking station would behave as if its destination were
    // unbounded.
    if (sn.isbasdestination.size() >= ist && sn.isbasdestination[ist - 1].size() >= cls &&
        sn.isbasdestination[ist - 1][cls - 1])
        return false;
    // Open -> lost, closed -> blocked. This decides only what happens once the
    // arrival has already been refused, never whether it is refused.
    const double nj = sn.njobs()[cls - 1];
    return !std::isfinite(nj);
}

/** How a station's state row splits into [buffer | server | local vars]. */
template <class T>
struct RowLayout {
    std::vector<std::size_t> K;   ///< phases per class
    std::vector<std::size_t> Ks;  ///< offset of class r's phase block
    std::size_t srvw = 0;         ///< total server width
    std::size_t nvar = 0;         ///< local-variable width
    std::size_t bufw = 0;         ///< buffer width, the only discipline-dependent part
};

template <class T>
RowLayout<T> row_layout(const NetworkStruct<T>& sn, std::size_t ind, std::size_t width) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    RowLayout<T> L;
    L.K.assign(R, 1);
    L.Ks.assign(R, 0);
    for (std::size_t r = 0; r < R; ++r) {
        L.K[r] = sn.phasessz_of(ist, r + 1);
        L.Ks[r] = L.srvw;
        L.srvw += L.K[r];
    }
    L.nvar = sn.nvars_of(ind);
    if (width < L.nvar + L.srvw)
        throw InputError("after_event_station: the state row is narrower than its server block");
    L.bufw = width - L.nvar - L.srvw;
    return L;
}

/**
 * The entry-phase distribution `pie{ist}{class}`: which phase a service STARTS
 * in. This is `map_pie`, the equilibrium embedded at DEPARTURE instants, and
 * NOT `map_prob`, the time-stationary law of D0+D1 -- the two differ whenever
 * the process is not exponential (for Erlang-2, entry is [1,0] while the
 * time-stationary law is [0.5,0.5]).
 *
 * A Place has no service process, so its "phases" carry no rate; the reference
 * falls back on a uniform choice there rather than leaving the vector NaN.
 */
template <class T>
std::vector<T> entry_phase_dist(const NetworkStruct<T>& sn, std::size_t ist, std::size_t cls) {
    const std::size_t nph = sn.phases_of(ist, cls);
    const lang::Distrib<T>& d = sn.service[ist - 1][cls - 1];
    std::vector<T> pie;
    if (d.D0.rows() == nph && d.D1.rows() == nph && nph > 0 && !d.disabled) {
        mam::Map<T> m;
        m.D0 = d.D0;
        m.D1 = d.D1;
        try {
            pie = mam::map_pie(m);
        } catch (const Error&) {
            pie.clear();  // a zero-rate process has no entry law; fall back below
        }
    }
    bool ok = pie.size() == nph;
    if (ok) {
        T s = num_traits<T>::from_int(0);
        for (std::size_t k = 0; k < nph; ++k) s += pie[k];
        ok = num_traits<T>::to_double(s) > 0 && std::isfinite(num_traits<T>::to_double(s));
    }
    if (!ok) {
        pie.assign(nph, num_traits<T>::from_int(0));
        if (nph > 0) {
            const T u = T(num_traits<T>::from_int(1) / num_traits<T>::from_int(
                                                          static_cast<long>(nph)));
            for (std::size_t k = 0; k < nph; ++k) pie[k] = u;
        }
    }
    return pie;
}

/** Where node `ind` keeps its reply-block counters inside the local vars. */
struct ReplyBlockInfo {
    std::vector<std::size_t> classes;  ///< 1-based calling classes holding a block
    std::vector<std::size_t> slot;     ///< slot[r-1] = 0-based column, or npos
    std::size_t width = 0;
};

/** Defined below; the polling branches of ARV, DEP and SWITCH use these. */
template <class T>
void polling_get(const PollingInfo<T>& pi, const std::vector<T>& var, std::size_t srvclass,
                 std::size_t& pos, std::size_t& swk, long& ctr);
template <class T>
std::vector<T> polling_set(const PollingInfo<T>& pi, std::vector<T> var, std::size_t pos,
                           std::size_t swk, long ctr);
template <class T>
void polling_next(const PollingInfo<T>& pi, std::size_t pos, const std::vector<long>& nbuf,
                  std::size_t R, bool arrived, std::size_t& q, int& mode, long& budget);
template <class T>
void polling_land(const NetworkStruct<T>& sn, std::size_t ist, const PollingInfo<T>& pi,
                  std::size_t q, int mode, long budget, const std::vector<T>& buf,
                  const std::vector<T>& srv, const std::vector<T>& var, const RowLayout<T>& L,
                  std::vector<std::vector<T>>& rows, std::vector<T>& probs);

/** The outcomes of `State.pollingAdvance`: full controller rows with weights. */
template <class T>
struct PollingAdvance {
    std::vector<std::vector<long>> C;  ///< full controller vectors, width 5+R
    std::vector<int> mode;             ///< 1 visit, 2 switchover, 0 park
    std::vector<std::size_t> q;        ///< the class a visit serves
    std::vector<T> prob;
};
template <class T>
std::vector<long> polling_get_full(const PollingInfo<T>& pi, const std::vector<T>& var, std::size_t srvclass);
template <class T>
std::vector<T> polling_set_full(const PollingInfo<T>& pi, std::vector<T> var, const std::vector<long>& c);
template <class T>
PollingAdvance<T> polling_advance(const PollingInfo<T>& pi, std::vector<long> c, const std::vector<long>& nbuf,
                                  bool arrived);
template <class T>
void polling_land_all(const NetworkStruct<T>& sn, std::size_t ist, const PollingInfo<T>& pi,
                      const PollingAdvance<T>& B, const std::vector<T>& buf, const std::vector<T>& srv,
                      const std::vector<T>& var, const RowLayout<T>& L, std::vector<std::vector<T>>& rows,
                      std::vector<T>& probs, std::vector<std::size_t>& starts);

/** Defined below; the reply block subtracts held servers in the ARV branch. */
template <class T>
double reply_blocked(const NetworkStruct<T>& sn, std::size_t ind, const std::vector<T>& var);

/** Defined below; the departure branch records a server held for a reply. */
template <class T>
ReplyBlockInfo reply_block_info(const NetworkStruct<T>& sn, std::size_t ind);

/**
 * Column of the server breakdown status (1 = up, 0 = down) in a full node row.
 * It trails every local variable except the reply counters, which
 * `State.fromMarginal` appends after it, so it sits just ahead of that block.
 */
template <class T>
std::size_t breakdown_status_col(const NetworkStruct<T>& sn, std::size_t ind,
                                 const std::vector<T>& inspace) {
    return inspace.size() - 1 - reply_block_info(sn, ind).width;
}

/** Defined below; servers held for pending replies, weighted by server parallelism. */
template <class T>
double reply_held_servers(const NetworkStruct<T>& sn, std::size_t ind, const std::vector<T>& var,
                          const std::vector<double>& par);

/** Defined below; the ARV and DEP branches divert to it before any slicing. */
template <class T>
EventOutcome<T> after_event_station_pas(const NetworkStruct<T>& sn, std::size_t ind,
                                        const std::vector<T>& inspace, EventType event,
                                        std::size_t cls);

/**
 * Port of the ARV branch of `State.afterEventStation`: an arriving class-`cls`
 * job joins node `ind`, whose local state is `inspace`.
 *
 * The event is PASSIVE -- the upstream departure sets the rate -- so every row
 * returned carries the -1 sentinel. It is nevertheless the branch with the most
 * successors, because the entering job chooses its service phase, and under the
 * preemptive disciplines it also chooses which job to displace.
 *
 * ONE ROW IN, MANY ROWS OUT. The reference threads a whole matrix of input
 * rows through this handler and partitions them with logical masks
 * (`idle_srv`, `all_busy_srv`). Every caller in the CTMC and SSA paths passes a
 * single row, so those masks degenerate to a branch, which is what this port
 * writes. The successor set is identical.
 */
template <class T>
EventOutcome<T> after_event_station_arv(const NetworkStruct<T>& sn, std::size_t ind,
                                        const std::vector<T>& inspace, std::size_t cls) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const T minus_one = num_traits<T>::from_int(-1);
    EventOutcome<T> out;
    if (ist == 0) throw InputError("after_event_station_arv: node is not a station");
    const SchedStrategy sched = sn.stations[ist - 1].sched;
    // A pass-and-swap station has no buffer/server split at all, so it must be
    // diverted before any slicing happens.
    if (sched == SchedStrategy::PAS || sched == SchedStrategy::OI)
        return after_event_station_pas(sn, ind, inspace, EventType::ARV, cls);
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());

    // A Place holds a marking, not a service facility: it has no servers and no
    // phases, so an arriving token only increments the class marking. Running
    // it through the scheduling branches below would write into a phase slot
    // the row does not have, widening the state so it no longer matches the
    // enumerated space -- and the arrival would then be silently dropped.
    if (sn.nodes[ind - 1].nodetype == NodeType::Place) {
        std::vector<T> row = inspace;
        const double cap = sn.classcap[ist - 1][cls - 1];
        if (num_traits<T>::to_double(inspace[cls - 1]) < cap) {
            row[cls - 1] += one;
            out.space.push_back(row);
            out.rate.push_back(minus_one);
            out.prob.push_back(one);
        } else {
            // Place full: the arrival is blocked and lost, with no state change.
            out.space.push_back(row);
            out.rate.push_back(minus_one);
            out.prob.push_back(zero);
        }
        return out;
    }

    const std::pair<T, std::vector<T>> mg = to_marginal_aggr(sn, ind, inspace);
    const double ni = num_traits<T>::to_double(mg.first);
    const double nir_c = num_traits<T>::to_double(mg.second[cls - 1]);
    const double cap_i = sn.cap[ist - 1];
    const double ccap = sn.classcap[ist - 1][cls - 1];
    const double S = sn.stations[ist - 1].nservers;
    std::vector<T> pentry = entry_phase_dist(sn, ist, cls);
    // MAP service in pair form (`ctmc_mapc`): a start from the class memory h enters pair (h,j)
    // w.p. V(h,j); pairs starting elsewhere are unreachable, and an idle start sets h := j.
    const CtmcMapc<T>* mcA = sn.mapc_of(ist, cls);
    const std::size_t mslotA = mcA ? sn.map_var_slot(ind, cls) : 0;
    if (mcA) {
        const long hA = static_cast<long>(num_traits<T>::to_double(inspace[L.bufw + L.srvw + mslotA]));
        for (std::size_t t = 0; t < mcA->pairs.size(); ++t)
            pentry[t] = static_cast<long>(mcA->pairs[t].first) + 1 == hA
                            ? mcA->V(mcA->pairs[t].first, mcA->pairs[t].second) : zero;
        for (std::size_t t = 0; mcA->single && t < mcA->p; ++t)  // c = 1: start in the carried phase
            pentry[t] = static_cast<long>(t) + 1 == hA ? one : zero;
    }

    // Setup and delay-off (ctmc_blocks.h): a server OFF, setting up or in
    // delay-off is not an idle server; the arrival's own wake-up is applied
    // before this handler runs (`setup_arrival_variants`). Server parallelism:
    // the job starts only when nobody waits and its servers are free.
    const std::size_t setupw =
        sched == SchedStrategy::FCFS && sn.setupparam.count(ist) ? ctmc_tail_width(sn, ind) : 0;
    const std::vector<double> parA =
        sched == SchedStrategy::FCFS ? parallelism_of(sn, ind) : std::vector<double>();

    for (std::size_t kentry = 0; kentry < L.K[cls - 1]; ++kentry) {
        if (mcA && num_traits<T>::to_double(pentry[kentry]) == 0) continue;
        std::vector<T> buf(inspace.begin(), inspace.begin() + L.bufw);
        std::vector<T> srv(inspace.begin() + L.bufw, inspace.begin() + L.bufw + L.srvw);
        std::vector<T> var(inspace.begin() + L.bufw + L.srvw, inspace.end());
        std::vector<std::vector<T>> cand;  // (buf, srv, var) triples, flattened below
        std::vector<T> cand_prob;
        // START/PREEMPT tag of each candidate: the class that takes a server on
        // that row and the class it displaces, 0 for neither. Filtered with the
        // rows themselves at the capacity gate below.
        std::vector<std::size_t> cand_start, cand_preempt;

        double occ = 0;  // jobs currently in service
        for (std::size_t j = 0; j < srv.size(); ++j) occ += num_traits<T>::to_double(srv[j]);

        if (sched == SchedStrategy::EXT) {
            // A Source accepts a virtual arrival from the Sink for any open
            // class: the reservoir is unbounded, so the state does not move.
            if (!std::isfinite(sn.njobs()[cls - 1])) {
                out.space.push_back(inspace);
                out.rate.push_back(zero);
                out.prob.push_back(one);
                return out;
            }
            continue;
        }

        if (sched == SchedStrategy::PS || sched == SchedStrategy::INF ||
            sched == SchedStrategy::DPS || sched == SchedStrategy::GPS ||
            sched == SchedStrategy::PSPRIO || sched == SchedStrategy::DPSPRIO ||
            sched == SchedStrategy::GPSPRIO || sched == SchedStrategy::LPS) {
            // Every job is in service at once, so the arrival never queues.
            const std::size_t col = L.Ks[cls - 1] + kentry;
            std::size_t started = 0;
            if (num_traits<T>::to_double(srv[col]) < ccap) {
                srv[col] += one;
                started = cls;  // the job enters service at once
                cand_prob.push_back(pentry[kentry]);
            } else {
                cand_prob.push_back(zero);
            }
            std::vector<T> row = buf;
            row.insert(row.end(), srv.begin(), srv.end());
            row.insert(row.end(), var.begin(), var.end());
            cand.push_back(row);
            cand_start.push_back(started);
            cand_preempt.push_back(0);
        } else if (sched == SchedStrategy::POLLING) {
            // The CONTROLLER decides who is served, not the arrival: a job
            // joins its class buffer and waits for the server to walk to it,
            // even when the facility is idle, because the server is then in a
            // switchover. The one exception is a PARKED server, which only
            // arises with an empty station and immediate switchovers: it
            // reaches the arriving job in zero time and opens a visit at once.
            const PollingInfo<T> pinfo = polling_info(sn, ind);
            polling_require_ph(pinfo);
            std::size_t srvclass = 0;
            for (std::size_t r = 1; r <= R; ++r) {
                double tot = 0;
                for (std::size_t p = 0; p < L.K[r - 1]; ++p)
                    tot += num_traits<T>::to_double(srv[L.Ks[r - 1] + p]);
                if (tot > 0) { srvclass = r; break; }
            }
            const std::vector<long> cA = polling_get_full(pinfo, var, srvclass);
            if (srvclass == 0 && cA[1] == 0) {
                // Parked. In a fixed visit order the walk resolves to a visit
                // on the arriving class; under a load-dependent order the
                // server waits at the buffer it left, so the job may instead
                // wait for the switchover out of that buffer.
                std::vector<long> nbuf(R, 0);
                for (std::size_t r = 0; r < R && r < L.bufw; ++r)
                    nbuf[r] = static_cast<long>(num_traits<T>::to_double(buf[r]));
                nbuf[cls - 1] += 1;
                const PollingAdvance<T> BA = polling_advance(pinfo, cA, nbuf, true);
                for (std::size_t b = 0; b < BA.mode.size(); ++b) {
                    std::vector<T> bufA = buf, srvA = srv;
                    if (BA.mode[b] == 1) {
                        srvA[L.Ks[cls - 1] + kentry] += one;
                        cand_start.push_back(cls);  // a parked server takes it at once
                    } else {
                        bufA[cls - 1] += one;
                        cand_start.push_back(0);
                    }
                    const std::vector<T> varA = polling_set_full(pinfo, var, BA.C[b]);
                    cand_preempt.push_back(0);
                    cand_prob.push_back(T(pentry[kentry] * BA.prob[b]));
                    std::vector<T> row = bufA;
                    row.insert(row.end(), srvA.begin(), srvA.end());
                    row.insert(row.end(), varA.begin(), varA.end());
                    cand.push_back(row);
                }
            } else {
                buf[cls - 1] += one;
                cand_start.push_back(0);
                cand_preempt.push_back(0);
                cand_prob.push_back(pentry[kentry]);
                std::vector<T> row = buf;
                row.insert(row.end(), srv.begin(), srv.end());
                row.insert(row.end(), var.begin(), var.end());
                cand.push_back(row);
            }
        } else if (sched == SchedStrategy::SIRO || sched == SchedStrategy::SEPT ||
                   sched == SchedStrategy::LEPT) {
            // Test the SERVER occupancy, not the total count: the two agree in
            // work-conserving states, but an immediate-feedback self-loop
            // transiently leaves an idle server with a non-empty buffer, and
            // the fed-back job must re-enter the vacated server.
            if (occ < S) {
                srv[L.Ks[cls - 1] + kentry] += one;
                cand_start.push_back(cls);
            } else {
                buf[cls - 1] += one;
                cand_start.push_back(0);
            }
            cand_preempt.push_back(0);
            cand_prob.push_back(pentry[kentry]);
            std::vector<T> row = buf;
            row.insert(row.end(), srv.begin(), srv.end());
            row.insert(row.end(), var.begin(), var.end());
            cand.push_back(row);
        } else if (state_detail::buffer_is_class_tag(sched)) {
            // ORDERED BUFFER. An idle server takes the job; otherwise it goes
            // to the first empty slot, and if there is none the arrival is
            // refused -- which is a LOSS or a BLOCK, never a silent drop.
            // Servers held for a pending REPLY are NOT available to an
            // arriving job, so a job may already have to wait while the raw
            // occupancy is below the server count. Zero for every model
            // without reply signals.
            double seff = S - reply_blocked(sn, ind, var);
            for (std::size_t k = 0; k < setupw && k < var.size(); ++k)
                seff -= num_traits<T>::to_double(var[var.size() - setupw + k]);
            if (!parA.empty()) {
                // python `parallel_seff`: one more than the jobs in service when
                // the job may start, the jobs in service otherwise
                double busy = 0;
                for (std::size_t r = 0; r < R; ++r)
                    for (std::size_t k = 0; k < L.K[r]; ++k)
                        busy += parA[r] * num_traits<T>::to_double(srv[L.Ks[r] + k]);
                bool waiting = false;
                for (std::size_t b = 0; b < L.bufw && !waiting; ++b)
                    waiting = num_traits<T>::to_double(buf[b]) > 0;
                // servers held by pending synchronous calls, n_r per call
                const double held = reply_held_servers(sn, ind, var, parA);
                const bool fits = busy + held + parA[cls - 1] <= S;
                seff = (fits && !waiting) ? occ + 1 : occ;
            }
            if (occ < seff) {
                srv[L.Ks[cls - 1] + kentry] += one;
                if (mcA && !mcA->single)
                    var[mslotA] = num_traits<T>::from_int(static_cast<long>(mcA->pairs[kentry].second + 1));
                std::vector<T> row = buf;
                row.insert(row.end(), srv.begin(), srv.end());
                row.insert(row.end(), var.begin(), var.end());
                cand.push_back(row);
                cand_prob.push_back(pentry[kentry]);
                cand_start.push_back(cls);
                cand_preempt.push_back(0);
            } else {
                std::size_t slot = 0;  // 1-based index of the LAST empty slot
                for (std::size_t b = 0; b < L.bufw; ++b)
                    if (num_traits<T>::to_double(buf[b]) == 0) slot = b + 1;
                // A structurally free column is not enough: the CAPACITY must
                // also permit the placement. Gating on the capacity only for a
                // PHYSICAL bound keeps a state-space cutoff a truncation --
                // firing the gate at a cutoff would turn it into a self-loop.
                const bool has_room = is_physical_capacity(sn, ist, cls)
                                          ? (ni < cap_i && nir_c < ccap)
                                          : true;
                if (slot > 0 && has_room) {
                    buf[slot - 1] = num_traits<T>::from_int(static_cast<long>(cls));
                    if (sched == SchedStrategy::LCFSPRIO) {
                        // Keep the buffer priority-canonical (from_marginal): the job moves right past every waiting
                        // job of a strictly less urgent level, landing at the tail of its own level (MATLAB
                        // afterEventStation). The order ACROSS levels is never read by an LCFSPRIO server.
                        const int pc = sn.classes[cls - 1].prio;
                        for (std::size_t c = slot - 1; c + 1 < L.bufw; ++c) {
                            const double nb = num_traits<T>::to_double(buf[c + 1]);
                            if (!(nb > 0) || sn.classes[static_cast<std::size_t>(nb) - 1].prio <= pc) break;
                            buf[c] = buf[c + 1];
                            buf[c + 1] = num_traits<T>::from_int(static_cast<long>(cls));
                        }
                    }
                    std::vector<T> row = buf;
                    row.insert(row.end(), srv.begin(), srv.end());
                    row.insert(row.end(), var.begin(), var.end());
                    cand.push_back(row);
                    cand_prob.push_back(pentry[kentry]);
                    cand_start.push_back(0);  // the job waits in the buffer
                    cand_preempt.push_back(0);
                } else if (arrival_is_lost(sn, ist, cls) &&
                           is_physical_capacity(sn, ist, cls)) {
                    // LOST: keep the row unchanged, so the event still fires
                    // and the OFFERED job reaches the arrival-rate statistic.
                    // A self-loop cancels on the generator diagonal, so the
                    // stationary law cannot move.
                    //
                    // ONLY A DECLARED BUFFER MAY LOSE A JOB. `slot == 0` also
                    // fires when the row is merely as wide as the STATE-SPACE
                    // CUTOFF let it be, and there the reference emits no
                    // successor at all -- the state above the cutoff is absent,
                    // not refused. Emitting the self-loop there costs nothing on
                    // the generator (the diagonal absorbs it) and everything on
                    // the RATES, which count the loop as a departure of the
                    // upstream Source: on mqn_multiserver_fcfs 20 such loops
                    // moved Source Tput from 0.24763 to 0.26040, an arrival rate
                    // no job ever carried, and left ArvR above Tput at a station
                    // that drops nothing. `has_room` above already draws exactly
                    // this line for the capacity test.
                    cand.push_back(inspace);
                    cand_prob.push_back(pentry[kentry]);
                    cand_start.push_back(0);  // the job is lost: it starts nothing
                    cand_preempt.push_back(0);
                }
                // BLOCKED: emit nothing, which disables the upstream departure
                // until room frees. That absence is what the become-blocked
                // edge tests for.
            }
        } else if (state_detail::buffer_is_tag_phase_pairs(sched)) {
            // PREEMPTIVE FAMILY. The buffer holds [class, phase] pairs, because
            // a displaced job must remember where it was interrupted. An idle
            // server simply takes the arrival; a busy one forces a CHOICE of
            // victim, so the event has one successor per (class, phase) in
            // service, weighted by that server's share of the occupancy.
            if (occ < S) {
                srv[L.Ks[cls - 1] + kentry] += one;
                std::vector<T> row = buf;
                row.insert(row.end(), srv.begin(), srv.end());
                row.insert(row.end(), var.begin(), var.end());
                cand.push_back(row);
                cand_prob.push_back(pentry[kentry]);
                cand_start.push_back(cls);
                cand_preempt.push_back(0);
            } else {
                // Priority-awareness is a property of the DECLARED policy, never
                // of the data: inferring it from the class priorities turned
                // plain LCFSPR/FCFSPR into something that is neither the base
                // policy nor the PRIO variant.
                const bool prio_aware = sched == SchedStrategy::FCFSPRPRIO ||
                                        sched == SchedStrategy::FCFSPIPRIO ||
                                        sched == SchedStrategy::LCFSPRPRIO ||
                                        sched == SchedStrategy::LCFSPIPRIO;
                const bool lcfs_family = sched == SchedStrategy::LCFSPRPRIO ||
                                         sched == SchedStrategy::LCFSPIPRIO;
                // FCFS-PR/PI: an ARRIVAL NEVER PREEMPTS. The base discipline
                // serves in arrival order, and the PLAIN variants read no
                // priorities at all, so every class sits in ONE group and the
                // arrival can only wait; preemption belongs to the PRIO variants
                // and only ACROSS groups. LCFS-PR/PI is the opposite case, keeping
                // the NEWEST job in service, so there a plain arrival always
                // preempts. Letting plain FCFSPR/FCFSPI preempt made them LCFS-PR
                // by another name: invisible on an exponential single-chain queue,
                // whose queue-length process is the same either way, and wrong
                // wherever WHICH job holds the server matters -- a fork-join, where
                // the sibling that completes decides when the Join fires, or any
                // phase-type service, where the interrupted phase is carried.
                const bool fcfs_never_preempts = sched == SchedStrategy::FCFSPR ||
                                                 sched == SchedStrategy::FCFSPI;
                // PR resumes the victim in the phase it held; PI restarts it
                // from the entry phase. That single value is the whole
                // difference between the two families in this branch.
                const bool resume = sched == SchedStrategy::LCFSPR ||
                                    sched == SchedStrategy::LCFSPRPRIO ||
                                    sched == SchedStrategy::FCFSPR ||
                                    sched == SchedStrategy::FCFSPRPRIO;
                bool can_preempt_any = false;
                for (std::size_t cp = 1; cp <= R && !fcfs_never_preempts; ++cp) {
                    if (prio_aware) {
                        // Across priority groups a strictly higher-priority
                        // arrival preempts. WITHIN a group the base discipline
                        // decides: LCFS-PR keeps the NEWEST job in service, so
                        // an equal-priority arrival preempts; FCFS-PR never
                        // lets an arrival preempt.
                        const int pa = sn.classes[cls - 1].prio;
                        const int pv = sn.classes[cp - 1].prio;
                        if (lcfs_family ? (pa > pv) : (pa >= pv)) continue;
                    }
                    for (std::size_t pp = 0; pp < L.K[cp - 1]; ++pp) {
                        const std::size_t vcol = L.Ks[cp - 1] + pp;
                        const double busy = num_traits<T>::to_double(srv[vcol]);
                        if (busy <= 0) continue;
                        can_preempt_any = true;
                        std::vector<T> b2 = buf, s2 = srv;
                        s2[vcol] -= one;
                        s2[L.Ks[cls - 1] + kentry] += one;
                        // Rightmost empty PAIR, which is where a displaced job
                        // is stored; the class column is one left of the zero
                        // the scan finds.
                        std::size_t slot = 0;
                        for (std::size_t b = 0; b < L.bufw; ++b)
                            if (num_traits<T>::to_double(b2[b]) == 0) slot = b;
                        if (slot == 0) continue;  // no room to hold the victim
                        b2[slot - 1] = num_traits<T>::from_int(static_cast<long>(cp));
                        b2[slot] = resume ? num_traits<T>::from_int(static_cast<long>(pp + 1))
                                          : one;
                        std::vector<T> row = b2;
                        row.insert(row.end(), s2.begin(), s2.end());
                        row.insert(row.end(), var.begin(), var.end());
                        cand.push_back(row);
                        // the displaced job leaves the server and the arriving
                        // one takes it, on the same arc
                        cand_start.push_back(cls);
                        cand_preempt.push_back(cp);
                        // The victim is drawn uniformly among the jobs in
                        // service, so its share of the occupancy weights the
                        // successor.
                        cand_prob.push_back(T(pentry[kentry] * num_traits<T>::from_double(busy / occ)));
                    }
                }
                // Every busy server holds a job this arrival may not displace,
                // so the job WAITS instead. Without this the loop above emits
                // nothing, the arrival transition does not exist at all, and
                // the class can never enter a busy station -- its queue is
                // then silently understated. It is stored as a (class, entry
                // phase) pair exactly as a preempted job is, so promotion
                // resumes it from that phase.
                if ((prio_aware || fcfs_never_preempts) && !can_preempt_any) {
                    std::size_t slot = 0;
                    for (std::size_t b = 0; b < L.bufw; ++b)
                        if (num_traits<T>::to_double(buf[b]) == 0) slot = b;
                    if (slot > 0) {
                        std::vector<T> b2 = buf;
                        b2[slot - 1] = num_traits<T>::from_int(static_cast<long>(cls));
                        b2[slot] = num_traits<T>::from_int(static_cast<long>(kentry + 1));
                        std::vector<T> row = b2;
                        row.insert(row.end(), srv.begin(), srv.end());
                        row.insert(row.end(), var.begin(), var.end());
                        cand.push_back(row);
                        cand_prob.push_back(pentry[kentry]);
                        cand_start.push_back(0);  // it preempts nothing and waits
                        cand_preempt.push_back(0);
                    }
                }
            }
        } else {
            throw UnsupportedError(ErrorKind{"SchedStrategy"},
                std::string("after_event_station_arv: the ") + lang::sched_to_text(sched) +
                " discipline is not ported yet");
        }

        // The capacity filter of the reference: drop any successor that would
        // exceed the station or class bound.
        for (std::size_t c = 0; c < cand.size(); ++c) {
            const std::pair<T, std::vector<T>> og = to_marginal_aggr(sn, ind, cand[c]);
            if (num_traits<T>::to_double(og.second[cls - 1]) > ccap) continue;
            if (num_traits<T>::to_double(og.first) > cap_i) continue;
            out.space.push_back(cand[c]);
            out.rate.push_back(minus_one);
            out.prob.push_back(cand_prob[c]);
            // the capacity gate drops rows, so the tags are attached here
            tag_last(out, c < cand_start.size() ? cand_start[c] : 0,
                     c < cand_preempt.size() ? cand_preempt[c] : 0);
        }
    }
    pad_tags(out);
    return out;
}

/**
 * `sn.mu` and `sn.phi` for one (station, class), derived as MATLAB's
 * `Markovian.getMu` / `getPhi` derive them from the (D0, D1) pair:
 *
 *   mu(k)  = -D0(k,k)                  total exit rate of phase k
 *   phi(k) = sum_j D1(k,j) / -D0(k,k)  probability the exit COMPLETES service
 *
 * so mu*phi is the departure rate and mu*(1-phi) the phase-advance rate. An
 * Immediate process has D0(1,1) = 0 and takes phi = 1, since every exit of a
 * zero-duration service is a completion.
 */
template <class T>
std::pair<std::vector<T>, std::vector<T>> phase_rates(const NetworkStruct<T>& sn,
                                                      std::size_t ist, std::size_t cls) {
    const lang::Distrib<T>& d = sn.service[ist - 1][cls - 1];
    const std::size_t n = sn.phases_of(ist, cls);
    std::vector<T> mu(n, num_traits<T>::from_int(0)), phi(n, num_traits<T>::from_int(1));
    if (d.D0.rows() != n || d.D1.rows() != n) return std::make_pair(mu, phi);
    for (std::size_t k = 0; k < n; ++k) {
        const T dk = T(-d.D0(k, k));
        mu[k] = dk;
        if (num_traits<T>::to_double(dk) == 0) {
            phi[k] = num_traits<T>::from_int(1);  // Immediate: every exit completes
            continue;
        }
        T s = num_traits<T>::from_int(0);
        for (std::size_t j = 0; j < n; ++j) s += d.D1(k, j);
        phi[k] = T(s / dk);
    }
    return std::make_pair(mu, phi);
}

/** The limited-load-dependent multiplier at population `n`, 1 when unset. */
template <class T>
T lld_factor(const NetworkStruct<T>& sn, std::size_t ist, double n) {
    const std::vector<T>& s = sn.stations[ist - 1].lldscaling;
    if (s.empty()) return num_traits<T>::from_int(1);
    // Beyond the declared levels the scaling holds at its last value, which is
    // what "limited" load-dependence means: the curve is flat past the limit.
    if (!std::isfinite(n) || n >= static_cast<double>(s.size())) return s.back();
    if (n < 1) return num_traits<T>::from_int(1);
    return s[static_cast<std::size_t>(n) - 1];
}

/**
 * Port of `State.cdclassfactor`: the class-dependence multiplier of a class-`cls`
 * rate at the per-class population `nir`.
 *
 * `cdscaling` maps a 1 x R population vector to the R dimensionless scalings
 * beta_r(n); the component of the class whose service is firing is the factor.
 * A handle returning a SCALAR is the neutral case and yields 1 for every class,
 * which is why the read is clamped to the vector's last entry rather than
 * indexed blindly -- the reference's `v(min(class, numel(v)))`.
 *
 * `jdscaling` is folded in multiplicatively here, exactly as
 * `State.afterEventInit` folds eta_i into the effective per-station handle.
 * Doing it at the point of use rather than by rewriting the struct keeps the two
 * fields distinguishable for the product-form tests elsewhere.
 */
template <class T>
T cd_factor(const NetworkStruct<T>& sn, std::size_t ist, const std::vector<T>& nir,
            std::size_t cls) {
    const T one = num_traits<T>::from_int(1);
    const Station<T>& st = sn.stations[ist - 1];
    if (!st.cdscaling && !st.jdscaling) return one;
    T f = one;
    const CdScaling<T>* handles[2] = {&st.cdscaling, &st.jdscaling};
    for (std::size_t h = 0; h < 2; ++h) {
        const CdScaling<T>& fun = *handles[h];
        if (!fun) continue;
        const std::vector<T> v = fun(nir);
        if (v.empty())
            throw InputError(
                "cd_factor: the class-dependence map returned an empty scaling vector");
        f = T(f * v[std::min(cls, v.size()) - 1]);
    }
    return f;
}

/**
 * The population the *PRIO disciplines actually share the server among.
 *
 * While every job fits in a server nobody is waiting and precedence is moot, so
 * this is the plain marginal. Once the station saturates only the MOST URGENT
 * group present is served (a LOWER `classprio` value is more urgent in LINE),
 * and both the share and the load-dependent lookup are taken over that group
 * alone -- `nirprio` / `niprio` in `State.afterEventStation`.
 */
template <class T>
struct PrioPop {
    std::vector<T> nir;      ///< `nirprio` when masked, the plain marginal otherwise
    double ni = 0;           ///< `niprio` when masked, the plain total otherwise
    bool masked = false;     ///< whether the saturated-station mask was applied
    bool served = true;      ///< false when `cls` is not in the most urgent group
};

/** Compute the *PRIO effective population; a no-op for every other discipline. */
template <class T>
PrioPop<T> prio_pop(const NetworkStruct<T>& sn, std::size_t ist, const Marginal<T>& m,
                    std::size_t cls, double ni, double S) {
    const std::size_t R = sn.nclasses;
    const SchedStrategy sched = sn.stations[ist - 1].sched;
    PrioPop<T> p;
    p.nir = m.nir;
    p.ni = ni;
    const bool prio_aware = sched == SchedStrategy::PSPRIO ||
                            sched == SchedStrategy::DPSPRIO ||
                            sched == SchedStrategy::GPSPRIO;
    if (!prio_aware || ni <= S) return p;
    double best = std::numeric_limits<double>::infinity();
    for (std::size_t r = 0; r < R; ++r)
        if (num_traits<T>::to_double(m.nir[r]) > 0)
            best = std::min(best, static_cast<double>(sn.classes[r].prio));
    if (static_cast<double>(sn.classes[cls - 1].prio) != best) {
        p.served = false;
        return p;
    }
    p.masked = true;
    p.ni = 0;
    for (std::size_t r = 0; r < R; ++r) {
        if (static_cast<double>(sn.classes[r].prio) != best)
            p.nir[r] = num_traits<T>::from_int(0);
        p.ni += num_traits<T>::to_double(p.nir[r]);
    }
    return p;
}

/** Defined below; DEP and PHASE must share one definition of the share. */
template <class T>
T service_share(const NetworkStruct<T>& sn, std::size_t ist, const Marginal<T>& m,
                std::size_t cls, double ni, double S);

/**
 * Port of the DEP branch of `State.afterEventStation`: a class-`cls` job
 * completes service at station `ind`.
 *
 * This is the ACTIVE half, so unlike ARV it carries real rates, and the rate is
 * where the disciplines actually differ -- the state update is nearly the same
 * for all of them. Two rate conventions appear, and they are not
 * interchangeable:
 *
 *   mu(k)*phi(k)*kir  -- the processor-sharing family, where the completion
 *                        rate is the phase rate times the share of the server
 *   D1(k,kdest)*kir   -- the FCFS family, where the MAP matrix already encodes
 *                        both the completion and the phase the NEXT service
 *                        starts in, so the destination phase is enumerated
 */
template <class T>
EventOutcome<T> after_event_station_dep(const NetworkStruct<T>& sn, std::size_t ind,
                                        const std::vector<T>& inspace, std::size_t cls,
                                        bool no_promote = false) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    EventOutcome<T> out;
    if (ist == 0) throw InputError("after_event_station_dep: node is not a station");
    const SchedStrategy sched = sn.stations[ist - 1].sched;
    if (sched == SchedStrategy::PAS || sched == SchedStrategy::OI)
        return after_event_station_pas(sn, ind, inspace, EventType::DEP, cls);
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());
    const double S = sn.stations[ist - 1].nservers;

    std::vector<std::size_t> ph(R, 1), shift(R, 0);
    for (std::size_t r = 0; r < R; ++r) {
        ph[r] = L.K[r];
        shift[r] = L.Ks[r];
    }
    // THE MARK OF A MARKED (MMAP) SOURCE CLASS, and the class whose phase block
    // its departures actually read. All marks share ONE modulating chain, held
    // in the CARRIER's block (mark 1); a later mark owns a single always-zero
    // column (`phasessz_of`), so reading its own block would find no token and
    // the class would never emit. `markof == 0` leaves every other station and
    // every unmarked class on `cls`, exactly as before.
    const std::size_t markof = sched == SchedStrategy::EXT ? sn.markidx_of(ist, cls) : 0;
    std::size_t phcls = cls;
    if (markof > 0) {
        const std::size_t carrier = sn.mark_carrier_of(ist);
        if (carrier >= 1 && carrier <= R) phcls = carrier;
    }

    const Marginal<T> m = to_marginal(sn, ist, inspace, ph, shift, L.nvar);
    if (num_traits<T>::to_double(m.sir[phcls - 1]) <= 0) return out;  // nothing to depart

    const std::pair<std::vector<T>, std::vector<T>> mp = phase_rates(sn, ist, cls);
    const std::vector<T>& mu = mp.first;
    const std::vector<T>& phi = mp.second;
    const lang::Distrib<T>& d = sn.service[ist - 1][cls - 1];

    double ni = 0;
    for (std::size_t r = 0; r < R; ++r) ni += num_traits<T>::to_double(m.nir[r]);
    // Both dependence factors multiply every rate this branch emits, so they are
    // folded into ONE scalar named `lld` for the arithmetic below. Their
    // ARGUMENTS differ at a saturated *PRIO station, and the reference is not
    // uniform about it: the load-dependent lookup takes the priority-masked
    // total `niprio` for all three *PRIO disciplines, while the class-dependence
    // handle takes the masked vector `nirprio` only for DPSPRIO and GPSPRIO and
    // the plain marginal for PSPRIO (afterEventStation.m:709-711 vs :746-748 and
    // :808-810). That asymmetry is reproduced rather than smoothed: smoothing it
    // would move every reported metric on a model that has both.
    const PrioPop<T> pp = prio_pop(sn, ist, m, cls, ni, S);
    const bool cd_takes_prio =
        pp.masked && (sched == SchedStrategy::DPSPRIO || sched == SchedStrategy::GPSPRIO);
    const T lld = T(lld_factor(sn, ist, pp.ni) *
                    cd_factor(sn, ist, cd_takes_prio ? pp.nir : m.nir, cls));

    // A retrial station does NOT promote from the orbit on completion: an
    // orbiting job re-enters only through a RETRY at the retrial rate. The
    // same suppression serves an immediate-feedback self-loop, where the
    // departing job holds the server for its own re-arrival.
    bool suppress_promote = no_promote;
    {
        const typename std::map<std::size_t, RetrialParam<T>>::const_iterator rit =
            sn.retrialparam.find(ist);
        if (rit != sn.retrialparam.end())
            for (std::size_t r = 0; r < rit->second.retrial_proc.size(); ++r)
                if (!rit->second.retrial_proc[r].disabled) { suppress_promote = true; break; }
    }

    for (std::size_t k = 0; k < L.K[phcls - 1]; ++k) {
        std::vector<T> buf(inspace.begin(), inspace.begin() + L.bufw);
        std::vector<T> srv(inspace.begin() + L.bufw, inspace.begin() + L.bufw + L.srvw);
        std::vector<T> var(inspace.begin() + L.bufw + L.srvw, inspace.end());
        const std::size_t col = L.Ks[phcls - 1] + k;
        if (num_traits<T>::to_double(srv[col]) <= 0) continue;
        const T kir = m.kir[phcls - 1][k];

        if (sched == SchedStrategy::EXT) {
            // A Source EMITS an arrival. Its reservoir is unbounded, so no job
            // count changes; what moves is the MODULATING PHASE, from k to
            // kentry at rate D1(k, kentry). For an exponential source that is
            // the single entry lambda and the state is unchanged, which is why
            // the arrival stream is memoryless; for a MAP it is exactly the
            // correlation the source is there to produce.
            if (!std::isfinite(sn.njobs()[cls - 1])) {
                // THE MARK'S OWN BLOCK, not the aggregate. `d.D1` is the sum
                // over marks, so reading it for a marked class gives every one
                // of them the WHOLE stream: two read classes off one MMAP each
                // arrived at the full 2.5/s instead of the 1.9 and 0.6 their
                // blocks carry, doubling the offered load and erasing the
                // popularity difference the marks exist to express.
                const Matrix<T>& D1k =
                    markof > 0 && markof <= d.Dmark.size() ? d.Dmark[markof - 1] : d.D1;
                for (std::size_t ke = 0; ke < L.K[phcls - 1]; ++ke) {
                    const T arv = D1k(k, ke);
                    // ZERO is the only entry skipped. A matrix-exponential
                    // arrival process (the CME surrogate of a Gamma or Uniform
                    // source) carries NEGATIVE D1 entries that belong to the
                    // balance equations; dropping them inflates the arrival
                    // rate. For a MAP every entry is nonnegative, so nothing
                    // changes there. See _kb/07-cross-language-parity.md.
                    if (num_traits<T>::to_double(arv) == 0) continue;
                    std::vector<T> row = inspace;
                    row[L.bufw + L.Ks[phcls - 1] + k] -= one;
                    row[L.bufw + L.Ks[phcls - 1] + ke] += one;
                    out.space.push_back(row);
                    out.rate.push_back(T(lld * arv));
                    out.prob.push_back(one);
                }
            }
        } else if (sched == SchedStrategy::INF || sched == SchedStrategy::PS ||
            sched == SchedStrategy::LPS || sched == SchedStrategy::DPS ||
            sched == SchedStrategy::GPS || sched == SchedStrategy::PSPRIO ||
            sched == SchedStrategy::DPSPRIO || sched == SchedStrategy::GPSPRIO) {
            srv[col] -= one;
            // The same share PHASE uses: a completion and an internal phase
            // advance are driven by the identical fraction of the server, so
            // they must never be computed two different ways.
            const T rate = T(mu[k] * phi[k] * kir * service_share(sn, ist, m, cls, ni, S));
            std::vector<T> row = buf;
            row.insert(row.end(), srv.begin(), srv.end());
            row.insert(row.end(), var.begin(), var.end());
            out.space.push_back(row);
            out.rate.push_back(T(lld * rate));
            out.prob.push_back(one);
        } else if (state_detail::buffer_is_class_tag(sched) && sched != SchedStrategy::FCFS) {
            // HOL, LCFS and LCFSPRIO share FCFS's ordered buffer but NOT its
            // rate convention: the completion rate is mu*phi*kir, summed over
            // destination phases rather than enumerated. What separates the
            // three is only WHICH waiting job is promoted.
            const bool has_waiting = ni > S && !suppress_promote;
            const T rate = T(mu[k] * phi[k] * kir);
            srv[col] -= one;
            if (!has_waiting) {
                std::vector<T> row = buf;
                row.insert(row.end(), srv.begin(), srv.end());
                row.insert(row.end(), var.begin(), var.end());
                out.space.push_back(row);
                out.rate.push_back(T(lld * rate));
                out.prob.push_back(one);
                continue;
            }
            // Position of the job that starts service, 0-based; L.bufw = none.
            std::size_t pos = L.bufw;
            if (sched == SchedStrategy::LCFS) {
                // Plain LCFS is NOT priority-aware: it always promotes the most
                // recent arrival. Arrivals fill the rightmost empty slot, so
                // the newest job is the FIRST nonzero column. Branching here on
                // the class priorities would silently turn every LCFS station
                // with distinct priorities into an LCFSPRIO one.
                for (std::size_t b = 0; b < L.bufw; ++b)
                    if (num_traits<T>::to_double(buf[b]) != 0) { pos = b; break; }
            } else {
                // HOL and LCFSPRIO serve the highest-priority waiting group
                // first; in LINE a LOWER classprio value is more urgent. Within
                // the group HOL takes the oldest job (rightmost) and LCFSPRIO
                // the newest (leftmost), which is how each relates to its
                // non-priority base discipline.
                double best = std::numeric_limits<double>::infinity();
                for (std::size_t b = 0; b < L.bufw; ++b) {
                    const double v = num_traits<T>::to_double(buf[b]);
                    if (v <= 0) continue;
                    const double p = sn.classes[static_cast<std::size_t>(v) - 1].prio;
                    if (p < best) best = p;
                }
                if (std::isfinite(best))
                    for (std::size_t b = 0; b < L.bufw; ++b) {
                        const double v = num_traits<T>::to_double(buf[b]);
                        if (v <= 0) continue;
                        if (sn.classes[static_cast<std::size_t>(v) - 1].prio != best) continue;
                        pos = b;
                        if (sched == SchedStrategy::LCFSPRIO) break;  // leftmost
                    }
            }
            if (pos == L.bufw) continue;
            const std::size_t hc = static_cast<std::size_t>(num_traits<T>::to_double(buf[pos]));
            std::vector<T> b2 = buf;
            if (sched == SchedStrategy::LCFS) {
                // LCFS clears the slot IN PLACE, leaving a hole; the next
                // arrival refills it, since arrivals seek the rightmost empty
                // slot. The priority variants instead close the gap.
                b2[pos] = zero;
            } else {
                for (std::size_t b = pos; b > 0; --b) b2[b] = b2[b - 1];
                b2[0] = zero;
            }
            const std::vector<T> pentry = entry_phase_dist(sn, ist, hc);
            for (std::size_t ke = 0; ke < L.K[hc - 1]; ++ke) {
                std::vector<T> s3 = srv;
                s3[L.Ks[hc - 1] + ke] += one;
                std::vector<T> row = b2;
                row.insert(row.end(), s3.begin(), s3.end());
                row.insert(row.end(), var.begin(), var.end());
                out.space.push_back(row);
                out.rate.push_back(T(lld * rate * pentry[ke]));
                out.prob.push_back(one);
                tag_last(out, hc, 0);  // the promoted job takes the freed server
            }
        } else if (state_detail::buffer_is_class_tag(sched)) {
            // FCFS. D1(k, kdest) is the completion rate that leaves the process
            // in phase kdest, so the destination phase has to be enumerated
            // rather than summed away.
            //
            // A synchronous call: this departing job KEEPS its server until its
            // REPLY returns here, so the server is not handed to a waiting job;
            // it is recorded as held in the reply block instead. Servers already
            // held that way are likewise unavailable, so a job can be waiting
            // while the raw occupancy is below the server count.
            std::vector<T> var2 = var;
            bool holds_reply = false;
            if (sn.replyblock.size() >= ind && sn.replyblock[ind - 1].size() >= cls &&
                sn.replyblock[ind - 1][cls - 1]) {
                const ReplyBlockInfo ri = reply_block_info(sn, ind);
                const std::size_t sl = ri.slot[cls - 1];
                if (sl != static_cast<std::size_t>(-1) && sl < var2.size()) {
                    var2[sl] += one;
                    holds_reply = true;
                }
            }
            const double nb = reply_blocked(sn, ind, var);
            // At a setup/delay-off station servers may be OFF or setting up while
            // jobs wait, so the count test does not say whether a job waits; the
            // buffer does, and the freed (ACTIVE) server takes its head.
            bool waiting_now = ni > (S - nb);
            if (sched == SchedStrategy::FCFS && sn.setupparam.count(ist) && ctmc_tail_width(sn, ind) > 0)
                waiting_now = L.bufw > 0 && num_traits<T>::to_double(buf[L.bufw - 1]) > 0;
            const bool has_waiting = waiting_now && !suppress_promote && !holds_reply;
            // Pair form: the completion rate is done(k) and the class memory is left as it is. A single
            // server instead records the phase kd the completion leaves the MAP in.
            const CtmcMapc<T>* mcD = sn.mapc_of(ist, cls);
            const bool pairD = mcD && !mcD->single;
            const std::size_t mslotD = mcD ? sn.map_var_slot(ind, cls) : 0;
            const std::vector<T> var2_in = var2;
            for (std::size_t kd = 0; kd < L.K[cls - 1]; ++kd) {
                if (pairD && kd > 0) break;
                const T rate = pairD ? T(mcD->done[k] * kir) : T(d.D1(k, kd) * kir);
                var2 = var2_in;
                if (mcD && mcD->single) var2[mslotD] = num_traits<T>::from_int(static_cast<long>(kd + 1));
                std::vector<T> s2 = srv;
                s2[col] -= one;
                if (!has_waiting) {
                    std::vector<T> row = buf;
                    row.insert(row.end(), s2.begin(), s2.end());
                    row.insert(row.end(), var2.begin(), var2.end());
                    out.space.push_back(row);
                    out.rate.push_back(T(lld * rate));
                    out.prob.push_back(one);
                    continue;
                }
                // Promote the head of the buffer. The head is the LAST column:
                // the buffer shifts RIGHT as jobs join, so the oldest job sits
                // at the end -- which is what makes the discipline first-come.
                const double headv = num_traits<T>::to_double(buf[L.bufw - 1]);
                if (headv <= 0) continue;
                const std::size_t hc = static_cast<std::size_t>(headv);
                std::vector<T> b2(L.bufw, zero);
                for (std::size_t b = 1; b < L.bufw; ++b) b2[b] = buf[b - 1];
                std::vector<T> pentry = entry_phase_dist(sn, ist, hc);
                // Pair form of the promoted class: it starts from its memory h, as in ARV.
                const CtmcMapc<T>* mcP = sn.mapc_of(ist, hc);
                const std::size_t mslotP = mcP ? sn.map_var_slot(ind, hc) : 0;
                if (mcP) {
                    const long hP = static_cast<long>(num_traits<T>::to_double(var2[mslotP]));
                    for (std::size_t t = 0; t < mcP->pairs.size(); ++t)
                        pentry[t] = static_cast<long>(mcP->pairs[t].first) + 1 == hP
                                        ? mcP->V(mcP->pairs[t].first, mcP->pairs[t].second) : zero;
                    for (std::size_t t = 0; mcP->single && t < mcP->p; ++t)
                        pentry[t] = static_cast<long>(t) + 1 == hP ? one : zero;
                }
                for (std::size_t ke = 0; ke < L.K[hc - 1]; ++ke) {
                    if (mcP && num_traits<T>::to_double(pentry[ke]) == 0) continue;
                    std::vector<T> s3 = s2;
                    s3[L.Ks[hc - 1] + ke] += one;
                    std::vector<T> var3 = var2;
                    if (mcP && !mcP->single)
                        var3[mslotP] = num_traits<T>::from_int(static_cast<long>(mcP->pairs[ke].second + 1));
                    std::vector<T> row = b2;
                    row.insert(row.end(), s3.begin(), s3.end());
                    row.insert(row.end(), var3.begin(), var3.end());
                    const T r3 = T(lld * rate * pentry[ke]);
                    out.space.push_back(row);
                    out.rate.push_back(r3);
                    // A branch that cannot happen carries probability zero, not
                    // one: a PH whose entry vector does not reach every phase
                    // would otherwise contribute phantom departures.
                    out.prob.push_back(num_traits<T>::to_double(r3) == 0 ? zero : one);
                    tag_last(out, hc, 0);  // the head of the buffer takes the freed server
                }
            }
        } else if (sched == SchedStrategy::POLLING) {
            // A completion ends the VISIT unless the discipline still allows
            // another job of the same class; when it ends, the server walks the
            // cyclic order to the next tangible controller state.
            const PollingInfo<T> pinfo = polling_info(sn, ind);
            polling_require_ph(pinfo);
            const T rate = T(mu[k] * phi[k] * kir);
            if (num_traits<T>::to_double(rate) <= 0) continue;
            const std::vector<long> cD = polling_get_full(pinfo, var, cls);
            const long ctr = cD[2];
            // No job can complete while the server is walking.
            if (cD[1] != 0) continue;
            std::vector<long> nbuf(R, 0);
            for (std::size_t r = 0; r < R && r < L.bufw; ++r)
                nbuf[r] = static_cast<long>(num_traits<T>::to_double(buf[r]));
            srv[col] -= one;
            long ctrnext = 0;
            bool goon = false;
            switch (pinfo.ptype) {
                case lang::PollingType::EXHAUSTIVE:
                    ctrnext = 0;
                    goon = nbuf[cls - 1] > 0;  // the visit ends when it drains
                    break;
                case lang::PollingType::GATED:
                case lang::PollingType::GLIMITED:
                    ctrnext = ctr - 1;  // one of the gated jobs completed
                    goon = ctrnext > 0;
                    break;
                case lang::PollingType::KLIMITED:
                    ctrnext = ctr - 1;  // one of the K permitted services used
                    goon = ctrnext > 0 && nbuf[cls - 1] > 0;
                    break;
                case lang::PollingType::DECREMENTING:
                    ctrnext = ctr;  // the target level is fixed for the visit
                    goon = nbuf[cls - 1] > ctr;
                    break;
            }
            // A visit timer that expired during this service ends the visit
            // with it, whatever the discipline.
            if (pinfo.tmode != lang::PollingTimer::NONE && cD[4] == 0) goon = false;
            PollingAdvance<T> BD;
            if (goon) {
                std::vector<long> cg = cD;
                cg[2] = ctrnext;
                BD.C.push_back(cg);
                BD.mode.push_back(1);
                BD.q.push_back(cls);
                BD.prob.push_back(one);
            } else {
                BD = polling_advance(pinfo, cD, nbuf, false);
            }
            std::vector<std::vector<T>> rows;
            std::vector<T> probs;
            std::vector<std::size_t> starts;
            polling_land_all(sn, ist, pinfo, BD, buf, srv, var, L, rows, probs, starts);
            for (std::size_t j = 0; j < rows.size(); ++j) {
                out.space.push_back(rows[j]);
                out.rate.push_back(T(lld * rate * probs[j]));
                out.prob.push_back(one);
                // a visit pulls a waiting job into the server; a switchover or
                // a park starts nobody
                tag_last(out, starts[j], 0);
            }
        } else if (state_detail::buffer_is_tag_phase_pairs(sched)) {
            // THE PREEMPT-RESUME / PREEMPT-INDEPENDENT FAMILY, all eight members.
            // Every arm of the reference carries the same rate law, mu*phi*kir
            // summed over destination phases (afterEventStation.m:1045, :1081,
            // :1118, :1150, :1188, :1234, :1286, :1332); what separates them is
            // WHICH waiting job is promoted and in WHICH phase it restarts.
            const T rate = T(mu[k] * phi[k] * kir);
            srv[col] -= one;
            const bool prio_aware = sched == SchedStrategy::FCFSPRPRIO ||
                                    sched == SchedStrategy::FCFSPIPRIO ||
                                    sched == SchedStrategy::LCFSPRPRIO ||
                                    sched == SchedStrategy::LCFSPIPRIO;
            const bool lcfs = sched == SchedStrategy::LCFSPR ||
                              sched == SchedStrategy::LCFSPI ||
                              sched == SchedStrategy::LCFSPRPRIO ||
                              sched == SchedStrategy::LCFSPIPRIO;
            // PR resumes the promoted job in the phase it was interrupted in;
            // PI discards that phase and restarts from the entry distribution.
            // That single value is the whole PR-vs-PI difference.
            const bool resume = sched == SchedStrategy::LCFSPR ||
                                sched == SchedStrategy::LCFSPRPRIO ||
                                sched == SchedStrategy::FCFSPR ||
                                sched == SchedStrategy::FCFSPRPRIO;
            // Class column, 0-based and hence EVEN; L.bufw means "nobody waits".
            std::size_t pos = L.bufw;
            if (ni > S && !suppress_promote && L.bufw >= 2) {
                double best = std::numeric_limits<double>::infinity();
                if (prio_aware)
                    // Only the class columns carry a class tag: reading the
                    // phase columns too would let a phase index masquerade as a
                    // class and win the group, which is what the reference's
                    // FCFSPIPRIO/LCFSPIPRIO arms do (:1290, :1336) while its
                    // PR-PRIO arms correctly restrict to `class_cols` (:1194).
                    for (std::size_t b = 0; b + 1 < L.bufw; b += 2) {
                        const double v = num_traits<T>::to_double(buf[b]);
                        if (v <= 0) continue;
                        const double p = sn.classes[static_cast<std::size_t>(v) - 1].prio;
                        if (p < best) best = p;
                    }
                for (std::size_t b = 0; b + 1 < L.bufw; b += 2) {
                    const double v = num_traits<T>::to_double(buf[b]);
                    if (v <= 0) continue;
                    if (prio_aware && sn.classes[static_cast<std::size_t>(v) - 1].prio != best)
                        continue;
                    pos = b;
                    // The buffer is newest-first, so LCFS takes the FIRST such
                    // pair (:1052 colfirstnnz) and FCFS the LAST (:1121
                    // colLastNnz). LCFS does NOT take the rightmost slot.
                    if (lcfs) break;
                }
            }
            if (pos == L.bufw) {
                std::vector<T> row = buf;
                row.insert(row.end(), srv.begin(), srv.end());
                row.insert(row.end(), var.begin(), var.end());
                out.space.push_back(row);
                out.rate.push_back(T(lld * rate));
                out.prob.push_back(one);
                continue;
            }
            const std::size_t hc = static_cast<std::size_t>(num_traits<T>::to_double(buf[pos]));
            const std::size_t kst =
                static_cast<std::size_t>(num_traits<T>::to_double(buf[pos + 1]));
            if (hc == 0 || hc > R || kst == 0 || kst > L.K[hc - 1])
                throw InputError("after_event_station_dep: station '" +
                                 sn.stations[ist - 1].name +
                                 "' holds a waiting job whose [class, phase] pair is malformed");
            // Close the hole by padding a whole EMPTY PAIR on the left, keeping
            // the buffer right-aligned as `from_marginal` enumerates it and as
            // afterEventStation.m:1267-1274 requires. Removing the pair in place
            // (:1055, :1125) or padding one slot on each side (:1222) leaves a
            // layout the enumerator never emits, so the successor is unreachable
            // and the generator becomes reducible.
            std::vector<T> b2(L.bufw, zero);
            for (std::size_t b = 2; b <= pos + 1; ++b) b2[b] = buf[b - 2];
            for (std::size_t b = pos + 2; b < L.bufw; ++b) b2[b] = buf[b];
            if (resume) {
                std::vector<T> s3 = srv;
                s3[L.Ks[hc - 1] + kst - 1] += one;
                std::vector<T> row = b2;
                row.insert(row.end(), s3.begin(), s3.end());
                row.insert(row.end(), var.begin(), var.end());
                out.space.push_back(row);
                out.rate.push_back(T(lld * rate));
                out.prob.push_back(one);
                tag_last(out, hc, 0);  // the promoted job resumes on the freed server
            } else {
                const std::vector<T> pentry = entry_phase_dist(sn, ist, hc);
                for (std::size_t ke = 0; ke < L.K[hc - 1]; ++ke) {
                    std::vector<T> s3 = srv;
                    s3[L.Ks[hc - 1] + ke] += one;
                    std::vector<T> row = b2;
                    row.insert(row.end(), s3.begin(), s3.end());
                    row.insert(row.end(), var.begin(), var.end());
                    out.space.push_back(row);
                    out.rate.push_back(T(lld * rate * pentry[ke]));
                    out.prob.push_back(one);
                    tag_last(out, hc, 0);
                }
            }
        } else if (state_detail::buffer_is_per_class_count(sched)) {
            // A per-class-count buffer promotes by COUNT, since no order is
            // recorded. SIRO picks the next job at random, so every waiting
            // class is a distinct successor with its share of the queue.
            srv[col] -= one;
            const T rate = T(mu[k] * phi[k] * kir);
            double waiting = 0;
            for (std::size_t r = 0; r < R; ++r) waiting += num_traits<T>::to_double(buf[r]);
            if (waiting <= 0 || suppress_promote) {
                std::vector<T> row = buf;
                row.insert(row.end(), srv.begin(), srv.end());
                row.insert(row.end(), var.begin(), var.end());
                out.space.push_back(row);
                out.rate.push_back(T(lld * rate));
                out.prob.push_back(one);
                continue;
            }
            // SEPT and LEPT share SIRO's buffer layout but NOT its draw: the
            // freed server takes the waiting class with the shortest (SEPT) or
            // longest (LEPT) mean service time, deterministically, as
            // afterEventStation.m does through the schedparam rank. A tie goes
            // to the lowest class index.
            std::size_t ept_pick = 0;
            if (sched == SchedStrategy::SEPT || sched == SchedStrategy::LEPT) {
                const bool sept = sched == SchedStrategy::SEPT;
                double best = 0;
                for (std::size_t r = 1; r <= R; ++r) {
                    if (num_traits<T>::to_double(buf[r - 1]) <= 0) continue;
                    double v = num_traits<T>::to_double(sn.rates(ist - 1, r - 1));
                    if (!std::isfinite(v))
                        v = sept ? -std::numeric_limits<double>::infinity()
                                 : std::numeric_limits<double>::infinity();
                    if (ept_pick == 0 || (sept ? v > best : v < best)) {
                        ept_pick = r;
                        best = v;
                    }
                }
            }
            for (std::size_t r = 1; r <= R; ++r) {
                double nb = num_traits<T>::to_double(buf[r - 1]);
                if (nb <= 0) continue;
                if (ept_pick != 0) {
                    if (r != ept_pick) continue;
                    nb = waiting;  // the ranked class is promoted with probability one
                }
                const std::vector<T> pentry = entry_phase_dist(sn, ist, r);
                for (std::size_t ke = 0; ke < L.K[r - 1]; ++ke) {
                    std::vector<T> b2 = buf, s2 = srv;
                    b2[r - 1] -= one;
                    s2[L.Ks[r - 1] + ke] += one;
                    std::vector<T> row = b2;
                    row.insert(row.end(), s2.begin(), s2.end());
                    row.insert(row.end(), var.begin(), var.end());
                    out.space.push_back(row);
                    out.rate.push_back(T(lld * rate));
                    out.prob.push_back(T(num_traits<T>::from_double(nb / waiting) * pentry[ke]));
                    tag_last(out, r, 0);  // the drawn waiting class takes the server
                }
            }
        } else {
            throw UnsupportedError(ErrorKind{"SchedStrategy"},
                std::string("after_event_station_dep: the ") + lang::sched_to_text(sched) +
                " discipline is not ported yet");
        }
    }
    pad_tags(out);
    return out;
}

/**
 * The fraction of the station's capacity a class-`cls` job in phase `k`
 * receives, which is the only part of the rate the discipline decides.
 *
 * PHASE and DEP share this factor exactly: an internal phase transition is
 * driven by the same server share as a completion, which is why a job under PS
 * advances through its phases more slowly when the station is busy. Only the
 * MATRIX differs -- D0(k,kdest) for a phase advance, D1 for a completion.
 */
template <class T>
T service_share(const NetworkStruct<T>& sn, std::size_t ist, const Marginal<T>& m,
                std::size_t cls, double ni, double S) {
    const std::size_t R = sn.nclasses;
    const SchedStrategy sched = sn.stations[ist - 1].sched;
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);

    // The *PRIO variants behave as their base discipline while every job fits
    // in a server -- with n <= c nobody is waiting, so precedence is moot. Once
    // the station saturates, only the MOST URGENT group present is served, and
    // the sharing is computed among that group alone. `prio_pop` is the single
    // definition of that group, shared with the load-dependent lookup.
    const PrioPop<T> p = prio_pop(sn, ist, m, cls, ni, S);
    if (!p.served) return zero;  // a lower-priority class gets no service at all
    const std::vector<T>& nir = p.nir;
    const double nieff = p.ni;

    if (sched == SchedStrategy::PS || sched == SchedStrategy::LPS ||
        sched == SchedStrategy::PSPRIO)
        return nieff > 0 ? num_traits<T>::from_double(std::min(nieff, S) / nieff) : zero;
    if (sched == SchedStrategy::DPS || sched == SchedStrategy::GPS ||
        sched == SchedStrategy::DPSPRIO || sched == SchedStrategy::GPSPRIO) {
        if (S > 1)
            throw UnsupportedError(ErrorKind{"MultiServer"},
                "state_events: multi-server DPS/GPS stations are not supported");
        const bool dps = sched == SchedStrategy::DPS || sched == SchedStrategy::DPSPRIO;
        const std::vector<T>& w = sn.stations[ist - 1].schedparam;
        T wsum = zero;
        for (std::size_t r = 0; r < R; ++r) wsum += w[r];
        T denom = zero;
        for (std::size_t r = 0; r < R; ++r) {
            // DPS weights by the job COUNTS; GPS shares between the classes
            // PRESENT, so each contributes at most one however many it holds.
            const T nr = dps ? nir[r] : (num_traits<T>::to_double(nir[r]) > 0 ? one : zero);
            denom += T(w[r] / wsum * nr);
        }
        const T nc = nir[cls - 1];
        if (num_traits<T>::to_double(denom) == 0 || num_traits<T>::to_double(nc) == 0)
            return zero;
        const T sh = T((w[cls - 1] / wsum) / denom);
        return dps ? sh : T(sh / nc);
    }
    // INF and the queueing disciplines: a job in service holds a whole server.
    return one;
}

/**
 * Port of the PHASE branch of `State.afterEventStation`: service advances a
 * phase WITHOUT completing.
 *
 * The rate is D0(k, kdest), the off-diagonal of the hidden generator, times the
 * same server share a completion gets. Keeping PHASE and DEP on one share is
 * what makes a phase-type service slow down consistently under contention; a
 * phase advance at full speed under PS would shorten the effective service.
 */
template <class T>
EventOutcome<T> after_event_station_phase(const NetworkStruct<T>& sn, std::size_t ind,
                                          const std::vector<T>& inspace, std::size_t cls) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    const T one = num_traits<T>::from_int(1);
    EventOutcome<T> out;
    if (ist == 0) throw InputError("after_event_station_phase: node is not a station");
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());
    const double S = sn.stations[ist - 1].nservers;

    std::vector<std::size_t> ph(R, 1), shift(R, 0);
    for (std::size_t r = 0; r < R; ++r) {
        ph[r] = L.K[r];
        shift[r] = L.Ks[r];
    }
    const Marginal<T> m = to_marginal(sn, ist, inspace, ph, shift, L.nvar);
    if (num_traits<T>::to_double(m.nir[cls - 1]) <= 0) return out;

    double ni = 0;
    for (std::size_t r = 0; r < R; ++r) ni += num_traits<T>::to_double(m.nir[r]);
    // Unlike DEP, the PHASE branch takes the UNMASKED population for both
    // factors even at a saturated *PRIO station (afterEventStation.m:1688): the
    // masking there is a property of the completion rate, not of the lookup, and
    // `service_share` already zeroes a non-urgent class's advance.
    const T lld = T(lld_factor(sn, ist, ni) * cd_factor(sn, ist, m.nir, cls));
    const T share = service_share(sn, ist, m, cls, ni, S);
    const lang::Distrib<T>& d = sn.service[ist - 1][cls - 1];
    if (d.D0.rows() != L.K[cls - 1]) return out;
    const CtmcMapc<T>* mcS = sn.mapc_of(ist, cls);

    for (std::size_t k = 0; k < L.K[cls - 1]; ++k) {
        if (num_traits<T>::to_double(inspace[L.bufw + L.Ks[cls - 1] + k]) <= 0) continue;
        for (std::size_t kd = 0; kd < L.K[cls - 1]; ++kd) {
            if (kd == k) continue;  // the diagonal is the exit rate, not a move
            std::vector<T> row = inspace;
            row[L.bufw + L.Ks[cls - 1] + k] -= one;
            row[L.bufw + L.Ks[cls - 1] + kd] += one;
            // A single-server MAP in carried form keeps its memory equal to the phase in service.
            if (mcS && mcS->single)
                row[L.bufw + L.srvw + sn.map_var_slot(ind, cls)] = num_traits<T>::from_int(static_cast<long>(kd + 1));
            out.space.push_back(row);
            out.rate.push_back(T(lld * d.D0(k, kd) * m.kir[cls - 1][k] * share));
            out.prob.push_back(one);
        }
    }
    return out;
}

/**
 * `sn.impatienceMu(ist,cls)`: the rate of an exponential reneging patience, 0 when the class
 * declares none. The analyzers refuse a non-exponential patience before any event fires.
 */
template <class T>
T station_renege_mu(const NetworkStruct<T>& sn, std::size_t ist, std::size_t cls) {
    const Station<T>& st = sn.stations[ist - 1];
    if (cls > st.impatience.size() || st.impatience[cls - 1] != lang::ImpatienceType::RENEGING ||
        cls > st.patience.size() || st.patience[cls - 1].disabled ||
        !(st.patience[cls - 1].mean > num_traits<T>::from_int(0)))
        return num_traits<T>::from_int(0);
    return T(num_traits<T>::from_int(1) / st.patience[cls - 1].mean);
}

/**
 * Port of `solver_ctmc_state_supports.m`: the impatience laws the state machinery cannot
 * serve, as the refusal sentence, or "" when it can. RENEGE and RETRY fire at a memoryless
 * rate and balking reads the station population, so a non-exponential patience or retrial
 * delay, a wait-based balking rule, a finite attempt count, orbit abandonment and a
 * multi-class retrial station would otherwise be answered as if they were absent.
 */
template <class T>
std::string state_impatience_unsupported(const NetworkStruct<T>& sn, const std::string& solver) {
    // RENEGE fires at (waiting jobs) * impatienceMu with no per-job patience phase, so the law
    // must be EXPONENTIAL, not merely Markovian (MATLAB sn_patience_exp_refusal)
    // A Matching (FCFM) station is the exception: its word keeps a patience phase per waiting
    // job (matching_station.h), so any Markovian law runs there, but the word is enumerated up
    // to the capacity, which must therefore be finite.
    for (std::size_t i = 0; i < sn.stations.size(); ++i) {
        const bool fcfm = sn.stations[i].sched == SchedStrategy::FCFM;
        for (std::size_t r = 0; r < sn.nclasses; ++r) {
            const std::string patWhy = fcfm ? ::line::api::sn_patience_refusal(sn, i, r)
                                            : ::line::api::sn_patience_exp_refusal(sn, i, r);
            if (!patWhy.empty())
                return fcfm ? patWhy : patWhy + " Use SolverLDES or SolverJMT for any other patience.";
        }
        if (fcfm && matching::capacity(sn, i + 1) < 0)
            return solver + " needs a finite capacity at Matching node " +
                   sn.nodes[sn.node_of_station(i + 1) - 1].name +
                   " (setCap). Use SolverNC for the infinite-buffer product form.";
    }
    for (std::size_t i = 0; i < sn.stations.size(); ++i) {
        const Station<T>& st = sn.stations[i];
        for (std::size_t r = 0; r < st.balking.size(); ++r)
            if (st.balking[r].strategy != lang::BalkingStrategy::NONE &&
                st.balking[r].strategy != lang::BalkingStrategy::QUEUE_LENGTH)
                return solver + " supports only QUEUE_LENGTH balking. Use SolverLDES or SolverJMT "
                       "for wait-time-based balking.";
    }
    for (const auto& kv : sn.retrialparam) {
        const RetrialParam<T>& rp = kv.second;
        const Station<T>& st = sn.stations[kv.first - 1];
        bool any = false;
        for (std::size_t r = 0; r < rp.retrial_proc.size(); ++r) {
            if (rp.retrial_proc[r].disabled) continue;
            any = true;
            if (rp.retrial_proc[r].type != lang::ProcessType::EXP)
                return solver + " supports only exponential (memoryless) retrial delay. Use "
                       "SolverLDES for a non-exponential retrial delay (SolverMAM requires an exponential one too).";
            if (r < rp.max_attempts.size() && rp.max_attempts[r] > 0) {
                // A finite maxAttempts is an attempt-level block of the CTMC
                // (ctmc_blocks.h), served for an OPEN class under the LINEAR
                // policy with persistent customers and no orbital search
                // (python `_finite_attempts_refusal`).
                if (solver != "SolverCTMC")
                    return solver + " supports only unlimited retrials (maxAttempts=-1). Use SolverCTMC "
                           "or SolverLDES for a finite maxAttempts.";
                const std::string& name = st.name;
                if (std::isfinite(sn.njobs()[r]))
                    return solver + " cannot lose closed-class jobs after their last retrial at " + name +
                           ": the chain would empty. A finite maxAttempts needs an open class.";
                if (r < rp.policy.size() && rp.policy[r] == 2)
                    return solver + " serves a finite maxAttempts only under the LINEAR retrial policy at " +
                           name + ": the CONSTANT policy retries the oldest orbiting job. Use SolverLDES.";
                if (st.orbit_persist_of(r) < num_traits<T>::from_int(1))
                    return solver + " does not combine a finite maxAttempts with non-persistent customers at " +
                           name + ". Use SolverLDES.";
                if (st.orbit_search_of(r) > num_traits<T>::from_int(0))
                    return solver + " does not combine a finite maxAttempts with orbital search at " + name +
                           ". Use SolverLDES.";
            }
            if (r < st.orbit_impatience.size() && !st.orbit_impatience[r].disabled)
                return solver + " does not model abandonment from the retrial orbit "
                       "(set_orbit_impatience). Use SolverMAM or SolverLDES.";
        }
        if (!any) continue;
        std::size_t served = 0;
        for (std::size_t r = 0; r < sn.nclasses; ++r)
            if (!sn.disabled[kv.first - 1][r] && sn.service[kv.first - 1][r].D0.rows() > 0) ++served;
        if (served > 1)
            return solver + " supports retrial only for single-class stations. Use SolverLDES for "
                   "multi-class retrial.";
    }
    return "";
}

/** True when station `ist` declares exponential reneging for some class. */
template <class T>
bool station_has_reneging(const NetworkStruct<T>& sn, std::size_t ist) {
    for (std::size_t r = 1; r <= sn.nclasses; ++r)
        if (station_renege_mu(sn, ist, r) > num_traits<T>::from_int(0)) return true;
    return false;
}

/**
 * `sn.retrialMu(ist,cls)`: the rate of the exponential retrial delay, falling back to the
 * scalar `retrial_rate` when no process is given; 0 when the class has no orbit.
 */
template <class T>
T station_retrial_mu(const NetworkStruct<T>& sn, std::size_t ist, std::size_t cls) {
    const T zero = num_traits<T>::from_int(0);
    const typename std::map<std::size_t, RetrialParam<T>>::const_iterator rit =
        sn.retrialparam.find(ist);
    if (rit == sn.retrialparam.end()) return zero;
    const RetrialParam<T>& rp = rit->second;
    if (cls <= rp.retrial_proc.size() && !rp.retrial_proc[cls - 1].disabled &&
        rp.retrial_proc[cls - 1].mean > zero)
        return T(num_traits<T>::from_int(1) / rp.retrial_proc[cls - 1].mean);
    if (cls <= rp.retrial_rate.size() && rp.retrial_rate[cls - 1] > zero)
        return rp.retrial_rate[cls - 1];
    return zero;
}

/** `sn.retrialPolicy(ist,cls) == CONSTANT`: one retry clock for the whole orbit. */
template <class T>
bool station_retrial_constant(const NetworkStruct<T>& sn, std::size_t ist, std::size_t cls) {
    const typename std::map<std::size_t, RetrialParam<T>>::const_iterator rit =
        sn.retrialparam.find(ist);
    return rit != sn.retrialparam.end() && cls <= rit->second.policy.size() &&
           rit->second.policy[cls - 1] == 2;
}

/**
 * Port of the QUEUE_LENGTH balking branch of the ARV event: with the probability of the
 * threshold band holding the PRE-arrival station population, the arriving job refuses to
 * join and is lost, so the station row is left unchanged; every admitted branch is scaled
 * by one minus that probability. EXPECTED_WAIT and COMBINED read a mean wait, not the
 * state, and are refused by the analyzers.
 */
template <class T>
void apply_station_balking(const NetworkStruct<T>& sn, std::size_t ind,
                           const std::vector<T>& inspace, std::size_t cls, EventOutcome<T>& out) {
    const std::size_t ist = sn.nodes[ind - 1].station;
    if (ist == 0 || out.space.empty()) return;
    const Station<T>& st = sn.stations[ist - 1];
    if (cls > st.balking.size() || st.balking[cls - 1].strategy != lang::BalkingStrategy::QUEUE_LENGTH)
        return;
    const std::size_t R = sn.nclasses;
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());
    std::vector<std::size_t> ph(R, 1), shift(R, 0);
    for (std::size_t r = 0; r < R; ++r) {
        ph[r] = L.K[r];
        shift[r] = L.Ks[r];
    }
    const double qlen = num_traits<T>::to_double(to_marginal(sn, ist, inspace, ph, shift, L.nvar).ni);
    T pbalk = num_traits<T>::from_int(0);
    for (const typename Station<T>::BalkingThreshold& th : st.balking[cls - 1].thresholds)
        if (qlen >= th.min_jobs && (th.max_jobs < 0 || qlen <= th.max_jobs)) {
            pbalk = th.probability;
            break;
        }
    if (!(pbalk > num_traits<T>::from_int(0))) return;
    for (std::size_t i = 0; i < out.prob.size(); ++i)
        out.prob[i] = T(out.prob[i] * (num_traits<T>::from_int(1) - pbalk));
    out.space.push_back(inspace);
    out.rate.push_back(num_traits<T>::from_int(-1));
    out.prob.push_back(pbalk);
    pad_tags(out);
}

/** True when station `ist` (1-based) has a retrial process for some class. */
template <class T>
bool station_is_retrial(const NetworkStruct<T>& sn, std::size_t ist) {
    const typename std::map<std::size_t, RetrialParam<T>>::const_iterator rit =
        sn.retrialparam.find(ist);
    if (rit == sn.retrialparam.end()) return false;
    for (std::size_t r = 0; r < rit->second.retrial_proc.size(); ++r)
        if (!rit->second.retrial_proc[r].disabled) return true;
    return false;
}

/**
 * Non-persistent retrial customers, the ARV half (Phung-Duc 2019, Sec. 2): at a
 * retrial station a fresh class-`cls` arrival that finds every server busy joins
 * the orbit with probability `orbit_join` and is lost otherwise, so the station
 * row is left unchanged on the lost branch. Same form as the balking branch,
 * and applied after it, as `afterEventStation.m` does.
 */
template <class T>
void apply_station_orbit_join(const NetworkStruct<T>& sn, std::size_t ind,
                              const std::vector<T>& inspace, std::size_t cls, EventOutcome<T>& out) {
    const std::size_t ist = sn.nodes[ind - 1].station;
    if (ist == 0 || out.space.empty() || !station_is_retrial(sn, ist)) return;
    const T one = num_traits<T>::from_int(1);
    const T p = sn.stations[ist - 1].orbit_join_of(cls - 1);
    if (!(p < one)) return;
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());
    double occ = 0;
    for (std::size_t j = 0; j < L.srvw; ++j) occ += num_traits<T>::to_double(inspace[L.bufw + j]);
    if (occ < sn.stations[ist - 1].nservers) return;
    for (std::size_t i = 0; i < out.prob.size(); ++i) out.prob[i] = T(out.prob[i] * p);
    std::vector<T> inrow = inspace;
    std::size_t wmax = 0;
    for (std::size_t i = 0; i < out.space.size(); ++i) wmax = std::max(wmax, out.space[i].size());
    if (wmax > inrow.size()) inrow.insert(inrow.begin(), wmax - inrow.size(), num_traits<T>::from_int(0));
    out.space.push_back(inrow);
    out.rate.push_back(num_traits<T>::from_int(-1));
    out.prob.push_back(T(one - p));
    pad_tags(out);
}

/**
 * Orbital search (Artalejo, Joshua and Krishnamoorthy 2002), the DEP half: port
 * of `orbitalSearchSplit` in `afterEventStation.m`. Each DEP successor of a
 * retrial station frees one server (a retrial station never promotes from the
 * orbit). With probability `orbit_search[s]` the server immediately takes a
 * class-s orbiting job (entry phase drawn from pie), provided the successor's
 * class-s orbit is not empty; with the remaining probability it stays idle.
 * Rates are split, so the total DEP rate is unchanged.
 */
template <class T>
void apply_station_orbital_search(const NetworkStruct<T>& sn, std::size_t ind,
                                  const std::vector<T>& inspace, EventOutcome<T>& out) {
    const std::size_t ist = sn.nodes[ind - 1].station;
    if (ist == 0 || out.space.empty() || !station_is_retrial(sn, ist)) return;
    const std::size_t R = sn.nclasses;
    const Station<T>& st = sn.stations[ist - 1];
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    bool any = false;
    for (std::size_t r = 0; r < R; ++r) any = any || st.orbit_search_of(r) > zero;
    if (!any) return;
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());
    const std::size_t nbuf = L.bufw, nsrv = L.srvw;
    pad_tags(out);
    if (out.prob.size() == 1 && out.space.size() > 1) out.prob.assign(out.space.size(), out.prob[0]);
    EventOutcome<T> add;
    const std::size_t nrows = out.space.size();
    for (std::size_t j = 0; j < nrows; ++j) {
        const std::vector<T>& row = out.space[j];
        if (row.size() < nbuf + nsrv)
            throw InputError("Orbital search at station '" + sn.nodes[ind - 1].name +
                             "': a departure successor has " + std::to_string(row.size()) +
                             " columns, fewer than the " + std::to_string(nbuf + nsrv) +
                             " buffer and server columns.");
        // the successor may be left-padded wider than the input row
        const std::size_t off = row.size() - inspace.size();
        const std::size_t b0 = off, bufw = nbuf;
        double busy = 0;
        for (std::size_t c = 0; c < nsrv; ++c) busy += num_traits<T>::to_double(row[b0 + bufw + c]);
        if (busy >= st.nservers) continue;  // no free server in this successor
        T keep = one;
        for (std::size_t sc = 0; sc < R; ++sc) {
            const T theta = st.orbit_search_of(sc);
            if (!(theta > zero)) continue;
            const T tag = num_traits<T>::from_int(static_cast<long>(sc + 1));
            std::size_t slot = bufw;
            for (std::size_t b = 0; b < bufw; ++b)
                if (row[b0 + b] == tag) { slot = b; break; }
            if (slot == bufw) continue;  // empty class-s orbit: the search finds nobody
            keep = T(keep - theta);
            const std::vector<T> pentry = entry_phase_dist(sn, ist, sc + 1);
            for (std::size_t ke = 0; ke < L.K[sc]; ++ke) {
                if (!(num_traits<T>::to_double(pentry[ke]) > 0)) continue;
                std::vector<T> rk = row;
                for (std::size_t b = slot; b > 0; --b) rk[b0 + b] = rk[b0 + b - 1];
                rk[b0] = zero;
                rk[b0 + bufw + L.Ks[sc] + ke] += one;
                add.space.push_back(rk);
                add.rate.push_back(T(out.rate[j] * theta * pentry[ke]));
                add.prob.push_back(out.prob[j]);
                std::vector<std::size_t> stg = out.start[j];
                stg.push_back(sc + 1);
                add.start.push_back(stg);
                add.preempt.push_back(out.preempt[j]);
            }
        }
        out.rate[j] = T(out.rate[j] * keep);
    }
    for (std::size_t i = 0; i < add.space.size(); ++i) {
        out.space.push_back(add.space[i]);
        out.rate.push_back(add.rate[i]);
        out.prob.push_back(add.prob[i]);
        out.start.push_back(add.start[i]);
        out.preempt.push_back(add.preempt[i]);
    }
    // drop arcs whose whole rate moved to the search branches (orbit_search = 1)
    EventOutcome<T> live;
    for (std::size_t i = 0; i < out.space.size(); ++i) {
        if (!(out.rate[i] > zero)) continue;
        live.space.push_back(out.space[i]);
        live.rate.push_back(out.rate[i]);
        live.prob.push_back(out.prob[i]);
        live.start.push_back(out.start[i]);
        live.preempt.push_back(out.preempt[i]);
    }
    out = live;
}

/**
 * Port of the RENEGE branch: a WAITING class-`cls` job abandons the queue.
 *
 * Patience is exponential, so every waiting job abandons at the same rate and
 * the aggregate out of this state is (waiting count) * mu. Which job leaves is
 * therefore immaterial -- waiting jobs are exchangeable under memoryless
 * patience -- so the reference removes the first tagged slot and re-pads a zero
 * on the left, keeping the buffer in the right-aligned form the arrival handler
 * expects.
 */
template <class T>
EventOutcome<T> after_event_station_renege(const NetworkStruct<T>& sn, std::size_t ind,
                                           const std::vector<T>& inspace, std::size_t cls,
                                           const T& impatience_mu) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    EventOutcome<T> out;
    if (ist == 0) throw InputError("after_event_station_renege: node is not a station");
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());

    std::vector<std::size_t> ph(R, 1), shift(R, 0);
    for (std::size_t r = 0; r < R; ++r) {
        ph[r] = L.K[r];
        shift[r] = L.Ks[r];
    }
    const Marginal<T> m = to_marginal(sn, ist, inspace, ph, shift, L.nvar);
    const double waiting = num_traits<T>::to_double(m.nir[cls - 1]) -
                           num_traits<T>::to_double(m.sir[cls - 1]);
    if (waiting <= 0) return out;
    // The station's own impatienceMu unless the caller supplies one, as for breakdowns.
    const T mu = impatience_mu > num_traits<T>::from_int(0) ? impatience_mu
                                                            : station_renege_mu(sn, ist, cls);
    if (!(mu > num_traits<T>::from_int(0))) return out;

    const T tag = num_traits<T>::from_int(static_cast<long>(cls));
    std::size_t slot = L.bufw;
    for (std::size_t b = 0; b < L.bufw; ++b)
        if (inspace[b] == tag) { slot = b; break; }
    if (slot == L.bufw) return out;

    std::vector<T> row = inspace;
    for (std::size_t b = slot; b > 0; --b) row[b] = row[b - 1];
    row[0] = num_traits<T>::from_int(0);
    out.space.push_back(row);
    out.rate.push_back(T(num_traits<T>::from_double(waiting) * mu));
    out.prob.push_back(num_traits<T>::from_int(1));
    return out;
}

/**
 * Port of the RETRY branch: an ORBITING class-`cls` job retries entry.
 *
 * The retry succeeds only when a server is free; otherwise the job stays in
 * orbit and the event is not generated at all, which is exactly what
 * distinguishes a retrial queue from a queue whose buffer is called an orbit.
 *
 * @param constant_policy CONSTANT retrial: one controller retries for the whole
 *        orbit, so the rate does NOT scale with the orbit size. Under the
 *        default LINEAR policy every orbiting job carries its own timer and the
 *        aggregate rate is (orbit size) * mu.
 * @param sn the refreshed network struct
 * @param ind index of the station the event fires at
 * @param inspace the state the event is applied to
 * @param cls class of the retrying job
 * @param retrial_mu retrial rate of that class
 */
template <class T>
EventOutcome<T> after_event_station_retry(const NetworkStruct<T>& sn, std::size_t ind,
                                          const std::vector<T>& inspace, std::size_t cls,
                                          const T& retrial_mu, bool constant_policy = false) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    const T one = num_traits<T>::from_int(1);
    EventOutcome<T> out;
    if (ist == 0) throw InputError("after_event_station_retry: node is not a station");
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());
    const double S = sn.stations[ist - 1].nservers;

    std::vector<std::size_t> ph(R, 1), shift(R, 0);
    for (std::size_t r = 0; r < R; ++r) {
        ph[r] = L.K[r];
        shift[r] = L.Ks[r];
    }
    const Marginal<T> m = to_marginal(sn, ist, inspace, ph, shift, L.nvar);
    const double orbit = num_traits<T>::to_double(m.nir[cls - 1]) -
                         num_traits<T>::to_double(m.sir[cls - 1]);
    double occ = 0;
    for (std::size_t j = 0; j < L.srvw; ++j) occ += num_traits<T>::to_double(inspace[L.bufw + j]);
    if (orbit <= 0) return out;
    // Non-persistent orbit (Phung-Duc 2019, Sec. 2): a retrial that finds every
    // server busy abandons with probability 1 - orbit_persist, so one orbiting
    // job leaves the system at (aggregate retrial rate) * (1 - q). With
    // probability q it returns to the orbit, a self-loop that is not generated.
    const T q = sn.stations[ist - 1].orbit_persist_of(cls - 1);
    if (occ >= S && !(q < one)) return out;

    const T tag = num_traits<T>::from_int(static_cast<long>(cls));
    std::size_t slot = L.bufw;
    for (std::size_t b = 0; b < L.bufw; ++b)
        if (inspace[b] == tag) { slot = b; break; }
    if (slot == L.bufw) return out;

    // The station's own retrialMu and policy unless the caller supplies a rate, as for breakdowns.
    const bool from_struct = !(retrial_mu > num_traits<T>::from_int(0));
    const T mu = from_struct ? station_retrial_mu(sn, ist, cls) : retrial_mu;
    if (!(mu > num_traits<T>::from_int(0))) return out;
    const bool constant = from_struct ? station_retrial_constant(sn, ist, cls) : constant_policy;
    const T agg = constant ? mu : T(num_traits<T>::from_double(orbit) * mu);
    if (occ >= S) {
        std::vector<T> row = inspace;
        for (std::size_t b = slot; b > 0; --b) row[b] = row[b - 1];
        row[0] = num_traits<T>::from_int(0);
        out.space.push_back(row);
        out.rate.push_back(T(agg * (one - q)));
        out.prob.push_back(one);
        pad_tags(out);
        return out;
    }
    const std::vector<T> pentry = entry_phase_dist(sn, ist, cls);
    for (std::size_t ke = 0; ke < L.K[cls - 1]; ++ke) {
        if (num_traits<T>::to_double(pentry[ke]) <= 0) continue;
        std::vector<T> row = inspace;
        for (std::size_t b = slot; b > 0; --b) row[b] = row[b - 1];
        row[0] = num_traits<T>::from_int(0);
        row[L.bufw + L.Ks[cls - 1] + ke] += one;
        out.space.push_back(row);
        out.rate.push_back(T(agg * pentry[ke]));
        out.prob.push_back(one);
        // A successful retry is the only way into the server at a retrial
        // station (its departures never promote from the orbit), so it carries
        // the START the startRate == TN + preemptRate identity needs.
        tag_last(out, cls, 0);
    }
    pad_tags(out);
    return out;
}

/**
 * Port of the FAILURE and REPAIR branches: the server goes down, or comes back.
 *
 * Only the STATUS column moves, which is the trailing local variable. Jobs in
 * service are NOT lost: service is memoryless here, so an interrupted job
 * resumes on repair with no state to remember. The passive half of the
 * synchronization is LOCAL, so no job moves anywhere in the network either.
 *
 * @param up   true for REPAIR (0 -> 1), false for FAILURE (1 -> 0)
 * @param mu   breakdownMu for a failure, repairMu for a repair
 * @param sn the refreshed network struct
 * @param ind index of the station the event fires at
 * @param inspace the state the event is applied to
 */
template <class T>
EventOutcome<T> after_event_station_breakdown(const NetworkStruct<T>& sn, std::size_t ind,
                                              const std::vector<T>& inspace, bool up,
                                              const T& mu) {
    EventOutcome<T> out;
    if (inspace.empty() || !sn.has_breakdown_node(ind)) return out;
    const std::size_t col = breakdown_status_col(sn, ind, inspace);
    const double status = num_traits<T>::to_double(inspace[col]);
    // A failure needs an UP server and a repair a DOWN one; anything else is
    // not an admissible transition and must produce no edge at all.
    if ((up && status != 0) || (!up && status != 1)) return out;
    std::vector<T> row = inspace;
    row[col] = num_traits<T>::from_int(up ? 1 : 0);
    // The rate is the station's own breakdownMu / repairMu unless the caller
    // supplies one; no caller does today, so the struct is the source of truth.
    T rate = mu;
    if (!(rate > num_traits<T>::from_int(0))) {
        const BreakdownParam<T>& bp = sn.breakdownparam.at(sn.nodes[ind - 1].station);
        rate = up ? bp.repair_rate : bp.failure_rate;
    }
    out.space.push_back(row);
    out.rate.push_back(rate);
    out.prob.push_back(num_traits<T>::from_int(1));
    return out;
}

/**
 * Port of `State.afterEventFork`: an event at a STATEFUL Fork node.
 *
 * The fork's state is a plain per-class count of PARENT jobs momentarily held
 * between their arrival and the firing. An arrival buffers one; a DEPARTURE DOES
 * NOT EXIST, because the multi-branch emission is atomic across several nodes and
 * cannot be decomposed into a departure here plus an arrival there --
 * `refresh_sync` emits no DEP sync for a Fork and `after_fj_event` fires instead.
 *
 * The arrival rate is left UNSET (the reference writes -1) because an ARV is the
 * PASSIVE half of a synchronization: the rate belongs to the active departure
 * upstream.
 */
template <class T>
EventOutcome<T> after_event_fork(const NetworkStruct<T>& sn, std::size_t ind,
                                 const std::vector<T>& inspace, EventType event,
                                 std::size_t cls) {
    const std::size_t R = sn.nclasses;
    EventOutcome<T> out;
    if (event != EventType::ARV) return out;
    if (inspace.size() < R)
        throw InputError("after_event_fork: the Fork state row at node '" + sn.nodes[ind - 1].name +
                         "' is narrower than the class set");
    // An OPEN chain's fork-join section is truncated at its tag pool (the CTMC
    // cutoff, `fj_tag`): a parent arriving while that many already wait for a
    // tag is not held, as python `after_event_fork` refuses it.
    if (!std::isfinite(sn.njobs()[cls - 1])) {
        for (std::map<std::size_t, FjJoinParam>::const_iterator jt = sn.fjjoinparam.begin();
             jt != sn.fjjoinparam.end(); ++jt) {
            if (jt->second.fork != ind) continue;
            const std::map<std::size_t, std::vector<std::vector<std::size_t>>>::const_iterator ax =
                jt->second.auxmatrix.find(cls);
            if (ax == jt->second.auxmatrix.end() || ax->second.empty()) continue;
            const double pool = static_cast<double>(ax->second[0].size());
            if (num_traits<T>::to_double(inspace[inspace.size() - R + cls - 1]) >= pool) return out;
        }
    }
    std::vector<T> row = inspace;
    // The counts are the LAST R columns, which is where `from_marginal_node`
    // puts them and where `after_fj_event` reads them.
    row[row.size() - R + cls - 1] += num_traits<T>::from_int(1);
    out.space.push_back(row);
    out.rate.push_back(num_traits<T>::from_int(-1));
    out.prob.push_back(num_traits<T>::from_int(1));
    return out;
}

/**
 * Port of `State.afterEventJoin`: an event at a Join node of an FJ-augmented
 * struct.
 *
 * The join's state is a plain per-class count vector of BUFFERED jobs, so it
 * bypasses the buffer/server/local slicing every other station takes -- a join
 * performs no service, it performs a rendezvous.
 *
 * ARV buffers the arriving job or sibling. DEP in an ORIGINAL class r fires when
 * either a plain (never-forked) class-r job is buffered, or some tag has its full
 * required sibling multiset present; the firing consumes the siblings of the
 * LOWEST complete tag, which is the same canonical choice the fork's allocation
 * makes and is what keeps the two in step. DEP in an AUXILIARY class is refused
 * outright: a sibling never departs on its own, it is consumed by the parent's
 * firing, and letting it depart would release a job the fork never emitted.
 */
template <class T>
EventOutcome<T> after_event_join(const NetworkStruct<T>& sn, std::size_t ind,
                                 const std::vector<T>& inspace, EventType event,
                                 std::size_t cls) {
    const std::size_t R = sn.nclasses;
    const T one = num_traits<T>::from_int(1);
    EventOutcome<T> out;
    if (inspace.size() < R)
        throw InputError("after_event_join: the Join state row at node '" + sn.nodes[ind - 1].name +
                         "' is narrower than the class set");
    const std::size_t off = inspace.size() - R;
    const typename std::map<std::size_t, FjJoinParam>::const_iterator jit =
        sn.fjjoinparam.find(ind);
    const FjJoinParam* fjp = jit == sn.fjjoinparam.end() ? 0 : &jit->second;

    if (event == EventType::ARV) {
        std::vector<T> row = inspace;
        // A straggler of a tag whose QUORUM already fired is discarded here: the
        // row's leading debt counters (one per tag, `fj_tag`) say how many of
        // that tag's siblings are still on the branches.
        std::size_t slot = static_cast<std::size_t>(-1);
        if (fjp && fjp->debtwidth > 0)
            for (std::size_t x = 0; x < fjp->origclasses.size() && slot == static_cast<std::size_t>(-1); ++x) {
                const std::size_t r = fjp->origclasses[x];
                const std::map<std::size_t, std::size_t>::const_iterator q = fjp->quorum.find(r);
                const std::map<std::size_t, std::vector<std::vector<std::size_t>>>::const_iterator ax =
                    fjp->auxmatrix.find(r);
                if (q == fjp->quorum.end() || ax == fjp->auxmatrix.end()) continue;
                for (std::size_t b = 0; b < ax->second.size() && slot == static_cast<std::size_t>(-1); ++b)
                    for (std::size_t t = 0; t < ax->second[b].size(); ++t)
                        if (ax->second[b][t] == cls) {
                            slot = fjp->debtoff.at(r) + t;
                            break;
                        }
            }
        if (slot != static_cast<std::size_t>(-1) && slot < off &&
            num_traits<T>::to_double(row[slot]) > 0)
            row[slot] -= one;
        else
            row[off + cls - 1] += one;
        out.space.push_back(row);
        out.rate.push_back(num_traits<T>::from_int(-1));
        out.prob.push_back(one);
        return out;
    }
    if (event != EventType::DEP) return out;

    if (fjp) {
        for (std::size_t x = 0; x < fjp->origclasses.size(); ++x) {
            const std::map<std::size_t, std::vector<std::vector<std::size_t>>>::const_iterator ait =
                fjp->auxmatrix.find(fjp->origclasses[x]);
            if (ait == fjp->auxmatrix.end()) continue;
            for (std::size_t b = 0; b < ait->second.size(); ++b)
                for (std::size_t t = 0; t < ait->second[b].size(); ++t)
                    if (ait->second[b][t] == cls) return out;  // an auxiliary class
        }
    }

    const T imm = num_traits<T>::from_double(lang::GlobalConstants::Immediate);
    if (num_traits<T>::to_double(inspace[off + cls - 1]) > 0) {
        // A plain job that never went through the fork: it passes straight
        // through, since a join is a rendezvous only for siblings.
        std::vector<T> row = inspace;
        row[off + cls - 1] -= one;
        out.space.push_back(row);
        out.rate.push_back(imm);
        out.prob.push_back(one);
        return out;
    }
    if (!fjp) return out;
    const std::map<std::size_t, std::vector<std::vector<std::size_t>>>::const_iterator ait =
        fjp->auxmatrix.find(cls);
    const std::map<std::size_t, std::vector<std::size_t>>::const_iterator rit =
        fjp->required.find(cls);
    if (ait == fjp->auxmatrix.end() || rit == fjp->required.end()) return out;
    const std::vector<std::vector<std::size_t>>& aux = ait->second;
    const std::vector<std::size_t>& req = rit->second;
    if (aux.empty()) return out;
    const std::size_t B = aux.size(), Tt = aux[0].size();
    // QUORUM (JoinStrategy.PARTIAL): the join fires on the lowest FRESH tag
    // (no stragglers pending) holding k siblings in total, whichever branches
    // they came from; they are consumed, and the tag's debt counter records how
    // many of its siblings are still on the branches (python after_event_join).
    const std::map<std::size_t, std::size_t>::const_iterator qit = fjp->quorum.find(cls);
    if (qit != fjp->quorum.end()) {
        const std::size_t doff = fjp->debtoff.at(cls);
        double total = 0;
        for (std::size_t b = 0; b < req.size(); ++b) total += static_cast<double>(req[b]);
        for (std::size_t t = 0; t < Tt; ++t) {
            if (doff + t >= off || num_traits<T>::to_double(inspace[doff + t]) != 0) continue;
            double held = 0;
            for (std::size_t b = 0; b < B; ++b) held += num_traits<T>::to_double(inspace[off + aux[b][t] - 1]);
            if (held < static_cast<double>(qit->second)) continue;
            std::vector<T> row = inspace;
            for (std::size_t b = 0; b < B; ++b) row[off + aux[b][t] - 1] = num_traits<T>::from_int(0);
            row[doff + t] = num_traits<T>::from_int(static_cast<long>(total - held + 0.5));
            out.space.push_back(row);
            out.rate.push_back(imm);
            out.prob.push_back(one);
            return out;  // the LOWEST fresh tag only
        }
        return out;
    }
    for (std::size_t t = 0; t < Tt; ++t) {
        bool complete = true;
        for (std::size_t b = 0; b < B && complete; ++b) {
            const std::size_t a = aux[b][t];
            const double need = b < req.size() ? static_cast<double>(req[b]) : 1.0;
            if (num_traits<T>::to_double(inspace[off + a - 1]) < need) complete = false;
        }
        if (!complete) continue;
        std::vector<T> row = inspace;
        for (std::size_t b = 0; b < B; ++b) {
            const std::size_t a = aux[b][t];
            const long need = b < req.size() ? static_cast<long>(req[b]) : 1;
            row[off + a - 1] -= num_traits<T>::from_int(need);
        }
        out.space.push_back(row);
        out.rate.push_back(imm);
        out.prob.push_back(one);
        return out;  // the LOWEST complete tag only; the rest are permutations
    }
    return out;
}

/**
 * Port of `State.afterEventStation`'s dispatch: the successors of one event at
 * one station.
 *
 * The event-specific rates -- patience, retrial and breakdown -- are read from
 * the struct, as the reference reads `impatienceMu`, `retrialMu` and
 * `breakdownMu`/`repairMu`: `station_renege_mu`, `station_retrial_mu` and the
 * station's `breakdownparam` failure/repair rates are the default, and a
 * positive rate passed by the caller overrides them. Every other rate is
 * likewise computed from the struct.
 */
template <class T>
void rr_advance_row(const NetworkStruct<T>& sn, std::size_t ind, std::size_t cls,
                    std::vector<std::vector<T>>& rows);

/**
 * Port of `State.afterEventRouter`: a Router holds a job for the instant it
 * takes to decide where it goes.
 *
 * The row is [per-class counts | local vars], with no buffer and no phase: a
 * Router serves nothing, so there is no service state to carry. An ARRIVAL adds
 * the job at an UNSPECIFIED rate (-1), which is the reference's marker for a
 * passive half whose rate the active half sets; a DEPARTURE removes it at the
 * Immediate rate and advances the dispatch pointer, so the router never holds a
 * job for a positive length of time.
 */
template <class T>
EventOutcome<T> after_event_router(const NetworkStruct<T>& sn, std::size_t ind,
                                   const std::vector<T>& inspace, EventType event,
                                   std::size_t cls) {
    EventOutcome<T> out;
    const std::size_t R = sn.nclasses;
    if (inspace.size() < R) return out;
    const T one = num_traits<T>::from_int(1);
    if (event == EventType::ARV) {
        std::vector<T> row = inspace;
        row[cls - 1] = T(row[cls - 1] + one);
        out.space.push_back(row);
        // Passive action: the rate is the active half's, not this node's.
        out.rate.push_back(num_traits<T>::from_int(-1));
        out.prob.push_back(one);
        return out;
    }
    if (event == EventType::DEP) {
        if (!(num_traits<T>::to_double(inspace[cls - 1]) > 0)) return out;
        std::vector<T> row = inspace;
        row[cls - 1] = T(row[cls - 1] - one);
        out.space.push_back(row);
        out.rate.push_back(num_traits<T>::from_double(lang::GlobalConstants::Immediate));
        out.prob.push_back(one);
        rr_advance_row(sn, ind, cls, out.space);
        return out;
    }
    return out;
}

/**
 * Advance the round-robin dispatch pointer of (IND, CLS) in every successor row.
 *
 * The local-variable block is the TAIL of a state row, so the pointer is located
 * from the right; `rr_var_slot` gives its 1-based index inside that block. A
 * no-op wherever the pair does not dispatch round-robin.
 */
template <class T>
void rr_advance_row(const NetworkStruct<T>& sn, std::size_t ind, std::size_t cls,
                    std::vector<std::vector<T>>& rows) {
    if (sn.rr_var_slot(ind, cls) == 0) return;
    const std::size_t w = sn.nvars_of(ind);
    if (w == 0) return;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        if (rows[i].size() < w) continue;
        std::vector<T> var(rows[i].end() - w, rows[i].end());
        sn.rr_advance(ind, cls, var);
        std::copy(var.begin(), var.end(), rows[i].end() - w);
    }
}

namespace pool_detail {

/** One successor of a pooled service start: the buffer, the servers, its weight and the class started. */
template <class T>
struct PoolStart {
    std::vector<T> buf, srv;
    T p;
    std::size_t cls;
};

/** Class s starts service on pool t in every entry phase of the pool's block. */
template <class T>
void pool_start(const CtmcPool<T>& pool, const std::vector<std::size_t>& Ks,
                const std::vector<T>& buf, const std::vector<T>& srv, std::size_t s,
                std::size_t t, const T& w, std::vector<PoolStart<T>>& out) {
    const std::vector<std::size_t>& ps = pool.pools[s - 1];
    std::size_t k = 0;
    while (k < ps.size() && ps[k] != t) ++k;
    const std::vector<T>& a = pool.alpha[s - 1][k];
    for (std::size_t j = 0; j < a.size(); ++j) {
        if (!(num_traits<T>::to_double(a[j]) > 0)) continue;
        PoolStart<T> st{buf, srv, T(w * a[j]), s};
        st.srv[Ks[s - 1] + pool.off[s - 1][k] + j] += num_traits<T>::from_int(1);
        out.push_back(st);
    }
}

/** The freed server of pool t takes the next compatible waiting job, in the discipline's order. */
template <class T>
std::vector<PoolStart<T>> pool_serve_next(const NetworkStruct<T>& sn, const CtmcPool<T>& pool,
                                          SchedStrategy sched, const std::vector<std::size_t>& Ks,
                                          const std::vector<T>& buf, const std::vector<T>& srv,
                                          std::size_t t) {
    const std::size_t R = sn.nclasses;
    const T one = num_traits<T>::from_int(1), zero = num_traits<T>::from_int(0);
    std::vector<PoolStart<T>> out;
    if (sched == SchedStrategy::SIRO) {
        double tot = 0;
        for (std::size_t s = 0; s < R; ++s)
            if (pool.compat[t - 1][s]) tot += num_traits<T>::to_double(buf[s]);
        if (tot <= 0) {
            out.push_back(PoolStart<T>{buf, srv, one, 0});
            return out;
        }
        for (std::size_t s = 0; s < R; ++s) {
            const double bs = num_traits<T>::to_double(buf[s]);
            if (!pool.compat[t - 1][s] || bs <= 0) continue;
            std::vector<T> b = buf;
            b[s] -= one;
            pool_start(pool, Ks, b, srv, s + 1, t, num_traits<T>::from_double(bs / tot), out);
        }
        return out;
    }
    std::vector<std::size_t> pos;
    for (std::size_t p = 0; p < buf.size(); ++p) {
        const long c = static_cast<long>(num_traits<T>::to_double(buf[p]) + 0.5);
        if (c >= 1 && static_cast<std::size_t>(c) <= R && pool.compat[t - 1][c - 1]) pos.push_back(p);
    }
    if (pos.empty()) {
        out.push_back(PoolStart<T>{buf, srv, one, 0});
        return out;
    }
    const auto cls_at = [&](std::size_t p) {
        return static_cast<std::size_t>(num_traits<T>::to_double(buf[p]) + 0.5);
    };
    if (sched == SchedStrategy::HOL || sched == SchedStrategy::LCFSPRIO) {
        int best = sn.classes[cls_at(pos[0]) - 1].prio;
        for (std::size_t i = 1; i < pos.size(); ++i)
            best = std::min(best, sn.classes[cls_at(pos[i]) - 1].prio);  // lower value, higher priority
        std::vector<std::size_t> keep;
        for (std::size_t i = 0; i < pos.size(); ++i)
            if (sn.classes[cls_at(pos[i]) - 1].prio == best) keep.push_back(pos[i]);
        pos.swap(keep);
    }
    // LCFS takes the leftmost (newest) job, the others the rightmost (oldest)
    const bool lcfs = sched == SchedStrategy::LCFS || sched == SchedStrategy::LCFSPRIO;
    const std::size_t p = lcfs ? pos.front() : pos.back();
    const std::size_t s = cls_at(p);
    std::vector<T> b(1, zero);
    for (std::size_t q = 0; q < buf.size(); ++q)
        if (q != p) b.push_back(buf[q]);
    pool_start(pool, Ks, b, srv, s, t, one, out);
    return out;
}

}  // namespace pool_detail

/**
 * Port of `State.afterEventStationPool`: ARV, DEP and PHASE at a station whose
 * heterogeneous server pools `ctmc::ctmc_pools` rewrote (`sn.ctmcpool`). The row is
 * [buffer | servers | pool order]: the buffer holds the WAITING jobs only (class ids
 * right-aligned, the rightmost the oldest; per-class counts under SIRO), and the
 * class-r server block holds one sub-block of phases per compatible pool. LDES
 * semantics: an arrival takes a compatible pool with a free server, chosen by the
 * HeteroSchedPolicy (ORDER lowest index, ALFS least flexible, FSF fastest, RAIS
 * uniform, ALIS/FAIRNESS first of the rotating order, rotated only when there was
 * more than one candidate), or waits; a freed server of pool t takes the first
 * waiting job, in the discipline's order, that t can serve.
 */
template <class T>
EventOutcome<T> after_event_station_pool(const NetworkStruct<T>& sn, std::size_t ind,
                                         const std::vector<T>& inspace, EventType event,
                                         std::size_t cls) {
    using pool_detail::PoolStart;
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    const CtmcPool<T>& pool = sn.ctmcpool.at(ind);
    const SchedStrategy sched = sn.stations[ist - 1].sched;
    const T one = num_traits<T>::from_int(1), minus_one = num_traits<T>::from_int(-1);
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());
    const std::vector<T> buf(inspace.begin(), inspace.begin() + L.bufw);
    const std::vector<T> srv(inspace.begin() + L.bufw, inspace.begin() + L.bufw + L.srvw);
    const std::vector<T> var(inspace.begin() + L.bufw + L.srvw, inspace.end());
    const std::vector<std::size_t>& myp = pool.pools[cls - 1];
    EventOutcome<T> out;
    const auto emit = [&](const std::vector<T>& b, const std::vector<T>& s, const std::vector<T>& v,
                          const T& rate, const T& prob, std::size_t started) {
        std::vector<T> row = b;
        row.insert(row.end(), s.begin(), s.end());
        row.insert(row.end(), v.begin(), v.end());
        out.space.push_back(row);
        out.rate.push_back(rate);
        out.prob.push_back(prob);
        tag_last(out, started, 0);
    };
    if (myp.empty()) return out;  // the class is not served here
    if (event == EventType::ARV) {
        const std::pair<T, std::vector<T>> mg = to_marginal_aggr(sn, ind, inspace);
        const double ni = num_traits<T>::to_double(mg.first);
        const double nir = num_traits<T>::to_double(mg.second[cls - 1]);
        if (is_physical_capacity(sn, ist, cls) &&
            (ni >= sn.cap[ist - 1] || nir >= sn.classcap[ist - 1][cls - 1])) {
            // a lost job leaves the state unchanged, so the arrival still fires; else blocked
            if (arrival_is_lost(sn, ist, cls)) emit(buf, srv, var, minus_one, one, 0);
            pad_tags(out);
            return out;
        }
        std::vector<double> busy(pool.ntypes, 0.0);
        for (std::size_t r = 0; r < R; ++r)
            for (std::size_t k = 0; k < pool.pools[r].size(); ++k)
                for (std::size_t j = 0; j < pool.len[r][k]; ++j)
                    busy[pool.pools[r][k] - 1] +=
                        num_traits<T>::to_double(srv[L.Ks[r] + pool.off[r][k] + j]);
        std::vector<std::size_t> cand;
        for (std::size_t k = 0; k < myp.size(); ++k)
            if (busy[myp[k] - 1] < pool.count[myp[k] - 1]) cand.push_back(myp[k]);
        if (cand.empty()) {
            // no free compatible server: the job waits
            std::vector<T> b = buf;
            if (sched == SchedStrategy::SIRO) {
                b[cls - 1] += one;
            } else {
                std::size_t slot = 0;  // 1-based index of the last empty slot
                for (std::size_t q = 0; q < b.size(); ++q)
                    if (num_traits<T>::to_double(b[q]) == 0) slot = q + 1;
                if (slot == 0) {
                    b.insert(b.begin(), num_traits<T>::from_int(0));
                    slot = 1;
                }
                b[slot - 1] = num_traits<T>::from_int(static_cast<long>(cls));
            }
            emit(b, srv, var, minus_one, one, 0);
            pad_tags(out);
            return out;
        }
        std::vector<std::size_t> choice(1, cand[0]);
        std::vector<T> pchoice(1, one);
        std::vector<T> varc = var;
        if (cand.size() > 1) {
            switch (pool.policy) {
                case lang::HeteroSchedPolicy::ALFS:
                    for (std::size_t q = 0; q < pool.alfsorder.size(); ++q)
                        if (std::find(cand.begin(), cand.end(), pool.alfsorder[q]) != cand.end()) {
                            choice[0] = pool.alfsorder[q];
                            break;
                        }
                    break;
                case lang::HeteroSchedPolicy::FSF: {
                    std::size_t at = 0;  // the first maximum wins ties
                    for (std::size_t q = 1; q < cand.size(); ++q)
                        if (pool.fsfrate[cand[q] - 1][cls - 1] > pool.fsfrate[cand[at] - 1][cls - 1]) at = q;
                    choice[0] = cand[at];
                    break;
                }
                case lang::HeteroSchedPolicy::RAIS:
                    choice = cand;
                    pchoice.assign(cand.size(), num_traits<T>::from_double(1.0 / static_cast<double>(cand.size())));
                    break;
                case lang::HeteroSchedPolicy::ALIS:
                case lang::HeteroSchedPolicy::FAIRNESS:
                    if (pool.rotate) {
                        const std::size_t vp = varc.size() - 1;
                        const std::size_t pid =
                            static_cast<std::size_t>(num_traits<T>::to_double(varc[vp]) + 0.5);
                        std::vector<std::size_t> ord = pool.perms.at(pid - 1);
                        for (std::size_t q = 0; q < ord.size(); ++q)
                            if (std::find(cand.begin(), cand.end(), ord[q]) != cand.end()) {
                                choice[0] = ord[q];
                                ord.erase(ord.begin() + static_cast<std::ptrdiff_t>(q));
                                ord.push_back(choice[0]);
                                break;
                            }
                        varc[vp] = num_traits<T>::from_int(static_cast<long>(pool.perm_index(ord)));
                    }
                    break;
                default:
                    break;  // ORDER: the lowest index
            }
        }
        std::vector<PoolStart<T>> starts;
        for (std::size_t c = 0; c < choice.size(); ++c)
            pool_detail::pool_start(pool, L.Ks, buf, srv, cls, choice[c], pchoice[c], starts);
        for (std::size_t i = 0; i < starts.size(); ++i)
            emit(starts[i].buf, starts[i].srv, varc, minus_one, starts[i].p, cls);
        pad_tags(out);
        return out;
    }
    for (std::size_t k = 0; k < myp.size(); ++k) {
        const std::size_t t = myp[k];
        for (std::size_t j = 0; j < pool.len[cls - 1][k]; ++j) {
            const std::size_t col = L.Ks[cls - 1] + pool.off[cls - 1][k] + j;
            const T nj = srv[col];
            if (!(num_traits<T>::to_double(nj) > 0)) continue;
            if (event == EventType::DEP) {
                const T ex = pool.exit[cls - 1][k][j];
                if (!(num_traits<T>::to_double(ex) > 0)) continue;
                std::vector<T> sd = srv;
                sd[col] -= one;
                const std::vector<PoolStart<T>> nx =
                    pool_detail::pool_serve_next(sn, pool, sched, L.Ks, buf, sd, t);
                for (std::size_t b = 0; b < nx.size(); ++b)
                    emit(nx[b].buf, nx[b].srv, var, T(ex * nj * nx[b].p), one, nx[b].cls);
            } else if (event == EventType::PHASE) {
                const Matrix<T>& D0 = pool.D0[cls - 1][k];
                for (std::size_t jd = 0; jd < pool.len[cls - 1][k]; ++jd) {
                    if (jd == j || !(num_traits<T>::to_double(D0(j, jd)) > 0)) continue;
                    std::vector<T> sp = srv;
                    sp[col] -= one;
                    sp[L.Ks[cls - 1] + pool.off[cls - 1][k] + jd] += one;
                    emit(buf, sp, var, T(D0(j, jd) * nj), one, 0);
                }
            }
        }
    }
    pad_tags(out);
    return out;
}

namespace rr_detail {

/**
 * `sub_bufpush`: put (class R, phase K) at the TAIL of a paired buffer, the
 * rightmost empty pair (the oldest job is on the right). A full buffer is
 * widened by one pair on the LEFT, which is how the reference grows it; the
 * state-space walkers left-pad every row to the node's widest one, and every
 * block is measured from the right, so the extra pair shifts nothing.
 */
template <class T>
std::vector<T> bufpush(std::vector<T> buf, std::size_t r, std::size_t k) {
    std::size_t e = static_cast<std::size_t>(-1);
    for (std::size_t j = 0; 2 * j + 1 < buf.size(); ++j)
        if (num_traits<T>::to_double(buf[2 * j]) == 0) e = j;
    if (e == static_cast<std::size_t>(-1)) {
        buf.insert(buf.begin(), 2, num_traits<T>::from_int(0));
        e = 0;
    }
    buf[2 * e] = num_traits<T>::from_int(static_cast<long>(r));
    buf[2 * e + 1] = num_traits<T>::from_int(static_cast<long>(k));
    return buf;
}

/** One successor of `promote`: the row, its probability and the started class (0 for none). */
template <class T>
struct Promoted {
    std::vector<T> row;
    T prob;
    std::size_t start;
};

/**
 * `sub_promote`: move the HEAD of the buffer (its rightmost non-empty pair)
 * into service with a fresh quantum, one successor per quantum entry phase.
 * With an empty buffer the row is returned unchanged with probability 1.
 */
template <class T>
std::vector<Promoted<T>> promote(const std::vector<T>& y, std::size_t bufw, std::size_t srv0,
                                 const std::vector<std::size_t>& Ks, std::size_t rroff,
                                 const RrInfo<T>& ri) {
    const T one = num_traits<T>::from_int(1);
    std::vector<Promoted<T>> out;
    std::size_t h = static_cast<std::size_t>(-1);
    for (std::size_t j = 0; 2 * j + 1 < bufw; ++j)
        if (num_traits<T>::to_double(y[2 * j]) > 0) h = j;
    if (h == static_cast<std::size_t>(-1)) {
        out.push_back(Promoted<T>{y, one, 0});
        return out;
    }
    const std::size_t c = static_cast<std::size_t>(num_traits<T>::to_double(y[2 * h]));
    const std::size_t kc = static_cast<std::size_t>(num_traits<T>::to_double(y[2 * h + 1]));
    std::vector<T> z = y;
    // buf = [0, 0, buf before the head, buf after the head]
    for (std::size_t b = 2 * h + 1; b >= 2; --b) z[b] = z[b - 2];
    z[0] = num_traits<T>::from_int(0);
    z[1] = num_traits<T>::from_int(0);
    z[srv0 + Ks[c - 1] + (kc - 1)] += one;
    const std::vector<T>& qa = ri.qa[c - 1];
    for (std::size_t q = 0; q < ri.Q[c - 1]; ++q) {
        if (!(num_traits<T>::to_double(qa[q]) > 0)) continue;
        std::vector<T> w = z;
        w[rroff + ri.col(c - 1, kc - 1, q)] += one;
        out.push_back(Promoted<T>{w, qa[q], c});
    }
    return out;
}

}  // namespace rr_detail

/**
 * Port of `State.afterEventStationRR`: round robin with a finite quantum
 * (Haverkort 1998, Sect. 6.4) at one state row.
 *
 * The row is the FCFS preempt-resume layout [paired buffer | server | vars],
 * with the quantum block m(r,k,q) inside the vars (`rr_info`). The events:
 *
 *   ARV    an idle server takes the job in its entry phase k and a quantum
 *          entry phase q (prob pie(k)*qa(q)); a busy one queues it at the tail.
 *   DEP    a completion in (k,q) at rate scale*m*mu(k)*phi(k), then the head
 *          of the buffer enters service with a fresh quantum.
 *   PHASE  a service phase move k->kd at rate scale*m*D0(k,kd), a quantum
 *          phase move q->qd at rate m*T(q,qd), and the quantum EXPIRY at rate
 *          m*t(q): with nobody waiting the job simply restarts its quantum,
 *          otherwise it is preempted (phase kept) to the tail and the head is
 *          promoted. The quantum runs in real time, so it is not scaled by the
 *          load or class dependence.
 *
 * Refused by name: a non-phase-type quantum (LINE:unsupported:Det), a
 * Markov-modulated service (LINE:unsupported:MAP), signal arrivals, balking,
 * and every other event (LINE:unsupported:SchedStrategy_RR).
 */
template <class T>
EventOutcome<T> after_event_station_rr(const NetworkStruct<T>& sn, std::size_t ind,
                                       const std::vector<T>& x, EventType event, std::size_t cls) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const std::string& nodename = sn.nodes[ind - 1].name;
    EventOutcome<T> out;

    const RrInfo<T> ri = rr_info(sn, ind);
    for (std::size_t r = 0; r < R; ++r)
        if (!ri.markovian[r])
            throw UnsupportedError(ErrorKind{"Det"},
                "The quantum of class " + sn.classes[r].name + " at round-robin station " + nodename +
                " has no renewal phase-type form, so it has no state-space representation. Use a "
                "phase-type quantum (Exp, Erlang, HyperExp, APH, Coxian, PH) or simulate the model.");
    for (std::size_t r = 0; r < R && r < sn.nvars[ind - 1].size(); ++r)
        if (sn.nvars[ind - 1][r] > 0)
            throw UnsupportedError(ErrorKind{"MAP"},
                "Round-robin station " + nodename + " has a Markov-modulated (MAP) service, whose "
                "modulating phase would have to survive the quantum preemptions; this is not encoded.");
    if (event != EventType::ARV && event != EventType::DEP && event != EventType::PHASE)
        throw UnsupportedError(ErrorKind{"SchedStrategy_RR"},
            std::string("Event ") + lang::event_to_text(event) + " is not supported at round-robin station " +
            nodename + " (no reneging, retrial, breakdown or switchover at an RR queue).");

    const RowLayout<T> L = row_layout(sn, ind, x.size());
    const std::size_t bufw = L.bufw;
    const std::size_t srv0 = bufw;
    const std::size_t rroff = bufw + L.srvw + ri.boff;
    const std::size_t c0 = cls - 1;
    const auto srvc = [&](std::size_t r0, std::size_t k0) { return srv0 + L.Ks[r0] + k0; };
    const auto blk = [&](std::size_t r0, std::size_t k0, std::size_t q0) { return rroff + ri.col(r0, k0, q0); };
    const auto push = [&](const std::vector<T>& row, const T& rate, const T& prob, std::size_t st,
                          std::size_t pr) {
        out.space.push_back(row);
        out.rate.push_back(rate);
        out.prob.push_back(prob);
        tag_last(out, st, pr);
    };

    std::size_t nbufjobs = 0;
    double nsrv = 0;
    std::vector<T> nir(R, zero);
    for (std::size_t b = 0; b + 1 < bufw; b += 2) {
        const double tag = num_traits<T>::to_double(x[b]);
        if (tag > 0) {
            ++nbufjobs;
            const std::size_t c = static_cast<std::size_t>(tag);
            if (c >= 1 && c <= R) nir[c - 1] += one;
        }
    }
    for (std::size_t r = 0; r < R; ++r)
        for (std::size_t k = 0; k < L.K[r]; ++k) {
            nsrv += num_traits<T>::to_double(x[srvc(r, k)]);
            nir[r] += x[srvc(r, k)];
        }
    const double ni = static_cast<double>(nbufjobs) + nsrv;
    const double S = sn.stations[ist - 1].nservers;
    const T scale = ni <= 0 ? one : T(lld_factor(sn, ist, ni) * cd_factor(sn, ist, nir, cls));

    switch (event) {
        case EventType::ARV: {
            if (sn.issignal.size() >= cls && sn.issignal[c0])
                throw UnsupportedError(ErrorKind{"Signal"},
                    "Signal (negative customer) arrivals are not supported at round-robin station " + nodename + ".");
            const Station<T>& st = sn.stations[ist - 1];
            if (st.balking.size() > c0 && st.balking[c0].strategy != lang::BalkingStrategy::NONE)
                throw UnsupportedError(ErrorKind{"Balking"},
                    "Balking is not supported at round-robin station " + nodename + ".");
            const double cap = sn.cap.size() >= ist ? sn.cap[ist - 1] : std::numeric_limits<double>::infinity();
            const double ccap = (sn.classcap.size() >= ist && sn.classcap[ist - 1].size() > c0)
                                    ? sn.classcap[ist - 1][c0]
                                    : std::numeric_limits<double>::infinity();
            if (ni + 1 > cap || num_traits<T>::to_double(nir[c0]) + 1 > ccap) {
                // LOST: a self-loop, so the offered job reaches the arrival
                // statistic. BLOCKED, or beyond the cutoff: no successor.
                if (is_physical_capacity(sn, ist, cls) && arrival_is_lost(sn, ist, cls))
                    push(x, T(-one), one, 0, 0);
                break;
            }
            const std::vector<T> pie = entry_phase_dist(sn, ist, cls);
            const std::vector<T> buf(x.begin(), x.begin() + static_cast<std::ptrdiff_t>(bufw));
            for (std::size_t ke = 0; ke < pie.size() && ke < L.K[c0]; ++ke) {
                if (!(num_traits<T>::to_double(pie[ke]) > 0)) continue;
                if (nsrv < S) {
                    const std::vector<T>& qa = ri.qa[c0];
                    for (std::size_t q = 0; q < ri.Q[c0]; ++q) {
                        if (!(num_traits<T>::to_double(qa[q]) > 0)) continue;
                        std::vector<T> y = x;
                        y[srvc(c0, ke)] += one;
                        y[blk(c0, ke, q)] += one;
                        push(y, T(-one), T(pie[ke] * qa[q]), cls, 0);
                    }
                } else {
                    std::vector<T> y = rr_detail::bufpush(buf, cls, ke + 1);
                    y.insert(y.end(), x.begin() + static_cast<std::ptrdiff_t>(bufw), x.end());
                    push(y, T(-one), pie[ke], 0, 0);
                }
            }
            break;
        }
        case EventType::DEP: {
            const std::pair<std::vector<T>, std::vector<T>> mp = phase_rates(sn, ist, cls);
            for (std::size_t k = 0; k < mp.first.size() && k < L.K[c0]; ++k) {
                const T tk = T(mp.first[k] * mp.second[k]);
                if (!(num_traits<T>::to_double(tk) > 0)) continue;
                for (std::size_t q = 0; q < ri.Q[c0]; ++q) {
                    const T m = x[blk(c0, k, q)];
                    if (!(num_traits<T>::to_double(m) > 0)) continue;
                    std::vector<T> y = x;
                    y[srvc(c0, k)] -= one;
                    y[blk(c0, k, q)] -= one;
                    const std::vector<rr_detail::Promoted<T>> ys = rr_detail::promote(y, bufw, srv0, L.Ks, rroff, ri);
                    for (std::size_t j = 0; j < ys.size(); ++j)
                        push(ys[j].row, T(scale * m * tk * ys[j].prob), one, ys[j].start, 0);
                }
            }
            break;
        }
        case EventType::PHASE: {
            const Matrix<T>& D0 = sn.service[ist - 1][c0].D0;
            const Matrix<T>& QT = ri.qT[c0];
            const std::vector<T>& tq = ri.qt[c0];
            const std::vector<T>& qa = ri.qa[c0];
            const std::size_t Kc = L.K[c0], Qc = ri.Q[c0];
            for (std::size_t k = 0; k < Kc; ++k)
                for (std::size_t q = 0; q < Qc; ++q) {
                    const T m = x[blk(c0, k, q)];
                    if (!(num_traits<T>::to_double(m) > 0)) continue;
                    // service phase move, the quantum phase kept
                    for (std::size_t kd = 0; kd < Kc && k < D0.rows(); ++kd) {
                        if (kd == k || kd >= D0.cols() || !(num_traits<T>::to_double(D0(k, kd)) > 0)) continue;
                        std::vector<T> y = x;
                        y[srvc(c0, k)] -= one;
                        y[srvc(c0, kd)] += one;
                        y[blk(c0, k, q)] -= one;
                        y[blk(c0, kd, q)] += one;
                        push(y, T(scale * m * D0(k, kd)), one, 0, 0);
                    }
                    // quantum phase move, the service phase kept
                    for (std::size_t qd = 0; qd < Qc; ++qd) {
                        if (qd == q || !(num_traits<T>::to_double(QT(q, qd)) > 0)) continue;
                        std::vector<T> y = x;
                        y[blk(c0, k, q)] -= one;
                        y[blk(c0, k, qd)] += one;
                        push(y, T(m * QT(q, qd)), one, 0, 0);
                    }
                    // quantum expiry
                    if (!(num_traits<T>::to_double(tq[q]) > 0)) continue;
                    std::vector<T> y = x;
                    y[srvc(c0, k)] -= one;
                    y[blk(c0, k, q)] -= one;
                    if (nbufjobs == 0) {
                        // nobody waits: the job keeps the server with a fresh
                        // quantum; a restart in the same phase is a self-loop
                        for (std::size_t qd = 0; qd < Qc; ++qd) {
                            if (qd == q || !(num_traits<T>::to_double(qa[qd]) > 0)) continue;
                            std::vector<T> z = y;
                            z[srvc(c0, k)] += one;
                            z[blk(c0, k, qd)] += one;
                            push(z, T(m * tq[q] * qa[qd]), one, 0, 0);
                        }
                    } else {
                        const std::vector<rr_detail::Promoted<T>> ys = rr_detail::promote(y, bufw, srv0, L.Ks, rroff, ri);
                        for (std::size_t j = 0; j < ys.size(); ++j) {
                            const std::vector<T> b(ys[j].row.begin(),
                                                   ys[j].row.begin() + static_cast<std::ptrdiff_t>(bufw));
                            std::vector<T> z = rr_detail::bufpush(b, cls, k + 1);
                            z.insert(z.end(), ys[j].row.begin() + static_cast<std::ptrdiff_t>(bufw), ys[j].row.end());
                            push(z, T(m * tq[q] * ys[j].prob), one, ys[j].start, cls);
                        }
                    }
                }
            break;
        }
        default:
            break;
    }
    // One width per outcome, left-padded as the reference's `sub_append` does.
    std::size_t wmax = 0;
    for (std::size_t i = 0; i < out.space.size(); ++i) wmax = std::max(wmax, out.space[i].size());
    for (std::size_t i = 0; i < out.space.size(); ++i)
        if (out.space[i].size() < wmax) out.space[i].insert(out.space[i].begin(), wmax - out.space[i].size(), zero);
    pad_tags(out);
    return out;
}

template <class T>
EventOutcome<T> after_event_station_base(const NetworkStruct<T>& sn, std::size_t ind,
                                         const std::vector<T>& inspace, EventType event,
                                         std::size_t cls, bool no_promote = false,
                                         const T& aux_rate = num_traits<T>::from_int(0)) {
    // MATCHING (FCFM) stations keep an ordered word of (class, patience phase)
    // pairs and pair jobs off on arrival (matching_station.h): ARV matches or
    // enqueues, PHASE and RENEGE move the patience of a waiting job, and no
    // other event (DEP included) has a successor.
    if (matching::is_matching_node(sn, ind)) {
        EventOutcome<T> out;
        matching::after_event(sn, ind, inspace, event, cls, out.space, out.rate, out.prob);
        pad_tags(out);
        return out;
    }
    // SERVER BREAKDOWN, `afterEventStation.m:36-65`. A down server (trailing
    // status 0) does not serve, so DEP and PHASE produce nothing -- unless a
    // degraded down-server rate is configured for the class, in which case the
    // up-server outcome is computed below and its rates rescaled by
    // downRate/upRate. Gating here keeps every scheduling branch unaware of it.
    if ((event == EventType::DEP || event == EventType::PHASE) && !inspace.empty() &&
        sn.has_breakdown_node(ind) &&
        num_traits<T>::to_double(inspace[breakdown_status_col(sn, ind, inspace)]) == 0) {
        const std::size_t ist = sn.nodes[ind - 1].station;
        const T down = sn.breakdownparam.at(ist).down_rate_of(cls);
        if (!(down > num_traits<T>::from_int(0))) return EventOutcome<T>();
        const T upr = sn.rates(ist - 1, cls - 1);
        const double upd = num_traits<T>::to_double(upr);
        if (!std::isfinite(upd) || !(upd > 0.0))
            throw InputError("Station '" + sn.nodes[ind - 1].name +
                             "' declares a down-server service rate for class '" +
                             sn.classes[cls - 1].name +
                             "' but has no finite up-server service rate to rescale.");
        // Evaluate the UP handler on the same row with the status set to up, then
        // put the status back to down in every successor: the outage does not end
        // because a job completed.
        std::vector<T> upspace = inspace;
        upspace.back() = num_traits<T>::from_int(1);
        EventOutcome<T> o =
            after_event_station_base(sn, ind, upspace, event, cls, no_promote, aux_rate);
        const T scale = T(down / upr);
        for (std::size_t i = 0; i < o.space.size(); ++i) {
            if (!o.space[i].empty()) o.space[i].back() = num_traits<T>::from_int(0);
            o.rate[i] = T(o.rate[i] * scale);
        }
        return o;
    }
    // heterogeneous server pools rewritten for the CTMC (`ctmc::ctmc_pools`)
    if ((event == EventType::ARV || event == EventType::DEP || event == EventType::PHASE) &&
        !sn.ctmcpool.empty() && sn.ctmcpool.count(ind))
        return after_event_station_pool(sn, ind, inspace, event, cls);
    // ROUND ROBIN with a finite quantum keeps a quantum-phase block next to the
    // FCFS preempt-resume layout and is handled on its own, as
    // `afterEventStation.m` hands it to `afterEventStationRR`.
    {
        const std::size_t ist = sn.nodes[ind - 1].station;
        if (ist != 0 && sn.stations[ist - 1].sched == SchedStrategy::RR) {
            if (no_promote)
                throw UnsupportedError(ErrorKind{"SchedStrategy_RR"},
                    "Immediate feedback (a self-loop that keeps the server) is not supported at "
                    "round-robin station " + sn.nodes[ind - 1].name + ".");
            EventOutcome<T> out = after_event_station_rr(sn, ind, inspace, event, cls);
            if (event == EventType::DEP) rr_advance_row(sn, ind, cls, out.space);
            return out;
        }
    }
    switch (event) {
        case EventType::ARV:
            // A signal class arriving is not an arrival at all: it removes
            // jobs and is annihilated, so it never reaches the scheduling
            // branches. A REPLY signal is the exception -- it completes a
            // synchronous call and then joins as an ordinary job.
            if (sn.issignal.size() >= cls && sn.issignal[cls - 1]) {
                if (!(sn.signaltype.size() >= cls &&
                      sn.signaltype[cls - 1] == lang::SignalType::REPLY))
                    return after_event_station_signal(sn, ind, inspace, cls);
                // A REPLY takes the reply path only at a station that actually
                // holds a block for it; elsewhere it is a plain job class and
                // falls through to ordinary arrival handling.
                if (reply_block_info(sn, ind).width > 0)
                    return after_event_station_reply(sn, ind, inspace, cls);
            }
            {
                EventOutcome<T> out = after_event_station_arv(sn, ind, inspace, cls);
                apply_station_balking(sn, ind, inspace, cls, out);
                apply_station_orbit_join(sn, ind, inspace, cls, out);
                return out;
            }
        case EventType::DEP: {
            EventOutcome<T> out = after_event_station_dep(sn, ind, inspace, cls, no_promote);
            // Orbital search at a retrial station: the freed server may take an
            // orbiting job instead of staying idle (afterEventStation.m DEP).
            if (!no_promote) apply_station_orbital_search(sn, ind, inspace, out);
            // ROUND-ROBIN DISPATCH advances on every completion, which is what
            // makes the next destination deterministic; the generator then reads
            // the pointer OUT OF THIS SUCCESSOR to pick the link. Without the
            // advance the pointer is a frozen coordinate and every job takes the
            // same link, which is random routing with the wrong support rather
            // than round robin. Reference: `afterEventStation.m:632-658`.
            rr_advance_row(sn, ind, cls, out.space);
            // TRUE BAS: the held-job block (one counter per target code, see
            // NetworkStruct::bas_marker_codes) rides through this event
            // UNCHANGED. Splitting a departure into the transfer of a held job
            // (1e7, decrementing its code) and a fresh completion (rate scaled by
            // the free share of the class in service) is the caller's job, since
            // only the caller sees the destination's occupancy and which target
            // the outcome reaches (BUG-110; solver_ctmc.h, bas_dep_variants).
            return out;
        }
        case EventType::PHASE:
            return after_event_station_phase(sn, ind, inspace, cls);
        case EventType::RENEGE:
            return after_event_station_renege(sn, ind, inspace, cls, aux_rate);
        case EventType::RETRY:
            return after_event_station_retry(sn, ind, inspace, cls, aux_rate);
        case EventType::SWITCH:
            return after_event_station_switch(sn, ind, inspace, cls);
        case EventType::FAILURE:
            return after_event_station_breakdown(sn, ind, inspace, false, aux_rate);
        case EventType::REPAIR:
            return after_event_station_breakdown(sn, ind, inspace, true, aux_rate);
        case EventType::LOCAL:
            return EventOutcome<T>();  // a dummy event moves nothing
        default:
            throw UnsupportedError(ErrorKind{"Event"}, std::string("after_event_station: the ") +
                                   lang::event_to_text(event) +
                                   " event is not ported yet");
    }
}

namespace blocks_events {

/** Jobs in service in a station row: the server block's total. */
template <class T>
double srv_count(const RowLayout<T>& L, const std::vector<T>& row) {
    double c = 0;
    for (std::size_t j = 0; j < L.srvw; ++j) c += num_traits<T>::to_double(row[L.bufw + j]);
    return c;
}

template <class T>
bool buffer_empty(const RowLayout<T>& L, const std::vector<T>& row) {
    for (std::size_t b = 0; b < L.bufw; ++b)
        if (num_traits<T>::to_double(row[b]) > 0) return false;
    return true;
}

template <class T>
double block_sum(const std::vector<T>& row, std::size_t w) {
    double s = 0;
    for (std::size_t k = 0; k < w; ++k) s += num_traits<T>::to_double(row[row.size() - w + k]);
    return s;
}

/**
 * Servers held at `ind` by synchronous calls awaiting a REPLY (python
 * `setup_delayoff._held`). A held server is neither idle nor in the setup
 * block: it finished a job and waits for the reply, so an arrival cannot take
 * it and a departure cannot start its delay-off.
 */
template <class T>
double held_servers(const NetworkStruct<T>& sn, std::size_t ind, const RowLayout<T>& L,
                    const std::vector<T>& row) {
    if (row.size() <= L.bufw + L.srvw) return 0.0;
    const std::vector<T> var(row.begin() + L.bufw + L.srvw, row.end());
    return reply_blocked(sn, ind, var);
}

/**
 * The calling class whose held server a REPLY of class `cls` releases at `ind`,
 * or 0 when `cls` answers no call held there (python `_calling_class`).
 */
template <class T>
std::size_t calling_class(const NetworkStruct<T>& sn, std::size_t ind, std::size_t cls) {
    if (ind == 0 || sn.replyblock.size() < ind) return 0;
    const std::vector<bool>& rb = sn.replyblock[ind - 1];
    for (std::size_t r = 1; r <= rb.size() && r <= sn.syncreply.size(); ++r)
        if (sn.syncreply[r - 1] == cls && rb[r - 1]) return r;
    return 0;
}

/** True when a class-`cls` departure from `ind` keeps its server for a synchronous call. */
template <class T>
bool holds_call(const NetworkStruct<T>& sn, std::size_t ind, std::size_t cls) {
    return ind >= 1 && sn.replyblock.size() >= ind && sn.replyblock[ind - 1].size() >= cls &&
           cls >= 1 && sn.replyblock[ind - 1][cls - 1];
}

/** Append one successor with its tags. */
template <class T>
void push(EventOutcome<T>& out, const std::vector<T>& row, const T& rate, const T& prob,
          const std::vector<std::size_t>& start, const std::vector<std::size_t>& preempt) {
    out.space.push_back(row);
    out.rate.push_back(rate);
    out.prob.push_back(prob);
    out.start.push_back(start);
    out.preempt.push_back(preempt);
}

/**
 * Pre-arrival moves of the setup block (python `setup_arrival_variants`): with
 * an idle ACTIVE server the row is unchanged; with none, a DELAYOFF server
 * (uniformly among them) is woken and serves the job at once; with none in
 * DELAYOFF, an OFF server starts the ARRIVING class's setup in a phase drawn
 * from its initial vector, and the job waits.
 */
template <class T>
std::vector<std::pair<std::vector<T>, T>> setup_arrival_variants(const NetworkStruct<T>& sn,
                                                                 std::size_t ind,
                                                                 const SetupInfo<T>& si,
                                                                 const RowLayout<T>& L,
                                                                 const std::vector<T>& row,
                                                                 std::size_t cls) {
    const T one = num_traits<T>::from_int(1);
    std::vector<std::pair<std::vector<T>, T>> out;
    if (calling_class(sn, ind, cls) > 0) {
        // a REPLY brings back the server its call held: it wakes nobody
        out.push_back(std::make_pair(row, one));
        return out;
    }
    const std::size_t base = row.size() - si.width;
    // servers held for pending replies are neither idle nor in the block
    const double active =
        static_cast<double>(si.c) - block_sum(row, si.width) - held_servers(sn, ind, L, row);
    if (srv_count(L, row) < active) {
        out.push_back(std::make_pair(row, one));
        return out;
    }
    double nd = 0;
    for (typename std::map<std::size_t, SetupLaw<T>>::const_iterator it = si.delay.begin();
         it != si.delay.end(); ++it)
        for (std::size_t k = 0; k < it->second.S.rows(); ++k)
            nd += num_traits<T>::to_double(row[base + it->second.off + k]);
    if (nd > 0) {
        for (typename std::map<std::size_t, SetupLaw<T>>::const_iterator it = si.delay.begin();
             it != si.delay.end(); ++it)
            for (std::size_t k = 0; k < it->second.S.rows(); ++k) {
                const double n = num_traits<T>::to_double(row[base + it->second.off + k]);
                if (!(n > 0)) continue;
                std::vector<T> nr = row;
                nr[base + it->second.off + k] -= one;
                out.push_back(std::make_pair(nr, num_traits<T>::from_double(n / nd)));
            }
        return out;
    }
    const typename std::map<std::size_t, SetupLaw<T>>::const_iterator su = si.setup.find(cls);
    if (num_traits<T>::to_double(row[base]) > 0 && su != si.setup.end()) {
        for (std::size_t k = 0; k < su->second.S.rows(); ++k) {
            if (!(num_traits<T>::to_double(su->second.alpha[k]) > 0)) continue;
            std::vector<T> nr = row;
            nr[base] -= one;
            nr[base + su->second.off + k] += one;
            out.push_back(std::make_pair(nr, su->second.alpha[k]));
        }
        return out;
    }
    out.push_back(std::make_pair(row, one));
    return out;
}

/**
 * Post-departure moves (python `setup_departure_variants`): a server freed onto
 * an empty buffer starts the DEPARTING class's delay-off.
 *
 * Synchronous calls: a REPLY leaving releases the server its call held, and
 * that server finished a job of the CALLING class, whose delay-off law it
 * follows; a calling class's own departure keeps its server for the reply, so
 * it frees none and starts no delay-off.
 */
template <class T>
std::vector<std::pair<std::vector<T>, T>> setup_departure_variants(const NetworkStruct<T>& sn,
                                                                   std::size_t ind,
                                                                   const SetupInfo<T>& si,
                                                                   const RowLayout<T>& L,
                                                                   const std::vector<T>& row,
                                                                   std::size_t cls) {
    const T one = num_traits<T>::from_int(1);
    std::vector<std::pair<std::vector<T>, T>> out;
    const std::size_t caller = calling_class(sn, ind, cls);
    if (caller > 0) {
        cls = caller;
    } else if (holds_call(sn, ind, cls)) {
        out.push_back(std::make_pair(row, one));
        return out;
    }
    const typename std::map<std::size_t, SetupLaw<T>>::const_iterator dl = si.delay.find(cls);
    if (!buffer_empty(L, row) || dl == si.delay.end() ||
        srv_count(L, row) >= static_cast<double>(si.c) - block_sum(row, si.width) -
                                 held_servers(sn, ind, L, row)) {
        // a job still waits, or no ACTIVE server idles (the freed one took a
        // waiting job, or is held for a reply)
        out.push_back(std::make_pair(row, one));
        return out;
    }
    const std::size_t base = row.size() - si.width;
    for (std::size_t k = 0; k < dl->second.S.rows(); ++k) {
        if (!(num_traits<T>::to_double(dl->second.alpha[k]) > 0)) continue;
        std::vector<T> nr = row;
        nr[base + dl->second.off + k] += one;
        out.push_back(std::make_pair(nr, dl->second.alpha[k]));
    }
    return out;
}

}  // namespace blocks_events

/**
 * after_event at a setup/delay-off station (python `_after_event_setup`): the
 * block moves wrap the ordinary FCFS arrival and departure, and SETUP and
 * DELAYOFF are the block's own clocks (python `setup_local_event`).
 */
template <class T>
EventOutcome<T> after_event_setup(const NetworkStruct<T>& sn, std::size_t ind,
                                  const std::vector<T>& inspace, EventType event, std::size_t cls,
                                  bool no_promote, const T& aux_rate, const SetupInfo<T>& si) {
    const T one = num_traits<T>::from_int(1);
    const std::size_t ist = si.ist;
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());
    EventOutcome<T> out;
    if (event == EventType::SETUP || event == EventType::DELAYOFF) {
        const std::map<std::size_t, SetupLaw<T>>& table =
            event == EventType::SETUP ? si.setup : si.delay;
        const typename std::map<std::size_t, SetupLaw<T>>::const_iterator it = table.find(cls);
        if (it == table.end()) return out;
        const SetupLaw<T>& law = it->second;
        const std::size_t base = inspace.size() - si.width;
        const std::size_t nph = law.S.rows();
        for (std::size_t k = 0; k < nph; ++k) {
            const T n = inspace[base + law.off + k];
            if (!(num_traits<T>::to_double(n) > 0)) continue;
            for (std::size_t j = 0; j < nph; ++j) {
                if (j == k || !(num_traits<T>::to_double(law.S(k, j)) > 0)) continue;
                std::vector<T> nr = inspace;
                nr[base + law.off + k] -= one;
                nr[base + law.off + j] += one;
                blocks_events::push(out, nr, T(n * law.S(k, j)), one, std::vector<std::size_t>(),
                                    std::vector<std::size_t>());
            }
            if (!(num_traits<T>::to_double(law.exit[k]) > 0)) continue;
            std::vector<T> nr = inspace;
            nr[base + law.off + k] -= one;
            const T rate = T(n * law.exit[k]);
            if (event == EventType::DELAYOFF) {
                nr[base] += one;  // the delay-off expires: the server turns OFF
                blocks_events::push(out, nr, rate, one, std::vector<std::size_t>(),
                                    std::vector<std::size_t>());
                continue;
            }
            // the server that finished its setup is ACTIVE and takes the head-of-line job
            const double headv = L.bufw > 0 ? num_traits<T>::to_double(nr[L.bufw - 1]) : 0.0;
            if (!(headv > 0)) {
                blocks_events::push(out, nr, rate, one, std::vector<std::size_t>(),
                                    std::vector<std::size_t>());
                continue;
            }
            const std::size_t hc = static_cast<std::size_t>(headv + 0.5);
            const std::vector<T> pie = entry_phase_dist(sn, ist, hc);
            for (std::size_t ke = 0; ke < L.K[hc - 1]; ++ke) {
                if (!(ke < pie.size() && num_traits<T>::to_double(pie[ke]) > 0)) continue;
                std::vector<T> pr = nr;
                for (std::size_t b = L.bufw - 1; b > 0; --b) pr[b] = nr[b - 1];
                pr[0] = num_traits<T>::from_int(0);
                pr[L.bufw + L.Ks[hc - 1] + ke] += one;
                blocks_events::push(out, pr, rate, pie[ke], std::vector<std::size_t>(1, hc),
                                    std::vector<std::size_t>());
            }
        }
        return out;
    }
    if (event == EventType::ARV) {
        const std::vector<std::pair<std::vector<T>, T>> vs =
            blocks_events::setup_arrival_variants(sn, ind, si, L, inspace, cls);
        for (std::size_t v = 0; v < vs.size(); ++v) {
            EventOutcome<T> o =
                after_event_station_base(sn, ind, vs[v].first, event, cls, no_promote, aux_rate);
            pad_tags(o);
            for (std::size_t i = 0; i < o.space.size(); ++i)
                blocks_events::push(out, o.space[i], o.rate[i], T(vs[v].second * o.prob[i]),
                                    o.start[i], o.preempt[i]);
        }
        return out;
    }
    // DEP
    EventOutcome<T> o = after_event_station_base(sn, ind, inspace, event, cls, no_promote, aux_rate);
    pad_tags(o);
    for (std::size_t i = 0; i < o.space.size(); ++i) {
        const RowLayout<T> Li = row_layout(sn, ind, o.space[i].size());
        const std::vector<std::pair<std::vector<T>, T>> vs =
            blocks_events::setup_departure_variants(sn, ind, si, Li, o.space[i], cls);
        for (std::size_t v = 0; v < vs.size(); ++v)
            blocks_events::push(out, vs[v].first, o.rate[i], T(o.prob[i] * vs[v].second),
                                o.start[i], o.preempt[i]);
    }
    return out;
}

/**
 * ARV and RETRY at a finite-attempt retrial station (python `after_event_attempts`).
 *
 * The orbit stays where the unlimited retrial keeps it, as class tokens in the
 * buffer; the trailing block counts the orbiting jobs per failed-retry level.
 * Under the LINEAR policy each orbiting job carries its own clock, so level a
 * retries at n[a]*mu: a success takes a level-a job into service, a failure
 * moves it to level a+1, or loses it from the last level.
 */
template <class T>
EventOutcome<T> after_event_attempts(const NetworkStruct<T>& sn, std::size_t ind,
                                     const std::vector<T>& inspace, EventType event, std::size_t cls,
                                     bool no_promote, const T& aux_rate, const AttemptsLayout& ai) {
    const T one = num_traits<T>::from_int(1);
    const std::size_t R = sn.nclasses;
    const std::size_t ist = ai.ist, M = ai.M;
    EventOutcome<T> out;
    const auto orbit_size = [&](const std::vector<T>& row) -> double {
        const RowLayout<T> L = row_layout(sn, ind, row.size());
        std::vector<std::size_t> ph(R, 1), shift(R, 0);
        for (std::size_t r = 0; r < R; ++r) {
            ph[r] = L.K[r];
            shift[r] = L.Ks[r];
        }
        const Marginal<T> m = to_marginal(sn, ist, row, ph, shift, L.nvar);
        return std::floor(num_traits<T>::to_double(m.nir[ai.cls - 1]) -
                          num_traits<T>::to_double(m.sir[ai.cls - 1]) + 0.5);
    };
    if (event == EventType::ARV) {
        EventOutcome<T> o = after_event_station_base(sn, ind, inspace, event, cls, no_promote, aux_rate);
        pad_tags(o);
        const double before = cls == ai.cls ? orbit_size(inspace) : 0.0;
        for (std::size_t i = 0; i < o.space.size(); ++i) {
            std::vector<T> nr = o.space[i];
            // the arrival found every server busy: it joins the orbit at level 0
            if (cls == ai.cls && orbit_size(nr) > before) nr[nr.size() - M] += one;
            blocks_events::push(out, nr, o.rate[i], o.prob[i], o.start[i], o.preempt[i]);
        }
        return out;
    }
    // RETRY of the retrial class
    if (cls != ai.cls) return out;
    const std::size_t n = inspace.size();
    std::vector<double> blk(M, 0.0);
    double orbit = 0;
    for (std::size_t a = 0; a < M; ++a) {
        blk[a] = num_traits<T>::to_double(inspace[n - M + a]);
        orbit += blk[a];
    }
    if (!(orbit > 0)) return out;
    EventOutcome<T> o = after_event_station_base(sn, ind, inspace, event, cls, no_promote, aux_rate);
    pad_tags(o);
    const RowLayout<T> L = row_layout(sn, ind, n);
    const bool server_free = blocks_events::srv_count(L, inspace) < sn.stations[ist - 1].nservers;
    if (!o.space.empty() && server_free) {
        // the ordinary retry fired the whole orbit at orbit * mu; split it over
        // the levels by their share of the orbit
        for (std::size_t i = 0; i < o.space.size(); ++i)
            for (std::size_t a = 0; a < M; ++a) {
                if (!(blk[a] > 0)) continue;
                std::vector<T> nr = o.space[i];
                nr[nr.size() - M + a] -= one;
                blocks_events::push(out, nr, T(o.rate[i] * num_traits<T>::from_double(blk[a] / orbit)),
                                    one, o.start[i], std::vector<std::size_t>());
            }
        return out;
    }
    // every server busy: each level-a job fails at its own rate
    const T mu = aux_rate > num_traits<T>::from_int(0) ? aux_rate : station_retrial_mu(sn, ist, ai.cls);
    for (std::size_t a = 0; a < M; ++a) {
        if (!(blk[a] > 0)) continue;
        std::vector<T> nr = inspace;
        nr[n - M + a] -= one;
        if (a + 1 < M) {
            nr[n - M + a + 1] += one;
        } else if (state_detail::buffer_is_class_tag(sn.stations[ist - 1].sched)) {
            // the job failed its last allowed retry: it leaves the orbit, lost
            const T tag = num_traits<T>::from_int(static_cast<long>(ai.cls));
            std::size_t slot = L.bufw;
            for (std::size_t b = 0; b < L.bufw; ++b)
                if (nr[b] == tag) { slot = b; break; }
            if (slot == L.bufw) continue;
            for (std::size_t b = slot; b > 0; --b) nr[b] = nr[b - 1];
            nr[0] = num_traits<T>::from_int(0);
        } else {
            nr[ai.cls - 1] -= one;  // a per-class-count buffer
        }
        blocks_events::push(out, nr, T(num_traits<T>::from_double(blk[a]) * mu), one,
                            std::vector<std::size_t>(), std::vector<std::size_t>());
    }
    return out;
}

/**
 * Hand freed servers to the head-of-line jobs while the head fits (python
 * `promote_fitting`): `(row, prob, started classes)` over the entry phases drawn.
 */
template <class T>
void promote_fitting(const NetworkStruct<T>& sn, std::size_t ind, const std::vector<double>& par,
                     const std::vector<T>& row, const T& p, std::vector<std::size_t> started,
                     std::vector<std::pair<std::pair<std::vector<T>, T>, std::vector<std::size_t>>>& out) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    const RowLayout<T> L = row_layout(sn, ind, row.size());
    const double headv = L.bufw > 0 ? num_traits<T>::to_double(row[L.bufw - 1]) : 0.0;
    if (!(headv > 0)) {
        out.push_back(std::make_pair(std::make_pair(row, p), started));
        return;
    }
    const std::size_t h = static_cast<std::size_t>(headv + 0.5);
    double busy = 0;
    for (std::size_t r = 0; r < R; ++r)
        for (std::size_t k = 0; k < L.K[r]; ++k)
            busy += par[r] * num_traits<T>::to_double(row[L.bufw + L.Ks[r] + k]);
    // servers held by pending synchronous calls are not free either, n_r per call
    const std::vector<T> var(row.begin() + L.bufw + L.srvw, row.end());
    const double held = reply_held_servers(sn, ind, var, par);
    if (busy + held + par[h - 1] > sn.stations[ist - 1].nservers) {
        out.push_back(std::make_pair(std::make_pair(row, p), started));
        return;
    }
    const std::vector<T> pie = entry_phase_dist(sn, ist, h);
    for (std::size_t k = 0; k < L.K[h - 1]; ++k) {
        if (!(k < pie.size() && num_traits<T>::to_double(pie[k]) > 0)) continue;
        std::vector<T> nr = row;
        for (std::size_t b = L.bufw - 1; b > 0; --b) nr[b] = row[b - 1];
        nr[0] = num_traits<T>::from_int(0);
        nr[L.bufw + L.Ks[h - 1] + k] += num_traits<T>::from_int(1);
        std::vector<std::size_t> st = started;
        if (std::find(st.begin(), st.end(), h) == st.end()) st.push_back(h);
        promote_fitting(sn, ind, par, nr, T(p * pie[k]), st, out);
    }
}

/**
 * A departure at a station with server parallelism (python `after_event`'s
 * parallel arm): it frees its job's servers without the ordinary one-for-one
 * promotion, which `promote_fitting` replaces.
 */
template <class T>
EventOutcome<T> after_event_parallel(const NetworkStruct<T>& sn, std::size_t ind,
                                     const std::vector<T>& inspace, std::size_t cls,
                                     const T& aux_rate, const std::vector<double>& par) {
    EventOutcome<T> out;
    EventOutcome<T> o = after_event_station_base(sn, ind, inspace, EventType::DEP, cls, true, aux_rate);
    pad_tags(o);
    for (std::size_t i = 0; i < o.space.size(); ++i) {
        std::vector<std::pair<std::pair<std::vector<T>, T>, std::vector<std::size_t>>> pf;
        promote_fitting(sn, ind, par, o.space[i], num_traits<T>::from_int(1), o.start[i], pf);
        for (std::size_t x = 0; x < pf.size(); ++x)
            blocks_events::push(out, pf[x].first.first, o.rate[i], T(pf[x].first.second * o.prob[i]),
                                pf[x].second, o.preempt[i]);
    }
    return out;
}

/**
 * Port of `State.afterEventStation`: the station dispatcher, with the CTMC
 * station blocks of ctmc_blocks.h wrapped around the ordinary handlers
 * (`after_event_station_base`), in the order of python `after_event`: setup
 * and delay-off, retrial attempt levels, server parallelism.
 */
template <class T>
EventOutcome<T> after_event_station(const NetworkStruct<T>& sn, std::size_t ind,
                                    const std::vector<T>& inspace, EventType event,
                                    std::size_t cls, bool no_promote = false,
                                    const T& aux_rate = num_traits<T>::from_int(0)) {
    const std::size_t tailw = ctmc_tail_width(sn, ind);
    if (tailw > 0 && (event == EventType::ARV || event == EventType::DEP ||
                      event == EventType::SETUP || event == EventType::DELAYOFF)) {
        const SetupInfo<T> si = setup_info(sn, ind);
        if (si.valid) return after_event_setup(sn, ind, inspace, event, cls, no_promote, aux_rate, si);
    }
    if (tailw > 0 && (event == EventType::ARV || event == EventType::RETRY)) {
        const AttemptsLayout ai = attempts_info(sn, ind);
        if (ai.valid) return after_event_attempts(sn, ind, inspace, event, cls, no_promote, aux_rate, ai);
    }
    if (event == EventType::DEP && !no_promote) {
        const std::vector<double> par = parallelism_of(sn, ind);
        if (!par.empty()) return after_event_parallel(sn, ind, inspace, cls, aux_rate, par);
    }
    return after_event_station_base(sn, ind, inspace, event, cls, no_promote, aux_rate);
}

/**
 * Port of `State.afterEventTransition`, the PHASE arm: one running server of
 * the given mode advances its firing phase (`cls` is interpreted as the MODE,
 * as in the reference). ENABLE and FIRE are global events handled by
 * `after_global_event`, so they return an empty outcome here, matching the
 * reference's no-op arms.
 *
 * RATE. The MATLAB body multiplies the phase-k move rate by BOTH
 * kir(:,mode,k) and nir(mode) (afterEventTransition.m:38-40), but nir is the
 * sum of kir over the phases, so the extra factor counts the running servers
 * twice; the JAR and the native python carry D0(k,kdest) * kir alone, and
 * this port follows them.
 *
 * The row layout is the one `after_global_event` slices:
 * [buf(nmodes) | srv(sum fK) | fired(nmodes) | var].
 */
template <class T>
EventOutcome<T> after_event_transition(const NetworkStruct<T>& sn, std::size_t ind,
                                       const std::vector<T>& inspace, EventType event,
                                       std::size_t mode) {
    EventOutcome<T> out;
    if (event != EventType::PHASE) return out;  // ENABLE / FIRE are global
    const typename std::map<std::size_t, TransitionParam<T>>::const_iterator it =
        sn.transparam.find(ind);
    if (it == sn.transparam.end())
        throw InputError("after_event_transition: node has no TransitionParam");
    const TransitionParam<T>& tp = it->second;
    if (mode == 0 || mode > tp.nmodes)
        throw InputError("after_event_transition: mode index is out of range");
    const T one = num_traits<T>::from_int(1);

    std::vector<std::size_t> fK(tp.nmodes, 1), fKs(tp.nmodes, 0);
    std::size_t tot = 0;
    for (std::size_t m = 0; m < tp.nmodes; ++m) {
        fK[m] = m < tp.firingphases.size() && tp.firingphases[m] > 0 ? tp.firingphases[m] : 1;
        fKs[m] = tot;
        tot += fK[m];
    }
    if (fK[mode - 1] <= 1) return out;  // a single phase has no internal move
    if (mode - 1 >= tp.firingproc.size() ||
        tp.firingproc[mode - 1].D0.rows() != fK[mode - 1])
        return out;
    const Matrix<T>& D0 = tp.firingproc[mode - 1].D0;

    for (std::size_t k = 0; k < fK[mode - 1]; ++k) {
        const std::size_t idx = tp.nmodes + fKs[mode - 1] + k;
        const T cnt = inspace[idx];
        if (!(num_traits<T>::to_double(cnt) > 0)) continue;
        for (std::size_t kd = 0; kd < fK[mode - 1]; ++kd) {
            if (kd == k) continue;  // the diagonal is the exit rate, not a move
            if (!(num_traits<T>::to_double(D0(k, kd)) > 0)) continue;
            std::vector<T> row = inspace;
            row[idx] -= one;
            row[tp.nmodes + fKs[mode - 1] + kd] += one;
            out.space.push_back(row);
            out.rate.push_back(T(D0(k, kd) * cnt));
            out.prob.push_back(one);
        }
    }
    return out;
}

/**
 * Port of `State.afterEvent`: the successors of one event at one NODE.
 *
 * The reference's body is mostly slicing -- it cuts `inspace` into buffer,
 * server and local-variable blocks and hands the pieces to the per-node-type
 * handler. This port slices inside each handler instead (`row_layout`), so what
 * remains here is the dispatch itself and the guards that precede it.
 *
 * A class the station does not accept short-circuits: `phases_of` is zero
 * there, and every downstream index into the server block would be out of
 * range. That guard is the reference's `K(class) == 0` test.
 *
 * `cls` IS A MODE, NOT A CLASS, on a Transition's PHASE action; see the guard.
 */
template <class T>
EventOutcome<T> after_event(const NetworkStruct<T>& sn, std::size_t ind,
                            const std::vector<T>& inspace, EventType event, std::size_t cls,
                            bool no_promote = false,
                            const T& aux_rate = num_traits<T>::from_int(0)) {
    if (ind == 0 || ind > sn.nodes.size())
        throw InputError("after_event: node index is out of range");
    const NodeDef& nd = sn.nodes[ind - 1];
    // THE `cls` SLOT IS NOT ALWAYS A CLASS. On a Transition's PHASE action it
    // carries the MODE, which `refresh_sync` puts there deliberately ("one
    // server phase-change action per MODE, not per class") and
    // `after_event_transition` reads back as such. Bounding it by `nclasses`
    // refused every mode past the class count: spn_basic_closed is one class
    // and three modes, so modes 2 and 3 raised "class index is out of range"
    // and no closed SPN with more modes than classes could be walked at all.
    // The mode bound belongs to the handler, which already applies it against
    // `tp.nmodes`, so only the non-Transition case is checked here.
    const bool cls_is_mode = (nd.nodetype == NodeType::Transition && event == EventType::PHASE);
    if (!cls_is_mode && (cls == 0 || cls > sn.nclasses))
        throw InputError("after_event: class index is out of range");

    // A Join of an FJ-augmented struct IS a station, but its state is a bare
    // per-class count vector: it performs a rendezvous, not a service, so it must
    // bypass the buffer/server slicing before `after_event_station` sees it.
    if (sn.isfjaugmented && nd.nodetype == NodeType::Join)
        return after_event_join(sn, ind, inspace, event, cls);

    if (nd.station != 0) {
        // A class with no service process at this station cannot be involved
        // in any event here.
        if (sn.phases_of(nd.station, cls) == 0) return EventOutcome<T>();
        return after_event_station(sn, ind, inspace, event, cls, no_promote, aux_rate);
    }
    if (!nd.stateful) return EventOutcome<T>();  // a stateless node holds nothing

    if (nd.nodetype == NodeType::Cache) return after_event_cache(sn, ind, inspace, event, cls);
    if (nd.nodetype == NodeType::Fork) return after_event_fork(sn, ind, inspace, event, cls);
    if (nd.nodetype == NodeType::Transition)
        return after_event_transition(sn, ind, inspace, event, cls);
    if (nd.nodetype == NodeType::Router) return after_event_router(sn, ind, inspace, event, cls);

    throw UnsupportedError(ErrorKind{"Event"}, "after_event: events at stateful non-station node '" + nd.name +
                           "' are not ported yet");
}

namespace signal_detail {

/** Merge duplicate destinations so the generator sees one entry per state. */
template <class T>
void merge_states(std::vector<std::vector<T>>& sp, std::vector<T>& pr) {
    std::vector<std::vector<T>> us;
    std::vector<T> up;
    for (std::size_t i = 0; i < sp.size(); ++i) {
        std::size_t at = us.size();
        for (std::size_t j = 0; j < us.size(); ++j)
            if (us[j] == sp[i]) { at = j; break; }
        if (at == us.size()) {
            us.push_back(sp[i]);
            up.push_back(pr[i]);
        } else {
            up[at] += pr[i];
        }
    }
    sp.swap(us);
    pr.swap(up);
}

}  // namespace signal_detail

/**
 * Port of `State.signalBatchPMF`: the batch size a negative signal removes.
 *
 * The pmf is CLIPPED at the eligible population: an oversized batch empties
 * the station rather than driving the queue negative, so the whole tail
 * P(B >= n) lumps onto "remove all n". That is the same clipping LDES applies
 * with min(B,n) and the tail term MAM uses.
 */
template <class T>
std::pair<std::vector<std::size_t>, std::vector<T>> signal_batch_pmf(
    const NetworkStruct<T>& sn, std::size_t cls, std::size_t ntot) {
    std::vector<std::size_t> kv;
    std::vector<T> kp;
    if (sn.signalremdist.size() < cls || sn.signalremdist[cls - 1].empty()) {
        kv.push_back(1);
        kp.push_back(num_traits<T>::from_int(1));
        return std::make_pair(kv, kp);
    }
    const std::vector<T>& d = sn.signalremdist[cls - 1];
    T head_sum = num_traits<T>::from_int(0);
    for (std::size_t b = 0; b < ntot; ++b) {
        const T p = b < d.size() ? d[b] : num_traits<T>::from_int(0);
        if (num_traits<T>::to_double(p) > 0) {
            kv.push_back(b);
            kp.push_back(p);
        }
        head_sum += p;
    }
    const double tail = 1.0 - num_traits<T>::to_double(head_sum);
    if (tail > 0) {
        kv.push_back(ntot);
        kp.push_back(num_traits<T>::from_double(tail));
    }
    if (kv.empty()) {
        kv.push_back(1);
        kp.push_back(num_traits<T>::from_int(1));
        return std::make_pair(kv, kp);
    }
    T tot = num_traits<T>::from_int(0);
    for (std::size_t i = 0; i < kp.size(); ++i) tot += kp[i];
    if (num_traits<T>::to_double(tot) > 0)
        for (std::size_t i = 0; i < kp.size(); ++i) kp[i] = T(kp[i] / tot);
    return std::make_pair(kv, kp);
}

/**
 * Port of `State.afterEventStationSignal`: a G-network signal arrives.
 *
 * A signal NEVER joins the station. It removes jobs already there and is
 * annihilated, so the event is passive throughout and the successors differ
 * only in which victims were taken.
 *
 * Victim selection has two tiers, and conflating them is the trap: FCFS and
 * LCFS rank by AGE, which only an ordered buffer records, so at a per-class
 * count buffer an age policy degenerates to a uniform draw. They also drain
 * the waiting line completely before touching a server, whereas RANDOM draws
 * uniformly across waiting and in-service jobs alike.
 */
template <class T>
EventOutcome<T> after_event_station_signal(const NetworkStruct<T>& sn, std::size_t ind,
                                           const std::vector<T>& inspace, std::size_t cls) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const T minus_one = num_traits<T>::from_int(-1);
    EventOutcome<T> out;
    if (ist == 0) throw InputError("after_event_station_signal: node is not a station");
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());
    const SchedStrategy sched = sn.stations[ist - 1].sched;
    const double S = sn.stations[ist - 1].nservers;

    std::vector<std::size_t> ph(R, 1), shift(R, 0);
    for (std::size_t r = 0; r < R; ++r) {
        ph[r] = L.K[r];
        shift[r] = L.Ks[r];
    }
    const Marginal<T> m = to_marginal(sn, ist, inspace, ph, shift, L.nvar);

    // A CATASTROPHE empties the station outright, ignoring the batch pmf: a
    // catastrophe removes every job by definition.
    if (sn.signaltype.size() >= cls && sn.signaltype[cls - 1] == lang::SignalType::CATASTROPHE) {
        std::vector<T> row(L.bufw + L.srvw, zero);
        row.insert(row.end(), inspace.end() - L.nvar, inspace.end());
        out.space.push_back(row);
        out.rate.push_back(minus_one);
        out.prob.push_back(one);
        return out;
    }

    // Eligible victim classes: the declared target, or every non-signal class
    // for the classic untargeted negative customer.
    std::vector<std::size_t> tgt;
    const std::size_t declared = sn.signaltarget.size() >= cls ? sn.signaltarget[cls - 1] : 0;
    if (declared >= 1) {
        tgt.push_back(declared);
    } else {
        for (std::size_t r = 1; r <= R; ++r)
            if (sn.issignal.size() < r || !sn.issignal[r - 1]) tgt.push_back(r);
    }
    std::vector<std::size_t> elig;
    std::size_t ntot = 0;
    for (std::size_t i = 0; i < tgt.size(); ++i) {
        const double nr = num_traits<T>::to_double(m.nir[tgt[i] - 1]);
        if (nr > 0) {
            elig.push_back(tgt[i]);
            ntot += static_cast<std::size_t>(nr);
        }
    }
    if (elig.empty()) {
        // No victim: the signal simply vanishes, leaving the state unchanged.
        out.space.push_back(inspace);
        out.rate.push_back(minus_one);
        out.prob.push_back(one);
        return out;
    }

    const lang::RemovalPolicy policy = sn.signalrempolicy.size() >= cls
                                           ? sn.signalrempolicy[cls - 1]
                                           : lang::RemovalPolicy::RANDOM;
    const bool ordered = state_detail::buffer_is_class_tag(sched) ||
                         state_detail::buffer_is_tag_phase_pairs(sched);
    const bool paired = state_detail::buffer_is_tag_phase_pairs(sched);
    const bool counted = state_detail::buffer_is_per_class_count(sched);
    const std::pair<std::vector<std::size_t>, std::vector<T>> pmf =
        signal_batch_pmf(sn, cls, ntot);

    std::vector<std::vector<T>> acc;
    std::vector<T> accp;
    for (std::size_t ik = 0; ik < pmf.first.size(); ++ik) {
        if (num_traits<T>::to_double(pmf.second[ik]) <= 0) continue;
        std::vector<std::vector<T>> cur(1, inspace);
        std::vector<T> curp(1, one);
        // Remove one job at a time: sequential draws without replacement give
        // a uniform choice of the removed SUBSET.
        for (std::size_t step = 0; step < pmf.first[ik]; ++step) {
            std::vector<std::vector<T>> nxt;
            std::vector<T> nxtp;
            for (std::size_t row = 0; row < cur.size(); ++row) {
                std::vector<T> buf(cur[row].begin(), cur[row].begin() + L.bufw);
                std::vector<T> srv(cur[row].begin() + L.bufw,
                                   cur[row].begin() + L.bufw + L.srvw);
                const std::vector<T> var(cur[row].begin() + L.bufw + L.srvw, cur[row].end());

                // Waiting victims, as (position, class, multiplicity).
                std::vector<std::size_t> wpos, wcls, wwt;
                if (ordered) {
                    for (std::size_t b = 0; b < L.bufw; b += paired ? 2 : 1) {
                        const double v = num_traits<T>::to_double(buf[b]);
                        if (v <= 0) continue;
                        bool ok = false;
                        for (std::size_t e = 0; e < elig.size(); ++e)
                            if (elig[e] == static_cast<std::size_t>(v)) ok = true;
                        if (!ok) continue;
                        wpos.push_back(b);
                        wcls.push_back(static_cast<std::size_t>(v));
                        wwt.push_back(1);
                    }
                } else if (counted) {
                    for (std::size_t e = 0; e < elig.size(); ++e) {
                        const std::size_t r = elig[e];
                        if (r > L.bufw) continue;
                        const double v = num_traits<T>::to_double(buf[r - 1]);
                        if (v <= 0) continue;
                        wpos.push_back(r - 1);
                        wcls.push_back(r);
                        wwt.push_back(static_cast<std::size_t>(v));
                    }
                }
                // In-service victims, per (class, phase).
                std::vector<std::size_t> scls, sph, scnt;
                for (std::size_t e = 0; e < elig.size(); ++e) {
                    const std::size_t r = elig[e];
                    for (std::size_t p = 0; p < L.K[r - 1]; ++p) {
                        const double v = num_traits<T>::to_double(srv[L.Ks[r - 1] + p]);
                        if (v <= 0) continue;
                        scls.push_back(r);
                        sph.push_back(p);
                        scnt.push_back(static_cast<std::size_t>(v));
                    }
                }
                std::size_t nwait = 0, nsrv = 0;
                for (std::size_t i = 0; i < wwt.size(); ++i) nwait += wwt[i];
                for (std::size_t i = 0; i < scnt.size(); ++i) nsrv += scnt[i];
                if (nwait == 0 && nsrv == 0) {
                    // Already drained: nothing left for this step to remove.
                    nxt.push_back(cur[row]);
                    nxtp.push_back(curp[row]);
                    continue;
                }

                std::vector<std::vector<T>> sp;
                std::vector<T> pr;
                const bool age_ordered =
                    ordered && (policy == lang::RemovalPolicy::FCFS ||
                                policy == lang::RemovalPolicy::LCFS);
                if (age_ordered && nwait > 0) {
                    // The head of line is the LAST occupied slot, the newest
                    // arrival the first: the buffer is right-aligned.
                    std::size_t pick = 0;
                    for (std::size_t i = 0; i < wpos.size(); ++i)
                        if (policy == lang::RemovalPolicy::FCFS ? wpos[i] > wpos[pick]
                                                                : wpos[i] < wpos[pick])
                            pick = i;
                    std::vector<T> b2 = buf;
                    b2.erase(b2.begin() + wpos[pick], b2.begin() + wpos[pick] + (paired ? 2 : 1));
                    b2.insert(b2.begin(), paired ? 2 : 1, zero);
                    std::vector<T> nr = b2;
                    nr.insert(nr.end(), srv.begin(), srv.end());
                    nr.insert(nr.end(), var.begin(), var.end());
                    sp.push_back(nr);
                    pr.push_back(one);
                } else {
                    // RANDOM draws over everything present; FCFS/LCFS at a
                    // count buffer drain the waiting line first, and only reach
                    // the servers once it is empty.
                    const std::size_t total = policy == lang::RemovalPolicy::RANDOM
                                                  ? nwait + nsrv
                                                  : (nwait > 0 ? nwait : nsrv);
                    for (std::size_t i = 0; i < wpos.size(); ++i) {
                        std::vector<T> b2 = buf;
                        if (counted) {
                            b2[wcls[i] - 1] -= one;
                        } else {
                            b2.erase(b2.begin() + wpos[i],
                                     b2.begin() + wpos[i] + (paired ? 2 : 1));
                            b2.insert(b2.begin(), paired ? 2 : 1, zero);
                        }
                        std::vector<T> nr = b2;
                        nr.insert(nr.end(), srv.begin(), srv.end());
                        nr.insert(nr.end(), var.begin(), var.end());
                        sp.push_back(nr);
                        pr.push_back(num_traits<T>::from_double(static_cast<double>(wwt[i]) /
                                                                static_cast<double>(total)));
                    }
                    if (policy == lang::RemovalPolicy::RANDOM || nwait == 0) {
                        for (std::size_t i = 0; i < scls.size(); ++i) {
                            std::vector<T> b2 = buf, s2 = srv;
                            s2[L.Ks[scls[i] - 1] + sph[i]] -= one;
                            // The freed server pulls in the head of line, where
                            // the station keeps one at all.
                            double occ = 0;
                            for (std::size_t j = 0; j < s2.size(); ++j)
                                occ += num_traits<T>::to_double(s2[j]);
                            if (L.bufw > 0 && occ < S) {
                                if (ordered) {
                                    std::size_t hp = L.bufw;
                                    for (std::size_t b = 0; b < L.bufw; b += paired ? 2 : 1)
                                        if (num_traits<T>::to_double(b2[b]) > 0) hp = b;
                                    if (hp != L.bufw) {
                                        const std::size_t pc = static_cast<std::size_t>(
                                            num_traits<T>::to_double(b2[hp]));
                                        std::size_t pp = 0;
                                        if (paired) {
                                            const double v =
                                                num_traits<T>::to_double(b2[hp + 1]);
                                            pp = v >= 1 ? static_cast<std::size_t>(v) - 1 : 0;
                                        }
                                        b2.erase(b2.begin() + hp,
                                                 b2.begin() + hp + (paired ? 2 : 1));
                                        b2.insert(b2.begin(), paired ? 2 : 1, zero);
                                        s2[L.Ks[pc - 1] + pp] += one;
                                    }
                                } else if (counted) {
                                    // A count buffer carries no order, so the
                                    // lowest-indexed waiting class is promoted
                                    // to keep the map single-valued; the actual
                                    // service order is resolved by the rates.
                                    for (std::size_t r = 1; r <= R && r <= L.bufw; ++r)
                                        if (num_traits<T>::to_double(b2[r - 1]) > 0) {
                                            b2[r - 1] -= one;
                                            s2[L.Ks[r - 1]] += one;
                                            break;
                                        }
                                }
                            }
                            std::vector<T> nr = b2;
                            nr.insert(nr.end(), s2.begin(), s2.end());
                            nr.insert(nr.end(), var.begin(), var.end());
                            sp.push_back(nr);
                            pr.push_back(num_traits<T>::from_double(
                                static_cast<double>(scnt[i]) / static_cast<double>(total)));
                        }
                    }
                }
                signal_detail::merge_states(sp, pr);
                for (std::size_t i = 0; i < sp.size(); ++i) {
                    nxt.push_back(sp[i]);
                    nxtp.push_back(T(curp[row] * pr[i]));
                }
            }
            signal_detail::merge_states(nxt, nxtp);
            cur.swap(nxt);
            curp.swap(nxtp);
        }
        for (std::size_t i = 0; i < cur.size(); ++i) {
            acc.push_back(cur[i]);
            accp.push_back(T(pmf.second[ik] * curp[i]));
        }
    }
    signal_detail::merge_states(acc, accp);
    out.space.swap(acc);
    out.prob.swap(accp);
    out.rate.assign(out.space.size(), minus_one);
    return out;
}

/**
 * Port of `State.passAndSwap`: the transition a service completion triggers at
 * a pass-and-swap station (Dorsman and Gardner 2024, Sect. 2.3).
 *
 * The completing job scans FORWARD from its own position for the first job it
 * may swap with per the graph G, takes that job's place and ejects it; the
 * ejected job repeats the scan. The chain ends at a job with no swappable
 * successor, and THAT job departs -- which is why the departing class is in
 * general not the class whose service completed.
 *
 * @param c 0-based list of 1-based class indices, oldest first
 * @param p 0-based position whose service token completed
 * @param G class-compatibility graph, G[a][b] true when a may swap with b
 * @return (the list after the transition, the 1-based departing class)
 */
template <class T>
std::pair<std::vector<std::size_t>, std::size_t> pass_and_swap(
    const std::vector<std::size_t>& c, std::size_t p,
    const std::vector<std::vector<bool>>& G) {
    const std::size_t n = c.size();
    if (p >= n) throw InputError("pass_and_swap: position is out of range for the state");
    std::vector<std::size_t> chain(1, p);
    std::size_t moving = c[p], cur = p;
    for (;;) {
        std::size_t q = n;
        for (std::size_t j = cur + 1; j < n; ++j)
            if (moving - 1 < G.size() && c[j] - 1 < G[moving - 1].size() &&
                G[moving - 1][c[j] - 1]) {
                q = j;
                break;
            }
        if (q == n) break;  // no swappable successor: this job departs
        chain.push_back(q);
        moving = c[q];
        cur = q;
    }
    const std::size_t dep = c[chain.back()];
    // Shift classes one step along the chain; the last is overwritten because
    // it departed, and the head-of-chain slot is then removed.
    std::vector<std::size_t> cnew = c;
    for (std::size_t i = 0; i + 1 < chain.size(); ++i) cnew[chain[i + 1]] = c[chain[i]];
    cnew.erase(cnew.begin() + chain[0]);
    return std::make_pair(cnew, dep);
}

/**
 * Per-position service rate increments Delta_mu(c1..cp) = mu(c1..cp) - mu(c1..c_{p-1}).
 */
template <class T, class F>
inline std::vector<double> pas_increments(const F& mu_fun, const std::vector<std::size_t>& c) {
    std::vector<double> inc(c.size(), 0.0);
    double mu_prev = 0.0;
    for (std::size_t p = 0; p < c.size(); ++p) {
        const std::vector<std::size_t> prefix(c.begin(), c.begin() + p + 1);
        const double mu_cur = num_traits<T>::to_double(mu_fun(prefix));
        inc[p] = mu_cur - mu_prev;
        mu_prev = mu_cur;
    }
    return inc;
}

/**
 * Tag the successor just appended to OUT with the PAS positions that started
 * service on it: those of CNEW that are served (Delta_mu > 0) and were not
 * served in COLD. Under a swap the tag follows the POSITION rather than the job
 * identity, since pass-and-swap redefines which job holds a position.
 */
template <class T, class F>
inline void pas_tag_started(EventOutcome<T>& out, const F& mu_fun,
                            const std::vector<std::size_t>& cold,
                            const std::vector<std::size_t>& cnew) {
    if (!mu_fun || out.space.empty()) return;
    const std::vector<double> inc_new = pas_increments<T>(mu_fun, cnew);
    const std::vector<double> inc_old = pas_increments<T>(mu_fun, cold);
    for (std::size_t p = 0; p < inc_new.size(); ++p) {
        if (inc_new[p] <= 0) continue;
        if (p < inc_old.size() && inc_old[p] > 0) continue;  // already served
        tag_last(out, cnew[p], 0);
    }
}

/**
 * Port of `State.afterEventStationPAS`: events at a pass-and-swap station.
 *
 * The state here is NOT the [buffer | server] split every other discipline
 * uses: it is the full ordered list of class indices, left-aligned and zero
 * padded, with no server block at all. Service is governed by the rate
 * function mu(c) rather than by a per-class rate, so the whole notion of "in
 * service" is replaced by a token at each position.
 */
template <class T>
EventOutcome<T> after_event_station_pas(const NetworkStruct<T>& sn, std::size_t ind,
                                        const std::vector<T>& inspace, EventType event,
                                        std::size_t cls) {
    const std::size_t ist = sn.nodes[ind - 1].station;
    const T one = num_traits<T>::from_int(1), zero = num_traits<T>::from_int(0);
    EventOutcome<T> out;
    if (ist == 0) throw InputError("after_event_station_pas: node is not a station");
    const typename std::map<std::size_t, typename NetworkStruct<T>::PasParam>::const_iterator it =
        sn.pasparam.find(ist);
    if (it == sn.pasparam.end() || !it->second.svc_rate_fun)
        throw InputError(
            "after_event_station_pas: the station has no service rate function mu(c); set one "
            "with set_pas");

    const std::size_t V = sn.nvars_of(ind);
    const std::size_t W = inspace.size() - V;
    std::vector<std::size_t> c;
    for (std::size_t i = 0; i < W; ++i) {
        const double v = num_traits<T>::to_double(inspace[i]);
        if (v > 0) c.push_back(static_cast<std::size_t>(v));
    }
    const std::vector<T> var(inspace.begin() + W, inspace.end());
    const double cap = sn.cap[ist - 1];
    // An uncapped OI/PAS station has no fixed-width list, so it has no state
    // space (afterEventStationPAS.m). Its empty state is the one-slot list
    // from_marginal hands the analytical routes; filling that slot here would
    // block every second arrival silently, so the event is refused by name.
    if (!std::isfinite(cap))
        throw InputError(
            "after_event_station_pas: PAS stations require finite capacity for state-space "
            "generation");

    if (event == EventType::ARV) {
        // The arrival joins at the BACK of the list, which is what records the
        // order the rate function is a function of.
        if (static_cast<double>(c.size()) >= cap) return out;  // full: lost
        std::vector<std::size_t> nc = c;
        nc.push_back(cls);
        // NO SLOT IN THE ENCODING IS A BLOCK, NOT A LOSS. The list occupies one
        // row position per job, so a row of width W holds W jobs; emitting a
        // successor here and letting `row.resize(W, zero)` cut the list back to
        // W would DESTROY the job that did not fit while reporting a state that
        // looks exactly like the pre-arrival one -- a customer silently gone
        // from a closed network, with no error anywhere. Returning no successor
        // disables the upstream departure instead, which is what every other
        // discipline's capacity filter does and what the enumerated CTMC space
        // does at its own width boundary.
        if (nc.size() > W) return out;
        std::vector<T> row;
        for (std::size_t i = 0; i < nc.size(); ++i)
            row.push_back(num_traits<T>::from_int(static_cast<long>(nc[i])));
        row.resize(W, zero);
        row.insert(row.end(), var.begin(), var.end());
        out.space.push_back(row);
        out.rate.push_back(num_traits<T>::from_int(-1));
        out.prob.push_back(one);
        // A PAS station has one clock for the whole station and no server to
        // hold, so "in service" means "at a position whose rate increment
        // Delta_mu is positive": a job starts exactly when a position goes from
        // a zero increment to a positive one. With mu(c) = 1 only the head is
        // served (M/M/1), with mu(c) = |c| every position is (M/M/inf), and the
        // rule reproduces both.
        pas_tag_started<T>(out, it->second.svc_rate_fun, c, nc);
        pad_tags(out);
        return out;
    }
    if (event != EventType::DEP) return out;  // PAS service is exponential: no PHASE

    // Each position holds a service token firing at the INCREMENT of mu over
    // the prefix ending there. Summing the increments telescopes to mu(c), so
    // the station's total service rate is exactly the rate function.
    T mu_prev = zero;
    for (std::size_t p = 0; p < c.size(); ++p) {
        const std::vector<std::size_t> prefix(c.begin(), c.begin() + p + 1);
        const T mu_cur = it->second.svc_rate_fun(prefix);
        const T ratep = T(mu_cur - mu_prev);
        mu_prev = mu_cur;
        if (num_traits<T>::to_double(ratep) <= 0) continue;  // position unserved
        const std::pair<std::vector<std::size_t>, std::size_t> ps =
            pass_and_swap<T>(c, p, it->second.swap_graph);
        // The completing token need not eject its own class, so only the
        // positions whose chain ends in THIS class contribute to its departure.
        if (ps.second != cls) continue;
        std::vector<T> row;
        for (std::size_t i = 0; i < ps.first.size(); ++i)
            row.push_back(num_traits<T>::from_int(static_cast<long>(ps.first[i])));
        row.resize(W, zero);
        row.insert(row.end(), var.begin(), var.end());
        out.space.push_back(row);
        out.rate.push_back(ratep);
        out.prob.push_back(one);
        pas_tag_started<T>(out, it->second.svc_rate_fun, c, ps.first);
    }
    pad_tags(out);
    return out;
}

/**
 * Port of `State.replyBlockInfo`: the layout of the reply block.
 *
 * The block trails the modulation, routing and shared-node columns of nvars,
 * occupying columns 2R+1+r. Appending is deliberate -- every existing nvars
 * reader keeps its indices, and the columns stay zero-width for models without
 * reply signals, so no other model changes state width.
 */
template <class T>
ReplyBlockInfo reply_block_info(const NetworkStruct<T>& sn, std::size_t ind) {
    const std::size_t R = sn.nclasses;
    ReplyBlockInfo ri;
    ri.slot.assign(R, static_cast<std::size_t>(-1));
    if (sn.nvars.size() < ind || sn.nvars[ind - 1].size() < 3 * R + 1) return ri;
    std::size_t pos = 0;
    for (std::size_t j = 0; j < 2 * R + 1; ++j) pos += sn.nvars[ind - 1][j];
    for (std::size_t r = 1; r <= R; ++r)
        if (sn.nvars[ind - 1][2 * R + r] > 0) {
            ri.slot[r - 1] = pos;
            ri.classes.push_back(r);
            ++pos;
            ++ri.width;
        }
    return ri;
}

/** How many servers node `ind` is holding for pending replies, from its vars. */
template <class T>
double reply_blocked(const NetworkStruct<T>& sn, std::size_t ind, const std::vector<T>& var) {
    const ReplyBlockInfo ri = reply_block_info(sn, ind);
    double nb = 0;
    for (std::size_t i = 0; i < ri.classes.size(); ++i) {
        const std::size_t s = ri.slot[ri.classes[i] - 1];
        // The slot is an index into the local-variable block, which is the
        // TAIL of the row, so it is offset from the start of `var`.
        if (s != static_cast<std::size_t>(-1) && s < var.size())
            nb += num_traits<T>::to_double(var[s]);
    }
    return nb;
}

/**
 * Servers node `ind` holds for pending replies (MATLAB `State.ctmcHeldServers`,
 * python `server_parallelism._held_servers`). Under server parallelism a
 * pending call of class r holds the `par[r-1]` servers its job seized, not one;
 * with `par` empty (every class seizes one server) it is `reply_blocked`.
 */
template <class T>
double reply_held_servers(const NetworkStruct<T>& sn, std::size_t ind, const std::vector<T>& var,
                          const std::vector<double>& par) {
    const ReplyBlockInfo ri = reply_block_info(sn, ind);
    double h = 0;
    for (std::size_t i = 0; i < ri.classes.size(); ++i) {
        const std::size_t r = ri.classes[i];
        const std::size_t s = ri.slot[r - 1];
        if (s == static_cast<std::size_t>(-1) || s >= var.size()) continue;
        h += (r - 1 < par.size() ? par[r - 1] : 1.0) * num_traits<T>::to_double(var[s]);
    }
    return h;
}

/**
 * Port of `State.afterEventStationReply`: a REPLY signal completes a
 * synchronous call at the station holding the server for it.
 *
 * A REPLY is not a negative customer. It releases one held server and then
 * JOINS as an ordinary job carrying the call result onward, so unlike
 * NEGATIVE or CATASTROPHE it is not annihilated.
 *
 * PASS-THROUGH is the subtle part: the released server is taken by the reply
 * ITSELF, never by a waiting job. The reply is work this station already paid
 * for, so queueing it behind the residents both misreports its residence and
 * steals capacity. Its service is typically Immediate, so the server is handed
 * straight back and the ordinary departure path then promotes the head of
 * line -- which also keeps the occupancy within the server count, unlike
 * admitting the reply on top of a promoted job.
 */
template <class T>
EventOutcome<T> after_event_station_reply(const NetworkStruct<T>& sn, std::size_t ind,
                                          const std::vector<T>& inspace, std::size_t cls) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    const T one = num_traits<T>::from_int(1), zero = num_traits<T>::from_int(0);
    EventOutcome<T> out;
    if (ist == 0) throw InputError("after_event_station_reply: node is not a station");
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());
    const ReplyBlockInfo ri = reply_block_info(sn, ind);
    const double S = sn.stations[ist - 1].nservers;

    // The calling class this reply releases: the one whose expected reply IS
    // this class and which holds a block here.
    std::size_t callclass = 0;
    for (std::size_t i = 0; i < ri.classes.size(); ++i) {
        const std::size_t r = ri.classes[i];
        if (sn.syncreply.size() >= r && sn.syncreply[r - 1] == cls) {
            callclass = r;
            break;
        }
    }

    std::vector<T> buf(inspace.begin(), inspace.begin() + L.bufw);
    std::vector<T> srv(inspace.begin() + L.bufw, inspace.begin() + L.bufw + L.srvw);
    std::vector<T> var(inspace.begin() + L.bufw + L.srvw, inspace.end());

    if (callclass > 0) {
        const std::size_t s = ri.slot[callclass - 1];
        if (s != static_cast<std::size_t>(-1) && s < var.size() &&
            num_traits<T>::to_double(var[s]) > 0)
            var[s] -= one;
    }

    // The reply joins: into a free server, enumerating its entry phase, or at
    // the tail of the buffer. Servers still held for OTHER pending replies are
    // not available, which is what `Seff` subtracts.
    const double seff = S - reply_blocked(sn, ind, var);
    double occ = 0;
    for (std::size_t j = 0; j < srv.size(); ++j) occ += num_traits<T>::to_double(srv[j]);
    bool fits = occ < seff;
    // Server parallelism counts SERVERS: n_r per job in service and per call
    // still held, plus the n of the reply's own class (MATLAB
    // `sub_joinReply`, python `parallel_fits`).
    const std::vector<double> par = sn.stations[ist - 1].sched == SchedStrategy::FCFS
                                        ? parallelism_of(sn, ind)
                                        : std::vector<double>();
    if (!par.empty()) {
        double busy = 0;
        for (std::size_t r = 0; r < R; ++r)
            for (std::size_t k = 0; k < L.K[r]; ++k)
                busy += par[r] * num_traits<T>::to_double(srv[L.Ks[r] + k]);
        fits = busy + reply_held_servers(sn, ind, var, par) + par[cls - 1] <= S;
    }
    if (fits) {
        const std::vector<T> pentry = entry_phase_dist(sn, ist, cls);
        for (std::size_t ke = 0; ke < L.K[cls - 1]; ++ke) {
            if (num_traits<T>::to_double(pentry[ke]) <= 0) continue;
            std::vector<T> s2 = srv;
            s2[L.Ks[cls - 1] + ke] += one;
            std::vector<T> row = buf;
            row.insert(row.end(), s2.begin(), s2.end());
            row.insert(row.end(), var.begin(), var.end());
            out.space.push_back(row);
            out.rate.push_back(num_traits<T>::from_int(-1));
            out.prob.push_back(pentry[ke]);
        }
        return out;
    }
    // Every available server is busy: queue at the tail, which for a
    // right-aligned buffer is the LAST empty slot.
    std::vector<T> b2 = buf;
    std::size_t slot = b2.size();
    for (std::size_t b = 0; b < b2.size(); ++b)
        if (num_traits<T>::to_double(b2[b]) == 0) slot = b;
    if (slot == b2.size()) {
        b2.insert(b2.begin(), zero);
        slot = 0;
    }
    b2[slot] = num_traits<T>::from_int(static_cast<long>(cls));
    std::vector<T> row = b2;
    row.insert(row.end(), srv.begin(), srv.end());
    row.insert(row.end(), var.begin(), var.end());
    out.space.push_back(row);
    out.rate.push_back(num_traits<T>::from_int(-1));
    out.prob.push_back(one);
    return out;
}


/** Read (pos, swk, ctr) out of the local-variable block. */
template <class T>
void polling_get(const PollingInfo<T>& pi, const std::vector<T>& var, std::size_t srvclass,
                 std::size_t& pos, std::size_t& swk, long& ctr) {
    pos = pi.ipos != static_cast<std::size_t>(-1)
              ? static_cast<std::size_t>(num_traits<T>::to_double(var[pi.off + pi.ipos]))
              : (srvclass > 0 && srvclass <= pi.pos_of.size() && pi.pos_of[srvclass - 1] > 0
                     ? pi.pos_of[srvclass - 1]
                     : (pi.canon_pos > 0 ? pi.canon_pos : 1));
    swk = pi.iswk != static_cast<std::size_t>(-1)
              ? static_cast<std::size_t>(num_traits<T>::to_double(var[pi.off + pi.iswk]))
              : 0;
    ctr = pi.ictr != static_cast<std::size_t>(-1)
              ? static_cast<long>(num_traits<T>::to_double(var[pi.off + pi.ictr]))
              : 0;
}

/** Write (pos, swk, ctr) back into the local-variable block. */
template <class T>
std::vector<T> polling_set(const PollingInfo<T>& pi, std::vector<T> var, std::size_t pos,
                           std::size_t swk, long ctr) {
    if (pi.ipos != static_cast<std::size_t>(-1))
        var[pi.off + pi.ipos] = num_traits<T>::from_int(static_cast<long>(pos));
    if (pi.iswk != static_cast<std::size_t>(-1))
        var[pi.off + pi.iswk] = num_traits<T>::from_int(static_cast<long>(swk));
    if (pi.ictr != static_cast<std::size_t>(-1))
        var[pi.off + pi.ictr] = num_traits<T>::from_int(ctr);
    return var;
}

/** Port of `State.pollingBudget`: how many services this visit may perform. */
template <class T>
long polling_budget(const PollingInfo<T>& pi, long nbufq) {
    switch (pi.ptype) {
        case lang::PollingType::EXHAUSTIVE: return 0;  // unused: drains instead
        case lang::PollingType::GATED: return nbufq;   // exactly those found
        case lang::PollingType::KLIMITED: return static_cast<long>(pi.pk);
        case lang::PollingType::DECREMENTING: return nbufq - 1;
        case lang::PollingType::GLIMITED: return std::min(static_cast<long>(pi.pk), nbufq);
        default: throw UnsupportedError(ErrorKind{"SchedStrategy_POLLING"}, "polling_budget: unsupported polling type");
    }
}

/**
 * Port of `State.pollingNext`: where the server goes from buffer `pos`.
 *
 * Returns mode 1 to open a visit at q, 2 to enter the switchover into q, and 0
 * to PARK. Parking is reachable only with every switchover immediate, where a
 * server completing a full lap without finding work would otherwise cycle in
 * zero time forever.
 */
template <class T>
void polling_next(const PollingInfo<T>& pi, std::size_t pos, const std::vector<long>& nbuf,
                  std::size_t R, bool arrived, std::size_t& q, int& mode, long& budget) {
    if (arrived && pi.polled[pos - 1] && nbuf[pos - 1] > 0) {
        // The switchover into pos is already paid for, so a visit starts here.
        q = pos;
        mode = 1;
        budget = polling_budget(pi, nbuf[pos - 1]);
        return;
    }
    std::size_t p = pos;
    for (std::size_t step = 0; step < R; ++step) {  // a full lap, ending at pos
        p = p % R + 1;
        if (!pi.polled[p - 1]) continue;
        if (pi.has_sw[p - 1]) {
            q = p;
            mode = 2;
            budget = 0;
            return;
        }
        if (nbuf[p - 1] > 0) {
            q = p;
            mode = 1;
            budget = polling_budget(pi, nbuf[p - 1]);
            return;
        }
    }
    q = pos;
    mode = 0;
    budget = 0;
}

/** Port of `State.pollingLand`: the states the walk lands in, with weights. */
template <class T>
void polling_land(const NetworkStruct<T>& sn, std::size_t ist, const PollingInfo<T>& pi,
                  std::size_t q, int mode, long budget, const std::vector<T>& buf,
                  const std::vector<T>& srv, const std::vector<T>& var, const RowLayout<T>& L,
                  std::vector<std::vector<T>>& rows, std::vector<T>& probs) {
    const T one = num_traits<T>::from_int(1);
    if (mode == 1) {
        // Open or continue a visit at q: pull a waiting class-q job in.
        std::vector<T> b2 = buf;
        b2[q - 1] -= one;
        const std::vector<T> pentry = entry_phase_dist(sn, ist, q);
        for (std::size_t ke = 0; ke < L.K[q - 1]; ++ke) {
            if (num_traits<T>::to_double(pentry[ke]) <= 0) continue;
            std::vector<T> s2 = srv;
            s2[L.Ks[q - 1] + ke] += one;
            std::vector<T> row = b2;
            row.insert(row.end(), s2.begin(), s2.end());
            const std::vector<T> v2 = polling_set(pi, var, q, 0, budget);
            row.insert(row.end(), v2.begin(), v2.end());
            rows.push_back(row);
            probs.push_back(pentry[ke]);
        }
    } else if (mode == 2) {
        // Enter the switchover into q: the facility stays EMPTY while walking.
        for (std::size_t ke = 0; ke < pi.ksw[q - 1]; ++ke) {
            if (num_traits<T>::to_double(pi.sw_pie[q - 1][ke]) <= 0) continue;
            std::vector<T> row = buf;
            row.insert(row.end(), srv.begin(), srv.end());
            const std::vector<T> v2 = polling_set(pi, var, q, ke + 1, 0);
            row.insert(row.end(), v2.begin(), v2.end());
            rows.push_back(row);
            probs.push_back(pi.sw_pie[q - 1][ke]);
        }
    } else {
        // Park: held until the next arrival wakes the server.
        std::vector<T> row = buf;
        row.insert(row.end(), srv.begin(), srv.end());
        const std::vector<T> v2 = polling_set(pi, var, q, 0, 0);
        row.insert(row.end(), v2.begin(), v2.end());
        rows.push_back(row);
        probs.push_back(one);
    }
}


/** Port of `State.pollingGetFull`: [pos, swk, ctr, src, tht, trt_1..R]. */
template <class T>
std::vector<long> polling_get_full(const PollingInfo<T>& pi, const std::vector<T>& var, std::size_t srvclass) {
    const std::size_t R = pi.polled.size();
    std::vector<long> c(5 + R, 0);
    std::size_t pos = 0, swk = 0;
    long ctr = 0;
    polling_get(pi, var, srvclass, pos, swk, ctr);
    c[0] = static_cast<long>(pos);
    c[1] = static_cast<long>(swk);
    c[2] = ctr;
    const std::size_t npos = static_cast<std::size_t>(-1);
    auto rd = [&](std::size_t i) { return static_cast<long>(num_traits<T>::to_double(var[pi.off + i])); };
    if (pi.isrc != npos)
        c[3] = rd(pi.isrc);
    else if (c[1] > 0)
        c[3] = static_cast<long>(pi.src_default);
    if (pi.itht != npos) c[4] = rd(pi.itht);
    for (std::size_t r = 0; r < R && r < pi.itrt.size(); ++r)
        if (pi.itrt[r] != npos) c[5 + r] = rd(pi.itrt[r]);
    return c;
}

/** Port of `State.pollingSetFull`: write the materialized entries back. */
template <class T>
std::vector<T> polling_set_full(const PollingInfo<T>& pi, std::vector<T> var, const std::vector<long>& c) {
    var = polling_set(pi, var, static_cast<std::size_t>(c[0]), static_cast<std::size_t>(c[1]), c[2]);
    const std::size_t npos = static_cast<std::size_t>(-1);
    if (pi.isrc != npos) var[pi.off + pi.isrc] = num_traits<T>::from_int(c[3]);
    if (pi.itht != npos) var[pi.off + pi.itht] = num_traits<T>::from_int(c[4]);
    for (std::size_t r = 0; r < pi.itrt.size(); ++r)
        if (pi.itrt[r] != npos) var[pi.off + pi.itrt[r]] = num_traits<T>::from_int(c[5 + r]);
    return var;
}

/** Port of `State.pollingChoose`: the next buffer under a load-dependent order, 0 if none. */
template <class T>
std::size_t polling_choose(const PollingInfo<T>& pi, std::size_t i, const std::vector<long>& nbuf) {
    const std::size_t R = pi.polled.size();
    auto skip_empty = [&]() -> std::size_t {
        std::size_t p = i;
        for (std::size_t step = 0; step < R; ++step) {
            p = p % R + 1;
            if (pi.polled[p - 1] && nbuf[p - 1] > 0) return p;
        }
        return 0;
    };
    switch (pi.order) {
        case lang::PollingOrder::THRESHOLD:
            if (nbuf[pi.thr_class - 1] > pi.thr_l) return pi.thr_class;
            return skip_empty();
        case lang::PollingOrder::SKIPEMPTY:
            return skip_empty();
        case lang::PollingOrder::LQF: {
            long best = 0;
            std::size_t j = 0, p = i;
            for (std::size_t step = 0; step < R; ++step) {
                p = p % R + 1;
                if (pi.polled[p - 1] && nbuf[p - 1] > best) {
                    best = nbuf[p - 1];
                    j = p;
                }
            }
            return j;
        }
        default:
            throw InternalError(ErrorKind{"Invariant"}, "polling_choose called for a cyclic polling order.");
    }
}

namespace polling_detail {

template <class T>
void add_row(PollingAdvance<T>& B, const std::vector<long>& c, int mode, std::size_t q, T prob) {
    B.C.push_back(c);
    B.mode.push_back(mode);
    B.q.push_back(q);
    B.prob.push_back(prob);
}

template <class T>
void add_visit(const PollingInfo<T>& pi, PollingAdvance<T>& B, std::vector<long> c, std::size_t p,
               std::size_t r, const std::vector<long>& nbuf, T prob) {
    c[0] = static_cast<long>(p);
    c[1] = 0;
    c[3] = 0;
    c[2] = polling_budget(pi, nbuf[r - 1]);
    if (pi.tmode == lang::PollingTimer::LOCAL) {
        for (std::size_t k = 0; k < pi.tk[r - 1]; ++k) {
            if (num_traits<T>::to_double(pi.t_pie[r - 1][k]) <= 0) continue;
            std::vector<long> ck = c;
            ck[4] = static_cast<long>(k + 1);
            add_row(B, ck, 1, r, T(prob * pi.t_pie[r - 1][k]));
        }
    } else {
        add_row(B, c, 1, r, prob);
    }
}

template <class T>
void arrive_at(const PollingInfo<T>& pi, PollingAdvance<T>& B, const std::vector<long>& c,
               const std::vector<long>& nbuf, std::size_t p, T prob, std::vector<std::vector<long>>& passC,
               std::vector<T>& passP) {
    const std::size_t r = pi.ring[p - 1];
    if (pi.tmode == lang::PollingTimer::GLOBAL) {
        const long trt = c[5 + r - 1];
        for (std::size_t k = 0; k < pi.tk[r - 1]; ++k) {
            if (num_traits<T>::to_double(pi.t_pie[r - 1][k]) <= 0) continue;
            std::vector<long> ck = c;
            ck[5 + r - 1] = static_cast<long>(k + 1);  // TRT_r restarts at every token arrival
            const T pk = T(prob * pi.t_pie[r - 1][k]);
            if (trt > 0 && nbuf[r - 1] > 0) {
                ck[0] = static_cast<long>(p);
                ck[2] = polling_budget(pi, nbuf[r - 1]);
                ck[4] = trt;
                add_row(B, ck, 1, r, pk);
            } else {
                passC.push_back(ck);
                passP.push_back(pk);
            }
        }
        return;
    }
    if (nbuf[r - 1] > 0) {
        add_visit(pi, B, c, p, r, nbuf, prob);
    } else {
        passC.push_back(c);
        passP.push_back(prob);
    }
}

template <class T>
void walk(const PollingInfo<T>& pi, PollingAdvance<T>& B, std::vector<long> c, const std::vector<long>& nbuf,
          std::size_t p, bool arrived, std::size_t steps_left, T prob, std::size_t startpos) {
    if (arrived) {
        std::vector<std::vector<long>> passC;
        std::vector<T> passP;
        arrive_at(pi, B, c, nbuf, p, prob, passC, passP);
        for (std::size_t b = 0; b < passC.size(); ++b)
            walk(pi, B, passC[b], nbuf, p, false, steps_left, passP[b], startpos);
        return;
    }
    if (steps_left == 0) {
        c[0] = static_cast<long>(startpos);
        add_row(B, c, 0, 0, prob);
        return;
    }
    const std::size_t p2 = p % pi.M + 1;
    if (!pi.polled[pi.ring[p2 - 1] - 1]) {
        walk(pi, B, c, nbuf, p2, false, steps_left - 1, prob, startpos);
        return;
    }
    if (pi.has_sw[p2 - 1]) {
        for (std::size_t k = 0; k < pi.ksw[p2 - 1]; ++k) {
            if (num_traits<T>::to_double(pi.sw_pie[p2 - 1][k]) <= 0) continue;
            std::vector<long> ck = c;
            ck[0] = static_cast<long>(p2);
            ck[1] = static_cast<long>(k + 1);
            add_row(B, ck, 2, 0, T(prob * pi.sw_pie[p2 - 1][k]));
        }
        return;
    }
    walk(pi, B, c, nbuf, p2, true, steps_left - 1, prob, startpos);
}

}  // namespace polling_detail

/**
 * Port of `State.pollingAdvance`: every tangible controller configuration the
 * server reaches from `c` (pos = the position it LEAVES, or, with `arrived`,
 * the one it has just reached), with its probability.
 */
template <class T>
PollingAdvance<T> polling_advance(const PollingInfo<T>& pi, std::vector<long> c, const std::vector<long>& nbuf,
                                  bool arrived) {
    PollingAdvance<T> B;
    const T one = num_traits<T>::from_int(1);
    c[1] = 0;
    c[2] = 0;  // the visit budget is reset with the walk
    c[3] = 0;
    c[4] = 0;
    if (pi.ld) {
        const std::size_t i = static_cast<std::size_t>(c[0]);
        if (arrived && nbuf[i - 1] > 0) {
            polling_detail::add_visit(pi, B, c, i, i, nbuf, one);
            return B;
        }
        const std::size_t j = polling_choose(pi, i, nbuf);
        if (j == 0) {
            polling_detail::add_row(B, c, 0, 0, one);  // wait at the buffer just left
        } else if (j == i || !pi.has_sw[i - 1]) {
            polling_detail::add_visit(pi, B, c, j, j, nbuf, one);
        } else {
            for (std::size_t k = 0; k < pi.ksw[i - 1]; ++k) {
                if (num_traits<T>::to_double(pi.sw_pie[i - 1][k]) <= 0) continue;
                std::vector<long> ck = c;
                ck[0] = static_cast<long>(j);
                ck[1] = static_cast<long>(k + 1);
                ck[3] = static_cast<long>(i);
                polling_detail::add_row(B, ck, 2, 0, pi.sw_pie[i - 1][k]);
            }
        }
        return B;
    }
    const std::size_t p = static_cast<std::size_t>(c[0]);
    polling_detail::walk(pi, B, c, nbuf, p, arrived, pi.M, one, p);
    return B;
}

/** Port of `State.pollingLandAll`: the state rows the advance outcomes land in. */
template <class T>
void polling_land_all(const NetworkStruct<T>& sn, std::size_t ist, const PollingInfo<T>& pi,
                      const PollingAdvance<T>& B, const std::vector<T>& buf, const std::vector<T>& srv,
                      const std::vector<T>& var, const RowLayout<T>& L, std::vector<std::vector<T>>& rows,
                      std::vector<T>& probs, std::vector<std::size_t>& starts) {
    const T one = num_traits<T>::from_int(1);
    for (std::size_t b = 0; b < B.mode.size(); ++b) {
        const std::vector<T> v2 = polling_set_full(pi, var, B.C[b]);
        if (B.mode[b] == 1) {
            const std::size_t q = B.q[b];
            std::vector<T> b2 = buf;
            b2[q - 1] -= one;
            const std::vector<T> pentry = entry_phase_dist(sn, ist, q);
            for (std::size_t ke = 0; ke < L.K[q - 1]; ++ke) {
                if (num_traits<T>::to_double(pentry[ke]) <= 0) continue;
                std::vector<T> s2 = srv;
                s2[L.Ks[q - 1] + ke] += one;
                std::vector<T> row = b2;
                row.insert(row.end(), s2.begin(), s2.end());
                row.insert(row.end(), v2.begin(), v2.end());
                rows.push_back(row);
                probs.push_back(T(B.prob[b] * pentry[ke]));
                starts.push_back(q);
            }
        } else {
            std::vector<T> row = buf;
            row.insert(row.end(), srv.begin(), srv.end());
            row.insert(row.end(), v2.begin(), v2.end());
            rows.push_back(row);
            probs.push_back(B.prob[b]);
            starts.push_back(0);
        }
    }
}

/**
 * Port of the SWITCH branch: a polling server advances its switchover timer.
 *
 * Unlike PHASE, which carries only the internal transitions of a phase-type and
 * leaves the absorption to DEP, this event carries BOTH -- a completed
 * switchover moves no job, so there is no departure to attach the absorption
 * to. It is therefore emitted even for a single-phase switchover, where it
 * consists of the absorption alone.
 */
template <class T>
EventOutcome<T> after_event_station_switch(const NetworkStruct<T>& sn, std::size_t ind,
                                           const std::vector<T>& inspace, std::size_t cls) {
    const std::size_t R = sn.nclasses;
    const std::size_t ist = sn.nodes[ind - 1].station;
    const T one = num_traits<T>::from_int(1);
    EventOutcome<T> out;
    if (ist == 0) throw InputError("after_event_station_switch: node is not a station");
    const PollingInfo<T> pinfo = polling_info(sn, ind);
    polling_require_ph(pinfo);
    if (!pinfo.valid || !pinfo.swclass[cls - 1]) return out;
    const RowLayout<T> L = row_layout(sn, ind, inspace.size());

    const std::vector<T> buf(inspace.begin(), inspace.begin() + L.bufw);
    const std::vector<T> srv(inspace.begin() + L.bufw, inspace.begin() + L.bufw + L.srvw);
    const std::vector<T> var(inspace.begin() + L.bufw + L.srvw, inspace.end());
    std::size_t srvclass = 0;
    for (std::size_t r = 1; r <= R && srvclass == 0; ++r)
        for (std::size_t p = 0; p < L.K[r - 1]; ++p)
            if (num_traits<T>::to_double(srv[L.Ks[r - 1] + p]) > 0) {
                srvclass = r;
                break;
            }
    const std::vector<long> cS = polling_get_full(pinfo, var, srvclass);
    std::vector<long> nbuf(R, 0);
    for (std::size_t r = 0; r < R && r < L.bufw; ++r)
        nbuf[r] = static_cast<long>(num_traits<T>::to_double(buf[r]));
    auto emit = [&](const std::vector<T>& b, const std::vector<T>& sv, const std::vector<long>& c, T rate) {
        const std::vector<T> v2 = polling_set_full(pinfo, var, c);
        std::vector<T> row = b;
        row.insert(row.end(), sv.begin(), sv.end());
        row.insert(row.end(), v2.begin(), v2.end());
        out.space.push_back(row);
        out.rate.push_back(rate);
        out.prob.push_back(one);
        tag_last(out, 0, 0);
    };

    // (a) The switchover the server is walking, when it leads to `cls`.
    if (srvclass == 0 && cS[1] > 0) {
        const std::size_t dest = pinfo.ld ? static_cast<std::size_t>(cS[0]) : pinfo.ring[cS[0] - 1];
        const std::size_t law = pinfo.ld ? static_cast<std::size_t>(cS[3]) : static_cast<std::size_t>(cS[0]);
        if (dest == cls) {
            const std::size_t swk = static_cast<std::size_t>(cS[1]);
            const Matrix<T>& D0 = pinfo.sw_d0[law - 1];
            const Matrix<T>& D1 = pinfo.sw_d1[law - 1];
            for (std::size_t kd = 0; kd < pinfo.ksw[law - 1]; ++kd) {
                if (kd + 1 == swk) continue;
                if (num_traits<T>::to_double(D0(swk - 1, kd)) <= 0) continue;
                std::vector<long> cK = cS;
                cK[1] = static_cast<long>(kd + 1);
                emit(buf, srv, cK, D0(swk - 1, kd));
            }
            T rate = num_traits<T>::from_int(0);
            for (std::size_t kd = 0; kd < pinfo.ksw[law - 1]; ++kd) rate += D1(swk - 1, kd);
            if (num_traits<T>::to_double(rate) > 0) {
                const PollingAdvance<T> BS = polling_advance(pinfo, cS, nbuf, true);
                std::vector<std::vector<T>> rows;
                std::vector<T> probs;
                std::vector<std::size_t> starts;
                polling_land_all(sn, ist, pinfo, BS, buf, srv, var, L, rows, probs, starts);
                for (std::size_t j = 0; j < rows.size(); ++j) {
                    // A leg re-entering the same phase of the same switchover
                    // lands in the departure state: a self-loop, not a transition.
                    if (rows[j] == inspace) continue;
                    out.space.push_back(rows[j]);
                    out.rate.push_back(T(rate * probs[j]));
                    out.prob.push_back(one);
                    tag_last(out, starts[j], 0);
                }
            }
        }
    }

    // (b) The visit timer of the class in service.
    if (pinfo.tmode != lang::PollingTimer::NONE && srvclass == cls && cS[4] > 0) {
        const std::size_t tht = static_cast<std::size_t>(cS[4]);
        const Matrix<T>& D0 = pinfo.t_d0[cls - 1];
        const Matrix<T>& D1 = pinfo.t_d1[cls - 1];
        for (std::size_t kd = 0; kd < pinfo.tk[cls - 1]; ++kd) {
            if (kd + 1 == tht) continue;
            if (num_traits<T>::to_double(D0(tht - 1, kd)) <= 0) continue;
            std::vector<long> cK = cS;
            cK[4] = static_cast<long>(kd + 1);
            emit(buf, srv, cK, D0(tht - 1, kd));
        }
        T rate = num_traits<T>::from_int(0);
        for (std::size_t kd = 0; kd < pinfo.tk[cls - 1]; ++kd) rate += D1(tht - 1, kd);
        if (num_traits<T>::to_double(rate) > 0) {
            std::vector<long> cX = cS;
            cX[4] = 0;
            if (!pinfo.tpreempt) {
                emit(buf, srv, cX, rate);
            } else {
                // The job in service returns to its buffer and the server moves on.
                std::vector<T> srvX = srv;
                for (std::size_t p = 0; p < L.K[cls - 1]; ++p) srvX[L.Ks[cls - 1] + p] = num_traits<T>::from_int(0);
                std::vector<T> bufX = buf;
                bufX[cls - 1] += one;
                std::vector<long> nbufX = nbuf;
                nbufX[cls - 1] += 1;
                const PollingAdvance<T> BX = polling_advance(pinfo, cX, nbufX, false);
                std::vector<std::vector<T>> rows;
                std::vector<T> probs;
                std::vector<std::size_t> starts;
                polling_land_all(sn, ist, pinfo, BX, bufX, srvX, var, L, rows, probs, starts);
                for (std::size_t j = 0; j < rows.size(); ++j) {
                    out.space.push_back(rows[j]);
                    out.rate.push_back(T(rate * probs[j]));
                    out.prob.push_back(one);
                    tag_last(out, starts[j], cls);
                }
            }
        }
    }

    // (c) The target rotation timer of `cls` under a timed token.
    if (pinfo.tmode == lang::PollingTimer::GLOBAL && cS[5 + cls - 1] > 0) {
        const std::size_t trt = static_cast<std::size_t>(cS[5 + cls - 1]);
        const Matrix<T>& D0 = pinfo.t_d0[cls - 1];
        const Matrix<T>& D1 = pinfo.t_d1[cls - 1];
        for (std::size_t kd = 0; kd < pinfo.tk[cls - 1]; ++kd) {
            if (kd + 1 == trt) continue;
            if (num_traits<T>::to_double(D0(trt - 1, kd)) <= 0) continue;
            std::vector<long> cK = cS;
            cK[5 + cls - 1] = static_cast<long>(kd + 1);
            emit(buf, srv, cK, D0(trt - 1, kd));
        }
        T rate = num_traits<T>::from_int(0);
        for (std::size_t kd = 0; kd < pinfo.tk[cls - 1]; ++kd) rate += D1(trt - 1, kd);
        if (num_traits<T>::to_double(rate) > 0) {
            std::vector<long> cK = cS;
            cK[5 + cls - 1] = 0;  // the token will be late at `cls`
            emit(buf, srv, cK, rate);
        }
    }
    pad_tags(out);
    return out;
}


/**
 * Port of `State.afterEventCache`: events at a Cache node.
 *
 * A Cache is stateful but is NOT a station, so its row is [per-class counts |
 * cache contents | retrieval bitmap] with no buffer or server block. The
 * contents region holds one column per cached slot, laid out list by list;
 * `cpos(i,j)` is position j of list i.
 *
 * A READ is INSTANTANEOUS: every branch fires at `GlobalConstants::Immediate`,
 * because the read is a routing decision rather than a service. The job enters
 * in its read class and leaves in the hit or miss class, so the transition
 * both moves the job between classes and rewrites the cache contents.
 */
template <class T>
EventOutcome<T> after_event_cache(const NetworkStruct<T>& sn, std::size_t ind,
                                  const std::vector<T>& inspace, EventType event,
                                  std::size_t cls) {
    const std::size_t R = sn.nclasses;
    const T one = num_traits<T>::from_int(1), zero = num_traits<T>::from_int(0);
    const T imm = num_traits<T>::from_double(GlobalConstants::Immediate);
    EventOutcome<T> out;
    const typename std::map<std::size_t, CacheParam<T>>::const_iterator ci = sn.nodeparam.find(ind);
    if (ci == sn.nodeparam.end()) throw InputError("after_event_cache: node has no CacheParam");
    const CacheParam<T>& cp = ci->second;
    const std::size_t h = cp.itemcap.size();
    const std::size_t n = cp.nitems;
    std::size_t tcc = 0;  // total cache capacity, the width of the contents region
    for (std::size_t i = 0; i < h; ++i)
        if (cp.itemcap[i] > 0) tcc += static_cast<std::size_t>(cp.itemcap[i]);
    // cpos(i,j): position j (1-based) of list i (1-based) in the contents region.
    const std::vector<int>& m = cp.itemcap;
    struct Cpos {
        const std::vector<int>& m;
        std::size_t operator()(std::size_t i, std::size_t j) const {
            std::size_t base = 0;
            for (std::size_t t = 0; t + 1 < i; ++t) base += static_cast<std::size_t>(m[t]);
            return base + j - 1;
        }
    } cpos{m};

    std::vector<T> srv(inspace.begin(), inspace.begin() + R);
    std::vector<T> var(inspace.begin() + R, inspace.end());

    if (event == EventType::ARV) {
        srv[cls - 1] += one;
        std::vector<T> row = srv;
        row.insert(row.end(), var.begin(), var.end());
        out.space.push_back(row);
        out.rate.push_back(num_traits<T>::from_int(-1));  // passive
        out.prob.push_back(one);
        return out;
    }

    if (event == EventType::DEP) {
        if (num_traits<T>::to_double(srv[cls - 1]) <= 0) return out;
        // A retrieval-class job departs the cache only to BEGIN a retrieval
        // (cache -> queue). Nothing in the cache state separates such an outbound job
        // from an inbound one, back from the retrieval stations and due to complete its
        // fetch on the next READ: both sit in the same per-class server slot. Left
        // ambiguous, the DEP and the READ syncs are both enabled and, both being
        // immediate, split the probability evenly, so a fetch spans a Geom(1/2) number
        // of station visits. Its mean is unchanged (E[N]=1), but its second moment gains
        // 2*E0[F]^2 and with it the delayed-hit queue length
        // d_i = phi_i lambda_i E0[F_i^2]/(2 E0[F_i]), which for an exponential fetch
        // comes out exactly twice too large. The per-item in-flight bit resolves the
        // ambiguity: the outbound departure below sets it and the READ that completes
        // the fetch clears it, so an outbound job (bit clear) may depart, while an
        // inbound one (bit set) may not and is left with its READ as the only action.
        // The block lifts as soon as another job shares the cache server, because the
        // READ cannot fire then either (it requires exactly one job present) and the
        // departure is the only way out of the state.
        if (cp.retrieval_capacity > 0 && !cp.retrieval_classes.empty()) {
            std::size_t item_dep = 0;
            for (std::size_t i = 0; i < cp.retrieval_classes.size() && item_dep == 0; ++i)
                for (std::size_t c = 0; c < cp.retrieval_classes[i].size(); ++c)
                    if (cp.retrieval_classes[i][c] == cls) {
                        item_dep = i + 1;
                        break;
                    }
            if (item_dep != 0) {
                const std::size_t bitcol = tcc + item_dep - 1;
                if (bitcol < var.size()) {
                    if (num_traits<T>::to_double(var[bitcol]) != 0) {
                        double srvtot = 0;
                        for (std::size_t r = 0; r < R; ++r)
                            srvtot += num_traits<T>::to_double(srv[r]);
                        if (srvtot == 1) return out;  // inbound: only its READ is enabled
                    } else {
                        var[bitcol] = one;
                    }
                }
            } else {
                // A read class that owns retrieval classes always switches at the READ,
                // into a hit, a miss or a retrieval class; its cache -> station routing
                // exists only so that the retrieval classes can inherit it, and must
                // never carry the reading job itself out of the cache unread.
                bool owns = false;
                for (std::size_t i = 0; i < cp.retrieval_classes.size(); ++i)
                    if (cls - 1 < cp.retrieval_classes[i].size() &&
                        cp.retrieval_classes[i][cls - 1] != 0) {
                        owns = true;
                        break;
                    }
                if (owns) {
                    const std::size_t hc =
                        cls - 1 < cp.hitclass.size() ? static_cast<std::size_t>(cp.hitclass[cls - 1]) : 0;
                    const std::size_t mc =
                        cls - 1 < cp.missclass.size() ? static_cast<std::size_t>(cp.missclass[cls - 1]) : 0;
                    if (hc != cls && mc != cls) return out;
                }
            }
        }
        srv[cls - 1] -= one;
        std::vector<T> row = srv;
        row.insert(row.end(), var.begin(), var.end());
        out.space.push_back(row);
        out.rate.push_back(imm);  // the departure is instantaneous
        out.prob.push_back(one);
        return out;
    }

    if (event != EventType::READ) return out;

    // A READ needs exactly one job present, and it must be of the reading class.
    double tot = 0;
    for (std::size_t r = 0; r < R; ++r) tot += num_traits<T>::to_double(srv[r]);
    if (num_traits<T>::to_double(srv[cls - 1]) <= 0 || tot != 1) return out;
    if (cls - 1 >= cp.pread.size() || cp.pread[cls - 1].empty()) return out;
    const std::vector<T>& p = cp.pread[cls - 1];

    // The delayed-hit retrieval system. Block A (n columns) marks the items in
    // flight; block B (one column per retrieval class) counts the secondary
    // requests merged onto those fetches. Its width is read off the row rather
    // than off the parameters, because a struct whose space predates the block
    // still has to be walkable.
    const bool retr = cp.retrieval_capacity > 0 && !cp.retrieval_classes.empty();
    std::vector<std::size_t> rc_list, rc_items, rc_orig;
    if (retr) cache_retrieval_class_map(cp, rc_list, rc_items, rc_orig);
    const std::size_t block_b = tcc + n;
    std::size_t width_b = var.size() > block_b ? var.size() - block_b : 0;
    if (width_b != rc_list.size()) width_b = 0;
    // -1 is the sample path's unbounded merge; an exact solver enumerates block
    // B only up to the level it declared, and a merge past that level is refused
    // rather than folded into a state the space does not hold.
    const double maxpend = cp.max_pending_retrieval < 0
                               ? std::numeric_limits<double>::infinity()
                               : static_cast<double>(cp.max_pending_retrieval);
    bool from_retrieval = false;
    for (std::size_t j = 0; j < rc_list.size(); ++j)
        if (rc_list[j] == cls) from_retrieval = true;

    for (std::size_t k = 1; k <= n; ++k) {
        if (k - 1 >= p.size() || num_traits<T>::to_double(p[k - 1]) <= 0) continue;
        std::vector<T> srv_e = srv;
        srv_e[cls - 1] -= one;
        // The item is searched ONLY in the contents region; the trailing
        // retrieval slots are a different namespace.
        std::size_t posk = 0;
        for (std::size_t c = 0; c < tcc && c < var.size(); ++c)
            if (static_cast<std::size_t>(num_traits<T>::to_double(var[c])) == k) {
                posk = c + 1;
                break;
            }
        // A RETURNING RETRIEVAL always completes the miss that started it, so it
        // takes the miss branch even where the enumeration produced a (then
        // unreachable) state holding item k. A retrieval class has no hit class
        // to switch into either.
        if (from_retrieval) posk = 0;
        const Matrix<T>& ac = cp.accost.empty() || cls - 1 >= cp.accost.size() ||
                                      k - 1 >= cp.accost[cls - 1].size()
                                  ? Matrix<T>()
                                  : cp.accost[cls - 1][k - 1];
        const bool have_ac = ac.rows() >= h + 1 && ac.cols() >= h + 1;

        if (posk == 0) {
            // CACHE MISS, or one leg of a retrieval. A fetch is in flight iff
            // block A's bit for item k is set.
            const bool in_flight =
                retr && tcc + k <= var.size() && num_traits<T>::to_double(var[tcc + k - 1]) != 0;
            std::size_t r_class = 0;
            if (retr && k - 1 < cp.retrieval_classes.size() &&
                cls - 1 < cp.retrieval_classes[k - 1].size())
                r_class = cp.retrieval_classes[k - 1][cls - 1];
            // A retrieval-class job whose item is not recorded in the bitmap is
            // outbound: it has not reached the retrieval stations yet, so it has no
            // fetch to complete and only its departure is enabled.
            if (from_retrieval && !in_flight) continue;

            if (!from_retrieval && r_class != 0) {
                // BEGIN a fetch, or MERGE onto one already running. The merge is
                // the delayed hit: it adds nothing to the cache's server block,
                // and is held in block B until the fetch completes and releases
                // it in the hit class of the class that issued it.
                std::vector<T> srv_b = srv_e;
                std::vector<T> var_b = var;
                if (!in_flight) {
                    // The job switches to item k's retrieval class and waits in the cache
                    // server for the departure that carries it to the retrieval stations.
                    // That departure, not this READ, sets the in-flight bit, so that an
                    // outbound retrieval job (bit clear) is distinguishable from an
                    // inbound one (bit set); see the DEP branch above.
                    srv_b[r_class - 1] += one;
                } else {
                    if (width_b == 0) continue;
                    std::size_t bslot = width_b;
                    for (std::size_t j = 0; j < rc_list.size(); ++j)
                        if (rc_list[j] == r_class) { bslot = j; break; }
                    if (bslot >= width_b) continue;
                    double pend = 0;
                    for (std::size_t j = 0; j < width_b; ++j)
                        pend += num_traits<T>::to_double(var_b[block_b + j]);
                    if (pend >= maxpend) continue;  // beyond the truncation level
                    var_b[block_b + bslot] += one;
                }
                std::vector<T> row = srv_b;
                row.insert(row.end(), var_b.begin(), var_b.end());
                out.space.push_back(row);
                out.rate.push_back(T(p[k - 1] * imm));
                out.prob.push_back(one);
                continue;
            }

            // The fetch is complete (or there is no retrieval system): the job
            // leaves in the miss class, the item may be admitted into one of the
            // lists, and every request merged onto this fetch is released in the
            // SAME transition as a delayed hit.
            if (cls - 1 >= cp.missclass.size() || cp.missclass[cls - 1] == 0) continue;
            std::vector<T> srv_m = srv_e;
            srv_m[cp.missclass[cls - 1] - 1] += one;
            std::vector<T> var_m = var;
            if (tcc + k <= var_m.size()) var_m[tcc + k - 1] = zero;  // retrieval done
            for (std::size_t j = 0; j < width_b; ++j) {
                if (rc_items[j] != k) continue;
                const double held = num_traits<T>::to_double(var_m[block_b + j]);
                if (held <= 0) continue;
                const std::size_t oc = rc_orig[j];
                if (oc - 1 >= cp.hitclass.size() || cp.hitclass[oc - 1] == 0) continue;
                srv_m[cp.hitclass[oc - 1] - 1] += var_m[block_b + j];
                var_m[block_b + j] = zero;
            }

            // Column 1 of the access cost is the REJECT branch: the item passes
            // through without being cached at all.
            const T rej = have_ac ? ac(0, 0) : zero;
            if (num_traits<T>::to_double(rej) > 0) {
                std::vector<T> row = srv_m;
                row.insert(row.end(), var_m.begin(), var_m.end());
                out.space.push_back(row);
                out.rate.push_back(T(rej * p[k - 1] * imm));
                out.prob.push_back(one);
            }
            for (std::size_t l = 1; l <= h; ++l) {
                const T w = have_ac ? ac(0, l) : (l == 1 ? one : zero);
                if (num_traits<T>::to_double(w) <= 0) continue;
                if (m[l - 1] <= 0) continue;
                const std::size_t ml = static_cast<std::size_t>(m[l - 1]);
                if (cp.replacestrat == lang::ReplacementStrategy::RR) {
                    // Random replacement: the item lands uniformly in any slot.
                    for (std::size_t rr = 1; rr <= ml; ++rr) {
                        std::vector<T> vp = var_m;
                        vp[cpos(l, rr)] = num_traits<T>::from_int(static_cast<long>(k));
                        std::vector<T> row = srv_m;
                        row.insert(row.end(), vp.begin(), vp.end());
                        out.space.push_back(row);
                        out.rate.push_back(T(w * p[k - 1] /
                                             num_traits<T>::from_int(static_cast<long>(ml)) * imm));
                        out.prob.push_back(one);
                    }
                } else {
                    // The ordered families insert at the HEAD, shifting the list
                    // down by one and evicting its tail.
                    std::vector<T> vp = var_m;
                    for (std::size_t j = ml; j >= 2; --j) vp[cpos(l, j)] = var_m[cpos(l, j - 1)];
                    vp[cpos(l, 1)] = num_traits<T>::from_int(static_cast<long>(k));
                    T rate = T(w * p[k - 1] * imm);
                    // q-LRU admits a miss only with probability q; the rest
                    // passes through uncached.
                    if (cp.replacestrat == lang::ReplacementStrategy::QLRU) {
                        const T q = cp.qlru;
                        if (num_traits<T>::to_double(q) < 1) {
                            std::vector<T> row0 = srv_m;
                            row0.insert(row0.end(), var_m.begin(), var_m.end());
                            out.space.push_back(row0);
                            out.rate.push_back(T(rate * T(one - q)));
                            out.prob.push_back(one);
                        }
                        rate = T(rate * q);
                    }
                    if (num_traits<T>::to_double(rate) <= 0) continue;
                    std::vector<T> row = srv_m;
                    row.insert(row.end(), vp.begin(), vp.end());
                    out.space.push_back(row);
                    out.rate.push_back(rate);
                    out.prob.push_back(one);
                }
            }
        } else {
            // CACHE HIT: the job leaves in the hit class. Which list it was
            // found in decides how the contents move.
            if (cls - 1 >= cp.hitclass.size() || cp.hitclass[cls - 1] == 0) continue;
            std::vector<T> srv_h = srv_e;
            srv_h[cp.hitclass[cls - 1] - 1] += one;
            std::size_t li = 1, acc = 0;
            for (std::size_t t = 0; t < h; ++t) {
                const std::size_t mt = m[t] > 0 ? static_cast<std::size_t>(m[t]) : 0;
                if (posk <= acc + mt) { li = t + 1; break; }
                acc += mt;
            }
            const std::size_t j = posk - acc;
            if (li < h) {
                // A HIT BELOW THE TERMINAL LIST PROMOTES, and that is what makes
                // an h-list cache more than h caches side by side. Row `li` of
                // the access cost routes the item from list li into list
                // inew >= li, exactly as `afterEventCache.m` does over `inew =
                // i:h`; an empty accost is the reference default
                // `diag(ones(1,h),1)` with a 1 in the bottom-right, the linear
                // cache that moves the item one list up. Omitting this branch
                // froze every list above the first at its initial contents: on
                // m=[2,1] only 12 of the 60 configurations stayed reachable, and
                // the CTMC hit ratio of cache_compare_replc came out 4.9% low.
                for (std::size_t inew = li; inew <= h; ++inew) {
                    if (m[inew - 1] <= 0) continue;
                    const std::size_t mn = static_cast<std::size_t>(m[inew - 1]);
                    const T w = have_ac ? ac(li, inew) : (inew == li + 1 ? one : zero);
                    if (num_traits<T>::to_double(w) <= 0) continue;
                    if (inew == li) {
                        // A hit that stays in list li is a leaf hit (Gast-Van Houdt, QUESTA 2016): the LRU family
                        // moves the item to the head of list li, while FIFO, strict FIFO and RR change nothing.
                        std::vector<T> vp = var;
                        const bool lru = cp.replacestrat != lang::ReplacementStrategy::RR &&
                                         cp.replacestrat != lang::ReplacementStrategy::FIFO &&
                                         cp.replacestrat != lang::ReplacementStrategy::SFIFO;
                        if (lru) {
                            for (std::size_t t = j; t >= 2; --t) vp[cpos(li, t)] = var[cpos(li, t - 1)];
                            vp[cpos(li, 1)] = var[cpos(li, j)];
                        }
                        std::vector<T> row = srv_h;
                        row.insert(row.end(), vp.begin(), vp.end());
                        out.space.push_back(row);
                        out.rate.push_back(T(w * p[k - 1] * imm));
                        out.prob.push_back(one);
                        continue;
                    }
                    if (cp.replacestrat == lang::ReplacementStrategy::RR) {
                        // Random replacement swaps with a uniformly drawn slot.
                        for (std::size_t r = 1; r <= mn; ++r) {
                            std::vector<T> vp = var;
                            vp[cpos(li, j)] = var[cpos(inew, r)];
                            vp[cpos(inew, r)] = num_traits<T>::from_int(static_cast<long>(k));
                            std::vector<T> row = srv_h;
                            row.insert(row.end(), vp.begin(), vp.end());
                            out.space.push_back(row);
                            out.rate.push_back(
                                T(w * p[k - 1] /
                                  num_traits<T>::from_int(static_cast<long>(mn)) * imm));
                            out.prob.push_back(one);
                        }
                        continue;
                    }
                    // Every read below is of the UNMODIFIED row; inew > li here, so
                    // the source and target lists are distinct.
                    std::vector<T> vp = var;
                    // The LRU family closes the gap in list li; FIFO orders by
                    // insertion and so leaves list li otherwise untouched.
                    const bool ordered = cp.replacestrat != lang::ReplacementStrategy::FIFO;
                    if (ordered)
                        for (std::size_t t = j; t >= 2; --t) vp[cpos(li, t)] = var[cpos(li, t - 1)];
                    // The tail evicted from the target list takes the slot the
                    // promoted item vacated.
                    vp[cpos(li, ordered ? 1 : j)] = var[cpos(inew, mn)];
                    for (std::size_t t = mn; t >= 2; --t) vp[cpos(inew, t)] = var[cpos(inew, t - 1)];
                    vp[cpos(inew, 1)] = num_traits<T>::from_int(static_cast<long>(k));
                    std::vector<T> row = srv_h;
                    row.insert(row.end(), vp.begin(), vp.end());
                    out.space.push_back(row);
                    out.rate.push_back(T(w * p[k - 1] * imm));
                    out.prob.push_back(one);
                }
            } else if (cp.replacestrat == lang::ReplacementStrategy::RR ||
                       cp.replacestrat == lang::ReplacementStrategy::FIFO ||
                       cp.replacestrat == lang::ReplacementStrategy::SFIFO) {
                // A hit in the terminal list does not reorder these: FIFO orders
                // by INSERTION, and random replacement has no order to disturb.
                std::vector<T> row = srv_h;
                row.insert(row.end(), var.begin(), var.end());
                out.space.push_back(row);
                out.rate.push_back(T(p[k - 1] * imm));
                out.prob.push_back(one);
            } else {
                // LRU and its relatives promote the hit item to the head of its
                // list, which is the whole content of "recently used".
                std::vector<T> vp = var;
                for (std::size_t t = j; t >= 2; --t) vp[cpos(li, t)] = var[cpos(li, t - 1)];
                vp[cpos(li, 1)] = var[cpos(li, j)];
                std::vector<T> row = srv_h;
                row.insert(row.end(), vp.begin(), vp.end());
                out.space.push_back(row);
                out.rate.push_back(T(p[k - 1] * imm));
                out.prob.push_back(one);
            }
        }
    }
    return out;
}


/** One half of a GLOBAL synchronization: a mode event at a node. */
template <class T>
struct ModeEvent {
    EventType event = EventType::LOCAL;
    std::size_t node = 0;   ///< 1-based node index (a Transition, or a place)
    std::size_t mode = 0;   ///< 1-based mode index
    std::size_t cls = 1;    ///< 1-based class the arc moves
    T weight = num_traits<T>::from_int(1);  ///< arc multiplicity
};

/**
 * A GLOBAL synchronization: an SPN mode event and the place arcs it drives.
 *
 * Unlike an ordinary Sync, which pairs ONE active with ONE passive, a firing
 * touches every input and output place at once -- that atomicity is what makes
 * a Petri net transition a transition. PRE passives consume, POST produce, and
 * LOCAL passives are read-only (an inhibitor place, whose marking is tested but
 * never moved).
 */
template <class T>
struct GlobalSync {
    ModeEvent<T> active;
    std::vector<ModeEvent<T>> passive;
};

/**
 * Port of `MNetwork.refreshGlobalSync`: the ENABLE and FIRE synchronizations.
 *
 * An inhibiting place enters as a LOCAL passive rather than a PRE, and only
 * when it is not already an enabling or firing place: its marking is read for
 * the inhibition test but no token crosses the arc.
 */
template <class T>
std::vector<GlobalSync<T>> refresh_global_sync(const NetworkStruct<T>& sn) {
    std::vector<GlobalSync<T>> gsync;
    const T one = num_traits<T>::from_int(1);
    for (std::size_t ind = 1; ind <= sn.nodes.size(); ++ind) {
        if (sn.nodes[ind - 1].nodetype != NodeType::Transition) continue;
        const typename std::map<std::size_t, TransitionParam<T>>::const_iterator it =
            sn.transparam.find(ind);
        if (it == sn.transparam.end()) continue;
        const TransitionParam<T>& tp = it->second;
        for (int pass = 0; pass < 2; ++pass) {
            for (std::size_t m = 1; m <= tp.nmodes; ++m) {
                // ONE ENTRY PER (place, class) ARC, which is what makes a
                // multiclass net a different net from the class-summed one: a
                // Class2 token at a place must not satisfy a Class1 pre-arc, so
                // the pair travels into the passive rather than the place alone.
                std::vector<std::pair<std::size_t, std::size_t>> enab, fire, inhib;
                const Matrix<T>& en = tp.enabling[m - 1];
                const Matrix<T>& fi = tp.firing[m - 1];
                const Matrix<T>& ih = tp.inhibiting[m - 1];
                for (std::size_t q = 0; q < en.rows(); ++q)
                    for (std::size_t r = 0; r < en.cols(); ++r)
                        if (num_traits<T>::to_double(en(q, r)) > 0)
                            enab.push_back(std::make_pair(q + 1, r + 1));
                for (std::size_t q = 0; q < fi.rows(); ++q)
                    for (std::size_t r = 0; r < fi.cols(); ++r)
                        if (num_traits<T>::to_double(fi(q, r)) > 0)
                            fire.push_back(std::make_pair(q + 1, r + 1));
                for (std::size_t q = 0; q < ih.rows(); ++q)
                    for (std::size_t r = 0; r < ih.cols(); ++r) {
                        if (std::isinf(num_traits<T>::to_double(ih(q, r)))) continue;
                        // The de-duplication is against the PLACE, not the
                        // (place, class) pair: the passive's job is to bring the
                        // place's marginal into the outcome, and one copy of a
                        // place carries every class of it.
                        bool dup = false;
                        for (std::size_t i = 0; i < enab.size(); ++i)
                            dup = dup || enab[i].first == q + 1;
                        for (std::size_t i = 0; i < fire.size(); ++i)
                            dup = dup || fire[i].first == q + 1;
                        for (std::size_t i = 0; i < inhib.size(); ++i)
                            dup = dup || inhib[i].first == q + 1;
                        if (!dup) inhib.push_back(std::make_pair(q + 1, r + 1));
                    }
                GlobalSync<T> g;
                g.active.event = pass == 0 ? EventType::ENABLE : EventType::FIRE;
                g.active.node = ind;
                g.active.mode = m;
                if (pass == 0) {
                    // An ENABLE only READS the markings, so every passive is
                    // LOCAL: enabling it is a test, not a token movement. One
                    // per PLACE here, since a read of a place reads every class.
                    std::vector<std::size_t> seen;
                    auto once = [&](std::size_t q, std::size_t r) {
                        for (std::size_t i = 0; i < seen.size(); ++i)
                            if (seen[i] == q) return;
                        seen.push_back(q);
                        g.passive.push_back(ModeEvent<T>{EventType::LOCAL, q, m, r, one});
                    };
                    for (std::size_t i = 0; i < enab.size(); ++i) once(enab[i].first, enab[i].second);
                    for (std::size_t i = 0; i < inhib.size(); ++i)
                        once(inhib[i].first, inhib[i].second);
                } else {
                    for (std::size_t i = 0; i < enab.size(); ++i)
                        g.passive.push_back(ModeEvent<T>{EventType::PRE, enab[i].first, m,
                                                         enab[i].second,
                                                         en(enab[i].first - 1, enab[i].second - 1)});
                    for (std::size_t i = 0; i < fire.size(); ++i)
                        g.passive.push_back(ModeEvent<T>{EventType::POST, fire[i].first, m,
                                                         fire[i].second,
                                                         fi(fire[i].first - 1, fire[i].second - 1)});
                    for (std::size_t i = 0; i < inhib.size(); ++i)
                        g.passive.push_back(ModeEvent<T>{EventType::LOCAL, inhib[i].first, m,
                                                         inhib[i].second, one});
                }
                gsync.push_back(g);
            }
        }
    }
    return gsync;
}

/** What one global event produces: a whole network state per outcome. */
template <class T>
struct GlobalOutcome {
    std::vector<NetState<T>> space;
    std::vector<T> rate, prob;
    /**
     * True where the outcome is a firing COMPLETION, i.e. one that applied the
     * PRE/POST updates. Callers must NOT re-derive this from the markings: a
     * transition whose firing returns exactly what its enabling consumed
     * leaves every marking invariant yet still completed.
     */
    std::vector<bool> completion;
    bool empty() const { return space.empty(); }
};

/**
 * Port of `State.afterGlobalEvent`: an SPN mode ENABLEs or FIREs.
 *
 * This is the one handler that rewrites SEVERAL nodes at once, because a
 * firing is atomic across all its arcs. The Transition's own row records how
 * many servers of each mode are idle, running (and in which firing phase), and
 * have just fired; the places are rewritten through the PRE and POST passives.
 */
template <class T>
GlobalOutcome<T> after_global_event(const NetworkStruct<T>& sn, const NetState<T>& glspace,
                                    const GlobalSync<T>& gl) {
    const std::size_t R = sn.nclasses;
    const std::size_t ind = gl.active.node;
    const std::size_t mode = gl.active.mode;
    const T one = num_traits<T>::from_int(1), zero = num_traits<T>::from_int(0);
    const T imm = num_traits<T>::from_double(GlobalConstants::Immediate);
    GlobalOutcome<T> out;
    const std::size_t isf = sn.stateful_index(ind);
    if (isf == 0) throw InputError("after_global_event: the transition is not stateful");
    const typename std::map<std::size_t, TransitionParam<T>>::const_iterator it =
        sn.transparam.find(ind);
    if (it == sn.transparam.end()) throw InputError("after_global_event: node has no TransitionParam");
    const TransitionParam<T>& tp = it->second;

    std::vector<std::size_t> fK(tp.nmodes, 1), fKs(tp.nmodes, 0);
    std::size_t tot = 0;
    for (std::size_t m = 0; m < tp.nmodes; ++m) {
        fK[m] = m < tp.firingphases.size() && tp.firingphases[m] > 0 ? tp.firingphases[m] : 1;
        fKs[m] = tot;
        tot += fK[m];
    }
    const std::vector<T>& row = glspace.local[isf - 1];
    std::vector<T> buf(row.begin(), row.begin() + tp.nmodes);
    std::vector<T> srv(row.begin() + tp.nmodes, row.begin() + tp.nmodes + tot);
    std::vector<T> fired(row.begin() + tp.nmodes + tot,
                         row.begin() + 2 * tp.nmodes + tot);
    const std::vector<T> var(row.begin() + 2 * tp.nmodes + tot, row.end());

    // The marking of every place this mode reads, node-indexed.
    std::vector<std::vector<T>> ep(sn.nodes.size() + 1, std::vector<T>(R, zero));
    for (std::size_t j = 0; j < gl.passive.size(); ++j) {
        const std::size_t pn = gl.passive[j].node;
        const std::size_t pisf = sn.stateful_index(pn);
        if (pisf == 0) continue;
        const std::pair<T, std::vector<T>> mg = to_marginal_aggr(sn, pn, glspace.local[pisf - 1]);
        ep[pn] = mg.second;
    }

    // The enabling DEGREE: how many concurrent firings the marking supports.
    // An inhibitor arc disables the mode outright once its threshold is met.
    //
    // EVERY TEST IS PER (place, class), the elementwise comparison
    // `afterGlobalEvent.m:85` makes against `enabling_m`. Summing the marking
    // over classes first, as this port did until 2026-08-12, let a Class2 token
    // satisfy a Class1 pre-arc: on a net where Mode1 needs two Class1 tokens at
    // P1 and Mode2 one Class2 token there, the summed test fires Mode1 off a
    // marking that holds no Class1 token at all.
    const Matrix<T>& en_m = tp.enabling[mode - 1];
    const Matrix<T>& ih_m = tp.inhibiting[mode - 1];
    bool inhibited = false;
    for (std::size_t q = 0; q < ih_m.rows(); ++q)
        for (std::size_t r = 0; r < ih_m.cols() && r < R; ++r) {
            const double thr = num_traits<T>::to_double(ih_m(q, r));
            if (std::isinf(thr)) continue;
            if (num_traits<T>::to_double(ep[q + 1][r]) >= thr) inhibited = true;
        }
    bool under = false;
    for (std::size_t q = 0; q < en_m.rows(); ++q)
        for (std::size_t r = 0; r < en_m.cols() && r < R; ++r) {
            const double need = num_traits<T>::to_double(en_m(q, r));
            if (need <= 0) continue;
            if (num_traits<T>::to_double(ep[q + 1][r]) < need) under = true;
        }
    long mark_degree = 0;
    if (!inhibited && !under) {
        long d = 1;
        for (;;) {
            bool ok = true;
            for (std::size_t q = 0; q < en_m.rows() && ok; ++q)
                for (std::size_t r = 0; r < en_m.cols() && r < R && ok; ++r) {
                    const double need = num_traits<T>::to_double(en_m(q, r)) * d;
                    if (need <= 0) continue;
                    if (num_traits<T>::to_double(ep[q + 1][r]) < need) ok = false;
                }
            if (!ok) break;
            ++d;
        }
        mark_degree = d - 1;
    }
    const double svm = mode - 1 < tp.nmodeservers.size() ? tp.nmodeservers[mode - 1] : 1.0;
    const long nsrv = std::isfinite(svm) ? static_cast<long>(svm)
                                         : static_cast<long>(GlobalConstants::MaxInt);

    if (gl.active.event == EventType::ENABLE) {
        long running = 0;
        for (std::size_t k = 0; k < fK[mode - 1]; ++k)
            running += static_cast<long>(num_traits<T>::to_double(srv[fKs[mode - 1] + k]));
        if (inhibited || under) {
            // Disabled: every server of this mode returns to the idle pool.
            std::vector<T> b2 = buf, s2 = srv;
            b2[mode - 1] = num_traits<T>::from_int(nsrv);
            for (std::size_t k = 0; k < fK[mode - 1]; ++k) s2[fKs[mode - 1] + k] = zero;
            std::vector<T> nr = b2;
            nr.insert(nr.end(), s2.begin(), s2.end());
            nr.insert(nr.end(), fired.begin(), fired.end());
            nr.insert(nr.end(), var.begin(), var.end());
            if (nr == row) return out;  // already disabled: not a transition
            NetState<T> ns = glspace;
            ns.local[isf - 1] = nr;
            out.space.push_back(ns);
            out.rate.push_back(imm);
            out.prob.push_back(one);
            out.completion.push_back(false);
            return out;
        }
        const long want = std::min(mark_degree, nsrv);
        if (running == want) return out;  // nothing to do
        if (running < want) {
            // Start servers, distributing them over the firing phases by the
            // entry law; the multinomial weight is the probability of that
            // split.
            const long nadd = want - running;
            std::vector<T> pe(fK[mode - 1], zero);
            if (mode - 1 < tp.firingproc.size() && tp.firingproc[mode - 1].D0.rows() ==
                                                       static_cast<std::size_t>(fK[mode - 1])) {
                mam::Map<T> mp;
                mp.D0 = tp.firingproc[mode - 1].D0;
                mp.D1 = tp.firingproc[mode - 1].D1;
                const std::vector<T> pv = mam::map_pie(mp);
                for (std::size_t k = 0; k < fK[mode - 1]; ++k) pe[k] = pv[k];
            } else {
                pe[0] = one;
            }
            // Enumerate the splits of nadd over the phases.
            std::vector<std::vector<long>> combs;
            std::vector<long> cur(fK[mode - 1], 0);
            std::function<void(std::size_t, long)> rec = [&](std::size_t k, long left) {
                if (k + 1 == fK[mode - 1]) {
                    cur[k] = left;
                    combs.push_back(cur);
                    return;
                }
                for (long v = left; v >= 0; --v) {
                    cur[k] = v;
                    rec(k + 1, left - v);
                }
            };
            rec(0, nadd);
            for (std::size_t i = 0; i < combs.size(); ++i) {
                std::vector<T> b2 = buf, s2 = srv;
                b2[mode - 1] -= num_traits<T>::from_int(nadd);
                double logp = std::lgamma(static_cast<double>(nadd) + 1.0);
                bool zeroprob = false;
                for (std::size_t k = 0; k < fK[mode - 1]; ++k) {
                    s2[fKs[mode - 1] + k] += num_traits<T>::from_int(combs[i][k]);
                    const double pk = num_traits<T>::to_double(pe[k]);
                    if (pk > 0)
                        logp += combs[i][k] * std::log(pk) -
                                std::lgamma(static_cast<double>(combs[i][k]) + 1.0);
                    else if (combs[i][k] > 0)
                        zeroprob = true;
                }
                std::vector<T> nr = b2;
                nr.insert(nr.end(), s2.begin(), s2.end());
                nr.insert(nr.end(), fired.begin(), fired.end());
                nr.insert(nr.end(), var.begin(), var.end());
                NetState<T> ns = glspace;
                ns.local[isf - 1] = nr;
                out.space.push_back(ns);
                out.rate.push_back(imm);
                out.prob.push_back(zeroprob ? zero : num_traits<T>::from_double(std::exp(logp)));
                out.completion.push_back(false);
            }
            return out;
        }
        // Stop the surplus servers, chosen uniformly across the phases: the
        // weight is the multivariate hypergeometric probability of that choice.
        const long ndiff = running - want;
        std::vector<long> sv(fK[mode - 1], 0);
        for (std::size_t k = 0; k < fK[mode - 1]; ++k)
            sv[k] = static_cast<long>(num_traits<T>::to_double(srv[fKs[mode - 1] + k]));
        std::vector<std::vector<long>> combs;
        std::vector<long> cur(fK[mode - 1], 0);
        std::function<void(std::size_t, long)> rec = [&](std::size_t k, long left) {
            if (k + 1 == fK[mode - 1]) {
                if (left > sv[k]) return;
                cur[k] = left;
                combs.push_back(cur);
                return;
            }
            for (long v = std::min(left, sv[k]); v >= 0; --v) {
                cur[k] = v;
                rec(k + 1, left - v);
            }
        };
        rec(0, ndiff);
        std::vector<double> w(combs.size(), 0.0);
        double wmax = -1e300;
        for (std::size_t i = 0; i < combs.size(); ++i) {
            double lw = 0;
            for (std::size_t k = 0; k < fK[mode - 1]; ++k)
                lw += std::lgamma(static_cast<double>(sv[k]) + 1.0) -
                      std::lgamma(static_cast<double>(combs[i][k]) + 1.0) -
                      std::lgamma(static_cast<double>(sv[k] - combs[i][k]) + 1.0);
            w[i] = lw;
            wmax = std::max(wmax, lw);
        }
        double wsum = 0;
        for (std::size_t i = 0; i < w.size(); ++i) {
            w[i] = std::exp(w[i] - wmax);
            wsum += w[i];
        }
        for (std::size_t i = 0; i < combs.size(); ++i) {
            std::vector<T> b2 = buf, s2 = srv;
            for (std::size_t k = 0; k < fK[mode - 1]; ++k)
                s2[fKs[mode - 1] + k] = num_traits<T>::from_int(sv[k] - combs[i][k]);
            b2[mode - 1] += num_traits<T>::from_int(ndiff);
            std::vector<T> nr = b2;
            nr.insert(nr.end(), s2.begin(), s2.end());
            nr.insert(nr.end(), fired.begin(), fired.end());
            nr.insert(nr.end(), var.begin(), var.end());
            NetState<T> ns = glspace;
            ns.local[isf - 1] = nr;
            out.space.push_back(ns);
            out.rate.push_back(imm);
            out.prob.push_back(num_traits<T>::from_double(wsum > 0 ? w[i] / wsum : 0.0));
            out.completion.push_back(false);
        }
        return out;
    }

    if (gl.active.event != EventType::FIRE) return out;

    const bool immediate_mode = mode - 1 < tp.timing.size() &&
                                tp.timing[mode - 1] == lang::TimingStrategy::IMMEDIATE;
    const T fw = immediate_mode && mode - 1 < tp.fireweight.size() ? tp.fireweight[mode - 1] : one;
    const long en_degree = inhibited ? 0 : std::min(mark_degree, nsrv);
    const long imm_servers = immediate_mode ? std::min(mark_degree, nsrv) : 0;

    for (std::size_t k = 0; k < fK[mode - 1]; ++k) {
        const double in_k = num_traits<T>::to_double(srv[fKs[mode - 1] + k]);
        const bool fires = immediate_mode ? (k == 0 && imm_servers >= 1)
                                          : (in_k > 0 && en_degree >= 1);
        if (!fires) continue;
        T rate = zero;
        if (immediate_mode) {
            rate = T(imm * fw * num_traits<T>::from_int(imm_servers));
        } else {
            T d1sum = zero;
            if (mode - 1 < tp.firingproc.size())
                for (std::size_t j = 0; j < tp.firingproc[mode - 1].D1.cols(); ++j)
                    d1sum += tp.firingproc[mode - 1].D1(k, j);
            rate = T(d1sum * num_traits<T>::from_double(in_k));
            // A marking-dependent firing rate g_mode(marking) is exact here,
            // because the CTMC evaluates it per enumerated state.
            if (mode - 1 < tp.firingdep.size() && tp.firingdep[mode - 1]) {
                // the (node, class) marking flattened node-major, MATLAB's ep_space (nnodes x R)
                std::vector<T> mk;
                for (std::size_t q = 1; q <= sn.nodes.size(); ++q)
                    for (std::size_t r = 0; r < R; ++r) mk.push_back(ep[q][r]);
                rate = T(rate * tp.firingdep[mode - 1](mk));
            }
        }
        if (num_traits<T>::to_double(rate) <= 0) continue;

        std::vector<T> b2 = buf, s2 = srv;
        if (in_k > 0) {
            s2[fKs[mode - 1] + k] -= one;  // the firing server leaves execution
            b2[mode - 1] += one;           // and returns to the idle pool
        }
        NetState<T> ns = glspace;
        std::vector<T> nr = b2;
        nr.insert(nr.end(), s2.begin(), s2.end());
        nr.insert(nr.end(), fired.begin(), fired.end());
        nr.insert(nr.end(), var.begin(), var.end());
        ns.local[isf - 1] = nr;

        // The arcs fire ATOMICALLY with the mode: PRE consumes from every
        // input place and POST produces into every output place, in one
        // transition. Splitting them would let the net occupy a state in which
        // the tokens have left one place and not arrived at the other.
        for (std::size_t j = 0; j < gl.passive.size(); ++j) {
            const ModeEvent<T>& pe2 = gl.passive[j];
            if (pe2.event != EventType::PRE && pe2.event != EventType::POST) continue;
            const std::size_t pisf = sn.stateful_index(pe2.node);
            if (pisf == 0) continue;
            std::vector<T>& prow = ns.local[pisf - 1];
            const double wgt = num_traits<T>::to_double(pe2.weight);
            const std::size_t pist = sn.nodes[pe2.node - 1].station;
            const SchedStrategy psched =
                pist != 0 ? sn.stations[pist - 1].sched : SchedStrategy::INF;
            const std::size_t c = pe2.cls;
            if (pe2.event == EventType::PRE) {
                if (state_detail::buffer_is_class_tag(psched)) {
                    // An ordered buffer: consume from the head end, matching
                    // the discipline rather than a count.
                    long left = static_cast<long>(wgt);
                    const T tag = num_traits<T>::from_int(static_cast<long>(c));
                    if (psched == SchedStrategy::LCFS) {
                        for (std::size_t b = 0; b < prow.size() && left > 0; ++b)
                            if (prow[b] == tag) { prow[b] = zero; --left; }
                    } else {
                        for (std::size_t b = prow.size(); b-- > 0 && left > 0;)
                            if (prow[b] == tag) { prow[b] = zero; --left; }
                    }
                } else if (prow.size() > R) {
                    // A Place with a [count | server] split: drain the server
                    // slot into the count, as the reference does.
                    const double totc = num_traits<T>::to_double(prow[c - 1]) +
                                        num_traits<T>::to_double(prow[R + c - 1]);
                    prow[c - 1] = num_traits<T>::from_double(totc - wgt);
                    prow[R + c - 1] = zero;
                } else if (c - 1 < prow.size()) {
                    prow[c - 1] -= num_traits<T>::from_double(wgt);
                }
            } else {
                if (state_detail::buffer_is_class_tag(psched)) {
                    for (long q = 0; q < static_cast<long>(wgt); ++q)
                        prow.insert(prow.begin(), num_traits<T>::from_int(static_cast<long>(c)));
                } else if (c - 1 < prow.size()) {
                    prow[c - 1] += num_traits<T>::from_double(wgt);
                }
            }
        }
        out.space.push_back(ns);
        out.rate.push_back(rate);
        out.prob.push_back(one);
        out.completion.push_back(true);
    }
    return out;
}

/** One half of a synchronization: an event at a node, in a class. */
template <class T>
struct SyncEvent {
    EventType event = EventType::LOCAL;
    std::size_t node = 0;   ///< 1-based node index, or `local` for the dummy
    std::size_t cls = 0;    ///< 1-based class index
    T prob = num_traits<T>::from_int(1);  ///< routing probability, passive half
    /**
     * The routing probability is a FUNCTION of the network state, so `prob`
     * holds only the state-independent placeholder and the generator must read
     * `rt_state(sn, state)(rt_row, rt_col)` instead.
     *
     * The reference decides this per ACTIVE NODE (`sn.isstatedep(node_a,3)`) and
     * then calls whatever `prob` holds, which throws where a node routes one
     * class state-dependently and another by probability. Deciding it per
     * SYNCHRONIZATION agrees wherever the reference runs at all, and does not
     * throw where it would.
     */
    bool statedep = false;
    std::size_t rt_row = 0;  ///< (isf-1)*nclasses + (r-1) of the active half
    std::size_t rt_col = 0;  ///< (jsf-1)*nclasses + (s-1) of this passive half
};

/**
 * One synchronization: an ACTIVE event and the PASSIVE event it drives.
 *
 * Every transition of the CTMC is one of these. The active half sets the rate;
 * the passive half is where the job lands, weighted by the routing probability.
 * A LOCAL passive half means the active event moves no job out of its node --
 * a phase change, a reneging job leaving the system, a server failing.
 */
template <class T>
struct Sync {
    SyncEvent<T> active, passive;
};

/**
 * True when a synchronization is an IMMEDIATE-FEEDBACK SELF-LOOP: a departure
 * whose passive half is an arrival back at the same station, in a class the
 * station holds its server for (`sn.immfeed`, set by
 * `Queue.setImmediateFeedback` or `JobClass.setImmediateFeedback`).
 *
 * The departure half of such a synchronization must run with `no_promote`, so
 * the vacated server is not given to a waiting job and the fed-back arrival
 * seizes it instead. Every walk of the synchronization list must consult this,
 * or it answers a model in which the self-looping job re-queues behind the
 * waiting jobs -- the reference's `immfeed_selfloop`.
 *
 * The class read is the PASSIVE one: after a class switch the job comes back as
 * the class it was switched INTO, and `refresh_sync` folds the switch into
 * `sn.rt`, so a class-switching self-loop is still ONE synchronization whose
 * passive node is its active node.
 */
template <class T>
bool immfeed_self_loop(const NetworkStruct<T>& sn, const Sync<T>& sy) {
    if (sy.active.event != EventType::DEP || sy.passive.node != sy.active.node) return false;
    if (sy.active.node == 0 || sy.active.node > sn.nodes.size()) return false;
    const std::size_t ist = sn.nodes[sy.active.node - 1].station;
    if (ist == 0) return false;
    const std::size_t cls_p = sy.passive.cls;
    if (ist > sn.immfeed.size() || cls_p == 0 || cls_p > sn.immfeed[ist - 1].size()) return false;
    return sn.immfeed[ist - 1][cls_p - 1];
}

/**
 * Port of `MNetwork.refreshSync`: the synchronization list.
 *
 * The ORDER matters as much as the content: the generator adds rates in this
 * order, and while addition is commutative in exact arithmetic it is not in
 * floating point, so a reordered list perturbs the last digits of every
 * reported metric.
 *
 * @param impatience_classes (station x class) true where reneging is declared
 * @param breakdown_nodes    1-based node indices with a server breakdown
 * @param sn the refreshed network struct
 */
template <class T>
std::vector<Sync<T>> refresh_sync(
    const NetworkStruct<T>& sn,
    const std::vector<std::vector<bool>>& impatience_classes = std::vector<std::vector<bool>>(),
    const std::vector<std::size_t>& breakdown_nodes = std::vector<std::size_t>()) {
    const std::size_t R = sn.nclasses;
    const std::size_t local = sn.nodes.size() + 1;  // the dummy passive node
    const T one = num_traits<T>::from_int(1);
    std::vector<Sync<T>> sync;
    // The departures read the routing with the pass-through Routers folded out
    // (`rt_dynamics`), so a job crosses such a Router inside the departure that
    // sends it there: the Router emits no synchronization and its block stays
    // zero, exactly as when it was not stateful.
    const Matrix<T> rtd = sn.rt_dynamics();

    for (std::size_t ind = 1; ind <= sn.nodes.size(); ++ind) {
        const NodeDef& nd = sn.nodes[ind - 1];
        const std::size_t ist = nd.station;
        for (std::size_t r = 1; r <= R; ++r) {
            // A phase-change action exists only for a multi-phase service:
            // with one phase there is no internal transition to make. A
            // ROUND-ROBIN station is the exception: its quantum clock moves
            // (and expires) whatever the service phase count, as in
            // `refreshSync.m`.
            // At a MATCHING (FCFM) station nothing is served; the phase that
            // moves is the patience phase of a waiting job, so the action
            // exists when the patience law has more than one phase.
            const bool fcfm_phase = ist != 0 && sn.stations[ist - 1].sched == SchedStrategy::FCFM &&
                                    matching::has_patience(sn, ist, r - 1) &&
                                    matching::patience_map(sn, ist, r - 1).order() > 1;
            if (ist != 0 && sn.stations[ist - 1].sched == SchedStrategy::FCFM ? fcfm_phase
                : (ist != 0 && (sn.phases_of(ist, r) > 1 ||
                             (sn.stations[ist - 1].sched == SchedStrategy::RR && sn.phases_of(ist, r) > 0)))) {
                Sync<T> s;
                s.active = SyncEvent<T>{EventType::PHASE, ind, r, one};
                s.passive = SyncEvent<T>{EventType::LOCAL, local, r, one};
                sync.push_back(s);
            }
            // The struct's own reneging declaration emits the action too, so a caller that
            // passes no `impatience_classes` no longer drops every RENEGE transition.
            if (ist != 0 && ((impatience_classes.size() >= ist &&
                              impatience_classes[ist - 1].size() >= r &&
                              impatience_classes[ist - 1][r - 1]) ||
                             station_renege_mu(sn, ist, r) > num_traits<T>::from_int(0))) {
                Sync<T> s;
                s.active = SyncEvent<T>{EventType::RENEGE, ind, r, one};
                s.passive = SyncEvent<T>{EventType::LOCAL, local, r, one};
                sync.push_back(s);
            }
            if (ist != 0) {
                const typename std::map<std::size_t, RetrialParam<T>>::const_iterator rit =
                    sn.retrialparam.find(ist);
                if (rit != sn.retrialparam.end() && rit->second.retrial_proc.size() >= r &&
                    !rit->second.retrial_proc[r - 1].disabled) {
                    Sync<T> s;
                    s.active = SyncEvent<T>{EventType::RETRY, ind, r, one};
                    s.passive = SyncEvent<T>{EventType::LOCAL, local, r, one};
                    sync.push_back(s);
                }
            }
            // Failure and repair are properties of the SERVER, not of a class,
            // so exactly one pair is emitted per station rather than one per
            // class -- hence the r == 1 guard.
            if (ist != 0 && r == 1) {
                bool has_bd = sn.has_breakdown_node(ind);
                for (std::size_t b = 0; b < breakdown_nodes.size() && !has_bd; ++b)
                    if (breakdown_nodes[b] == ind) { has_bd = true; break; }
                if (has_bd) {
                    Sync<T> f, rp;
                    f.active = SyncEvent<T>{EventType::FAILURE, ind, r, one};
                    f.passive = SyncEvent<T>{EventType::LOCAL, local, r, one};
                    sync.push_back(f);
                    rp.active = SyncEvent<T>{EventType::REPAIR, ind, r, one};
                    rp.passive = SyncEvent<T>{EventType::LOCAL, local, r, one};
                    sync.push_back(rp);
                }
            }
            // Setup and delay-off clocks (ctmc_blocks.h): one local action per
            // class whose setup or delay-off law the station's block holds, only
            // where SolverCTMC appended the block (python refresh_sync).
            if (ist != 0 && ctmc_tail_width(sn, ind) > 0 && sn.setupparam.count(ist)) {
                const SetupInfo<T> si = setup_info(sn, ind);
                if (si.valid && si.setup.count(r)) {
                    Sync<T> s2;
                    s2.active = SyncEvent<T>{EventType::SETUP, ind, r, one};
                    s2.passive = SyncEvent<T>{EventType::LOCAL, local, r, one};
                    sync.push_back(s2);
                }
                if (si.valid && si.delay.count(r)) {
                    Sync<T> s2;
                    s2.active = SyncEvent<T>{EventType::DELAYOFF, ind, r, one};
                    s2.passive = SyncEvent<T>{EventType::LOCAL, local, r, one};
                    sync.push_back(s2);
                }
            }
            // A polling station needs a SWITCH action per buffer whose
            // entering switchover is a real (non-immediate) walk.
            if (ist != 0 && sn.stations[ist - 1].sched == SchedStrategy::POLLING) {
                const PollingInfo<T> pinfo = polling_info(sn, ind);
                polling_require_ph(pinfo);
                if (pinfo.valid && pinfo.swclass[r - 1]) {
                    Sync<T> s2;
                    s2.active = SyncEvent<T>{EventType::SWITCH, ind, r, one};
                    s2.passive = SyncEvent<T>{EventType::LOCAL, local, r, one};
                    sync.push_back(s2);
                }
            }
            if (!nd.stateful || nd.passthrough) continue;
            // A stateful Fork emits no departure sync: the atomic multi-branch
            // emission is a fork firing synchronization instead.
            if (nd.nodetype == NodeType::Fork) continue;

            // A CACHE READ IS ITS OWN ACTION, not a routing decision. The read
            // consults the contents, rewrites them and switches the job into the
            // hit or the miss class, so it moves no job between nodes and its
            // passive half is the dummy.
            //
            // THE READ CLASS THEREFORE EMITS NO DEPARTURE HERE. `refresh_routing`
            // resolves its unresolved cache split to a uniform half-half so the
            // VISIT equations have a number; the reference leaves the same two
            // entries NaN, and `ceil(NaN) > 0` is false, so no departure sync is
            // built from them. Reproducing the half-half as a synchronization
            // would make the sample path decide hit against miss by a coin
            // instead of by reading the cache, which is what it did.
            bool cache_read_class = false;
            if (nd.nodetype == NodeType::Cache) {
                const typename std::map<std::size_t, CacheParam<T>>::const_iterator ci =
                    sn.nodeparam.find(ind);
                if (ci != sn.nodeparam.end()) {
                    if (r - 1 < ci->second.pread.size() && !ci->second.pread[r - 1].empty()) {
                        Sync<T> s;
                        s.active = SyncEvent<T>{EventType::READ, ind, r, one};
                        s.passive = SyncEvent<T>{EventType::READ, local, r, one};
                        sync.push_back(s);
                    }
                    cache_read_class =
                        r - 1 < ci->second.hitclass.size() && ci->second.hitclass[r - 1] != 0;
                }
            }
            // A stateful Transition emits one server phase-change action per
            // MODE, not per class (the JAR gates the same way on the first
            // class); its cls slot carries the mode, as `after_event_transition`
            // reads it.
            if (nd.nodetype == NodeType::Transition && r == 1) {
                const typename std::map<std::size_t, TransitionParam<T>>::const_iterator ti =
                    sn.transparam.find(ind);
                if (ti != sn.transparam.end()) {
                    for (std::size_t m = 1; m <= ti->second.nmodes; ++m) {
                        Sync<T> s;
                        s.active = SyncEvent<T>{EventType::PHASE, ind, m, one};
                        s.passive = SyncEvent<T>{EventType::LOCAL, local, m, one};
                        sync.push_back(s);
                    }
                }
            }
            if (cache_read_class) continue;

            const std::size_t isf = sn.stateful_index(ind);
            for (std::size_t jnd = 1; jnd <= sn.nodes.size(); ++jnd) {
                if (!sn.nodes[jnd - 1].stateful || sn.nodes[jnd - 1].passthrough) continue;
                const std::size_t jsf = sn.stateful_index(jnd);
                for (std::size_t s = 1; s <= R; ++s) {
                    const T p = rtd((isf - 1) * R + (r - 1), (jsf - 1) * R + (s - 1));
                    if (num_traits<T>::to_double(p) <= 0) continue;
                    Sync<T> ns;
                    ns.active = SyncEvent<T>{EventType::DEP, ind, r, one};
                    ns.passive = SyncEvent<T>{EventType::ARV, jnd, s, p};
                    // SDR reaches `rt` as the uniform placeholder `refresh_routing`
                    // writes, so the SUPPORT of the mask is right and the values
                    // are not: the pair exists exactly where a link does, and the
                    // generator replaces the probability state by state. This is
                    // the reference's `rtmask = rtfun(emptystate, emptystate)`,
                    // which likewise keeps every connected pair. JSQ and SQ(d)
                    // likewise, keyed on the departing class r: their rows
                    // never switch class, so r and s agree wherever p > 0.
                    const RoutingStrategy rsr =
                        nd.routing.size() >= r ? nd.routing[r - 1] : RoutingStrategy::PROB;
                    if ((nd.routing.size() >= s && nd.routing[s - 1] == RoutingStrategy::SDR) ||
                        rsr == RoutingStrategy::JSQ || rsr == RoutingStrategy::SQ) {
                        ns.passive.statedep = true;
                        ns.passive.rt_row = (isf - 1) * R + (r - 1);
                        ns.passive.rt_col = (jsf - 1) * R + (s - 1);
                    }
                    sync.push_back(ns);
                }
            }
        }
    }
    return sync;
}

/**
 * Port of `State.afterFJEvent`: fire ONE entry of the fork firing list.
 *
 * A fork firing is atomic across several nodes -- it consumes the parent at the
 * fork and places one sibling at each branch head in the same instant -- so
 * unlike every ordinary transition it cannot be decomposed into an active half
 * and a passive half. It therefore takes the whole network state, exactly as an
 * SPN global synchronization does.
 *
 * THE TWO ENABLING CONDITIONS.
 *
 *   1. The fork holds at least one class-r parent.
 *
 *   2. This entry's tag is the LOWEST FREE tag for this (fork, class). A tag is
 *      free when its auxiliary classes have zero occupancy NETWORK-WIDE, which is
 *      why the test scans every stateful node and not just the branches: a
 *      sibling in transit is still outstanding. Without the canonical choice
 *      every firing would produce one successor per free tag, all of them
 *      relabellings of each other, and the chain would carry a factorial number
 *      of duplicate states.
 *
 * The emission is applied SEQUENTIALLY over a growing outcome list rather than
 * branch-by-branch into one state, because that is what handles the three cases
 * a single pass would get wrong: two branches sharing a head node, `weight > 1`
 * repeated emissions on one branch, and a non-exponential sibling service whose
 * phase-entry mixture makes one arrival into several outcomes.
 */
template <class T>
GlobalOutcome<T> after_fj_event(const NetworkStruct<T>& sn, const FjSync<T>& e,
                                const NetState<T>& gl) {
    const std::size_t R = sn.nclasses;
    GlobalOutcome<T> out;
    const std::size_t isf_f = sn.stateful_index(e.fork);
    if (isf_f == 0) return out;
    const std::vector<T>& fs = gl.local[isf_f - 1];
    if (fs.size() < R) return out;
    if (num_traits<T>::to_double(fs[fs.size() - R + e.cls - 1]) < 1) return out;

    // Tag occupancy, network-wide.
    const std::size_t B = e.auxall.size();
    if (B == 0 || e.tag == 0 || e.tag > e.auxall[0].size()) return out;
    const std::size_t Tt = e.auxall[0].size();
    std::vector<double> nglobal(R, 0.0);
    for (std::size_t isf = 1; isf <= sn.stateful_nodes.size(); ++isf) {
        const std::pair<T, std::vector<T>> mg =
            to_marginal_aggr(sn, sn.stateful_nodes[isf - 1], gl.local[isf - 1]);
        for (std::size_t r = 0; r < R; ++r) {
            const double v = num_traits<T>::to_double(mg.second[r]);
            // A Source encodes its reservoir as an infinite marginal; adding it
            // would make every tag look occupied. An auxiliary class is never
            // generated by a Source, so skipping the non-finite entries cannot
            // hide a real sibling.
            if (std::isfinite(v)) nglobal[r] += v;
        }
    }
    std::vector<double> occ(Tt, 0.0);
    for (std::size_t t = 0; t < Tt; ++t)
        for (std::size_t b = 0; b < B; ++b) occ[t] += nglobal[e.auxall[b][t] - 1];
    if (occ[e.tag - 1] > 0) return out;                       // this tag is in use
    for (std::size_t t = 0; t + 1 < e.tag; ++t)
        if (occ[t] == 0) return out;                          // a lower tag is free

    NetState<T> seed = gl;
    seed.local[isf_f - 1][seed.local[isf_f - 1].size() - R + e.cls - 1] -=
        num_traits<T>::from_int(1);

    std::vector<NetState<T>> partials(1, seed);
    std::vector<T> partprob(1, num_traits<T>::from_int(1));
    // The emission list, one entry per sibling. `weightlink` is filled only when
    // the fork sends different counts down different links; the interleave below
    // reproduces `repmat(1:B,1,w)` exactly in the uniform case, so a plain fork
    // walks the order it always did.
    std::vector<std::size_t> emissions;
    if (e.weightlink.empty()) {
        const std::size_t w = e.weight == 0 ? 1 : e.weight;
        for (std::size_t rep = 0; rep < w; ++rep)
            for (std::size_t b = 0; b < B; ++b) emissions.push_back(b);
    } else {
        std::size_t wmax = 0;
        for (std::size_t b = 0; b < e.weightlink.size(); ++b)
            if (e.weightlink[b] > wmax) wmax = e.weightlink[b];
        for (std::size_t rep = 1; rep <= wmax; ++rep)
            for (std::size_t b = 0; b < B; ++b)
                if (b < e.weightlink.size() && e.weightlink[b] >= rep) emissions.push_back(b);
    }
    for (std::size_t ei = 0; ei < emissions.size(); ++ei) {
        const std::size_t b = emissions[ei];
        const std::size_t bh = e.branchheads[b];
        const std::size_t isf_b = sn.stateful_index(bh);
        if (isf_b == 0) return GlobalOutcome<T>();
        const std::size_t a = e.auxclasses[b];
        std::vector<NetState<T>> nextp;
        std::vector<T> nextq;
        for (std::size_t pp = 0; pp < partials.size(); ++pp) {
            const EventOutcome<T> arv =
                after_event(sn, bh, partials[pp].local[isf_b - 1], EventType::ARV, a);
            if (arv.space.empty()) return GlobalOutcome<T>();  // blocked: no firing
            for (std::size_t io = 0; io < arv.space.size(); ++io) {
                NetState<T> ns = partials[pp];
                ns.local[isf_b - 1] = arv.space[io];
                nextp.push_back(ns);
                nextq.push_back(io < arv.prob.size() ? T(partprob[pp] * arv.prob[io])
                                                     : partprob[pp]);
            }
        }
        partials.swap(nextp);
        partprob.swap(nextq);
    }

    out.space = partials;
    for (std::size_t i = 0; i < partials.size(); ++i) {
        out.rate.push_back(num_traits<T>::from_double(lang::GlobalConstants::Immediate));
        out.prob.push_back(T(partprob[i] * e.prob));
        out.completion.push_back(true);
    }
    return out;
}

}  // namespace qn
}  // namespace line

#endif  // LINE_LANG_QN_STATE_EVENTS_H
