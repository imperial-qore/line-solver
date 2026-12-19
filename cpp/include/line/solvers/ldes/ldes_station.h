/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_LDES_LDES_STATION_H
#define LINE_SOLVERS_LDES_LDES_STATION_H

/**
 * @file
 * @ingroup line_solvers
 * The scheduling disciplines of the native LDES engine.
 *
 * TWO FAMILIES, and they are structurally different simulators sharing one
 * station:
 *
 *  - THE BUFFERED disciplines (FCFS, LCFS, SIRO, the priority variants, SJF,
 *    LJF, SEPT, LEPT) hold waiting jobs in an ORDER and hand the head to a
 *    free server. The discipline IS the order, so it lives entirely in
 *    `WaitCmp` below; everything downstream is the same code.
 *  - THE SHARING disciplines (PS, DPS, GPS, their priority variants and LPS)
 *    have no order at all. Every job in service advances at its own share of
 *    the server, so the station has no head and no service-start event: the
 *    residual work of EVERY job must be integrated forward and EVERY departure
 *    rescheduled whenever the population changes. `PsStation` does that.
 *
 * THE SERVICE TIME IS SAMPLED AT ARRIVAL, not at service start. This is the
 * reference's choice (`customer.serviceTime = generateServiceTime(...)` in the
 * arrival handlers) and it is forced: SJF, LJF and the size-based orders
 * compare service times of jobs that have not started, so the sample must
 * exist before the job is ordered. It is invisible under FCFS, where arrival
 * and service order coincide, and visible under LCFS with a MAP service
 * process, whose phase then advances in ARRIVAL order.
 *
 * PRIORITY ORDERS ASCENDING: a lower value is more urgent, 0 highest. That is
 * LINE's convention throughout (`SaveHandlers` inverts it when exporting to
 * JMT, which orders the other way), and every comparator here follows it.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <set>
#include <vector>

#include "line/lang/lang_types.h"

namespace line {
namespace ldes {
namespace engine {

/**
 * A job held by a station.
 *
 * `service`, `remaining` and `elapsed` are the three quantities the size-based
 * orders need and are NOT redundant. `service` is the ORIGINAL requirement
 * PSJF orders by; `remaining` is the residual SRPT and LRPT order by, equal to
 * `service` until the job is first preempted; `elapsed` is the attained
 * service FB and SETF order by. The reference keeps them in a side table
 * (`preemptedJobHistory`, keyed by the arrival instants) because its wait
 * queue holds a plain `Customer`; carrying them on the job is the same
 * information without the lookup, and without the key collision two jobs
 * arriving at the same instant would produce.
 */
struct Job {
    std::size_t cls = 0;
    int priority = 0;
    double t_arr = 0.0;      ///< arrival instant at this station
    /**
     * Time spent parked outside a WAITQ region before entering this station. It is part of the
     * visit's response time (JMT and Solver_ssj keep the original arrival instant) but not of
     * `t_arr`, which orders the buffer by the RELEASE instant, as the Java engine's orderTime does.
     */
    double region_wait = 0.0;
    double t_sys = 0.0;      ///< instant the current passage started
    /**
     * The class the current passage STARTED in (the class the Source emitted),
     * -1 when unset. A system completion is credited to it, not to the class the
     * job leaves in: MATLAB defines a class's XN as its rate through its
     * reference station, which for an open class is the Source, so a chain that
     * switches A -> B credits A. It is copied wherever `t_sys` is.
     */
    int sys_cls = -1;
    double service = 0.0;    ///< the sampled requirement, drawn at arrival
    double remaining = 0.0;  ///< residual work; equals `service` before any preemption
    double elapsed = 0.0;    ///< attained service across all its service intervals
    double rank = 0.0;       ///< SIRO's random key, drawn at arrival
    double deadline = std::numeric_limits<double>::infinity();  ///< EDD/EDF key
    double vft = 0.0;        ///< FSP's virtual finish time, recomputed on demand
    /**
     * Identity of this job while it waits, so a reneging timer can find it.
     *
     * A timer names the job it was armed for, and the job may by then have
     * entered service, been preempted back into the queue, or already left. An
     * identity is the only thing that survives all three; the arrival instant
     * cannot serve as one, because two jobs admitted at the same instant --
     * routine on a closed model placed at t=0 -- would share it.
     */
    std::uint64_t id = 0;
    /**
     * The fork synchronization this job is a sibling of, 0 when it is not one.
     *
     * It rides on the JOB and not on the station because siblings of different
     * parents interleave freely at every station between the Fork and the Join.
     */
    std::uint64_t parent = 0;
    /**
     * How many times this job has already retried from an orbit.
     *
     * It rides on the job because `maxAttempts` bounds the retries of ONE job,
     * not of the station: a per-station counter would cap the orbit's total
     * traffic instead and would let a job retry forever as long as others gave
     * up.
     */
    int attempts = 0;
    /**
     * The SYNCHRONOUS CALL this job belongs to, 0 when it belongs to none.
     *
     * It rides on the job because the call is answered by a REPLY that comes
     * back from somewhere else entirely: this identity is the only link between
     * that reply and the server still held for it, and `id` cannot serve as one,
     * being reassigned at every admission.
     */
    std::uint64_t call = 0;
    /**
     * The generation its currently scheduled completion was pushed under.
     *
     * Only an INFINITE SERVER needs it: a buffered station keeps the generation
     * on the slot (`server_tag`) and a sharing one on its `PsJob`, but a Delay
     * holds neither, so a think time re-timed by a global dependence has no
     * other way to invalidate the departure already in the event list.
     */
    std::uint64_t tag = 0;
    /**
     * `options.init_jobs`: the caller's tag for this job, -1 when untagged. It
     * does not survive a hop, because the next station receives a new `Job`, so
     * `jobDepartures` records the departure from the station it was placed at.
     */
    std::int64_t ext = -1;
    /** An init_jobs residual: `service` is the work still owed, not a fresh draw. */
    bool preset = false;
    /** A Delay job's completion instant, read by the track_jobs export. */
    double due = 0.0;
    /**
     * Round robin: the instant a job whose quantum expired rejoined the waiting
     * room, which is its buffer order key from then on (the TAIL of the queue);
     * negative until then, when the key is `t_arr`. It is NOT `t_arr` itself,
     * which the response time is measured from, as `Solver_ssj` keeps the
     * arrival instant and moves only `orderTime`.
     */
    double order_time = -1.0;
};

/** True for the disciplines that interrupt a job already in service. */
inline bool is_preemptive(lang::SchedStrategy s) {
    switch (s) {
        case lang::SchedStrategy::LCFSPR:
        case lang::SchedStrategy::LCFSPI:
        case lang::SchedStrategy::LCFSPRPRIO:
        case lang::SchedStrategy::LCFSPIPRIO:
        case lang::SchedStrategy::FCFSPR:
        case lang::SchedStrategy::FCFSPI:
        case lang::SchedStrategy::FCFSPRPRIO:
        case lang::SchedStrategy::FCFSPIPRIO:
        case lang::SchedStrategy::SRPT:
        case lang::SchedStrategy::SRPTPRIO:
        case lang::SchedStrategy::PSJF:
        case lang::SchedStrategy::FB:
        case lang::SchedStrategy::LRPT:
        case lang::SchedStrategy::SETF:
        case lang::SchedStrategy::FSP:
        // EDF is the PREEMPTIVE deadline order (EDD is its non-preemptive twin): an arrival with an earlier absolute
        // deadline displaces the in-service job with the latest one, preemptive resume, as `Solver_ssj` does.
        case lang::SchedStrategy::EDF:
            return true;
        default:
            return false;
    }
}

/**
 * PREEMPTIVE RESUME, as against preemptive restart.
 *
 * A resumed job continues from its residual work; a restarted one draws a
 * FRESH requirement and discards what it had done. That distinction is the
 * whole of the PR/PI split and it is not cosmetic: under exponential service
 * the two agree in distribution (memorylessness) and under any other law they
 * do not, so a model that uses PI to represent lost work is silently served
 * as PR on a Coxian. Every size-based policy is RESUME -- restarting a job
 * would make its own scheduling key meaningless.
 */
inline bool is_preemptive_resume(lang::SchedStrategy s) {
    switch (s) {
        case lang::SchedStrategy::LCFSPI:
        case lang::SchedStrategy::LCFSPIPRIO:
        case lang::SchedStrategy::FCFSPI:
        case lang::SchedStrategy::FCFSPIPRIO:
            return false;
        default:
            return is_preemptive(s);
    }
}

/** True for the orders whose key is the job's size, residual or attained work. */
inline bool is_size_based(lang::SchedStrategy s) {
    switch (s) {
        case lang::SchedStrategy::SRPT:
        case lang::SchedStrategy::SRPTPRIO:
        case lang::SchedStrategy::PSJF:
        case lang::SchedStrategy::FB:
        case lang::SchedStrategy::LRPT:
        case lang::SchedStrategy::SETF:
        case lang::SchedStrategy::FSP:
            return true;
        default:
            return false;
    }
}

/** True for the disciplines that share the server instead of ordering a queue. */
inline bool is_ps_family(lang::SchedStrategy s) {
    switch (s) {
        case lang::SchedStrategy::PS:
        case lang::SchedStrategy::DPS:
        case lang::SchedStrategy::GPS:
        case lang::SchedStrategy::PSPRIO:
        case lang::SchedStrategy::DPSPRIO:
        case lang::SchedStrategy::GPSPRIO:
        case lang::SchedStrategy::LPS:
            return true;
        default:
            return false;
    }
}

/**
 * The waiting-room order of a buffered discipline.
 *
 * Used as a `std::priority_queue` comparator, which pops the GREATEST element,
 * so every rule below is inverted relative to the reference's `Comparator`
 * (which orders ascending and polls the least). Getting that backwards turns
 * FCFS into LCFS silently -- both run, both conserve jobs, and only the
 * response-time variance tells them apart.
 */
struct WaitCmp {
    lang::SchedStrategy sched = lang::SchedStrategy::FCFS;
    const std::vector<double>* class_mean = 0;  ///< mean service per class, for SEPT/LEPT

    bool operator()(const Job& a, const Job& b) const {
        switch (sched) {
            case lang::SchedStrategy::LCFS:
            case lang::SchedStrategy::LCFSPR:
            case lang::SchedStrategy::LCFSPI:
                return a.t_arr < b.t_arr;  // latest first
            case lang::SchedStrategy::SIRO:
                return a.rank > b.rank;
            case lang::SchedStrategy::HOL:
            case lang::SchedStrategy::FCFSPRPRIO:
            case lang::SchedStrategy::FCFSPIPRIO:
                // Plain FCFSPR/FCFSPI are DELIBERATELY absent: a policy that did
                // not declare itself priority-aware must not read `priority`, so
                // they fall to the default arm and queue in arrival order.
                if (a.priority != b.priority) return a.priority > b.priority;
                return a.t_arr > b.t_arr;
            case lang::SchedStrategy::LCFSPRIO:
            case lang::SchedStrategy::LCFSPRPRIO:
            case lang::SchedStrategy::LCFSPIPRIO:
                if (a.priority != b.priority) return a.priority > b.priority;
                return a.t_arr < b.t_arr;
            case lang::SchedStrategy::SJF:
                if (a.service != b.service) return a.service > b.service;
                return a.t_arr > b.t_arr;
            case lang::SchedStrategy::LJF:
                if (a.service != b.service) return a.service < b.service;
                return a.t_arr > b.t_arr;
            case lang::SchedStrategy::SEPT: {
                const double ma = mean_of(a), mb = mean_of(b);
                if (ma != mb) return ma > mb;  // shortest expected first
                return a.t_arr > b.t_arr;
            }
            case lang::SchedStrategy::LEPT: {
                const double ma = mean_of(a), mb = mean_of(b);
                if (ma != mb) return ma < mb;
                return a.t_arr > b.t_arr;
            }
            case lang::SchedStrategy::EDD:
            case lang::SchedStrategy::EDF:
                if (a.deadline != b.deadline) return a.deadline > b.deadline;
                return a.t_arr > b.t_arr;
            case lang::SchedStrategy::SRPT:
                if (a.remaining != b.remaining) return a.remaining > b.remaining;
                return a.t_arr > b.t_arr;
            case lang::SchedStrategy::SRPTPRIO:
                if (a.priority != b.priority) return a.priority > b.priority;
                if (a.remaining != b.remaining) return a.remaining > b.remaining;
                return a.t_arr > b.t_arr;
            case lang::SchedStrategy::LRPT:
                if (a.remaining != b.remaining) return a.remaining < b.remaining;
                return a.service < b.service;
            case lang::SchedStrategy::PSJF:
                // The ORIGINAL requirement, not the residual: a job that has
                // already been served keeps the rank its full size gave it.
                if (a.service != b.service) return a.service > b.service;
                return a.t_arr > b.t_arr;
            case lang::SchedStrategy::FB:
            case lang::SchedStrategy::SETF:
                // Least attained service first. FB and SETF share this order;
                // they differ in WHEN the running job is interrupted, not in
                // how the waiting ones are ranked.
                if (a.elapsed != b.elapsed) return a.elapsed > b.elapsed;
                return a.t_arr > b.t_arr;
            case lang::SchedStrategy::FSP:
                if (a.vft != b.vft) return a.vft > b.vft;
                return a.t_arr > b.t_arr;
            case lang::SchedStrategy::RR: {
                // FCFS on the instant the job last joined the waiting room: a
                // job preempted by its quantum goes to the tail.
                const double ka = a.order_time >= 0.0 ? a.order_time : a.t_arr;
                const double kb = b.order_time >= 0.0 ? b.order_time : b.t_arr;
                if (ka != kb) return ka > kb;
                return a.t_arr > b.t_arr;
            }
            default:  // FCFS and anything ordered like it
                return a.t_arr > b.t_arr;
        }
    }

private:
    double mean_of(const Job& j) const {
        if (class_mean == 0 || j.cls >= class_mean->size()) return 0.0;
        return (*class_mean)[j.cls];
    }
};

/**
 * THE WAITING ROOM IS A java.util.PriorityQueue, ALGORITHM FOR ALGORITHM.
 *
 * The reference's comparators carry NO tie-break (FCFS compares `orderTime`
 * alone), so jobs with equal keys -- a closed population all admitted at t = 0,
 * simultaneous arrivals under deterministic times -- leave in whatever order
 * the binary heap's sift rules produce. libstdc++'s `pop_heap` moves the hole
 * to a leaf and sifts back up, which settles ties differently, so the native
 * engine served the same jobs in a different order and the job ids of a sample
 * path parted company at the first tied start (closed 2026-11-14). These four
 * functions are `offer`, `poll`, `removeAt` and `heapify` of OpenJDK's
 * PriorityQueue (identical in 8 and 17), with `cmp` the inverted comparator of
 * `WaitCmp`: `compare(x, y) > 0` there is `cmp(x, y)` here, and
 * `compare(x, y) >= 0` is `!cmp(y, x)`.
 */
template <typename T, typename Cmp>
inline std::size_t jpq_sift_down(std::vector<T>& es, std::size_t k, T x, std::size_t n, const Cmp& cmp) {
    const std::size_t half = n >> 1;
    while (k < half) {
        std::size_t child = 2 * k + 1;
        const std::size_t right = child + 1;
        if (right < n && cmp(es[child], es[right])) child = right;
        if (!cmp(x, es[child])) break;
        es[k] = es[child];
        k = child;
    }
    es[k] = x;
    return k;
}

template <typename T, typename Cmp>
inline void jpq_sift_up(std::vector<T>& es, std::size_t k, T x, const Cmp& cmp) {
    while (k > 0) {
        const std::size_t parent = (k - 1) >> 1;
        if (!cmp(es[parent], x)) break;
        es[k] = es[parent];
        k = parent;
    }
    es[k] = x;
}

/** PriorityQueue.offer: append, then sift the new element up. */
template <typename T, typename Cmp>
inline void jpq_offer(std::vector<T>& es, const T& x, const Cmp& cmp) {
    es.push_back(x);
    jpq_sift_up(es, es.size() - 1, x, cmp);
}

/** PriorityQueue.poll: take the root, sift the LAST element down from it. */
template <typename T, typename Cmp>
inline T jpq_poll(std::vector<T>& es, const Cmp& cmp) {
    T result = es.front();
    T x = es.back();
    es.pop_back();
    if (!es.empty()) jpq_sift_down(es, 0, x, es.size(), cmp);
    return result;
}

/** PriorityQueue.removeAt: the last element fills the hole, down then up. */
template <typename T, typename Cmp>
inline void jpq_remove_at(std::vector<T>& es, std::size_t i, const Cmp& cmp) {
    const std::size_t s = es.size() - 1;
    if (s == i) {
        es.pop_back();
        return;
    }
    T moved = es[s];
    es.pop_back();
    if (jpq_sift_down(es, i, moved, s, cmp) == i) jpq_sift_up(es, i, moved, cmp);
}

/** PriorityQueue.heapify, for a buffer whose keys were rewritten in place. */
template <typename T, typename Cmp>
inline void jpq_heapify(std::vector<T>& es, const Cmp& cmp) {
    const std::size_t n = es.size();
    for (std::size_t i = n >> 1; i-- > 0;) jpq_sift_down(es, i, es[i], n, cmp);
}

/** A job being served by a sharing discipline, with the work it still owes. */
struct PsJob {
    std::size_t cls = 0;
    int priority = 0;
    double t_arr = 0.0;
    double region_wait = 0.0;  ///< Job::region_wait, carried across the sharing station
    double t_sys = 0.0;
    int sys_cls = -1;          ///< Job::sys_cls
    double total = 0.0;      ///< the sampled requirement
    double remaining = 0.0;  ///< residual work, in service-time units
    std::uint64_t tag = 0;   ///< identifies the departure event scheduled for it
    /**
     * The fork the job belongs to, carried across the sharing station.
     *
     * A buffered station keeps the whole `Job` in its server slot and hands it
     * back at the completion, so the identity survives; a sharing station holds
     * this reduced record instead and would hand back a DEFAULT-CONSTRUCTED one.
     * A sibling leaving with parent 0 matches no fork at the Join and is
     * discarded there, which drains a closed fork-join model after one pass.
     */
    std::uint64_t parent = 0;
    std::int64_t ext = -1;  ///< Job::ext, carried across the sharing station
    std::uint64_t id = 0;   ///< Job::id, the identity the sample-path export follows
};

/**
 * The per-job shares of a sharing discipline, in units of one server.
 *
 * `c` is the station's effective server count: with n <= c every job runs at
 * rate 1 and the station is an infinite server; above that the capacity is
 * split. Each rule is capped at 1 because ONE job cannot consume more than ONE
 * server however the weights fall -- dropping that cap is what makes a
 * two-class DPS station report a utilization above one.
 *
 * Transcribed from `calculatePSRates` and the five rules under it.
 */
inline std::vector<double> ps_shares(lang::SchedStrategy sched, const std::vector<PsJob>& jobs,
                                     double c, const std::vector<double>& weight,
                                     std::size_t nclasses) {
    const std::size_t n = jobs.size();
    std::vector<double> rates(n, 0.0);
    if (n == 0) return rates;

    const bool prio = (sched == lang::SchedStrategy::PSPRIO ||
                       sched == lang::SchedStrategy::DPSPRIO ||
                       sched == lang::SchedStrategy::GPSPRIO);
    const bool weighted_by_job = (sched == lang::SchedStrategy::DPS ||
                                  sched == lang::SchedStrategy::DPSPRIO);
    const bool weighted_by_class = (sched == lang::SchedStrategy::GPS ||
                                    sched == lang::SchedStrategy::GPSPRIO);

    if (!prio) {
        if (weighted_by_job) {
            double tot = 0.0;
            for (const PsJob& j : jobs) tot += weight[j.cls];
            if (tot > 0.0) {
                for (std::size_t i = 0; i < n; ++i)
                    rates[i] = std::min(1.0, weight[jobs[i].cls] * c / tot);
                return rates;
            }
        } else if (weighted_by_class) {
            std::vector<int> per_class(nclasses, 0);
            for (const PsJob& j : jobs) ++per_class[j.cls];
            double tot = 0.0;
            for (std::size_t k = 0; k < nclasses; ++k)
                if (per_class[k] > 0) tot += weight[k];
            if (tot > 0.0) {
                for (std::size_t i = 0; i < n; ++i) {
                    const std::size_t k = jobs[i].cls;
                    rates[i] = std::min(1.0, (weight[k] / tot / per_class[k]) * c);
                }
                return rates;
            }
        }
        // PS, LPS, and the degenerate all-zero-weight case: equal shares.
        const double share = std::min(1.0, c / static_cast<double>(n));
        for (std::size_t i = 0; i < n; ++i) rates[i] = share;
        return rates;
    }

    // The priority variants give the whole station to the most urgent class
    // present, and only what is left over to the next -- so an uncongested
    // station (n <= c) has nothing to arbitrate and every job runs at 1.
    if (static_cast<double>(n) <= c) {
        for (std::size_t i = 0; i < n; ++i) rates[i] = 1.0;
        return rates;
    }
    std::set<int> prios;
    for (const PsJob& j : jobs) prios.insert(j.priority);
    double remaining = c;
    for (std::set<int>::const_iterator it = prios.begin(); it != prios.end(); ++it) {
        if (remaining <= 0.0) break;
        const int p = *it;
        int count = 0;
        double tot_job_weight = 0.0;
        std::vector<int> per_class(nclasses, 0);
        for (const PsJob& j : jobs)
            if (j.priority == p) {
                ++count;
                tot_job_weight += weight[j.cls];
                ++per_class[j.cls];
            }
        const double allocated = std::min(remaining, static_cast<double>(count));
        double tot_class_weight = 0.0;
        for (std::size_t k = 0; k < nclasses; ++k)
            if (per_class[k] > 0) tot_class_weight += weight[k];

        for (std::size_t i = 0; i < n; ++i) {
            if (jobs[i].priority != p) continue;
            const std::size_t k = jobs[i].cls;
            if (sched == lang::SchedStrategy::DPSPRIO && tot_job_weight > 0.0)
                rates[i] = std::min(1.0, weight[k] * allocated / tot_job_weight);
            else if (sched == lang::SchedStrategy::GPSPRIO && tot_class_weight > 0.0)
                rates[i] = std::min(1.0, (weight[k] / tot_class_weight / per_class[k]) * allocated);
            else
                rates[i] = allocated / count;
        }
        remaining -= allocated;
    }
    return rates;
}

/**
 * FSP's virtual finish time: when `target` would finish if the station ran
 * processor sharing from now on.
 *
 * Sort every residual work at the station, then walk it: while n jobs remain
 * each advances at min(1, c/n), so the wall time to clear the k-th smallest
 * residual is the sum of (w_k - w_{k-1}) / rate over the ranks below it. FSP
 * then serves in that order, which is what makes it dominate PS job by job.
 * Transcribes `computeFSPVirtualFinishTime`.
 */
inline double fsp_virtual_finish(const std::vector<double>& residuals, double target_work,
                                 double c, double now) {
    std::vector<double> works = residuals;
    std::sort(works.begin(), works.end());
    const std::size_t n = works.size();
    double cumulative = 0.0, prev = 0.0;
    for (std::size_t rank = 0; rank < n; ++rank) {
        const double w = works[rank];
        const double rate = std::min(1.0, c / static_cast<double>(n - rank));
        if (rate > 0.0) cumulative += (w - prev) / rate;
        if (w >= target_work) return now + cumulative;
        prev = w;
    }
    return now + cumulative;
}

/**
 * Which job in service `arriving` displaces, or `in_service.size()` for none.
 *
 * ONE RULE PER FAMILY, transcribed from `shouldPreemptForLCFS`,
 * `shouldPreemptForFCFS` and `shouldPreemptForSizeBasedPolicy` together with
 * their `findJobToPreempt*` counterparts. The two halves are fused here because
 * they ask the same question twice in the reference -- once to decide and once
 * to choose -- and answering it once cannot disagree with itself.
 *
 * THE PRIORITY VARIANTS PREEMPT ONLY STRICTLY LOWER PRIORITY, AND ONLY THEY DO.
 * There are FOUR distinct tests here, not one:
 *  - `LCFSPR`/`LCFSPI` preempt UNCONDITIONALLY. Last-come-first-served keeps the
 *    NEWEST job in service, so the newcomer takes the head with no class ordering.
 *  - `LCFSPRPRIO`/`LCFSPIPRIO` preempt a job whose priority value is AT LEAST the
 *    arrival's, a strictly lower one first. `started[j]` is when `in_service[j]`
 *    last took its server, the tie-break among equals.
 *  - `FCFSPRPRIO`/`FCFSPIPRIO` preempt only one STRICTLY GREATER.
 *  - `FCFSPR`/`FCFSPI` preempt NOTHING AT ALL. Preemption under the FCFS families
 *    is a PRIORITY act, so it belongs to the PRIO names alone and only ACROSS
 *    priority groups: the base rule serves in ARRIVAL ORDER, and a plain variant
 *    is absent from the model's priority-aware set (the user is warned that
 *    "Priorities will be ignored"), so every class sits in ONE group and the
 *    arrival can only WAIT. Reading `priority` here anyway -- which this function
 *    did until 2026-09-12, sharing an arm with the PRIO pair -- infers a policy
 *    the model never declared; it is invisible for flat priorities and silently
 *    turns a declared-FCFS station into a preemptive-priority one otherwise.
 * Collapsing those four tests into fewer turns a priority station into a
 * thrashing one, or into a non-preemptive one, depending which way it falls.
 */
inline std::size_t preemption_victim(lang::SchedStrategy sched, const std::vector<Job>& in_service,
                                     const std::vector<double>& started, const Job& arriving,
                                     double c, double now) {
    const std::size_t none = in_service.size();
    if (in_service.empty()) return none;

    switch (sched) {
        case lang::SchedStrategy::LCFSPR:
        case lang::SchedStrategy::LCFSPI: {
            // Displace the OLDEST job in service: the newcomer takes the head
            // of a last-come-first-served station unconditionally.
            std::size_t best = none;
            double oldest = std::numeric_limits<double>::infinity();
            for (std::size_t j = 0; j < in_service.size(); ++j)
                if (in_service[j].t_arr < oldest) {
                    oldest = in_service[j].t_arr;
                    best = j;
                }
            return best;
        }
        case lang::SchedStrategy::LCFSPRPRIO:
        case lang::SchedStrategy::LCFSPIPRIO: {
            // Two tiers, as findJobToPreempt: the least urgent STRICTLY lower job (earliest arrival
            // among ties), else the equal one that STARTED earliest. A single oldest-eligible pass
            // displaces a more urgent job while a less urgent one keeps its server whenever c > 1.
            std::size_t best = none;
            for (std::size_t j = 0; j < in_service.size(); ++j) {
                if (in_service[j].priority <= arriving.priority) continue;
                if (best == none || in_service[j].priority > in_service[best].priority ||
                    (in_service[j].priority == in_service[best].priority &&
                     in_service[j].t_arr < in_service[best].t_arr))
                    best = j;
            }
            if (best != none) return best;
            for (std::size_t j = 0; j < in_service.size(); ++j)
                if (in_service[j].priority == arriving.priority &&
                    (best == none || started[j] < started[best]))
                    best = j;
            return best;
        }
        case lang::SchedStrategy::FCFSPR:
        case lang::SchedStrategy::FCFSPI:
            // NOTHING. An FCFS-PR/PI arrival never preempts: the base rule serves
            // in ARRIVAL ORDER and the plain variants declare no priorities, so
            // every class is in one group and the arrival can only wait.
            return none;
        case lang::SchedStrategy::FCFSPRPRIO:
        case lang::SchedStrategy::FCFSPIPRIO: {
            // The least urgent job in service, tie-broken by the LATEST service
            // start: among equals, the one that has invested least is displaced.
            std::size_t best = none;
            for (std::size_t j = 0; j < in_service.size(); ++j) {
                if (in_service[j].priority <= arriving.priority) continue;
                if (best == none || in_service[j].priority > in_service[best].priority ||
                    (in_service[j].priority == in_service[best].priority &&
                     in_service[j].t_arr > in_service[best].t_arr))
                    best = j;
            }
            return best;
        }
        case lang::SchedStrategy::SRPT:
        case lang::SchedStrategy::SRPTPRIO: {
            // The job ranked LAST: under SRPTPRIO the lowest priority (largest
            // value) first, then the most remaining work, as in WaitCmp. A
            // higher-priority arrival displaces a lower-priority job whatever
            // their sizes; picking the largest residual alone let a high-priority
            // job wait behind a low-priority one with less work left.
            const bool prio = (sched == lang::SchedStrategy::SRPTPRIO);
            std::size_t worst = 0;
            for (std::size_t j = 1; j < in_service.size(); ++j) {
                if (prio && in_service[j].priority != in_service[worst].priority) {
                    if (in_service[j].priority > in_service[worst].priority) worst = j;
                } else if (in_service[j].remaining > in_service[worst].remaining) {
                    worst = j;
                }
            }
            if (prio && arriving.priority != in_service[worst].priority)
                return (arriving.priority < in_service[worst].priority) ? worst : none;
            return (arriving.remaining < in_service[worst].remaining) ? worst : none;
        }
        case lang::SchedStrategy::PSJF: {
            std::size_t largest = 0;
            for (std::size_t j = 1; j < in_service.size(); ++j)
                if (in_service[j].service > in_service[largest].service) largest = j;
            return (arriving.service < in_service[largest].service) ? largest : none;
        }
        case lang::SchedStrategy::FB:
        case lang::SchedStrategy::SETF: {
            // A fresh arrival has attained nothing, so it displaces whichever
            // job has attained the most -- provided that is more than nothing.
            std::size_t most = 0;
            for (std::size_t j = 1; j < in_service.size(); ++j)
                if (in_service[j].elapsed > in_service[most].elapsed) most = j;
            return (in_service[most].elapsed > arriving.elapsed) ? most : none;
        }
        case lang::SchedStrategy::LRPT: {
            std::size_t least = 0;
            for (std::size_t j = 1; j < in_service.size(); ++j)
                if (in_service[j].remaining < in_service[least].remaining) least = j;
            return (arriving.remaining > in_service[least].remaining) ? least : none;
        }
        case lang::SchedStrategy::FSP: {
            std::vector<double> works;
            for (const Job& j : in_service) works.push_back(j.remaining);
            works.push_back(arriving.remaining);
            const double arrival_vft = fsp_virtual_finish(works, arriving.remaining, c, now);
            std::size_t worst = 0;
            double worst_vft = -std::numeric_limits<double>::infinity();
            for (std::size_t j = 0; j < in_service.size(); ++j) {
                const double v = fsp_virtual_finish(works, in_service[j].remaining, c, now);
                if (v > worst_vft) {
                    worst_vft = v;
                    worst = j;
                }
            }
            return (arrival_vft < worst_vft) ? worst : none;
        }
        case lang::SchedStrategy::EDF: {
            // The in-service job with the LATEST absolute deadline (first among ties), displaced only by an arrival
            // whose deadline is strictly earlier, as `Solver_ssj.shouldPreempt`.
            std::size_t latest = 0;
            for (std::size_t j = 1; j < in_service.size(); ++j)
                if (in_service[j].deadline > in_service[latest].deadline) latest = j;
            return (arriving.deadline < in_service[latest].deadline) ? latest : none;
        }
        default:
            return none;
    }
}

}  // namespace engine
}  // namespace ldes
}  // namespace line

#endif  // LINE_SOLVERS_LDES_LDES_STATION_H
