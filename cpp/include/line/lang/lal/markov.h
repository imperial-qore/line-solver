/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MARKOV_H
#define LINE_LANG_LAL_MARKOV_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): the Markovian admission check. Port of
 * python/line_solver/lal/markov.py.
 *
 * LAL captures the MARKOVIAN models LINE can declare, and nothing else. Every
 * law that reaches a composition, declared by hand or carried by an embedded
 * LINE object, is classified here, and anything outside the accepted set is
 * refused with `LINE:unsupported:NonMarkovian` rather than fitted.
 *
 * The accepted set is EXPLICIT and deliberately narrower than
 * `lang::process_is_markovian`, which also admits ME and RAP
 * (matrix-exponential laws with no CTMC representation in general), DMAP
 * (discrete time) and the time-inhomogeneous marked schedules.
 *
 * Classification reads the DECLARED law: `Distrib::declared` when a solver
 * fitted a surrogate over it, else the law's own type, never a surrogate's
 * matrices. C++ has no reflection, so `check_network` walks the struct fields
 * of a network that carry a distribution explicitly: service and arrival,
 * switchover, polling tables and timers, quantum, patience, orbit impatience,
 * heterogeneous-server service, retrial, setup and delay-off, breakdown and
 * repair, Petri-net mode firing laws and fork task-count laws.
 */

#include <string>

#include "line/lang/lang_types.h"
#include "line/lang/lqn/lqn_reader.h"
#include "line/lang/lqn/lqn_struct.h"
#include "line/lang/qn/environment.h"
#include "line/lang/qn/network_struct.h"
#include "line/lang/workflow/workflow.h"
#include "line/util/error.h"

namespace line {
namespace lal {

/** The error kind of a refusal: `LINE:unsupported:NonMarkovian`. */
inline const char* nonmarkovian_kind() { return "NonMarkovian"; }

/** How a Markovian law is interpreted: a timed holding time, a zero-time step or no transition. */
enum class LawClass { Timed, Immediate, Disabled };

inline const char* law_class_name(LawClass c) {
    return c == LawClass::Timed ? "timed" : (c == LawClass::Immediate ? "immediate" : "disabled");
}

/** The declared law of a distribution (the original when a solver fitted a surrogate). */
inline const lang::Distrib<double>& declared_law(const lang::Distrib<double>& d) {
    return d.declared ? *d.declared : d;
}

/** A short readable name of a law for refusal messages (`law_name`). */
inline std::string law_name(const lang::Distrib<double>& d) {
    return lang::process_to_text(declared_law(d).type);
}

namespace markov_detail {

inline UnsupportedError refusal(const lang::Distrib<double>& d, const std::string& where) {
    const std::string place = where.empty() ? std::string() : " at " + where;
    return UnsupportedError(ErrorKind(nonmarkovian_kind()),
                            "LAL admits only Markovian specifications; " + law_name(d) + place +
                                " is not Markovian (accepted: Exp, Erlang, HyperExp, PH, APH, Coxian, Cox2, MAP, "
                                "MMPP, MMPP2, BMAP, MMAP, MarkedMMPP, MPH, Immediate, Disabled).");
}

/** The discrete laws, accepted only as a cache popularity or a fork task count. */
inline bool is_discrete_law(lang::ProcessType t) {
    switch (t) {
        case lang::ProcessType::DUNIFORM:
        case lang::ProcessType::BERNOULLI:
        case lang::ProcessType::BINOMIAL:
        case lang::ProcessType::POISSON:
        case lang::ProcessType::GEOMETRIC:
        case lang::ProcessType::DISCRETESAMPLER:
        case lang::ProcessType::ZIPF:
        case lang::ProcessType::EMPIRICALCDF:
            return true;
        default:
            return false;
    }
}

}  // namespace markov_detail

/**
 * Classify one law as timed, immediate or disabled (`classify`).
 *
 * Accepted: Exp, Erlang, HyperExp, PH, APH, Coxian, Cox2, MAP (with MMPP and
 * MMPP2), BMAP, MMAP (with MarkedMMPP) and MPH, Immediate and Disabled.
 * Everything else, ME and RAP included, is refused with
 * `LINE:unsupported:NonMarkovian`.
 */
inline LawClass classify(const lang::Distrib<double>& dist) {
    const lang::Distrib<double>& d = declared_law(dist);
    switch (d.type) {
        case lang::ProcessType::IMMEDIATE:
            return LawClass::Immediate;
        case lang::ProcessType::DISABLED:
            return LawClass::Disabled;
        case lang::ProcessType::EXP:
        case lang::ProcessType::ERLANG:
        case lang::ProcessType::HYPEREXP:
        case lang::ProcessType::PH:
        case lang::ProcessType::APH:
        case lang::ProcessType::COXIAN:
        case lang::ProcessType::COX2:
        case lang::ProcessType::MAP:
        case lang::ProcessType::MMPP2:
        case lang::ProcessType::BMAP:
        case lang::ProcessType::MMAP:
        case lang::ProcessType::MPH:
            return LawClass::Timed;
        default:
            throw markov_detail::refusal(d, std::string());
    }
}

/** Classify `dist` and name `where` in the refusal when it is refused (`check_markovian`). */
inline LawClass check_markovian(const lang::Distrib<double>& dist, const std::string& where) {
    try {
        return classify(dist);
    } catch (const UnsupportedError&) {
        throw markov_detail::refusal(dist, where);
    }
}

/**
 * Refuse a network holding any non-Markovian specification (`check_network`).
 *
 * Walks every node: service, arrival, setup, delay-off, patience, retrial,
 * switchover, breakdown, heterogeneous-server and Petri-net mode laws. Batch
 * arrivals (a discrete batch-size law) and fluid Petri-net places are refused
 * as well; a fork draws its tasks per link from a count law that is not a
 * holding time, so a discrete law is accepted there.
 */
inline void check_network(const qn::NetworkStruct<double>& sn, const std::string& where = std::string()) {
    const std::string label = where.empty() ? (sn.name.empty() ? std::string("Network") : sn.name) : where;
    auto cname = [&](std::size_t r) {
        return r < sn.classes.size() ? sn.classes[r].name : std::to_string(r);
    };
    auto check = [&](const lang::Distrib<double>& d, const std::string& path) { check_markovian(d, path); };
    for (std::size_t ind = 1; ind <= sn.nodes.size(); ++ind) {
        const qn::NodeDef& nd = sn.nodes[ind - 1];
        const std::string name = nd.name;
        const std::string base = label + "." + name;
        const bool count_laws = nd.nodetype == lang::NodeType::Fork || nd.nodetype == lang::NodeType::Cache;
        const std::size_t ist = nd.station;
        if (ist != 0 && ist <= sn.stations.size()) {
            const qn::Station<double>& st = sn.stations[ist - 1];
            if (st.fluid)
                throw UnsupportedError(ErrorKind(nonmarkovian_kind()),
                                       "LAL admits only Markovian specifications; place " + name + " of " + label +
                                           " is a fluid place.");
            for (const lang::Distrib<double>& b : st.arrival_batch)
                if (b.type != lang::ProcessType::DISABLED)
                    throw UnsupportedError(ErrorKind(nonmarkovian_kind()),
                                           "LAL admits only Markovian specifications; source " + name + " of " +
                                               label +
                                               " declares batch arrivals with a discrete batch-size law (use a BMAP "
                                               "for Markovian batches).");
            const std::string what = st.nodetype == lang::NodeType::Source ? "arrival" : "service";
            if (ist - 1 < sn.service.size())
                for (std::size_t r = 0; r < sn.service[ist - 1].size(); ++r)
                    check(sn.service[ist - 1][r], base + "." + what + "[" + cname(r) + "]");
            for (std::size_t r = 0; r < st.switchover.size(); ++r)
                check(st.switchover[r], base + ".switchover[" + cname(r) + "]");
            for (std::size_t k = 0; k < st.polling_table_sw.size(); ++k)
                check(st.polling_table_sw[k], base + ".polling_table_switchover[" + std::to_string(k) + "]");
            for (std::size_t r = 0; r < st.polling_timer.size(); ++r)
                check(st.polling_timer[r], base + ".polling_timer[" + cname(r) + "]");
            for (std::size_t r = 0; r < st.switchover_pair.size(); ++r)
                for (std::size_t s = 0; s < st.switchover_pair[r].size(); ++s)
                    check(st.switchover_pair[r][s], base + ".switchover[" + cname(r) + "][" + cname(s) + "]");
            for (std::size_t r = 0; r < st.quantum.size(); ++r)
                check(st.quantum[r], base + ".quantum[" + cname(r) + "]");
            for (std::size_t r = 0; r < st.patience.size(); ++r)
                check(st.patience[r], base + ".patience[" + cname(r) + "]");
            for (std::size_t r = 0; r < st.orbit_impatience.size(); ++r)
                check(st.orbit_impatience[r], base + ".orbit_impatience[" + cname(r) + "]");
            for (const auto& stype : st.server_types)
                for (std::size_t r = 0; r < stype.service.size(); ++r)
                    check(stype.service[r], base + ".server_type[" + stype.name + "][" + cname(r) + "]");
            const auto rp = sn.retrialparam.find(ist);
            if (rp != sn.retrialparam.end())
                for (std::size_t r = 0; r < rp->second.retrial_proc.size(); ++r)
                    check(rp->second.retrial_proc[r], base + ".retrial[" + cname(r) + "]");
            const auto sp = sn.setupparam.find(ist);
            if (sp != sn.setupparam.end()) {
                for (std::size_t r = 0; r < sp->second.setup.size(); ++r)
                    check(sp->second.setup[r], base + ".setup[" + cname(r) + "]");
                for (std::size_t r = 0; r < sp->second.delayoff.size(); ++r)
                    check(sp->second.delayoff[r], base + ".delayoff[" + cname(r) + "]");
            }
            const auto bp = sn.breakdownparam.find(ist);
            if (bp != sn.breakdownparam.end()) {
                check(bp->second.failure, base + ".breakdown_failure");
                check(bp->second.repair, base + ".breakdown_repair");
            }
            // `set_polling` stores its controller in `sn.pollingparam`, NOT in
            // the Station fields walked above (see
            // `NetworkStruct::effective_polling`), so its switchover, table
            // switchover and timer laws are walked here under the same names.
            const auto pp = sn.pollingparam.find(ist);
            if (pp != sn.pollingparam.end()) {
                for (std::size_t r = 0; r < pp->second.switchover.size(); ++r)
                    check(pp->second.switchover[r], base + ".switchover[" + cname(r) + "]");
                for (std::size_t k = 0; k < pp->second.table_sw.size(); ++k)
                    check(pp->second.table_sw[k], base + ".polling_table_switchover[" + std::to_string(k) + "]");
                for (std::size_t r = 0; r < pp->second.timer.size(); ++r)
                    check(pp->second.timer[r], base + ".polling_timer[" + cname(r) + "]");
            }
        }
        const auto tp = sn.transparam.find(ind);
        if (tp != sn.transparam.end())
            for (std::size_t m = 0; m < tp->second.firingproc.size(); ++m) {
                const std::string mode =
                    m < tp->second.modenames.size() ? tp->second.modenames[m] : "mode" + std::to_string(m);
                check(tp->second.firingproc[m], base + ".distribution[" + mode + "]");
            }
        const auto fp = sn.forkparam.find(ind);
        if (fp != sn.forkparam.end())
            for (std::size_t k = 0; k < fp->second.fan_out_dist.size(); ++k)
                for (std::size_t r = 0; r < fp->second.fan_out_dist[k].size(); ++r) {
                    const lang::Distrib<double>& d = fp->second.fan_out_dist[k][r];
                    if (count_laws && markov_detail::is_discrete_law(declared_law(d).type)) continue;
                    check(d, base + ".fan_out[" + std::to_string(k + 1) + "][" + cname(r) + "]");
                }
    }
}

/** Refuse a LayeredNetwork with a non-Markovian demand, think time, setup or arrival (`check_layered`). */
inline void check_layered(const lqn::LqnStruct<double>& lsn, const std::string& name) {
    const std::string label = name.empty() ? std::string("LayeredNetwork") : name;
    auto ename = [&](std::size_t i) { return i < lsn.names.size() ? lsn.names[i] : std::to_string(i); };
    auto walk = [&](const std::vector<lang::Distrib<double>>& v, const char* field) {
        for (std::size_t i = 0; i < v.size(); ++i) check_markovian(v[i], label + "." + ename(i) + "." + field);
    };
    walk(lsn.hostdem, "host_demand");
    walk(lsn.think, "think_time");
    walk(lsn.actthink, "think_time");
    walk(lsn.arrival, "arrival");
    walk(lsn.setuptime, "setup_time");
    walk(lsn.delayofftime, "delay_off_time");
}

/** Refuse an Environment with a non-Markovian holding law or stage model (`check_environment`). */
inline void check_environment(const env::Environment<double>& e) {
    const std::string label = e.name().empty() ? std::string("Environment") : e.name();
    const std::size_t E = e.nstages();
    for (std::size_t s = 0; s < E; ++s)
        for (std::size_t h = 0; h < E; ++h) {
            const env::EnvArc<double>& a = e.arc(s, h);
            if (!a.enabled) continue;
            check_markovian(a.dist, label + ".env[" + std::to_string(s) + "][" + std::to_string(h) + "]");
        }
    for (std::size_t s = 0; s < E; ++s)
        if (e.stage(s).has_model) check_network(e.stage(s).model);
}

/** Refuse a Workflow with a non-Markovian activity law. */
inline void check_workflow(const workflow::Workflow<double>& wf) {
    const std::string wname = wf.name().empty() ? std::string("Workflow") : wf.name();
    for (const auto& act : wf.activities()) check_markovian(act.host_demand(), wname + "." + act.name() + ".host_demand");
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_MARKOV_H
