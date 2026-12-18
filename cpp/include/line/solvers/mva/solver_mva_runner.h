/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_MVA_SOLVER_MVA_RUNNER_H
#define LINE_SOLVERS_MVA_SOLVER_MVA_RUNNER_H

/**
 * @file
 * @ingroup line_solvers
 * The SolverMVA class surface: `@@SolverMVA/runAnalyzer.m` and the gates around
 * it.
 *
 * What sits here rather than in the dispatch is everything that happens BEFORE
 * and AFTER one inner solve: the method whitelist, the structural gates, the
 * conversions from response time to residence time and from throughput to
 * arrival rate, and the metric filter. `mvaDispatch` is the callback; on a
 * model without forks it runs exactly once.
 *
 * THE FILTER IS LOAD BEARING, not cosmetic. `@@NetworkSolver/getAvg` is not a
 * getter: between the analyzer and the caller it zeroes a metric wherever the
 * class has no visit, snaps anything below FineTol to zero, and masks the
 * queue length and the utilization where the response time is below
 * 10 FineTol. In a layered model every entry, task and call class is served by
 * an Immediate distribution somewhere, whose response time is exactly 1e-8, so
 * without the mask a layer reports the immediate classes' share of the
 * population as real queue length.
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "line/lang/qn/network_struct.h"
#include "line/lang/qn/solver_feature_sets.h"
#include "line/solvers/mva/mva_types.h"
#include "line/util/lu.h"
#include "line/solvers/mva/sn_chain.h"
#include "line/solvers/mva/fj_driver.h"
#include "line/solvers/mva/fj_ht.h"
#include "line/solvers/mva/fj_mmt.h"
#include "line/solvers/mva/solver_mva_sjn.h"
#include "line/api/sn/sn_has_bursty_arrival.h"
#include "line/api/sn/sn_node_metrics.h"
#include "line/api/sn/sn_pn_firing_rates.h"
#include "line/api/sn/sn_patience_handles.h"
#include "line/api/sn/sn_reducible_chain.h"
#include "line/solvers/cache_metrics.h"
#include "line/solvers/lossn_info.h"
#include "line/solvers/mva/mva_dispatch.h"
#include "line/solvers/method_registry.h"
#include <set>

namespace line {
namespace mva {

/** The metrics `getAvg` returns, after filtering. */
template <class T>
struct AvgResult {
    Matrix<T> QN;   ///< queue length
    Matrix<T> UN;   ///< utilization
    Matrix<T> RN;   ///< response time, per visit
    Matrix<T> TN;   ///< throughput
    Matrix<T> AN;   ///< arrival rate
    Matrix<T> WN;   ///< residence time, per job
    std::vector<T> CN;  ///< system response time per class
    std::vector<T> XN;  ///< system throughput per class
    /** Finite capacity region row (1 x K each), filled by method 'oqnrc' alone, EMPTY otherwise. */
    std::vector<T> QNfcr, TNfcr, RNfcr, DropRateNfcr;
    std::string method;      ///< the method asked for
    std::string actualmethod;///< the algorithm that ran
    /**
     * The reference's own warning text, verbatim, empty when it did not warn.
     *
     * It belongs beside `actualmethod` because it is the same kind of thing: a
     * statement about HOW the numbers were produced rather than a metric. It is
     * carried, not thrown, because the answer is usable -- the SJN starvation
     * cap leaves the population law exact and only the ACCURACY unwarranted,
     * which is solver_nc_cdf.h:83's precedent, not solver_mam_retrial.h:437's.
     * Dropping it silently is worse than a wrong number: the answer then looks
     * authoritative exactly where the reference declines to stand behind it.
     */
    std::string warning;
    /**
     * (h) mean storage cost held by each cache list, K_j = sum_i sigma_i pi_ij,
     * filled only by the NC cache branch on a model with item sizes; EMPTY
     * otherwise. See ton21cache Sec. IX and [[09-ldes-and-cache]].
     */
    std::vector<T> listcost;
    int iter = 0;
    /**
     * Whether the fixed point met its tolerance, empty when the handler reports
     * none. Carried beside `iter` because the count alone cannot decide it on
     * the AMVA route, where it aggregates the nested inner sweeps and reaches
     * the cap on solves whose outer residual is exactly zero. A caller that
     * reads the count as a convergence test raises false warnings; that is why
     * the flag exists and why it has to reach the CLI envelope.
     */
    std::optional<bool> converged;
    /**
     * `@@SolverNC/getProbNormConstAggr`, i.e. the reference's
     * `result.Prob.logNormConstAggr`, filled by the NC runner alone and EMPTY
     * for every other solver.
     *
     * It sits here for `listcost`'s reason: it is a statement about the solve
     * that only one solver can make, and the alternative -- calling
     * `solver_nc_solve` a second time to recover it -- would solve the model
     * twice for one number. Absent is not zero: log G = 0 is the constant of an
     * empty network, so a caller must test the option rather than the value.
     */
    std::optional<double> lognormconst;
    /**
     * What the cache branches observed, EMPTY on a model with no Cache node and
     * on every solver that does not analyze one. `getAvgCacheTable` and
     * `getAvgItemTable` are built from it; see `solvers::CacheMetrics`.
     */
    solvers::CacheMetrics<T> cache;
    /**
     * The struct whose cache self-switch carries the CONVERGED hit/miss split,
     * filled by the cacheqn branches and NULL for every other model.
     *
     * It has to travel with the result because the split is a SOLVER OUTPUT, not
     * model structure: `link()` leaves the self-switch at the offered 1/2-1/2,
     * and every quantity derived from a visit ratio -- ArvR, ResidT, and the
     * node-level hit and miss throughputs -- is wrong by that ratio until the
     * solve replaces it. The runner already uses this struct for the STATION
     * table (see `refL` below); handing the caller the base struct instead makes
     * `-a avg` and `-a node` disagree on one column of one model, which is the
     * divergence `node_metrics` exists to avoid. Measured on cache_replc_routing:
     * Cache/Router/Sink hit and miss read 1/1 off the base struct against 0.8/1.2.
     */
    std::shared_ptr<qn::NetworkStruct<T>> refreshed_struct;
    /**
     * `self.result.FJ`: the fork-join section metrics FJQLen, FJRespT and FJTput,
     * filled by the solvers the fork-join fixed point drives (MVA, NC, Fluid) and
     * EMPTY for every other solver and every model without a Fork/Join pair.
     */
    solvers::FjMetrics<T> fj;
    /**
     * `self.result.LossN`: the loss-network inputs SolverNC keeps for
     * `getAvgLinkTable`, EMPTY for every other solver and model.
     */
    solvers::LossnInfo lossn;
};

/**
 * Port of `SolverMVA.listValidMethods`.
 *
 * A LISTED NAME MUST ACTUALLY RUN. The reference records why: the bound family
 * was delisted when it moved to SolverBA, because listing names that error made
 * the list a false claim. `qdaql` is implemented in `solver_amva` and dispatched
 * by no analyzer, so it stays off the list here too and the gate below refuses
 * it.
 */
template <class T>
std::vector<std::string> list_valid_methods(const qn::NetworkStruct<T>& L) {
    // The names and their order are SolverMVA's row of the method registry
    // (doc/line-methods.json); the gates below only drop names, and the
    // per-name reasons after them drop more.
    std::vector<std::string> m = ::line::method_registry::methods("MVA");
    std::set<std::string> drop;

    if (L.has_multi_server()) {
        drop.insert({"aql", "amva.aql", "qsa", "amva.qsa", "tay", "amva.tay", "sqni"});
    }

    bool open = true, closed = false;
    for (const qn::JobClass& c : L.classes) {
        if (std::isfinite(c.population) && c.population > 0.0) {
            closed = true;
            open = false;
        }
    }
    (void)closed;
    bool has_bas = false;
    for (const qn::Station<T>& st : L.stations)
        for (int dr : st.droprule)
            if (dr == static_cast<int>(lang::DropStrategy::BAS)) has_bas = true;
    if (!(L.nclasses == 1 && !open && has_bas)) drop.insert("sqd");
    if (!(sn_is_bas_model(L) && mvablo_scope_reason(L).first.empty())) drop.insert("mvablo");
    if (!(sn_is_bas_model(L) && debemva_scope_reason(L).first.empty())) drop.insert("debemva");
    if (!oqnrc_scope_reason(L).first.empty()) drop.insert("oqnrc");

    bool any_open_class = false;
    for (const qn::JobClass& c : L.classes)
        if (std::isinf(c.population)) any_open_class = true;
    if (any_open_class) drop.insert("mvac");

    if (!(!any_open_class && sn_has_sjn(L))) {
        drop.insert({"sjn.mva", "sjn.amva"});
    }

    bool classdep_routing = false;
    if (open) {
        drop.insert({"marie", "amva.marie"});
    } else {
        drop.insert({"qna", "rqna", "rqt"});
        for (std::size_t r = 0; r + 1 < L.nclasses; ++r)
            for (std::size_t i = 1; i <= L.nof_nodes() && !classdep_routing; ++i)
                for (std::size_t j = 1; j <= L.nof_nodes(); ++j)
                    if (L.route_eff(r + 1, r + 1, i, j) != L.route_eff(r + 2, r + 2, i, j)) {
                        classdep_routing = true;
                        break;
                    }
        if (classdep_routing) drop.insert({"marie", "amva.marie"});
    }
    bool has_prio = false;
    for (const qn::Station<T>& st : L.stations)
        if (st.sched == qn::SchedStrategy::FCFSPRPRIO) has_prio = true;
    if (!has_prio) drop.insert({"priomva", "amva.priomva"});
    if (!mva_mapqn_reason(L, "mapqn").empty()) drop.insert("amva.mapqn");

    const std::set<std::string> qsys = {"mm1", "mmk", "mg1", "mgi1", "gm1", "gig1", "gim1", "gimc",
                                        "gig1.kingman", "gigk", "gigk.kingman_approx",
                                        "gig1.gelenbe", "gig1.heyman", "gig1.kimura", "gig1.allen",
                                        "gig1.kobayashi", "gig1.klb", "gig1.marchal",
                                        "gigk.whitt", "qed", "gig1.extremal", "gigk.diffusion"};
    if (!(open && L.nstations == 2 && L.nclasses == 1)) {
        drop.insert(qsys.begin(), qsys.end());
        drop.insert({"erlanga", "mgisrgi"});
    } else {
        const std::size_t qi = detail::station_of_type(L, qn::NodeType::Queue);
        if (!(qi != 0 && api::sn_patience_handles(L, qi - 1, 0).present)) {
            drop.insert({"erlanga", "mgisrgi"});
        } else if (!mva_erlanga_patience_reason(L).empty()) {
            drop.insert("erlanga");  // Erlang A needs an exponential patience
        }
    }
    // finite-source closed forms: offered only on the Delay + FCFS Queue cycle
    // whose laws they read (SolverMVA.finiteSourceVariant)
    for (const char* fs : {"mg1kk", "ddckk", "mmckk"})
        if (mva_finite_source_variant(L, fs).empty()) drop.insert(fs);
    {
        std::vector<std::string> kept;
        kept.reserve(m.size());
        for (const std::string& name : m)
            if (drop.count(name) == 0) kept.push_back(name);
        m.swap(kept);
    }

    std::size_t n_inf = 0;
    for (const qn::Station<T>& st : L.stations)
        if (st.sched == qn::SchedStrategy::INF) ++n_inf;
    // The schmidt-ext arm recurs on the CHAIN populations, so the gate asks about
    // those and not about the class ones; see mva_schmidt_ext_reason. Built lazily
    // and once: it is the only rule here that costs a chain aggregation, and every
    // other name in the list would pay for it.
    std::vector<double> sx_n;
    std::vector<bool> sx_fcfs;
    bool sx_ready = false;
    std::vector<std::string> keep;
    keep.reserve(m.size());
    for (const std::string& name : m) {
        if (!mva_closed_population_reason(L, name).empty()) continue;
        if (!mva_single_class_open_reason(L, name).empty()) continue;
        if (!mva_mvac_reason(L, name).empty()) continue;
        if (!mva_mapqn_reason(L, name).empty()) continue;
        if (!mva_breakdown_reason(L, name).empty()) continue;
        if (qn::mva_base_method(name) == "schmidt-ext") {
            if (!sx_ready) {
                const ChainDemands<T> cd = sn_get_demands_chain(L);
                for (std::size_t c = 0; c < L.nchains; ++c) sx_n.push_back(cd.Nchain[c]);
                for (const qn::Station<T>& st : L.stations)
                    if (st.sched != qn::SchedStrategy::INF && st.sched != qn::SchedStrategy::EXT)
                        sx_fcfs.push_back(st.sched == qn::SchedStrategy::FCFS);
                sx_ready = true;
            }
            if (!mva_schmidt_ext_reason(sx_n, sx_fcfs, name).empty()) continue;
        }
        // pfqn_sqni is a closed form for ONE queueing station with a delay; listing
        // it elsewhere named a method solver_amva refuses by name.
        if (qn::mva_base_method(name) == "sqni" && !(L.nstations == 2 && n_inf == 1)) continue;
        keep.push_back(name);
    }
    m.swap(keep);
    return m;
}

/**
 * Port of `runAnalyzerChecks`' method gate: a method the solver does not list
 * is refused before any analyzer sees it.
 */
template <class T>
void check_method(const qn::NetworkStruct<T>& L, const std::string& method) {
    // SolverMVA.supportsMvablo runs ahead of the list, so the refusal names the construct
    if (method == "mvablo") {
        const std::pair<std::string, std::string> why = mvablo_scope_reason(L);
        if (!why.first.empty()) throw UnsupportedError(ErrorKind{"Method"}, "SolverMVA: " + why.first);
    }
    if (method == "debemva") {
        const std::pair<std::string, std::string> why = debemva_scope_reason(L);
        if (!why.first.empty()) throw UnsupportedError(ErrorKind{"Method"}, "SolverMVA: " + why.first);
    }
    // SolverMVA.supportsOqnrc: the refusal names the construct and its kind
    if (method == "oqnrc") {
        const std::pair<std::string, std::string> why = oqnrc_scope_reason(L);
        if (!why.first.empty()) throw UnsupportedError(ErrorKind{why.second}, "SolverMVA: " + why.first);
    }
    // 'erlanga' is dropped from the list on a non-exponential patience: name the law, not the list
    if (method == "erlanga") {
        const std::string why = mva_erlanga_patience_reason(L);
        if (!why.empty()) throw UnsupportedError(ErrorKind{"Structure"}, "SolverMVA: " + why);
    }
    const std::vector<std::string> valid = list_valid_methods(L);
    if (std::find(valid.begin(), valid.end(), method) != valid.end()) return;
    // a registered name dropped for THIS model is not an unknown name: say so
    const std::vector<std::string> all = ::line::method_registry::methods("MVA");
    if (std::find(all.begin(), all.end(), method) != all.end())
        throw UnsupportedError(ErrorKind{"Method"}, "SolverMVA: the '" + method +
                               "' method does not apply to this model. list_valid_methods names the methods that do.");
    throw UnsupportedError(ErrorKind{"Method"}, "SolverMVA: the '" + method + "' method is unsupported by this solver");
}

/**
 * Port of `SolverMVA.resolveMethod`: the feature-driven `default` -> `rqna`
 * upgrade for a bursty single-class open network.
 *
 * The reference computes this ONLY to pick the method feature set
 * (`getMethodFeatureSet`), never writing it back to options; `mva_dispatch`
 * makes the same decision again on its own terminal branch. Without it the gate
 * would read the base envelope, which declares neither MAP nor MMPP2, and would
 * refuse the very models `solver_rqna` exists to solve.
 */
template <class T>
std::string resolve_method(const qn::NetworkStruct<T>& L, const std::string& method) {
    // an open network inside one finite capacity region resolves to OQNRC
    if (method == "default" && !L.regions.empty() && oqnrc_scope_reason(L).first.empty())
        return std::string("oqnrc");
    if (method != "default" || L.nclasses != 1) return method;
    // JobClass::population is a plain double, as mva_dispatch.h:854 reads it; a
    // num_traits<T> round trip would throw on an infinite one at T = Rational.
    for (std::size_t r = 0; r < L.nclasses; ++r)
        if (std::isfinite(L.classes[r].population)) return method;
    if (api::sn_has_bursty_arrival(L)) return std::string("rqna");
    if (L.nstations == 2) {
        // A single-class open station customers ABANDON is a different model,
        // not a correction to a G/G/k one: the resolution has to happen here as
        // well as in mva_dispatch, because the feature gate runs on the
        // resolved name and Reneging is admitted for these two methods only.
        const std::size_t qi = detail::station_of_type(L, qn::NodeType::Queue);
        if (qi != 0) {
            const api::PatienceHandles<T> h = api::sn_patience_handles(L, qi - 1, 0);
            if (h.present) return h.isExponential ? std::string("erlanga") : std::string("mgisrgi");
        }
    }
    return method;
}

namespace detail {

/**
 * The visit ratios summed over chains, at STATION level.
 *
 * `sn.visits` is indexed by stateful node and by chain; both conversions below
 * need one (nstations x nclasses) matrix, which is what `cellsum` followed by
 * the statefulToStation mapping produces in the reference.
 */
template <class T>
Matrix<T> station_visits(const qn::NetworkStruct<T>& L) {
    const T zero = num_traits<T>::from_int(0);
    Matrix<T> V(L.nstations, L.nclasses, zero);
    for (std::size_t c = 0; c < L.nchains; ++c)
        for (std::size_t i = 0; i < L.nstations; ++i) {
            const std::size_t sf = L.stateful_of_station(i + 1);
            for (std::size_t k = 0; k < L.nclasses; ++k)
                V(i, k) = T(V(i, k) + L.visits[c](sf - 1, k));
        }
    return V;
}

}  // namespace detail

/**
 * Port of `sn_get_residt_from_respt`: the per-JOB residence time.
 *
 * `RN` is per visit; multiplying by this station's visits and dividing by the
 * reference station's visits of the chain's reference class turns it into the
 * time a job spends here per completion. A response time already below FineTol
 * (an Immediate class) is passed through unscaled, since scaling noise is
 * still noise.
 */
template <class T>
Matrix<T> sn_get_residt_from_respt(const qn::NetworkStruct<T>& L, const Matrix<T>& RN) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t M = L.nstations, K = L.nclasses;
    const Matrix<T> V = detail::station_visits(L);
    Matrix<T> WN(M, K, zero);
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k) {
            // A PLACE HAS NO SERVICE PROCESS, SO `disabled` IS NOT ABSENCE --
            // the same caveat `refresh_capacity` already carries. The reference
            // gates this loop on the metric HANDLE (`WH{ist,k}.disabled`), which
            // a Place holding a class does have; `sn.disabled` is only a
            // stand-in for it, and on an SPN it is true at every Place, which
            // zeroed the whole ResidT column (`-s jmt` reported ResidT 0 beside
            // RespT 0.35308 on spn_basic_closed while every other codebase
            // reported both).
            const bool is_place = L.stations[i].nodetype == qn::NodeType::Place;
            if ((L.disabled[i][k] && !is_place) || !(RN(i, k) > zero)) continue;
            if (num_traits<T>::to_double(RN(i, k)) < GlobalConstants::FineTol) {
                WN(i, k) = RN(i, k);
                continue;
            }
            std::size_t c = L.nchains;
            for (std::size_t cc = 0; cc < L.nchains; ++cc)
                if (L.chains[cc][k]) c = cc;
            if (c == L.nchains) continue;
            const std::size_t rs = L.classes[k].refstat;
            T den = zero;
            if (L.refclass[c] > 0) {
                den = V(rs - 1, L.refclass[c] - 1);
            } else {
                for (std::size_t r : L.inchain[c]) den += V(rs - 1, r - 1);
            }
            if (den > zero) WN(i, k) = T(RN(i, k) * V(i, k) / den);
        }
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k)
            if (num_traits<T>::to_double(WN(i, k)) < 10.0 * GlobalConstants::FineTol)
                WN(i, k) = zero;
    return WN;
}

/**
 * A Join reports the PER-SIBLING waiting time, QLen over the SIBLING ARRIVAL
 * RATE, and not QLen over its own firing rate.
 *
 * The two differ by exactly the fork degree: a Join fires once per parent job
 * while it takes in one sibling per branch, so Little's law applied with the
 * firing rate answers a question about parents with a queue length measured in
 * siblings. On the closed two-branch fork-join with N=2 that is 1.44444 where
 * the settled JMT convention is 0.72222.
 *
 * Called by every engine that folds sibling classes back (CTMC and SSA), after
 * their own `Q/T` pass, so the override lands on the same table the caller
 * reads. A model with no Join leaves the matrix untouched.
 */
template <class T>
void sn_apply_join_respt(const qn::NetworkStruct<T>& L, const Matrix<T>& QN, const Matrix<T>& AN,
                         Matrix<T>& RN) {
    const T zero = num_traits<T>::from_int(0);
    for (std::size_t nd = 0; nd < L.nodes.size(); ++nd) {
        if (L.nodes[nd].nodetype != qn::NodeType::Join) continue;
        const std::size_t ist = L.nodes[nd].station;
        if (ist == 0 || ist > RN.rows()) continue;
        for (std::size_t r = 0; r < RN.cols(); ++r)
            if (AN(ist - 1, r) > zero) RN(ist - 1, r) = QN(ist - 1, r) / AN(ist - 1, r);
    }
}

/**
 * Port of `sn_get_arvr_from_tput`: the arrival rate each station sees, from the
 * throughputs and the class-expanded routing `sn.rt`.
 *
 * A Source's row is zero, as the reference writes it (`AN(ist,:) = 0`); the
 * caller's mask in `getAvg` zeroes it again, harmlessly.
 *
 * A NON-STATION STATEFUL NODE (Router, Cache) has no throughput of its own, so
 * the throughput routed into it is found by solving the flow balance over all
 * of them at once. The hit/miss split rides in the effective routing as a
 * SELF-LOOP at the cache node (`set_route_effective(r, hitclass[r], ci, ci,
 * hitprob)`), which is one more term of that system. The reference instead
 * reads the solver-written `nodeparam{ind}.actualhitprob` and builds the hit
 * and miss class throughputs of the Cache from the chain's reference throughput;
 * this struct carries no such field, and the self-loop term is the same split
 * expressed in the routing, so that is where it is taken from here.
 *
 * After the routing pass the reference applies two overrides, both ported: a
 * fork-join model takes the NODE arrival rates of `sn_get_node_arvr_from_tput`
 * at its stations, and a Petri net takes the token production rates of
 * `sn_pn_firing_rates` at its Places. A sweep in node order,
 * as this used to be, left a node at zero whenever its feeder came later: a
 * Router ahead of the Cache zeroed both Delay stations of
 * cache_replc_routing (ArvR 0 against the reference's 0.4 and 0.6), and a
 * Router fed by a later-declared Router zeroed the Delay after it.
 */
template <class T>
Matrix<T> sn_get_arvr_from_tput(const qn::NetworkStruct<T>& L, const Matrix<T>& TN) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t M = L.nstations, R = L.nclasses;
    const std::size_t S = L.nof_stateful();
    Matrix<T> AN(M, R, zero);
    if (L.rt.rows() != S * R) return AN;  // no routing was refreshed
    // The reference's `if ~isempty(TH) && ~isempty(TN)` guard: this overload is
    // the one every analyzer calls with its own throughput table, so TN is what
    // decides; the (L, TN, TH) overload below honours TH as well.
    if (TN.rows() == 0) return AN;
    // The routing with the pass-through Routers folded out: they hold no job and
    // carry no column of their own in the flow balance, so the station rows come
    // out of the same products as before every Router was stateful.
    const Matrix<T> rtd = L.rt_dynamics();

    // Throughput per stateful node: a station contributes its own, and any
    // other stateful node inherits what the routing carries into it.
    Matrix<T> TS(S, R, zero);
    for (std::size_t sf = 0; sf < S; ++sf) {
        const std::size_t nd = L.stateful_nodes[sf];
        const std::size_t ist = L.nodes[nd - 1].station;
        if (ist == 0) continue;
        for (std::size_t r = 0; r < R; ++r) TS(sf, r) = TN(ist - 1, r);
    }
    // Every non-station stateful node (Router, Cache) takes the flow balance x_u = x_k*P_ku + x_u*P_uu, solved
    // exactly: a sweep in node order left a Router fed by a later-declared Router at zero, and the Cache's hit/miss
    // self-loop is just one more term of P_uu.
    std::vector<std::size_t> ucols;
    std::vector<bool> is_u(S * R, false);
    for (std::size_t sf = 0; sf < S; ++sf) {
        if (L.nodes[L.stateful_nodes[sf] - 1].station != 0) continue;
        for (std::size_t k = 0; k < R; ++k) {
            ucols.push_back(sf * R + k);
            is_u[sf * R + k] = true;
        }
    }
    if (!ucols.empty()) {
        const std::size_t nU = ucols.size();
        Matrix<T> At(nU, nU, zero);  // (I - P_uu)^T
        std::vector<T> b(nU, zero);
        for (std::size_t j = 0; j < nU; ++j) {
            T acc = zero;
            for (std::size_t col = 0; col < S * R; ++col)
                if (!is_u[col]) acc += T(TS(col / R, col % R) * rtd(col, ucols[j]));
            b[j] = acc;
            for (std::size_t i = 0; i < nU; ++i)
                At(j, i) = T((i == j ? num_traits<T>::from_int(1) : zero) - rtd(ucols[i], ucols[j]));
        }
        const std::vector<T> xu = line::solve(At, b);
        for (std::size_t j = 0; j < nU; ++j) TS(ucols[j] / R, ucols[j] % R) = xu[j];
    }
    for (std::size_t ist = 0; ist < M; ++ist) {
        // MATLAB: a Source's row is zero
        if (L.stations[ist].nodetype == qn::NodeType::Source) continue;
        const std::size_t sf_i = L.stateful_of_station(ist + 1) - 1;
        for (std::size_t k = 0; k < R; ++k) {
            T acc = zero;
            for (std::size_t sf2 = 0; sf2 < S; ++sf2)
                for (std::size_t r = 0; r < R; ++r)
                    acc += T(TS(sf2, r) * rtd(sf2 * R + r, sf_i * R + k));
            AN(ist, k) = acc;
        }
    }

    // MATLAB: `if any(sn.fj(:))` the station rows are overridden by the node
    // arrival rates of sn_get_node_arvr_from_tput.
    if (!L.fj.empty()) {
        const Matrix<T> ANn = api::sn_get_node_arvr_from_tput(L, TN, AN);
        for (std::size_t ist = 0; ist < M; ++ist) {
            const std::size_t ind = L.station_to_node[ist];
            if (ind == 0 || ind > ANn.rows()) continue;
            for (std::size_t k = 0; k < R; ++k) AN(ist, k) = ANn(ind - 1, k);
        }
    }

    // MATLAB: a Petri net's Place rows are the token production rates,
    // AN(ist, k) = produced(:, pp, k)' * x, from sn_pn_firing_rates(sn, TN, true).
    bool any_place = false;
    for (std::size_t a = 0; a < L.nodes.size() && !any_place; ++a)
        any_place = L.nodes[a].nodetype == qn::NodeType::Place;
    if (any_place) {
        const api::SnPnFiringRates fr = api::sn_pn_firing_rates(L, TN, true);
        if (!fr.x.empty()) {
            for (std::size_t pp = 0; pp < fr.place_nodes.size(); ++pp) {
                const std::size_t ist = L.nodes[fr.place_nodes[pp] - 1].station;
                if (ist == 0) continue;
                for (std::size_t k = 0; k < R; ++k) {
                    double acc = 0.0;
                    for (std::size_t mm = 0; mm < fr.x.size(); ++mm) {
                        const std::size_t col = pp * fr.nclasses + k;
                        if (mm < fr.produced.size() && col < fr.produced[mm].size())
                            acc += fr.produced[mm][col] * fr.x[mm];
                    }
                    AN(ist - 1, k) = num_traits<T>::from_double(acc);
                }
            }
        }
    }
    return AN;
}

/**
 * Overwrite the routing-derived arrival rates with those an analyzer supplied (`MvaSolution::AN`, NaN = not set),
 * as runAnalyzer.m does for the open retrieval analyzers: their fetches are booked to the read class, which sn.rt
 * does not route from the Cache, so the routing pass alone leaves a fetch station fed by the Cache at zero.
 */
template <class T>
void apply_analyzer_arvr(Matrix<T>& AN, const Matrix<T>& supplied) {
    if (supplied.rows() != AN.rows() || supplied.cols() != AN.cols()) return;
    for (std::size_t i = 0; i < AN.rows(); ++i)
        for (std::size_t k = 0; k < AN.cols(); ++k)
            if (!std::isnan(num_traits<T>::to_double(supplied(i, k)))) AN(i, k) = supplied(i, k);
}

/**
 * The reference's full signature `sn_get_arvr_from_tput(sn, TN, TH)`: with an
 * empty TN or TH the routing pass is skipped and AN is empty (`AN = []`), after
 * which only the fork-join override can still fill it.
 */
template <class T>
Matrix<T> sn_get_arvr_from_tput(const qn::NetworkStruct<T>& L, const Matrix<T>& TN,
                                const Matrix<T>& TH) {
    if (TH.rows() == 0 || TN.rows() == 0) {
        Matrix<T> AN;
        if (!L.fj.empty()) {
            const std::size_t M = L.nstations, R = L.nclasses;
            const Matrix<T> ANn = api::sn_get_node_arvr_from_tput(L, TN, AN);
            if (ANn.rows() > 0) {
                AN = Matrix<T>(M, R, num_traits<T>::from_int(0));
                for (std::size_t ist = 0; ist < M; ++ist) {
                    const std::size_t ind = L.station_to_node[ist];
                    if (ind == 0 || ind > ANn.rows()) continue;
                    for (std::size_t k = 0; k < R; ++k) AN(ist, k) = ANn(ind - 1, k);
                }
            }
        }
        return AN;
    }
    return sn_get_arvr_from_tput(L, TN);
}

/**
 * Which metric is being filtered. `@@MNetwork/getAvgHandles.m` disables a metric
 * handle per KIND, not per station, and `filterMetric` turns a disabled handle
 * into a zero -- so the kind is what decides which rows survive:
 *
 *   Q, R, W   disabled at a Source and at a Sink
 *   U         disabled at a Source, a Sink, a Fork AND A JOIN -- a Join is an
 *             infinite server whose "utilization" would just restate its queue
 *             length, and the reference declines to report it
 *   T, A      never disabled by station kind, only by an undefined service
 *
 * Every kind is additionally disabled where the class has no service defined.
 */
enum class MetricKind { QLen, Util, RespT, ResidT, Tput, ArvR };

/**
 * Port of `filterMetric`: what `@@NetworkSolver/getAvg` does between the
 * analyzer and the caller.
 *
 * `zero_mask` carries the RN < 10 FineTol test the queue length and the
 * utilization take and the other metrics do not.
 */
template <class T>
Matrix<T> filter_metric(const qn::NetworkStruct<T>& L, const Matrix<T>& metric, MetricKind kind,
                        const std::vector<std::vector<bool>>* zero_mask) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t M = L.nstations, K = L.nclasses;
    // the fork-join, cache and spawn-fed exemptions from the reachability test
    // below: those three constructs are exactly the ones whose visit equations
    // do not describe how a job actually reaches a station (a Join is entered by
    // the parent class, which has no routing visit there), so a metric the
    // analyzer reports as positive is trusted over the visit ratio
    // ... and the STOCHASTIC PETRI NET, the fourth such construct and for the
    // same reason: where a token sits is the MARKING, and a Place is reached by
    // a transition firing rather than by a routing visit, so `sn.visits` is
    // identically zero over every Place. Without the exemption this loop erased
    // the whole table an analyzer had just computed -- `spnlp2.upper` on a
    // fork-join net reported four zeros in place of the token bounds, and
    // `r.QN >= tokens` then failed against a row the bound had got right.
    bool has_fj = false, has_cache = false, has_spn = false;
    for (const qn::NodeDef& nd : L.nodes) {
        if (nd.nodetype == qn::NodeType::Fork || nd.nodetype == qn::NodeType::Join) has_fj = true;
        if (nd.nodetype == qn::NodeType::Cache) has_cache = true;
        if (nd.nodetype == qn::NodeType::Transition) has_spn = true;
    }
    // The Tput/ArvR HANDLE is disabled iff `~isServiceDefined && ~isCacheClass`
    // (getAvgHandles.m): a service-undefined pair keeps its throughput only when
    // the class is a cache hit/miss class -- NOT for fork-join. The fork-join
    // exemption belongs to the reachability test (part 2 below), not here.
    std::vector<bool> is_cache_class(K, false);
    for (const auto& kv : L.nodeparam) {
        const qn::CacheParam<T>& cp = kv.second;
        for (std::size_t r = 0; r < cp.hitclass.size(); ++r) {
            if (cp.hitclass[r] != 0 && cp.hitclass[r] <= K) is_cache_class[cp.hitclass[r] - 1] = true;
            if (r < cp.missclass.size() && cp.missclass[r] != 0 && cp.missclass[r] <= K)
                is_cache_class[cp.missclass[r] - 1] = true;
        }
    }

    Matrix<T> out(M, K, zero);
    for (std::size_t i = 0; i < M; ++i) {
        const qn::NodeType nt = L.stations[i].nodetype;
        const bool src_or_sink = (nt == qn::NodeType::Source || nt == qn::NodeType::Sink);
        bool kind_disabled = false;
        switch (kind) {
            case MetricKind::QLen:
            case MetricKind::RespT:
            case MetricKind::ResidT:
                kind_disabled = src_or_sink;
                break;
            case MetricKind::Util:
                kind_disabled = src_or_sink || nt == qn::NodeType::Fork || nt == qn::NodeType::Join;
                break;
            case MetricKind::Tput:
            case MetricKind::ArvR:
                kind_disabled = false;
                break;
        }
        if (kind_disabled) continue;
        // `hasServiceTunnel`, the wrapper this port was missing. Every metric in
        // `getAvgHandles.m` gates its service test on `if ~hasServiceTunnel(ist)`
        // -- a station whose SERVER is a ServiceTunnel is never disabled for
        // having no service law, only by the kind-specific rules just above
        // (which already match, arm for arm).
        //
        // Those stations are Source, Fork, Join and an ORDINARY Place. A Place is
        // the one that has to be decided rather than looked up: `installQueueServer`
        // REPLACES the tunnel on a queueing Place, so `hasServiceTunnel` is false
        // there, and this struct carries no queueing flag. It is recovered the way
        // MATLAB defines it, PER STATION: an ordinary Place has a law for no class
        // at all, a queueing one has a real server. Deciding it per class instead
        // would keep a queueing Place's explicitly Disabled class, which MATLAB
        // disables.
        //
        // The Place arm is what made a pure Petri net print an EMPTY AvgTable:
        // a non-queueing Place has NaN rates, which is `disabled` here, so every
        // metric was zeroed and the printer drops an all-zero row -- while MATLAB
        // reports e.g. P1 QLen 0.25966 on spn_basic_open. Source and Join change
        // little in practice (a Source's ungenerated class and a Join both compute
        // 0 or are already kept), but they are MATLAB's rule and are encoded here
        // rather than left to coincidence.
        bool service_tunnel = (nt == qn::NodeType::Source || nt == qn::NodeType::Fork ||
                               nt == qn::NodeType::Join);
        if (nt == qn::NodeType::Place) {
            service_tunnel = true;
            for (std::size_t k = 0; k < K && k < L.service[i].size(); ++k)
                if (!L.service[i][k].disabled) { service_tunnel = false; break; }
        }
        for (std::size_t k = 0; k < K; ++k) {
            if (!L.disabled[i][k] || service_tunnel) {
                out(i, k) = metric(i, k);
            } else if (is_cache_class[k] &&
                       (kind == MetricKind::Tput || kind == MetricKind::ArvR)) {
                // a cache over-routing sends a hit/miss class through a station
                // that never serves it (a pass-through); its Tput/ArvR handle is
                // not disabled, so the reported flow is kept
                out(i, k) = metric(i, k);
            }
        }
    }
    if (zero_mask)
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t k = 0; k < K; ++k)
                if ((*zero_mask)[i][k]) out(i, k) = zero;
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k)
            if (num_traits<T>::to_double(out(i, k)) < GlobalConstants::FineTol) out(i, k) = zero;
    // a class with no visit at a station holds nothing there
    for (std::size_t k = 0; k < K; ++k) {
        std::size_t c = L.nchains;
        for (std::size_t cc = 0; cc < L.nchains; ++cc)
            if (L.chains[cc][k]) c = cc;
        if (c == L.nchains) continue;
        for (std::size_t i = 0; i < M; ++i) {
            if (L.visits[c](L.stateful_of_station(i + 1) - 1, k) != zero) continue;
            if ((has_fj || has_cache || has_spn) &&
                num_traits<T>::to_double(metric(i, k)) > GlobalConstants::FineTol)
                continue;
            out(i, k) = zero;
        }
    }
    return out;
}

/**
 * The saturated open-station rule of `@@NetworkSolver/getAvg.m:221-308`.
 *
 * A finite-server queueing station whose open-class offered load
 * `rho = sum_r TN(i,r) / (c * lldpeak * rate(i,r))` reaches 1 is saturated:
 * its utilization is reported normalized to a station total of 1.0 and the
 * open classes' queue length and response time as Inf. Throughput is NOT
 * rescaled -- the offered rate is what the reference reports.
 *
 * IT LIVES HERE, NEXT TO `filter_metric`, BECAUSE EVERY SOLVER OWES IT. The
 * reference applies it once in `getAvg.m`, above the analyzer, so MVA, NC and
 * MAM all report a saturated station the same way. Keeping a private copy in
 * the MVA runner is what let SolverNC report `QLen 3.05, Util 61.8` and
 * SolverMAM the clamped `QLen 9.99e7` for the very same station MVA called
 * Inf (chaos seed 215).
 *
 * CALL IT AFTER `out.WN` IS ASSEMBLED. `getAvg.m` computes the residence times
 * off `RNclass` BEFORE the Inf overwrite, then sets the saturated open cells of
 * ResidT to Inf with the response time (since 2026-11-29); this does the same
 * through `WN`.
 *
 * THE THREE EXCLUSIONS ARE NOT OPTIONAL once the rule is universal, because
 * each names a station whose queue is bounded at any offered load and whose
 * exact answer would otherwise be overwritten with Inf:
 *  - a BINDING BUFFER (`cap`, `classcap`, or a finite capacity region), where
 *    the excess is blocked or lost and `rho` sits exactly on 1;
 *  - RENEGING, where the excess abandons instead of accumulating (the Erlang A
 *    queue length `qsys_erlanga` computes exactly);
 *  - LOAD DEPENDENCE, where the nominal rate understates the server and
 *    `lldpeak` is the peak multiplier the reference divides by.
 *
 * A CLOSED CHAIN GETS NO CAPACITY AT A SATURATED STATION (chaos I21, I22;
 * decided 2026-11-29). The open classes there already offer the whole server,
 * so the station's utilization is split over them alone, and a closed chain
 * visiting it is never served: its TN, UN and AN are 0 everywhere, its
 * population sits at the saturated stations it visits (split by visit ratio),
 * and its RN and WN are Inf there and 0 elsewhere. `AN`/`WN` are optional so a
 * caller that assembles them later can still pass null.
 *
 * Only an OPEN class's `classcap` counts as a binding buffer: a closed class's
 * is its chain population at every station, which used to skip every mixed
 * model.
 *
 * Skipped under exact arithmetic, where infinity is not representable.
 */
template <class T>
bool cap_unstable_open_stations(const qn::NetworkStruct<T>& L, Matrix<T>& QN, Matrix<T>& UN,
                                Matrix<T>& RN, Matrix<T>& TN, Matrix<T>* AN = nullptr,
                                Matrix<T>* WN = nullptr) {
    if constexpr (!num_traits<T>::has_transcendental) {
        (void)L; (void)QN; (void)UN; (void)RN; (void)TN; (void)AN; (void)WN;
        return false;
    } else {
        const std::size_t M = L.nstations, K = L.nclasses;
        bool any_open = false;
        for (std::size_t r = 0; r < K; ++r)
            if (std::isinf(L.classes[r].population)) any_open = true;
        if (!any_open) return false;

        const double dinf = std::numeric_limits<double>::infinity();
        bool any_unstable = false;
        std::vector<bool> sat(M, false);
        for (std::size_t i = 0; i < M; ++i) {
            const double c = num_traits<T>::to_double(L.stations[i].nservers);
            const qn::NodeType nt = L.stations[i].nodetype;
            const qn::SchedStrategy sch = L.stations[i].sched;
            if (!std::isfinite(c) || c <= 0.0) continue;  // delay / infinite server
            if (nt == qn::NodeType::Source || nt == qn::NodeType::Sink) continue;
            if (sch == qn::SchedStrategy::INF || sch == qn::SchedStrategy::EXT) continue;
            // AN ORDER-INDEPENDENT STATION IS NOT JUDGED BY sn.rates (getAvg.m).
            // Its rate is the whole function mu(n); sn.rates holds only the
            // single-job rate mu([r]), so T/(c*rate) calls an OI M/M/3
            // (mu(n) = min(|n|,3), one nominal server) saturated at a load of 2.
            // Whoever solved the station decided its stability from mu itself
            // (the analytical OI route reports Inf there; CTMC/LDES cap it with
            // a buffer).
            // A MATCHING (FCFM) station has no server at all: a job leaves when a
            // compatible arrival matches it, so T/(c*rate) is meaningless there
            // and its stability is NCond, which the matching route decides
            // itself (getAvg.m, NetworkSolver.java).
            if (sch == qn::SchedStrategy::OI || sch == qn::SchedStrategy::PAS ||
                sch == qn::SchedStrategy::FCFM)
                continue;

            bool bounded = (i < L.cap.size() && std::isfinite(L.cap[i]));
            if (!bounded && i < L.classcap.size())
                for (std::size_t r = 0; r < L.classcap[i].size() && r < K; ++r)
                    if (std::isinf(L.classes[r].population) && std::isfinite(L.classcap[i][r])) {
                        bounded = true;
                        break;
                    }
            if (!bounded)
                for (const auto& rg : L.regions)
                    if (i < rg.members.size() && rg.members[i]) { bounded = true; break; }
            if (bounded) continue;

            bool reneges = false;
            for (lang::ImpatienceType it : L.stations[i].impatience)
                if (it == lang::ImpatienceType::RENEGING) { reneges = true; break; }
            if (reneges) continue;

            double lldpeak = 1.0;
            for (const T& v : L.stations[i].lldscaling) {
                const double d = num_traits<T>::to_double(v);
                if (std::isfinite(d) && d > 0.0 && d > lldpeak) lldpeak = d;
            }

            std::vector<double> rho(K, 0.0);
            double rho_open = 0.0, rho_tot = 0.0;
            for (std::size_t r = 0; r < K; ++r) {
                const double rate = num_traits<T>::to_double(L.rates(i, r));
                const double tp = num_traits<T>::to_double(TN(i, r));
                if (rate > 0.0 && tp > 0.0) rho[r] = tp / (c * lldpeak * rate);
                rho_tot += rho[r];
                if (std::isinf(L.classes[r].population)) rho_open += rho[r];
            }
            if (rho_open < 1.0 || rho_tot <= 0.0) continue;
            any_unstable = true;
            sat[i] = true;
            for (std::size_t r = 0; r < K; ++r) {
                const bool open = std::isinf(L.classes[r].population);
                UN(i, r) = num_traits<T>::from_double(open ? rho[r] / rho_open : 0.0);
                if (open && rho[r] > 0.0) {
                    QN(i, r) = num_traits<T>::from_double(dinf);
                    RN(i, r) = num_traits<T>::from_double(dinf);
                    // Residence time too (2026-11-29): the pre-saturation RN*V
                    // was whatever iterate the analyzer stopped on.
                    if (WN && WN->rows() > i && WN->cols() > r)
                        (*WN)(i, r) = num_traits<T>::from_double(dinf);
                }
            }
        }
        if (!any_unstable) return false;
        for (std::size_t ch = 0; ch < L.nchains; ++ch) {
            std::vector<std::size_t> inchain;
            bool open = false;
            double pop = 0.0;
            for (std::size_t r = 0; r < K; ++r) {
                if (!L.chains[ch][r]) continue;
                inchain.push_back(r);
                if (std::isinf(L.classes[r].population)) open = true;
                else pop += L.classes[r].population;
            }
            if (open || inchain.empty()) continue;
            std::vector<std::vector<double>> vsat(M, std::vector<double>(inchain.size(), 0.0));
            double vtot = 0.0;
            for (std::size_t i = 0; i < M; ++i) {
                if (!sat[i]) continue;
                for (std::size_t k = 0; k < inchain.size(); ++k) {
                    vsat[i][k] = num_traits<T>::to_double(
                        L.visits[ch](L.stateful_of_station(i + 1) - 1, inchain[k]));
                    vtot += vsat[i][k];
                }
            }
            if (!(vtot > 0.0)) continue;
            const T zero = num_traits<T>::from_double(0.0);
            for (std::size_t i = 0; i < M; ++i)
                for (std::size_t k = 0; k < inchain.size(); ++k) {
                    const std::size_t r = inchain[k];
                    const T t = num_traits<T>::from_double(vsat[i][k] > 0.0 ? dinf : 0.0);
                    TN(i, r) = zero;
                    UN(i, r) = zero;
                    QN(i, r) = num_traits<T>::from_double(pop * vsat[i][k] / vtot);
                    RN(i, r) = t;
                    if (AN && AN->rows() > i && AN->cols() > r) (*AN)(i, r) = zero;
                    if (WN && WN->rows() > i && WN->cols() > r) (*WN)(i, r) = t;
                }
        }
        return true;
    }
}

/** The warning `getAvg.m` raises when cap_unstable_open_stations() fires. */
inline const char* unstable_open_warning() {
    return "The model has unstable queues (utilization >= 1); station utilization is "
           "reported capped at 1.0, queue length and response time as Inf.";
}

/**
 * Port of `SolverMVA.supportsFiniteCapacity` (SolverMVA.m:158-186), the
 * structural capacity gate SolverMVA.supportsModelMethod (SolverMVA.m:143-153)
 * lays on top of the universal feature gate.
 *
 * WHY IT IS SEPARATE FROM `feature_gate`. Finite capacity has no
 * LINE_QN_FEATURE_LIST enumerator: it is a NUMBER on a station, not a
 * construct, so no declared feature set can express it. Without this check a
 * model built with setCapacity is solved as if uncapacitated and returns a
 * WRONG NUMBER instead of a refusal (BUG-39).
 *
 * WHY IT RUNS AFTER THE FEATURE GATE. The reference calls
 * supportsModelMethod@@NetworkSolver first and only tests capacity `if bool`, so
 * a model that fails both is refused by the FEATURE, whose message names the
 * construct to remove. The order is therefore load-bearing, not incidental.
 *
 * THE TWO EXEMPTIONS.
 *  - A BAS model, because solver_mva_analyzer routes it to solver_sqd under
 *    `default` too, so the finite buffers ARE honoured on every MVA path. The
 *    predicate is the api/sn one (single CLASS), not the analyzer's dispatch
 *    test mva_is_bas_model (single CHAIN); see solver_mva.h.
 *  - A single-station M/M/1/K with tail drop under any method but `exact`,
 *    which the mg1k.mgs branch of solver_mva_qsys_analyzer solves. That branch
 *    is an approximation away from scv=1, so `exact` is NOT exempted and must
 *    refuse here. `method` is the RESOLVED method, which is what
 *    runAnalyzerChecks (NetworkSolver.m:184) passes on.
 */
template <class T>
void mva_check_finite_capacity(const qn::NetworkStruct<T>& L, const std::string& method) {
    if (sn_is_bas_model(L)) return;
    if (method != "exact" && sn_is_mm1k_loss(L)) return;
    // The isolated order-independent loss queue is solved EXACTLY (qsys_oi_loss
    // through solver_mva_oi_analyzer) under 'default' and 'exact', the two names
    // the OI route answers (SolverMVA.supportsFiniteCapacity).
    if ((method == "default" || method == "exact") && qn::is_oi_loss(L)) return;
    qn::check_binding_capacity("SolverMVA", L);
}

/**
 * Port of `@@SolverMVA/runAnalyzer.m` for the `lang='matlab'` path: gate, solve,
 * convert, filter.
 *
 * A model with a Fork is solved through the shared fork-join fixed point
 * (fj_driver.h), which drives `mva_dispatch` as its inner solve on the
 * transformed (auxiliary-expanded) model; a model without one runs the dispatch
 * exactly once. The filtering below is common to both paths.
 */
template <class T>
AvgResult<T> solver_mva_run_analyzer(const qn::NetworkStruct<T>& L, const MvaOptions& opt_in,
                            const Matrix<T>& init_sol) {
    // a non-Markovian reneging patience is refused by name for every method, ahead of the method list
    {
        const std::string patWhy = api::sn_patience_refusal(L);
        if (!patWhy.empty()) throw UnsupportedError(ErrorKind{"Structure"}, "SolverMVA: " + patWhy);
    }
    // a closed chain whose (station,class) routing has several closed sets would be
    // normalized over all of them at once; see sn_reducible_chain.h
    {
        const std::string redWhy = api::sn_reducible_chain_refusal(L);
        if (!redWhy.empty()) throw UnsupportedError(ErrorKind{"Structure"}, "SolverMVA: " + redWhy);
    }
    // Port of SolverMVA.supportsBreakdown, read ahead of the method list so the
    // refusal names the construct: a breakdown station is served by the M/G/1
    // breakdown closed form alone, under 'default' or 'exact'.
    {
        const std::string bdWhy = mva_breakdown_reason(L, opt_in.method);
        if (!bdWhy.empty()) throw UnsupportedError(ErrorKind{"Structure"}, "SolverMVA: " + bdWhy);
    }
    check_method(L, opt_in.method);
    // A POLLING station is answered by the station-time analyzer alone; any
    // other shape, method or discipline mix would reach the AMVA core, which
    // has no polling arm and leaves the wait at zero. Port of
    // SolverMVA.supportsPolling, read ahead of the feature gate as the
    // reference's supportsModelMethod does.
    {
        const std::string pollWhy = polling_reason(L, opt_in.method);
        if (!pollWhy.empty()) throw UnsupportedError(ErrorKind{"Structure"}, "SolverMVA: " + pollWhy);
    }

    // Finite Capacity Region: MVA does not enforce the aggregate per-region job
    // limit and would otherwise silently return the unconstrained product-form
    // answer. Port of `runAnalyzer.m:21-35`: method 'oqnrc' (or 'default'
    // resolved to it) is the one exception, solved by solver_oqnrc below.
    if (!L.regions.empty() && resolve_method(L, opt_in.method) != "oqnrc")
        throw UnsupportedError(ErrorKind{"Region"},
            "SolverMVA: this model uses a Finite Capacity Region (addRegion), which SolverMVA supports only "
            "through method 'oqnrc' (an open network whose stations all sit in one region). Use SolverCTMC, "
            "SolverSSA, SolverLDES or SolverJMT, or setCapacity for a single-station limit.");

    // resolveMethod (SolverMVA.resolveMethod) computes the bursty default->rqna
    // upgrade only for the feature gate; the reference never writes it back to
    // options. The substitution itself lives in mva_dispatch's terminal
    // ordinary-QN branch, so the structural special cases (e.g. a 3-node
    // MAP/M/1, a G/M/1 the qsys analyzer solves) keep method='default' rather
    // than being forced into rqna and refused.
    // runAnalyzerChecks' universal feature gate, AFTER the method gate so the
    // specific message wins wherever one exists. Gated on `L`, before fj_mmt
    // rewrites the Fork into a Router that MVA does not declare.
    // The resolved method is passed so that a `default` -> `rqna` refusal names
    // rqna, which is NetworkSolver.m:184-190's second message form: rqna's set
    // withdraws ClosedClass, and nothing the user typed mentions rqna.
    const std::string rm = resolve_method(L, opt_in.method);
    // The MODEL-aware overload, because one grant in getMethodFeatureSet reads
    // the model: every method but 'exact' carries FiniteCapacity on a
    // single-station M/M/1/K with tail drop, the shape mva_dispatch answers
    // under any name. `mva_check_finite_capacity` below is the same rule as a
    // structural refusal, and the two must agree.
    qn::feature_gate("SolverMVA", qn::mva_feature_set(rm, L), L, opt_in.method, rm);
    mva_check_finite_capacity(L, rm);
    const MvaOptions& opt = opt_in;

    MvaSolution<T> s;
    std::string actualmethod, warning;
    // The integrated cacheqn analyzer returns a refreshed struct whose routing
    // carries the actual hit/miss probabilities; ArvR and ResidT are read from
    // it. Empty for every other model, in which case the base struct is used.
    std::shared_ptr<qn::NetworkStruct<T>> refreshed;
    // What a cache branch measured; see AvgResult::cache. Left empty on the
    // fork-join path, whose inner solves are of a TRANSFORMED network.
    solvers::CacheMetrics<T> cache;
    // SolverMVA.supportsExactness on the USER model: a fork-join has no product form, so 'exact' is refused
    // before the transform below hides the fork from the inner solve. OI/PAS stations are exempt, as in the reference.
    if (opt.method == "exact" && L.has_fork() && !L.has_product_form()) {
        bool oi = false;
        for (const qn::Station<T>& st : L.stations)
            if (st.sched == qn::SchedStrategy::OI || st.sched == qn::SchedStrategy::PAS) oi = true;
        if (!oi)
            throw UnsupportedError(ErrorKind{"Structure"},
                "SolverMVA: method 'exact' requires a product-form solution; use 'mva' for the "
                "approximation based on the exact MVA algorithm");
    }
    if (rm == "oqnrc") {
        s = solver_oqnrc(L, opt);
        actualmethod = "oqnrc";
    } else if (L.has_fork()) {
        // The transform turns the fork into a router, the join into a delay and
        // the branches into auxiliary open classes; the driver iterates the
        // auxiliary arrival rates to their fixed point and merges the auxiliary
        // columns back before returning. `mva_dispatch` sees a plain mixed
        // network, so its own fork checks never fire.
        FjMmt<T> tr = fj_fork_join_transform(L, opt.fork_join);
        std::vector<T> lam(tr.V.classes.size() + 1,
                           num_traits<T>::from_double(GlobalConstants::FineTol));
        MvaOptions inner = opt;
        inner.base_has_fork = true;  // the transform removes the fork; see MvaOptions
        std::string am, wn, fjw;
        s = fj_fixed_point(L, tr, lam, opt, [&inner, &am, &wn](qn::NetworkStruct<T>& V) {
            const DispatchResult<T> d = mva_dispatch(V, inner, Matrix<T>());
            am = d.actualmethod;
            // the last inner solve is the one the returned metrics came from
            wn = d.warning;
            return d.sol;
        }, &fjw);
        actualmethod = am;
        warning = wn;
        if (!fjw.empty()) warning = warning.empty() ? fjw : warning + " " + fjw;
    } else {
        const DispatchResult<T> dr = mva_dispatch(L, opt, init_sol);
        s = dr.sol;
        actualmethod = dr.actualmethod;
        warning = dr.warning;
        refreshed = dr.refreshed_struct;
        cache = dr.cache;
    }
    // Values (not topology) for ArvR/ResidT come from the refreshed struct when
    // the cacheqn analyzer supplied one; filter_metric still keys on the base L
    // so its cache pass-through masking is unaffected by the ClassSwitch relabel.
    const qn::NetworkStruct<T>& refL = refreshed ? *refreshed : L;

    const std::size_t M = L.nstations, K = L.nclasses;
    std::vector<std::vector<bool>> mask(M, std::vector<bool>(K, false));
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k)
            mask[i][k] = num_traits<T>::to_double(s.R(i, k)) < 10.0 * GlobalConstants::FineTol;

    // `getAvg` zeroes the arrival rate at a Source explicitly: a Source is not
    // fed by anything, and the routing would otherwise report whatever the
    // stochastic complement carries back into it.
    std::vector<std::vector<bool>> srcmask(M, std::vector<bool>(K, false));
    for (std::size_t i = 0; i < M; ++i)
        if (L.stations[i].nodetype == qn::NodeType::Source)
            for (std::size_t k = 0; k < K; ++k) srcmask[i][k] = true;

    AvgResult<T> out;
    // Carried, not consumed and dropped: the node table needs the same visits
    // the station table just used, or the two disagree on the cache columns.
    out.refreshed_struct = refreshed;
    // The cache answer a cache branch measured. Empty on every other model, and
    // on the fork-join path, whose inner solves are of a TRANSFORMED network.
    out.cache = cache;
    out.QN = filter_metric(L, s.Q, MetricKind::QLen, &mask);
    out.UN = filter_metric(L, s.U, MetricKind::Util, &mask);
    out.RN = filter_metric(L, s.R, MetricKind::RespT, nullptr);
    out.TN = filter_metric(L, s.Tp, MetricKind::Tput, nullptr);
    // Both ArvR and ResidT come from the refreshed struct when the cacheqn
    // analyzer supplied one: its cache self-switch is normalized at the ACTUAL
    // hit/miss split, so the visits back the carried rate without the over-route
    // inflation. filter_metric still keys on the base L for its topology masking.
    out.WN = filter_metric(L, sn_get_residt_from_respt(refL, out.RN), MetricKind::ResidT, nullptr);
    out.AN = filter_metric(L, sn_get_arvr_from_tput(refL, out.TN), MetricKind::ArvR, &srcmask);
    apply_analyzer_arvr(out.AN, s.AN);

    // The saturated open-station rule, applied AFTER out.WN, exactly as
    // getAvg.m orders it; it sets the saturated open cells of WN to Inf.
    if (cap_unstable_open_stations(L, out.QN, out.UN, out.RN, out.TN, &out.AN, &out.WN)) {
        if (!warning.empty()) warning += " ";
        warning += unstable_open_warning();
    }

    out.CN = s.C;
    out.XN = s.X;
    out.method = opt.method;
    out.actualmethod = actualmethod;
    // Immediate feedback is APPROXIMATED, not refused: a fed-back job holds its
    // server, and mean-value analysis has no way to express that, so the visit
    // it makes is counted as an ordinary re-entry. The reference warns and
    // solves (`runAnalyzer.m:26-27`); refusing here would reject a model MATLAB
    // and the JAR both answer. Appended rather than assigned, so a warning the
    // dispatch already raised is not swallowed by this one.
    if (L.has_immediate_feedback()) {
        if (!warning.empty()) warning += " ";
        warning +=
            "SolverMVA does not handle immediate feedback (immfeed); the solver will treat "
            "self-loops as class-switching with re-queueing.";
    }
    // Verbatim: a user must be able to match it against the reference output.
    out.warning = warning;
    out.iter = s.iter;
    out.converged = s.converged;
    out.fj = s.fj;  // fork-join section metrics, see getAvgFJ
    out.QNfcr = s.QNfcr;  // region row, solver_oqnrc only
    out.TNfcr = s.TNfcr;
    out.RNfcr = s.RNfcr;
    out.DropRateNfcr = s.DropRateNfcr;
    return out;
}

}  // namespace mva
}  // namespace line

#endif  // LINE_SOLVERS_MVA_SOLVER_MVA_RUNNER_H
