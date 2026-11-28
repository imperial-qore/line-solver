/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_SSA_SSA_TSTEP_H
#define LINE_SOLVERS_SSA_SSA_TSTEP_H

/**
 * @file
 * Port of `solver_ssa_analyzer_tstep.m` and `ssa_tstep_refusal.m`: SolverSSA
 * method `tstep`, the fixed-increment (time-stepped) approximate simulation of
 * a Markovian queueing network.
 *
 * Reference: T. Wang, Y. Song and L. J. Hong, "Fast approximation to
 * discrete-event simulation of Markovian queueing networks", Proc. 2023 Winter
 * Simulation Conference, pp. 3613-3624 (WanSH23), Algorithm 1.
 *
 * The horizon is cut into steps of length h and the per-(station, class) job
 * counts are advanced once per step from the events of that step, ignoring
 * their order. Arrivals (external and routed) are pushed to the END of the
 * step, so a job that arrives in a step is not served before the next one:
 *
 *   - Delay (INF): d ~ Bin(n, 1-exp(-mu h)).
 *   - single-class FCFS/SIRO/PS station with c servers: b = min(n,c),
 *     m1 ~ Bin(b, p1), m2 ~ Bin(min(m1, n-b), p2), d = m1 + m2, with
 *     p1 = 1-exp(-x), p2 = (1-exp(-x)(1+x))/(1-exp(-x)), x = mu h.
 *   - multiclass PS (extension, not in the paper): the PS share is frozen over
 *     the step, d_r ~ Bin(n_r, 1-exp(-mu_r min(n,c)/n h)).
 *   - Source: a_r ~ Poisson(lambda_r h).
 *
 * Departures and arrivals are routed by one multinomial draw per (station,
 * class) over `sn_rt_stations` (Router/ClassSwitch nodes and class switching
 * folded in), drawn as a sequence of conditional binomials; mass routed to the
 * Source column leaves the network. Counts never go negative and closed
 * populations are conserved exactly.
 *
 * Estimators: QN is the mean of the counts at the step starts after warmup,
 * TN departures per unit time, UN = QN at a Delay and TN/(mu c) elsewhere,
 * RN = QN/TN, XN = TN at the reference station, CN = N/XN. The method is an
 * APPROXIMATION with an O(h) bias (Theorem 1 of the paper); it records no
 * sample path, so `solver_ssa` serves only the steady-state averages and the
 * sample/transient entries refuse it.
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <string>
#include <vector>

#include "line/api/sn/sn_rt_stations.h"
#include "line/lang/qn/feature_set.h"
#include "line/lang/qn/network_struct.h"
#include "line/lang/qn/solver_feature_sets.h"
#include "line/lang/qn/state_events.h"
#include "line/solvers/ctmc/solver_ctmc_analyzer.h"
#include "line/solvers/ssa/ssa_types.h"
#include "line/util/error.h"

namespace line {
namespace ssa {

/**
 * `ssa_tstep_refusal.m`: the structural rules of `tstep` that
 * `qn::ssa_tstep_feature_set` cannot express. Empty when the model is accepted,
 * else the reason. The method keeps only per-(station, class) counts, so an
 * FCFS or SIRO station must serve at most one class; every station other than a
 * Source must be INF, PS, FCFS or SIRO; every visited (station, class) needs
 * exponential service (one phase) with a finite positive rate; FCFS, SIRO and PS
 * stations need a finite server count.
 */
inline std::string ssa_tstep_refusal(const qn::NetworkStruct<double>& sn) {
    using SS = lang::SchedStrategy;
    const std::size_t M = sn.nstations, K = sn.nclasses;
    const api::SnRtStations<double> rs = api::sn_rt_stations(sn);
    for (std::size_t ist = 0; ist < M; ++ist) {
        const std::size_t ind = sn.station_to_node[ist];
        const qn::NodeDef& nd = sn.nodes[ind - 1];
        if (nd.nodetype == qn::NodeType::Source) continue;
        std::vector<std::size_t> active;
        for (std::size_t r = 0; r < K; ++r)
            if (rs.Vst.rows() > ist && rs.Vst.cols() > r && rs.Vst(ist, r) > 0.0) active.push_back(r);
        // The engine knows Delay, PS, FCFS and SIRO only; refuse the rest here
        // too, so a direct call that skipped the feature-set gate cannot misread them.
        const SS sched = sn.stations[ist].sched;
        if (!(sched == SS::INF || sched == SS::PS || sched == SS::FCFS || sched == SS::SIRO))
            return std::string("The 'tstep' method supports INF, PS, FCFS and SIRO stations only; station ") +
                   nd.name + " uses " + lang::sched_to_text(sched) + ".";
        for (std::size_t r : active) {
            // Non-exponential service. MATLAB's sn.phases gives a non-Markovian
            // law the order of its Erlang conversion, while phases_of answers 1
            // for it (network_struct.h), so such a law is refused explicitly.
            const lang::Distrib<double>& law = sn.service[ist][r];
            const std::size_t nph = sn.phases_of(ist + 1, r + 1);
            if (nph > 1)
                return "The 'tstep' method needs exponential service; station " + nd.name + ", class " +
                       sn.classes[r].name + " has a " + std::to_string(nph) + "-phase distribution.";
            if (!law.disabled && !lang::process_is_markovian(law.type))
                return "The 'tstep' method needs exponential service; station " + nd.name + ", class " +
                       sn.classes[r].name + " has a non-Markovian " + lang::process_to_text(law.type) +
                       " distribution.";
            const double rate = sn.rates(ist, r);
            if (!(std::isfinite(rate) && rate > 0.0))
                return "The 'tstep' method needs a finite positive exponential rate for every visited "
                       "station and class; station " + nd.name + ", class " + sn.classes[r].name +
                       " has " + std::to_string(rate) + ".";
        }
        if (sched == SS::FCFS || sched == SS::SIRO) {
            if (active.size() > 1)
                return std::string("The 'tstep' method keeps per-class job counts only, so a ") +
                       (sched == SS::FCFS ? "FCFS" : "SIRO") + " station must serve a single class; station " +
                       nd.name + " serves " + std::to_string(active.size()) +
                       " classes. Use PS or another SSA method.";
            if (!std::isfinite(sn.stations[ist].nservers))
                return "The 'tstep' method needs a finite server count at station " + nd.name + ".";
        } else if (sched == SS::PS) {
            if (!std::isfinite(sn.stations[ist].nservers))
                return "The 'tstep' method needs a finite server count at station " + nd.name + ".";
        }
    }
    return std::string();
}

/** The two gates of `SolverSSA.supportsModelMethod` for 'tstep': the feature set, then the refusal. */
inline void ssa_tstep_check(const qn::NetworkStruct<double>& sn) {
    const auto support = qn::feature_set_supports(
        "SolverSSA(method='tstep')", qn::ssa_tstep_feature_set(), qn::used_lang_features(sn));
    if (!support.ok) throw qn::feature_refusal(support);
    const std::string why = ssa_tstep_refusal(sn);
    if (!why.empty()) throw UnsupportedError(ErrorKind{"Structure"}, why);
}

/**
 * `ssa_tstep_default_step`: min(0.1, 1/sqrt(cmax ln cmax)) / mumax, with mumax
 * the largest per-server rate over the active non-Source pairs and cmax the
 * largest finite server count of a non-Delay station (the paper's
 * h = 1/sqrt(m log m) in units of the mean service time, capped at a tenth of
 * the fastest service time). 0.1 when nothing is active.
 */
inline double ssa_tstep_default_step(const std::vector<double>& active_rates,
                                     const std::vector<double>& queue_servers) {
    if (active_rates.empty()) return 0.1;
    const double mumax = *std::max_element(active_rates.begin(), active_rates.end());
    double cmax = 1.0;
    for (double c : queue_servers)
        if (std::isfinite(c)) cmax = std::max(cmax, c);
    const double scale = cmax > 1.0 ? std::min(0.1, 1.0 / std::sqrt(cmax * std::log(cmax))) : 0.1;
    return scale / mumax;
}

/** What the engine reports beside the metric table: the step it used and the step count. */
struct TstepInfo {
    double h = 0.0;
    std::size_t nsteps = 0;
};

/**
 * `solver_ssa_analyzer_tstep.m`. `opt.warmupfrac` is read as resolved
 * (`solver_ssa_engine` resolves it through `ssa_resolve_warmupfrac`; an unset
 * value reached directly reads as 0), `opt.samples` is the step count and
 * `opt.timestep` the step (negative = the default step).
 */
inline SsaSolution solver_ssa_analyzer_tstep(const qn::NetworkStruct<double>& sn, const SsaOptions& opt,
                                             TstepInfo* info = nullptr) {
    using SS = lang::SchedStrategy;
    ssa_tstep_check(sn);

    const std::size_t M = sn.nstations, K = sn.nclasses, MK = M * K;
    const api::SnRtStations<double> rs = api::sn_rt_stations(sn);
    const Matrix<double>& P = rs.rtst;

    std::vector<bool> isSrc(M, false);
    std::vector<double> c(M, 1.0);
    for (std::size_t ist = 0; ist < M; ++ist) {
        isSrc[ist] = sn.nodes[sn.station_to_node[ist] - 1].nodetype == qn::NodeType::Source;
        c[ist] = sn.stations[ist].nservers;
    }
    // mu(ist,r): 0 at an unvisited pair; a Source keeps its arrival rate
    std::vector<double> mu(MK, 0.0);
    std::vector<bool> active(MK, false);
    for (std::size_t ist = 0; ist < M; ++ist)
        for (std::size_t r = 0; r < K; ++r) {
            const double rate = sn.rates(ist, r);
            const double m = std::isfinite(rate) ? rate : 0.0;
            const bool visited = rs.Vst.rows() > ist && rs.Vst.cols() > r && rs.Vst(ist, r) > 0.0;
            active[ist * K + r] = visited && !isSrc[ist];
            mu[ist * K + r] = (isSrc[ist] || active[ist * K + r]) ? m : 0.0;
        }

    // ---- station kinds ----
    enum Kind { KSRC, KINF, KALG1, KPS };
    std::vector<Kind> kind(M, KSRC);
    for (std::size_t ist = 0; ist < M; ++ist) {
        if (isSrc[ist]) continue;
        std::size_t na = 0;
        for (std::size_t r = 0; r < K; ++r) na += active[ist * K + r] ? 1 : 0;
        if (sn.stations[ist].sched == SS::INF) kind[ist] = KINF;
        else if (na <= 1) kind[ist] = KALG1;  // FCFS, SIRO or PS serving one class
        else kind[ist] = KPS;                  // PS serving several classes
    }

    // ---- time step ----
    double h;
    if (opt.timestep < 0.0 && !std::isnan(opt.timestep)) {
        std::vector<double> rates, qservers;
        for (std::size_t ist = 0; ist < M; ++ist) {
            if (isSrc[ist]) continue;
            for (std::size_t r = 0; r < K; ++r)
                if (active[ist * K + r]) rates.push_back(mu[ist * K + r]);
            if (kind[ist] != KINF) qservers.push_back(c[ist]);
        }
        h = ssa_tstep_default_step(rates, qservers);
    } else {
        h = opt.timestep;
        if (!(std::isfinite(h) && h > 0.0))
            throw InputError("options.timestep must be a finite positive scalar for the 'tstep' method.");
    }
    const std::size_t nsteps = std::max<std::size_t>(1, opt.samples);
    const std::size_t nwarm = ssa_warmup_firings(opt.warmupfrac, nsteps);

    // ---- routing rows: destinations and conditional probabilities ----
    // row index ist*K+r as in sn_rt_stations; mass sent to a Source column exits.
    const std::size_t exitIdx = MK;
    struct Row {
        std::size_t st, cl;
        std::vector<std::size_t> dest;
        std::vector<double> qc;  // conditional binomial probabilities
        double mu, p1, p2, lamh;
    };
    std::vector<Row> rows;
    for (std::size_t ist = 0; ist < M; ++ist)
        for (std::size_t r = 0; r < K; ++r) {
            const std::size_t q = ist * K + r;
            const bool srcRow = isSrc[ist] && std::isfinite(sn.rates(ist, r)) && sn.rates(ist, r) > 0.0;
            if (!(active[q] || srcRow)) continue;
            Row row;
            row.st = ist;
            row.cl = r;
            std::vector<double> pj;
            double pex = 0.0;
            bool anyExit = false;
            for (std::size_t j = 0; j < MK; ++j) {
                const double w = (P.rows() > q && P.cols() > j) ? P(q, j) : 0.0;
                if (!(w > 0.0)) continue;
                if (isSrc[j / K]) {
                    pex += w;
                    anyExit = true;
                } else {
                    row.dest.push_back(j);
                    pj.push_back(w);
                }
            }
            if (anyExit) {
                row.dest.push_back(exitIdx);
                pj.push_back(pex);
            }
            double tot = 0.0;
            for (double w : pj) tot += w;
            if (tot > 0.0)
                for (double& w : pj) w /= tot;  // rows of rt are stochastic; guard round-off
            double rem = 1.0;
            row.qc.resize(pj.size());
            for (std::size_t t = 0; t < pj.size(); ++t) {
                row.qc[t] = (t + 1 == pj.size()) ? 1.0 : std::min(1.0, std::max(0.0, pj[t] / rem));
                rem -= pj[t];
            }
            row.mu = mu[q];
            const double x = row.mu * h;
            row.p1 = -std::expm1(-x);
            // P(s>=2 | s>=1) for s ~ Poisson(x): (1 - e^-x (1+x)) / (1 - e^-x)
            row.p2 = x > 0.0 ? std::min(1.0, std::max(0.0, (row.p1 - x * std::exp(-x)) / row.p1)) : 0.0;
            row.lamh = row.mu * h;
            rows.push_back(row);
        }
    const std::size_t nr = rows.size();

    // ---- initial state: the aggregated default state, as ssa_mlmc_problem obtains it ----
    std::vector<long long> Nv(MK, 0);
    {
        qn::NetState<double> init;
        if (!ctmc::analyzer_detail::default_init_state(sn, init))
            throw InputError("SolverSSA(method='tstep'): the model has no valid initial state");
        for (std::size_t ist = 0; ist < M; ++ist) {
            if (isSrc[ist]) continue;
            const std::size_t node = sn.station_to_node[ist];
            const std::size_t isf = sn.stateful_index(node);
            if (isf == 0 || isf > init.local.size()) continue;
            const std::pair<double, std::vector<double>> a = qn::to_marginal_aggr(sn, node, init.local[isf - 1]);
            for (std::size_t r = 0; r < K && r < a.second.size(); ++r)
                Nv[ist * K + r] = static_cast<long long>(std::llround(a.second[r]));
        }
    }

    // ---- main loop ----
    std::mt19937_64 rng(static_cast<std::uint64_t>(opt.seed));
    auto binom = [&rng](long long n, double p) -> long long {
        if (n <= 0 || !(p > 0.0)) return 0;
        if (p >= 1.0) return n;
        std::binomial_distribution<long long> b(n, p);
        return b(rng);
    };
    auto poiss = [&rng](double m) -> long long {
        if (!(m > 0.0)) return 0;
        std::poisson_distribution<long long> p(m);
        return p(rng);
    };
    std::vector<double> Qacc(MK, 0.0), Tacc(nr, 0.0);
    std::vector<long long> d(nr, 0), inflow(MK + 1, 0);
    std::vector<long long> ntot(M, 0);
    for (std::size_t tau = 1; tau <= nsteps; ++tau) {
        const bool record = tau > nwarm;
        if (record)
            for (std::size_t q = 0; q < MK; ++q) Qacc[q] += static_cast<double>(Nv[q]);
        for (std::size_t ist = 0; ist < M; ++ist) {
            long long s = 0;
            for (std::size_t r = 0; r < K; ++r) s += Nv[ist * K + r];
            ntot[ist] = s;
        }
        for (std::size_t q = 0; q < nr; ++q) {
            const Row& row = rows[q];
            const long long n = Nv[row.st * K + row.cl];
            switch (kind[row.st]) {
                case KSRC:
                    d[q] = poiss(row.lamh);
                    break;
                case KINF:
                    d[q] = binom(n, row.p1);
                    break;
                case KALG1: {
                    const double cc = c[row.st];
                    const long long b = static_cast<long long>(std::min(static_cast<double>(n), cc));
                    const long long m1 = binom(b, row.p1);
                    const long long m2 = binom(std::min(m1, n - b), row.p2);
                    d[q] = m1 + m2;
                    break;
                }
                case KPS: {
                    const long long nt = ntot[row.st];
                    double share = 0.0;
                    if (nt > 0) share = std::min(static_cast<double>(nt), c[row.st]) / static_cast<double>(nt);
                    d[q] = binom(n, -std::expm1(-row.mu * share * h));
                    break;
                }
            }
        }
        // route
        std::fill(inflow.begin(), inflow.end(), 0);
        for (std::size_t q = 0; q < nr; ++q) {
            if (record) Tacc[q] += static_cast<double>(d[q]);
            long long rem = d[q];
            const Row& row = rows[q];
            for (std::size_t t = 0; t < row.dest.size() && rem > 0; ++t) {
                const long long x = binom(rem, row.qc[t]);
                inflow[row.dest[t]] += x;
                rem -= x;
            }
        }
        for (std::size_t q = 0; q < nr; ++q)
            if (!isSrc[rows[q].st]) Nv[rows[q].st * K + rows[q].cl] -= d[q];
        for (std::size_t q = 0; q < MK; ++q) Nv[q] += inflow[q];
    }

    // ---- estimators ----
    const std::size_t nobs = nsteps - nwarm;
    const double Ttot = static_cast<double>(nobs) * h;
    SsaSolution out;
    out.method = "tstep";
    out.simulated_time = Ttot;
    out.samples = nsteps;
    out.QN = Matrix<double>(M, K);
    out.UN = Matrix<double>(M, K);
    out.RN = Matrix<double>(M, K);
    out.TN = Matrix<double>(M, K);
    out.PreemptN = Matrix<double>(M, K);
    out.XN.assign(K, 0.0);
    out.CN.assign(K, 0.0);
    for (std::size_t ist = 0; ist < M; ++ist)
        for (std::size_t r = 0; r < K; ++r)
            out.QN(ist, r) = (isSrc[ist] || nobs == 0) ? 0.0 : Qacc[ist * K + r] / static_cast<double>(nobs);
    for (std::size_t q = 0; q < nr; ++q)
        out.TN(rows[q].st, rows[q].cl) = Ttot > 0.0 ? Tacc[q] / Ttot : 0.0;
    for (std::size_t ist = 0; ist < M; ++ist) {
        if (isSrc[ist]) continue;
        for (std::size_t r = 0; r < K; ++r) {
            const double m = mu[ist * K + r];
            if (kind[ist] == KINF) out.UN(ist, r) = out.QN(ist, r);
            else if (m > 0.0) out.UN(ist, r) = out.TN(ist, r) / m / c[ist];
            if (out.TN(ist, r) > 0.0) out.RN(ist, r) = out.QN(ist, r) / out.TN(ist, r);
        }
    }
    for (std::size_t r = 0; r < K; ++r) {
        const std::size_t rs1 = sn.classes[r].refstat;
        if (rs1 >= 1 && rs1 <= M) out.XN[r] = out.TN(rs1 - 1, r);
        if (out.XN[r] > 0.0) out.CN[r] = sn.classes[r].population / out.XN[r];
    }
    // No preemption and no loss: in steady state every departure is a service start.
    out.StartN = out.TN;
    if (info) {
        info->h = h;
        info->nsteps = nsteps;
    }
    return out;
}

}  // namespace ssa
}  // namespace line

#endif  // LINE_SOLVERS_SSA_SSA_TSTEP_H
