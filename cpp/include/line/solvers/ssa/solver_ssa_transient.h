#pragma once

#include "line/solvers/ssa/solver_ssa_serial.h"

namespace line {
namespace ssa {

struct SsaTransientResult {
    std::vector<double> t;
    std::vector<Matrix<double>> Q, U, T;
};

/** Average independently seeded serial paths sampled from the model's initial state. */
inline SsaTransientResult solver_ssa_get_tran_avg(const qn::NetworkStruct<double>& model,
                                                 SsaSerialOptions options, double start,
                                                 double end, std::size_t replications = 8) {
    if (!std::isfinite(start) || !std::isfinite(end) || start < 0 || end <= start || !replications)
        throw InputError("SSA getTranAvg requires 0 <= t0 < t1, a finite horizon, and positive nreplicas");
    if (options.method == "mlmc" || options.method == "ssa.mlmc" ||
        options.method == "tstep" || options.method == "ssa.tstep")
        throw UnsupportedError(ErrorKind{"Method"}, "SSA getTranAvg requires an event-driven method");
    if (tr::has_fork_join(model) || model.has_fluid_places())
        throw UnsupportedError(ErrorKind{"Structure"},
            "SSA getTranAvg requires a serial trajectory without fork-join or fluid places");

    SsaTransientResult result;
    if (std::isfinite(options.timestep) && options.timestep > 0) {
        for (std::size_t p = 0; start + p * options.timestep < end; ++p)
            result.t.push_back(start + p * options.timestep);
    } else {
        for (std::size_t p = 0; p < 100; ++p)
            result.t.push_back(start + (end - start) * (p / 100.0));
    }
    result.t.push_back(end);
    const std::size_t M = model.nstations;
    const std::size_t K = model.nclasses;
    const Matrix<double> zero(M, K, 0.0);
    result.Q.assign(result.t.size(), zero);
    result.U.assign(result.t.size(), zero);
    result.T.assign(result.t.size(), zero);
    options.method = "serial";
    options.warmupfrac = 0;
    options.confint = 0;
    options.transient_horizon = end;
    const double weight = 1.0 / replications;
    const unsigned long seed = options.seed;
    for (std::size_t r = 0; r < replications; ++r) {
        options.seed = (seed + r) & 0xffffffffUL;
        const auto sim = solver_ssa_serial_analyzer(model, options);
        const auto& run = sim.run;
        const auto& sn = sim.solved_sn ? *sim.solved_sn : model;
        if (run.tran_time.empty() || run.tran_time.back() <= end)
            throw InputError("SSA path did not reach the transient horizon. Increase events or the timeout");
        std::vector<std::size_t> states;
        auto epoch = run.tran_time.begin();
        for (double t : result.t) {
            epoch = std::upper_bound(epoch, run.tran_time.end(), t);
            states.push_back(run.tran_state[epoch - run.tran_time.begin()]);
        }

        using lang::SchedStrategy;
        for (std::size_t i = 0; i < M; ++i) {
            const std::size_t sf = sn.stateful_of_station(i + 1);
            if (sf == 0) continue;
            const std::size_t node = sn.node_of_station(i + 1);
            const auto sched = sn.stations[i].sched;
            const double servers = sn.stations[i].nservers;
            const bool sharing = sched == SchedStrategy::PS || sched == SchedStrategy::PSPRIO ||
                sched == SchedStrategy::DPS || sched == SchedStrategy::DPSPRIO ||
                sched == SchedStrategy::GPS || sched == SchedStrategy::GPSPRIO;
            std::vector<std::size_t> ph(K), shift(K);
            std::size_t offset = 0;
            for (std::size_t k = 0; k < K; ++k) {
                ph[k] = sn.phasessz_of(i + 1, k + 1);
                shift[k] = offset;
                offset += ph[k];
            }
            for (std::size_t p = 0; p < states.size(); ++p) {
                const std::size_t state = states[p];
                for (std::size_t k = 0; k < K; ++k)
                    result.T[p](i, k) += weight * run.dep_rates[state][sf - 1][k];
                if (sched == SchedStrategy::EXT) continue;
                const auto m = qn::to_marginal(sn, i + 1, run.space[state].local[sf - 1],
                                                ph, shift, sn.nvars_of(node));
                for (std::size_t k = 0; k < K; ++k) {
                    double busy = m.sir[k];
                    if (sched == SchedStrategy::INF) busy = m.nir[k];
                    else if (sharing) busy = m.nir[k] * qn::service_share(sn, i + 1, m, k + 1, m.ni, servers) / servers;
                    else if (std::isfinite(servers) && servers > 0) busy /= servers;
                    result.Q[p](i, k) += weight * m.nir[k];
                    result.U[p](i, k) += weight * busy;
                }
            }
        }
    }
    return result;
}

} // namespace ssa
} // namespace line
