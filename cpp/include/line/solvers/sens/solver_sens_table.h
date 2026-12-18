/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_SENS_SOLVER_SENS_TABLE_H
#define LINE_SOLVERS_SENS_SOLVER_SENS_TABLE_H

/**
 * @file
 * @ingroup line_solvers
 * Performance sensitivities with respect to service rates.
 *
 * Port of `matlab/src/solvers/@@NetworkSolver/getSensitivityTable.m`. One row
 * per (station, class) carrying dTput/dRate, dRespT/dRate, dQLen/dRate and
 * dUtil/dRate, produced by one of two branches:
 *
 *   `exact` Analytic differentiation of a product-form recursion. A closed
 *           model goes through `pfqn_sens` (differentiated MVA) evaluated AT
 *           CHAIN LEVEL, an open one through the closed-form BCMP derivatives,
 *           whose stations decouple. Exact to working precision and cheaper
 *           than one extra solve, but defined only where the recursion is:
 *           single-server stations plus delays. A MIXED model differentiates
 *           the mixed MVA of pfqn_mvamx: the closed chains see the demands
 *           inflated by 1/(1-U_open), the open classes the closed queue.
 *
 *   `fd`    Forward or central differences on the CALLER'S OWN solver. The
 *           service at (station, class) is rate-scaled by (1 +/- h), the same
 *           solve is re-run and the quotient formed. It costs 1 + M*R solves
 *           (forward) or 2*M*R (central) and is the only branch that applies to
 *           a model with no product form.
 *
 * WHY THE SOLVER IS A CALLBACK. The reference reaches this through a method on
 * NetworkSolver, so `self` names both the model and the engine; there is no
 * solver base class here, and the finite-difference branch needs to re-run
 * THE SAME engine with THE SAME options -- an MVA table produced by perturbing
 * a model that is then solved by CTMC is not a sensitivity of anything. The
 * callback is that engine, already bound to the struct passed in, and it is
 * called after this code has written the perturbed service into it.
 *
 * A SIMULATION SOLVER MUST BE RUN WITH COMMON RANDOM NUMBERS, or the quotient
 * measures Monte Carlo error rather than a derivative. There is no seed to pin
 * here -- the callback owns its options -- so `SensOptions::simulation` only
 * widens the default step to 1e-2, and a caller wiring a stochastic engine in
 * is responsible for handing it a fixed seed.
 *
 * TUNED STEP. A simulator differenced centrally with no step given, whose
 * caller also supplies `SensOptions::replicate`, does not use a fixed step: the
 * step is estimated per row by the EM-CFD scheme of Li and Lam (2020), see
 * sim_fd_emcfd.h, over FD_EMCFD_PAIRS replications. Before every solve of
 * pair k the hook is called as replicate(k, FD_EMCFD_PAIRS), and the caller
 * must then run the engine with seed (its seed + k - 1) and samples/npairs
 * samples (the cost of the fixed-step central sweep); replicate(0, 0) restores
 * its normal options. The step used for each row is reported in
 * SensTable::step.
 */

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "line/api/pfqn/pfqn_sens.h"
#include "line/api/sim/sim_fd_emcfd.h"
#include "line/lang/dist_scale_rate.h"
#include "line/lang/qn/network_struct.h"
#include "line/num/number.h"
#include "line/solvers/mva/mva_types.h"
#include "line/solvers/nc/sn_pf_params.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace sens {

/** The name-value contract of getSensitivityTable. */
struct SensOptions {
    std::string method = "auto";     ///< auto | exact | fd
    std::string scheme = "forward";  ///< forward | central
    /** Relative step of the rate perturbation; negative selects the default. */
    double step = -1.0;
    /** True when the callback is a simulator, which widens the default step. */
    bool simulation = false;
    /**
     * Replication hook of the tuned simulator central branch: (k, npairs)
     * before a solve of pair k, (0, 0) to restore. Empty disables the branch.
     */
    std::function<void(std::size_t, std::size_t)> replicate;
};

/** Replications of the tuned simulator central branch. */
constexpr std::size_t FD_EMCFD_PAIRS = 32;
/** E-stage allocation ratio of the tuned simulator central branch. */
constexpr double FD_EMCFD_LAMBDA = 0.25;

/** One (station, class) row of the table. */
template <class T>
struct SensRow {
    std::string station, jobclass;
    T dTput, dRespT, dQLen, dUtil;
};

/** What the table carries, plus the branch that produced it. */
template <class T>
struct SensTable {
    std::vector<SensRow<T>> rows;
    std::string method;  ///< "exact" or "fd", the branch actually taken
    /** Relative finite-difference step of each row; empty on the exact branch. */
    std::vector<double> step;
    /**
     * The analytic Jacobian, set on the CLOSED exact branch and, for the closed
     * chains on their inflated demands, on the MIXED one.
     */
    bool has_jacobian = false;
    pfqn::SensResult<T> jacobian;
};

namespace detail {

/**
 * Scope of the analytic branch: single-server stations (a delay is allowed), in
 * an open, closed or mixed model. Class switching IS supported -- the branch
 * aggregates classes into chains before differentiating.
 */
template <class T>
bool sens_exact_in_scope(const qn::NetworkStruct<T>& sn, std::string& why) {
    nc::PfParams<T> p;
    try {
        p = nc::sn_get_product_form_params(sn);
    } catch (const std::exception&) {
        why = "the product-form parameters of this model could not be extracted";
        return false;
    }
    for (double s : p.S)
        if (std::isfinite(s) && s > 1.0) {
            why = "exact sensitivities support single-server stations only";
            return false;
        }
    return true;
}

/** (nstations x nclasses) mask of the pairs that carry visits. */
template <class T>
std::vector<std::vector<bool>> sens_visit_mask(const qn::NetworkStruct<T>& sn) {
    std::vector<std::vector<bool>> out(sn.nstations, std::vector<bool>(sn.nclasses, false));
    for (std::size_t c = 0; c < sn.nchains; ++c) {
        if (sn.visits[c].empty()) continue;
        for (std::size_t i = 1; i <= sn.nstations; ++i) {
            // Resolved through the node, not stateful_of_station: that helper
            // THROWS on a station with no stateful node, and a mask is not the
            // place to discover one.
            const std::size_t nd = sn.node_of_station(i);
            const std::size_t sf = nd ? sn.stateful_index(nd) : 0;
            if (sf == 0) continue;
            for (std::size_t r = 0; r < sn.nclasses; ++r)
                if (num_traits<T>::to_double(sn.visits[c](sf - 1, r)) > lang::GlobalConstants::Zero)
                    out[i - 1][r] = true;
        }
    }
    return out;
}

}  // namespace detail

/**
 * Build the sensitivity table of `sn` under `solve`.
 *
 * `exact_available` is the reference's `supportsExactSensitivity()`: true for
 * the engines that evaluate the product-form recursion this branch
 * differentiates (MVA and NC), false for every other. Asking for `exact` where
 * it is false is an error rather than a silent downgrade, exactly as in the
 * reference, because the two branches answer to different precision.
 *
 * `solve` is called with `sn` already carrying whatever perturbation this code
 * has written, and must report the metrics of that struct.
 */
template <class T>
SensTable<T> solver_sensitivity_table(qn::NetworkStruct<T>& sn, const SensOptions& opt,
                                      bool exact_available,
                                      const std::function<mva::MvaSolution<T>()>& solve) {
    using lang::Distrib;
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    if (opt.method != "auto" && opt.method != "exact" && opt.method != "fd")
        throw InputError("getSensitivityTable: the method must be 'auto', 'exact' or 'fd'");
    if (opt.scheme != "forward" && opt.scheme != "central")
        throw InputError("getSensitivityTable: the scheme must be 'forward' or 'central'");

    std::string why;
    const bool in_scope = detail::sens_exact_in_scope(sn, why);
    bool use_exact;
    if (opt.method == "exact") {
        if (!exact_available)
            throw UnsupportedError(ErrorKind{"Analysis"},
                "getSensitivityTable: exact analytic sensitivities differentiate a product-form "
                "recursion and are available on the MVA and NC engines only; use 'fd'");
        if (!in_scope) throw UnsupportedError(ErrorKind{"Model"}, "getSensitivityTable: " + why);
        use_exact = true;
    } else if (opt.method == "fd") {
        use_exact = false;
    } else {
        use_exact = exact_available && in_scope;
    }

    const nc::PfParams<T> p = nc::sn_get_product_form_params(sn);
    const std::size_t R = sn.nclasses, Mq = p.queue_stations.size(), C = sn.nchains;

    std::vector<std::vector<bool>> mask(Mq, std::vector<bool>(R, false));
    std::vector<std::vector<double>> steps;  // per-row FD step, empty on the exact branch
    Matrix<T> dT(Mq, R, zero), dR(Mq, R, zero), dQ(Mq, R, zero), dU(Mq, R, zero);
    SensTable<T> out;

    if (use_exact) {
        out.method = "exact";
        bool is_open = false, any_closed = false;
        for (double n : p.N) {
            if (std::isinf(n)) is_open = true;
            else any_closed = true;
        }

        Matrix<T> rates(Mq, R, zero);
        for (std::size_t i = 0; i < Mq; ++i) {
            const std::size_t st = p.queue_stations[i];
            for (std::size_t r = 0; r < R; ++r) {
                rates(i, r) = sn.rates(st - 1, r);
                const double rd = num_traits<T>::to_double(rates(i, r));
                mask[i][r] = std::isfinite(rd) && rd > 0.0 && p.D(i, r) > zero;
            }
        }

        // chainOf(r), and the per-chain aggregates the recursion is evaluated on:
        // a product-form model is solved per CHAIN, and with class switching a
        // class is only a share of one.
        std::vector<std::size_t> chain_of(R, 0);
        Matrix<T> Dc(Mq, C, zero);
        std::vector<T> Zc(C, zero);
        std::vector<int> Nc(C, 0);
        std::vector<T> lambdac(C, zero);
        for (std::size_t c = 0; c < C; ++c) {
            double nsum = 0.0;
            for (std::size_t r = 0; r < R; ++r) {
                if (!sn.chains[c][r]) continue;
                chain_of[r] = c;
                for (std::size_t i = 0; i < Mq; ++i) Dc(i, c) = T(Dc(i, c) + p.D(i, r));
                for (std::size_t z = 0; z < p.Z.rows(); ++z) Zc[c] = T(Zc[c] + p.Z(z, r));
                if (std::isfinite(p.N[r])) nsum += p.N[r];
                // a class reached only by class switching has no source rate (NaN): it adds no external arrivals
                if (!std::isnan(num_traits<T>::to_double(p.lambda[r]))) lambdac[c] = T(lambdac[c] + p.lambda[r]);
            }
            Nc[c] = static_cast<int>(nsum + 0.5);
        }

        if (is_open && any_closed) {
            // Mixed: differentiated mixed MVA (pfqn_mvamx). The open chains load
            // station i with Uo(i) = sum of rho(i,r) = lambdac(c)*D(i,r); the
            // closed chains are solved by MVA on Dt(i,k) = Dc(i,k)/(1-Uo(i)); an
            // open class sees the closed queue at its arrival instants,
            //   Q(i,r) = rho(i,r)*(1+Qct(i))/(1-Uo(i)),  Qct(i) = sum_k Q(i,k).
            // A closed rate enters only Dt(i,k) of its own chain, with chain
            // factor -D(i,r)/mu(i,r)/(1-Uo(i)); an open rate moves Uo(i), and
            // through it every Dt(i,k) at that station.
            std::vector<bool> open_class(R, false);
            for (std::size_t r = 0; r < R; ++r) open_class[r] = std::isinf(p.N[r]);
            std::vector<std::size_t> closed_chains;
            std::vector<long> k_of(C, -1);
            for (std::size_t c = 0; c < C; ++c) {
                bool has_open = false;
                for (std::size_t r = 0; r < R; ++r)
                    if (sn.chains[c][r] && open_class[r]) has_open = true;
                if (!has_open) {
                    k_of[c] = static_cast<long>(closed_chains.size());
                    closed_chains.push_back(c);
                }
            }
            const std::size_t Ck = closed_chains.size();
            Matrix<T> rho(Mq, R, zero);
            std::vector<T> Uo(Mq, zero);
            for (std::size_t i = 0; i < Mq; ++i)
                for (std::size_t r = 0; r < R; ++r) {
                    if (open_class[r] && p.D(i, r) > zero) rho(i, r) = T(lambdac[chain_of[r]] * p.D(i, r));
                    Uo[i] = T(Uo[i] + rho(i, r));
                }
            // An open load at or above 1 leaves the mixed model without a steady
            // state; the inflated demands Dc/(1-Uo) would then be negative or Inf.
            for (std::size_t i = 0; i < Mq; ++i) {
                if (!(Uo[i] < one)) {
                    char buf[256];
                    std::snprintf(buf, sizeof(buf),
                                  "getSensitivityTable: the open classes load station %zu to %g >= 1; "
                                  "the mixed model is unstable and has no exact sensitivities.",
                                  i + 1, num_traits<T>::to_double(Uo[i]));
                    throw InputError(ErrorKind{"Unstable"}, buf);
                }
            }
            Matrix<T> Dt(Mq, Ck, zero);
            std::vector<int> Nk(Ck, 0);
            std::vector<T> Zk(Ck, zero);
            for (std::size_t k = 0; k < Ck; ++k) {
                const std::size_t c = closed_chains[k];
                Nk[k] = Nc[c];
                Zk[k] = Zc[c];
                for (std::size_t i = 0; i < Mq; ++i) Dt(i, k) = T(Dc(i, c) / (one - Uo[i]));
            }
            const pfqn::SensResult<T> s = pfqn::pfqn_sens(Dt, Nk, Zk);
            out.has_jacobian = true;
            out.jacobian = s;
            for (std::size_t i = 0; i < Mq; ++i) {
                const T den = T(one - Uo[i]);
                T Qct = zero;
                for (std::size_t k = 0; k < Ck; ++k) Qct = T(Qct + s.QN(i, k));
                for (std::size_t r = 0; r < R; ++r) {
                    if (!mask[i][r]) continue;
                    const std::size_t c = chain_of[r];
                    const T rate = rates(i, r);
                    const T Dir = p.D(i, r);
                    if (k_of[c] >= 0) {
                        const std::size_t k = static_cast<std::size_t>(k_of[c]);
                        const T visits = T(Dir * rate);
                        const std::size_t pidx = i * Ck + k;
                        const T chain = T(-Dir / rate);   // dDc(i,c)/dmu(i,r)
                        const T chainT = T(chain / den);  // dDt(i,k)/dmu(i,r)
                        const T Xc = s.XN[k];
                        const T Qc = s.QN(i, k);
                        const T dXc = T(s.dX(k, pidx) * chainT);
                        const T dQc = T(s.dQ[pidx](i, k) * chainT);
                        const T alpha = T(Dir / Dc(i, c));
                        const T dalpha = T(chain * (Dc(i, c) - Dir) / (Dc(i, c) * Dc(i, c)));
                        const T Qir = T(alpha * Qc);
                        const T dQir = T(dalpha * Qc + alpha * dQc);
                        const T Tir = T(Xc * visits);
                        const T dTir = T(dXc * visits);
                        dT(i, r) = dTir;
                        dQ(i, r) = dQir;
                        dU(i, r) = T(dXc * Dir + Xc * chain);
                        if (Tir > zero) dR(i, r) = T((dQir * Tir - Qir * dTir) / (Tir * Tir));
                    } else {
                        const T drho = T(-rho(i, r) / rate);
                        const T dUo = drho;  // own class only
                        // dQct(i)/dmu(i,r), through every inflated demand at station i
                        T dQct = zero;
                        for (std::size_t k2 = 0; k2 < Ck; ++k2) {
                            const std::size_t c2 = closed_chains[k2];
                            if (!(Dc(i, c2) > zero)) continue;
                            const T dDt = T(Dc(i, c2) * dUo / (den * den));
                            const std::size_t p2 = i * Ck + k2;
                            T sumdQ = zero;
                            for (std::size_t k = 0; k < Ck; ++k) sumdQ = T(sumdQ + s.dQ[p2](i, k));
                            dQct = T(dQct + sumdQ * dDt);
                        }
                        const T G = T(one + Qct);
                        const T svct = T(one / rate);
                        const T dsvct = T(-svct / rate);
                        dQ(i, r) = T(drho * G / den + rho(i, r) * dQct / den
                                     + rho(i, r) * G * dUo / (den * den));
                        dR(i, r) = T(dsvct * G / den + svct * dQct / den
                                     + svct * G * dUo / (den * den));
                        dU(i, r) = drho;
                        dT(i, r) = zero;  // open throughput = lambda*visits, fixed
                    }
                }
            }
        } else if (!is_open) {
            const pfqn::SensResult<T> s = pfqn::pfqn_sens(Dc, Nc, Zc);
            out.has_jacobian = true;
            out.jacobian = s;
            for (std::size_t i = 0; i < Mq; ++i)
                for (std::size_t r = 0; r < R; ++r) {
                    if (!mask[i][r]) continue;
                    const std::size_t c = chain_of[r];
                    if (!(Dc(i, c) > zero)) continue;
                    const T rate = rates(i, r);
                    const T Dir = p.D(i, r);
                    const T visits = T(Dir * rate);   // chain-normalized visit ratio
                    const std::size_t pidx = i * C + c;
                    const T chain = T(-Dir / rate);   // dDc(i,c)/dmu(i,r)
                    const T Xc = s.XN[c];
                    const T Qc = s.QN(i, c);
                    const T dXc = T(s.dX(c, pidx) * chain);
                    const T dQc = T(s.dQ[pidx](i, c) * chain);
                    // Class share of the chain queue here, and its own rate dependence.
                    const T alpha = T(Dir / Dc(i, c));
                    const T dalpha = T(chain * (Dc(i, c) - Dir) / (Dc(i, c) * Dc(i, c)));
                    const T Qir = T(alpha * Qc);
                    const T dQir = T(dalpha * Qc + alpha * dQc);
                    const T Tir = T(Xc * visits);
                    const T dTir = T(dXc * visits);
                    dT(i, r) = dTir;
                    dQ(i, r) = dQir;
                    dU(i, r) = T(dXc * Dir + Xc * chain);
                    // Per-visit response time by Little's law, R = Q/T.
                    if (Tir > zero) dR(i, r) = T((dQir * Tir - Qir * dTir) / (Tir * Tir));
                }
        } else {
            // The stations decouple, so only the own service rate moves the
            // measures at (i, r); the throughput is fixed by the arrival rate.
            Matrix<T> rho(Mq, R, zero);
            std::vector<T> Ui(Mq, zero);
            for (std::size_t i = 0; i < Mq; ++i)
                for (std::size_t r = 0; r < R; ++r) {
                    if (p.D(i, r) > zero) rho(i, r) = T(lambdac[chain_of[r]] * p.D(i, r));
                    Ui[i] = T(Ui[i] + rho(i, r));
                }
            for (std::size_t i = 0; i < Mq; ++i) {
                const T denom = T(one - Ui[i]);
                for (std::size_t r = 0; r < R; ++r) {
                    if (!mask[i][r]) continue;
                    const T rate = rates(i, r);
                    const T svct = T(one / rate);  // per-visit service time
                    const T drho = T(-rho(i, r) / rate);
                    const T dUi = drho;            // own class only
                    const T dsvct = T(-svct / rate);
                    dR(i, r) = T((dsvct * denom + svct * dUi) / (denom * denom));
                    dQ(i, r) = T((drho * denom + rho(i, r) * dUi) / (denom * denom));
                    dU(i, r) = drho;
                    dT(i, r) = zero;  // open throughput = lambda*visits, fixed
                }
            }
        }
    } else {
        out.method = "fd";
        const bool central = opt.scheme == "central";
        double h = opt.step;
        if (!(h > 0.0)) h = opt.simulation ? 1e-2 : 1e-4;
        if (!std::isfinite(h) || h <= 0.0 || h >= 1.0)
            throw InputError("getSensitivityTable: the finite-difference step must be in (0,1)");
        const T hT = num_traits<T>::from_double(h);

        const std::vector<std::vector<bool>> visited = detail::sens_visit_mask(sn);
        for (std::size_t i = 0; i < Mq; ++i) {
            const std::size_t st = p.queue_stations[i];
            for (std::size_t r = 0; r < R; ++r) {
                const double rd = num_traits<T>::to_double(sn.rates(st - 1, r));
                mask[i][r] = std::isfinite(rd) && rd > 0.0 && visited[st - 1][r];
            }
        }
        steps.assign(Mq, std::vector<double>(R, h));

        // Keep the original law and the caches refresh_rates replaces. Restoring
        // them by move also works when refreshing or solving the perturbed model throws.
        auto solve_at = [&](std::size_t st, std::size_t r, const T& scale,
                            std::size_t pair = 0, std::size_t pairs = 0) {
            auto perturbed = lang::dist_scale_rate(sn.service[st - 1][r], scale);
            struct RestoreService {
                qn::NetworkStruct<T>& sn;
                std::size_t station, cls;
                Distrib<T> service;
                Matrix<T> rates, scv;
                std::vector<std::vector<bool>> disabled;
                ~RestoreService() {
                    sn.service[station][cls] = std::move(service);
                    sn.rates = std::move(rates);
                    sn.scv = std::move(scv);
                    sn.disabled = std::move(disabled);
                }
            } restore{sn, st - 1, r, std::move(sn.service[st - 1][r]), std::move(sn.rates),
                      std::move(sn.scv), std::move(sn.disabled)};
            sn.service[st - 1][r] = std::move(perturbed);
            sn.refresh_rates();
            if (pairs) opt.replicate(pair, pairs);
            return solve();
        };

        // A simulator differenced centrally with no step given takes the tuned
        // step, provided the caller can replicate its engine.
        const bool tuned = central && !(opt.step > 0.0) && opt.simulation &&
                           static_cast<bool>(opt.replicate);
        if (tuned) {
            sim::SimFdEmcfdOptions eo;
            eo.lambda = FD_EMCFD_LAMBDA;
            eo.pilot_scale = 0.1;
            eo.min_step = 1e-4;
            eo.max_step = 0.5;
            for (std::size_t i = 0; i < Mq; ++i) {
                const std::size_t st = p.queue_stations[i];
                for (std::size_t r = 0; r < R; ++r) {
                    if (!mask[i][r]) continue;
                    const T rate = sn.rates(st - 1, r);
                    // The variable is the relative perturbation x, mu -> mu(1+x),
                    // so d(.)/dmu = f'(0)/mu.
                    auto fhat = [&](double x, std::size_t k) {
                        const auto s = solve_at(st, r, T(one + num_traits<T>::from_double(x)),
                                                k, FD_EMCFD_PAIRS);
                        return std::vector<double>{
                            num_traits<T>::to_double(s.Tp(st - 1, r)),
                            num_traits<T>::to_double(s.R(st - 1, r)),
                            num_traits<T>::to_double(s.Q(st - 1, r)),
                            num_traits<T>::to_double(s.U(st - 1, r))};
                    };
                    struct ResetOnFailure {
                        const SensOptions& opt;
                        bool active = true;
                        ~ResetOnFailure() {
                            if (!active) return;
                            try { opt.replicate(0, 0); } catch (...) {
                                // Keep the solve failure if resetting the replication also fails.
                            }
                        }
                    } reset{opt};
                    const auto res = sim::sim_fd_emcfd(fhat, 0.0, FD_EMCFD_PAIRS, eo);
                    reset.active = false;
                    opt.replicate(0, 0);
                    dT(i, r) = T(num_traits<T>::from_double(res.grad[0]) / rate);
                    dR(i, r) = T(num_traits<T>::from_double(res.grad[1]) / rate);
                    dQ(i, r) = T(num_traits<T>::from_double(res.grad[2]) / rate);
                    dU(i, r) = T(num_traits<T>::from_double(res.grad[3]) / rate);
                    steps[i][r] = res.delta;
                }
            }
        } else {
        const mva::MvaSolution<T> base = solve();
        for (std::size_t i = 0; i < Mq; ++i) {
            const std::size_t st = p.queue_stations[i];
            for (std::size_t r = 0; r < R; ++r) {
                if (!mask[i][r]) continue;
                const T rate = sn.rates(st - 1, r);
                const auto up = solve_at(st, r, T(one + hT));

                mva::MvaSolution<T> down = base;
                T denom = T(rate * hT);
                if (central) {
                    down = solve_at(st, r, T(one - hT));
                    denom = T(num_traits<T>::from_int(2) * rate * hT);
                }

                dT(i, r) = T((up.Tp(st - 1, r) - down.Tp(st - 1, r)) / denom);
                dR(i, r) = T((up.R(st - 1, r) - down.R(st - 1, r)) / denom);
                dQ(i, r) = T((up.Q(st - 1, r) - down.Q(st - 1, r)) / denom);
                dU(i, r) = T((up.U(st - 1, r) - down.U(st - 1, r)) / denom);
            }
        }
        }  // fixed step
    }

    for (std::size_t i = 0; i < Mq; ++i) {
        const std::size_t st = p.queue_stations[i];
        const std::size_t nd = sn.node_of_station(st);
        for (std::size_t r = 0; r < R; ++r) {
            if (!mask[i][r]) continue;
            SensRow<T> row;
            row.station = nd > 0 ? sn.nodes[nd - 1].name : sn.stations[st - 1].name;
            row.jobclass = sn.classes[r].name;
            row.dTput = dT(i, r);
            row.dRespT = dR(i, r);
            row.dQLen = dQ(i, r);
            row.dUtil = dU(i, r);
            out.rows.push_back(row);
            if (!steps.empty()) out.step.push_back(steps[i][r]);
        }
    }
    return out;
}

}  // namespace sens
}  // namespace line

#endif  // LINE_SOLVERS_SENS_SOLVER_SENS_TABLE_H
