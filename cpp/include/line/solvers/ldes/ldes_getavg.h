/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_LDES_LDES_GETAVG_H
#define LINE_SOLVERS_LDES_LDES_GETAVG_H

/**
 * @file
 * @ingroup line_solvers
 * What `NetworkSolver.getAvg` does to an LDES engine result before anyone reads it.
 *
 * The reference's `LdesCLI` writes its document after `solver.getAvg()`, so the
 * station tables a caller sees are not the engine's raw sample-path means: WN is
 * the per-JOB residence time and saturated open stations are capped. Every C++
 * caller that reports LDES means applies the same post-processing here, so that
 * `ldes -s ...` and a SolverUQ design point solved by LDES agree column for
 * column (moved out of `ldes_cli.cpp` on 2026-11-29 for the UQ stage).
 */

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "line/api/sn/sn_arvr_state_dependent_balance.h"
#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"
#include "line/solvers/wrappers/ldes/ldes_options.h"
#include "line/util/matrix.h"

namespace line {
namespace ldes {

/**
 * The instability cap the reference document carries: `LdesCLI` writes after `solver.getAvg()`, and
 * `NetworkSolver.getAvg` caps every finite-server open station whose offered load
 * rho_open = sum over open r of TN(i,r) / (c * lldpeak * rate(i,r)) reaches 1. Its UN becomes rho_r / rho_open for
 * the open classes and 0 for the closed ones (station total 1), and QN, RN and WN of its open classes become Inf
 * (WN since 2026-11-29); TN and AN of the open classes are left alone. A closed chain visiting a saturated station
 * gets zero capacity, as `NetworkSolver.saturateClosedChains` gives it (chaos I21/I22, 2026-11-29).
 * Exempt, as there: delays and the Source, a binding buffer (cap, classcap or a region), reneging, and a bulk
 * (batch-service) station, whose `rates` is per firing rather than per job. It restates the Java rule rather than
 * calling `mva::cap_unstable_open_stations`, which differs in the bulk exemption and would pull the MVA runner
 * into the LDES CLI. Before 2026-11-14 the engine reported the raw simulated backlog of a saturated station (he_arr:
 * QN 222.9 against the reference's Inf).
 */
inline void ldes_cap_unstable_open_stations(const line::qn::NetworkStruct<double>& L, LdesResult& r) {
    const std::size_t M = L.nstations, K = L.nclasses;
    if (r.UN.rows() != M || r.TN.rows() != M || r.UN.cols() != K || r.TN.cols() != K) return;
    bool any_open = false;
    for (std::size_t k = 0; k < K; ++k)
        if (std::isinf(L.classes[k].population)) any_open = true;
    if (!any_open) return;
    const double dinf = std::numeric_limits<double>::infinity();
    std::vector<bool> sat(M, false);
    for (std::size_t i = 0; i < M; ++i) {
        const double c = L.stations[i].nservers;
        if (std::isinf(c) || c <= 0.0) continue;
        if (L.stations[i].nodetype == line::qn::NodeType::Source) continue;
        bool exempt = (i < L.cap.size() && std::isfinite(L.cap[i]) && L.cap[i] >= 0.0);
        // Only an OPEN class's classcap is a buffer: a closed class's is its
        // chain population at every station (chaos I21).
        if (!exempt && i < L.classcap.size())
            for (std::size_t k = 0; k < L.classcap[i].size() && k < K; ++k)
                if (std::isinf(L.classes[k].population) && std::isfinite(L.classcap[i][k]) &&
                    L.classcap[i][k] >= 0.0) {
                    exempt = true;
                    break;
                }
        if (!exempt)
            for (const auto& rg : L.regions)
                if (i < rg.members.size() && rg.members[i]) { exempt = true; break; }
        if (!exempt)
            for (line::lang::ImpatienceType it : L.stations[i].impatience)
                if (it == line::lang::ImpatienceType::RENEGING) { exempt = true; break; }
        if (!exempt)
            for (std::size_t k = 0; k < K; ++k)
                if (line::lang::process_is_batch(L.procid(i + 1, k + 1))) { exempt = true; break; }
        if (exempt) continue;
        double lldpeak = 1.0;
        for (double v : L.stations[i].lldscaling)
            if (!std::isnan(v) && !std::isinf(v) && v > lldpeak) lldpeak = v;
        std::vector<double> rho(K, 0.0);
        double rho_open = 0.0, rho_tot = 0.0;
        bool has_open = false;
        for (std::size_t k = 0; k < K; ++k) {
            const double rate = L.rates(i, k), t = r.TN(i, k);
            if (rate > 0.0 && t > 0.0) {
                rho[k] = t / (c * lldpeak * rate);
                rho_tot += rho[k];
                if (std::isinf(L.classes[k].population)) {
                    rho_open += rho[k];
                    has_open = true;
                }
            }
        }
        if (!(has_open && rho_open >= 1.0 && rho_tot > 0.0)) continue;
        sat[i] = true;
        for (std::size_t k = 0; k < K; ++k) {
            const bool open = std::isinf(L.classes[k].population);
            // the open classes carry the whole capped total; a closed class gets none
            r.UN(i, k) = open ? rho[k] / rho_open : 0.0;
            if (open) {
                if (r.RN.rows() == M && r.RN.cols() == K) r.RN(i, k) = dinf;
                if (r.QN.rows() == M && r.QN.cols() == K) r.QN(i, k) = dinf;
                if (r.WN.rows() == M && r.WN.cols() == K) r.WN(i, k) = dinf;
            }
        }
    }
    // A CLOSED CHAIN GETS NO CAPACITY AT A SATURATED STATION (chaos I21/I22),
    // as NetworkSolver.saturateClosedChains does to the reference document:
    // T, U and A 0 everywhere, the population split by visits over the
    // saturated stations it visits, R and W Inf there and 0 elsewhere.
    for (std::size_t ch = 0; ch < L.nchains; ++ch) {
        std::vector<std::size_t> inchain;
        bool open = false;
        double pop = 0.0;
        for (std::size_t k = 0; k < K; ++k) {
            if (!L.chains[ch][k]) continue;
            inchain.push_back(k);
            if (std::isinf(L.classes[k].population)) open = true;
            else pop += L.classes[k].population;
        }
        if (open || inchain.empty() || ch >= L.visits.size()) continue;
        std::vector<std::vector<double>> vsat(M, std::vector<double>(inchain.size(), 0.0));
        double vtot = 0.0;
        for (std::size_t i = 0; i < M; ++i) {
            if (!sat[i]) continue;
            const std::size_t isf = L.stateful_of_station(i + 1) - 1;
            for (std::size_t j = 0; j < inchain.size(); ++j) {
                vsat[i][j] = L.visits[ch](isf, inchain[j]);
                vtot += vsat[i][j];
            }
        }
        if (!(vtot > 0.0)) continue;
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t j = 0; j < inchain.size(); ++j) {
                const std::size_t k = inchain[j];
                const double t = vsat[i][j] > 0.0 ? dinf : 0.0;
                r.TN(i, k) = 0.0;
                r.UN(i, k) = 0.0;
                if (r.AN.rows() == M && r.AN.cols() == K) r.AN(i, k) = 0.0;
                if (r.QN.rows() == M && r.QN.cols() == K) r.QN(i, k) = pop * vsat[i][j] / vtot;
                if (r.RN.rows() == M && r.RN.cols() == K) r.RN(i, k) = t;
                if (r.WN.rows() == M && r.WN.cols() == K) r.WN(i, k) = t;
            }
    }
}

/**
 * The per-JOB residence time the reference document carries as WN: `snGetResidTFromRespT`, which `LdesCLI` applies
 * through `solver.getAvg()` before writing. RN is per visit, so it is scaled by this station's visits over the
 * reference station's visits of the chain's reference class (or of every class in the chain when the chain names
 * none); an Immediate class (RN below FineTol) passes through and values below 10*FineTol read as zero. It restates
 * `mva::sn_get_residt_from_respt` rule for rule, because that header pulls the whole MVA runner into `ldes_cli.cpp`,
 * which otherwise compiles the engine alone (the build went past ten minutes with it), and must change with it.
 */
inline line::Matrix<double> ldes_residt_from_respt(const line::qn::NetworkStruct<double>& L, const line::Matrix<double>& RN) {
    const std::size_t M = L.nstations, K = L.nclasses;
    line::Matrix<double> V(M, K, 0.0);
    for (std::size_t c = 0; c < L.nchains; ++c)
        for (std::size_t i = 0; i < M; ++i) {
            const std::size_t sf = L.stateful_of_station(i + 1);
            for (std::size_t k = 0; k < K; ++k) V(i, k) += L.visits[c](sf - 1, k);
        }
    const double fine = line::lang::GlobalConstants::FineTol;
    line::Matrix<double> WN(M, K, 0.0);
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k) {
            const bool is_place = L.stations[i].nodetype == line::qn::NodeType::Place;
            if ((L.disabled[i][k] && !is_place) || !(RN(i, k) > 0.0)) continue;
            if (RN(i, k) < fine) {
                WN(i, k) = RN(i, k);
                continue;
            }
            std::size_t c = L.nchains;
            for (std::size_t cc = 0; cc < L.nchains; ++cc)
                if (L.chains[cc][k]) c = cc;
            if (c == L.nchains) continue;
            const std::size_t rs = L.classes[k].refstat;
            double den = 0.0;
            if (L.refclass[c] > 0) {
                den = V(rs - 1, L.refclass[c] - 1);
            } else {
                for (std::size_t r : L.inchain[c]) den += V(rs - 1, r - 1);
            }
            if (den > 0.0) WN(i, k) = RN(i, k) * V(i, k) / den;
        }
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k)
            if (WN(i, k) < 10.0 * fine) WN(i, k) = 0.0;
    return WN;
}

/**
 * `getAvg` applied to an engine result in place: WN becomes the per-job
 * residence time and AN/WN are re-derived at the stations a JSQ/SQ dispatcher
 * feeds, WNCI is scaled with WN, and the instability cap is applied last.
 *
 * WN IS THE PER-JOB RESIDENCE TIME, not the per-visit response time: the
 * reference's `snGetResidTFromRespT` scales RN by V(i,r)/V(ref) and its
 * `SnArvRStateDependentBalance` then re-derives AN and WN. The engine's
 * single-visit WN = RN reported half the reference on a Bernoulli feedback loop
 * with V = 2 (imf_off: 4.90676 against 9.81351 at seed 23000; closed 2026-11-14).
 */
inline void ldes_apply_getavg(const line::qn::NetworkStruct<double>& sn, LdesResult& r) {
    if (r.RN.rows() == sn.nstations && r.RN.cols() == sn.nclasses) {
        r.WN = ldes_residt_from_respt(sn, r.RN);
        if (r.AN.rows() == sn.nstations && r.TN.rows() == sn.nstations)
            line::sn::sn_arvr_state_dependent_balance(sn, r.AN, r.TN, &r.WN);
    }
    // WNCI: WN is RN times the visit ratio, so its half-width scales by the same
    // WN/RN. It used to be left at 0; the JAR copies RNCI, which is the same
    // number at a single-visit station and too narrow under feedback (closed 2026-11-14).
    if (r.RNCI.rows() == r.RN.rows() && r.RNCI.cols() == r.RN.cols() &&
        r.WN.rows() == r.RN.rows() && r.WN.cols() == r.RN.cols()) {
        r.WNCI = r.RNCI;
        for (std::size_t i = 0; i < r.RN.rows(); ++i)
            for (std::size_t k = 0; k < r.RN.cols(); ++k) {
                const double rn = r.RN(i, k), wn = r.WN(i, k);
                if (rn > 0.0 && std::isfinite(rn) && std::isfinite(wn)) r.WNCI(i, k) = r.RNCI(i, k) * (wn / rn);
            }
    }
    ldes_cap_unstable_open_stations(sn, r);
}

}  // namespace ldes
}  // namespace line

#endif  // LINE_SOLVERS_LDES_LDES_GETAVG_H
