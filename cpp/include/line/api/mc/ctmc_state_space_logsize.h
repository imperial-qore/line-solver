#ifndef LINE_API_MC_CTMC_STATE_SPACE_LOGSIZE_H
#define LINE_API_MC_CTMC_STATE_SPACE_LOGSIZE_H

/**
 * @file
 * @ingroup api_mc
 * Worst-case log-size of the CTMC state space induced by a NetworkStruct.
 *
 * Port of `matlab/src/api/mc/ctmc_state_space_logsize.m`. The estimate is the
 * product of five factors, summed in log space:
 *
 *   1. job placements: stars-and-bars C(n_k+M-1, M-1) per class over the
 *      stations that keep no ordered buffer, with an open class holding AT MOST
 *      cutoff jobs over the non-Source stations;
 *   2. buffer orderings: a station outside the share family keeps the CLASS
 *      SEQUENCE of the jobs it holds, so with K>1 classes one occupancy vector
 *      is as many states as its sequences;
 *   3. service phases: the phase configurations of the jobs in service,
 *      C(s+P-1, P-1) for s jobs served over P phases, and the carried phase of
 *      a MAP service at a FCFS station, weighted INTO the placement count of
 *      factors 1-2; only the arrival phase of a Source stays a separate factor;
 *   4. routing state: one pointer over the outgoing links per (node, class)
 *      routed RROBIN, and one position in the weighted cycle (sum of the
 *      rounded weights) per (node, class) routed WRROBIN;
 *   5. cache content: the ordered items held by each Cache node, times its
 *      retrieval-system subsets; its in-transit job slot is summed with the
 *      placements, taking a closed job out of its chain.
 *
 * It is computed in LOG space throughout because the quantity it exists to
 * detect overflows a double: the `intractableCTMC` fixture (8 PS stations,
 * N=400, Erlang-5) sits at exp(200), and a linear-space estimator would report
 * `inf` for everything above exp(709) and lose the ability to rank one
 * intractable model against another.
 *
 * This is the quantity fed to `ctmc_memory_gate`. It is separate from the gate
 * so a caller such as SolverAUTO can screen CTMC out of a ranking without
 * building the chain.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <limits>
#include <utility>
#include <vector>

#include "line/lang/lang_types.h"
#include "line/lang/qn/matching_station.h"
#include "line/lang/qn/network_struct.h"
#include "line/api/sn/sn_join_droprate.h"

namespace line {
namespace mc {



/** Largest (m_1..m_K) box the exact ordered-buffer DP will walk. */
inline constexpr double kOrderGridMax = 1.0e6;

/**
 * Largest population whose phase-weighted placements are convolved exactly;
 * past it each slot is priced at its largest phase weight, still an upper bound
 * (python `memory_guard.PHASE_SERIES_MAX`). The convolution is O(n^2) per slot.
 */
inline constexpr int kPhaseSeriesMax = 512;

/** Log of C(t+u-1, t), t = 0..n: placements of t jobs over u unit-weight slots. */
inline std::vector<double> log_unit_series(std::size_t u, int n) {
    std::vector<double> ser(static_cast<std::size_t>(n) + 1, -std::numeric_limits<double>::infinity());
    if (u == 0) {
        ser[0] = 0.0;
        return ser;
    }
    const double du = static_cast<double>(u);
    for (int t = 0; t <= n; ++t) {
        const double dt = static_cast<double>(t);
        ser[static_cast<std::size_t>(t)] = std::lgamma(dt + du) - std::lgamma(du) - std::lgamma(dt + 1.0);
    }
    return ser;
}

/** Log-space convolution of two log series, truncated to degrees 0..n. */
inline std::vector<double> log_conv(const std::vector<double>& a, const std::vector<double>& b, int n) {
    std::vector<double> out(static_cast<std::size_t>(n) + 1, -std::numeric_limits<double>::infinity());
    for (int t = 0; t <= n; ++t) {
        double top = -std::numeric_limits<double>::infinity();
        for (int q = 0; q <= t; ++q) {
            const std::size_t qa = static_cast<std::size_t>(q), qb = static_cast<std::size_t>(t - q);
            if (qa < a.size() && qb < b.size()) top = std::max(top, a[qa] + b[qb]);
        }
        if (!std::isfinite(top)) continue;
        double acc = 0.0;
        for (int q = 0; q <= t; ++q) {
            const std::size_t qa = static_cast<std::size_t>(q), qb = static_cast<std::size_t>(t - q);
            if (qa < a.size() && qb < b.size()) {
                const double v = a[qa] + b[qb];
                if (std::isfinite(v)) acc += std::exp(v - top);
            }
        }
        out[static_cast<std::size_t>(t)] = top + std::log(acc);
    }
    return out;
}

/**
 * Log count of (placement, ordering) configurations over ALL order-preserving
 * stations at once, POPULATION CONSERVED. `caps_per[a][k]` bounds buffered class
 * k at ordered station a, `cap_tot[a]` bounds the buffer TOTAL there (a finite
 * station capacity is a slot count, not a per-class bound).
 *
 * The DP state is the population still to place per POPULATION UNIT, not per
 * class: `nj_u[u]` is unit u's population, `b_unit_of[k]` the unit of buffered
 * class k, and unit u spreads what the ordered stations leave over `m_rem_u[u]`
 * share (station, class) slots. A unit is one class, or a closed chain whose
 * jobs switch class, whose N jobs may then take any class mix at a station.
 *
 * Cutoff truncates an OPEN class's population in the network exactly as the
 * plain stars-and-bars term treats it, so open classes are conserved too.
 *
 * `wp[a][k][m]`, when given, is the log phase weight of m class-k jobs at
 * ordered station a; `close_log[u]`, when non-empty, is the log series of unit
 * u's weighted placements over its remaining slots and replaces the binomial.
 */
inline double log_ordered_joint(const std::vector<std::vector<int>>& caps_per,
                                const std::vector<double>& cap_tot,
                                const std::vector<int>& nj_u,
                                const std::vector<std::size_t>& b_unit_of,
                                const std::vector<double>& m_rem_u,
                                const std::vector<std::vector<double>>& log_ph_per = {},
                                const std::vector<std::vector<int>>& lev_per = {},
                                const std::vector<std::vector<std::vector<double>>>& wp = {},
                                const std::vector<std::vector<double>>& close_log = {}) {
    const std::size_t Kb = b_unit_of.size();
    const std::size_t U = nj_u.size();
    std::vector<std::size_t> dims(U);
    std::size_t nstate = 1;
    for (std::size_t u = 0; u < U; ++u) { dims[u] = static_cast<std::size_t>(nj_u[u]) + 1; nstate *= dims[u]; }
    const double NEG = -std::numeric_limits<double>::infinity();
    auto idx_of = [&](const std::vector<int>& v) {
        std::size_t ix = 0, mult = 1;
        for (std::size_t u = 0; u < U; ++u) { ix += static_cast<std::size_t>(v[u]) * mult; mult *= dims[u]; }
        return ix;
    };
    auto sub_of = [&](std::size_t ix) {
        std::vector<int> v(U);
        for (std::size_t u = 0; u < U; ++u) { v[u] = static_cast<int>(ix % dims[u]); ix /= dims[u]; }
        return v;
    };
    std::vector<double> L(nstate, NEG);
    L[idx_of(nj_u)] = 0.0;
    for (std::size_t a = 0; a < caps_per.size(); ++a) {
        std::vector<double> Ln(nstate, NEG);
        // lev_per[a][k] is the priority level of buffered class k at a station that orders jobs only WITHIN a level
        // (LCFSPRIO, State priority-canonical buffers); an empty row marks a station that orders all its jobs.
        const bool by_level = a < lev_per.size() && lev_per[a].size() == Kb;
        std::vector<int> ulev;
        if (by_level) {
            ulev = lev_per[a];
            std::sort(ulev.begin(), ulev.end());
            ulev.erase(std::unique(ulev.begin(), ulev.end()), ulev.end());
        }
        for (std::size_t si = 0; si < nstate; ++si) {
            if (!std::isfinite(L[si])) continue;
            const std::vector<int> rem = sub_of(si);
            std::vector<int> av(Kb);
            for (std::size_t k = 0; k < Kb; ++k) av[k] = std::min(caps_per[a][k], rem[b_unit_of[k]]);
            std::vector<int> m(Kb, 0);
            for (;;) {
                int t = 0;
                for (std::size_t k = 0; k < Kb; ++k) t += m[k];
                if (!(std::isfinite(cap_tot[a]) && t > cap_tot[a])) {
                    double v = L[si];
                    if (!by_level) {
                        v += std::lgamma(static_cast<double>(t) + 1.0);
                        for (std::size_t k = 0; k < Kb; ++k) v -= std::lgamma(static_cast<double>(m[k]) + 1.0);
                    } else if (t > 0) {
                        // One job of SOME present class c is in service and the other t-1 wait in the canonical
                        // layout, ordered only within a level: sum over c of prod_l (t_l(m-e_c))! / prod_k (m-e_c)_k!.
                        // Counting the waiting line alone (no in-service choice) gave 49 against 85 enumerated on a
                        // two-class open M/M/1 at cutoff 6 (MATLAB ctmc_logOrderedJoint).
                        std::vector<double> lc;
                        for (std::size_t c = 0; c < Kb; ++c) {
                            if (m[c] <= 0) continue;
                            std::vector<int> mc = m;
                            mc[c] -= 1;
                            double x = 0.0;
                            for (std::size_t k = 0; k < Kb; ++k) x -= std::lgamma(static_cast<double>(mc[k]) + 1.0);
                            for (int l : ulev) {
                                int tl = 0;
                                for (std::size_t k = 0; k < Kb; ++k)
                                    if (lev_per[a][k] == l) tl += mc[k];
                                x += std::lgamma(static_cast<double>(tl) + 1.0);
                            }
                            lc.push_back(x);
                        }
                        double top = lc[0];
                        for (double x : lc) top = std::max(top, x);
                        double acc = 0.0;
                        for (double x : lc) acc += std::exp(x - top);
                        v += top + std::log(acc);
                    }
                    if (a < log_ph_per.size())
                        for (std::size_t k = 0; k < Kb && k < log_ph_per[a].size(); ++k)
                            v += m[k] * log_ph_per[a][k];
                    if (a < wp.size())
                        for (std::size_t k = 0; k < Kb && k < wp[a].size(); ++k)
                            v += wp[a][k][static_cast<std::size_t>(m[k])];
                    // a unit's classes draw on ONE remaining population, so a class mix may overdraw it
                    std::vector<int> nx = rem;
                    bool fits = true;
                    for (std::size_t k = 0; k < Kb; ++k) nx[b_unit_of[k]] -= m[k];
                    for (std::size_t u = 0; u < U; ++u) if (nx[u] < 0) fits = false;
                    if (fits) {
                        const std::size_t di = idx_of(nx);
                        if (!std::isfinite(Ln[di])) Ln[di] = v;
                        else { const double mx = std::max(Ln[di], v);
                               Ln[di] = mx + std::log(std::exp(Ln[di] - mx) + std::exp(v - mx)); }
                    }
                }
                std::size_t pos = 0;
                while (pos < Kb && m[pos] == av[pos]) { m[pos] = 0; ++pos; }
                if (pos == Kb) break;
                ++m[pos];
            }
        }
        L.swap(Ln);
    }
    std::vector<double> terms;
    for (std::size_t si = 0; si < nstate; ++si) {
        if (!std::isfinite(L[si])) continue;
        const std::vector<int> rem = sub_of(si);
        double v = L[si];
        bool stranded = false;
        for (std::size_t u = 0; u < U; ++u) {
            const double r = rem[u];
            if (u < close_log.size() && !close_log[u].empty())
                v += close_log[u][static_cast<std::size_t>(rem[u])];
            else if (m_rem_u[u] >= 1.0)
                v += std::lgamma(r + m_rem_u[u]) - std::lgamma(r + 1.0) - std::lgamma(m_rem_u[u]);
            else if (rem[u] > 0)
                stranded = true;  // leftovers with no share slot to go to
        }
        if (stranded) continue;
        terms.push_back(v);
    }
    if (terms.empty()) return NEG;
    double top = terms[0];
    for (double v : terms) top = std::max(top, v);
    double acc = 0.0;
    for (double v : terms) acc += std::exp(v - top);
    return top + std::log(acc);
}

/** Options the estimator reads; only the cutoff matters. */
struct CtmcSizeOptions {
    double cutoff = -1.0;  ///< < 0 or non-finite = not given, take the solver default
};

/**
 * Worst-case log state-space size of `sn`.
 *
 * @param sn  the struct, ideally after `sn_nonmarkov_toph`, since a
 *            non-Markovian service becomes phases the raw struct does not carry
 * @param opt size options; `cutoff` caps the jobs an open class holds, a negative or
 *            non-finite value taking the solver default
 * @return    natural log of the worst-case state count
 */
template <class T>
double ctmc_state_space_logsize(const qn::NetworkStruct<T>& sn,
                                const CtmcSizeOptions& opt = CtmcSizeOptions()) {
    using lang::RoutingStrategy;
    using lang::SchedStrategy;

    const std::size_t M = sn.nstations;
    const std::size_t K = sn.nclasses;
    if (M == 0 || K == 0) return 0.0;

    // The analyzer's own default for an open or mixed model, so the estimate is
    // taken against the space that would actually be built.
    double cutoff = opt.cutoff;
    if (!(cutoff > 0.0) || !std::isfinite(cutoff))
        cutoff = std::ceil(std::pow(6000.0, 1.0 / static_cast<double>(M * K)));

    // ORDERED BUFFERS, computed EXACTLY -- see the python twin for the measured
    // numbers. Omitting it under-priced gallery_mmap1_multiclass 311x; BOUNDING
    // it instead of computing it double counts and refused a working model.
    const auto is_share = [](SchedStrategy s) {
        return s == SchedStrategy::INF || s == SchedStrategy::PS || s == SchedStrategy::DPS ||
               s == SchedStrategy::GPS || s == SchedStrategy::PSPRIO ||
               s == SchedStrategy::DPSPRIO || s == SchedStrategy::GPSPRIO ||
               s == SchedStrategy::LPS;
    };
    std::vector<bool> is_buffered(K, true);
    std::size_t Kb = 0;
    for (std::size_t k = 0; k < K; ++k) {
        if (k < sn.issignal.size() && sn.issignal[k]) is_buffered[k] = false;
        if (is_buffered[k]) ++Kb;
    }
    // PREEMPT FAMILY. A preempt-family station stores the phase of EVERY job it
    // holds, the buffered ones as [class, phase] pairs, so a class-k job there is
    // phasessz(i,k) states on its own. Pricing only the jobs in service read a
    // FCFSPRPRIO queue with an Erlang-2 class as 6862 states at cutoff 6 against
    // 148863 enumerated. Such a station enters the ordered DP even with a single
    // buffered class, carrying the per-job phase weight there.
    const auto is_preempt = [](SchedStrategy s) {
        return s == SchedStrategy::FCFSPR || s == SchedStrategy::FCFSPI ||
               s == SchedStrategy::LCFSPR || s == SchedStrategy::LCFSPI ||
               s == SchedStrategy::FCFSPRPRIO || s == SchedStrategy::FCFSPIPRIO ||
               s == SchedStrategy::LCFSPRPRIO || s == SchedStrategy::LCFSPIPRIO ||
               s == SchedStrategy::RR;
    };
    const auto is_ordered = [&](std::size_t i) {
        const SchedStrategy s = sn.stations[i].sched;
        // a Matching station is priced by its own word count (log_match below)
        if (s == SchedStrategy::FCFM) return false;
        return is_preempt(s) || (Kb > 1 && !(s == SchedStrategy::EXT || is_share(s)));
    };
    const auto log_phases = [&](std::size_t i, std::size_t k) {
        const double p = static_cast<double>(sn.phasessz_of(i + 1, k + 1));
        return (std::isfinite(p) && p > 1.0) ? std::log(p) : 0.0;
    };
    std::size_t n_ord = 0;
    for (std::size_t i = 0; i < M; ++i)
        if (is_ordered(i)) ++n_ord;

    double log_nstates = 0.0;
    std::vector<double> nk_eff(K, 0.0);
    const std::vector<double>& njobs = sn.njobs();
    for (std::size_t k = 0; k < K; ++k)
        nk_eff[k] = (k < njobs.size() && std::isfinite(njobs[k])) ? njobs[k] : cutoff;

    const auto place = [&](double nk, double ms) {
        return std::lgamma(1.0 + nk + ms - 1.0) - std::lgamma(1.0 + ms - 1.0) -
               std::lgamma(1.0 + nk);
    };
    // A ZERO per-class capacity means the class is DISABLED at that station, so it
    // never occupies a slot and the placement term must spread it over the
    // stations that admit it, not over all M. ld_whittle_bandwidth disables each
    // of its three PS routes for the other two classes; counting all M=4 priced it
    // at C(9,6)^3 = 592704 states, 7852 GB under the quadratic byte model, and the
    // gate refused a model whose true space is 7^3 = 343 and solves at once.
    const auto disabled_at = [&](std::size_t i, std::size_t k) {
        return i < sn.classcap.size() && k < sn.classcap[i].size() && sn.classcap[i][k] == 0.0;
    };
    // ZERO VISITS IS THE SECOND WAY IN, and it is the state space generator's own
    // rule: a (station, class) pair whose chain visit ratio is zero gets capacity
    // 0 there, because a class the routing never delivers to a station cannot be
    // there. Only an SPN PLACE escapes, keeping its declared initial marking, so a
    // Place is left alone here too. Reading only classcap missed all of it, since
    // that zeroes a pair whose SERVICE RATE is NaN -- the class is disabled at the
    // station, not unrouted to it. A class that exists only as a switch target on
    // some departure arc has a good service rate everywhere and a visit ratio of
    // zero everywhere: a Source -> FCFS Queue -> Sink model with such a class was
    // priced at 184755 states against the 11 the generator enumerates, predicted
    // 17.62 GB, and had the gate refuse a model that solves in 0.05 s.
    // Visit rows are STATEFUL-node indexed, not station indexed. A pair the chain
    // never enters carries floating-point noise (~1e-17) rather than an exact 0,
    // which is the tolerance below, shared with the generator.
    const double kVisitZeroTol = 1.0e-12;
    std::vector<std::vector<bool>> never(M, std::vector<bool>(K, false));
    if (!sn.visits.empty() && !sn.chains.empty()) {
        for (std::size_t i = 0; i < M; ++i) {
            if (sn.stations[i].nodetype == lang::NodeType::Place) continue;
            const std::size_t nd = sn.node_of_station(i + 1);
            if (nd == 0) continue;
            const std::size_t isf1 = sn.stateful_index(nd);
            if (isf1 == 0) continue;
            const std::size_t isf = isf1 - 1;
            for (std::size_t k = 0; k < K; ++k) {
                std::size_t c = sn.nchains;
                for (std::size_t ci = 0; ci < sn.chains.size(); ++ci)
                    if (k < sn.chains[ci].size() && sn.chains[ci][k]) { c = ci; break; }
                if (c >= sn.visits.size()) continue;
                const auto& V = sn.visits[c];
                if (isf >= V.rows() || k >= V.cols()) continue;
                const double v = num_traits<T>::to_double(V(isf, k));
                if (std::isfinite(v) && std::fabs(v) < kVisitZeroTol) never[i][k] = true;
            }
        }
    }
    // MATCHING (FCFM). The local state is the ordered word of WAITING jobs, and
    // the waiting classes are always pairwise incompatible, since an arrival
    // compatible with a waiting job leaves with it. Pricing the station as an
    // ordered FCFS buffer counted every word over all K classes: a complete
    // graph on 3 classes at capacity 12 read 7.97e5 states against the 37 the
    // generator enumerates, 21 GB under the byte model, and the gate refused it
    // whenever the host had less than 35 GB free (test_matching_node, picard01,
    // 2026-12-03). The station is therefore taken out of the placement and
    // ordering terms and priced by its words.
    //
    // A word is at most W (class, patience phase) pairs. Every letter after the
    // first is of the first letter's class or of a class incompatible with it,
    // so with p_k patience phases and b_k = p_k + sum of p_j over the j
    // incompatible with k, words <= 1 + sum_k p_k * sum_{n<W} b_k^n: exact when
    // incompatibility is transitive, a complete graph included. An uncapped
    // station has only the empty word.
    double log_match = 0.0;
    for (std::size_t i = 0; i < M; ++i) {
        if (sn.stations[i].sched != SchedStrategy::FCFM) continue;
        for (std::size_t k = 0; k < K; ++k) never[i][k] = true;
        const long W = qn::matching::capacity(sn, i + 1);
        if (W < 1) continue;
        const std::vector<std::vector<bool>> G = qn::matching::compatibility(sn, i + 1);
        std::vector<double> ph(K, 1.0);
        for (std::size_t k = 0; k < K; ++k)
            ph[k] = static_cast<double>(qn::matching::phases(sn, i + 1, k, false).size());
        std::vector<double> terms(1, 0.0);
        for (std::size_t k = 0; k < K; ++k) {
            double b = ph[k];
            for (std::size_t j = 0; j < K; ++j)
                if (j != k && !(k < G.size() && j < G[k].size() && G[k][j])) b += ph[j];
            const double lb = std::log(b);
            // log sum_{n=0}^{W-1} b^n, the largest term taken out
            const double top = static_cast<double>(W - 1) * lb;
            double acc = 0.0;
            for (long n = 0; n < W; ++n) acc += std::exp(static_cast<double>(n) * lb - top);
            terms.push_back(std::log(ph[k]) + top + std::log(acc));
        }
        double top = terms[0];
        for (double v : terms) top = std::max(top, v);
        double acc = 0.0;
        for (double v : terms) acc += std::exp(v - top);
        log_match += top + std::log(acc);
    }
    const auto admits = [&](std::size_t i, std::size_t k) {
        return !disabled_at(i, k) && !never[i][k];
    };
    const auto admitting_count = [&](std::size_t k) {
        std::size_t n = 0;
        for (std::size_t i = 0; i < M; ++i)
            if (admits(i, k)) ++n;
        return n;
    };
    const auto admitting_all = [&](std::size_t k) {
        const std::size_t n = admitting_count(k);
        return n < 1 ? std::size_t(1) : n;
    };
    const auto admitting_rem = [&](std::size_t k) {
        std::size_t n = 0;
        for (std::size_t i = 0; i < M; ++i) {
            if (is_ordered(i)) continue;
            if (admits(i, k)) ++n;
        }
        return n;
    };
    // A class no station admits holds no job anywhere, so its population is zero
    // rather than the cutoff; leaving it at the cutoff made the class occupy
    // ordered buffers it can never enter.
    for (std::size_t k = 0; k < K; ++k)
        if (nk_eff[k] > 0.0 && admitting_count(k) == 0) nk_eff[k] = 0.0;
    // AN OPEN CLASS HOLDS AT MOST nk_eff JOBS, not exactly nk_eff: the generator enumerates 0..cutoff of them. The
    // Source played that slack bin only for a class it emits; a class that exists only as a switch target downstream
    // (a cache's hit and miss classes) has zero visits at the Source and was priced at ONE placement: an open LRU
    // cache feeding a Delay and a PS queue read 24 states against 11616. So an open class takes C(n+M', M') over the
    // M' non-Source stations admitting it, a closed one C(n+M-1, M-1) over all of them (MATLAB ctmc_placement_term).
    const auto placement_term = [&](std::size_t k, double n) {
        const bool is_open = !(k < njobs.size() && std::isfinite(njobs[k]));
        if (!is_open) return place(n, static_cast<double>(admitting_all(k)));
        std::size_t mopen = 0;
        for (std::size_t i = 0; i < M; ++i)
            if (sn.stations[i].sched != SchedStrategy::EXT && admits(i, k)) ++mopen;
        const double mo = static_cast<double>(mopen);
        return std::lgamma(1.0 + n + mo) - std::lgamma(1.0 + mo) - std::lgamma(1.0 + n);
    };

    // CLOSED CHAINS THAT SWITCH CLASS conserve their population per CHAIN, not per class: LINE gives the reference
    // class all N jobs and the switch targets none, so per-class terms placed N jobs over the reference class's
    // stations and NONE over the targets'. A closed cache loop (Delay -> Cache -> Delay, hit/miss classes back, 10
    // items capacity 3) read 2880 states against 4320, a closed switching tandem 4 against 10. Such a chain is ONE
    // population unit: its N jobs spread over every admitted (station, class) pair, C(N+P-1, P-1), and at an ordered
    // station the DP sums over the chain's class mixes there. Each class of the chain may hold up to N jobs, which
    // also bounds its phase and capacity terms (MATLAB ctmc_state_space_logsize.m, _kb/06).
    std::vector<std::size_t> unit_of(K, 0);
    std::vector<std::vector<std::size_t>> unit_cls;
    for (std::size_t ci = 0; ci < sn.chains.size(); ++ci) {
        std::vector<std::size_t> cls;
        for (std::size_t k = 0; k < K && k < sn.chains[ci].size(); ++k)
            if (sn.chains[ci][k] && k < njobs.size() && std::isfinite(njobs[k]) && admitting_count(k) > 0)
                cls.push_back(k);
        if (cls.size() > 1) {
            double ntot = 0.0;
            for (std::size_t k : cls) ntot += njobs[k];
            unit_cls.push_back(cls);
            for (std::size_t k : cls) { nk_eff[k] = ntot; unit_of[k] = unit_cls.size(); }
        }
    }
    for (std::size_t k = 0; k < K; ++k)
        if (unit_of[k] == 0) { unit_cls.push_back(std::vector<std::size_t>{k}); unit_of[k] = unit_cls.size(); }
    // unit_of is 1-based from here on; unit_cls[unit_of[k] - 1] holds class k
    const auto unit_closed = [&](std::size_t u) {
        const std::size_t k = unit_cls[u][0];
        return k < njobs.size() && std::isfinite(njobs[k]);
    };

    // PHASES ARE PRICED PER PLACEMENT, NOT AT FULL OCCUPANCY. A station keeps the
    // phases of the jobs it is SERVING, so m class-k jobs at station i carry
    // C(s+P-1, P-1) phase configurations, s = m at a sharing station and min(m, c)
    // elsewhere. Multiplying every station's factor at its own maximum occupancy,
    // as a separate term, priced configurations in which every station holds the
    // whole population at once: sdroute_twoclasses_closed read 9504 against the
    // 1980 the generator enumerates. lw[i][k][m] is the log weight and it rides
    // with the placement it belongs to. A MAP (or MMPP2) class at a FCFS station
    // also keeps its carried phase (the memory local variable): P values while no
    // class-k job is served, determined by the served phase at a single server,
    // and P values beside the pair form (at most P^2 pairs) at a multiserver
    // station. A Source and a preempt-family station weigh 0 here: the source's
    // arrival phase stays a separate factor below, and the preempt family prices
    // every job's phase in the ordered DP (MATLAB LW, python _log_weight).
    int nmax = 0;
    for (std::size_t k = 0; k < K; ++k)
        if (std::isfinite(nk_eff[k])) nmax = std::max(nmax, static_cast<int>(std::floor(nk_eff[k])));
    std::vector<std::vector<std::vector<double>>> lw(
        M, std::vector<std::vector<double>>(K, std::vector<double>(static_cast<std::size_t>(nmax) + 1, 0.0)));
    for (std::size_t i = 0; i < M; ++i) {
        const SchedStrategy sched = sn.stations[i].sched;
        if (sched == SchedStrategy::EXT || is_preempt(sched)) continue;
        const double c = sn.stations[i].nservers;
        const bool share = is_share(sched);
        for (std::size_t k = 0; k < K; ++k) {
            if (!admits(i, k)) continue;
            double p = static_cast<double>(sn.phasessz_of(i + 1, k + 1));
            if (!std::isfinite(p) || p < 1.0) p = 1.0;
            bool is_map = false;
            if (sched == SchedStrategy::FCFS) {
                const lang::ProcessType pt = sn.procid(i + 1, k + 1);
                is_map = pt == lang::ProcessType::MAP || pt == lang::ProcessType::MMPP2;
            }
            for (int m = 0; m <= nmax; ++m) {
                const double dm = static_cast<double>(m);
                const double srv = (share || !std::isfinite(c)) ? dm : std::min(dm, c);
                double v = 0.0;
                if (is_map) {
                    if (m == 0) {
                        v = std::log(p);
                    } else if (std::isfinite(c) && c <= 1.0) {
                        v = std::lgamma(srv + p) - std::lgamma(p) - std::lgamma(srv + 1.0);
                    } else {
                        const double pq = p * p;
                        v = std::lgamma(srv + pq) - std::lgamma(pq) - std::lgamma(srv + 1.0) + std::log(p);
                    }
                } else if (p > 1.0) {
                    v = std::lgamma(srv + p) - std::lgamma(p) - std::lgamma(srv + 1.0);
                }
                lw[i][k][static_cast<std::size_t>(m)] = v;
            }
        }
    }
    // Log series, t = 0..n, of the weighted placements of t jobs over the
    // (station, class) slots; empty when every slot has unit weight up to n, where
    // the caller's plain binomial applies (python _weighted_series).
    const auto weighted_series = [&](const std::vector<std::pair<std::size_t, std::size_t>>& slots,
                                     double nd) -> std::vector<double> {
        const int n = static_cast<int>(std::floor(nd));
        std::vector<bool> isw(slots.size(), false);
        std::size_t nw = 0;
        for (std::size_t s = 0; s < slots.size(); ++s) {
            const std::vector<double>& w = lw[slots[s].first][slots[s].second];
            for (int m = 0; m <= n && static_cast<std::size_t>(m) < w.size(); ++m)
                if (w[static_cast<std::size_t>(m)] != 0.0) { isw[s] = true; break; }
            if (isw[s]) ++nw;
        }
        if (nw == 0) return std::vector<double>();
        if (n > kPhaseSeriesMax) {
            // every slot at its largest weight (the weight never decreases with m), an upper bound
            double top = 0.0;
            for (std::size_t s = 0; s < slots.size(); ++s)
                if (isw[s]) top += lw[slots[s].first][slots[s].second][static_cast<std::size_t>(n)];
            std::vector<double> ser = log_unit_series(slots.size(), n);
            for (double& v : ser) v += top;
            return ser;
        }
        std::vector<double> ser = log_unit_series(slots.size() - nw, n);
        for (std::size_t s = 0; s < slots.size(); ++s)
            if (isw[s]) ser = log_conv(ser, lw[slots[s].first][slots[s].second], n);
        return ser;
    };
    // (station, class) slots: mode 0 every station, 1 the non-Source ones, 2 the non-ordered ones
    const auto station_in = [&](std::size_t i, int mode) {
        if (mode == 1) return sn.stations[i].sched != SchedStrategy::EXT;
        if (mode == 2) return !is_ordered(i);
        return true;
    };
    const auto unit_slots = [&](const std::vector<std::size_t>& cls, int mode) {
        std::vector<std::pair<std::size_t, std::size_t>> slots;
        for (std::size_t i = 0; i < M; ++i) {
            if (!station_in(i, mode)) continue;
            for (std::size_t k : cls)
                if (admits(i, k)) slots.push_back(std::make_pair(i, k));
        }
        return slots;
    };
    // Placements of one class: placement_term when every slot has unit phase
    // weight, else the weighted series (AT MOST n open jobs over the non-Source
    // stations, EXACTLY n closed jobs over all).
    const auto class_placement = [&](std::size_t k, double n) -> double {
        const bool is_open = !(k < njobs.size() && std::isfinite(njobs[k]));
        const std::vector<double> ser = weighted_series(unit_slots(std::vector<std::size_t>{k}, is_open ? 1 : 0), n);
        if (ser.empty()) return placement_term(k, n);
        if (!is_open) return ser[static_cast<std::size_t>(std::floor(n))];
        double top = -std::numeric_limits<double>::infinity();
        for (double v : ser) top = std::max(top, v);
        double acc = 0.0;
        for (double v : ser)
            if (std::isfinite(v)) acc += std::exp(v - top);
        return top + std::log(acc);
    };

    // Placements and buffer orderings with per-class populations nk.
    const auto placement_block = [&](const std::vector<double>& nk) -> double {
        double lp = 0.0;
        if (n_ord == 0) {
            for (std::size_t u = 0; u < unit_cls.size(); ++u) {
                const std::vector<std::size_t>& cls = unit_cls[u];
                if (cls.size() == 1) { lp += class_placement(cls[0], nk[cls[0]]); continue; }
                const double n = nk[cls[0]];
                const std::vector<double> ser = weighted_series(unit_slots(cls, 0), n);
                if (!ser.empty()) { lp += ser[static_cast<std::size_t>(std::floor(n))]; continue; }
                double P = 0.0;
                for (std::size_t k : cls) P += static_cast<double>(admitting_count(k));
                P = std::max(P, 1.0);
                lp += std::lgamma(n + P) - std::lgamma(P) - std::lgamma(n + 1.0);
            }
            return lp;
        }
        for (std::size_t k = 0; k < K; ++k)
            if (!is_buffered[k]) lp += class_placement(k, nk[k]);
        std::vector<int> njb;
        std::vector<std::size_t> bunits;  // 0-based unit ids, first-seen order over the buffered classes
        std::vector<std::size_t> b_unit_of;
        for (std::size_t k = 0; k < K; ++k) {
            if (!is_buffered[k]) continue;
            njb.push_back(static_cast<int>(std::floor(nk[k])));
            const std::size_t u = unit_of[k] - 1;
            std::size_t bu = 0;
            while (bu < bunits.size() && bunits[bu] != u) ++bu;
            if (bu == bunits.size()) bunits.push_back(u);
            b_unit_of.push_back(bu);
        }
        std::vector<int> nj_u;
        std::vector<double> m_rem_u;
        double grid = 1.0;
        for (std::size_t u : bunits) {
            const int n = static_cast<int>(std::floor(nk[unit_cls[u][0]]));
            nj_u.push_back(n);
            grid *= static_cast<double>(n) + 1.0;
            double mr = 0.0;
            for (std::size_t k : unit_cls[u]) mr += static_cast<double>(admitting_rem(k));
            m_rem_u.push_back(mr);
        }
        if (grid <= kOrderGridMax) {
            std::vector<std::vector<int>> caps_per;
            std::vector<std::vector<double>> log_ph_per;
            std::vector<std::vector<int>> lev_per;
            std::vector<double> cap_tot;
            for (std::size_t i = 0; i < M; ++i) {
                if (!is_ordered(i)) continue;
                std::vector<double> lph;
                for (std::size_t k = 0; k < K; ++k)
                    if (is_buffered[k]) lph.push_back(is_preempt(sn.stations[i].sched) ? log_phases(i, k) : 0.0);
                log_ph_per.push_back(lph);
                std::vector<int> lev;
                if (sn.stations[i].sched == SchedStrategy::LCFSPRIO)
                    for (std::size_t k = 0; k < K; ++k)
                        if (is_buffered[k]) lev.push_back(k < sn.classes.size() ? sn.classes[k].prio : 0);
                lev_per.push_back(lev);
                std::vector<int> per;
                std::size_t bi = 0;
                for (std::size_t k = 0; k < K; ++k)
                    if (is_buffered[k]) {
                        int c = njb[bi];
                        if (i < sn.classcap.size() && k < sn.classcap[i].size() &&
                            std::isfinite(sn.classcap[i][k]))
                            c = std::min(c, static_cast<int>(std::floor(sn.classcap[i][k])));
                        if (!admits(i, k)) c = 0;
                        per.push_back(c);
                        ++bi;
                    }
                caps_per.push_back(per);
                const double c = sn.stations[i].cap;
                cap_tot.push_back(std::isfinite(c) && c >= 0
                                      ? std::floor(c) : std::numeric_limits<double>::infinity());
            }
            // phase weights at the ordered stations, and the weighted placements of
            // each unit over its remaining slots (empty where every slot has unit weight)
            std::vector<std::vector<std::vector<double>>> wp;
            for (std::size_t i = 0; i < M; ++i) {
                if (!is_ordered(i)) continue;
                std::vector<std::vector<double>> row;
                for (std::size_t k = 0; k < K; ++k)
                    if (is_buffered[k]) row.push_back(lw[i][k]);
                wp.push_back(row);
            }
            std::vector<std::vector<double>> close_log;
            for (std::size_t bu = 0; bu < bunits.size(); ++bu)
                close_log.push_back(weighted_series(unit_slots(unit_cls[bunits[bu]], 2),
                                                    static_cast<double>(nj_u[bu])));
            return lp + log_ordered_joint(caps_per, cap_tot, nj_u, b_unit_of, m_rem_u, log_ph_per, lev_per, wp,
                                          close_log);
        }
        double total = 0.0;
        for (int c : njb) total += c;
        const std::size_t nb = njb.size();
        if (nb > 1) {  // one class has a single sequence; only a preempt station gets here with it
            const double lkb = std::log(static_cast<double>(nb));
            lp += static_cast<double>(n_ord) *
                  ((total + 1.0) * lkb - std::log(static_cast<double>(nb) - 1.0) +
                   std::log1p(-std::exp(-(total + 1.0) * lkb)));
        }
        for (std::size_t i = 0; i < M; ++i)
            if (is_preempt(sn.stations[i].sched))
                for (std::size_t k = 0; k < K; ++k)
                    if (is_buffered[k]) lp += nk[k] * log_phases(i, k);
        for (std::size_t k = 0; k < K; ++k)
            if (is_buffered[k]) {
                const std::size_t mk = admitting_rem(k);
                if (mk < 1) continue;
                const std::vector<double> ser = weighted_series(unit_slots(std::vector<std::size_t>{k}, 2), nk[k]);
                if (!ser.empty())
                    lp += ser[static_cast<std::size_t>(std::floor(nk[k]))];
                else
                    lp += place(nk[k], static_cast<double>(mk));
            }
        // an ordered station's phases at its largest occupancy (the weight never decreases with m)
        for (std::size_t i = 0; i < M; ++i)
            if (is_ordered(i))
                for (std::size_t k = 0; k < K; ++k)
                    if (is_buffered[k]) lp += lw[i][k][static_cast<std::size_t>(std::floor(nk[k]))];
        return lp;
    };

    // A CACHE'S IN-TRANSIT SLOT holds no job or one job of a class visiting the cache. A closed job held there is
    // NOT at a station, so it is taken out of its chain's population and the placements are SUMMED over the slot
    // states; multiplying them by (1 + nin) counted that job twice and read the closed cache loop at 2x truth. An
    // open job's truncated population is not reduced, as the generator enumerates it.
    std::vector<std::vector<std::size_t>> transit;  // per Cache node, the visiting classes
    for (const auto& kv : sn.nodeparam) {
        const std::size_t ind = kv.first;
        if (ind == 0 || ind > sn.nodes.size() || sn.nodes[ind - 1].nodetype != lang::NodeType::Cache) continue;
        if (kv.second.nitems == 0) continue;
        std::vector<std::size_t> cls;
        const std::size_t isf1 = sn.stateful_index(ind);
        if (isf1 > 0 && !sn.visits.empty()) {
            for (std::size_t k = 0; k < K; ++k) {
                std::size_t c = sn.chains.size();
                for (std::size_t ci = 0; ci < sn.chains.size(); ++ci)
                    if (k < sn.chains[ci].size() && sn.chains[ci][k]) { c = ci; break; }
                if (c >= sn.visits.size()) continue;
                const auto& V = sn.visits[c];
                if (isf1 - 1 >= V.rows() || k >= V.cols()) continue;
                if (num_traits<T>::to_double(V(isf1 - 1, k)) > kVisitZeroTol) cls.push_back(k);
            }
        }
        transit.push_back(cls);
    }
    // per cache: (unit + 1, weight) options, unit 0 = empty slot of weight 1; weight = #visiting classes of the unit
    std::vector<std::vector<std::pair<std::size_t, double>>> topts;
    double combos = 1.0;
    for (const auto& cls : transit) {
        std::vector<std::pair<std::size_t, double>> o{{0, 1.0}};
        for (std::size_t k : cls) {
            const std::size_t u1 = unit_of[k];
            bool found = false;
            for (auto& e : o)
                if (e.first == u1) { e.second += 1.0; found = true; }
            if (!found) o.push_back({u1, 1.0});
        }
        combos *= static_cast<double>(o.size());
        topts.push_back(o);
    }
    if (transit.empty() || combos > 4096.0) {
        log_nstates += placement_block(nk_eff);
        for (const auto& cls : transit) log_nstates += std::log(1.0 + static_cast<double>(cls.size()));
    } else {
        std::vector<double> vals;
        std::vector<std::size_t> pick(topts.size(), 0);
        for (;;) {
            std::vector<double> nk = nk_eff;
            double lw_transit = 0.0;  // not "lw": that name is the phase-weight table above
            bool ok = true;
            for (std::size_t t = 0; t < topts.size(); ++t) {
                const std::size_t u1 = topts[t][pick[t]].first;
                if (u1 == 0) continue;
                lw_transit += std::log(topts[t][pick[t]].second);
                const std::size_t u = u1 - 1;
                if (unit_closed(u)) {
                    for (std::size_t k : unit_cls[u]) nk[k] -= 1.0;
                    if (nk[unit_cls[u][0]] < 0.0) ok = false;
                }
            }
            if (ok) vals.push_back(lw_transit + placement_block(nk));
            std::size_t pos = 0;
            while (pos < topts.size() && pick[pos] + 1 == topts[pos].size()) { pick[pos] = 0; ++pos; }
            if (pos == topts.size()) break;
            ++pick[pos];
        }
        double top = vals[0];
        for (double v : vals) top = std::max(top, v);
        double acc = 0.0;
        for (double v : vals) acc += std::exp(v - top);
        log_nstates += top + std::log(acc);
    }

    // A sharing discipline can hold every job in service at once; a queueing one
    // holds at most its server count.
    for (std::size_t i = 1; i <= M; ++i) {
        const SchedStrategy sched = sn.stations[i - 1].sched;
        const bool share = sched == SchedStrategy::INF || sched == SchedStrategy::PS ||
                           sched == SchedStrategy::DPS || sched == SchedStrategy::GPS ||
                           sched == SchedStrategy::PSPRIO || sched == SchedStrategy::DPSPRIO ||
                           sched == SchedStrategy::GPSPRIO || sched == SchedStrategy::LPS;
        if (sched != SchedStrategy::EXT) continue;  // priced with the placements, see lw above
        for (std::size_t r = 1; r <= K; ++r) {
            const double p = static_cast<double>(sn.phasessz_of(i, r));
            if (!std::isfinite(p) || p <= 1.0 || !admits(i - 1, r - 1)) continue;  // no job, no phase to keep
            double m;
            if (sched == SchedStrategy::EXT)
                m = 1.0;
            else if (share)
                m = nk_eff[r - 1];
            else
                m = std::min(nk_eff[r - 1], sn.stations[i - 1].nservers);
            if (!std::isfinite(m)) m = nk_eff[r - 1];
            log_nstates += std::lgamma(1.0 + m + p - 1.0) - std::lgamma(1.0 + p - 1.0) -
                           std::lgamma(1.0 + m);
        }
    }

    // Round-robin routing is stateful: the pointer over the outgoing links is
    // part of the state, one value per outgoing link of `sn.connmatrix`, as the
    // reference reads it and as the generator enumerates the pointer (MATLAB
    // State.spaceLocalVars, over `outlinks = find(connmatrix(ind,:))`). The
    // out-degree used to come from `downstream_stations`, which walks past
    // stateless nodes and never counts the node itself, so a Delay dispatching
    // round-robin over itself and two queues (sdroute_twoclasses_closed) read 2
    // links against the reference's 3 and the estimate fell BELOW the space.
    const Matrix<double> conn = sn.connmatrix();
    for (std::size_t ind = 1; ind <= sn.nodes.size(); ++ind) {
        const std::vector<RoutingStrategy>& rt_i = sn.nodes[ind - 1].routing;
        std::size_t nrr = 0;
        for (std::size_t r = 0; r < K && r < rt_i.size(); ++r)
            if (rt_i[r] == RoutingStrategy::RROBIN) ++nrr;
        std::size_t nout = 0;
        if (ind - 1 < conn.rows())
            for (std::size_t j = 0; j < conn.cols(); ++j)
                if (conn(ind - 1, j) != 0.0) ++nout;
        if (nrr > 0 && nout > 1)
            log_nstates += static_cast<double>(nrr) * std::log(static_cast<double>(nout));
        // A WRROBIN pointer is a POSITION in the weighted cycle (each outlink repeated by its rounded weight,
        // sn.rr_weighted_outlinks, the positions the generator enumerates), so it takes as many values as the cycle
        // is long: weights [3 1] give 4 positions over 2 links. Pricing it at log(nout) under-counted the space
        // whenever a weight exceeded 1.
        for (std::size_t r = 0; r < K && r < rt_i.size(); ++r) {
            if (rt_i[r] != RoutingStrategy::WRROBIN) continue;
            const std::size_t ncyc = sn.rr_weighted_outlinks(ind, r + 1).size();
            if (ncyc > 1) log_nstates += std::log(static_cast<double>(ncyc));
        }
    }

    // 5. cache content: a Cache node keeps the ORDERED placement of C = sum(itemcap) distinct items out of n,
    //    n!/(n-C)! local states, times the subsets of at most retrieval_capacity of the other n-C items in its
    //    retrieval system. Leaving it out priced an open LRU cache (10 items, capacity 3) as if it had one local
    //    state and let a chain 720 times larger run.
    for (const auto& kv : sn.nodeparam) {
        const std::size_t ind = kv.first;
        if (ind == 0 || ind > sn.nodes.size() || sn.nodes[ind - 1].nodetype != lang::NodeType::Cache) continue;
        const qn::CacheParam<T>& cp = kv.second;
        if (cp.nitems == 0) continue;
        const double n = static_cast<double>(cp.nitems);
        double csum = 0.0;
        for (int c : cp.itemcap) csum += c;
        const double C = std::min(csum, n);
        log_nstates += std::lgamma(n + 1.0) - std::lgamma(n - C + 1.0);
        // the job in transit is priced with the placements above, summed over the slot states
        if (cp.retrieval_capacity > 0) {
            const double rest = n - C;
            const double smax = std::min(static_cast<double>(cp.retrieval_capacity), rest);
            std::vector<double> lt;
            for (double sv = 0.0; sv <= smax; sv += 1.0)
                lt.push_back(std::lgamma(rest + 1.0) - std::lgamma(sv + 1.0) - std::lgamma(rest - sv + 1.0));
            double top = lt[0];
            for (double v : lt) top = std::max(top, v);
            double acc = 0.0;
            for (double v : lt) acc += std::exp(v - top);
            log_nstates += top + std::log(acc);
        }
    }

    // 6. TRUNCATED FORK-JOIN. An open chain through a Fork, or a quorum join, is
    //    solved over T = cutoff sibling tags (`qn::fj_tag`), and every tag can sit
    //    at every station of its branch: the reachable space carries the SET
    //    (sharing station) or the SEQUENCE (ordered station) of tags held there,
    //    which the placement count above never sees (python `_fj_tag_log_size`).
    //    A closed chain through a standard join is priced by the placements.
    for (std::size_t p = 0; p < sn.fj.size(); ++p) {
        const std::size_t f = sn.fj[p].first, j = sn.fj[p].second;
        if (f == 0 || j == 0 || f > sn.nodes.size() || sn.rtnodes.rows() < sn.nodes.size() * K) continue;
        for (std::size_t r = 0; r < K; ++r) {
            std::vector<std::size_t> heads;
            for (std::size_t c = 1; c <= sn.nodes.size(); ++c)
                if (num_traits<T>::to_double(sn.rtnodes((f - 1) * K + r, (c - 1) * K + r)) > 0)
                    heads.push_back(c);
            if (heads.size() < 2) continue;
            const bool quorum = ::line::sn::sn_join_quorum(sn, j, heads.size()) < heads.size();
            const bool closed = r < njobs.size() && std::isfinite(njobs[r]);
            if (closed && !quorum) continue;
            const double Tt = std::max(cutoff, closed ? njobs[r] : 0.0);
            std::vector<bool> seen(sn.nodes.size() + 1, false);
            std::vector<std::size_t> frontier = heads;
            while (!frontier.empty()) {
                const std::size_t nd = frontier.back();
                frontier.pop_back();
                if (nd == j || seen[nd]) continue;
                seen[nd] = true;
                for (std::size_t c = 1; c <= sn.nodes.size(); ++c)
                    if (num_traits<T>::to_double(sn.rtnodes((nd - 1) * K + r, (c - 1) * K + r)) > 0)
                        frontier.push_back(c);
            }
            for (std::size_t nd = 1; nd <= sn.nodes.size(); ++nd) {
                if (!seen[nd] || sn.nodes[nd - 1].station == 0) continue;
                if (is_share(sn.stations[sn.nodes[nd - 1].station - 1].sched)) {
                    log_nstates += Tt * std::log(2.0);
                } else {
                    // sequences of distinct tags: sum_k T!/(T-k)!
                    std::vector<double> lt;
                    for (double k = 0.0; k <= Tt; k += 1.0)
                        lt.push_back(std::lgamma(Tt + 1.0) - std::lgamma(Tt - k + 1.0));
                    double top = lt[0];
                    for (double v : lt) top = std::max(top, v);
                    double acc = 0.0;
                    for (double v : lt) acc += std::exp(v - top);
                    log_nstates += top + std::log(acc);
                }
            }
        }
    }

    return log_nstates + log_match;
}

}  // namespace mc
}  // namespace line

#endif  // LINE_API_MC_CTMC_STATE_SPACE_LOGSIZE_H
