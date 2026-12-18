/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_QN_MATCHING_STATION_H
#define LINE_LANG_QN_MATCHING_STATION_H

/**
 * State-space helpers for a Matching (SchedStrategy::FCFM) station, the FCFM
 * stochastic matching model of Comte (2022). Port of `MatchingStation.java`
 * (MATLAB `State.matchingSpace`, `State.matchingPhases`,
 * `State.afterEventStationMatching`, `solver_ctmc_matching_tput`).
 *
 * THE LOCAL STATE is the ordered word of waiting jobs, oldest first, as
 * (class, patience phase) pairs (both 1-based), zero-padded to the capacity W,
 * followed by the node's routing variables: [c_1 k_1 ... c_W k_W | vars]. The
 * waiting classes always form an independent set of the compatibility graph
 * (`Station::compatibility`).
 *
 * - ARV (passive): a class-r arrival is matched with the OLDEST waiting job of
 *   a class s with G(r,s) = 1, which leaves the word; the arrival never enters.
 *   Both leave in the same transition, so no vanishing state arises. With no
 *   compatible job waiting the arrival is appended in a patience phase drawn
 *   from the initial vector of its patience law, or lost when the word holds W
 *   jobs.
 * - PHASE: a waiting class-r job moves between the transient phases of its
 *   phase-type patience (D0 off-diagonal).
 * - RENEGE: a waiting class-r job in phase k abandons at rate sum(D1(k,:)).
 * - DEP: none. Matched jobs leave inside the ARV transition; their throughput
 *   is recovered from the stationary distribution by `matching_tput`.
 *
 * The successor rows are returned through plain vectors so this header does
 * not depend on state_events.h (state.h includes it for the marginals).
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "line/api/mam/map_moment.h"
#include "line/lang/distribution.h"
#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"
#include "line/util/error.h"

namespace line {
namespace qn {
namespace matching {

/** True when station `ist` (1-based) is a Matching (FCFM) station. */
template <class T>
bool is_matching(const NetworkStruct<T>& sn, std::size_t ist) {
    return ist >= 1 && ist <= sn.stations.size() &&
           sn.stations[ist - 1].sched == lang::SchedStrategy::FCFM;
}

/** True when node `ind` (1-based) is a Matching (FCFM) station. */
template <class T>
bool is_matching_node(const NetworkStruct<T>& sn, std::size_t ind) {
    if (ind == 0 || ind > sn.nodes.size()) return false;
    return is_matching(sn, sn.nodes[ind - 1].station);
}

/** Compatibility graph of Matching station `ist` (1-based), R x R. */
template <class T>
std::vector<std::vector<bool>> compatibility(const NetworkStruct<T>& sn, std::size_t ist) {
    const std::size_t R = sn.nclasses;
    std::vector<std::vector<bool>> G(R, std::vector<bool>(R, false));
    const std::vector<std::vector<bool>>& C = sn.stations[ist - 1].compatibility;
    for (std::size_t r = 0; r < R && r < C.size(); ++r)
        for (std::size_t s = 0; s < R && s < C[r].size(); ++s) G[r][s] = C[r][s];
    return G;
}

/** Capacity of station `ist` (1-based), or -1 when the station is uncapped. */
template <class T>
long capacity(const NetworkStruct<T>& sn, std::size_t ist) {
    const double cap = ist <= sn.cap.size() ? sn.cap[ist - 1] : std::numeric_limits<double>::infinity();
    if (!std::isfinite(cap) || cap >= static_cast<double>(std::numeric_limits<int>::max())) return -1;
    return static_cast<long>(cap);
}

/** Whether class `r` (0-based) reneges at station `ist` (1-based). */
template <class T>
bool has_patience(const NetworkStruct<T>& sn, std::size_t ist, std::size_t r) {
    const Station<T>& st = sn.stations[ist - 1];
    if (r >= st.impatience.size() || st.impatience[r] != lang::ImpatienceType::RENEGING) return false;
    return r < st.patience.size() && !st.patience[r].disabled &&
           st.patience[r].type != lang::ProcessType::DISABLED;
}

/** The (D0, D1) representation of the class-r patience at station `ist`. */
template <class T>
mam::Map<T> patience_map(const NetworkStruct<T>& sn, std::size_t ist, std::size_t r) {
    try {
        return lang::dist_to_map(sn.stations[ist - 1].patience[r]);
    } catch (const Error&) {
        throw UnsupportedError(ErrorKind{"Patience"},
            "A Matching node supports only Markovian (phase-type) patience distributions.");
    }
}

/**
 * Patience phases (1-based) a waiting class-r job can be in: {1} without
 * patience, otherwise 1..K, or only the phases with positive initial
 * probability when `initial_only` is true.
 */
template <class T>
std::vector<std::size_t> phases(const NetworkStruct<T>& sn, std::size_t ist, std::size_t r,
                                bool initial_only) {
    if (!has_patience(sn, ist, r)) return std::vector<std::size_t>(1, 1);
    const mam::Map<T> p = patience_map(sn, ist, r);
    const std::size_t K = p.D0.rows();
    std::vector<std::size_t> ph;
    if (!initial_only) {
        for (std::size_t k = 0; k < K; ++k) ph.push_back(k + 1);
        return ph;
    }
    const std::vector<T> alpha = mam::map_pie(p);
    for (std::size_t k = 0; k < K; ++k)
        if (num_traits<T>::to_double(alpha[k]) > 0) ph.push_back(k + 1);
    return ph;
}

/** Initial patience phases (1-based) of a new class-r job and their probabilities. */
template <class T>
std::pair<std::vector<std::size_t>, std::vector<T>> entry(const NetworkStruct<T>& sn,
                                                         std::size_t ist, std::size_t r) {
    std::pair<std::vector<std::size_t>, std::vector<T>> out;
    if (!has_patience(sn, ist, r)) {
        out.first.push_back(1);
        out.second.push_back(num_traits<T>::from_int(1));
        return out;
    }
    const mam::Map<T> p = patience_map(sn, ist, r);
    const std::vector<T> alpha = mam::map_pie(p);
    T tot = num_traits<T>::from_int(0);
    for (std::size_t k = 0; k < alpha.size(); ++k)
        if (num_traits<T>::to_double(alpha[k]) > 0) tot += alpha[k];
    for (std::size_t k = 0; k < alpha.size(); ++k)
        if (num_traits<T>::to_double(alpha[k]) > 0) {
            out.first.push_back(k + 1);
            out.second.push_back(T(alpha[k] / tot));
        }
    return out;
}

/**
 * Local states of Matching station `ist` (1-based) with per-class waiting
 * counts `n`, WITHOUT the trailing routing variables. A count vector whose
 * support is not an independent set of G, or that exceeds the capacity, has no
 * state. With `initial_only` only the patience phases a new job can start in
 * are listed. An uncapped node has only the empty state (one zero pair), which
 * is all SolverNC needs; any non-empty marginal there is refused.
 */
template <class T>
std::vector<std::vector<T>> space(const NetworkStruct<T>& sn, std::size_t ist,
                                  const std::vector<std::size_t>& n, bool initial_only) {
    const std::size_t R = sn.nclasses;
    long W = capacity(sn, ist);
    std::size_t total = 0;
    for (std::size_t r = 0; r < R && r < n.size(); ++r) total += n[r];
    if (W < 0) {
        if (total > 0)
            throw InputError(
                "A Matching node requires a finite capacity (setCap) for state-space generation.");
        W = 1;
    }
    const std::size_t w2 = 2 * static_cast<std::size_t>(W);
    std::vector<std::vector<T>> out;
    if (total == 0) {
        out.push_back(std::vector<T>(w2, num_traits<T>::from_int(0)));
        return out;
    }
    if (total > static_cast<std::size_t>(W)) return out;
    const std::vector<std::vector<bool>> G = compatibility(sn, ist);
    std::vector<std::size_t> supp;
    for (std::size_t r = 0; r < R; ++r)
        if (n[r] > 0) supp.push_back(r);
    for (std::size_t a : supp)
        for (std::size_t b : supp)
            if (G[a][b]) return out;  // compatible jobs never wait together
    std::vector<std::size_t> word;
    for (std::size_t r : supp)
        for (std::size_t j = 0; j < n[r]; ++j) word.push_back(r + 1);
    std::vector<std::vector<std::size_t>> ph(R);
    for (std::size_t r : supp) ph[r] = phases(sn, ist, r, initial_only);
    // `word` is built class-major, hence sorted: next_permutation walks every
    // distinct ordering of the multiset exactly once.
    do {
        std::vector<std::vector<T>> partial(1, std::vector<T>(w2, num_traits<T>::from_int(0)));
        for (std::size_t p = 0; p < total; ++p) {
            const std::size_t cls = word[p];
            std::vector<std::vector<T>> next;
            for (const std::vector<T>& base : partial)
                for (std::size_t k : ph[cls - 1]) {
                    std::vector<T> row = base;
                    row[2 * p] = num_traits<T>::from_int(static_cast<long>(cls));
                    row[2 * p + 1] = num_traits<T>::from_int(static_cast<long>(k));
                    next.push_back(row);
                }
            partial.swap(next);
        }
        out.insert(out.end(), partial.begin(), partial.end());
    } while (std::next_permutation(word.begin(), word.end()));
    return out;
}

/** Per-class waiting counts of a Matching station's local state row (node `ind`, 1-based). */
template <class T>
std::vector<T> count_waiting(const NetworkStruct<T>& sn, std::size_t ind, const std::vector<T>& row) {
    const std::size_t R = sn.nclasses;
    const std::size_t V = sn.nvars_of(ind);
    const std::size_t w2 = row.size() > V ? row.size() - V : 0;
    std::vector<T> nir(R, num_traits<T>::from_int(0));
    for (std::size_t c = 0; c < w2; c += 2) {
        const long cls = static_cast<long>(num_traits<T>::to_double(row[c]) + 0.5);
        if (cls >= 1 && static_cast<std::size_t>(cls) <= R) nir[cls - 1] += num_traits<T>::from_int(1);
    }
    return nir;
}

/** The (class, phase) pairs of a word, both 1-based, oldest first. */
template <class T>
std::vector<std::pair<std::size_t, std::size_t>> word_of(const std::vector<T>& row, std::size_t w2) {
    std::vector<std::pair<std::size_t, std::size_t>> w;
    for (std::size_t q = 0; q + 1 < w2 && q + 1 < row.size(); q += 2) {
        const long cls = static_cast<long>(num_traits<T>::to_double(row[q]) + 0.5);
        if (cls > 0)
            w.push_back(std::make_pair(static_cast<std::size_t>(cls),
                                       static_cast<std::size_t>(num_traits<T>::to_double(row[q + 1]) + 0.5)));
    }
    return w;
}

/** Pack a word back into a row of the width of `row`, keeping its trailing variables. */
template <class T>
std::vector<T> pack(const std::vector<std::pair<std::size_t, std::size_t>>& w, const std::vector<T>& row,
                    std::size_t w2) {
    std::vector<T> out(row.size(), num_traits<T>::from_int(0));
    for (std::size_t q = 0; q < w.size(); ++q) {
        out[2 * q] = num_traits<T>::from_int(static_cast<long>(w[q].first));
        out[2 * q + 1] = num_traits<T>::from_int(static_cast<long>(w[q].second));
    }
    for (std::size_t c = w2; c < row.size(); ++c) out[c] = row[c];
    return out;
}

/**
 * Successors of a Matching station (node `ind`, 1-based) after `event` on
 * class `cls` (1-based): the rows, their rates (-1 on the passive ARV) and
 * their probabilities.
 */
template <class T>
void after_event(const NetworkStruct<T>& sn, std::size_t ind, const std::vector<T>& inspace,
                 lang::EventType event, std::size_t cls, std::vector<std::vector<T>>& rows,
                 std::vector<T>& rates, std::vector<T>& probs) {
    const std::size_t ist = sn.nodes[ind - 1].station;
    const long cap = capacity(sn, ist);
    if (cap < 0)
        throw InputError("A Matching node requires a finite capacity (setCap) for state-space generation.");
    const T one = num_traits<T>::from_int(1);
    const T passive = num_traits<T>::from_int(-1);
    const std::size_t V = sn.nvars_of(ind);
    const std::size_t w2 = inspace.size() > V ? inspace.size() - V : 0;
    const std::size_t r = cls - 1;
    const std::vector<std::pair<std::size_t, std::size_t>> w = word_of(inspace, w2);
    const std::size_t m = w.size();
    if (event == lang::EventType::ARV) {
        const std::vector<std::vector<bool>> G = compatibility(sn, ist);
        std::size_t nb = m;
        for (std::size_t q = 0; q < m; ++q)
            if (G[r][w[q].first - 1]) {
                nb = q;
                break;
            }
        if (nb < m) {
            std::vector<std::pair<std::size_t, std::size_t>> neww = w;
            neww.erase(neww.begin() + static_cast<long>(nb));
            rows.push_back(pack(neww, inspace, w2));
            rates.push_back(passive);
            probs.push_back(one);
        } else if (static_cast<long>(m) < cap) {
            const std::pair<std::vector<std::size_t>, std::vector<T>> e = entry(sn, ist, r);
            for (std::size_t i = 0; i < e.first.size(); ++i) {
                std::vector<std::pair<std::size_t, std::size_t>> neww = w;
                neww.push_back(std::make_pair(cls, e.first[i]));
                rows.push_back(pack(neww, inspace, w2));
                rates.push_back(passive);
                probs.push_back(e.second[i]);
            }
        }
    } else if (event == lang::EventType::PHASE) {
        if (!has_patience(sn, ist, r)) return;
        const mam::Map<T> p = patience_map(sn, ist, r);
        for (std::size_t q = 0; q < m; ++q) {
            if (w[q].first != cls) continue;
            const std::size_t k = w[q].second - 1;
            for (std::size_t j = 0; j < p.D0.cols(); ++j) {
                if (j == k || !(num_traits<T>::to_double(p.D0(k, j)) > 0)) continue;
                std::vector<std::pair<std::size_t, std::size_t>> neww = w;
                neww[q].second = j + 1;
                rows.push_back(pack(neww, inspace, w2));
                rates.push_back(p.D0(k, j));
                probs.push_back(one);
            }
        }
    } else if (event == lang::EventType::RENEGE) {
        if (!has_patience(sn, ist, r)) return;
        const mam::Map<T> p = patience_map(sn, ist, r);
        for (std::size_t q = 0; q < m; ++q) {
            if (w[q].first != cls) continue;
            const std::size_t k = w[q].second - 1;
            T a = num_traits<T>::from_int(0);
            for (std::size_t j = 0; j < p.D1.cols(); ++j) a += p.D1(k, j);
            if (!(num_traits<T>::to_double(a) > 0)) continue;
            std::vector<std::pair<std::size_t, std::size_t>> neww = w;
            neww.erase(neww.begin() + static_cast<long>(q));
            rows.push_back(pack(neww, inspace, w2));
            rates.push_back(a);
            probs.push_back(one);
        }
    }
}

/** Arrival rate of each class at the Source (0 when the class has none). */
template <class T>
std::vector<double> source_rates(const NetworkStruct<T>& sn) {
    const std::size_t R = sn.nclasses;
    std::vector<double> lam(R, 0.0);
    for (std::size_t i = 1; i <= sn.stations.size(); ++i) {
        const std::size_t ind = sn.node_of_station(i);
        if (ind == 0 || sn.nodes[ind - 1].nodetype != NodeType::Source) continue;
        for (std::size_t r = 0; r < R; ++r) {
            const double v = num_traits<T>::to_double(sn.rates(i - 1, r));
            lam[r] = (std::isfinite(v) && v > 0) ? v : 0.0;
        }
        break;
    }
    return lam;
}

/** Per-class rates at a Matching station: matched, accepted and reneging. */
struct Tput {
    std::vector<double> X;      ///< rate at which class-r jobs leave the node matched
    std::vector<double> acc;    ///< accepted class-r arrival rate (matched or admitted)
    std::vector<double> reneg;  ///< class-r reneging rate
};

/**
 * Per-class rates at Matching station `ist` (1-based) from the probabilities
 * `prob` of its local states `rows` (each [c_1 k_1 ... c_W k_W | vars]). A
 * class-r arrival finding a compatible job waiting adds its rate to the
 * matched throughput of both classes.
 */
template <class T>
Tput matching_tput(const NetworkStruct<T>& sn, std::size_t ist, const std::vector<const std::vector<T>*>& rows,
                   const std::vector<double>& prob) {
    const std::size_t R = sn.nclasses;
    const std::size_t ind = sn.node_of_station(ist);
    const std::vector<std::vector<bool>> G = compatibility(sn, ist);
    const std::vector<double> lam = source_rates(sn);
    const long cap = capacity(sn, ist);
    const std::size_t V = sn.nvars_of(ind);
    std::vector<bool> has_pat(R, false);
    std::vector<std::vector<double>> renrate(R);  // per patience phase: sum(D1(k,:))
    for (std::size_t r = 0; r < R; ++r) {
        has_pat[r] = has_patience(sn, ist, r);
        if (!has_pat[r]) continue;
        const mam::Map<T> p = patience_map(sn, ist, r);
        renrate[r].assign(p.D1.rows(), 0.0);
        for (std::size_t k = 0; k < p.D1.rows(); ++k)
            for (std::size_t j = 0; j < p.D1.cols(); ++j) renrate[r][k] += num_traits<T>::to_double(p.D1(k, j));
    }
    Tput t;
    t.X.assign(R, 0.0);
    t.acc.assign(R, 0.0);
    t.reneg.assign(R, 0.0);
    for (std::size_t s = 0; s < rows.size(); ++s) {
        const double p = prob[s];
        if (!(p > 0)) continue;
        const std::vector<T>& row = *rows[s];
        const std::size_t w2 = row.size() > V ? row.size() - V : 0;
        const std::vector<std::pair<std::size_t, std::size_t>> w = word_of(row, w2);
        const std::size_t m = w.size();
        for (std::size_t r = 0; r < R; ++r) {
            if (!(lam[r] > 0)) continue;
            std::size_t nb = m;
            for (std::size_t q = 0; q < m; ++q)
                if (G[r][w[q].first - 1]) {
                    nb = q;
                    break;
                }
            if (nb < m) {
                t.X[r] += p * lam[r];
                t.X[w[nb].first - 1] += p * lam[r];
                t.acc[r] += p * lam[r];
            } else if (cap < 0 || static_cast<long>(m) < cap) {
                t.acc[r] += p * lam[r];
            }
        }
        for (const std::pair<std::size_t, std::size_t>& job : w) {
            const std::size_t c = job.first - 1;
            if (has_pat[c] && job.second >= 1 && job.second <= renrate[c].size())
                t.reneg[c] += p * renrate[c][job.second - 1];
        }
    }
    return t;
}

}  // namespace matching
}  // namespace qn
}  // namespace line

#endif  // LINE_LANG_QN_MATCHING_STATION_H
