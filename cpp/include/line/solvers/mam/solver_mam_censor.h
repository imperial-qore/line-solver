/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_MAM_SOLVER_MAM_CENSOR_H
#define LINE_SOLVERS_MAM_SOLVER_MAM_CENSOR_H

/**
 * @file
 * @ingroup line_solvers
 * Port of `solver_mam_censor.m`: the 'censor' method of SolverMAM. The network
 * CTMC is read as a system of connected level-dependent QBDs and solved by the
 * successive censoring algorithm of Baer, Al Hanbali, Boucherie and van Ommeren
 * (Ann. Oper. Res. 310:389-410, 2022), `mam::ldqbd_censor`.
 *
 * THE CHAIN. The generator and state space are those SolverCTMC builds, so open
 * classes are truncated at `MamOptions::cutoff` exactly as there (0, the MAM
 * default, is the reference's Inf, which SolverCTMC resolves to its state
 * budget), and the metrics are SolverCTMC's own extraction: only the stationary
 * solve is replaced, through the `CtmcStationaryHook` argument of
 * `ctmc::solver_ctmc_analyzer`.
 *
 * THE LEVEL is the total job count at one station, the LEVEL STATION:
 * `MamOptions::censor_level` (a station name) or `censor_level_index` (a 1-based
 * station index), or by default each station in decreasing order of the range
 * of its job count until one works. The PHASE of a state is its local state at
 * the level station.
 *
 * THE SETS are the classes of a partition keyed by the local states of a subset
 * of the other stateful nodes. Every subset is a candidate, in nchoosek order
 * from the empty key (a single set, plain linear level reduction, which applies
 * whenever every transition moves the level station by at most one job) up to
 * all of them. Set ids are the ranks of the sorted unique key rows, as MATLAB's
 * `unique(...,'rows')` numbers them. Among the candidates that admit an order
 * the one with the least estimated work is solved; inside a set the levels
 * present are renumbered by rank. Partitions into more than 64 sets, or into
 * singletons, are skipped.
 *
 * THE ORDER is built greedily on the sparsity pattern: at each step a set is
 * censored whose fill keeps every remaining set block tridiagonal by level, the
 * one with the least fill (ties to the lowest set id). The update is
 * nonnegative, so the structural verdict is `ldqbd_censor`'s numeric one.
 *
 * A reducible chain is solved on its recurrent class when it has exactly one;
 * with several the answer depends on the initial state and the method refuses
 * (`LINE:unsupported:Structure`).
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "line/api/mam/ldqbd_censor.h"
#include "line/api/mc/stronglyconncomp.h"
#include "line/lang/qn/network_struct.h"
#include "line/lang/qn/state.h"
#include "line/num/number.h"
#include "line/solvers/ctmc/solver_ctmc_analyzer.h"
#include "line/solvers/mam/mam_types.h"
#include "line/solvers/mva/mva_types.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace mam {

/** What `solver_mam_censor.m` reports in INFO, all indices 1-based. */
struct MamCensorInfo {
    std::size_t level_station = 0;           ///< the level station
    std::vector<std::size_t> key_nodes;      ///< stateful node indices of the set key
    std::size_t nsets = 0;                   ///< number of sets
    std::vector<std::size_t> order;          ///< the censoring order of the sets
    std::vector<std::vector<std::size_t>> phases;  ///< phases[j][l], set order[j]
    double cost = std::numeric_limits<double>::infinity();  ///< estimated work
    std::size_t ncandidates = 0;             ///< candidate partitions ordered
    std::size_t nstates = 0;                 ///< states of the chain handed in
};

/** The metrics of the 'censor' method and its INFO. */
template <class T>
struct MamCensorResult {
    mva::MvaSolution<T> sol;
    MamCensorInfo info;
};

namespace censor_detail {

/** The partition cap of `mam_censor_solve` (MAXSETS). */
static const std::size_t kMaxSets = 64;

/** Sparsity pattern with both adjacency directions, diagonal entries allowed. */
struct Pattern {
    std::vector<std::set<std::size_t>> out, in;
    explicit Pattern(std::size_t n) : out(n), in(n) {}
    void add(std::size_t i, std::size_t j) {
        out[i].insert(j);
        in[j].insert(i);
    }
    bool has(std::size_t i, std::size_t j) const { return out[i].count(j) > 0; }
    /** P(i,:) = false and P(:,i) = false. */
    void clear_node(std::size_t i) {
        const std::vector<std::size_t> o(out[i].begin(), out[i].end());
        for (std::size_t j : o) in[j].erase(i);
        out[i].clear();
        const std::vector<std::size_t> n(in[i].begin(), in[i].end());
        for (std::size_t j : n) out[j].erase(i);
        in[i].clear();
    }
};

inline double cube_sum(const std::vector<std::size_t>& p) {
    double s = 0.0;
    for (std::size_t x : p) {
        const double d = static_cast<double>(x);
        s += d * d * d;
    }
    return s;
}

inline bool level_gap(const std::vector<std::size_t>& setid, const std::vector<std::size_t>& lvl,
                      std::size_t a, std::size_t b) {
    if (setid[a] != setid[b]) return false;
    const std::size_t d = lvl[a] > lvl[b] ? lvl[a] - lvl[b] : lvl[b] - lvl[a];
    return d > 1;
}

/**
 * Port of `censor_fill`: the pattern of P_Bk * (paths inside k) * P_kB over the
 * alive states outside set k, and the number of columns of B that P_kB touches.
 * F(b,c) holds when b enters some state i of k and a path inside k leads from i
 * to a state of k with an edge to c. Returned as (b,c) pairs, rows ascending.
 */
inline std::vector<std::pair<std::size_t, std::size_t>> censor_fill(
    const Pattern& P, const std::vector<std::size_t>& kix, std::size_t k,
    const std::vector<std::size_t>& setid, const std::vector<bool>& alive, std::size_t& ncols,
    std::size_t& nrows_into) {
    // direct targets of each state of k outside k; every state with an edge is
    // alive, since a censored set has its rows and columns cleared
    std::map<std::size_t, std::vector<std::size_t>> direct;
    std::set<std::size_t> cols;
    for (std::size_t i : kix) {
        std::vector<std::size_t>& d = direct[i];
        for (std::size_t j : P.out[i])
            if (alive[j] && setid[j] != k) {
                d.push_back(j);
                cols.insert(j);
            }
    }
    ncols = cols.size();
    std::set<std::size_t> rows;
    for (std::size_t i : kix)
        for (std::size_t b : P.in[i])
            if (alive[b] && setid[b] != k) rows.insert(b);
    nrows_into = rows.size();
    std::vector<std::pair<std::size_t, std::size_t>> F;
    if (cols.empty()) return F;
    // X after its closure: the B columns reachable from each state of k
    std::map<std::size_t, std::set<std::size_t>> X;
    for (std::size_t i : kix) {
        std::set<std::size_t>& xi = X[i];
        std::set<std::size_t> seen;
        std::vector<std::size_t> stack(1, i);
        seen.insert(i);
        while (!stack.empty()) {
            const std::size_t u = stack.back();
            stack.pop_back();
            const std::vector<std::size_t>& du = direct[u];
            xi.insert(du.begin(), du.end());
            for (std::size_t v : P.out[u])
                if (setid[v] == k && alive[v] && seen.insert(v).second) stack.push_back(v);
        }
    }
    for (std::size_t b : rows) {
        std::set<std::size_t> fr;
        for (std::size_t i : P.out[b])
            if (setid[i] == k && alive[i]) {
                const std::set<std::size_t>& xi = X[i];
                fr.insert(xi.begin(), xi.end());
            }
        for (std::size_t c : fr) F.emplace_back(b, c);
    }
    return F;
}

/**
 * Port of `censor_order`: the greedy structural elimination order of the S
 * sets (0-based ids) and its estimated work, or an empty order and Inf.
 */
inline std::vector<std::size_t> censor_order(Pattern P, const std::vector<std::size_t>& setid,
                                             const std::vector<std::size_t>& lvl, std::size_t S,
                                             const std::vector<std::vector<std::size_t>>& pcnt,
                                             double& cost) {
    const std::size_t nr = setid.size();
    cost = std::numeric_limits<double>::infinity();
    // every set must start block tridiagonal by level
    for (std::size_t i = 0; i < nr; ++i)
        for (std::size_t j : P.out[i])
            if (level_gap(setid, lvl, i, j)) return std::vector<std::size_t>();
    std::vector<std::vector<std::size_t>> members(S);
    for (std::size_t i = 0; i < nr; ++i) members[setid[i]].push_back(i);
    std::vector<bool> alive(nr, true);
    std::vector<std::size_t> remaining(S), ord;
    for (std::size_t s = 0; s < S; ++s) remaining[s] = s;
    double total = 0.0;
    for (std::size_t step = 0; step + 1 < S; ++step) {
        bool found = false;
        std::size_t best = 0, bestFill = std::numeric_limits<std::size_t>::max();
        double bestWork = 0.0;
        std::vector<std::pair<std::size_t, std::size_t>> bestF;
        for (std::size_t k : remaining) {
            const std::vector<std::size_t>& kix = members[k];
            std::size_t ncols = 0, nrows = 0;
            const std::vector<std::pair<std::size_t, std::size_t>> F =
                censor_fill(P, kix, k, setid, alive, ncols, nrows);
            bool ok = true;
            for (const std::pair<std::size_t, std::size_t>& e : F)
                if (level_gap(setid, lvl, e.first, e.second)) {
                    ok = false;
                    break;
                }
            if (!ok) continue;
            std::size_t nf = 0;
            for (const std::pair<std::size_t, std::size_t>& e : F)
                if (!P.has(e.first, e.second)) ++nf;
            if (!found || nf < bestFill) {
                found = true;
                best = k;
                bestFill = nf;
                bestF = F;
                const std::size_t pmax = *std::max_element(pcnt[k].begin(), pcnt[k].end());
                bestWork = cube_sum(pcnt[k]) + static_cast<double>(kix.size()) *
                                                   static_cast<double>(ncols) *
                                                   static_cast<double>(pmax + nrows);
            }
        }
        if (!found) return std::vector<std::size_t>();
        total += bestWork;
        for (const std::pair<std::size_t, std::size_t>& e : bestF) P.add(e.first, e.second);
        for (std::size_t i : members[best]) {
            P.clear_node(i);
            alive[i] = false;
        }
        ord.push_back(best);
        remaining.erase(std::find(remaining.begin(), remaining.end(), best));
    }
    ord.push_back(remaining.front());
    total += cube_sum(pcnt[remaining.front()]);
    cost = total;
    return ord;
}

/** Port of `censor_level_station`: the 0-based level station the options name. */
template <class T>
std::size_t censor_level_station(const qn::NetworkStruct<T>& sn, const MamOptions& opt) {
    const std::size_t M = sn.nstations;
    if (!opt.censor_level.empty() && opt.censor_level_index.has_value())
        throw InputError(ErrorKind{"Argument"},
                         "SolverMAM: options.config.censor_level must be a station name or "
                         "index, not both");
    if (!opt.censor_level.empty()) {
        for (std::size_t i = 0; i < M; ++i)
            if (sn.stations[i].name == opt.censor_level) return i;
        throw InputError(ErrorKind{"Argument"},
                         "SolverMAM: options.config.censor_level names no station: " +
                             opt.censor_level);
    }
    const double v = *opt.censor_level_index;
    if (std::isfinite(v) && v >= 1.0 && v <= static_cast<double>(M) && v == std::round(v))
        return static_cast<std::size_t>(v) - 1;
    throw InputError(ErrorKind{"Argument"},
                     "SolverMAM: options.config.censor_level must be a station name or index");
}

/** Port of `mam_censor_solve`: the stationary vector over the rows of Q. */
template <class T>
std::vector<T> mam_censor_solve(const Matrix<T>& Q, const std::vector<qn::NetState<T>>& SS,
                                const Matrix<T>& SSa, const qn::NetworkStruct<T>& sn,
                                const MamOptions& opt, MamCensorInfo& info) {
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const std::size_t n = Q.rows();
    info = MamCensorInfo();
    info.nstates = n;

    // SIZE: the level blocks are dense, and the permuted chain is densified
    // below, so the method stops at options.config.censor_states_max states of
    // the generated chain, the same bound in every codebase (mam_censor_solve).
    const std::size_t states_max = opt.censor_states_max == 0 ? 10000 : opt.censor_states_max;
    if (n > states_max)
        throw UnsupportedError(ErrorKind{"StateSpace"},
            "SolverMAM: the censor method solves chains of at most "
            "options.config.censor_states_max = " + std::to_string(states_max) +
            " states, and this one has " + std::to_string(n) +
            ". Raise the cap, lower options.cutoff, or use SolverCTMC.");

    // recurrent class
    Matrix<T> A(n, n, zero);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            if (i != j && num_traits<T>::to_double(Q(i, j)) > 0) A(i, j) = one;
    const mc::SccResult scc = mc::stronglyconncomp(A);
    std::size_t nrec = 0;
    for (bool b : scc.recurrent)
        if (b) ++nrec;
    if (nrec != 1)
        throw UnsupportedError(ErrorKind{"Structure"},
            "SolverMAM: the censor method needs a chain with one recurrent class; this one has " +
                std::to_string(nrec) +
                ", so its stationary distribution depends on the initial state");
    std::vector<std::size_t> keep;
    for (std::size_t i = 0; i < n; ++i)
        if (scc.recurrent[scc.scc[i] - 1]) keep.push_back(i);
    const std::size_t nr = keep.size();
    Matrix<T> Qr(nr, nr, zero);
    for (std::size_t a = 0; a < nr; ++a)
        for (std::size_t b = 0; b < nr; ++b) Qr(a, b) = Q(keep[a], keep[b]);

    // job count of each station in each state; SSa holds per-class counts by
    // station, column (ist-1)*K + k
    const std::size_t K = sn.nclasses, M = sn.nstations;
    std::vector<std::vector<double>> cnt(M, std::vector<double>(nr, 0.0));
    for (std::size_t ist = 0; ist < M; ++ist)
        for (std::size_t s = 0; s < nr; ++s) {
            double c = 0.0;
            for (std::size_t k = 0; k < K; ++k)
                c += num_traits<T>::to_double(SSa(keep[s], ist * K + k));
            cnt[ist][s] = c;
        }

    // candidate level stations (0-based)
    std::vector<std::size_t> cand;
    if (!opt.censor_level.empty() || opt.censor_level_index.has_value()) {
        cand.push_back(censor_level_station(sn, opt));
    } else {
        std::vector<double> rng(M, 0.0);
        for (std::size_t ist = 0; ist < M; ++ist)
            if (nr > 0)
                rng[ist] = *std::max_element(cnt[ist].begin(), cnt[ist].end()) -
                           *std::min_element(cnt[ist].begin(), cnt[ist].end());
        // a Source holds Inf jobs in every state: no level, range 0. Inf-Inf is
        // NaN, and a NaN breaks the strict weak order the sort below needs.
        for (double &r : rng)
            if (!std::isfinite(r)) r = 0.0;
        std::vector<std::size_t> idx(M);
        for (std::size_t i = 0; i < M; ++i) idx[i] = i;
        std::stable_sort(idx.begin(), idx.end(),
                         [&rng](std::size_t a, std::size_t b) { return rng[a] > rng[b]; });
        for (std::size_t i : idx)
            if (rng[i] > 0) cand.push_back(i);
        if (cand.empty()) cand.push_back(0);
    }

    Pattern P0(nr);
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    for (std::size_t i = 0; i < nr; ++i)
        for (std::size_t j = 0; j < nr; ++j)
            if (i != j && !(Qr(i, j) == zero)) {
                P0.add(i, j);
                edges.emplace_back(i, j);
            }

    const std::size_t nstateful = sn.stateful_nodes.size();
    struct Best {
        double cost = std::numeric_limits<double>::infinity();
        std::size_t L = 0, S = 0;
        std::vector<std::size_t> keyNodes, setid, lvl, ord;
    } best;
    std::size_t ncand = 0;
    for (std::size_t L : cand) {
        const std::vector<double>& lev = cnt[L];
        // a single set needs every transition to move the level by at most one
        bool far = false;
        for (const std::pair<std::size_t, std::size_t>& e : edges)
            if (std::fabs(lev[e.first] - lev[e.second]) > 1.0) {
                far = true;
                break;
            }
        if (far) continue;
        const std::size_t lsf = sn.stateful_of_station(L + 1);
        std::vector<std::size_t> others;
        for (std::size_t isf = 1; isf <= nstateful; ++isf)
            if (isf != lsf) others.push_back(isf);
        const std::size_t no = others.size();
        for (std::size_t sz = 0; sz <= no; ++sz) {
            // combinations of `others` of size sz in nchoosek (lexicographic) order
            std::vector<std::size_t> c(sz);
            for (std::size_t q = 0; q < sz; ++q) c[q] = q;
            while (true) {
                std::vector<std::size_t> keyNodes(sz);
                for (std::size_t q = 0; q < sz; ++q) keyNodes[q] = others[c[q]];

                std::vector<std::size_t> setid(nr, 0);
                std::size_t S = 1;
                if (!keyNodes.empty()) {
                    std::vector<std::vector<std::vector<double>>> rows(nr);
                    std::map<std::vector<std::vector<double>>, std::size_t> uniq;
                    for (std::size_t s = 0; s < nr; ++s) {
                        rows[s].reserve(sz);
                        for (std::size_t isf : keyNodes) {
                            const std::vector<T>& loc = SS[keep[s]].local[isf - 1];
                            std::vector<double> d(loc.size());
                            for (std::size_t t = 0; t < loc.size(); ++t)
                                d[t] = num_traits<T>::to_double(loc[t]);
                            rows[s].push_back(d);
                        }
                        uniq.emplace(rows[s], 0);
                    }
                    std::size_t rank = 0;
                    for (auto& kv : uniq) kv.second = rank++;
                    for (std::size_t s = 0; s < nr; ++s) setid[s] = uniq[rows[s]];
                    S = uniq.size();
                }
                if (!(S > kMaxSets || (S > 1 && S == nr))) {
                    std::vector<std::size_t> lvl(nr, 0);
                    std::vector<std::vector<std::size_t>> pcnt(S);
                    std::vector<std::vector<std::size_t>> members(S);
                    for (std::size_t s = 0; s < nr; ++s) members[setid[s]].push_back(s);
                    for (std::size_t q = 0; q < S; ++q) {
                        std::vector<double> u;
                        for (std::size_t s : members[q]) u.push_back(lev[s]);
                        std::sort(u.begin(), u.end());
                        u.erase(std::unique(u.begin(), u.end()), u.end());
                        pcnt[q].assign(u.size(), 0);
                        for (std::size_t s : members[q]) {
                            lvl[s] = static_cast<std::size_t>(
                                std::lower_bound(u.begin(), u.end(), lev[s]) - u.begin()) + 1;
                            ++pcnt[q][lvl[s] - 1];
                        }
                    }
                    double lb = 0.0;
                    for (const std::vector<std::size_t>& p : pcnt) lb += cube_sum(p);
                    if (lb < best.cost) {
                        double cost = 0.0;
                        const std::vector<std::size_t> ord =
                            censor_order(P0, setid, lvl, S, pcnt, cost);
                        ++ncand;
                        if (!ord.empty() && cost < best.cost) {
                            best.cost = cost;
                            best.L = L;
                            best.keyNodes = keyNodes;
                            best.setid = setid;
                            best.lvl = lvl;
                            best.S = S;
                            best.ord = ord;
                        }
                    }
                }
                // next combination
                if (sz == 0) break;
                std::size_t q = sz;
                while (q > 0 && c[q - 1] == no - sz + (q - 1)) --q;
                if (q == 0) break;
                ++c[q - 1];
                for (std::size_t t = q; t < sz; ++t) c[t] = c[t - 1] + 1;
            }
        }
    }
    if (!std::isfinite(best.cost))
        throw UnsupportedError(ErrorKind{"Structure"},
            "SolverMAM: the censor method found no level station whose job count changes by at "
            "most one job per transition; the chain is not a system of connected LDQBDs in any "
            "station's queue length");

    // permute to (set, level, phase) and solve
    const std::size_t S = best.S;
    std::vector<std::size_t> perm;
    perm.reserve(nr);
    std::vector<std::vector<std::size_t>> phases(S);
    for (std::size_t j = 0; j < S; ++j) {
        std::vector<std::size_t> ix;
        for (std::size_t s = 0; s < nr; ++s)
            if (best.setid[s] == best.ord[j]) ix.push_back(s);
        std::stable_sort(ix.begin(), ix.end(), [&best](std::size_t a, std::size_t b) {
            return best.lvl[a] < best.lvl[b];
        });
        std::size_t lmax = 0;
        for (std::size_t s : ix) lmax = std::max(lmax, best.lvl[s]);
        phases[j].assign(lmax, 0);
        for (std::size_t s : ix) {
            ++phases[j][best.lvl[s] - 1];
            perm.push_back(s);
        }
    }
    Matrix<T> Qp(nr, nr, zero);
    for (std::size_t a = 0; a < nr; ++a)
        for (std::size_t b = 0; b < nr; ++b) Qp(a, b) = Qr(perm[a], perm[b]);
    const LdqbdCensorResult<T> res = ldqbd_censor(Qp, phases);
    std::vector<T> pi(n, zero);
    for (std::size_t a = 0; a < nr; ++a) pi[keep[perm[a]]] = res.pi[a];

    info.level_station = best.L + 1;
    info.key_nodes = best.keyNodes;
    info.nsets = S;
    info.order.resize(S);
    for (std::size_t j = 0; j < S; ++j) info.order[j] = best.ord[j] + 1;
    info.phases = phases;
    info.cost = best.cost;
    info.ncandidates = ncand;
    return pi;
}

}  // namespace censor_detail

/**
 * Port of `solver_mam_censor.m`. `L` is the struct the MAM runner hands the
 * dispatch (non-Markovian laws already converted with preserveDet false, the
 * reference's default for this method).
 */
template <class T>
MamCensorResult<T> solver_mam_censor(const qn::NetworkStruct<T>& L, const MamOptions& opt) {
    ctmc::CtmcOptions copt;
    copt.method = "default";
    copt.cutoff = opt.cutoff == 0 ? std::numeric_limits<double>::infinity()
                                  : static_cast<double>(opt.cutoff);
    copt.nonmkv = opt.nonmkv;
    copt.nonmkv_order = opt.nonmkv_order;
    MamCensorResult<T> out;
    MamCensorInfo& info = out.info;
    const ctmc::CtmcStationaryHook<T> stat =
        [&opt, &info](const Matrix<T>& Q, const std::vector<qn::NetState<T>>& SS,
                      const Matrix<T>& SSa, const qn::NetworkStruct<T>& snx) {
            return censor_detail::mam_censor_solve(Q, SS, SSa, snx, opt, info);
        };
    const ctmc::CtmcSolution<T> d = ctmc::solver_ctmc_analyzer(L, copt, stat);
    out.sol.Q = d.avg.QN;
    out.sol.U = d.avg.UN;
    out.sol.R = d.avg.RN;
    out.sol.Tp = d.avg.TN;
    out.sol.C = d.avg.CN;
    out.sol.X = d.avg.XN;
    out.sol.method = "censor";
    out.sol.iter = 1;
    return out;
}

}  // namespace mam
}  // namespace line

#endif  // LINE_SOLVERS_MAM_SOLVER_MAM_CENSOR_H
