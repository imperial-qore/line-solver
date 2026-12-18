#pragma once
/**
 * @file spn_lpbnd.h
 * @ingroup api_spn
 * @brief Linear-programming bounds on the mean marking and the throughputs of a
 *        stochastic timed Petri net.
 *
 * The stationary chain is relaxed to a MOMENT POLYTOPE: the uniformized
 * evolution equation is written for E[X_p], E[X_p^2] and E[X_p1 X_p2], which
 * gives linear equalities among the mean marking x, the enabling probabilities
 * q and the products y(p,t) = E[X_p e_t]; behavioural and probabilistic
 * inequalities are added on top; and every reported measure is then obtained by
 * minimising and maximising its linear form over that polytope. Any stationary
 * point of the true chain satisfies every row, so the two optima BRACKET the
 * exact value whatever the polytope leaves out.
 *
 * This is the Petri-net sibling of the QRF bounds in SolverBA: same technique,
 * a different index space, and a LINEAR objective, so there is no stationary
 * point to escape from and the answer is a property of the model alone.
 *
 * VARIABLES, over place levels l and modes e: x(l) the mean tokens, q(e) the
 * probability that mode e is enabled, th(e) its throughput, u(e) the
 * state-equation firing counts, and y(l,e) = E[X_l e_e] on the Markovian side
 * only. u is EXISTENTIAL and is not reported: E[X] is a convex combination of
 * reachable markings, each of which is m0 + C h for some nonnegative integer h,
 * so the mean satisfies m0 + C u for some nonnegative real u.
 *
 * ONE LEVEL PER (PLACE, CLASS), place-major, as in the reference: the arcs are
 * read per class off `TransitionParam::enabling / inhibiting / firing`, so a
 * multiclass net gets P*R place levels (level l = pp*R + k) and the per-level
 * invariant family (8) is the finest one. A single-class net has one level per
 * place, as before.
 *
 * THE INITIAL MARKING is read, in the reference's order, from the declared
 * per-place state (`NetworkStruct::initmarking`, `Place.setState`) when any
 * place declares tokens, else from the reference station of each closed class
 * through `spn_sinvariants`; `SpnLpOptions::init` overrides both.
 *
 * THE TOKEN COUNTS CREATED BY A FIRING ARE DETERMINISTIC IN LINE, which removes
 * a whole branch of the reference: it allows sigma_(t,p)(n) to be random and
 * splits the covariance family into an independent case (its eq. 7) and a
 * selective one (its eq. 8). A firing outcome is an integer weight, so
 * E[sigma^2] = sigma^2 and E[sigma_p1 sigma_p2] = sigma_p1 sigma_p2 hold
 * exactly and eq. (7) is the correct form. Eq. (8) has no LINE model behind it
 * and is deliberately absent.
 *
 * LIVENESS IS OFF BY DEFAULT, AND THAT IS DELIBERATE. The reference's two
 * liveness rows (sum_t q_t >= 1 and x_p <= sum_t y_(p,t)) hold only on a live
 * net, and liveness is not something this function can cheaply certify -- an
 * inhibitor arc alone is enough to deadlock a net that looks well formed. A
 * bound that silently assumed it would be wrong rather than loose on exactly
 * the models where a bound is most wanted, so the rows are opt-in.
 *
 * WHAT THE ROWS ARE WORTH, MEASURED. They are the whole of the lower side. On
 * the reference's own Table 2 (its Fig. 2b production line, five rate vectors)
 * `assumelive` reproduces its published l.b. column to four decimals -- 1.1653
 * against 1.165, 1.8288 against 1.829, 1.5814 against 1.581, 1.3592 against
 * 1.359, 1.3497 against 1.350 -- while without them the Markovian lower bound
 * collapses onto the OPERATIONAL one on four of the five. The upper side needs
 * neither row and matches the published u.b.2 either way.
 *
 * Reference: Z. Liu, "Performance Analysis of Stochastic Timed Petri Nets Using
 * Linear Programming Approach", IEEE Trans. Software Engineering 24(11), 1998,
 * 1014-1030. The constraint families are its Table 1, p. 1022; the bracket
 * statement is its Theorem 3, p. 1021.
 *
 * MATLAB twin: `spn_lpbnd.m`. JAR twin: `Spn_lpbnd.java`. Python twin:
 * `api/spn/lpbnd.py`.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "line/api/mam/map_moment.h"
#include "line/api/mdd/mdd_types.h"
#include "line/api/spn/spn_sinvariants.h"
#include "line/lang/distribution.h"
#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"
#include "line/util/error.h"
#include "line/util/lp_highs.h"
#include "line/util/simplex.h"

namespace line {
namespace spn {

/** Options of the relaxation. */
struct SpnLpOptions {
    /**
     * true (the default) uses the second-moment, covariance and Little's law
     * families, which need exponential firing times, so a phase-type mode is
     * first expanded into the state machine of its phases (the reference's
     * Section 7, `detail::spn_lp_expand`; refused when another mode can disable
     * it before it fires); false drops them and the whole y block, leaving the
     * operational bound, which needs only a mean firing time and so admits any
     * phase-type law as it is.
     */
    bool markovian = true;
    /** true adds the two liveness rows, valid only on a live net. */
    bool assumelive = false;
    /**
     * true adds the subnet-throughput caps of the reference's Thms 1 and 2
     * (its Table 2 u.b.1 column): the throughput of each mode is capped by its
     * throughput in a circuit of a strongly connected marked graph, or in a
     * strongly connected state machine, considered in isolation, both solved
     * exactly as product forms. Markovian only: the isolated solve needs
     * exponential firing times.
     */
    bool subnet = false;
    /** Initial tokens per place level (P * R, place-major); empty reads the model. */
    std::vector<double> init;
    /** Slack added to the inequality sides. */
    double tol = 0.0;
    /** Print the LP size, as the reference's options.verbose does. */
    bool verbose = false;
};

/** One (transition, mode) pair over place levels. */
struct SpnLpMode {
    std::size_t trans = 0;   ///< 1-based node index of the transition
    std::size_t mode = 0;    ///< mode index within the transition, 0-based
    std::vector<double> enab;
    std::vector<double> inhib;
    std::vector<double> fire;
    double rate = 0.0;
    double servers = 1.0;                 ///< servers of the mode, possibly infinite
    std::size_t nph = 1;                  ///< phases of the firing law, 1 if exponential
    std::vector<std::vector<double>> D0;  ///< D0 of the firing law, nph x nph
    std::vector<double> exit;             ///< row sums of D1, the per-phase completion rates
    std::vector<double> pie;              ///< entry (restart) vector of the firing law
};

/** The brackets; each vector pair holds the minimum then the maximum. */
struct SpnLpBounds {
    std::vector<std::size_t> places;     ///< 1-based node indices, in level order
    std::vector<std::string> levelname;
    std::vector<SpnLpMode> modes;
    std::vector<double> tokens_lo, tokens_hi;
    std::vector<double> place_tput_lo, place_tput_hi;
    std::vector<double> mode_tput_lo, mode_tput_hi;
    std::vector<double> mode_util_lo, mode_util_hi;
    std::vector<double> bound;           ///< a priori per-level cap, inf where none
    std::size_t nplacelevels = 0;
    std::size_t nclasses = 1;            ///< R, the stride of the place-major levels
    bool markovian = true;
    std::size_t nvars = 0;
    std::size_t nrows = 0;
};

namespace detail {

/**
 * The width above which a polytope goes to the sparse backend: `lp_solve`'s own
 * cut, stated here so the call passes it. Without HiGHS the dense tableau
 * answers up to `lp::kDenseSimplexMaxCols` and a wider polytope is refused by
 * name (`LINE:unsupported:LpSize`) instead of running for hours.
 */
constexpr std::size_t kSpnLpDenseMaxCols = 512;

/**
 * One LP. An infeasible or unbounded program answers NaN, as MATLAB does.
 *
 * A NARROW POLYTOPE THE DENSE TABLEAU CALLS INFEASIBLE IS RE-SOLVED BY HiGHS.
 * The dense path is Bland's rule over a double tableau with an absolute pivot
 * tolerance and no pivot-size safeguard, and on a badly scaled program it can
 * pivot on a tiny element and blow up: the phase-type expansion of a
 * hyperexponential mode (completion rates s_i*alpha_j down to ~1e-3 beside
 * ~1) gives exactly that, a 39-column polytope that is feasible (HiGHS, and
 * MATLAB's and Python's linprog, solve it) but whose phase 1 ended with an
 * artificial residual of ~2e13, so every bound came back NaN. The reference
 * solves these programs with HiGHS, so a non-optimal dense answer is checked
 * against it rather than reported; a program the dense tableau solves keeps
 * its answer bit for bit.
 */
inline double spn_lp_opt(lp::LpModel<double>& m, const std::vector<double>& c, bool minimize) {
    for (std::size_t j = 0; j < m.num_vars(); ++j) m.set_cost(j, c[j]);
    m.set_maximize(!minimize);
    lp::LpSolution<double> sol = lp::lp_solve(m, kSpnLpDenseMaxCols);
#ifdef LINE_MP_HAVE_HIGHS
    if (!sol.ok() && m.num_vars() <= kSpnLpDenseMaxCols) sol = lp::highs_solve(m);
#endif
    if (!sol.ok() || !std::isfinite(sol.objective)) return std::numeric_limits<double>::quiet_NaN();
    return sol.objective;
}

/**
 * Throughput of a closed single-class network of single-server stations with
 * demands D at population N, by exact MVA; 0 at N = 0.
 */
inline double spn_cyclic_mva(const std::vector<double>& D, long long N) {
    std::vector<double> Q(D.size(), 0.0);
    std::vector<double> Rk(D.size(), 0.0);
    double X = 0.0;
    for (long long n = 1; n <= N; ++n) {
        double tot = 0.0;
        for (std::size_t k = 0; k < D.size(); ++k) {
            Rk[k] = D[k] * (1.0 + Q[k]);
            tot += Rk[k];
        }
        X = static_cast<double>(n) / tot;
        for (std::size_t k = 0; k < D.size(); ++k) Q[k] = X * Rk[k];
    }
    return X;
}

/**
 * Per-mode caps theta_e <= theta'_e of Liu (1998) Thms 1 and 2, where theta'_e
 * is the throughput of mode e in a subnet considered in isolation, for two
 * subnet classes whose isolated throughput is a product form.
 *
 * THM 1, elementary circuits of a strongly connected marked graph. A level is a
 * marked-graph level when exactly one mode consumes from it and exactly one
 * mode creates on it, both with weight 1; such a level touches no mode outside
 * any circuit through it, which is the theorem's isolation premise. A circuit
 * over those levels whose modes are all distinct is a cyclic network of
 * single-server stations, one per mode, holding the circuit's tokens.
 *
 * THM 2, strongly connected state machines. A state-machine mode consumes one
 * token from exactly one level and creates one on exactly one level; a
 * state-machine level is touched only by such modes. A strongly connected
 * component of those levels that every touching mode keeps inside is a closed
 * Gordon-Newell network with one station per level. Its modes have a single
 * input level in the whole net, so every conflict in it is an equal conflict
 * there, which is the theorem's premise.
 *
 * A mode with an inhibitor arc on a level of its own subnet keeps that arc in
 * isolation and breaks the product form, so such a subnet is skipped. Every cap
 * is valid whatever subnets are left out; the set is only a tightening.
 */
inline std::vector<double> spn_subnet_tput(const std::vector<SpnLpMode>& md,
                                           const std::vector<double>& mu,
                                           const std::vector<long long>& m0, std::size_t L) {
    const std::size_t maxcircuits = 1000;
    const std::size_t E = md.size();
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<double> cap(E, inf);
    std::vector<std::vector<std::size_t>> ins(L), outs(L);
    for (std::size_t l = 0; l < L; ++l)
        for (std::size_t e = 0; e < E; ++e) {
            if (md[e].enab[l] > 0) ins[l].push_back(e);
            if (md[e].fire[l] > 0) outs[l].push_back(e);
        }

    // ---- Thm 1: circuits over marked-graph levels
    std::vector<bool> mg(L, false);
    std::vector<std::size_t> nxtmode(L, 0);
    for (std::size_t l = 0; l < L; ++l)
        if (ins[l].size() == 1 && outs[l].size() == 1 && md[ins[l][0]].enab[l] == 1.0 &&
            md[outs[l][0]].fire[l] == 1.0) {
            mg[l] = true;
            nxtmode[l] = ins[l][0];
        }
    std::vector<std::vector<std::size_t>> succ(L);
    for (std::size_t l = 0; l < L; ++l)
        if (mg[l])
            for (std::size_t l2 = 0; l2 < L; ++l2)
                if (mg[l2] && md[nxtmode[l]].fire[l2] > 0) succ[l].push_back(l2);
    std::vector<std::vector<std::size_t>> circuits;
    for (std::size_t s0 = 0; s0 < L; ++s0) {
        if (!mg[s0] || circuits.size() >= maxcircuits) continue;
        // iterative DFS over levels > s0; pos holds the next successor to try
        // at each depth, so each circuit is found once, from its least level
        std::vector<std::size_t> path(1, s0);
        std::vector<std::size_t> pos(1, 0);
        while (!path.empty() && circuits.size() < maxcircuits) {
            const std::size_t node = path.back();
            const std::size_t k = pos.back();
            if (k >= succ[node].size()) {
                path.pop_back();
                pos.pop_back();
                continue;
            }
            pos.back() = k + 1;
            const std::size_t l2 = succ[node][k];
            if (l2 == s0) {
                circuits.push_back(path);
            } else if (l2 > s0) {
                bool onpath = false;
                for (std::size_t j = 0; j < path.size(); ++j)
                    if (path[j] == l2) onpath = true;
                if (!onpath) {
                    path.push_back(l2);
                    pos.push_back(0);
                }
            }
        }
    }
    for (std::size_t c = 0; c < circuits.size(); ++c) {
        const std::vector<std::size_t>& circ = circuits[c];
        std::vector<std::size_t> cm(circ.size(), 0);
        long long N = 0;
        for (std::size_t j = 0; j < circ.size(); ++j) {
            cm[j] = nxtmode[circ[j]];
            N += m0[circ[j]];
        }
        bool ok = true;
        for (std::size_t a = 0; a < cm.size() && ok; ++a)
            for (std::size_t b = a + 1; b < cm.size(); ++b)
                if (cm[a] == cm[b]) ok = false;
        for (std::size_t a = 0; a < cm.size() && ok; ++a)
            for (std::size_t j = 0; j < circ.size(); ++j)
                if (std::isfinite(md[cm[a]].inhib[circ[j]])) ok = false;
        if (!ok) continue;
        std::vector<double> D(cm.size(), 0.0);
        for (std::size_t j = 0; j < cm.size(); ++j) D[j] = 1.0 / mu[cm[j]];
        const double X = spn_cyclic_mva(D, N);
        for (std::size_t j = 0; j < cm.size(); ++j) cap[cm[j]] = std::min(cap[cm[j]], X);
    }

    // ---- Thm 2: strongly connected state machines
    std::vector<bool> smmode(E, false);
    std::vector<std::size_t> src(E, 0), dst(E, 0);
    for (std::size_t e = 0; e < E; ++e) {
        std::size_t na = 0, nb = 0, a = 0, b = 0;
        for (std::size_t l = 0; l < L; ++l) {
            if (md[e].enab[l] > 0) {
                ++na;
                a = l;
            }
            if (md[e].fire[l] > 0) {
                ++nb;
                b = l;
            }
        }
        if (na == 1 && nb == 1 && md[e].enab[a] == 1.0 && md[e].fire[b] == 1.0) {
            smmode[e] = true;
            src[e] = a;
            dst[e] = b;
        }
    }
    std::vector<bool> sm(L, false);
    for (std::size_t l = 0; l < L; ++l) {
        bool any = false, all = true;
        for (std::size_t e = 0; e < E; ++e)
            if (md[e].enab[l] > 0 || md[e].fire[l] > 0) {
                any = true;
                if (!smmode[e]) all = false;
            }
        sm[l] = any && all;
    }
    std::vector<std::vector<bool>> reach(L, std::vector<bool>(L, false));
    for (std::size_t l = 0; l < L; ++l) {
        if (!sm[l]) continue;
        reach[l][l] = true;
        std::vector<std::size_t> todo(1, l);
        while (!todo.empty()) {
            const std::size_t u = todo.back();
            todo.pop_back();
            for (std::size_t j = 0; j < ins[u].size(); ++j) {
                const std::size_t v = dst[ins[u][j]];
                if (sm[v] && !reach[l][v]) {
                    reach[l][v] = true;
                    todo.push_back(v);
                }
            }
        }
    }
    std::vector<bool> done(L, false);
    for (std::size_t l = 0; l < L; ++l) {
        if (!sm[l] || done[l]) continue;
        std::vector<std::size_t> comp;
        for (std::size_t v = 0; v < L; ++v)
            if (reach[l][v] && reach[v][l]) {
                comp.push_back(v);
                done[v] = true;
            }
        const std::size_t n = comp.size();
        std::vector<long long> pos(L, -1);
        for (std::size_t i = 0; i < n; ++i) pos[comp[i]] = static_cast<long long>(i);
        std::vector<std::size_t> cmodes;
        for (std::size_t e = 0; e < E; ++e)
            for (std::size_t i = 0; i < n; ++i)
                if (md[e].enab[comp[i]] > 0 || md[e].fire[comp[i]] > 0) {
                    cmodes.push_back(e);
                    break;
                }
        bool closed = true;
        for (std::size_t j = 0; j < cmodes.size(); ++j) {
            const std::size_t e = cmodes[j];
            if (pos[src[e]] < 0 || pos[dst[e]] < 0) closed = false;
            for (std::size_t i = 0; i < n; ++i)
                if (std::isfinite(md[e].inhib[comp[i]])) closed = false;
        }
        if (!closed) continue;
        std::vector<double> rate(n, 0.0);
        for (std::size_t j = 0; j < cmodes.size(); ++j)
            rate[static_cast<std::size_t>(pos[src[cmodes[j]]])] += mu[cmodes[j]];
        // visit ratios v = v P with v[0] = 1: (I - P)^T with row 0 replaced
        std::vector<std::vector<double>> A(n, std::vector<double>(n, 0.0));
        for (std::size_t i = 0; i < n; ++i) A[i][i] = 1.0;
        for (std::size_t j = 0; j < cmodes.size(); ++j) {
            const std::size_t e = cmodes[j];
            const std::size_t i = static_cast<std::size_t>(pos[src[e]]);
            const std::size_t k = static_cast<std::size_t>(pos[dst[e]]);
            A[k][i] -= mu[e] / rate[i];
        }
        std::vector<double> vis(n, 0.0);
        for (std::size_t k = 0; k < n; ++k) A[0][k] = 0.0;
        A[0][0] = 1.0;
        vis[0] = 1.0;
        // Gaussian elimination with partial pivoting, in place on (A, vis)
        for (std::size_t c = 0; c < n; ++c) {
            std::size_t piv = c;
            for (std::size_t r = c + 1; r < n; ++r)
                if (std::fabs(A[r][c]) > std::fabs(A[piv][c])) piv = r;
            std::swap(A[c], A[piv]);
            std::swap(vis[c], vis[piv]);
            for (std::size_t r = c + 1; r < n; ++r) {
                const double f = A[r][c] / A[c][c];
                if (f == 0.0) continue;
                for (std::size_t k = c; k < n; ++k) A[r][k] -= f * A[c][k];
                vis[r] -= f * vis[c];
            }
        }
        for (std::size_t r = n; r-- > 0;) {
            double acc = vis[r];
            for (std::size_t k = r + 1; k < n; ++k) acc -= A[r][k] * vis[k];
            vis[r] = acc / A[r][r];
        }
        long long N = 0;
        std::vector<double> D(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            N += m0[comp[i]];
            D[i] = vis[i] / rate[i];
        }
        const double X = spn_cyclic_mva(D, N);
        for (std::size_t j = 0; j < cmodes.size(); ++j) {
            const std::size_t e = cmodes[j];
            const std::size_t i = static_cast<std::size_t>(pos[src[e]]);
            cap[e] = std::min(cap[e], X * vis[i] * mu[e] / rate[i]);
        }
    }
    return cap;
}

/** The expanded net of `spn_lp_expand` and its map back to the declared modes. */
struct SpnLpExpansion {
    std::vector<SpnLpMode> md;                ///< children, over the expanded levels
    std::vector<std::vector<long long>> S;    ///< invariants, plus one per phase-type mode
    std::vector<long long> V;
    std::vector<long long> m0;
    std::vector<double> B;                    ///< per-level caps, 1 on a phase level
    std::vector<std::size_t> parent;          ///< declared mode of each child
    std::vector<int> comp;                    ///< 1 when the child completes its parent
    std::vector<std::vector<std::size_t>> reps;  ///< per declared mode, one child per phase
};

/**
 * The equivalent exponential single-server net of the reference's Sec. 7.
 *
 * K-FOLD TRANSITIONS. A mode with c servers fires at rate min(d, c) mu, where d
 * is its enabling degree (afterGlobalEvent). It becomes K = min(c, d_max)
 * copies, copy k consuming k*pi and returning (k-1)*pi, so it is enabled
 * exactly when d >= k and its firing has the declared effect; d_max is read off
 * the invariant caps B, and an infinite-server mode with no finite cap is
 * refused, since the reference's construction needs bounded markings. A
 * single-server exponential mode is the case K = 1, carried over as it is.
 *
 * STATE MACHINES. On the Markovian side a phase-type mode (alpha, D0, s)
 * becomes one level per phase (holding one token, a new invariant) and the
 * modes: phase move i -> j at D0(i,j), with test arcs on its inputs, and
 * completion from i with next phase j at s_i alpha_j, which consumes and
 * creates as the declared mode does. The reference's construction is AGE
 * memory; LINE restarts a disabled firing (afterGlobalEvent drops the phase),
 * and the two coincide exactly when the mode, once enabled, stays enabled until
 * it fires. That is required here: no other mode may remove tokens from one of
 * its input levels or add tokens to one of its inhibitor levels.
 */
inline SpnLpExpansion spn_lp_expand(const std::vector<SpnLpMode>& decl,
                                    const std::vector<std::vector<long long>>& S,
                                    const std::vector<long long>& V,
                                    const std::vector<long long>& m0,
                                    const std::vector<double>& B, std::size_t L0,
                                    bool markovian) {
    const double inf = std::numeric_limits<double>::infinity();
    const std::size_t E0 = decl.size();
    const std::size_t none = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> phbase(E0, none);
    std::size_t Lx = L0;
    for (std::size_t e = 0; e < E0; ++e)
        if (markovian && decl[e].nph > 1) {
            phbase[e] = Lx;
            Lx += decl[e].nph;
        }
    SpnLpExpansion x;
    x.reps.assign(E0, std::vector<std::size_t>());
    for (std::size_t e = 0; e < E0; ++e) {
        const SpnLpMode& me = decl[e];
        SpnLpMode base;
        base.trans = me.trans;
        base.mode = me.mode;
        base.enab.assign(Lx, 0.0);
        base.inhib.assign(Lx, inf);
        base.fire.assign(Lx, 0.0);
        for (std::size_t l = 0; l < L0; ++l) {
            base.enab[l] = me.enab[l];
            base.inhib[l] = me.inhib[l];
            base.fire[l] = me.fire[l];
        }
        if (phbase[e] == none) {
            std::size_t K = 1;
            if (me.servers != 1.0) {
                double dmax = inf;
                for (std::size_t l = 0; l < L0; ++l)
                    if (me.enab[l] > 0) dmax = std::min(dmax, std::floor(B[l] / me.enab[l]));
                const double kk = std::min(me.servers, dmax);
                if (!std::isfinite(kk))
                    throw UnsupportedError(
                        ErrorKind{"MultiServer"},
                        "spn_lpbnd: mode " + std::to_string(me.mode + 1) + " of node " +
                            std::to_string(me.trans) + " has " + std::to_string(me.servers) +
                            " servers and no finite bound on its enabling degree; the K-fold "
                            "expansion of the reference's Section 7 needs bounded markings");
                K = kk < 1.0 ? 1 : static_cast<std::size_t>(kk);
            }
            x.reps[e].push_back(x.md.size());
            for (std::size_t k = 1; k <= K; ++k) {
                SpnLpMode c = base;
                const double kd = static_cast<double>(k);
                for (std::size_t l = 0; l < Lx; ++l) {
                    c.enab[l] = kd * base.enab[l];
                    c.fire[l] = base.fire[l] + (kd - 1.0) * base.enab[l];
                }
                c.rate = me.rate;
                x.md.push_back(c);
                x.parent.push_back(e);
                x.comp.push_back(1);
            }
            continue;
        }
        for (std::size_t l = 0; l < L0; ++l) {
            bool removed = false;
            bool added = false;
            for (std::size_t o = 0; o < E0; ++o) {
                if (o == e) continue;
                const double nx = decl[o].fire[l] - decl[o].enab[l];
                if (nx < 0) removed = true;
                if (nx > 0) added = true;
            }
            if ((me.enab[l] > 0 && removed) || (std::isfinite(me.inhib[l]) && added))
                throw UnsupportedError(
                    ErrorKind{"PhaseType"},
                    "spn_lpbnd: mode " + std::to_string(me.mode + 1) + " of node " +
                        std::to_string(me.trans) +
                        " has a phase-type firing time and another mode can disable it "
                        "before it fires; LINE restarts a disabled firing, while the "
                        "state-machine expansion of the reference's Section 7 keeps its phase, "
                        "and the two agree only on a mode that stays enabled until it fires. "
                        "Use the operational bound, which needs only the mean");
        }
        const std::size_t nph = me.nph;
        const std::size_t b = phbase[e];
        std::vector<std::size_t> first(nph, none);
        for (std::size_t i = 0; i < nph; ++i)
            for (std::size_t j = 0; j < nph; ++j) {
                if (i == j || !(me.D0[i][j] > 0)) continue;
                SpnLpMode c = base;
                c.enab[b + i] += 1.0;
                c.fire = base.enab;
                c.fire[b + j] += 1.0;
                c.rate = me.D0[i][j];
                if (first[i] == none) first[i] = x.md.size();
                x.md.push_back(c);
                x.parent.push_back(e);
                x.comp.push_back(0);
            }
        for (std::size_t i = 0; i < nph; ++i)
            for (std::size_t j = 0; j < nph; ++j) {
                const double r = me.exit[i] * me.pie[j];
                if (!(r > 0)) continue;
                SpnLpMode c = base;
                c.enab[b + i] += 1.0;
                c.fire[b + j] += 1.0;
                c.rate = r;
                if (first[i] == none) first[i] = x.md.size();
                x.md.push_back(c);
                x.parent.push_back(e);
                x.comp.push_back(1);
            }
        for (std::size_t i = 0; i < nph; ++i)
            if (first[i] != none) x.reps[e].push_back(first[i]);
    }
    x.S.reserve(S.size() + E0);
    for (std::size_t i = 0; i < S.size(); ++i) {
        std::vector<long long> row(Lx, 0);
        for (std::size_t l = 0; l < L0 && l < S[i].size(); ++l) row[l] = S[i][l];
        x.S.push_back(row);
    }
    x.V = V;
    x.m0.assign(Lx, 0);
    for (std::size_t l = 0; l < L0 && l < m0.size(); ++l) x.m0[l] = m0[l];
    x.B.assign(Lx, 1.0);
    for (std::size_t l = 0; l < L0; ++l) x.B[l] = B[l];
    for (std::size_t e = 0; e < E0; ++e) {
        if (phbase[e] == none) continue;
        std::vector<long long> row(Lx, 0);
        for (std::size_t i = 0; i < decl[e].nph; ++i) row[phbase[e] + i] = 1;
        x.S.push_back(row);
        x.V.push_back(1);
        std::size_t j0 = 0;
        while (j0 + 1 < decl[e].nph && !(decl[e].pie[j0] > 0)) ++j0;
        x.m0[phbase[e] + j0] = 1;
    }
    return x;
}

}  // namespace detail

/**
 * Bracket the mean tokens and the throughputs of a stochastic Petri net.
 *
 * @param sn a NetworkStruct holding Places and Transitions
 * @param options the relaxation options
 * @return the brackets, per place level and per mode
 */
template <class T>
SpnLpBounds spn_lpbnd(const qn::NetworkStruct<T>& sn,
                      const SpnLpOptions& options = SpnLpOptions()) {
    const double inf = std::numeric_limits<double>::infinity();

    std::vector<std::size_t> places, transitions;
    for (std::size_t i = 1; i <= sn.nodes.size(); ++i) {
        if (sn.nodes[i - 1].nodetype == lang::NodeType::Place) places.push_back(i);
        else if (sn.nodes[i - 1].nodetype == lang::NodeType::Transition) transitions.push_back(i);
    }
    if (places.empty() || transitions.empty())
        throw InputError("spn_lpbnd: the model holds no Place or no Transition node");
    const std::size_t P = places.size();
    const std::size_t R = sn.nclasses;
    const std::size_t L0 = P * R;  // place levels, place-major: l = pp * R + k

    // ---- the (transition, mode) table. spn_mdd builds the same one, but only
    // as a step of reachable-set construction, which is the cost this bound
    // exists to avoid.
    std::vector<SpnLpMode> decl;
    for (std::size_t t = 0; t < transitions.size(); ++t) {
        const std::size_t ind = transitions[t];
        const typename std::map<std::size_t, qn::TransitionParam<T>>::const_iterator it =
            sn.transparam.find(ind);
        if (it == sn.transparam.end()) continue;
        const qn::TransitionParam<T>& tp = it->second;
        for (std::size_t m = 0; m < tp.nmodes; ++m) {
            if (m < tp.timing.size() && tp.timing[m] == lang::TimingStrategy::IMMEDIATE)
                throw UnsupportedError(ErrorKind{"Immediate"}, "spn_lpbnd: mode " + std::to_string(m + 1) + " of node " +
                                       std::to_string(ind) +
                                       " is IMMEDIATE; the moment relaxation is written for a net "
                                       "whose transitions all have finite rates, so vanishing "
                                       "states must be eliminated first");
            if (m < tp.firingdep.size() && tp.firingdep[m])
                throw UnsupportedError(ErrorKind{"MarkingDependence"}, "spn_lpbnd: mode " + std::to_string(m + 1) + " of node " +
                                       std::to_string(ind) +
                                       " has a marking-dependent firing rate; the uniformization "
                                       "step needs one rate per mode");
            const double srv = m < tp.nmodeservers.size() ? tp.nmodeservers[m] : 1.0;
            if (m >= tp.firingproc.size() || tp.firingproc[m].disabled)
                throw InputError("spn_lpbnd: mode " + std::to_string(m + 1) + " of node " +
                                 std::to_string(ind) + " has no firing process");
            SpnLpMode e;
            e.trans = ind;
            e.mode = m;
            e.enab.assign(L0, 0.0);
            e.inhib.assign(L0, inf);
            e.fire.assign(L0, 0.0);
            // the reference's i_arcvec: the per-class arc at (place, class), 0
            // (max'ed) for enabling and firing, Inf for an absent inhibitor
            const Matrix<T>* en = m < tp.enabling.size() ? &tp.enabling[m] : nullptr;
            const Matrix<T>* ih = m < tp.inhibiting.size() ? &tp.inhibiting[m] : nullptr;
            const Matrix<T>* fi = m < tp.firing.size() ? &tp.firing[m] : nullptr;
            for (std::size_t pp = 0; pp < P; ++pp) {
                const std::size_t q = places[pp] - 1;  // arcs are indexed by node
                for (std::size_t k = 0; k < R; ++k) {
                    const std::size_t l = pp * R + k;
                    if (en && q < en->rows() && k < en->cols())
                        e.enab[l] = std::max(0.0, num_traits<T>::to_double((*en)(q, k)));
                    if (ih && q < ih->rows() && k < ih->cols())
                        e.inhib[l] = num_traits<T>::to_double((*ih)(q, k));
                    if (fi && q < fi->rows() && k < fi->cols())
                        e.fire[l] = std::max(0.0, num_traits<T>::to_double((*fi)(q, k)));
                }
            }
            // A PHASE-TYPE FIRING LAW IS WHERE THE TWO VARIANTS PART. The mean
            // of a (D0,D1) pair is all the operational bound needs; the
            // Markovian one needs the marking alone to be the state, so it
            // expands a multi-phase mode into the state machine of its phases
            // (detail::spn_lp_expand), which reads D0, the per-phase exit rates
            // and the entry law kept here.
            const mam::Map<T> proc = lang::dist_to_map(tp.firingproc[m]);
            const std::size_t nph = proc.order();
            if (srv != 1.0 && nph > 1)
                throw UnsupportedError(ErrorKind{"MultiServer"},
                                       "spn_lpbnd: mode " + std::to_string(m + 1) + " of node " +
                                           std::to_string(ind) + " has " + std::to_string(srv) +
                                           " servers and a phase-type firing time; the K-fold "
                                           "expansion of the reference's Section 7 is written for "
                                           "exponential servers, and its state-machine expansion "
                                           "for a single server, so the combination has no "
                                           "expansion");
            const double mean = num_traits<T>::to_double(mam::map_mean(proc));
            e.rate = nph == 1 ? num_traits<T>::to_double(proc.D1(0, 0)) : 1.0 / mean;
            if (!(e.rate > 0) || !std::isfinite(e.rate))
                throw InputError("spn_lpbnd: mode " + std::to_string(m + 1) + " of node " +
                                 std::to_string(ind) + " has mean firing rate " +
                                 std::to_string(e.rate) + "; a bound needs a finite positive one");
            e.servers = srv;
            e.nph = nph;
            e.D0.assign(nph, std::vector<double>(nph, 0.0));
            e.exit.assign(nph, 0.0);
            for (std::size_t i = 0; i < nph; ++i)
                for (std::size_t j = 0; j < nph; ++j) {
                    e.D0[i][j] = num_traits<T>::to_double(proc.D0(i, j));
                    e.exit[i] += num_traits<T>::to_double(proc.D1(i, j));
                }
            // LINE restarts a phase-type firing from its entry law, which the
            // (D0,D1) pair carries as D1 = exit * pie (spn_mdd reads it the
            // same way; the struct has no separate firingpie). Only the
            // Markovian expansion reads it.
            e.pie.assign(nph, 0.0);
            e.pie[0] = 1.0;
            if (options.markovian && nph > 1) {
                const std::vector<T> pv =
                    mdd::mdd_entry_law(std::vector<T>(), proc.D1, nph, m, "spn_lpbnd");
                for (std::size_t j = 0; j < nph && j < pv.size(); ++j)
                    e.pie[j] = num_traits<T>::to_double(pv[j]);
            }
            decl.push_back(e);
        }
    }
    if (decl.empty()) throw InputError("spn_lpbnd: the net has no firing mode");

    // Per-level a priori bounds and the conserved sums, both off the same
    // minimal-support P-invariant basis. The reference writes its "cycle
    // population" family for UNWEIGHTED cycles; spn_sinvariants returns the
    // weighted invariants S m = V, which are equally linear and strictly
    // tighter, so those are what is emitted.
    // The reference's i_initmarking: the declared per-place state first
    // (State.initialOccupancy), and when no place declares a token the
    // reference-station default spn_sinvariants builds; options.init overrides.
    std::vector<double> init = options.init;
    if (init.empty()) {
        std::vector<double> declared(L0, 0.0);
        bool anyset = false;
        for (std::size_t pp = 0; pp < P; ++pp) {
            const typename std::map<std::size_t, std::vector<T>>::const_iterator it =
                sn.initmarking.find(places[pp]);
            if (it == sn.initmarking.end()) continue;
            for (std::size_t k = 0; k < R && k < it->second.size(); ++k) {
                const double v = num_traits<T>::to_double(it->second[k]);
                declared[pp * R + k] = v > 0 ? v : 0.0;
                anyset = anyset || v > 0;
            }
        }
        if (anyset) init = declared;
    }
    const SpnInvariants inv = spn_sinvariants(sn, init);
    std::vector<double> B0(L0, inf);
    for (std::size_t i = 0; i < inv.S.size(); ++i)
        for (std::size_t l = 0; l < L0; ++l)
            if (inv.S[i][l] > 0)
                B0[l] = std::min(B0[l], std::floor(static_cast<double>(inv.V[i]) /
                                                   static_cast<double>(inv.S[i][l])));

    // ---- Section 7 of the reference: expand every phase-type mode (Markovian
    // side) into the state machine of its phases, so that the relaxation below
    // sees an equivalent net with exponential modes only. The reported measures
    // are mapped back onto the declared levels and modes at the end.
    const detail::SpnLpExpansion xp =
        detail::spn_lp_expand(decl, inv.S, inv.V, inv.m0, B0, L0, options.markovian);
    const std::vector<SpnLpMode>& md = xp.md;
    const std::vector<std::vector<long long>>& S = xp.S;
    const std::vector<long long>& V = xp.V;
    const std::vector<long long>& m0 = xp.m0;
    const std::vector<double>& B = xp.B;
    const std::size_t E = md.size();
    const std::size_t E0 = decl.size();
    const std::size_t L = B.size();

    std::vector<double> mu(E, 0.0);
    std::vector<std::vector<double>> net(E, std::vector<double>(L, 0.0));
    for (std::size_t e = 0; e < E; ++e) {
        mu[e] = md[e].rate;
        for (std::size_t l = 0; l < L; ++l) net[e][l] = md[e].fire[l] - md[e].enab[l];
    }

    // ---- variable layout
    const std::size_t ix = 0;
    const std::size_t iq = L;
    const std::size_t ith = L + E;
    const std::size_t iu = L + 2 * E;
    const std::size_t iy = L + 3 * E;
    const std::size_t nv = options.markovian ? L + 3 * E + L * E : L + 3 * E;

    lp::LpModel<double> lpm(nv);
    for (std::size_t e = 0; e < E; ++e) lpm.set_bounds(iq + e, 0.0, 1.0);
    for (std::size_t l = 0; l < L; ++l) {
        if (std::isfinite(B[l])) {
            lpm.set_bounds(ix + l, 0.0, B[l]);
            if (options.markovian)
                for (std::size_t e = 0; e < E; ++e) lpm.set_bounds(iy + l * E + e, 0.0, B[l]);
        }
    }

    const double tol = options.tol;

    // ---- subnet throughputs (Thms 1 and 2), opt-in: the reference's u.b.1
    // column. A cap on th(e) is a column bound, so it enters as one.
    if (options.subnet && options.markovian) {
        const std::vector<double> caps = detail::spn_subnet_tput(md, mu, m0, L);
        for (std::size_t e = 0; e < E; ++e)
            if (std::isfinite(caps[e])) lpm.set_bounds(ith + e, 0.0, caps[e]);
    }

    // ---- (1) throughput: th_e = mu_e q_e
    for (std::size_t e = 0; e < E; ++e) {
        lpm.row_clear();
        lpm.row_add(ith + e, 1.0);
        lpm.row_add(iq + e, -mu[e]);
        lpm.emit_eq(0.0);
    }

    // ---- (2) flow balance: tokens are created at a level at the rate they are
    // consumed there. Holds for any stable net, Markovian or not.
    for (std::size_t l = 0; l < L; ++l) {
        lpm.row_clear();
        for (std::size_t e = 0; e < E; ++e) lpm.row_add(iq + e, mu[e] * net[e][l]);
        lpm.emit_eq(0.0);
    }

    // ---- (3)+(4) second moment and population covariance, from the
    // stationarity of E[X_l1 X_l2] under the uniformized chain. Table 1 writes
    // the q side as four sums over set intersections; since the memberships are
    // exactly "sigma > 0" and "pi > 0", those collapse to
    //     -(sigma_1 - pi_1)(sigma_2 - pi_2) = -net_1 net_2
    // per mode, which also makes the l1 == l2 case reduce to the second-moment
    // family with no separate derivation.
    if (options.markovian) {
        for (std::size_t l1 = 0; l1 < L; ++l1)
            for (std::size_t l2 = l1; l2 < L; ++l2) {
                lpm.row_clear();
                for (std::size_t e = 0; e < E; ++e) {
                    // at l1 == l2 the two y terms address the same column and
                    // row_add SUMS them, which is the factor of two the
                    // reference's (6) carries
                    lpm.row_add(iy + l1 * E + e, mu[e] * net[e][l2]);
                    lpm.row_add(iy + l2 * E + e, mu[e] * net[e][l1]);
                    lpm.row_add(iq + e, mu[e] * net[e][l1] * net[e][l2]);
                }
                lpm.emit_eq(0.0);
            }
    }

    // ---- (5) liveness, only when the caller vouches for it
    if (options.assumelive) {
        lpm.row_clear();
        for (std::size_t e = 0; e < E; ++e) lpm.row_add(iq + e, 1.0);
        lpm.emit_ge(1.0 - tol);
        if (options.markovian)
            for (std::size_t l = 0; l < L; ++l) {
                lpm.row_clear();
                lpm.row_add(ix + l, 1.0);
                for (std::size_t e = 0; e < E; ++e) lpm.row_add(iy + l * E + e, -1.0);
                lpm.emit_le(tol);
            }
    }

    // ---- (6) conflicting transitions: a mode that consumes no more and is
    // inhibited no sooner is enabled whenever the other is
    for (std::size_t e1 = 0; e1 < E; ++e1)
        for (std::size_t e2 = 0; e2 < E; ++e2) {
            if (e1 == e2) continue;
            bool dominated = true;
            for (std::size_t l = 0; l < L && dominated; ++l)
                if (!(md[e1].enab[l] <= md[e2].enab[l] && md[e1].inhib[l] >= md[e2].inhib[l]))
                    dominated = false;
            if (dominated) {
                lpm.row_clear();
                lpm.row_add(iq + e1, 1.0);
                lpm.row_add(iq + e2, -1.0);
                lpm.emit_ge(-tol);
            }
        }

    // ---- (7) boundedness, per level; and (8) cycle population, as the
    // weighted invariant equalities and their y companions
    if (options.markovian)
        for (std::size_t l = 0; l < L; ++l) {
            if (!std::isfinite(B[l])) continue;
            for (std::size_t e = 0; e < E; ++e) {
                lpm.row_clear();
                lpm.row_add(iy + l * E + e, 1.0);
                lpm.row_add(iq + e, -B[l]);
                lpm.emit_le(tol);
                lpm.row_clear();
                lpm.row_add(ix + l, 1.0);
                lpm.row_add(iy + l * E + e, -1.0);
                lpm.row_add(iq + e, B[l]);
                lpm.emit_le(B[l] + tol);
                if (B[l] > 0) {
                    lpm.row_clear();
                    lpm.row_add(ix + l, 1.0 - 1.0 / B[l]);
                    lpm.row_add(iy + l * E + e, -1.0);
                    lpm.row_add(iq + e, 1.0);
                    lpm.emit_ge(-tol);
                }
            }
        }
    for (std::size_t i = 0; i < S.size(); ++i) {
        lpm.row_clear();
        for (std::size_t l = 0; l < L; ++l) lpm.row_add(ix + l, static_cast<double>(S[i][l]));
        lpm.emit_eq(static_cast<double>(V[i]));
        if (options.markovian)
            for (std::size_t e = 0; e < E; ++e) {
                lpm.row_clear();
                for (std::size_t l = 0; l < L; ++l)
                    lpm.row_add(iy + l * E + e, static_cast<double>(S[i][l]));
                lpm.row_add(iq + e, -static_cast<double>(V[i]));
                lpm.emit_eq(0.0);
            }
    }

    // ---- (9) reachable marking: the mean lies in the state-equation cone
    for (std::size_t l = 0; l < L; ++l) {
        lpm.row_clear();
        lpm.row_add(ix + l, 1.0);
        for (std::size_t e = 0; e < E; ++e) lpm.row_add(iu + e, -net[e][l]);
        lpm.emit_eq(static_cast<double>(m0[l]));
    }

    // ---- (10) sample-path comparisons
    if (options.markovian) {
        double mutot = 0;
        for (std::size_t e = 0; e < E; ++e) mutot += mu[e];
        for (std::size_t l = 0; l < L; ++l) {
            for (std::size_t e = 0; e < E; ++e) {
                lpm.row_clear();
                lpm.row_add(iy + l * E + e, 1.0);
                lpm.row_add(ix + l, -1.0);
                lpm.emit_le(tol);
                if (md[e].enab[l] > 0) {
                    lpm.row_clear();
                    lpm.row_add(iy + l * E + e, 1.0);
                    lpm.row_add(iq + e, -md[e].enab[l]);
                    lpm.emit_ge(-tol);
                }
                if (std::isfinite(md[e].inhib[l])) {
                    lpm.row_clear();
                    lpm.row_add(iy + l * E + e, 1.0);
                    lpm.row_add(iq + e, -(md[e].inhib[l] - 1.0));
                    lpm.emit_le(tol);
                }
            }
            lpm.row_clear();
            lpm.row_add(ix + l, mutot);
            for (std::size_t e = 0; e < E; ++e) lpm.row_add(iy + l * E + e, -mu[e]);
            lpm.emit_ge(-tol);
        }
        for (std::size_t e = 0; e < E; ++e) {
            std::size_t ent = 0;
            std::size_t nent = 0;
            bool inhibited = false;
            for (std::size_t l = 0; l < L; ++l) {
                if (md[e].enab[l] > 0) {
                    ent = l;
                    ++nent;
                }
                if (std::isfinite(md[e].inhib[l])) inhibited = true;
            }
            if (nent == 1 && !inhibited) {
                lpm.row_clear();
                lpm.row_add(ix + ent, 1.0);
                lpm.row_add(iy + ent * E + e, -1.0);
                lpm.emit_le(md[e].enab[ent] - 1.0 + tol);
            }
        }
    }

    // ---- (11) enabling bounds, from Chernoff's inequality on the marking
    for (std::size_t e = 0; e < E; ++e) {
        std::vector<std::size_t> ent, inh;
        for (std::size_t l = 0; l < L; ++l) {
            if (md[e].enab[l] > 0) ent.push_back(l);
            if (std::isfinite(md[e].inhib[l])) inh.push_back(l);
        }
        const std::size_t d = ent.size() + inh.size();
        if (d == 0) continue;
        bool entBounded = !ent.empty();
        for (std::size_t j = 0; j < ent.size(); ++j)
            if (!std::isfinite(B[ent[j]])) entBounded = false;
        if (entBounded) {
            lpm.row_clear();
            lpm.row_add(iq + e, 1.0);
            double rhs = 1.0;
            bool ok = true;
            for (std::size_t j = 0; j < ent.size() && ok; ++j) {
                const std::size_t l = ent[j];
                const double den = B[l] - md[e].enab[l] + 1.0;
                if (den <= 0) {
                    ok = false;
                    break;
                }
                lpm.row_add(ix + l, -1.0 / den);
                rhs -= B[l] / den;
            }
            if (ok) {
                for (std::size_t j = 0; j < inh.size(); ++j)
                    lpm.row_add(ix + inh[j], 1.0 / md[e].inhib[inh[j]]);
                lpm.emit_ge(rhs - tol);
            } else {
                lpm.row_clear();
            }
        }
        // Upper side. Every term of the sum over input levels carries a "min"
        // operator, and Table 1's convention is that either operand may be
        // taken; each choice is a valid row and the whole set is the tightest
        // linear relaxation, so all of them are emitted while the count stays
        // small.
        bool ok = true;
        for (std::size_t j = 0; j < inh.size(); ++j) {
            const std::size_t l = inh[j];
            if (!std::isfinite(B[l]) || B[l] - md[e].inhib[l] + 1.0 <= 0) ok = false;
        }
        if (!ok) continue;
        const std::size_t nc = ent.size();
        std::vector<unsigned long> combos;
        if (nc <= 4) {
            for (unsigned long c = 0; c < (1UL << nc); ++c) combos.push_back(c);
        } else {
            combos.push_back(0);
            combos.push_back((1UL << nc) - 1);
        }
        for (std::size_t ci = 0; ci < combos.size(); ++ci) {
            const unsigned long c = combos[ci];
            lpm.row_clear();
            lpm.row_add(iq + e, static_cast<double>(d));
            double rhs = 0.0;
            for (std::size_t j = 0; j < inh.size(); ++j) {
                const std::size_t l = inh[j];
                const double den = B[l] - md[e].inhib[l] + 1.0;
                rhs += B[l] / den;
                lpm.row_add(ix + l, 1.0 / den);
            }
            for (std::size_t j = 0; j < nc; ++j) {
                const std::size_t l = ent[j];
                if (((c >> j) & 1UL) == 0) {
                    lpm.row_add(ix + l, -1.0 / md[e].enab[l]);
                } else {
                    rhs += 1.0;
                }
            }
            lpm.emit_le(rhs + tol);
        }
    }

    // ---- (12) Little's law at each level: the mean sojourn time of a token is
    // at least the mean minimum firing time of the modes that can remove it
    if (options.markovian)
        for (std::size_t l = 0; l < L; ++l) {
            double out = 0;
            for (std::size_t e = 0; e < E; ++e)
                if (md[e].enab[l] > 0) out += mu[e];
            if (out <= 0) continue;
            lpm.row_clear();
            lpm.row_add(ix + l, out);
            for (std::size_t e = 0; e < E; ++e) lpm.row_add(iq + e, -mu[e] * md[e].fire[l]);
            lpm.emit_ge(-tol);
        }

    if (options.verbose) {
        // the reference's line: equalities and inequalities counted apart
        std::size_t neq = 0;
        for (std::size_t i = 0; i < lpm.num_rows(); ++i)
            if (lpm.sense(i) == lp::LpSense::EQ) ++neq;
        std::printf("\nSPN -> LP: %zu place levels, %zu modes, %zu variables, %zu equalities, "
                    "%zu inequalities\n",
                    L, E, nv, neq, lpm.num_rows() - neq);
    }

    // Measures over the DECLARED levels and modes. A plain mode or a completion
    // of mode e removes e's own enabling tokens once (comp = 1); an internal
    // phase move removes none. The throughput of e sums its completing
    // children, and P(e enabled) sums one child per phase.
    SpnLpBounds out;
    out.tokens_lo.assign(L0, 0.0);
    out.tokens_hi.assign(L0, 0.0);
    out.place_tput_lo.assign(L0, 0.0);
    out.place_tput_hi.assign(L0, 0.0);
    std::vector<double> c(nv, 0.0);
    for (std::size_t l = 0; l < L0; ++l) {
        std::fill(c.begin(), c.end(), 0.0);
        c[ix + l] = 1.0;
        out.tokens_lo[l] = detail::spn_lp_opt(lpm, c, true);
        out.tokens_hi[l] = detail::spn_lp_opt(lpm, c, false);
        std::fill(c.begin(), c.end(), 0.0);
        bool any = false;
        for (std::size_t x = 0; x < E; ++x) {
            const double w = mu[x] * decl[xp.parent[x]].enab[l] * static_cast<double>(xp.comp[x]);
            if (w > 0) {
                c[iq + x] = w;
                any = true;
            }
        }
        out.place_tput_lo[l] = any ? detail::spn_lp_opt(lpm, c, true) : 0.0;
        out.place_tput_hi[l] = any ? detail::spn_lp_opt(lpm, c, false) : 0.0;
    }
    out.mode_tput_lo.assign(E0, 0.0);
    out.mode_tput_hi.assign(E0, 0.0);
    out.mode_util_lo.assign(E0, 0.0);
    out.mode_util_hi.assign(E0, 0.0);
    for (std::size_t e = 0; e < E0; ++e) {
        std::fill(c.begin(), c.end(), 0.0);
        for (std::size_t x = 0; x < E; ++x)
            if (xp.parent[x] == e && xp.comp[x] > 0) c[ith + x] = 1.0;
        out.mode_tput_lo[e] = detail::spn_lp_opt(lpm, c, true);
        out.mode_tput_hi[e] = detail::spn_lp_opt(lpm, c, false);
        std::fill(c.begin(), c.end(), 0.0);
        for (std::size_t j = 0; j < xp.reps[e].size(); ++j) c[iq + xp.reps[e][j]] = 1.0;
        out.mode_util_lo[e] = detail::spn_lp_opt(lpm, c, true);
        out.mode_util_hi[e] = detail::spn_lp_opt(lpm, c, false);
    }

    out.places = places;
    out.levelname.resize(L0);
    for (std::size_t pp = 0; pp < P; ++pp)
        for (std::size_t k = 0; k < R; ++k)
            out.levelname[pp * R + k] = sn.nodes[places[pp] - 1].name + "." + sn.classes[k].name;
    out.modes = decl;
    out.bound.assign(B.begin(), B.begin() + static_cast<std::ptrdiff_t>(L0));
    out.nplacelevels = L0;
    out.nclasses = R;
    out.markovian = options.markovian;
    out.nvars = nv;
    out.nrows = lpm.num_rows();
    return out;
}

}  // namespace spn
}  // namespace line
