/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_MVA_FJ_DRIVER_H
#define LINE_SOLVERS_MVA_FJ_DRIVER_H

/**
 * @file
 * @ingroup line_solvers
 * The fork-join fixed point that drives one inner MVA solve.
 *
 * Port of @@NetworkSolver/fjFixedPoint.m. The transform (fj_mmt.h) turns a model
 * with a Fork into a plain mixed queueing network carrying auxiliary open
 * classes; this driver solves that network repeatedly, each pass re-setting the
 * auxiliary arrival rates from the current forkLambda, recomputing the
 * synchronisation delay at the join from the branch response times the solve
 * reports, moving forkLambda halfway towards the join throughput, and merging
 * the auxiliary classes back into the ones they stand for.
 *
 * The inner solve is a callback so the same driver serves both entry points that
 * need it: SolverLN, which solves a layer with solver_mva_analyzer, and
 * SolverMVA over a general Network, which solves with mva_dispatch. The callback
 * takes the transformed model by reference (the driver mutates its services and
 * chains between passes) and returns an MvaSolution over the auxiliary-expanded
 * class set; everything else here -- the merge-back, the auxiliary-column drop
 * and the non-finite guard -- is codebase-independent and lives here once.
 */

#include "line/util/line_console.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include "line/lang/qn/network_struct.h"
#include "line/solvers/fj_metrics.h"
#include "line/solvers/mva/fj_mmt.h"
#include "line/solvers/mva/solver_mva.h"
#include "line/util/error.h"

namespace line {
namespace mva {

using lang::Distrib;
using lang::GlobalConstants;

/**
 * Port of ModelAdapter.findPathsCS' per-node charge: the queue length of the
 * merge set at this station divided by its throughput, which is the time a job
 * of that set spends at the node. See the reference comment carried in
 * solver_ln.h: a non-station node, and a station the merge set never completes
 * at, contribute nothing.
 */
template <class T>
T fj_node_time(const qn::NetworkStruct<T>& V, std::size_t nd,
               const std::vector<std::size_t>& merge, const Matrix<T>& QN,
               const Matrix<T>& TN) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t st = V.nodes[nd - 1].station;
    if (st == 0) return zero;
    T q = zero, t = zero;
    for (std::size_t k : merge) {
        q += QN(st - 1, k - 1);
        t += TN(st - 1, k - 1);
    }
    // A station the merge set never completes at has no defined sojourn. The
    // reference divides anyway (`qLen/tput` in findPathsCS.m), so the branch
    // time turns NaN (0/0) or Inf, and fj_ordstat_exp drops that branch. This
    // port used to charge 0 instead, which kept such a branch as a finite time
    // and so changed which branches the join quorum counts.
    if (!(t != zero)) {
        if (num_traits<T>::is_exact)
            throw InputError("fj_node_time: the merge set has zero throughput at a station on "
                             "a fork-join branch, so the branch sojourn is undefined and an "
                             "exact field cannot carry the NaN the reference propagates");
        const double qd = num_traits<T>::to_double(q);
        return num_traits<T>::from_double(
            qd == 0.0 ? std::numeric_limits<double>::quiet_NaN()
                      : (qd > 0.0 ? std::numeric_limits<double>::infinity()
                                  : -std::numeric_limits<double>::infinity()));
    }
    return T(q / t);
}

/**
 * `fjR` of `fjFixedPoint.m`: the order-statistic sojourn d0 the fixed point charges
 * each fork-join section, per (fork node, ORIGINAL class), overwritten on every pass
 * so the converged one wins. `set` stands in for the reference's NaN initialiser,
 * which an exact arithmetic has no value for.
 */
template <class T>
struct FjSectionAcc {
    Matrix<T> R;                         ///< (nnodes x nclasses) d0, 0-based storage
    std::vector<std::vector<bool>> set;  ///< whether R(node, class) was ever written
    void init(std::size_t nnodes, std::size_t nclasses) {
        R = Matrix<T>(nnodes, nclasses, num_traits<T>::from_int(0));
        set.assign(nnodes, std::vector<bool>(nclasses, false));
    }
    /** Record d0 for a 1-based (node, class); a class outside the base set is ignored. */
    void put(std::size_t node, std::size_t cls, const T& d0) {
        if (node == 0 || cls == 0 || node > R.rows() || cls > R.cols()) return;
        R(node - 1, cls - 1) = d0;
        set[node - 1][cls - 1] = true;
    }
};

/** One nested fork walked by fj_find_paths: the second output `inner` of findPathsCS. */
template <class T>
struct FjInnerD0 {
    std::size_t node = 0;  ///< 1-based fork node
    std::size_t cls = 0;   ///< 1-based class arriving at it, possibly auxiliary
    T d0;                  ///< the order statistic the outer path is charged for it
};

/**
 * `fjSectionMetrics` of `fjFixedPoint.m`: one row per Fork/Join pair of the BASE
 * model. FJTput is the class throughput the solve reports at the Join's station,
 * FJRespT the d0 recorded for the pair's fork, and FJQLen = FJTput * FJRespT
 * (Little). A class with no throughput there, or no d0, reports zero in all three.
 */
template <class T>
solvers::FjMetrics<T> fj_section_metrics(const qn::NetworkStruct<T>& L, const Matrix<T>& TN,
                                         const FjSectionAcc<T>& acc) {
    const T zero = num_traits<T>::from_int(0);
    solvers::FjMetrics<T> out = solvers::fj_metrics_zero<T>(L, L.nclasses);
    for (std::size_t p = 0; p < out.npairs(); ++p) {
        const std::size_t f = out.forks[p];
        const std::size_t jst = L.nodes[out.joins[p] - 1].station;
        for (std::size_t r = 0; r < L.nclasses; ++r) {
            T x = zero;
            if (jst != 0 && jst <= TN.rows() && r < TN.cols()) x = TN(jst - 1, r);
            const bool has_d0 = f <= acc.set.size() && r < acc.set[f - 1].size() &&
                                acc.set[f - 1][r] &&
                                std::isfinite(num_traits<T>::to_double(acc.R(f - 1, r)));
            if (x > zero && has_d0) {
                out.Tput(p, r) = x;
                out.RespT(p, r) = acc.R(f - 1, r);
                out.QLen(p, r) = T(x * acc.R(f - 1, r));
            }
        }
    }
    return out;
}

/**
 * Mean number of visits per entry to each (node, class) state of the fork-join
 * section reached from (startNode, startClass) without entering endNode, which is
 * absorbing in every class. Port of the section-visit helper of findPathsCS: entry
 * x is N(x,x) of the section's fundamental matrix N = (I - Q)^-1, i.e. 1/(1-p) at
 * a station with a self-loop of probability p. A state that no loop of the section
 * re-enters, and every state outside the section, carries exactly 1, so a
 * loop-free section is charged what it was before to the last bit. States are
 * 1-based (node, class) pairs stored at (cls-1)*M + (node-1), M = V.nodes.size().
 */
template <class T>
std::vector<T> fj_section_visits(const qn::NetworkStruct<T>& V, std::size_t startNode,
                                 std::size_t startClass, std::size_t endNode) {
    const std::size_t M = V.nodes.size();
    const std::size_t K = V.classes.size();
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    std::vector<T> v(M * K, one);
    std::vector<bool> inside(M * K, false);
    std::vector<std::size_t> todo;
    const std::size_t x0 = (startClass - 1) * M + (startNode - 1);
    inside[x0] = true;
    todo.push_back(x0);
    while (!todo.empty()) {
        const std::size_t x = todo.back();
        todo.pop_back();
        const std::size_t xc = x / M + 1;
        const std::size_t xn = x % M + 1;
        for (std::size_t s = 1; s <= K; ++s)
            for (std::size_t nd = 1; nd <= M; ++nd) {
                const std::size_t y = (s - 1) * M + (nd - 1);
                if (nd == endNode || inside[y]) continue;
                if (!(detail::fj_route_cs(V, xc, s, xn, nd) > zero)) continue;
                inside[y] = true;
                todo.push_back(y);
            }
    }
    std::vector<std::size_t> idx;
    for (std::size_t x = 0; x < M * K; ++x)
        if (inside[x]) idx.push_back(x);
    const std::size_t m = idx.size();
    Matrix<T> Q(m, m, zero);
    for (std::size_t a = 0; a < m; ++a)
        for (std::size_t b = 0; b < m; ++b)
            Q(a, b) = detail::fj_route_cs(V, idx[a] / M + 1, idx[b] / M + 1, idx[a] % M + 1,
                                          idx[b] % M + 1);
    // states on a cycle of the section: x reaches itself through Q
    std::vector<bool> cyclic(m, false);
    bool any_cyclic = false;
    for (std::size_t a = 0; a < m; ++a) {
        std::vector<bool> seen(m, false);
        std::vector<std::size_t> stack;
        for (std::size_t b = 0; b < m; ++b)
            if (Q(a, b) > zero) stack.push_back(b);
        while (!stack.empty()) {
            const std::size_t b = stack.back();
            stack.pop_back();
            if (seen[b]) continue;
            seen[b] = true;
            for (std::size_t c = 0; c < m; ++c)
                if (!seen[c] && Q(b, c) > zero) stack.push_back(c);
        }
        cyclic[a] = seen[a];
        if (seen[a]) any_cyclic = true;
    }
    if (!any_cyclic) return v;
    // Gauss-Jordan on [I - Q | I]; only the diagonal of the inverse is kept
    Matrix<T> A(m, 2 * m, zero);
    for (std::size_t a = 0; a < m; ++a) {
        for (std::size_t b = 0; b < m; ++b) A(a, b) = a == b ? T(one - Q(a, b)) : T(zero - Q(a, b));
        A(a, m + a) = one;
    }
    for (std::size_t c = 0; c < m; ++c) {
        std::size_t p = c;
        double best = std::fabs(num_traits<T>::to_double(A(c, c)));
        for (std::size_t r = c + 1; r < m; ++r) {
            const double mag = std::fabs(num_traits<T>::to_double(A(r, c)));
            if (mag > best) {
                best = mag;
                p = r;
            }
        }
        if (p != c)
            for (std::size_t j = 0; j < 2 * m; ++j) std::swap(A(c, j), A(p, j));
        const T piv = A(c, c);
        for (std::size_t j = 0; j < 2 * m; ++j) A(c, j) = T(A(c, j) / piv);
        for (std::size_t r = 0; r < m; ++r) {
            if (r == c) continue;
            const T f = A(r, c);
            if (f == zero) continue;
            for (std::size_t j = 0; j < 2 * m; ++j) A(r, j) = T(A(r, j) - f * A(c, j));
        }
    }
    for (std::size_t a = 0; a < m; ++a)
        if (cyclic[a]) v[idx[a]] = A(a, m + a);
    return v;
}

/**
 * Port of ModelAdapter.findPathsCS: the response time along every path from a
 * fork to ITS join, in the given class. `merge`'s first entry is the class being
 * traversed and its remaining entries the auxiliary classes of the forks whose
 * branches are being walked; the end node's own time is subtracted back off,
 * since the synchronisation delay is what is being computed and must not be
 * counted into the branch it delays.
 *
 * NESTED FORKS ARE COLLAPSED IN PLACE. Meeting a fork part-way along a branch,
 * the walk recurses to THAT fork's join, forms its `E[max]` there and then
 * continues from its join with `t0 + E[max]` -- so an inner fork contributes the
 * time its own branches take in parallel, not the time they would take in series.
 * It also WRITES the inner join's synchronisation delay for the merge set as a
 * side effect, which is why `V` is taken by non-const reference here: the
 * reference does the same, and it is the only place an inner join's delay is set
 * (the driver's own loop sets it only for outer forks).
 *
 * The `visited` set of (node, class) pairs is the reference's own cycle guard: a
 * path returning to a pair it already holds is a routing loop, such as the .Aux
 * self-loop of a call whose mean exceeds one, not a new branch. It replaces the
 * depth cap this port used while it handled a single fork, which could not tell a
 * legitimate deep nest from a cycle.
 *
 * Since the walk never follows a loop, each step is the time of ONE visit times
 * the mean number of visits per entry to that state inside the section
 * (`visits`, from fj_section_visits): a station a loop of the section re-enters
 * is charged all its visits. A null `visits` computes it here, at the top of the
 * walk, and it is handed down.
 */
template <class T>
void fj_find_paths(FjMmt<T>& tr, std::size_t curNode, std::size_t endNode, std::size_t curClass,
                   const std::vector<std::size_t>& merge, const Matrix<T>& QN, const Matrix<T>& TN,
                   const T& t0, std::vector<T>& out,
                   std::vector<std::pair<std::size_t, std::size_t>> visited,
                   std::vector<FjInnerD0<T>>* inner_d0 = nullptr,
                   const std::vector<T>* visits = nullptr) {
    qn::NetworkStruct<T>& V = tr.V;
    const T zero = num_traits<T>::from_int(0);
    if (curNode == endNode) {
        out.push_back(T(t0 - fj_node_time(V, curNode, merge, QN, TN)));
        return;
    }
    std::vector<T> own_visits;
    if (visits == nullptr) {
        own_visits = fj_section_visits(V, curNode, curClass, endNode);
        visits = &own_visits;
    }
    const std::pair<std::size_t, std::size_t> here(curNode, curClass);
    if (std::find(visited.begin(), visited.end(), here) != visited.end()) return;
    visited.push_back(here);

    for (std::size_t s = 1; s <= V.classes.size(); ++s)
        for (std::size_t nd = 1; nd <= V.nodes.size(); ++nd) {
            // CS-aware: a synthesized ClassSwitch on a branch carries its switch
            // in `csmatrix`, not in `P`, so a walk over `P` alone would end the
            // path there and lose the rest of the branch's response time.
            if (!(detail::fj_route_cs(V, curClass, s, curNode, nd) > zero)) continue;
            std::vector<std::size_t> m2 = merge;
            m2[0] = s;

            // Is `nd` another fork of this transform? Its node type is Router by
            // now, so the fork records are the only way to tell.
            std::size_t inner = tr.forks.size();
            for (std::size_t b = 0; b < tr.forks.size(); ++b)
                if (tr.forks[b].node == nd && tr.forks[b].joinNode != 0) inner = b;

            if (inner < tr.forks.size()) {
                const std::size_t ijoin = tr.forks[inner].joinNode;
                const std::size_t istat = tr.forks[inner].joinStation;
                // the inner fork's own auxiliary class for the class arriving at it
                std::size_t iaux = 0;
                for (std::size_t x : tr.auxclasses)
                    if (tr.fjforkmap[x] == inner && tr.fjclassmap[x] == s) iaux = x;
                std::vector<std::size_t> m3 = m2;
                if (iaux != 0) m3.push_back(iaux);

                std::vector<T> paths;
                fj_find_paths(tr, nd, ijoin, s, m3, QN, TN, zero, paths, visited, inner_d0, visits);
                T d0 = zero;
                if (!paths.empty()) {
                    T mean = zero;
                    for (const T& x : paths) mean += x;
                    mean = T(mean / num_traits<T>::from_int(static_cast<long>(paths.size())));
                    // The join fires on the k-th branch completion, k = the branch
                    // count on a standard join and the declared quorum on a PARTIAL one.
                    d0 = fj_expected_ordstat(paths, fj_join_quorum(V, ijoin, paths.size()));
                    // The inner join's delay, for every class of the merge set.
                    // Note the reference charges E[max] - mean here WITHOUT the
                    // fanOut factor it applies at an outer fork. Under a quorum the
                    // k-th completion can precede a branch's own, and then the join
                    // adds no delay: the parent left on a sibling.
                    const Distrib<T> d =
                        fj_exp_fit_mean(d0 > mean ? T(d0 - mean) : num_traits<T>::from_int(0));
                    if (istat != 0)
                        for (std::size_t cls : m3) V.set_service(istat, cls, d);
                }
                // findPathsCS' second output: the nested pair's d0, after those of the
                // pairs nested inside it and before those met past its join
                if (inner_d0 != nullptr) {
                    FjInnerD0<T> rec;
                    rec.node = nd;
                    rec.cls = s;
                    rec.d0 = d0;
                    inner_d0->push_back(rec);
                }
                fj_find_paths(tr, ijoin, endNode, s, m2, QN, TN, T(t0 + d0), out, visited,
                              inner_d0, visits);
            } else {
                // the time of ONE visit, times the mean visits per entry to (nd, s)
                T step = fj_node_time(V, nd, m2, QN, TN);
                if (nd != endNode) step = T(step * (*visits)[(s - 1) * V.nodes.size() + (nd - 1)]);
                fj_find_paths(tr, nd, endNode, s, m2, QN, TN, T(t0 + step), out, visited,
                              inner_d0, visits);
            }
        }
}

/** The leading `n` columns of a class-indexed metric. */
template <class T>
Matrix<T> fj_leading_cols(const Matrix<T>& A, std::size_t n) {
    Matrix<T> out(A.rows(), n, num_traits<T>::from_int(0));
    for (std::size_t i = 0; i < A.rows(); ++i)
        for (std::size_t j = 0; j < n && j < A.cols(); ++j) out(i, j) = A(i, j);
    return out;
}

/** The mixed absolute/relative stopping test of the fork-join loop. */
template <class T>
bool fj_converged(const Matrix<T>& A, const Matrix<T>& B, double iter_tol) {
    if (A.rows() != B.rows() || A.cols() != B.cols()) return false;
    for (std::size_t i = 0; i < A.rows(); ++i)
        for (std::size_t j = 0; j < A.cols(); ++j) {
            const double d = std::fabs(num_traits<T>::to_double(A(i, j)) -
                                       num_traits<T>::to_double(B(i, j)));
            if (d > GlobalConstants::Zero +
                        iter_tol * std::fabs(num_traits<T>::to_double(B(i, j))))
                return false;
        }
    return true;
}

/**
 * Port of `fjFixedPoint.m:130-136`: the firing throughput of fork `fa`, per
 * class of the BASE model.
 *
 * A fork is not a station and has no throughput of its own, so the reference
 * derives one from the visit ratios: the fork's node visits, divided by the
 * class's total visits to its reference station, times the throughput observed
 * there. The divisor is the CHAIN's visit total at the reference station and
 * the multiplier the CHAIN's throughput there, because visits are normalised
 * per chain and a class-only ratio would not be scale-free under class
 * switching.
 *
 * TWO INDEX SPACES MEET HERE, exactly as in the reference. `visits` is indexed
 * by STATEFUL node and `refstat` is a STATION, so the reference station must be
 * mapped through `stateful_of_station` before it indexes `visits`; `nodevisits`
 * is indexed by NODE, which is what `parent` names. The throughput `TN` comes
 * from the solve of the TRANSFORMED model and is indexed by its station rows,
 * which the transform leaves aligned with the base model's -- the same
 * assumption `fjFixedPoint.m` makes when it writes `TN(nodeToStation(joinIdx))`.
 *
 * `parent` is this fork's own index when it is not nested: an inner fork fires
 * as often as the outer one it sits behind, so the visits that measure it are
 * the OUTER fork's, which is what `sortForks` returns in `parent_forks`.
 */
template <class T>
std::vector<T> fj_fork_tput(const qn::NetworkStruct<T>& L, const FjMmt<T>& tr, const Matrix<T>& TN,
                            std::size_t fa) {
    const T zero = num_traits<T>::from_int(0);
    std::vector<T> tnfork(L.nclasses, zero);
    const std::size_t pnode = tr.forks[tr.forks[fa].parent].node;
    for (std::size_t c = 0; c < L.nchains; ++c) {
        const std::vector<std::size_t>& ic = L.inchain[c];
        for (std::size_t r : ic) {
            const std::size_t rs = L.classes[r - 1].refstat;
            const std::size_t isf = L.stateful_of_station(rs);
            T den = zero, tsum = zero;
            for (std::size_t k : ic) {
                den += L.visits[c](isf - 1, k - 1);
                tsum += TN(rs - 1, k - 1);
            }
            if (!(den > zero)) continue;
            tnfork[r - 1] = T(T(L.nodevisits[c](pnode - 1, r - 1) / den) * tsum);
        }
    }
    return tnfork;
}

/** A metric read out of a solve, with a non-finite entry read as zero. */
template <class T>
T fj_finite_or_zero(const T& x) {
    if (!std::isfinite(num_traits<T>::to_double(x))) return num_traits<T>::from_int(0);
    return x;
}

/**
 * Port of the `heidelberger-trivedi` arm of `fjFixedPoint.m:212-255`: the
 * synchronisation delays of one pass, written onto the transformed model.
 *
 * The branch response time of an auxiliary class is its TOTAL response time over
 * the model, less what it spends at the join (the residual synchronisation delay
 * this function is about to overwrite) and at the auxiliary delay (the original
 * class's time outside the span). That leaves exactly the time the branch takes.
 * From those,
 *
 *   d0 = E[X_(k)]  fires the join. k is the branch count on a standard join and
 *                  the declared quorum on a PARTIAL one.
 *   di = d0 - ri   is what branch i still waits at the join once it has finished.
 *   r0             is the original class's cycle response time less its own time
 *                  at the join, i.e. everything outside the span, which is what
 *                  the auxiliary delay must hold so that the auxiliary token
 *                  cycles at the original's rate.
 *
 * The join charges `d0 * fanOut` to the ORIGINAL class, which is the whole span:
 * `fj_ht` routed it straight past the branches. `fanOut` is 1 on every model that
 * reaches here -- `fj_ht` refuses tasksPerLink > 1 by name -- and is kept as a
 * named factor because the reference multiplies by it.
 *
 * UNDER A QUORUM `d0` can precede a branch's own completion, and then that branch
 * waits no further; `di` floors at zero, which is a boundary of the transform and
 * not a choice. The reference raises a line_warning there; this port has no
 * warning channel out of the fixed point (see mva_dispatch.h).
 */
template <class T>
void fj_ht_sync_delays(const qn::NetworkStruct<T>& L, FjMmt<T>& tr, const MvaSolution<T>& out,
                       FjSectionAcc<T>* fjacc = nullptr) {
    const T zero = num_traits<T>::from_int(0);
    qn::NetworkStruct<T>& V = tr.V;
    for (std::size_t fa = 0; fa < tr.forks.size(); ++fa) {
        const std::size_t fnode = tr.forks[fa].node;
        const std::size_t jnode = tr.forks[fa].joinNode;
        if (jnode == 0) continue;
        const std::size_t jstat = tr.forks[fa].joinStation;
        const std::size_t adstat = tr.auxDelayStation[jnode];
        for (std::size_t c = 0; c < L.nchains; ++c) {
            const std::vector<std::size_t>& ic = L.inchain[c];
            for (std::size_t xi = 0; xi < ic.size(); ++xi) {
                const std::size_t r = ic[xi];
                if (num_traits<T>::to_double(L.nodevisits[c](fnode - 1, r - 1)) == 0.0) continue;
                // EVERY auxiliary class of r, which is what `find(fjclassmap
                // == r)` selects, split into the branches THIS join waits on
                // and the ones another fork owns.
                //
                // The reference separates them by arithmetic rather than by a
                // test: its `RN` is `QN./TN`, so a class with no throughput at
                // this join and at this auxiliary delay reads NaN there, and
                // the two RAW subtractions carry that NaN into `ri`.
                // `fj_ordstat_exp` then DROPS the NaN entries before it counts,
                // and `di = d0 - ri` leaves them NaN, so `Exp.fitMean(di)` gives
                // the foreign class the GLACIAL service at this join described
                // at the write below. `r0`, by contrast, is written at the
                // auxiliary delay for ALL of them, which is what lets the other
                // fork's classes reach it at all -- and that changes the
                // transformed model's visit ratios from the second pass on.
                // Both halves are reproduced here.
                std::vector<std::size_t> br, foreign;
                std::vector<T> ri;
                for (std::size_t s : tr.auxclasses) {
                    if (tr.fjclassmap[s] != r) continue;
                    if (num_traits<T>::to_double(out.Tp(adstat - 1, s - 1)) == 0.0 ||
                        num_traits<T>::to_double(out.Tp(jstat - 1, s - 1)) == 0.0) {
                        foreign.push_back(s);
                        continue;
                    }
                    T acc = zero;
                    for (std::size_t i = 0; i < out.R.rows(); ++i)
                        acc += fj_finite_or_zero(out.R(i, s - 1));
                    // the two subtracted terms are read RAW, as in the reference:
                    // its NaN sweep applies to the summed matrix only
                    acc = T(acc - out.R(adstat - 1, s - 1));
                    br.push_back(s);
                    ri.push_back(T(acc - out.R(jstat - 1, s - 1)));
                }
                if (br.empty()) continue;
                const T d0 = fj_expected_ordstat(ri, fj_join_quorum(L, jnode, br.size()));
                if (fjacc != nullptr) fjacc->put(fnode, r, d0);  // fjR(f,r) = d0

                T r0 = zero;
                for (std::size_t i = 0; i < out.R.rows(); ++i) {
                    T row = zero;
                    for (std::size_t yi = 0; yi < ic.size(); ++yi) row += out.R(i, ic[yi] - 1);
                    r0 += fj_finite_or_zero(row);
                }
                r0 = T(r0 - out.R(jstat - 1, r - 1));

                V.set_service(jstat, r,
                              fj_exp_fit_mean(T(d0 * num_traits<T>::from_double(
                                                        tr.forks[fa].fanOut))));
                const Distrib<T> outside = fj_exp_fit_mean(r0);
                for (std::size_t b = 0; b < br.size(); ++b) {
                    T di = T(d0 - ri[b]);
                    if (di < zero) di = zero;
                    V.set_service(jstat, br[b], fj_exp_fit_mean(di));
                    V.set_service(adstat, br[b], outside);
                }
                // The reference writes `Exp.fitMean(di(idx))` for EVERY aux class
                // of r, and for the OTHER fork's classes di is NaN. fitMean is
                // `Exp(min(Immediate, max(Zero, 1/MEAN)))` and MATLAB's max IGNORES
                // NaN, so that is `Exp(GlobalConstants.Zero)`: a SERVED station of
                // mean 1e14, NOT a disabled one.
                //
                // The difference is structural rather than numeric. Disabling drops
                // the (station,class) pair from the `served` mask, which zeroes the
                // join's row AND column, kills the fork's row, and strands Delay1 as
                // an isolated weak component that ctmc_solve's equal-weight-per-
                // component rule hands half the mass -- a visit of 4 at a station the
                // class never reaches. Served-but-glacial keeps the chain connected,
                // so those states stay transient and their visits stay 0.
                const Distrib<T> glacial = Distrib<T>::exp_rate(
                    num_traits<T>::from_double(GlobalConstants::Zero));
                for (std::size_t s : foreign) {
                    V.set_service(jstat, s, glacial);
                    V.set_service(adstat, s, outside);
                }
            }
        }
    }
}

/**
 * Port of the `heidelberger-trivedi` arm of `fjFixedPoint.m:263-291`: fold the
 * auxiliary columns back into the classes they stand for.
 *
 * EVERY JOIN LOSES ITS ORIGINAL-CLASS METRICS FIRST. The original class was
 * routed straight past the branches and charged the whole span at the join, so
 * what the solve reports for it there is the transform's own bookkeeping and not
 * a queue the model has; the branches' figures, which the auxiliary classes
 * carry, are what belongs there. Throughput is the exception: the join's
 * original-class rate is how often the fork-join completes, so it is saved and
 * put back after the merge, where the reference puts it back too.
 *
 * The auxiliary DELAY rows are left in place rather than deleted. The reference
 * deletes them; they are appended after every base station, so the leading block
 * the caller reads is the same either way, and deleting them would only move the
 * join rows the restore step above indexes by their pre-deletion position.
 */
template <class T>
void fj_ht_merge(const qn::NetworkStruct<T>& L, const FjMmt<T>& tr, MvaSolution<T>& out) {
    const T zero = num_traits<T>::from_int(0);
    std::vector<bool> orig(tr.V.classes.size() + 1, false);
    for (std::size_t s : tr.auxclasses) orig[tr.fjclassmap[s]] = true;

    std::vector<std::vector<T>> tnJoin(tr.joinStations.size(),
                                       std::vector<T>(L.nclasses + 1, zero));
    for (std::size_t a = 0; a < tr.joinStations.size(); ++a) {
        const std::size_t js = tr.joinStations[a];
        for (std::size_t r = 1; r <= L.nclasses; ++r) {
            if (!orig[r]) continue;
            tnJoin[a][r] = out.Tp(js - 1, r - 1);
            out.Q(js - 1, r - 1) = zero;
            out.R(js - 1, r - 1) = zero;
            out.Tp(js - 1, r - 1) = zero;
            out.U(js - 1, r - 1) = zero;
        }
    }
    const std::size_t nrows = out.Tp.rows();
    for (std::size_t s : tr.auxclasses) {
        const std::size_t r = tr.fjclassmap[s];
        for (std::size_t i = 0; i < nrows; ++i) {
            out.Q(i, r - 1) = T(out.Q(i, r - 1) + out.Q(i, s - 1));
            out.U(i, r - 1) = T(out.U(i, r - 1) + out.U(i, s - 1));
            out.Tp(i, r - 1) = T(out.Tp(i, r - 1) + out.Tp(i, s - 1));
            out.R(i, r - 1) =
                out.Tp(i, r - 1) != zero ? T(out.Q(i, r - 1) / out.Tp(i, r - 1)) : zero;
        }
    }
    for (std::size_t a = 0; a < tr.joinStations.size(); ++a) {
        const std::size_t js = tr.joinStations[a];
        for (std::size_t r = 1; r <= L.nclasses; ++r)
            if (orig[r]) out.Tp(js - 1, r - 1) = tnJoin[a][r];
    }
    out.Q = fj_leading_cols(out.Q, L.nclasses);
    out.U = fj_leading_cols(out.U, L.nclasses);
    out.R = fj_leading_cols(out.R, L.nclasses);
    out.Tp = fj_leading_cols(out.Tp, L.nclasses);
}

/**
 * Drive the fork-join fixed point of a transformed model to convergence.
 *
 * @param L    the base model, whose services are copied back into the transform
 *             at the start of every solve (ModelAdapter.refreshServicesFromBase)
 * @param tr   the transform, mutated in place: its join and Source services carry
 *             the current pass's synchronisation delays and auxiliary arrivals
 * @param lam  the auxiliary arrival rates, `self.fjForkLambda`; warm-started by
 *             the caller across outer iterations and updated here in place
 * @param opt  MVA options (iter_max, iter_tol)
 * @param inner the inner solve over the auxiliary-expanded model
 * @param warning when non-null, receives the reference's line_warning text if the
 *             loop exhausts iter_max, and is left untouched otherwise
 * @return the merged MvaSolution over the base class set (auxiliary columns
 *         dropped, join and Source throughputs kept at their original-class value);
 *         `converged` is false when the loop exhausted iter_max
 */
template <class T, class InnerSolve>
MvaSolution<T> fj_fixed_point(const qn::NetworkStruct<T>& L, FjMmt<T>& tr,
                              std::vector<T>& lam, const MvaOptions& opt,
                              InnerSolve inner, std::string* warning = nullptr) {
    const T zero = num_traits<T>::from_int(0);
    const T two = num_traits<T>::from_int(2);
    qn::NetworkStruct<T>& V = tr.V;

    // ---- ModelAdapter.refreshServicesFromBase --------------------------------
    // MMT ONLY. `fjFixedPoint.m` reuses the MMT transform across outer
    // iterations and has to undo the previous one's converged services; the H-T
    // arm rebuilds its transform on every call (`ModelAdapter.ht` is invoked
    // unconditionally at forkIter == 1) and has no auxiliary open stream, so
    // there is nothing here for it to reset.
    if (!tr.heidelberger_trivedi) {
    // Base-derived slots are re-read from the base model. The
    // transformation-owned ones -- the join's synchronisation delays and the
    // auxiliary arrivals -- are RESET to what a cold transform would hold, not
    // left alone: they still carry the previous outer iteration's converged
    // values, and keeping them would silently warm-start the fork loop from a
    // different point than the reference does.
    for (std::size_t i = 1; i <= L.stations.size(); ++i)
        for (std::size_t k = 1; k <= L.classes.size(); ++k)
            V.set_service(i, k, L.service[i - 1][k - 1]);
    for (std::size_t s : tr.auxclasses) {
        const std::size_t r = tr.fjclassmap[s];
        for (std::size_t i = 1; i <= L.stations.size(); ++i) {
            if (tr.is_join_station(i)) continue;
            V.set_service(i, s, L.service[i - 1][r - 1]);
        }
    }
    for (std::size_t js : tr.joinStations)
        for (std::size_t k = 1; k <= V.classes.size(); ++k)
            V.set_service(js, k, Distrib<T>::immediate());
    for (std::size_t s : tr.auxclasses)
        V.set_service(tr.sourceStation, s,
                      tr.auxdisabled[s]
                          ? Distrib<T>::disabled_dist()
                          : Distrib<T>::exp_rate(
                                num_traits<T>::from_double(GlobalConstants::FineTol)));
    }

    // QN starts at the Immediate sentinel and QN_1 at zero, so the first two
    // passes can never be mistaken for a converged pair.
    Matrix<T> QN(1, L.nclasses, num_traits<T>::from_double(GlobalConstants::Immediate));
    Matrix<T> QN_1(1, L.nclasses, zero);
    MvaSolution<T> out;
    // fjR of fjFixedPoint.m, the section sojourn per (fork node, original class)
    FjSectionAcc<T> fjR;
    fjR.init(L.nodes.size(), L.nclasses);
    bool forkLoop = true;
    int forkIter = 0;
    while (forkLoop && forkIter < opt.iter_max) {
        ++forkIter;
        // `fjFixedPoint.m:77`: the auxiliary arrival update is guarded on the
        // method NOT being H-T, whose auxiliary classes are closed and carry no
        // arrival rate to re-set.
        if (forkIter > 1 && !tr.heidelberger_trivedi) {
            // the auxiliary stream carries the fanout-1 branches the circulating
            // job did not take
            for (std::size_t s : tr.auxclasses) {
                if (tr.auxdisabled[s] || !(tr.fanout[s] > 0.0)) continue;
                V.set_service(
                    tr.sourceStation, s,
                    Distrib<T>::exp_rate(
                        T(num_traits<T>::from_double(tr.fanout[s] - 1.0) * lam[s])));
            }
        }
        V.refresh_chains();

        if (line::util::LineConsole::owns_log()) {
            if (QN_1.rows() == QN.rows() && QN_1.cols() == QN.cols()) {
                double moved = 0.0;
                for (std::size_t i = 0; i < QN.rows(); ++i)
                    for (std::size_t j = 0; j < QN.cols(); ++j)
                        moved = std::max(moved, std::fabs(num_traits<T>::to_double(QN_1(i, j)) -
                                                          num_traits<T>::to_double(QN(i, j))));
                line::util::LineConsole::step(
                    "fork-join iteration %d: queue lengths moved by at most %.3e", forkIter, moved);
            } else {
                line::util::LineConsole::step(
                    "fork-join iteration %d: transformed model rebuilt", forkIter);
            }
        }

        if (fj_converged(QN_1, QN, opt.iter_tol) && forkIter > 2)
            forkLoop = false;
        else
            QN_1 = QN;

        out = inner(V);

        if (tr.heidelberger_trivedi) {
            fj_ht_sync_delays(L, tr, out, &fjR);
            fj_ht_merge(L, tr, out);
            QN = out.Q;
            continue;
        }

        // ---- synchronisation delays and the forkLambda update ----------------
        // One pass per fork, as in the reference: each fork drives only ITS OWN
        // auxiliary classes, off its own join.
        for (std::size_t fa = 0; fa < tr.forks.size(); ++fa) {
            const std::size_t fnode = tr.forks[fa].node;
            const std::size_t jstat = tr.forks[fa].joinStation;

            // A FORK WITH NO JOIN. `fjFixedPoint.m:142-152` drives forkLambda
            // from the fork's OWN firing rate rather than a join's throughput,
            // and charges no synchronisation delay, there being no station to
            // charge it to. `fj_sort_forks` has already left such a fork outer
            // with itself as parent, which is what `sortForks` returns for it.
            if (jstat == 0) {
                const std::vector<T> tnfork = fj_fork_tput(L, tr, out.Tp, fa);
                for (std::size_t s : tr.auxclasses) {
                    if (tr.fjforkmap[s] != fa) continue;
                    lam[s] = T((lam[s] + tnfork[tr.fjclassmap[s] - 1]) / two);
                }
                continue;
            }

            for (std::size_t s : tr.auxclasses) {
                if (tr.fjforkmap[s] != fa) continue;
                const std::size_t r = tr.fjclassmap[s];
                T acc = zero;
                for (std::size_t s2 : tr.auxclasses)
                    if (tr.fjclassmap[s2] == r) acc += out.Tp(jstat - 1, s2 - 1);
                out.Tp(jstat - 1, r - 1) =
                    T(out.Tp(jstat - 1, r - 1) + acc - out.Tp(jstat - 1, s - 1));
                lam[s] = T((lam[s] + out.Tp(jstat - 1, r - 1)) / two);

                // An INNER fork's delay is charged by fj_find_paths while the
                // enclosing branch is walked, so computing it again here would
                // count it twice; only an outer fork's own delay is set here.
                if (!tr.forks[fa].outer[r]) continue;

                std::vector<T> ri;
                std::vector<std::size_t> merge{r, s};
                std::vector<FjInnerD0<T>> innerFJ;
                fj_find_paths(tr, fnode, tr.forks[fa].joinNode, r, merge, out.Q, out.Tp, zero, ri,
                              {}, &innerFJ);
                // nested pairs are charged d0 on the outer path; an auxiliary class
                // maps back to the original class it stands for
                for (const FjInnerD0<T>& q : innerFJ) {
                    std::size_t cq = q.cls;
                    if (cq > L.nclasses) cq = cq < tr.fjclassmap.size() ? tr.fjclassmap[cq] : 0;
                    if (cq >= 1 && cq <= L.nclasses) fjR.put(q.node, cq, q.d0);
                }
                T sync = zero;
                if (!ri.empty()) {
                    // tasksPerLink = w sends w IDENTICAL tasks down each link, so the
                    // join synchronises on w*B siblings and not on B: the sibling set
                    // is each branch's completion time REPLICATED w times, and the
                    // order statistic is taken over that multiset. Scaling E[X_(k)] by
                    // w instead (what this did before) is w*H_B/mu where the answer is
                    // H_(w*B)/mu, which OVER-states the delay by more the larger w is.
                    // w = 1 replicates to itself, so nothing moves on an ordinary fork.
                    double wd = tr.forks[fa].fanOut;
                    std::size_t w = (wd >= 1.0) ? static_cast<std::size_t>(wd + 0.5) : 1;
                    if (w > 1) {
                        const std::vector<T> base = ri;
                        for (std::size_t k = 1; k < w; ++k)
                            ri.insert(ri.end(), base.begin(), base.end());
                    }
                    T mean = zero;
                    for (const T& x : ri) mean += x;
                    mean = T(mean / num_traits<T>::from_int(static_cast<long>(ri.size())));
                    // The join fires on the k-th sibling completion, k = the sibling
                    // count on a standard join and the declared quorum on a PARTIAL
                    // one. The quorum is declared against the SIBLING count w*B, which
                    // is the replicated length.
                    const T d0 = fj_expected_ordstat(
                        ri, fj_join_quorum(L, tr.forks[fa].joinNode, ri.size()));
                    fjR.put(fnode, r, d0);  // stored before the syncDelay floor below
                    const T raw = T(d0 - mean);
                    // The quorum can be met BEFORE the branch this transform's own
                    // token walks, and then the parent ought to leave ahead of it.
                    // The MMT cannot express that: its token is a job of the closed
                    // chain and must finish its branch, and that closed token is what
                    // keeps the branch stable, so it cannot be made open either. The
                    // delay floors at zero, which OVER-states the cycle time.
                    // The reference raises a line_warning here; this port has no
                    // warning channel out of the fixed point (see mva_dispatch.h).
                    sync = raw > zero ? raw : zero;
                }
                const Distrib<T> d = fj_exp_fit_mean(sync);
                V.set_service(jstat, s, d);
                V.set_service(jstat, r, d);
            }
        }

        // ---- merge the auxiliary classes back --------------------------------
        // EVERY join and the Source keep their ORIGINAL-class throughputs: the
        // auxiliary tokens are extra fork branches, not extra completions of the
        // class, so adding them there would double the rate at which the fork is
        // seen to fire.
        const std::size_t nrows = out.Tp.rows();
        std::vector<std::vector<T>> tnJoin(tr.joinStations.size(),
                                           std::vector<T>(L.nclasses, zero));
        std::vector<T> tnSource(L.nclasses, zero);
        for (std::size_t a = 0; a < tr.joinStations.size(); ++a)
            for (std::size_t k = 0; k < L.nclasses; ++k)
                tnJoin[a][k] = out.Tp(tr.joinStations[a] - 1, k);
        for (std::size_t k = 0; k < L.nclasses; ++k)
            tnSource[k] = out.Tp(tr.sourceStation - 1, k);
        for (std::size_t s : tr.auxclasses) {
            const std::size_t r = tr.fjclassmap[s];
            for (std::size_t i = 0; i < nrows; ++i) {
                out.Q(i, r - 1) = T(out.Q(i, r - 1) + out.Q(i, s - 1));
                out.U(i, r - 1) = T(out.U(i, r - 1) + out.U(i, s - 1));
                out.Tp(i, r - 1) = T(out.Tp(i, r - 1) + out.Tp(i, s - 1));
                out.R(i, r - 1) = out.Tp(i, r - 1) != zero
                                      ? T(out.Q(i, r - 1) / out.Tp(i, r - 1))
                                      : zero;
            }
        }
        for (std::size_t a = 0; a < tr.joinStations.size(); ++a)
            for (std::size_t k = 0; k < L.nclasses; ++k)
                out.Tp(tr.joinStations[a] - 1, k) = tnJoin[a][k];
        for (std::size_t k = 0; k < L.nclasses; ++k)
            out.Tp(tr.sourceStation - 1, k) = tnSource[k];

        // drop the auxiliary columns; they are all appended after the original
        // ones, so the original block is the leading submatrix
        out.Q = fj_leading_cols(out.Q, L.nclasses);
        out.U = fj_leading_cols(out.U, L.nclasses);
        out.R = fj_leading_cols(out.R, L.nclasses);
        out.Tp = fj_leading_cols(out.Tp, L.nclasses);
        QN = out.Q;
    }
    // fjFixedPoint.m warns and returns the interim solution; a caller that
    // passed no sink still sees it through `converged` (BUG-100).
    if (forkLoop && forkIter >= opt.iter_max) {
        out.converged = false;
        if (warning != nullptr)
            *warning = std::string("The fork-join (") +
                       (tr.heidelberger_trivedi ? "ht" : "mmt") +
                       ") fixed point did not converge in options.iter_max=" +
                       std::to_string(opt.iter_max) +
                       " iterations; returning the interim solution.";
    }
    // A fork model that comes back non-finite has not been solved. It happens
    // when the auxiliary open stream saturates a branch station: the mixed MVA
    // then divides by a non-positive slack and the NaN propagates, where it
    // reads as a solved model with a few blank entries. Refuse by name instead.
    for (std::size_t i = 0; i < out.Q.rows(); ++i)
        for (std::size_t k = 0; k < out.Q.cols(); ++k)
            if (!std::isfinite(num_traits<T>::to_double(out.Q(i, k))) ||
                !std::isfinite(num_traits<T>::to_double(out.U(i, k))) ||
                !std::isfinite(num_traits<T>::to_double(out.R(i, k))) ||
                !std::isfinite(num_traits<T>::to_double(out.Tp(i, k))))
                throw NumericError(ErrorKind{"Instability"},
                    "SolverMVA: the fork-join fixed point of model '" + L.name +
                    "' returned a non-finite metric; the auxiliary open classes the transform "
                    "adds have saturated one of the branch stations");
    // fjSectionMetrics: FJTput off the merged Join throughput, FJRespT off fjR
    out.fj = fj_section_metrics(L, out.Tp, fjR);
    return out;
}

}  // namespace mva
}  // namespace line

#endif  // LINE_SOLVERS_MVA_FJ_DRIVER_H
