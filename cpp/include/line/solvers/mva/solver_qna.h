/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_MVA_SOLVER_QNA_H
#define LINE_SOLVERS_MVA_SOLVER_QNA_H

/**
 * @file
 * @ingroup line_solvers
 * QNA, the two-moment open-network decomposition analyzer.
 *
 * Templated port of `matlab/src/solvers/MVA/solver_qna.m`, which implements
 * Section 7.2.3 of N. Gautam, "Analysis of Queues", CRC Press 2012, with
 * corrections the reference records as agreed with the author.
 *
 * The structure is decomposition-aggregation. Each sweep
 *
 *   1. SUPERPOSES the flows into every station: a1(i,r) is the arrival rate of
 *      class r at station i and a2(i,r) the squared coefficient of variation of
 *      that superposed stream, both accumulated over the routing;
 *   2. SOLVES each station in isolation -- an infinite server passes its input
 *      SCV straight through, a PS station takes a geometric-bound queue length,
 *      and an FCFS station takes the multiserver GI/G/c waiting-time
 *      approximation with the Whitt alpha(m) correction;
 *   3. SPLITS the departure stream along each outgoing arc, `f2 = 1 + p (d2-k)`
 *      with k the round-robin split degree (`npfqn_traffic_split_rr`): at k = 1
 *      this is the exact SCV of a Bernoulli-thinned renewal stream, and at k > 1
 *      that of a one-in-k deterministic dispatch, which is less variable;
 *
 * and `da_fpi` drives the sweeps to a fixed point on the queue lengths.
 *
 * CLOSED CHAINS. A closed chain's throughput is not an input: each sweep finds
 * the rate lambda_c at which the stations, solved in isolation with the current
 * flow SCVs, hold exactly the chain's population N_c. The population is
 * increasing in the rate and diverges as a station the chain visits saturates,
 * so it is bracketed by that first saturation (min over FCFS and PS stations of
 * m / D) and found by bisection; with several closed chains the rates are
 * solved Gauss-Seidel within a sweep. The PS station takes the
 * finite-population geometric bound (U - U^(N+1)) / (1 - U). Little's law
 * Q = X R holds at every station by construction and no column is rescaled
 * afterwards. `SolverMVA` still advertises `qna` for open models only (its
 * feature set withdraws ClosedClass), exactly as the reference does, so the
 * closed path is reached by calling the analyzer directly.
 *
 * OPEN CHAINS are never rescaled. The departure SCV of the Source is the
 * rate-weighted superposition of the open chains' streams, and it seeds the
 * flow SCVs before the first sweep, so a non-Poisson arrival stream is seen
 * from the start and the sweeps run to their actual fixed point (Q1 = 0.75 on
 * the Erlang tandem of the test suite). Before 2026-11-14 every codebase but
 * the JAR rescaled each chain column by its population, which is Inf * 0 / 0 on
 * an open chain: the NaN stopped `da_fpi` after one sweep, with every flow SCV
 * still 1, and on a closed chain the rescale broke Q = X R.
 *
 * SELF-LOOPING CLASSES. The reference special-cases `sn.isslc` after the
 * iteration. This port has no SelfLoopingClass (`JobClassType` is OPEN or
 * CLOSED only), so that branch is unreachable and is not transcribed.
 *
 * Arithmetic: TRANSCENDENTAL. `da_fpi` stops on a tolerance, and the alpha(m)
 * correction takes a real power of the utilization.
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "line/api/da/da_fpi.h"
#include "line/api/sn/sn_rt_stations.h"
#include "line/api/da/da_traffic_superpos.h"
#include "line/api/npfqn/npfqn_traffic_split_rr.h"
#include "line/lang/qn/network_struct.h"
#include "line/solvers/mva/mva_types.h"

namespace line {
namespace mva {

/**
 * Port of `solver_qna.m`.
 *
 * @param L    the model; open, closed or mixed chains
 * @param opt  tol drives the saturation test, iter_max / iter_tol the sweeps
 */
template <class T>
MvaSolution<T> solver_qna(const qn::NetworkStruct<T>& L, const MvaOptions& opt) {
    using qn::NodeType;
    using qn::SchedStrategy;
    if constexpr (!num_traits<T>::has_transcendental) {
        (void)L;
        (void)opt;
        throw UnsupportedError(ErrorKind{"Arithmetic"},
            "solver_qna: the decomposition sweeps stop on a tolerance and the multiserver "
            "correction takes a real power, so exact rational arithmetic cannot run it");
    } else {
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const std::size_t M = L.nstations, K = L.nclasses, C = L.nchains;

    // One predicate for the gate and the run: qn::mva_feature_set withholds 'qna'
    // for a discipline the station update has no arm for, and the update refuses
    // it by name rather than leaving that station's row of Q, U, R and T at zero
    // and returning the table as a solution.
    {
        const std::string qna_reason = mva_qna_scheduling_reason(L);
        if (!qna_reason.empty()) throw UnsupportedError(ErrorKind{"Model"}, qna_reason);
    }
    for (std::size_t i = 0; i < M; ++i) {
        const SchedStrategy ss = L.stations[i].sched;
        if (L.stations[i].nodetype != NodeType::Join && ss != SchedStrategy::EXT &&
            ss != SchedStrategy::INF && ss != SchedStrategy::PS && ss != SchedStrategy::FCFS)
            throw UnsupportedError(ErrorKind{"SchedStrategy"},
                std::string("solver_qna: no isolated-station solution for ") +
                lang::sched_to_text(ss) + " scheduling");
    }

    // S = 1/rates, with a NaN scv read as zero, as the reference does
    Matrix<T> S(M, K, zero), scv(M, K, zero);
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t r = 0; r < K; ++r) {
            const T mu = L.rates(i, r);
            S(i, r) = (mu > zero) ? T(one / mu) : zero;
            const double v = num_traits<T>::to_double(L.scv(i, r));
            scv(i, r) = std::isnan(v) ? zero : L.scv(i, r);
        }

    // sn.rt and sn.visits are indexed by stateful node: project them onto stations
    const api::SnRtStations<T> rts = api::sn_rt_stations(L);
    const Matrix<T>& rt = rts.rtst;
    const Matrix<T>& V = rts.Vst;
    auto RT = [&](std::size_t i, std::size_t r, std::size_t j, std::size_t s) -> T {
        return rt(i * K + r, j * K + s);
    };

    // chain bookkeeping
    std::vector<int> chain_of(K, -1);
    std::vector<double> chain_pop(C, 0.0);  // N_c, infinite on an open chain
    std::vector<std::size_t> closed_idx;
    for (std::size_t c = 0; c < C; ++c) {
        for (std::size_t k : L.inchain[c]) {
            chain_of[k - 1] = static_cast<int>(c);
            chain_pop[c] += L.classes[k - 1].population;
        }
        if (std::isfinite(chain_pop[c])) closed_idx.push_back(c);
    }

    // The deterministic (round-robin) split degrees, 1 where the split is
    // Markovian; a flow thinned out of a one-in-k dispatch is the k-fold
    // convolution, whose SCV at d2 = 1 is 1 + p (1 - k), below the renewal 1.
    const Matrix<T> kRR = npfqn::npfqn_traffic_split_rr(L);
    std::vector<bool> is_source(M, false);
    for (std::size_t i = 0; i < M; ++i)
        is_source[i] = (L.stations[i].nodetype == NodeType::Source);

    // per-chain arrival rate and the SCV of the superposed source stream of
    // each open chain
    std::vector<T> lambda(C, zero), d2c(C, zero);
    for (std::size_t c = 0; c < C; ++c) {
        if (std::isfinite(chain_pop[c])) continue;
        const std::size_t ref = ::line::api::sn_get_refstat_chain(L)[c];  // chain anchor
        std::vector<T> lam_in, scv_in;
        for (std::size_t k : L.inchain[c]) {
            lam_in.push_back(L.rates(ref - 1, k - 1));
            scv_in.push_back(scv(ref - 1, k - 1));
        }
        T s = zero;
        for (const T& x : lam_in)
            if (std::isfinite(num_traits<T>::to_double(x))) s += x;
        lambda[c] = s;
        d2c[c] = da::da_traffic_superpos(lam_in, scv_in);
    }
    // d2(i): the SCV of the departure stream of station i, 1 until a sweep
    // updates it. Each open chain's reference station is seeded with the
    // rate-weighted mean over the open chains.
    std::vector<T> d2(M, one);
    {
        T num = zero, den = zero;
        for (std::size_t c = 0; c < C; ++c) {
            if (std::isfinite(chain_pop[c])) continue;
            num += T(d2c[c] * lambda[c]);
            den += lambda[c];
        }
        if (den > zero)
            for (std::size_t c = 0; c < C; ++c)
                if (!std::isfinite(chain_pop[c]))
                    d2[::line::api::sn_get_refstat_chain(L)[c] - 1] = T(num / den);
    }

    // f2(i,r -> j,s): the SCV of each flow on every arc that does not end at a
    // Source, from the departure SCVs, so the Source SCV enters the first sweep
    Matrix<T> f2(M * K, M * K, zero);
    auto split = [&]() {
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t j = 0; j < M; ++j) {
                if (is_source[j]) continue;
                for (std::size_t r = 0; r < K; ++r)
                    for (std::size_t s = 0; s < K; ++s)
                        if (RT(i, r, j, s) > zero)
                            // k-fold convolution then Bernoulli thinning at
                            // q = k p: C^2 = 1 + p (d2 - k), the Markovian
                            // 1 + p (d2 - 1) at k = 1
                            f2(i * K + r, j * K + s) =
                                T(one + RT(i, r, j, s) * T(d2[i] - kRR(i, r)));
            }
    };
    split();

    const T tol = num_traits<T>::from_double(opt.tol);

    struct Eval {
        Matrix<T> Q, U, R, Tp;
        std::vector<T> d2;
        std::vector<bool> sat;
    };
    // One decomposition at chain throughputs lam: superpose the flows into
    // every station, then solve each station in isolation.
    auto eval = [&](const std::vector<T>& lam) -> Eval {
        Eval e{Matrix<T>(M, K, zero), Matrix<T>(M, K, zero), Matrix<T>(M, K, zero),
               Matrix<T>(M, K, zero), d2, std::vector<bool>(M, false)};
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t k = 0; k < K; ++k)
                if (chain_of[k] >= 0) e.Tp(i, k) = T(V(i, k) * lam[chain_of[k]]);

        // ---- superposition ------------------------------------------------
        Matrix<T> a1(M, K, zero), a2(M, K, zero);
        for (std::size_t j = 0; j < M; ++j)
            for (std::size_t s = 0; s < K; ++s) {
                const T tjs = e.Tp(j, s);
                if (!(tjs > zero)) continue;
                for (std::size_t i = 0; i < M; ++i)
                    for (std::size_t r = 0; r < K; ++r) {
                        const T p = RT(j, s, i, r);
                        if (!(p > zero)) continue;
                        a1(i, r) = T(a1(i, r) + tjs * p);
                        a2(i, r) = T(a2(i, r) + tjs * f2(j * K + s, i * K + r) * p);
                    }
            }
        for (std::size_t i = 0; i < M; ++i) {
            T lambda_i = zero;
            for (std::size_t k = 0; k < K; ++k) lambda_i += e.Tp(i, k);
            for (std::size_t k = 0; k < K; ++k)
                a2(i, k) = lambda_i > zero ? T(a2(i, k) / lambda_i) : zero;
        }

        // ---- solve each station in isolation ------------------------------
        for (std::size_t i = 0; i < M; ++i) {
            if (L.stations[i].nodetype == NodeType::Join) continue;  // no service
            T a2sum = zero, lambda_i = zero;
            for (std::size_t k = 0; k < K; ++k) {
                a2sum += a2(i, k);
                lambda_i += a1(i, k);
            }
            switch (L.stations[i].sched) {
                case SchedStrategy::INF: {
                    // an infinite server passes its input SCV through
                    e.d2[i] = a2sum;
                    for (std::size_t k = 0; k < K; ++k) {
                        if (a1(i, k) > zero) {
                            e.Tp(i, k) = a1(i, k);
                            e.Q(i, k) = T(e.Tp(i, k) * S(i, k));
                            e.U(i, k) = e.Q(i, k);
                            e.R(i, k) = S(i, k);
                        } else {
                            e.Tp(i, k) = zero;
                        }
                    }
                    break;
                }
                case SchedStrategy::PS: {
                    T usum = zero;
                    for (std::size_t k = 0; k < K; ++k) {
                        if (a1(i, k) > zero) {
                            e.Tp(i, k) = a1(i, k);
                            e.U(i, k) = T(S(i, k) * e.Tp(i, k));
                        } else {
                            e.Tp(i, k) = zero;
                        }
                        usum += e.U(i, k);
                    }
                    e.sat[i] = !(usum < T(one - tol));
                    const T uden = usum < T(one - tol) ? usum : T(one - tol);
                    for (std::size_t k = 0; k < K; ++k) {
                        if (!(e.Tp(i, k) > zero)) continue;
                        using std::pow;
                        // the finite-population geometric bound
                        // (U - U^(Nc+1)) / (1 - Uden); on an open chain Nc is
                        // infinite and U^(Nc+1) is 0 below 1 and Inf above it
                        const double Nc = chain_pop[chain_of[k]];
                        const T Uk = e.U(i, k);
                        const T tail = std::isfinite(Nc)
                            ? T(pow(Uk, num_traits<T>::from_double(Nc + 1.0)))
                            : num_traits<T>::from_double(
                                  std::pow(num_traits<T>::to_double(Uk), Nc));
                        e.Q(i, k) = T(T(Uk - tail) / T(one - uden));
                        e.R(i, k) = T(e.Q(i, k) / e.Tp(i, k));
                    }
                    // PS is quasi-reversible and insensitive to the service
                    // law, so the departure SCV interpolates between the input
                    // SCV and the Poisson value 1
                    e.d2[i] = e.sat[i] ? one : T(one + T(one - usum * usum) * T(a2sum - one));
                    break;
                }
                case SchedStrategy::FCFS: {
                    using std::pow;
                    using std::sqrt;
                    const T ftol = num_traits<T>::from_double(GlobalConstants::FineTol);
                    std::vector<T> mu(K, zero);
                    T rho = zero;
                    for (std::size_t r = 0; r < K; ++r) {
                        const double m = num_traits<T>::to_double(L.rates(i, r));
                        mu[r] = std::isnan(m) ? zero : L.rates(i, r);
                        const T den = T(ftol + mu[r]);
                        T rc = den > zero ? T(a1(i, r) / den) : zero;
                        if (std::isnan(num_traits<T>::to_double(rc))) rc = zero;
                        rho += rc;
                    }
                    const T mi = num_traits<T>::from_double(L.stations[i].nservers);
                    rho = T(rho / mi);
                    if (!(lambda_i > zero)) {
                        e.d2[i] = one;
                    } else if (rho < T(one - tol)) {
                        // Whitt's alpha(m): the heavier form above rho = 0.7
                        const T alpha = num_traits<T>::to_double(rho) > 0.7
                                            ? T(T(pow(rho, mi) + rho) / num_traits<T>::from_int(2))
                                            : T(pow(rho, T(T(mi + one) / num_traits<T>::from_int(2))));
                        const T mubar = T(lambda_i / rho);
                        T c2 = T(-one);
                        for (std::size_t r = 0; r < K; ++r) {
                            if (!(mu[r] > zero)) continue;
                            const T q = T(mubar / mi / mu[r]);
                            c2 += T(a1(i, r) / lambda_i * q * q * T(scv(i, r) + one));
                        }
                        const T Wiq = T(T(alpha / mubar) * T(one / T(one - rho)) *
                                        T(T(a2sum + c2) / num_traits<T>::from_int(2)));
                        for (std::size_t k = 0; k < K; ++k)
                            if (a1(i, k) > zero && mu[k] > zero)
                                e.Q(i, k) = T(a1(i, k) / mu[k] + a1(i, k) * Wiq);
                        e.d2[i] = T(one + T(rho * rho * T(c2 - one) / sqrt(mi)) +
                                    T(T(one - rho * rho) * T(a2sum - one)));
                    } else {
                        // saturated: the queue length is parked at the class
                        // population, which is infinite on an open class
                        e.sat[i] = true;
                        for (std::size_t k = 0; k < K; ++k)
                            e.Q(i, k) = num_traits<T>::from_double(L.classes[k].population);
                        e.d2[i] = one;
                    }
                    for (std::size_t k = 0; k < K; ++k) {
                        e.Tp(i, k) = a1(i, k);
                        if (e.Tp(i, k) > zero) {
                            e.U(i, k) = T(e.Tp(i, k) * S(i, k) / mi);
                            e.R(i, k) = T(e.Q(i, k) / e.Tp(i, k));
                        }
                    }
                    break;
                }
                default:
                    // EXT (a Source or a Sink) carries no queue; every other
                    // discipline was refused on entry
                    break;
            }
        }
        return e;
    };

    // population of closed chain c when its throughput is x, the others fixed;
    // infinite once a station the chain visits saturates
    auto chain_pop_at = [&](std::size_t c, const T& x) -> double {
        std::vector<T> lamtry = lambda;
        lamtry[c] = x;
        const Eval e = eval(lamtry);
        double pop = 0.0;
        for (std::size_t i = 0; i < M; ++i) {
            bool visited = false;
            for (std::size_t k : L.inchain[c]) {
                visited = visited || V(i, k - 1) > zero;
                pop += num_traits<T>::to_double(e.Q(i, k - 1));
            }
            if (visited && e.sat[i]) return std::numeric_limits<double>::infinity();
        }
        return pop;
    };

    // Throughput of closed chain c at which the stations, solved in isolation
    // with the current flow SCVs, hold exactly N_c jobs: bisection on the rate,
    // bracketed above by the first saturation.
    auto closed_rate = [&](std::size_t c) -> T {
        const double Nc = chain_pop[c];
        bool bounded = false;
        T hi = zero;
        for (std::size_t j = 0; j < M; ++j) {
            const SchedStrategy ss = L.stations[j].sched;
            if (ss != SchedStrategy::FCFS && ss != SchedStrategy::PS) continue;
            T Dj = zero;
            for (std::size_t k : L.inchain[c])
                if (V(j, k - 1) > zero && S(j, k - 1) > zero) Dj += T(V(j, k - 1) * S(j, k - 1));
            if (!(Dj > zero)) continue;
            const T cap = ss == SchedStrategy::PS
                ? T(one / Dj)
                : T(num_traits<T>::from_double(L.stations[j].nservers) / Dj);
            if (!bounded || cap < hi) hi = cap;
            bounded = true;
        }
        if (!bounded) {  // only infinite servers: the population is linear in the rate
            hi = one;
            while (chain_pop_at(c, hi) < Nc) hi = T(hi * num_traits<T>::from_int(2));
        }
        T lo = zero;
        for (int b = 0; b < 200; ++b) {
            const T mid = T(T(lo + hi) / num_traits<T>::from_int(2));
            if (chain_pop_at(c, mid) < Nc)
                lo = mid;
            else
                hi = mid;
            const double hd = num_traits<T>::to_double(hi);
            if (num_traits<T>::to_double(T(hi - lo)) <=
                4.0 * (std::nextafter(hd, std::numeric_limits<double>::infinity()) - hd))
                break;
        }
        return lo;
    };

    Matrix<T> Tp(M, K, zero), Q(M, K, zero), U(M, K, zero), Rt(M, K, zero);
    // One sweep: solve the closed chains' throughputs, decompose, split.
    // `da_fpi` iterates it on the flattened queue lengths.
    auto sweep = [&](const std::vector<T>& qin,
                     std::size_t) -> std::pair<std::vector<T>, std::vector<T>> {
        if (!closed_idx.empty()) {
            // Gauss-Seidel over the closed chains, each one's throughput solved
            // for its population given the others' current throughputs
            for (int pass = 0; pass < opt.iter_max; ++pass) {
                for (std::size_t c : closed_idx) lambda[c] = closed_rate(c);
                const Eval ep = eval(lambda);
                double poperr = 0.0;
                for (std::size_t c : closed_idx) {
                    double s = 0.0;
                    for (std::size_t i = 0; i < M; ++i)
                        for (std::size_t k : L.inchain[c])
                            s += num_traits<T>::to_double(ep.Q(i, k - 1));
                    poperr = std::max(poperr, std::fabs(s - chain_pop[c]) / chain_pop[c]);
                }
                if (closed_idx.size() == 1 || poperr < GlobalConstants::FineTol) break;
            }
        }
        const Eval e = eval(lambda);
        Q = e.Q;
        U = e.U;
        Rt = e.R;
        Tp = e.Tp;
        d2 = e.d2;
        split();
        std::vector<T> qnew(M * K, zero);
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t k = 0; k < K; ++k) qnew[i * K + k] = Q(i, k);
        return std::make_pair(qnew, qin);
    };

    da::FpiOptions fo;
    // the legacy while-loop ran one extra sweep at the cap; a saturated open
    // station gives an Inf queue, hence a NaN measure that stops the sweeps
    fo.iter_max = static_cast<std::size_t>(opt.iter_max) + 1;
    fo.iter_tol = opt.iter_tol;
    fo.nanstop = true;
    const da::FpiResult<T> fr = da::da_fpi<T>(sweep, std::vector<T>(M * K, zero), fo);

    MvaSolution<T> out;
    out.Q = Q;
    out.U = U;
    out.R = Rt;
    out.Tp = Tp;
    out.C.assign(K, zero);
    out.X.assign(K, zero);
    for (std::size_t k = 0; k < K; ++k)
        for (std::size_t i = 0; i < M; ++i) out.C[k] += Rt(i, k);
    // the reference takes |Q| and maps every NaN to zero on the way out
    auto clean = [](Matrix<T>& A) {
        for (std::size_t i = 0; i < A.rows(); ++i)
            for (std::size_t j = 0; j < A.cols(); ++j)
                if (std::isnan(num_traits<T>::to_double(A(i, j))))
                    A(i, j) = num_traits<T>::from_int(0);
    };
    for (std::size_t i = 0; i < out.Q.rows(); ++i)
        for (std::size_t j = 0; j < out.Q.cols(); ++j)
            if (out.Q(i, j) < zero) out.Q(i, j) = T(-out.Q(i, j));
    clean(out.Q);
    clean(out.U);
    clean(out.R);
    for (std::size_t k = 0; k < K; ++k)
        if (std::isnan(num_traits<T>::to_double(out.C[k]))) out.C[k] = zero;
    out.method = "qna";
    out.iter = static_cast<int>(fr.iterations);
    out.lG = 0.0;
    return out;
    }
}

}  // namespace mva
}  // namespace line

#endif  // LINE_SOLVERS_MVA_SOLVER_QNA_H
