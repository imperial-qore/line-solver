/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_PFQN_PFQN_MVAMS_CLOSED_H
#define LINE_API_PFQN_PFQN_MVAMS_CLOSED_H

/**
 * @file
 * @ingroup api_pfqn
 * Memory-bounded exact MVA for closed networks with multiserver stations.
 *
 * Templated port of matlab/src/api/pfqn/pfqn_mvams_closed.m (native Python
 * twin: python/line_solver/api/pfqn/mvams_closed.py). Reiser (1981),
 * "Mean-value analysis and convolution method for queue-dependent servers in
 * closed queueing networks", Performance Evaluation 1, 7-18: the
 * queue-dependent MVA of Sec. 4 restricted to limited queue-dependent servers
 * (Sec. 6.4). A station with c servers keeps only its marginals p_i(j|n),
 * j = 0..c-1, and
 *
 *   W_ir(n) = D_ir/c (1 + Q_i(n-1_r) + sum_{j=0}^{c-2} (c-1-j) p_i(j|n-1_r))
 *   p_i(j|n) = (1/j) sum_r D_ir X_r(n) p_i(j-1|n-1_r),   j = 1..c-1.
 *
 * p_i(0|n) is never obtained by the subtraction 1 - sum_j p_i(j|n) (Reiser eq.
 * 24, which loses all accuracy at a bottleneck); it follows from the
 * complement-system relation (Reiser eq. 27) in its multichain form
 * p_i(0|n) = p_i(0|n-1_r) X_r(n) / X_r^[i](n), any r with n_r > 0. Every
 * sub-network obtained by removing copies of multiserver stations is solved in
 * the same sweep (the nested complement solution of Sec. 6.5), the lattice is
 * swept by total population level and only two levels are kept.
 *
 * p_i(0|N) of a delay station (needed for UN), and of a single server when P0
 * is requested, comes from the normalizing constant of its own complement
 * network, G^[i](N)/G(N).
 *
 * ARITHMETIC. Every step of the recursion is a field operation, so the routine
 * is exact-capable. The only non-field step in MATLAB is the log used to
 * accumulate lG and the exp(lG^[i] - lG) of the complement ratio: a
 * transcendental arithmetic follows MATLAB (log-domain accumulation, which
 * cannot overflow), while the exact field accumulates G itself as the product
 * of the reciprocal throughputs along the lattice path, as pfqn_mva.h does,
 * and takes the complement ratio G^[i]/G exactly.
 *
 * CONVENTIONS. A server count of -1 (pfqn::INF_SERVERS in pfqn_mvams.h) is an
 * infinite server, MATLAB's Inf. A class absent from a complement sub-network
 * (no demand there, no think time) has an infinite throughput in MATLAB; the
 * port carries that as a flag next to the value, since the exact field has no
 * infinity, and reproduces every use MATLAB makes of it.
 */

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace pfqn {

/** Return value of pfqn_mvams_closed, mirroring [XN,QN,UN,CN,lG,P0]. */
template <class T>
struct MvamsClosedResult {
    std::vector<T> XN;  ///< (R) class throughputs
    Matrix<T> QN;       ///< (M x R) mean queue lengths, aggregated over copies
    std::vector<T> UN;  ///< (M) busy probability 1-p_i(0|N) of one copy
    Matrix<T> CN;       ///< (M x R) residence times, aggregated over copies
    T G;                ///< normalizing constant
    double lG;          ///< log of the normalizing constant
    std::vector<T> P0;  ///< (M) p_i(0|N), computed without subtraction
};

namespace detail {

/** 0-based rank of population vector n within its level (MATLAB mvams_closed_rank). */
inline std::size_t mvams_closed_rank(const int* n, std::size_t R,
                                     const std::vector<std::vector<long> >& Cc) {
    // Cc[q][x] = number of vectors over the first q classes with sum <= x.
    std::size_t rk = 0;
    long S = n[0];
    for (std::size_t r = 1; r < R; ++r) {
        const long Sprev = S;
        S += n[r];
        rk += static_cast<std::size_t>(Cc[r][static_cast<std::size_t>(S)] -
                                       Cc[r][static_cast<std::size_t>(Sprev)]);
    }
    return rk;
}

/** A class with jobs, no think time and no demand at any present station. */
template <class T>
bool mvams_closed_degenerate(const Matrix<T>& L, const std::vector<int>& N, const std::vector<T>& Z,
                             const std::vector<T>& mult) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t M = L.rows(), R = N.size();
    for (std::size_t r = 0; r < R; ++r) {
        if (N[r] <= 0 || Z[r] > zero) continue;
        T cload = zero;
        for (std::size_t i = 0; i < M; ++i) cload += L(i, r) * mult[i];
        if (!(cload > zero)) return true;
    }
    return false;
}

template <class T>
struct MvamsClosedKernelOut {
    MvamsClosedResult<T> res;
    T lGt;  ///< log G in T (transcendental arithmetics)
    T Gp;   ///< G as a product (the exact field)
};

template <class T>
MvamsClosedKernelOut<T> mvams_closed_kernel(const Matrix<T>& L, const std::vector<int>& N,
                                            const std::vector<T>& Z, const std::vector<T>& mi,
                                            const std::vector<int>& S, bool wantP0) {
    using std::exp;
    using std::log;
    const std::size_t M = L.rows(), R = N.size();
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    long Nt = 0;
    for (int v : N) Nt += v;

    MvamsClosedKernelOut<T> out;
    MvamsClosedResult<T>& res = out.res;
    res.XN.assign(R, zero);
    res.QN = Matrix<T>(M, R, zero);
    res.CN = Matrix<T>(M, R, zero);
    res.UN.assign(M, zero);
    res.P0.assign(M, one);
    res.G = one;
    res.lG = 0.0;
    out.lGt = zero;
    out.Gp = one;
    if (Nt == 0) {
        for (std::size_t r = 0; r < R; ++r)
            for (std::size_t i = 0; i < M; ++i) res.CN(i, r) = L(i, r) * mi[i];
        return out;
    }

    // station roles at this population
    std::vector<bool> isdelay(M, false);
    std::vector<std::size_t> ss, dl, ms;
    std::vector<int> cms;
    for (std::size_t i = 0; i < M; ++i) {
        isdelay[i] = S[i] == -1 || (S[i] > 1 && static_cast<long>(S[i]) >= Nt);
        if (isdelay[i])
            dl.push_back(i);
        else if (S[i] == 1)
            ss.push_back(i);
        else if (S[i] > 1 && mi[i] > zero) {
            ms.push_back(i);
            cms.push_back(S[i]);
        }
    }
    const std::size_t K = ms.size();

    // sub-networks in mixed radix over the copies kept of each multiserver
    std::vector<std::size_t> radix(K), stride(K, 1);
    for (std::size_t k = 0; k < K; ++k)
        radix[k] = static_cast<std::size_t>(std::llround(num_traits<T>::to_double(mi[ms[k]]))) + 1;
    for (std::size_t k = 1; k < K; ++k) stride[k] = stride[k - 1] * radix[k - 1];
    std::size_t NB = 1;
    for (std::size_t k = 0; k < K; ++k) NB *= radix[k];
    std::vector<std::vector<std::size_t> > copies(NB, std::vector<std::size_t>(K, 0));
    for (std::size_t b = 0; b < NB; ++b) {
        std::size_t rr = b;
        for (std::size_t k = 0; k < K; ++k) {
            copies[b][k] = rr % radix[k];
            rr /= radix[k];
        }
    }
    const std::size_t btop = NB - 1;

    if (mvams_closed_degenerate(L, N, Z, mi))
        throw InputError(ErrorKind{"Argument"},
                         "pfqn_mvams_closed: a class with jobs has neither think time nor demand at any station");

    // cnt[q][s]: population vectors over the first q classes with sum s; Cc its prefix sum
    const std::size_t NtS = static_cast<std::size_t>(Nt);
    std::vector<std::vector<long> > cnt(R + 1, std::vector<long>(NtS + 1, 0));
    cnt[0][0] = 1;
    for (std::size_t r = 0; r < R; ++r)
        for (std::size_t s = 0; s <= NtS; ++s) {
            const long lo = static_cast<long>(s) - N[r] > 0 ? static_cast<long>(s) - N[r] : 0;
            long acc = 0;
            for (long u = lo; u <= static_cast<long>(s); ++u) acc += cnt[r][static_cast<std::size_t>(u)];
            cnt[r + 1][s] = acc;
        }
    std::vector<std::vector<long> > Cc(R + 1, std::vector<long>(NtS + 1, 0));
    for (std::size_t q = 0; q <= R; ++q) {
        long acc = 0;
        for (std::size_t s = 0; s <= NtS; ++s) {
            acc += cnt[q][s];
            Cc[q][s] = acc;
        }
    }

    // level 0
    std::vector<int> Pprev(R, 0);  // nPrev x R, row-major
    std::size_t nPrev = 1;
    std::vector<std::vector<T> > Qprev(NB, std::vector<T>(M, zero));                // nPrev x M
    std::vector<std::vector<std::vector<T> > > pprev(NB, std::vector<std::vector<T> >(K));  // nPrev x c
    for (std::size_t b = 0; b < NB; ++b)
        for (std::size_t k = 0; k < K; ++k)
            if (copies[b][k] > 0) {
                pprev[b][k].assign(static_cast<std::size_t>(cms[k]), zero);
                pprev[b][k][0] = one;
            }
    std::vector<long> cumN(R, 0), offs(R, 0);
    for (std::size_t r = 0; r < R; ++r) {
        cumN[r] = (r == 0 ? 0 : cumN[r - 1]) + N[r];
        offs[r] = (r == 0 ? 0 : cumN[r - 1]);
    }
    Matrix<T> Wtop(M, R, zero);
    std::vector<std::vector<T> > Xlev(NB);
    std::vector<std::vector<char> > Xinf(NB);

    for (long lev = 1; lev <= Nt; ++lev) {
        const std::size_t nL = static_cast<std::size_t>(cnt[R][static_cast<std::size_t>(lev)]);
        std::vector<int> P(nL * R, 0);
        std::vector<int> cand(R);
        for (std::size_t row = 0; row < nPrev; ++row)
            for (std::size_t r = 0; r < R; ++r) {
                if (Pprev[row * R + r] >= N[r]) continue;
                for (std::size_t c = 0; c < R; ++c) cand[c] = Pprev[row * R + c];
                cand[r] += 1;
                const std::size_t rk = mvams_closed_rank(cand.data(), R, Cc);
                for (std::size_t c = 0; c < R; ++c) P[rk * R + c] = cand[c];
            }
        // row of n-1_r in the previous level; npos when n_r = 0
        const std::size_t npos = static_cast<std::size_t>(-1);
        std::vector<std::size_t> idxPrev(nL * R, npos);
        for (std::size_t row = 0; row < nL; ++row)
            for (std::size_t r = 0; r < R; ++r) {
                if (P[row * R + r] <= 0) continue;
                for (std::size_t c = 0; c < R; ++c) cand[c] = P[row * R + c];
                cand[r] -= 1;
                idxPrev[row * R + r] = mvams_closed_rank(cand.data(), R, Cc);
            }

        std::vector<std::vector<T> > Xcur(NB), Qcur(NB);
        std::vector<std::vector<char> > XinfCur(NB);
        std::vector<std::vector<std::vector<T> > > pcur(NB, std::vector<std::vector<T> >(K));
        for (std::size_t b = 0; b < NB; ++b) {
            std::vector<T> mult = mi;
            for (std::size_t k = 0; k < K; ++k) mult[ms[k]] = num_traits<T>::from_int(static_cast<long>(copies[b][k]));
            std::vector<bool> absent(M);
            for (std::size_t i = 0; i < M; ++i) absent[i] = !(mult[i] > zero);
            std::vector<T> X(nL * R, zero);
            std::vector<char> Xi(nL * R, 0);
            std::vector<T> Qn(nL * M, zero);
            const std::vector<T>& Qp = Qprev[b];
            const bool keepW = (b == btop) && (lev == Nt);
            std::vector<T> W(M);
            for (std::size_t r = 0; r < R; ++r) {
                for (std::size_t row = 0; row < nL; ++row) {
                    if (P[row * R + r] <= 0) continue;
                    const std::size_t pr = idxPrev[row * R + r];
                    for (std::size_t i = 0; i < M; ++i) W[i] = zero;
                    for (std::size_t i : ss) W[i] = T(L(i, r) * T(one + Qp[pr * M + i]));
                    for (std::size_t i : dl) W[i] = L(i, r);
                    for (std::size_t k = 0; k < K; ++k) {
                        if (copies[b][k] == 0) continue;
                        const std::size_t m = ms[k];
                        const int c = cms[k];
                        const std::vector<T>& pp = pprev[b][k];
                        T acc = T(one + Qp[pr * M + m]);
                        for (int j = 0; j <= c - 2; ++j)
                            acc += pp[pr * static_cast<std::size_t>(c) + static_cast<std::size_t>(j)] *
                                   num_traits<T>::from_int(c - 1 - j);
                        W[m] = T(T(L(m, r) / num_traits<T>::from_int(c)) * acc);
                    }
                    for (std::size_t i = 0; i < M; ++i)
                        if (absent[i]) W[i] = zero;
                    T den = Z[r];
                    for (std::size_t i = 0; i < M; ++i) den += W[i] * mult[i];
                    if (den == zero) {
                        // a class with no demand in a complement sub-network: X = Inf
                        // there, and it contributes nothing to any queue
                        Xi[row * R + r] = 1;
                    } else {
                        const T xr = T(num_traits<T>::from_int(P[row * R + r]) / den);
                        X[row * R + r] = xr;
                        for (std::size_t i = 0; i < M; ++i)
                            if (!(W[i] == zero)) Qn[row * M + i] += xr * W[i];
                    }
                    if (keepW)
                        for (std::size_t i = 0; i < M; ++i) Wtop(i, r) = W[i];
                }
            }
            for (std::size_t k = 0; k < K; ++k) {
                if (copies[b][k] == 0) continue;
                const std::size_t m = ms[k];
                const std::size_t c = static_cast<std::size_t>(cms[k]);
                const std::vector<T>& pp = pprev[b][k];
                std::vector<T> pm(nL * c, zero);
                for (std::size_t r = 0; r < R; ++r) {
                    if (!(L(m, r) > zero)) continue;
                    for (std::size_t row = 0; row < nL; ++row) {
                        if (P[row * R + r] <= 0) continue;
                        const std::size_t pr = idxPrev[row * R + r];
                        // L(m,r) > 0 at a present copy, so X is finite here
                        const T f = T(L(m, r) * X[row * R + r]);
                        for (std::size_t j = 1; j < c; ++j) pm[row * c + j] += f * pp[pr * c + j - 1];
                    }
                }
                for (std::size_t row = 0; row < nL; ++row)
                    for (std::size_t j = 1; j < c; ++j)
                        pm[row * c + j] = T(pm[row * c + j] / num_traits<T>::from_int(static_cast<long>(j)));
                // complement-system relation (Reiser eq. 27), multichain form, along
                // the class with the largest complement throughput, so that a class
                // absent from the complement (X = Inf) gives p(0) = 0
                const std::vector<T>& Xc = Xcur[b - stride[k]];
                const std::vector<char>& Xci = XinfCur[b - stride[k]];
                for (std::size_t row = 0; row < nL; ++row) {
                    std::size_t rs = R;
                    for (std::size_t r = 0; r < R; ++r) {
                        if (P[row * R + r] == 0) continue;
                        if (rs == R) { rs = r; continue; }
                        const bool curInf = Xci[row * R + rs] != 0, newInf = Xci[row * R + r] != 0;
                        if (curInf) continue;  // first maximum kept, as MATLAB max
                        if (newInf || Xc[row * R + r] > Xc[row * R + rs]) rs = r;
                    }
                    T p0 = zero;
                    if (Xci[row * R + rs] == 0)
                        p0 = T(pp[idxPrev[row * R + rs] * c] * T(X[row * R + rs] / Xc[row * R + rs]));
                    pm[row * c] = p0;
                }
                pcur[b][k] = pm;
            }
            Xcur[b] = X;
            XinfCur[b] = Xi;
            Qcur[b] = Qn;
        }

        // log G along the path that fills class 1, then class 2, ..., as PFQN_MVALD
        std::size_t q = 0;
        while (q < R && cumN[q] < lev) ++q;
        std::vector<int> pathpop(R);
        for (std::size_t r = 0; r < R; ++r) {
            const long v = lev - offs[r];
            pathpop[r] = static_cast<int>(v < 0 ? 0 : (v > N[r] ? N[r] : v));
        }
        const std::size_t prow = mvams_closed_rank(pathpop.data(), R, Cc);
        const T xq = Xcur[btop][prow * R + q];
        if constexpr (num_traits<T>::has_transcendental) {
            out.lGt -= log(xq);
        } else {
            out.Gp = T(out.Gp / xq);
        }

        Pprev = P;
        nPrev = nL;
        Qprev = Qcur;
        pprev = pcur;
        Xlev = Xcur;
        Xinf = XinfCur;
    }

    for (std::size_t r = 0; r < R; ++r) res.XN[r] = Xlev[btop][r];
    for (std::size_t r = 0; r < R; ++r) {
        if (N[r] > 0) {
            for (std::size_t i = 0; i < M; ++i) {
                res.CN(i, r) = T(mi[i] * Wtop(i, r));
                res.QN(i, r) = T(res.XN[r] * res.CN(i, r));
            }
        } else {
            for (std::size_t i = 0; i < M; ++i) res.CN(i, r) = T(L(i, r) * mi[i]);  // an absent class
        }
    }
    if constexpr (num_traits<T>::has_transcendental) {
        res.G = exp(out.lGt);
        res.lG = num_traits<T>::to_double(out.lGt);
    } else {
        res.G = out.Gp;
        res.lG = num_traits<T>::log_as_double(out.Gp);
    }
    // a single server is busy with the utilization of one copy
    for (std::size_t i : ss) {
        T u = zero;
        for (std::size_t r = 0; r < R; ++r) u += L(i, r) * res.XN[r];
        res.UN[i] = u;
    }
    for (std::size_t k = 0; k < K; ++k) {
        const std::size_t m = ms[k];
        res.P0[m] = pprev[btop][k][0];
        res.UN[m] = T(one - res.P0[m]);
    }
    // p_i(0|N) from the complement network: delays always (UN), single servers
    // only when P0 is requested
    std::vector<std::size_t> need = dl;
    if (wantP0) need.insert(need.end(), ss.begin(), ss.end());
    for (std::size_t i : need) {
        if (!(mi[i] > zero)) {
            res.P0[i] = one;
            res.UN[i] = zero;
            continue;
        }
        if (!isdelay[i] && mi[i] < one) {
            // a fraction of one single-server copy has no complement: its empty
            // probability is 1 - U, the only quantity defined there
            res.P0[i] = T(one - res.UN[i]);
            continue;
        }
        std::vector<T> mic = mi;
        mic[i] = T(mic[i] - one);
        T p0 = zero;
        if (!mvams_closed_degenerate(L, N, Z, mic)) {
            const MvamsClosedKernelOut<T> c = mvams_closed_kernel(L, N, Z, mic, S, false);
            if constexpr (num_traits<T>::has_transcendental) {
                p0 = exp(T(c.lGt - out.lGt));
            } else {
                p0 = T(c.Gp / out.Gp);
            }
        }
        res.P0[i] = p0;
        if (isdelay[i]) res.UN[i] = T(one - p0);
    }
    for (std::size_t i = 0; i < M; ++i)
        if (!(mi[i] > zero)) res.UN[i] = zero;
    return out;
}

}  // namespace detail

/**
 * @brief Memory-bounded exact MVA for closed networks with multiserver stations
 *        (Reiser 1981).
 *
 * @param L      (M x R) service demands per copy
 * @param N      (R) closed population, non-negative
 * @param Z      (K x R) think times, summed over rows; empty for none
 * @param mi     (M) replication factors with the pfqn_mva meaning (station i is
 *               mi[i] identical copies; QN, CN aggregate over them), integer at
 *               any station with more than one server; empty for all ones
 * @param S      (M) servers per station, positive, -1 for an infinite server;
 *               empty for all ones
 * @param wantP0 compute p_i(0|N) of the single-server stations too (MATLAB
 *               computes it only when the sixth output is requested)
 */
template <class T>
MvamsClosedResult<T> pfqn_mvams_closed(const Matrix<T>& L, const std::vector<int>& N, const Matrix<T>& Z,
                                       const std::vector<T>& mi, const std::vector<int>& S,
                                       bool wantP0 = true) {
    const std::size_t M = L.rows(), R = N.size();
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    if (M > 0 && L.cols() != R)
        throw InputError(ErrorKind{"Argument"},
                         "pfqn_mvams_closed: demand matrix and population vector disagree on the class count");
    for (int v : N)
        if (v < 0)
            throw InputError(ErrorKind{"Argument"},
                             "pfqn_mvams_closed: N must be a vector of non-negative integers.");
    std::vector<T> Zs(R, zero);
    if (!Z.empty()) {
        if (Z.cols() != R)
            throw InputError(ErrorKind{"Argument"}, "pfqn_mvams_closed: Z and N disagree on the class count");
        for (std::size_t k = 0; k < Z.rows(); ++k)
            for (std::size_t r = 0; r < R; ++r) Zs[r] += Z(k, r);
    }
    std::vector<T> miv = mi.empty() ? std::vector<T>(M, one) : mi;
    std::vector<int> Sv = S.empty() ? std::vector<int>(M, 1) : S;
    if (miv.size() != M)
        throw InputError(ErrorKind{"Argument"}, "pfqn_mvams_closed: replication vector has the wrong length");
    if (Sv.size() != M)
        throw InputError(ErrorKind{"Argument"}, "pfqn_mvams_closed: server-count vector has the wrong length");
    for (int s : Sv)
        if (s < 1 && s != -1)
            throw InputError(ErrorKind{"Argument"}, "pfqn_mvams_closed: S must hold positive integers or Inf.");
    for (std::size_t i = 0; i < M; ++i) {
        const bool multi = Sv[i] == -1 || Sv[i] > 1;
        const double md = num_traits<T>::to_double(miv[i]);
        if (miv[i] < zero || (multi && md != std::round(md)))
            throw InputError(ErrorKind{"Argument"},
                             "pfqn_mvams_closed: Replication factors must be non-negative, and integer at "
                             "stations with more than one server.");
    }
    return detail::mvams_closed_kernel(L, N, Zs, miv, Sv, wantP0).res;
}

/** Overload with unit replication factors. */
template <class T>
MvamsClosedResult<T> pfqn_mvams_closed(const Matrix<T>& L, const std::vector<int>& N, const Matrix<T>& Z,
                                       const std::vector<int>& S) {
    return pfqn_mvams_closed(L, N, Z, std::vector<T>(), S, true);
}

}  // namespace pfqn
}  // namespace line

#endif  // LINE_API_PFQN_PFQN_MVAMS_CLOSED_H
