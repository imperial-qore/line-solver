#pragma once
/**
 * @file pfqn_ncenum.h
 * @brief Normalizing constant and mean measures by direct summation over the
 *        state space of a mixed open/closed limited load-dependent network.
 *
 * Port of MATLAB pfqn_ncenum.m. Queueing station i holding the occupancy
 * vector n_i, with total |n_i|, contributes
 *
 *   f_i(n_i) = |n_i|! / prod_{j=1}^{|n_i|} a_i(j) * prod_r rho_ir^n_ir / n_ir!
 *
 * with a_i(j) = mu(i, min(j,W)) (held at its last column beyond W, all ones
 * when W = 0), rho_ir = L(i,r) on a closed chain and lambda_r L(i,r) on an
 * open one. The delay contributes prod_r Z_r^n_0r / n_0r! over the closed
 * chains. The sum runs over every composition of each closed population across
 * the stations it visits (the delay included) and, on an open chain, over
 * n_ir = 0..cutoff(i,r): the open state space is TRUNCATED there.
 *
 * Within one station the open occupancies are summed first for every closed
 * total t, which is the same finite sum rearranged by distributivity; the
 * closed compositions are then enumerated jointly. No recursion in the
 * population. lG = log G(N) - log G(0), the closed-conditional constant
 * pfqn_ncldmx reports.
 *
 * Arithmetic: the sum is formed in the log domain in double, as pfqn_ncldmx
 * forms its constants; the moments are returned in T.
 *
 * Reference: F. Baskett, K. M. Chandy, R. R. Muntz, F. G. Palacios, "Open,
 * closed and mixed networks of queues with different classes of customers",
 * J. ACM 22(2):248-260, 1975.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "line/api/pfqn/pfqn_mvams.h"
#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/line_timeout.h"
#include "line/util/matrix.h"

namespace line {
namespace pfqn {

template <class T>
struct NcenumResult {
    double lG = 0.0;     ///< log of the closed-conditional normalizing constant
    std::vector<T> XN;   ///< chain throughputs (R)
    Matrix<T> QN;        ///< mean queue lengths at the queueing stations (M x R)
    std::vector<T> QZ;   ///< mean queue lengths at the delay (R)
};

namespace detail {

/** All vectors of `parts` nonnegative integers summing to `total`, first coordinate ascending. */
inline void ncenum_compositions(std::size_t pos, int left, std::vector<int>& cur,
                                std::vector<std::vector<int>>& out) {
    if (pos + 1 == cur.size()) {
        cur[pos] = left;
        out.push_back(cur);
        return;
    }
    for (int v = 0; v <= left; ++v) {
        cur[pos] = v;
        ncenum_compositions(pos + 1, left - v, cur, out);
    }
}

}  // namespace detail

/**
 * Direct-summation normalizing constant of a mixed LLD network.
 *
 * @param lambda arrival rates (R), zero on closed chains
 * @param L      demands at the queueing stations (M x R)
 * @param N      closed populations (R), OPEN_CLASS on open chains
 * @param Z      delay demands (R), empty for none
 * @param mu     limited load-dependent scalings (M x W), W >= 0
 * @param cutoff open-chain truncation (M x R), or 1 x 1 for a scalar, or empty
 *               for none; read on open chains only, where it must be finite
 */
template <class T>
NcenumResult<T> pfqn_ncenum(const std::vector<T>& lambda, const Matrix<T>& L, const std::vector<int>& N,
                            const std::vector<T>& Z, const Matrix<T>& mu,
                            const std::vector<std::vector<double>>& cutoff) {
    using nt = num_traits<T>;
    const std::size_t M = L.rows();
    const std::size_t R = L.cols();
    const auto bad = [](const std::string& msg) {
        return InputError(ErrorKind{"Argument"}, "pfqn_ncenum: " + msg);
    };
    if (lambda.size() != R || N.size() != R || (!Z.empty() && Z.size() != R))
        throw bad("lambda, N and Z must have one entry per chain");
    const std::size_t W = mu.cols();
    if (W > 0 && mu.rows() != M) throw bad("mu must have one row per queueing station");

    std::vector<std::vector<double>> cut(M, std::vector<double>(R, std::numeric_limits<double>::infinity()));
    if (cutoff.size() == 1 && cutoff[0].size() == 1) {
        for (auto& row : cut) std::fill(row.begin(), row.end(), cutoff[0][0]);
    } else if (!cutoff.empty()) {
        if (cutoff.size() != M) throw bad("cutoff must be a scalar or a (stations x chains) matrix");
        for (std::size_t i = 0; i < M; ++i) {
            if (cutoff[i].size() != R) throw bad("cutoff must be a scalar or a (stations x chains) matrix");
            cut[i] = cutoff[i];
        }
    }

    std::vector<double> lam(R), Zv(R, 0.0);
    std::vector<bool> isOpen(R);
    std::vector<int> Nc(R, 0);
    const std::string negMsg =
        "pfqn_ncenum requires nonnegative demands, think times and arrival rates, and positive "
        "load-dependent scalings.";
    for (std::size_t r = 0; r < R; ++r) {
        lam[r] = nt::to_double(lambda[r]);
        if (!Z.empty()) Zv[r] = nt::to_double(Z[r]);
        isOpen[r] = (N[r] == OPEN_CLASS);
        if (lam[r] < 0 || Zv[r] < 0) throw bad(negMsg);
        if (!isOpen[r] && lam[r] > 0) throw bad("An arrival rate cannot be specified on a closed chain.");
        if (!isOpen[r]) {
            if (N[r] < 0) throw bad("pfqn_ncenum requires nonnegative integer closed populations.");
            Nc[r] = N[r];
        }
    }
    std::vector<std::vector<double>> rho(M, std::vector<double>(R, 0.0)), logrho = rho;
    std::vector<std::vector<bool>> openActive(M, std::vector<bool>(R, false));
    std::vector<std::vector<int>> cutI(M, std::vector<int>(R, 0));
    for (std::size_t i = 0; i < M; ++i) {
        for (std::size_t j = 0; j < W; ++j)
            if (!(nt::to_double(mu(i, j)) > 0)) throw bad(negMsg);
        for (std::size_t r = 0; r < R; ++r) {
            const double l = nt::to_double(L(i, r));
            if (l < 0) throw bad(negMsg);
            rho[i][r] = isOpen[r] ? lam[r] * l : l;
            logrho[i][r] = rho[i][r] > 0 ? std::log(rho[i][r]) : 0.0;
            openActive[i][r] = isOpen[r] && rho[i][r] > 0;
            if (openActive[i][r]) {
                if (!std::isfinite(cut[i][r]) || cut[i][r] < 0)
                    throw bad("Method enum truncates every open chain at options.cutoff jobs per station and "
                              "chain, and this model has an open chain with a non-finite cutoff. Set "
                              "options.cutoff to a finite value.");
                cutI[i][r] = static_cast<int>(std::lround(cut[i][r]));
            }
        }
    }
    int Ntot = 0;
    for (std::size_t r = 0; r < R; ++r) Ntot += Nc[r];
    const std::size_t T1 = static_cast<std::size_t>(Ntot) + 1;

    // Per station: sum the open box for every closed total t = 0..Ntot
    std::vector<std::vector<double>> logPhi(M, std::vector<double>(T1, 0.0)), Erate = logPhi;
    std::vector<std::vector<std::vector<double>>> Eopen(
        M, std::vector<std::vector<double>>(T1, std::vector<double>(R, 0.0)));
    for (std::size_t i = 0; i < M; ++i) {
        std::vector<std::size_t> oi;
        for (std::size_t r = 0; r < R; ++r)
            if (openActive[i][r]) oi.push_back(r);
        std::size_t box = 1;
        for (std::size_t r : oi) box *= static_cast<std::size_t>(cutI[i][r] + 1);
        std::vector<std::vector<int>> mbox(box, std::vector<int>(oi.size(), 0));
        std::vector<int> s(box, 0);
        std::vector<double> logp(box, 0.0);
        int smax = 0;
        for (std::size_t b = 0; b < box; ++b) {
            std::size_t rem = b;
            for (std::size_t k = 0; k < oi.size(); ++k) {
                const std::size_t base = static_cast<std::size_t>(cutI[i][oi[k]] + 1);
                const int m = static_cast<int>(rem % base);
                rem /= base;
                mbox[b][k] = m;
                s[b] += m;
                logp[b] += m * logrho[i][oi[k]] - std::lgamma(m + 1.0);
            }
            smax = std::max(smax, s[b]);
        }
        const int nmax = Ntot + smax;
        std::vector<double> a(static_cast<std::size_t>(nmax) + 1, 1.0), logA(a.size(), 0.0);
        for (int j = 1; j <= nmax; ++j) {
            a[j] = W == 0 ? 1.0 : nt::to_double(mu(i, std::min<std::size_t>(j, W) - 1));
            logA[j] = logA[j - 1] + std::log(a[j]);
        }
        std::vector<double> lw(box);
        for (int t = 0; t <= Ntot; ++t) {
            double lmax = -std::numeric_limits<double>::infinity();
            for (std::size_t b = 0; b < box; ++b) {
                const int n = t + s[b];
                lw[b] = std::lgamma(n + 1.0) - logA[n] + logp[b];
                lmax = std::max(lmax, lw[b]);
            }
            double sw = 0.0, er = 0.0;
            std::vector<double> em(oi.size(), 0.0);
            for (std::size_t b = 0; b < box; ++b) {
                const double w = std::exp(lw[b] - lmax);
                sw += w;
                for (std::size_t k = 0; k < oi.size(); ++k) em[k] += w * mbox[b][k];
                if (t >= 1) {
                    const int n = t + s[b];
                    er += w * a[n] / n;
                }
            }
            logPhi[i][t] = lmax + std::log(sw);
            for (std::size_t k = 0; k < oi.size(); ++k) Eopen[i][t][oi[k]] = em[k] / sw;
            if (t >= 1) Erate[i][t] = er / sw;
        }
    }

    // Closed compositions per chain over the stations it visits plus the delay (index M)
    std::vector<std::size_t> closedR;
    for (std::size_t r = 0; r < R; ++r)
        if (!isOpen[r] && Nc[r] > 0) closedR.push_back(r);
    const std::size_t nC = closedR.size();
    std::vector<std::vector<std::vector<int>>> comp(nC);
    std::vector<std::vector<double>> pre(nC);
    for (std::size_t c = 0; c < nC; ++c) {
        const std::size_t r = closedR[c];
        std::vector<std::size_t> sup;
        for (std::size_t i = 0; i < M; ++i)
            if (rho[i][r] > 0) sup.push_back(i);
        if (Zv[r] > 0) sup.push_back(M);
        if (sup.empty())
            throw bad("Closed chain " + std::to_string(r + 1) +
                      " has a positive population but no station with positive demand.");
        std::vector<std::vector<int>> ks;
        std::vector<int> cur(sup.size(), 0);
        detail::ncenum_compositions(0, Nc[r], cur, ks);
        for (const std::vector<int>& kk : ks) {
            std::vector<int> full(M + 1, 0);
            double v = 0.0;
            for (std::size_t q = 0; q < kk.size(); ++q) {
                const std::size_t st = sup[q];
                full[st] = kk[q];
                const double lr = st == M ? (Zv[r] > 0 ? std::log(Zv[r]) : 0.0) : logrho[st][r];
                v += kk[q] * lr - std::lgamma(kk[q] + 1.0);
            }
            comp[c].push_back(full);
            pre[c].push_back(v);
        }
    }

    // Joint enumeration by odometer over every closed chain
    double G = 0.0, ref = -std::numeric_limits<double>::infinity();
    std::vector<std::vector<double>> QC(M + 1, std::vector<double>(R, 0.0)), QO(M, std::vector<double>(R, 0.0)),
        XR = QO;
    const auto scaleAll = [](std::vector<std::vector<double>>& A, double f) {
        for (auto& row : A)
            for (double& x : row) x *= f;
    };
    std::vector<std::size_t> idx(nC, 0);
    std::vector<int> tot(M, 0);
    unsigned long long visited = 0;
    while (true) {
        if ((++visited & 0xFFFFULL) == 0) util::timeout_check("pfqn_ncenum");
        std::fill(tot.begin(), tot.end(), 0);
        double lw = 0.0;
        for (std::size_t c = 0; c < nC; ++c) {
            const std::vector<int>& row = comp[c][idx[c]];
            for (std::size_t i = 0; i < M; ++i) tot[i] += row[i];
            lw += pre[c][idx[c]];
        }
        for (std::size_t i = 0; i < M; ++i) lw += logPhi[i][tot[i]];
        if (lw > ref) {
            const double f = std::isinf(ref) ? 0.0 : std::exp(ref - lw);
            G *= f;
            scaleAll(QC, f);
            scaleAll(QO, f);
            scaleAll(XR, f);
            ref = lw;
        }
        const double w = std::exp(lw - ref);
        G += w;
        for (std::size_t c = 0; c < nC; ++c) {
            const std::size_t r = closedR[c];
            const std::vector<int>& row = comp[c][idx[c]];
            for (std::size_t i = 0; i <= M; ++i) QC[i][r] += w * row[i];
            for (std::size_t i = 0; i < M; ++i)
                if (rho[i][r] > 0 && row[i] > 0) XR[i][r] += w * row[i] * Erate[i][tot[i]];
        }
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < R; ++r)
                if (openActive[i][r]) QO[i][r] += w * Eopen[i][tot[i]][r];
        std::size_t c = 0;
        while (c < nC) {
            if (idx[c] + 1 < comp[c].size()) {
                ++idx[c];
                break;
            }
            idx[c] = 0;
            ++c;
        }
        if (c == nC) break;
    }

    double lG0 = 0.0;
    for (std::size_t i = 0; i < M; ++i) lG0 += logPhi[i][0];
    NcenumResult<T> res;
    res.lG = ref + std::log(G) - lG0;
    res.XN.assign(R, nt::from_int(0));
    res.QZ.assign(R, nt::from_int(0));
    res.QN = Matrix<T>(M, R, nt::from_int(0));
    for (std::size_t r = 0; r < R; ++r) {
        if (!isOpen[r]) continue;
        for (std::size_t i = 0; i < M; ++i) res.QN(i, r) = nt::from_double(QO[i][r] / G);
        res.QZ[r] = nt::from_double(lam[r] * Zv[r]);
        res.XN[r] = lambda[r];
    }
    for (std::size_t r : closedR) {
        for (std::size_t i = 0; i < M; ++i) res.QN(i, r) = nt::from_double(QC[i][r] / G);
        const double qz = QC[M][r] / G;
        res.QZ[r] = nt::from_double(qz);
        if (Zv[r] > 0) {
            res.XN[r] = nt::from_double(qz / Zv[r]);
        } else {
            std::size_t istar = 0;
            for (std::size_t i = 1; i < M; ++i)
                if (rho[i][r] > rho[istar][r]) istar = i;
            res.XN[r] = nt::from_double(XR[istar][r] / G / nt::to_double(L(istar, r)));
        }
    }
    return res;
}

}  // namespace pfqn
}  // namespace line
