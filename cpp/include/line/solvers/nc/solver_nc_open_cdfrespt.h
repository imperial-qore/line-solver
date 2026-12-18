/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_NC_SOLVER_NC_OPEN_CDFRESPT_H
#define LINE_SOLVERS_NC_SOLVER_NC_OPEN_CDFRESPT_H

/**
 * @file
 * @ingroup line_solvers
 * Per-visit response-time distributions of an OPEN product-form (BCMP /
 * Jackson) network with no order-independent station: the getCdfRespT route of
 * SolverNC for all-open models that `nc_is_oi_model` does not claim.
 *
 * Port of `solver_nc_open_cdfrespt.m`. In an open product-form network an
 * arriving job sees the time-average state (the open arrival theorem), with or
 * without feedback; and on a route that never returns to a station, the
 * arrivals after a tagged job are a Poisson stream independent of the state it
 * found, so the station is the isolated queue fed by Poisson traffic.
 *   - FCFS, c servers, one exponential rate for every class: the M/M/c
 *     sojourn, at every visit, feedback included;
 *   - INF: the class's own phase-type service law;
 *   - PS, one server, no feedback: the M/PH/1-PS law of `qsys_mg1_ps` with the
 *     class's own block as `tagAlpha`;
 *   - LCFS-PR, one server, no feedback: the per-class sojourn of the
 *     MMAP[K]/G[K]/1 LCFS-PR queue fed by K independent Poisson streams,
 *     `qsys_mmapgk1_lcfspr` (Takine 2002).
 * A fed-back PS or LCFS-PR station and anything outside product form are
 * refused by name (UnsupportedError, kinds Structure / Distribution /
 * Scheduling / Analysis, the reference's LINE:unsupported:* ids).
 *
 * RD[i][r] is [F(t) t] on a common logarithmic grid of 100 points from two
 * decades below the largest mean sojourn Tm up to the first of 10*Tm, ...,
 * 1e4*Tm by which every law holds 1 - FineTol; Source rows and classes with no
 * traffic at a station are empty.
 *
 * ARITHMETIC. The laws are transcendental (matrix exponentials, transform
 * inversion), so a non-transcendental backend is refused by name.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "line/api/mam/map_cdf.h"
#include "line/api/mam/map_moment.h"
#include "line/api/qsys/qsys_mg1_ps.h"
#include "line/api/qsys/qsys_mmapgk1_lcfspr.h"
#include "line/lang/distribution.h"
#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"
#include "line/solvers/nc/solver_oi_open_cdfrespt.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace nc {

namespace detail {

inline const char* nc_open_use() {
    return " Use SolverMAM (single queue), SolverFluid, SolverLDES or SolverJMT for this model.";
}

/** Class-r traffic offered to station i: the chain's exogenous rate times the visits normalized to its reference. */
template <class T>
std::vector<std::vector<double> > nc_open_traffic(const qn::NetworkStruct<T>& sn) {
    const std::size_t M = sn.nstations, K = sn.nclasses;
    std::vector<std::vector<double> > L(M, std::vector<double>(K, 0.0));
    for (std::size_t c = 0; c < sn.nchains; ++c) {
        std::vector<std::size_t> inchain;
        for (std::size_t r = 0; r < K; ++r)
            if (sn.chains[c][r]) inchain.push_back(r);
        if (inchain.empty()) continue;
        const std::size_t ref = ::line::api::sn_get_refstat_chain(sn)[c] - 1;  // chain anchor
        double lamc = 0.0;
        for (std::size_t r : inchain) {
            if (sn.disabled[ref][r]) continue;
            const double v = num_traits<T>::to_double(sn.rates(ref, r));
            if (std::isfinite(v)) lamc += v;
        }
        if (!(lamc > 0.0)) continue;
        const Matrix<T>& vis = sn.visits[c];
        const std::size_t refsf = sn.stateful_of_station(ref + 1) - 1;
        double vref = 0.0;
        for (std::size_t r : inchain) vref += num_traits<T>::to_double(vis(refsf, r));
        if (!(vref > 0.0)) continue;
        for (std::size_t i = 0; i < M; ++i) {
            const std::size_t isf = sn.stateful_of_station(i + 1) - 1;
            for (std::size_t r : inchain) L[i][r] = lamc * num_traits<T>::to_double(vis(isf, r)) / vref;
        }
    }
    return L;
}

/** fb[i]: some route leads from station i back to station i, in any class. */
template <class T>
std::vector<bool> nc_open_feedback(const qn::NetworkStruct<T>& sn) {
    const std::size_t K = sn.nclasses;
    const std::size_t nsf = sn.rt.rows() / K;
    std::vector<std::vector<bool> > A(nsf, std::vector<bool>(nsf, false));
    for (std::size_t i = 0; i < nsf; ++i)
        for (std::size_t j = 0; j < nsf; ++j) {
            bool any = false;
            for (std::size_t r = 0; r < K && !any; ++r)
                for (std::size_t s = 0; s < K && !any; ++s)
                    any = num_traits<T>::to_double(sn.rt(i * K + r, j * K + s)) > 0.0;
            A[i][j] = any;
        }
    // sn.rt closes an open network by sending departing jobs back to the
    // Source; that edge is a departure, not a route, so no path may pass
    // through a Source
    for (std::size_t i = 0; i < sn.nstations; ++i)
        if (sn.stations[i].nodetype == qn::NodeType::Source) {
            const std::size_t isf = sn.stateful_of_station(i + 1) - 1;
            for (std::size_t p = 0; p < nsf; ++p) A[p][isf] = false;
        }
    for (std::size_t k = 0; k < nsf; ++k)
        for (std::size_t i = 0; i < nsf; ++i) {
            if (!A[i][k]) continue;
            for (std::size_t j = 0; j < nsf; ++j)
                if (A[k][j]) A[i][j] = true;
        }
    std::vector<bool> fb(sn.nstations, false);
    for (std::size_t i = 0; i < sn.nstations; ++i) {
        const std::size_t isf = sn.stateful_of_station(i + 1) - 1;
        fb[i] = A[isf][isf];
    }
    return fb;
}

/**
 * The sojourn laws here are phase-type computations on a RENEWAL service law:
 * a non-Markovian law carries only a fitted approximation, and a MAP's
 * correlation between successive services is not a per-job law.
 */
inline bool nc_open_is_renewal_ph(lang::ProcessType p) {
    using lang::ProcessType;
    return p == ProcessType::EXP || p == ProcessType::ERLANG || p == ProcessType::HYPEREXP ||
           p == ProcessType::PH || p == ProcessType::APH || p == ProcessType::COXIAN ||
           p == ProcessType::COX2;
}

}  // namespace detail

/**
 * Port of `solver_nc_open_cdfrespt.m`.
 *
 * @param sn the refreshed struct of a fully OPEN network with no OI station
 */
template <class T>
OiOpenCdfRespT<T> solver_nc_open_cdfrespt(const qn::NetworkStruct<T>& sn) {
    using qn::SchedStrategy;
    if constexpr (!num_traits<T>::has_transcendental) {
        (void)sn;
        throw UnsupportedError(ErrorKind{"Arithmetic"},
            "solver_nc_open_cdfrespt: the sojourn-time laws are matrix exponentials and transform "
            "inversions on a logarithmic grid; this backend has no transcendental arithmetic");
    } else {
        const T zero = num_traits<T>::from_int(0);
        const std::size_t M = sn.nstations, K = sn.nclasses;
        const std::string use = detail::nc_open_use();
        for (const qn::JobClass& c : sn.classes)
            if (!std::isinf(c.population))
                throw UnsupportedError(ErrorKind{"Analysis"},
                    "solver_nc_open_cdfrespt serves open networks only.");
        for (const qn::NodeDef& nd : sn.nodes)
            if (nd.nodetype == qn::NodeType::Fork)
                throw UnsupportedError(ErrorKind{"Structure"},
                    "getCdfRespT has no exact per-visit law for an open fork-join network." + use);
        for (const qn::Station<T>& st : sn.stations)
            if (!st.lldscaling.empty() || static_cast<bool>(st.cdscaling) ||
                static_cast<bool>(st.jdscaling))
                throw UnsupportedError(ErrorKind{"Structure"},
                    "getCdfRespT on an open network reads no load-, class- or joint-dependent rate." + use);
        // the exogenous streams must be Poisson for the network to be product form
        for (std::size_t r = 0; r < K; ++r) {
            const std::size_t ref = sn.classes[r].refstat - 1;
            if (sn.stations[ref].nodetype != qn::NodeType::Source || sn.disabled[ref][r]) continue;
            if (!(num_traits<T>::to_double(sn.rates(ref, r)) > 0.0)) continue;
            if (lang::dist_to_map(sn.service[ref][r]).order() != 1)
                throw UnsupportedError(ErrorKind{"Distribution"},
                    "getCdfRespT on an open network needs Poisson arrivals; class '" + sn.classes[r].name +
                        "' arrives as a non-exponential process, which breaks the product form." + use);
        }

        const std::vector<std::vector<double> > L = detail::nc_open_traffic(sn);
        const std::vector<bool> fb = detail::nc_open_feedback(sn);
        typedef std::function<std::vector<double>(const std::vector<double>&)> Tab;
        std::vector<std::vector<mam::Map<T> > > laws(M, std::vector<mam::Map<T> >(K));
        std::vector<std::vector<Tab> > tabs(M, std::vector<Tab>(K));
        std::vector<std::vector<double> > means(M, std::vector<double>(K, 0.0));
        for (std::size_t i = 0; i < M; ++i) {
            const qn::Station<T>& st = sn.stations[i];
            if (st.nodetype == qn::NodeType::Source) continue;
            const std::string name = st.name;
            std::vector<std::size_t> rpos;
            for (std::size_t r = 0; r < K; ++r)
                if (L[i][r] > 0.0) rpos.push_back(r);
            if (rpos.empty()) continue;
            bool finite = i < sn.cap.size() && std::isfinite(sn.cap[i]);
            if (i < sn.classcap.size())
                for (std::size_t r : rpos)
                    if (r < sn.classcap[i].size() && std::isfinite(sn.classcap[i][r])) finite = true;
            if (finite)
                throw UnsupportedError(ErrorKind{"Structure"},
                    "getCdfRespT: station '" + name +
                        "' has a finite buffer, which drops or blocks jobs and breaks the product form." + use);
            const double c = st.nservers;
            auto need_ph = [&](std::size_t r) {
                const lang::ProcessType p = sn.service[i][r].type;
                if (!detail::nc_open_is_renewal_ph(p))
                    throw UnsupportedError(ErrorKind{"Distribution"},
                        "getCdfRespT: station '" + name + "' serves class '" + sn.classes[r].name +
                            "' with a " + lang::process_to_text(p) + " law, which is not phase-type." + use);
            };
            if (st.sched == SchedStrategy::INF) {
                for (std::size_t r : rpos) {
                    need_ph(r);
                    laws[i][r] = lang::dist_to_map(sn.service[i][r]);
                    means[i][r] = num_traits<T>::to_double(mam::map_mean(laws[i][r]));
                }
            } else if (st.sched == SchedStrategy::FCFS) {
                double mumin = std::numeric_limits<double>::infinity(), mumax = 0.0;
                for (std::size_t r : rpos) {
                    if (lang::dist_to_map(sn.service[i][r]).order() != 1)
                        throw UnsupportedError(ErrorKind{"Distribution"},
                            "getCdfRespT: FCFS station '" + name + "' serves class '" + sn.classes[r].name +
                                "' with a non-exponential law, which breaks the product form." + use);
                    const double mu = num_traits<T>::to_double(sn.rates(i, r));
                    mumin = std::min(mumin, mu);
                    mumax = std::max(mumax, mu);
                }
                if (mumax - mumin > 1e-9 * mumax)
                    throw UnsupportedError(ErrorKind{"Structure"},
                        "getCdfRespT: FCFS station '" + name +
                            "' has class-dependent service rates, which break the product form." + use);
                const T mu = sn.rates(i, rpos[0]);
                double cc = c;
                if (!std::isfinite(cc) || cc <= 0.0) cc = 1.0;
                cc = std::round(cc);
                double lsum = 0.0;
                for (std::size_t r : rpos) lsum += L[i][r];
                const double a = lsum / num_traits<T>::to_double(mu);
                if (a >= cc)
                    throw UnsupportedError(ErrorKind{"Analysis"},
                        "getCdfRespT: station '" + name + "' is unstable, so it has no stationary response time.");
                const T PC = num_traits<T>::from_double(detail::oi_open_erlang_c(a, cc));
                const T aT = num_traits<T>::from_double(a);
                const T gap = T(num_traits<T>::from_double(cc) * mu - aT * mu);
                mam::Map<T> law;
                law.D0 = Matrix<T>(2, 2, zero);
                law.D0(0, 0) = T(-gap);
                law.D0(0, 1) = gap;
                law.D0(1, 1) = T(-mu);
                const T one = num_traits<T>::from_int(1);
                const T alpha[2] = {PC, T(one - PC)};
                law.D1 = Matrix<T>(2, 2, zero);
                for (std::size_t p = 0; p < 2; ++p) {
                    const T ex = T(-(law.D0(p, 0) + law.D0(p, 1)));
                    for (std::size_t q = 0; q < 2; ++q) law.D1(p, q) = T(ex * alpha[q]);
                }
                for (std::size_t r : rpos) {
                    laws[i][r] = law;
                    means[i][r] = num_traits<T>::to_double(mam::map_mean(law));
                }
            } else if (st.sched == SchedStrategy::PS || st.sched == SchedStrategy::LCFSPR) {
                const std::string disc = lang::sched_to_text(st.sched);
                if (c != 1.0)
                    throw UnsupportedError(ErrorKind{"Structure"},
                        "getCdfRespT: " + disc + " station '" + name + "' has " +
                            std::to_string(static_cast<long long>(c)) +
                            " servers; the exact sojourn law is known for a single server only." + use);
                if (fb[i])
                    throw UnsupportedError(ErrorKind{"Structure"},
                        "getCdfRespT: jobs can return to " + disc + " station '" + name +
                            "'; its sojourn depends on the arrivals after the tagged job, which feedback "
                            "makes correlated with the state it found, so no exact law is known." + use);
                double lam = 0.0, rho = 0.0;
                std::vector<mam::Map<T> > svk(K);
                for (std::size_t r : rpos) {
                    need_ph(r);
                    svk[r] = lang::dist_to_map(sn.service[i][r]);
                    lam += L[i][r];
                    rho += L[i][r] * num_traits<T>::to_double(mam::map_mean(svk[r]));
                }
                if (rho >= 1.0)
                    throw UnsupportedError(ErrorKind{"Analysis"},
                        "getCdfRespT: station '" + name + "' is unstable, so it has no stationary response time.");
                for (std::size_t r : rpos)
                    means[i][r] = num_traits<T>::to_double(mam::map_mean(svk[r])) / (1.0 - rho);
                if (st.sched == SchedStrategy::PS) {
                    // one M/PH/1-PS queue whose requirement is the traffic mix
                    std::vector<std::size_t> off(K, 0);
                    std::size_t n = 0;
                    for (std::size_t r : rpos) {
                        off[r] = n;
                        n += svk[r].D0.rows();
                    }
                    std::vector<double> alpha(n, 0.0);
                    Matrix<double> Tm(n, n, 0.0);
                    std::vector<std::vector<double> > pies(K);
                    for (std::size_t r : rpos) {
                        const std::vector<T> pr = mam::map_pie(svk[r]);
                        for (const T& v : pr) pies[r].push_back(num_traits<T>::to_double(v));
                        const std::size_t nk = svk[r].D0.rows();
                        for (std::size_t p = 0; p < nk; ++p) {
                            alpha[off[r] + p] = (L[i][r] / lam) * pies[r][p];
                            for (std::size_t q = 0; q < nk; ++q)
                                Tm(off[r] + p, off[r] + q) = num_traits<T>::to_double(svk[r].D0(p, q));
                        }
                    }
                    for (std::size_t r : rpos) {
                        std::vector<double> tag(n, 0.0);
                        for (std::size_t p = 0; p < pies[r].size(); ++p) tag[off[r] + p] = pies[r][p];
                        tabs[i][r] = [lam, alpha, Tm, tag](const std::vector<double>& t) {
                            qsys::Mg1PsOptions o;
                            o.t = t;
                            o.tagAlpha = tag;
                            return qsys::qsys_mg1_ps(lam, alpha, Tm, o).cdfUncond;
                        };
                    }
                } else {
                    // MMAP[K]/G[K]/1 LCFS-PR with K independent Poisson streams
                    std::vector<Matrix<T> > D;
                    D.push_back(Matrix<T>(1, 1, num_traits<T>::from_double(-lam)));
                    D.push_back(Matrix<T>(1, 1, num_traits<T>::from_double(lam)));
                    std::vector<qsys::MmapGk1Service<T> > svc;
                    for (std::size_t r : rpos) {
                        D.push_back(Matrix<T>(1, 1, num_traits<T>::from_double(L[i][r])));
                        svc.push_back(qsys::MmapGk1Service<T>(svk[r]));
                    }
                    for (std::size_t j = 0; j < rpos.size(); ++j) {
                        tabs[i][rpos[j]] = [D, svc, j](const std::vector<double>& t) {
                            qsys::MmapGk1LcfsprOptions<T> o;
                            for (double x : t) o.wPoints.push_back(num_traits<T>::from_double(x));
                            const qsys::MmapGk1LcfsprResult<T> res = qsys::qsys_mmapgk1_lcfspr(D, svc, o);
                            std::vector<double> F(t.size(), 0.0);
                            for (std::size_t p = 0; p < t.size(); ++p)
                                F[p] = num_traits<T>::to_double(res.respCDF[j][p]);
                            return F;
                        };
                    }
                }
            } else {
                throw UnsupportedError(ErrorKind{"Scheduling"},
                    "getCdfRespT on an open network supports FCFS, INF, PS and LCFS-PR stations; station '" +
                        name + "' is " + lang::sched_to_text(st.sched) +
                        ", whose per-visit sojourn law is not known in product form." + use);
            }
        }

        OiOpenCdfRespT<T> out;
        out.RD.assign(M, std::vector<Matrix<T> >(K));
        double Tmax = 0.0;
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r) Tmax = std::max(Tmax, means[i][r]);
        if (!(Tmax > 0.0)) return out;
        auto eval = [&](std::size_t i, std::size_t r, const std::vector<double>& t, std::vector<double>& F) {
            if (laws[i][r].order() > 0) {
                std::vector<T> tt;
                for (double x : t) tt.push_back(num_traits<T>::from_double(x));
                const std::vector<T> Fv = mam::map_cdf(laws[i][r], tt);
                F.assign(t.size(), 0.0);
                for (std::size_t p = 0; p < t.size(); ++p) F[p] = num_traits<T>::to_double(Fv[p]);
                return true;
            }
            if (tabs[i][r]) {
                F = tabs[i][r](t);
                return true;
            }
            return false;
        };
        // The top of the grid is the first decade above Tm by which EVERY law
        // holds 1 - FineTol: a slow service phase gives a PS or LCFS-PR sojourn
        // a tail far beyond ten means.
        std::vector<double> tend(4), Fend(4, 1.0);
        for (std::size_t j = 0; j < 4; ++j) tend[j] = Tmax * std::pow(10.0, static_cast<double>(j + 1));
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r) {
                std::vector<double> Fe;
                if (!eval(i, r, tend, Fe)) continue;
                for (std::size_t j = 0; j < 4; ++j) Fend[j] = std::min(Fend[j], Fe[j]);
            }
        std::size_t iend = 4;
        for (std::size_t j = 0; j < 4; ++j)
            if (1.0 - Fend[j] <= lang::GlobalConstants::FineTol) {
                iend = j;
                break;
            }
        if (iend == 4) {
            iend = 3;
            std::cerr << "[LINE] Warning: the response time CDFs hold only " << Fend[3]
                      << " of their mass on the computed support.\n";
        }
        const std::size_t npts = 100;
        const double lo = std::log10(Tmax) - 2.0, hi = std::log10(tend[iend]);
        std::vector<double> tset(npts);
        out.tset.assign(npts, zero);
        for (std::size_t j = 0; j < npts; ++j) {
            tset[j] = std::pow(10.0, lo + (hi - lo) * static_cast<double>(j) / static_cast<double>(npts - 1));
            out.tset[j] = num_traits<T>::from_double(tset[j]);
        }
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r) {
                std::vector<double> F;
                if (!eval(i, r, tset, F)) continue;
                Matrix<T> A(npts, 2, zero);
                for (std::size_t j = 0; j < npts; ++j) {
                    A(j, 0) = num_traits<T>::from_double(F[j]);
                    A(j, 1) = out.tset[j];
                }
                out.RD[i][r] = A;
            }
        return out;
    }
}

}  // namespace nc
}  // namespace line

#endif  // LINE_SOLVERS_NC_SOLVER_NC_OPEN_CDFRESPT_H
