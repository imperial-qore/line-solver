/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_GM1_H
#define LINE_API_QSYS_GM1_H

/**
 * @file
 * @ingroup api_qsys
 * Exact mean response time of the G/M/1 queue.
 *
 * Templated port of matlab/src/api/qsys/qsys_gm1.m, cross-checked against
 * jar/src/main/java/jline/api/qsys/Qsys_gm1.java. The two agree on W; the JAR
 * additionally reports rhohat = 0, whereas MATLAB returns W alone. The port
 * follows MATLAB and returns the single value.
 *
 *   W = 1/(1-sigma)/mu
 *
 * sigma is the load seen at arrival instants, i.e. the root in (0,1) of
 * sigma = A*(mu(1-sigma)) with A* the Laplace transform of the interarrival
 * time. It is an input here, so the function itself is pure field arithmetic
 * and exact for T = Rational.
 */

#include "line/api/qsys/qsys_res.h"
#include "line/api/qsys/qsys_types.h"
#include "line/num/number.h"

namespace line {
namespace qsys {

/**
 * @brief Exact mean response time of the G/M/1 queue.
 *
 * @param sigma load at arrival instants, 0 <= sigma < 1
 * @param mu    service rate
 * @return mean response time W
 */
template <class T>
T qsys_gm1(const T& sigma, const T& mu) {
    const T one = num_traits<T>::from_int(1);
    detail::require_no_pole(T(one - sigma), "qsys_gm1");
    return one / (one - sigma) / mu;
}

/**
 * @brief The `res` output of qsys_gm1: the GI/M/1 measure set from the root sigma.
 *
 * Port of the `nargout > 1` branch of matlab/src/api/qsys/qsys_gm1.m. The
 * queue-length measures need the arrival rate and are set only when `lambda`
 * is given (pass a negative value for MATLAB's []); `tPoints`/`percentiles` add
 * the waiting/sojourn CDFs and percentiles. `o.nmax` is ignored, as the
 * reference has no such option here.
 */
inline QsysRes qsys_gm1_res(double sigma, double mu, double lambda = -1.0,
                            const QsysResOptions& o = QsysResOptions()) {
    using namespace resdetail;
    if (sigma <= 0.0 || sigma >= 1.0) throw Error("qsys_gm1: sigma must lie in (0, 1)");
    const double W = 1.0 / (1.0 - sigma) / mu;
    const double theta = mu * (1.0 - sigma);
    const long nmax = std::max(1L, static_cast<long>(std::ceil(std::log(1e-14) / std::log(sigma))));
    QsysRes res;
    res.set("meanWaitingTime", sigma / theta);
    res.set("varWaitingTime", sigma * (2.0 - sigma) / (theta * theta));
    res.set("meanSojournTime", W);
    res.set("varSojournTime", 1.0 / (theta * theta));
    res.set("probWait", sigma);
    res.set("condMeanWaitingTime", 1.0 / theta);
    res.set("arrivalDist", geometric(1.0 - sigma, sigma, nmax));
    if (lambda >= 0.0) {
        const double rho = lambda / mu;
        res.set("meanQueueLength", rho / (1.0 - sigma));
        res.set("varQueueLength", rho * (1.0 + sigma - rho) / std::pow(1.0 - sigma, 2));
        res.set("meanQueueLengthQ", rho * sigma / (1.0 - sigma));
        res.set("varQueueLengthQ", rho * sigma * (1.0 + sigma - rho * sigma) / std::pow(1.0 - sigma, 2));
        res.set("throughput", lambda);
        res.set("utilization", rho);
        std::vector<double> ql{1.0 - rho};
        for (long n = 0; n <= nmax - 1; ++n)
            ql.push_back(rho * (1.0 - sigma) * std::pow(sigma, static_cast<double>(n)));
        res.set("queueLengthDist", ql);
    }
    if (!o.tPoints.empty()) {
        std::vector<double> wc(o.tPoints.size()), sc(o.tPoints.size());
        for (std::size_t i = 0; i < wc.size(); ++i) {
            const double tp = o.tPoints[i], t = std::max(tp, 0.0), ind = tp >= 0.0 ? 1.0 : 0.0;
            wc[i] = ind * (1.0 - sigma * std::exp(-theta * t));
            sc[i] = ind * (1.0 - std::exp(-theta * t));
        }
        res.set("tPoints", o.tPoints);
        res.set("waitingTimeCdf", wc);
        res.set("sojournTimeCdf", sc);
    }
    if (!o.percentiles.empty()) {
        std::vector<double> wp(o.percentiles.size()), sp(o.percentiles.size());
        for (std::size_t i = 0; i < wp.size(); ++i) {
            const double p = o.percentiles[i];
            wp[i] = std::max(0.0, std::log(100.0 * sigma / (100.0 - p)) / theta);
            sp[i] = std::log(100.0 / (100.0 - p)) / theta;
        }
        res.set("percentiles", o.percentiles);
        res.set("waitingTimePercentile", wp);
        res.set("sojournTimePercentile", sp);
    }
    res.analyzer = "exact:GI/M/1";
    return res;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_GM1_H
