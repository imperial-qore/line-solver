/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * LDES response-time percentiles with FQUEST / FIRQUEST confidence intervals.
 *
 * M/M/1 FCFS at lambda = 0.5, mu = 1: the queue response time is Exp(mu - lambda),
 * so its p-quantile is -ln(1 - p) / (mu - lambda), 4.60517... at p = 0.9. The
 * native engine is run in process with the per-job samples recorded (what
 * --respt-samples asks for), and `ldes_perct_respt` reads them:
 *
 *  - one path: FQUEST on the departure-ordered series, whose interval must
 *    contain the exact quantile;
 *  - replications = 4: the samples are kept per replication
 *    (`respTimeSamplesRep`), the pooled block is their concatenation in
 *    replication order, the method resolves to FIRQUEST, and its interval
 *    must contain the exact quantile too.
 *
 * The interval is asked at the 99% level so that a fixed seed is not a 1-in-20
 * draw away from failing; the seeds are fixed, so the outcome is deterministic.
 *
 * Twin of the MATLAB / JAR / Python LDES getPerctRespT tests.
 */

#include <cmath>
#include <string>
#include <vector>

#include "doctest.h"
#include "line/lang/qn/network_builder.h"
#include "line/solvers/ldes/ldes_engine.h"
#include "line/solvers/wrappers/ldes/solver_ldes.h"

using namespace line;

namespace {

qn::Network<double> perct_mm1(double lambda, double mu) {
    qn::Network<double> m("mm1");
    const std::size_t src = m.add_source("Source");
    const std::size_t q = m.add_queue("Queue", lang::SchedStrategy::FCFS);
    const std::size_t snk = m.add_sink("Sink");
    const std::size_t c = m.add_open_class("Class1");
    m.set_arrival(src, c, lang::Distrib<double>::exp_rate(lambda));
    m.set_service(q, c, lang::Distrib<double>::exp_rate(mu));
    qn::RoutingMatrix<double> P;
    P.set(c, c, src, q, 1.0);
    P.set(c, c, q, snk, 1.0);
    m.link(P);
    return m;
}

const ldes::LdesPercentileResult& queue_row(const std::vector<ldes::LdesPercentileResult>& rows) {
    for (std::size_t n = 0; n < rows.size(); ++n)
        if (rows[n].station == "Queue") return rows[n];
    FAIL("no percentile row for the Queue station");
    return rows[0];
}

}  // namespace

TEST_CASE("LDES getPerctRespT: FQUEST on one path brackets the M/M/1 0.9-quantile") {
    const double lambda = 0.5, mu = 1.0, p = 0.9;
    const double exact = -std::log(1.0 - p) / (mu - lambda);
    qn::Network<double> m = perct_mm1(lambda, mu);
    ldes::LdesOptions o;
    o.seed = 23000;
    o.samples = 400000;
    o.export_respt = true;
    const ldes::LdesResult r = ldes::ldes_engine_solve(m.get_struct(), o);
    REQUIRE(!r.respTimeSamples.empty());
    CHECK(r.respTimeSamplesRep.empty());

    const int R = ldes::ldes_replications(o);
    CHECK(R == 1);
    const std::vector<ldes::LdesPercentileResult> rows =
        ldes::ldes_perct_respt(r, std::vector<double>{0.5, p}, R, "default", 0.99);
    // The Source records no response time and is skipped.
    REQUIRE(rows.size() == 1);
    const ldes::LdesPercentileResult& e = queue_row(rows);
    MESSAGE("fquest p=0.9: estimate=" << e.values[1] << " [" << e.lower[1] << ", " << e.upper[1]
                                      << "] heuristic=" << e.heuristic[1] << " n=" << e.samples
                                      << " exact=" << exact);
    CHECK(e.method == "fquest");
    CHECK(e.job_class == "Class1");
    CHECK(e.level == doctest::Approx(0.99));
    CHECK(e.samples == r.respTimeSamples[1][0].size());
    REQUIRE(e.percentiles.size() == 2);
    CHECK(std::isfinite(e.lower[1]));
    CHECK(std::isfinite(e.upper[1]));
    CHECK(e.lower[1] <= exact);
    CHECK(exact <= e.upper[1]);
    CHECK(e.values[1] == doctest::Approx(exact).epsilon(0.05));
    // The median of Exp(0.5) is 2 ln 2.
    CHECK(e.lower[0] <= 2.0 * std::log(2.0));
    CHECK(2.0 * std::log(2.0) <= e.upper[0]);

    // Percent spelling reads the same levels.
    const std::vector<ldes::LdesPercentileResult> pct =
        ldes::ldes_perct_respt(r, std::vector<double>{50, 90}, R, "fquest", 0.99);
    CHECK(queue_row(pct).values[1] == doctest::Approx(e.values[1]));
    // The method has to match the replication count.
    CHECK_THROWS_AS(ldes::ldes_perct_respt(r, std::vector<double>{p}, R, "firquest", 0.99), InputError);
}

TEST_CASE("LDES getPerctRespT: replications keep per-path samples and FIRQUEST brackets the quantile") {
    const double lambda = 0.5, mu = 1.0, p = 0.9;
    const double exact = -std::log(1.0 - p) / (mu - lambda);
    qn::Network<double> m = perct_mm1(lambda, mu);
    ldes::LdesOptions o;
    o.seed = 23000;
    o.samples = 800000;
    o.replications = 4;
    o.export_respt = true;
    const ldes::LdesResult r = ldes::ldes_engine_solve(m.get_struct(), o);
    REQUIRE(r.respTimeSamplesRep.size() == 4);

    // The pooled block is the concatenation of the replications, in order 0..R-1.
    std::vector<double> cat;
    for (std::size_t q = 0; q < 4; ++q) {
        const std::vector<double>& x = r.respTimeSamplesRep[q][1][0];
        CHECK(!x.empty());
        cat.insert(cat.end(), x.begin(), x.end());
    }
    CHECK(cat == r.respTimeSamples[1][0]);
    // Independent seeds: replication 0 and 1 are different paths.
    CHECK(r.respTimeSamplesRep[0][1][0] != r.respTimeSamplesRep[1][1][0]);

    const int R = ldes::ldes_replications(o);
    CHECK(R == 4);
    const std::vector<ldes::LdesPercentileResult> rows =
        ldes::ldes_perct_respt(r, std::vector<double>{p}, R, "", 0.99);
    REQUIRE(rows.size() == 1);
    const ldes::LdesPercentileResult& e = queue_row(rows);
    std::size_t nmin = r.respTimeSamplesRep[0][1][0].size();
    for (std::size_t q = 1; q < 4; ++q) nmin = std::min(nmin, r.respTimeSamplesRep[q][1][0].size());
    MESSAGE("firquest p=0.9: estimate=" << e.values[0] << " [" << e.lower[0] << ", " << e.upper[0]
                                        << "] heuristic=" << e.heuristic[0] << " n=" << e.samples
                                        << " exact=" << exact);
    CHECK(e.method == "firquest");
    CHECK(e.samples == 4 * nmin);
    CHECK(std::isfinite(e.lower[0]));
    CHECK(std::isfinite(e.upper[0]));
    CHECK(e.lower[0] <= exact);
    CHECK(exact <= e.upper[0]);
    CHECK(e.values[0] == doctest::Approx(exact).epsilon(0.05));
    CHECK_THROWS_AS(ldes::ldes_perct_respt(r, std::vector<double>{p}, R, "fquest", 0.99), InputError);
}

TEST_CASE("LDES getPerctRespT: a path too short for FQUEST reports the empirical quantile, no interval") {
    // FQUEST needs at least b0 = 50 observations to form its first warmup batches.
    ldes::LdesResult r;
    r.station_names = {"Source", "Queue"};
    r.class_names = {"Class1"};
    const std::vector<double> x = {3.0, 1.0, 4.0, 1.5, 5.0, 9.0, 2.0, 6.0, 5.5, 3.5};
    r.respTimeSamples = {{std::vector<double>()}, {x}};
    const std::vector<ldes::LdesPercentileResult> rows =
        ldes::ldes_perct_respt(r, std::vector<double>{0.5, 0.9}, 1, "default", 0.95);
    REQUIRE(rows.size() == 1);
    const ldes::LdesPercentileResult& e = rows[0];
    CHECK(e.station == "Queue");
    CHECK(e.samples == x.size());
    // The order statistic x_(ceil(n p)) of the sorted sample: 3.5 and 6.0.
    CHECK(e.values[0] == 3.5);
    CHECK(e.values[1] == 6.0);
    for (std::size_t j = 0; j < 2; ++j) {
        CHECK(std::isnan(e.lower[j]));
        CHECK(std::isnan(e.upper[j]));
        CHECK(std::isnan(e.halfwidth[j]));
        CHECK(!e.heuristic[j]);
    }
    // FIRQUEST without per-replication samples is refused rather than faked.
    CHECK_THROWS_AS(ldes::ldes_perct_respt(r, std::vector<double>{0.9}, 4, "default", 0.95), ExternalError);
}
