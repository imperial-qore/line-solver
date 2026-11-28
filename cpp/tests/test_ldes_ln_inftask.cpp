/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * An infinite-server task in the LDES layered engine (BUG-108).
 *
 * Open Poisson arrivals of rate 5 reach an INF task whose single-core PS
 * processor serves Exp(0.1): an M/M/1-PS queue, with throughput 5 and response
 * time 0.1 / (1 - 0.5) = 0.2. A task with no callers keeps an infinite
 * multiplicity; the JAR engine allocated per-thread setup state that long and
 * ran out of memory, while this engine never did. An independent reference task
 * (one user cycling through Exp(1) work on a delay processor) is there because
 * this engine used to refuse a model with no reference task; since 2026-11-14
 * open arrivals drive a model on their own, as in the JAR.
 *
 * Twin of the JAR jline.solvers.ldes.LDESLayeredINFTaskTest and the Python
 * python/tests/test_ldes_ln_inftask.py.
 */

#include <limits>
#include <string>

#include "doctest.h"
#include "line/lang/lqn/lqn_builder.h"
#include "line/solvers/ldes/ldes_ln_engine.h"

using namespace line;
using namespace line::lang;
using D = Distrib<double>;

TEST_CASE("INF task: an open INF task solves as an M/M/1-PS queue") {
    lqn::LqnBuilder<double> b;
    b.processor("PC", 1, SchedStrategy::INF);
    b.processor("PS", 1, SchedStrategy::PS);
    b.task("C", 1, SchedStrategy::REF, "PC");
    b.entry("EC", "C");
    b.activity("AC", D::exp_mean(1.0), "C");
    b.bound_to("AC", "EC");
    b.task("S", std::numeric_limits<double>::infinity(), SchedStrategy::INF, "PS");
    b.entry("ES", "S");
    b.open_arrival("ES", D::exp_rate(5.0));
    b.activity("AS", D::exp_mean(0.1), "S");
    b.bound_to("AS", "ES");
    b.replies_to("AS", "ES");
    const lqn::LqnStruct<double> l = b.build();
    std::size_t es = 0;
    for (std::size_t i = 1; i <= l.nidx; ++i)
        if (l.names[i] == "ES") es = i;
    REQUIRE(es != 0);
    ldes::LdesOptions o;
    o.seed = 23000;
    o.samples = 200000;
    const ldes::engine::LnResult r = ldes::ldes_ln_engine_solve(l, o);
    CHECK(r.TLN(es, 0) == doctest::Approx(5.0).epsilon(2e-2));
    CHECK(r.RLN(es, 0) == doctest::Approx(0.2).epsilon(5e-2));
}
