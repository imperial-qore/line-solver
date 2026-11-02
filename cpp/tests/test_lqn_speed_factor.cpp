/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * Processor speed factors (Processor.setSpeedFactor, lqnx speed-factor).
 *
 * A processor of speed factor s serves its activities' host demands s times
 * faster, as lqns reads the attribute. lqn_finalize (getStruct) applies it to the
 * host demands, so every solver of the struct sees it: a model whose processor
 * has speed s and demand d must solve exactly as the same model at speed 1 with
 * demand d/s, under SolverLN and under the LDES layered engine (whose rate-scaled
 * demands draw the same sample path).
 */

#include <cmath>
#include <string>

#include "doctest.h"
#include "line/lang/lqn/lqn_builder.h"
#include "line/solvers/ldes/ldes_ln_engine.h"
#include "line/solvers/ln/solver_ln.h"

using namespace line;
using namespace line::lang;
using D = Distrib<double>;

namespace {

lqn::LqnStruct<double> build(double demand, double speed) {
    lqn::LqnBuilder<double> b;
    b.processor("PC", 1, SchedStrategy::INF);
    b.processor("P", 2, SchedStrategy::PS);
    if (speed != 1.0) b.speed_factor("P", speed);
    b.task("C", 4, SchedStrategy::REF, "PC");
    b.think_time("C", D::exp_mean(1.0));
    b.task("T", 4, SchedStrategy::FCFS, "P");
    b.entry("EC", "C");
    b.entry("E", "T");
    b.activity("AC", D::immediate(), "C");
    b.bound_to("AC", "EC");
    b.sync_call("AC", "E", 1.0);
    b.activity("A", D::exp_mean(demand), "T");
    b.bound_to("A", "E");
    b.replies_to("A", "E");
    return b.build();
}

std::size_t idx(const lqn::LqnStruct<double>& l, const std::string& name) {
    for (std::size_t i = 1; i <= l.nidx; ++i)
        if (l.names[i] == name) return i;
    FAIL("no element ", name);
    return 0;
}

}  // namespace

TEST_CASE("speed factor: the struct carries the demand divided by the speed") {
    const lqn::LqnStruct<double> l = build(1.0, 2.0);
    CHECK(l.hostdem[idx(l, "A")].mean == doctest::Approx(0.5));
    CHECK(l.hostdem[idx(l, "A")].scv == doctest::Approx(1.0));
    const lqn::LqnStruct<double> slow = build(0.25, 0.5);
    CHECK(slow.hostdem[idx(slow, "A")].mean == doctest::Approx(0.5));
}

TEST_CASE("speed factor: SolverLN solves speed s and demand d as speed 1 and demand d/s") {
    const lqn::LqnStruct<double> ref = build(0.5, 1.0);
    ln::SolverLN<double> s0(ref, ln::LnOptions());
    const ln::LnSolution<double> a = s0.get_ensemble_avg();
    for (double speed : {2.0, 0.5}) {
        const lqn::LqnStruct<double> l = build(0.5 * speed, speed);
        ln::SolverLN<double> s(l, ln::LnOptions());
        const ln::LnSolution<double> b = s.get_ensemble_avg();
        for (const char* n : {"T", "E", "EC"}) {
            CHECK(b.TN[idx(l, n)] == doctest::Approx(a.TN[idx(ref, n)]).epsilon(1e-9));
        }
        CHECK(b.RN[idx(l, "EC")] == doctest::Approx(a.RN[idx(ref, "EC")]).epsilon(1e-9));
        CHECK(b.UN[idx(l, "P")] == doctest::Approx(a.UN[idx(ref, "P")]).epsilon(1e-9));
    }
}

TEST_CASE("speed factor: the LDES layered engine draws the scaled demands") {
    ldes::LdesOptions o;
    o.seed = 23000;
    o.samples = 20000;
    const lqn::LqnStruct<double> ref = build(0.5, 1.0);
    const ldes::engine::LnResult a = ldes::ldes_ln_engine_solve(ref, o);
    for (double speed : {2.0, 0.5}) {
        const lqn::LqnStruct<double> l = build(0.5 * speed, speed);
        const ldes::engine::LnResult b = ldes::ldes_ln_engine_solve(l, o);
        for (const char* n : {"T", "EC", "P"}) {
            const std::size_t i = idx(l, n), j = idx(ref, n);
            CHECK(b.TLN(i, 0) == doctest::Approx(a.TLN(j, 0)).epsilon(1e-6));
            CHECK(b.ULN(i, 0) == doctest::Approx(a.ULN(j, 0)).epsilon(1e-6));
        }
    }
}
