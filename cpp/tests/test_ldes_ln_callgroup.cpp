/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * Routed call groups (sync_call_round_robin, sync_call_jsq) in the LDES layered engine.
 *
 * Two users with no think time each make exactly one call per cycle to a group of
 * two single-threaded targets of deterministic demand 1. Round robin and JSQ both
 * send the two users to different targets, so no call ever queues: each user cycles
 * in 1, the reference throughput is 2 and each target is busy all the time. The same
 * calls dispatched independently (probability 1/2 each, the ungrouped model) collide
 * and queue. With targets of demands 1 and 3, round robin splits the calls evenly
 * while JSQ favours the fast target.
 *
 * Twin of the JAR jline.solvers.ldes.LDESLayeredCallGroupTest and the Python
 * python/tests/test_ldes_ln_callgroup.py.
 */

#include <string>

#include "doctest.h"
#include "line/lang/lqn/lqn_builder.h"
#include "line/solvers/ldes/ldes_ln_engine.h"

using namespace line;
using namespace line::lang;
using D = Distrib<double>;

namespace {

lqn::LqnStruct<double> build(const std::string& strategy, double demand_b) {
    lqn::LqnBuilder<double> b;
    b.processor("PC", 1, SchedStrategy::INF);
    b.processor("PA", 1, SchedStrategy::FCFS);
    b.processor("PB", 1, SchedStrategy::FCFS);
    b.task("C", 2, SchedStrategy::REF, "PC");
    b.think_time("C", D::immediate());
    b.task("A", 1, SchedStrategy::FCFS, "PA");
    b.task("B", 1, SchedStrategy::FCFS, "PB");
    b.entry("EC", "C");
    b.entry("EA", "A");
    b.entry("EB", "B");
    b.activity("AC", D::immediate(), "C");
    b.bound_to("AC", "EC");
    if (strategy == "rr") {
        b.sync_call_round_robin("AC", {"EA", "EB"}, 1.0);
    } else if (strategy == "jsq") {
        b.sync_call_jsq("AC", {"EA", "EB"}, 1.0);
    } else {
        b.sync_call("AC", "EA", 0.5);
        b.sync_call("AC", "EB", 0.5);
    }
    b.activity("AA", D::det(1.0), "A");
    b.bound_to("AA", "EA");
    b.replies_to("AA", "EA");
    b.activity("AB", D::det(demand_b), "B");
    b.bound_to("AB", "EB");
    b.replies_to("AB", "EB");
    return b.build();
}

std::size_t idx(const lqn::LqnStruct<double>& l, const std::string& name) {
    for (std::size_t i = 1; i <= l.nidx; ++i)
        if (l.names[i] == name) return i;
    FAIL("no element ", name);
    return 0;
}

ldes::engine::LnResult solve(const lqn::LqnStruct<double>& l) {
    ldes::LdesOptions o;
    o.seed = 23000;
    o.samples = 20000;
    return ldes::ldes_ln_engine_solve(l, o);
}

}  // namespace

TEST_CASE("call groups: round robin and JSQ calls never queue") {
    for (const char* strategy : {"rr", "jsq"}) {
        CAPTURE(strategy);
        const lqn::LqnStruct<double> l = build(strategy, 1.0);
        const ldes::engine::LnResult r = solve(l);
        CHECK(r.TLN(idx(l, "EC"), 0) == doctest::Approx(2.0).epsilon(1e-2));
        CHECK(r.RLN(idx(l, "EC"), 0) == doctest::Approx(1.0).epsilon(1e-2));
        CHECK(r.ULN(idx(l, "PA"), 0) == doctest::Approx(1.0).epsilon(1e-2));
        CHECK(r.ULN(idx(l, "PB"), 0) == doctest::Approx(1.0).epsilon(1e-2));
    }
}

TEST_CASE("call groups: the same calls ungrouped queue") {
    const lqn::LqnStruct<double> l = build("none", 1.0);
    CHECK(solve(l).TLN(idx(l, "EC"), 0) < 1.9);
}

TEST_CASE("call groups: round robin splits evenly, JSQ favours the fast target") {
    const lqn::LqnStruct<double> lr = build("rr", 3.0);
    const ldes::engine::LnResult rr = solve(lr);
    CHECK(rr.TLN(idx(lr, "EA"), 0) == doctest::Approx(rr.TLN(idx(lr, "EB"), 0)).epsilon(1e-2));
    const lqn::LqnStruct<double> lj = build("jsq", 3.0);
    const ldes::engine::LnResult jsq = solve(lj);
    CHECK(jsq.TLN(idx(lj, "EA"), 0) > 1.5 * jsq.TLN(idx(lj, "EB"), 0));
    CHECK(jsq.TLN(idx(lj, "EC"), 0) > rr.TLN(idx(lr, "EC"), 0));
}
