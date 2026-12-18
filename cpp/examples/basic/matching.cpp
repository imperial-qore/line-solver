/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * `matlab/examples/basic/matching`: the Matching node, the FCFM stochastic
 * matching model of Comte (2022).
 *
 * Each entry is its reference script's model, with the same solvers. NC gives
 * the exact product form (no patience); CTMC and SSA solve the ordered-word
 * chain, which also covers reneging but needs a finite capacity.
 */

#include <cstddef>
#include <string>
#include <vector>

#include "example_util.h"
#include "examples_common.h"
#include "line/solvers/ctmc/solver_ctmc_analyzer.h"
#include "line/solvers/nc/solver_nc_runner.h"
#include "line/solvers/ssa/ssa_dispatch.h"

namespace line {
namespace examples {

namespace {

/** Source -> Matching -> Sink for every class, the routing of all four scripts. */
void link_serial(Net& m, Source& source, Matching& match, Sink& sink, const std::vector<OpenClass*>& cls) {
    Routing P;
    for (OpenClass* c : cls) {
        P.set(*c, *c, source, match, 1.0);
        P.set(*c, *c, match, sink, 1.0);
    }
    m.link(P);
}

}  // namespace

/** K3, lambda = 1 for every class: every class waits 0.5 jobs on average. */
void matching_k3() {
    Net m("K3matching");
    Source source(m, "Source");
    Matching match(m, "Match");
    Sink sink(m, "Sink");
    OpenClass c1(m, "C1"), c2(m, "C2"), c3(m, "C3");
    for (OpenClass* c : {&c1, &c2, &c3}) source.set_arrival(*c, Exp(1.0));
    match.set_compatibility(c1, c2);
    match.set_compatibility(c1, c3);
    match.set_compatibility(c2, c3);
    link_serial(m, source, match, sink, {&c1, &c2, &c3});
    const Sn& sn = m.get_struct();
    section("NC");
    print_avg(sn, nc::solver_nc_run_analyzer(sn, nc::NcSolverOptions()));
}

/** The five-cycle C5, lambda = 1: Z = 16 and 0.75 jobs per class. */
void matching_c5() {
    Net m("C5matching");
    Source source(m, "Source");
    Matching match(m, "Match");
    Sink sink(m, "Sink");
    std::vector<OpenClass> cls;
    cls.reserve(5);
    for (std::size_t i = 1; i <= 5; ++i) cls.emplace_back(m, "C" + std::to_string(i));
    std::vector<OpenClass*> ptr;
    for (OpenClass& c : cls) {
        source.set_arrival(c, Exp(1.0));
        ptr.push_back(&c);
    }
    for (std::size_t i = 0; i < 5; ++i) match.set_compatibility(cls[i], cls[(i + 1) % 5]);
    link_serial(m, source, match, sink, ptr);
    const Sn& sn = m.get_struct();
    section("NC");
    print_avg(sn, nc::solver_nc_run_analyzer(sn, nc::NcSolverOptions()));
}

/** The paw graph of Comte (2022, Fig. 1): Z = 6; then the same model with cap 3. */
void matching_paw_comte() {
    const double alpha[4] = {0.25, 0.25, 0.375, 0.125};
    Net m("PawMatching");
    Source source(m, "Source");
    Matching match(m, "Match");
    Sink sink(m, "Sink");
    OpenClass c1(m, "C1"), c2(m, "C2"), c3(m, "C3"), c4(m, "C4");
    const std::vector<OpenClass*> cls = {&c1, &c2, &c3, &c4};
    for (std::size_t i = 0; i < 4; ++i) source.set_arrival(*cls[i], Exp(alpha[i]));
    match.set_compatibility(Matrix<double>{{0, 1, 1, 0}, {1, 0, 1, 0}, {1, 1, 0, 1}, {0, 0, 1, 0}});
    link_serial(m, source, match, sink, cls);
    {
        const Sn& sn = m.get_struct();
        section("NC");
        print_avg(sn, nc::solver_nc_run_analyzer(sn, nc::NcSolverOptions()));
    }
    match.set_capacity(3);
    const Sn& sn = m.get_struct();
    section("NC, cap 3");
    print_avg(sn, nc::solver_nc_run_analyzer(sn, nc::NcSolverOptions()));
}

/** K3 with reneging and cap 10: C1 Erlang-2 patience of mean 2, C2 and C3 Exp(0.5). */
void matching_k3_reneging() {
    Net m("K3reneging");
    Source source(m, "Source");
    Matching match(m, "Match");
    Sink sink(m, "Sink");
    OpenClass c1(m, "C1"), c2(m, "C2"), c3(m, "C3");
    for (OpenClass* c : {&c1, &c2, &c3}) source.set_arrival(*c, Exp(1.0));
    match.set_compatibility(Matrix<double>{{0, 1, 1}, {1, 0, 1}, {1, 1, 0}});
    match.set_capacity(10);
    match.set_patience(c1, Erlang::fit_mean_and_order(2.0, 2));
    match.set_patience(c2, Exp(0.5));
    match.set_patience(c3, Exp(0.5));
    link_serial(m, source, match, sink, {&c1, &c2, &c3});
    const Sn& sn = m.get_struct();
    section("CTMC");
    print_avg(sn, ctmc::solver_ctmc_run_analyzer(sn, ctmc::CtmcOptions()));
    section("SSA");
    ssa::SsaOptions sopt;
    sopt.seed = 23000;
    sopt.samples = 50000;
    print_avg_sim(sn, ssa::solver_ssa(sn, sopt));
}

LINE_EXAMPLE("basic/matching", matching_k3);
LINE_EXAMPLE("basic/matching", matching_c5);
LINE_EXAMPLE("basic/matching", matching_paw_comte);
LINE_EXAMPLE("basic/matching", matching_k3_reneging);

}  // namespace examples
}  // namespace line
