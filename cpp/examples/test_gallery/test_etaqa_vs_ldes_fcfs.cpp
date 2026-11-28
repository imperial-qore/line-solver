/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * `matlab/examples/test_gallery/test_etaqa_vs_ldes_fcfs.m`: the ETAQA FCFS
 * departure process of MAM `dec.mmap`, set against `dec.source`, MVA and an
 * LDES simulation, on an Erl(5)/Erl(2)/1 -> Erl(3)/1 FCFS tandem.
 *
 * The four solvers go through the facade's `avg_table()` (`line::AvgTable`,
 * not the examples' own `AvgTable` of example_util.h), and the three sections
 * print only the rows whose station name contains "Queue", exactly as the
 * reference filters `T_mva.Station`.
 */

#include <cstdio>
#include <string>

#include "examples_common.h"
#include "line/solvers/solver.h"

namespace line {
namespace examples {

namespace {

/** The facade's table; `examples::AvgTable` (example_util.h) is another type. */
typedef ::line::AvgTable FacadeTable;

/** One section: a row per Queue station, LDES / MVA / dec.source / dec.mmap. */
void print_etaqa_section(const char* title, const FacadeTable& ldes, const FacadeTable& mva,
                         const FacadeTable& src, const FacadeTable& mmap,
                         std::vector<double> FacadeTable::*col) {
    std::printf("--- %s ---\n", title);
    for (std::size_t i = 0; i < mva.Station.size(); ++i) {
        if (mva.Station[i].find("Queue") == std::string::npos) continue;
        std::printf("%-10s %10.4f %10.4f %10.4f %10.4f\n", mva.Station[i].c_str(),
                    (ldes.*col)[i], (mva.*col)[i], (src.*col)[i], (mmap.*col)[i]);
    }
}

}  // namespace

void test_etaqa_vs_ldes_fcfs() {
    Net model("ETAQA-FCFS-Tandem");

    Source source(model, "Source");
    Queue queue1(model, "Queue1", SchedStrategy::FCFS);
    Queue queue2(model, "Queue2", SchedStrategy::FCFS);
    Sink sink(model, "Sink");

    OpenClass oclass(model, "Class1", 0);
    source.set_arrival(oclass, Erlang::fit_mean_and_order(2.0, 5));    // mean=2, SCV=0.2
    queue1.set_service(oclass, Erlang::fit_mean_and_order(0.8, 2));    // rho1=0.4
    queue2.set_service(oclass, Erlang::fit_mean_and_order(1.2, 3));    // rho2=0.6

    // Network.serialRouting(source, queue1, queue2, sink)
    Routing P;
    P.set(oclass, oclass, source, queue1, 1.0);
    P.set(oclass, oclass, queue1, queue2, 1.0);
    P.set(oclass, oclass, queue2, sink, 1.0);
    model.link(P);

    const FacadeTable t_mmap = SolverMAM(model, "dec.mmap").avg_table();
    const FacadeTable t_src = SolverMAM(model, "dec.source").avg_table();
    const FacadeTable t_mva = SolverMVA(model).avg_table();
    const FacadeTable t_ldes =
        SolverLDES(model, SolverOptions().set_seed(23000).set_samples(500000)).avg_table();

    std::printf("\n=== ETAQA FCFS: MAM vs LDES ===\n");
    std::printf("%-10s %10s %10s %10s %10s\n", "Station", "LDES", "MVA", "dec.source", "dec.mmap");
    print_etaqa_section("Queue Lengths", t_ldes, t_mva, t_src, t_mmap, &FacadeTable::QLen);
    print_etaqa_section("Response Times", t_ldes, t_mva, t_src, t_mmap, &FacadeTable::RespT);
    print_etaqa_section("Utilizations", t_ldes, t_mva, t_src, t_mmap, &FacadeTable::Util);
}
LINE_EXAMPLE("test_gallery", test_etaqa_vs_ldes_fcfs);

}  // namespace examples
}  // namespace line
