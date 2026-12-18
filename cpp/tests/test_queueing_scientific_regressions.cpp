#include <cmath>

#include "doctest.h"
#include "line/api/qsys/qsys_mginf.h"
#include "line/api/qsys/qsys_mmck.h"
#include "line/lang/distributions.h"
#include "line/lang/qn/nodes.h"
#include "line/solvers/solver.h"

using namespace line;

TEST_CASE("Many-server blocking and Poisson mass stay finite") {
    CHECK(qsys::qsys_mmck(135.0, 1.0, 150, 150).lossProbability ==
          doctest::Approx(0.01605872343477647).epsilon(1e-12));
    CHECK(qsys::qsys_mginf(200.0, 1.0, 200).pk == doctest::Approx(0.028197727685921).epsilon(1e-12));
}

TEST_CASE("MVA uses configured SJF branches and the delay service law") {
    Network model("mixture");
    Source source(model, "Source");
    Queue queue(model, "Queue", lang::SchedStrategy::SJF);
    Sink sink(model, "Sink");
    OpenClass jobs(model, "C");
    source.set_arrival(jobs, Exp(0.8));
    queue.set_service(jobs, HyperExp(100.0 / 101.0, 1.0 / 0.9, 1.0 / 11.0));
    model.link(model.serial_routing({source, queue, sink}));
    SolverMVA sjf(model);
    CHECK(sjf.avg_table().get("RespT", "Queue", "C") == doctest::Approx(4.2496147519));

    Network delays("delay");
    Source arrival(delays, "Arrival");
    Delay delay(delays, "Delay");
    Sink exit(delays, "Exit");
    OpenClass customers(delays, "C");
    arrival.set_arrival(customers, Exp(0.8));
    delay.set_service(customers, Det(1.0));
    delays.link(delays.serial_routing({arrival, delay, exit}));
    SolverMVA mva(delays);
    const auto curves = mva.perct_respt({99, 99.9, 99.99});
    CHECK(curves.at(1).at(0).method == "service-law");
    CHECK(curves.at(1).at(0).t == std::vector<double>(3, 1.0));
}

TEST_CASE("CTMC measures the stationary mass at an artificial limit") {
    Network model("MM1");
    Source source(model, "Source");
    Queue queue(model, "Queue", lang::SchedStrategy::FCFS);
    Sink sink(model, "Sink");
    OpenClass jobs(model, "C");
    source.set_arrival(jobs, Exp(0.9));
    queue.set_service(jobs, Exp(1.0));
    model.link(model.serial_routing({source, queue, sink}));
    SolverCTMC solver(model, SolverOptions().set_cutoff(10));
    const auto& table = solver.avg_table();
    CHECK(table.truncation_cutoff.at(1).at(0) == 10);
    CHECK(table.boundary_mass == doctest::Approx(0.1 * std::pow(0.9,10) / (1 - std::pow(0.9,11))));
}
