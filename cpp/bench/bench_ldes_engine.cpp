/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * Wall-clock of the native LDES engine on M/M/1, for comparison against the
 * Java engine run on the SAME model and the SAME completion budget.
 *
 * The two engines do not share a random stream, so the comparison is of TIME
 * and of the estimate's distance from the closed form -- never of the numbers
 * against each other. Build with optimization: at -O0 the event loop is
 * several times slower and the comparison measures the flags, not the port.
 *
 *   g++ -std=c++17 -O2 -I cpp/include -I cpp/third_party \
 *       cpp/bench/bench_ldes_engine.cpp -o bench_ldes_engine
 *   ./bench_ldes_engine [samples] [lambda] [mu]
 */

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "line/lang/qn/network_builder.h"
#include "line/solvers/ldes/ldes_engine.h"

using namespace line;

int main(int argc, char** argv) {
    const std::size_t samples =
        (argc > 1) ? static_cast<std::size_t>(std::strtoull(argv[1], nullptr, 10)) : 100000000ULL;
    const double lambda = (argc > 2) ? std::atof(argv[2]) : 0.5;
    const double mu = (argc > 3) ? std::atof(argv[3]) : 1.0;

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

    ldes::LdesOptions o;
    o.samples = samples;
    o.seed = 23000;

    const auto t0 = std::chrono::steady_clock::now();
    const ldes::LdesResult r = ldes::ldes_engine_solve(m.get_struct(), o);
    const auto t1 = std::chrono::steady_clock::now();
    const double secs = std::chrono::duration<double>(t1 - t0).count();

    const double rho = lambda / mu;
    std::printf("engine   native (C++)\n");
    std::printf("samples  %llu\n", static_cast<unsigned long long>(samples));
    std::printf("lambda   %g\nmu       %g\nrho      %g\n", lambda, mu, rho);
    std::printf("QLen     %.6f   (exact %.6f)\n", r.QN(1, 0), rho / (1.0 - rho));
    std::printf("RespT    %.6f   (exact %.6f)\n", r.RN(1, 0), 1.0 / (mu - lambda));
    std::printf("Util     %.6f   (exact %.6f)\n", r.UN(1, 0), rho);
    std::printf("Tput     %.6f   (exact %.6f)\n", r.TN(1, 0), lambda);
    std::printf("seconds  %.3f\n", secs);
    std::printf("compl/s  %.3g\n", static_cast<double>(samples) / secs);
    return 0;
}
