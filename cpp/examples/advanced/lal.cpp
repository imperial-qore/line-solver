/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * `python/examples/advanced/lal/`: the LINE Agent Language (LAL), finite
 * agents composed by labelled synchronisation and solved as one CTMC.
 *
 *  - `handshake`: the `handshake.lal` text parsed and compiled, its reachable
 *    class solved directly (throughput 1.2, probabilities 0.6 / 0.4).
 *  - `atomic_transfer`: four agents change in one timed event.
 *  - `fork_join`: one closed job forks into two exponential branches and joins
 *    again (throughput 1/(1 + 1/2 + 1/3 - 1/5) = 0.61224).
 *  - `ag_solver_comparison`: the AG methods against the exact CTMC and seeded
 *    serial / next-reaction simulation. The SSA columns are NOT the Python
 *    numbers: this engine draws from std::mt19937_64 where Python draws from
 *    numpy's PCG64, so the two agree in distribution only.
 */

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

#include "example_util.h"
#include "examples_common.h"
#include "line/api/mc/ctmc_solve.h"
#include "line/lang/lal/builder.h"
#include "line/lang/lal/solver_ag.h"
#include "line/lang/lal/solvers.h"
#include "line/lang/qn/network_builder.h"
#include "line/solvers/ctmc/solver_ctmc_analyzer.h"

namespace line {
namespace examples {

namespace {

const char* const kLalHandshake = R"(# A producer sends work to a server; the server releases it after service.
param lambda = 2;
param mu = 3;
agent Producer {
    state ready, waiting;
    initial ready;
    ready: (send, rate = lambda) -> waiting;
    waiting: (done, passive) -> ready;
}
agent Server {
    state idle, busy;
    initial idle;
    idle: (receive, passive) -> busy;
    busy: (complete, rate = mu) -> idle;
}
system {
    synchronize Producer.send -> Server.receive;
    synchronize Server.complete -> Producer.done;
}
)";

std::string lal_tuple(const std::vector<std::string>& names) {
    std::string s = "(";
    for (std::size_t i = 0; i < names.size(); ++i) s += (i ? ", " : "") + names[i];
    return s + ")";
}

void lal_print_tables(const lal::StateTable& st, const lal::ActionTable& at) {
    std::printf("%-14s %-10s %12s\n", "Agent", "State", "Probability");
    for (const lal::StateRow& r : st.rows)
        std::printf("%-14s %-10s %12.6f\n", r.agent.c_str(), r.state.c_str(), r.probability);
    std::printf("%-22s %12s\n", "Action", "Throughput");
    for (const lal::ActionRow& r : at.rows) std::printf("%-22s %12.6f\n", r.action.c_str(), r.throughput);
}

lal::Composition lal_atomic_transfer_model(double rate = 2) {
    lal::Agent first("First", {"full", "empty"}, "full");
    first.active("full", "move", rate, "empty");
    lal::Agent second("Second", {"full", "empty"}, "full");
    second.passive("full", "take", "empty");
    lal::Agent left("Left", {"empty", "full"}, "empty");
    left.passive("empty", "put", "full");
    lal::Agent right("Right", {"empty", "full"}, "empty");
    right.passive("empty", "put", "full");
    lal::Composition model{first, second, left, right};
    model.synchronize(first.action("move"), {second.action("take"), left.action("put"), right.action("put")});
    return model;
}

lal::Composition lal_fork_join_model(double delay_rate = 1, double branch1_rate = 2, double branch2_rate = 3) {
    // The coordinator combines the delay and join state, so the last branch
    // completion returns the job to the delay without an immediate transition.
    lal::Agent coordinator("Coordinator", {"delay", "both", "wait1", "wait2"}, "delay");
    coordinator.active("delay", "fork", delay_rate, "both");
    coordinator.passive("both", "done1", "wait2");
    coordinator.passive("wait1", "done1", "delay");
    coordinator.passive("both", "done2", "wait1");
    coordinator.passive("wait2", "done2", "delay");
    lal::Agent branch1("Branch1", {"idle", "busy"}, "idle");
    branch1.passive("idle", "start", "busy");
    branch1.active("busy", "finish", branch1_rate, "idle");
    lal::Agent branch2("Branch2", {"idle", "busy"}, "idle");
    branch2.passive("idle", "start", "busy");
    branch2.active("busy", "finish", branch2_rate, "idle");
    lal::Composition model{coordinator, branch1, branch2};
    model.synchronize(coordinator.action("fork"), {branch1.action("start"), branch2.action("start")});
    model.synchronize(branch1.action("finish"), coordinator.action("done1"));
    model.synchronize(branch2.action("finish"), coordinator.action("done2"));
    return model;
}

lal::Composition lal_certified_model() {
    lal::Agent a("A", {"a", "b"}, "a");
    a.active("a", "local", 1, "b").active("b", "local", 1, "a");
    a.active("a", "send", 2, "b").active("b", "send", 2, "a");
    lal::Agent b("B", {"x", "y"}, "x");
    b.active("x", "local", 3, "y").active("y", "local", 3, "x");
    b.passive("x", "receive", "y").passive("y", "receive", "x");
    lal::Composition model{a, b};
    model.synchronize(a.action("send"), b.action("receive"));
    return model;
}

lal::Composition lal_blocking_model() {
    lal::Agent producer("Producer", {"ready", "waiting"}, "ready");
    producer.active("ready", "send", 2, "waiting");
    producer.passive("waiting", "done", "ready");
    lal::Agent server("Server", {"idle", "busy"}, "idle");
    server.passive("idle", "receive", "busy");
    server.active("busy", "complete", 3, "idle");
    lal::Composition model{producer, server};
    model.synchronize(producer.action("send"), server.action("receive"));
    model.synchronize(server.action("complete"), producer.action("done"));
    return model;
}

/** Two-phase MMAP agent declared action by action: `_phase` for the off-diagonal of D0, one marked action. */
lal::Agent lal_mmap_agent(const std::string& name, const Matrix<double>& d0, const Matrix<double>& mark) {
    lal::Agent agent(name, {"phase_0", "phase_1"}, "phase_0");
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            if (i != j && d0(i, j) > 0)
                agent.active("phase_" + std::to_string(i), "_phase", d0(i, j), "phase_" + std::to_string(j));
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            if (mark(i, j) > 0)
                agent.active("phase_" + std::to_string(i), "mark", mark(i, j), "phase_" + std::to_string(j));
    return agent;
}

lal::Composition lal_minimum_model() {
    const lal::Agent a = lal_mmap_agent("A", Matrix<double>{{-4., 1.}, {2., -6.}}, Matrix<double>{{0., 3.}, {4., 0.}});
    const lal::Agent b = lal_mmap_agent("B", Matrix<double>{{-4., 2.}, {1., -4.}}, Matrix<double>{{0., 2.}, {3., 0.}});
    lal::Composition model{a, b};
    model.synchronize_min({a.action("mark"), b.action("mark")});
    return model;
}

void lal_compare(const std::string& title, const lal::Composition& model, const std::string& method) {
    lal::AGOptions ao;
    ao.method = method;
    ao.tol = 1e-10;
    lal::SSAOptions so;
    so.events = 30000;
    so.seed = 42;
    so.warmupfrac = .1;
    lal::SSAOptions serial = so, nrm = so;
    serial.method = "serial";
    nrm.method = "nrm";
    lal::SolverCTMC ctmc(model);
    lal::SolverAG ag(model, ao);
    lal::SolverSSA ssa_serial(model, serial), ssa_nrm(model, nrm);
    const lal::AGResult& r = ag.getAGResult();
    std::printf("\n%s (AG %s, exact=%s)\n", title.c_str(), r.method.c_str(), r.exact ? "True" : "False");
    const lal::StateTable s0 = ctmc.getAvgTable(), s1 = ag.getAvgTable(), s2 = ssa_serial.getAvgTable(),
                          s3 = ssa_nrm.getAvgTable();
    std::printf("Agent-state probabilities:\n%-12s %-8s %10s %10s %10s %10s\n", "Agent", "State", "CTMC", "AG",
                "SSA serial", "SSA NRM");
    for (std::size_t i = 0; i < s0.rows.size(); ++i)
        std::printf("%-12s %-8s %10.6f %10.6f %10.6f %10.6f\n", s0.rows[i].agent.c_str(), s0.rows[i].state.c_str(),
                    s0.rows[i].probability, s1.rows[i].probability, s2.rows[i].probability, s3.rows[i].probability);
    const lal::ActionTable a0 = ctmc.getActTable(), a1 = ag.getActTable(), a2 = ssa_serial.getActTable(),
                           a3 = ssa_nrm.getActTable();
    std::printf("Action throughputs:\n%-20s %10s %10s %10s %10s\n", "Action", "CTMC", "AG", "SSA serial", "SSA NRM");
    for (const lal::ActionRow& row : a0.rows)
        std::printf("%-20s %10.6f %10.6f %10.6f %10.6f\n", row.action.c_str(), row.throughput,
                    a1.throughput(row.action), a2.throughput(row.action), a3.throughput(row.action));
}

}  // namespace

/** `handshake.py`: parse `handshake.lal` and solve its reachable class. */
void lal_handshake() {
    const lal::Compiled compiled = lal::compile_model(lal::parse(kLalHandshake));
    // The full product has unreachable states; solve the reachable two-state class.
    std::vector<std::size_t> reachable{compiled.initial};
    for (std::size_t k = 0; k < reachable.size(); ++k)
        for (std::size_t j = 0; j < compiled.generator.cols(); ++j)
            if (compiled.generator(reachable[k], j) > 0 &&
                std::find(reachable.begin(), reachable.end(), j) == reachable.end())
                reachable.push_back(j);
    Matrix<double> q(reachable.size(), reachable.size(), 0.0);
    for (std::size_t i = 0; i < reachable.size(); ++i)
        for (std::size_t j = 0; j < reachable.size(); ++j) q(i, j) = compiled.generator(reachable[i], reachable[j]);
    const std::vector<double> pi = mc::ctmc_solve(q);
    std::string names;
    for (std::size_t i = 0; i < reachable.size(); ++i)
        names += (i ? ", " : "") + lal_tuple(compiled.state_names(reachable[i]));
    std::printf("Reachable states: [%s]\n", names.c_str());
    print_matrix("Generator", q);
    print_vector("Stationary probabilities", pi);
    print_scalar("Throughput", pi[0] * 2.0);
}

/** `atomic_transfer.py`: two input and two output agents change in one timed event. */
void lal_atomic_transfer() {
    const lal::Composition model = lal_atomic_transfer_model();
    lal::SolverAG solver(model);
    const lal::AGResult& r = solver.getAGResult();
    lal_print_tables(r.state_table, r.action_table);
}

/** `fork_join.py`: one closed job forks into two branches and joins again. */
void lal_fork_join() {
    const lal::Composition model = lal_fork_join_model();
    lal::SolverAG solver(model);
    lal_print_tables(solver.getAvgTable(), solver.getActTable());
}

/** `ag_solver_comparison.py`: AG methods against CTMC and seeded serial/NRM SSA. */
void lal_ag_solver_comparison() {
    lal_compare("Certified active-passive", lal_certified_model(), "rcat");
    lal_compare("Blocking handshake", lal_blocking_model(), "meanfield");
    lal_compare("Minimum with phase changes", lal_minimum_model(), "meanfield");
}

/**
 * `mixed_network.py`: LINE Networks embedded in LAL compositions with hand
 * agents. A closed network alone reproduces SolverCTMC; a hand gate joins the
 * server departures; a hand MAP source injects the arrivals of an open queue
 * whose Source arrival is Disabled; a hand agent has an immediate branch.
 */
void lal_mixed_network() {
    using lang::EventType;
    // 1. a closed network, embedded alone
    qn::Network<double> net("closed");
    const std::size_t delay = net.add_delay("Think");
    const std::size_t queue = net.add_queue("Server", lang::SchedStrategy::FCFS);
    const std::size_t jobs = net.add_closed_class("Jobs", 3, delay);
    net.set_service(delay, jobs, Exp(1.0));
    net.set_service(queue, jobs, Exp(2.0));
    net.link(net.serial_routing({delay, queue}));
    ctmc::CtmcOptions ro;
    const ctmc::CtmcSolution<double> ref = ctmc::solver_ctmc_analyzer(net.get_struct(), ro);
    lal::Composition comp;
    comp.add(net);
    comp.setReward("QServer", [](const lal::StateView& v) { return v.jobs("closed", "Server"); });
    lal::SolverCTMC lal(comp);
    std::printf("Server DEP throughput: LAL %.10f, SolverCTMC %.10f\n",
                lal.getAvgAct(queue, EventType::DEP, jobs), ref.avg.TN(1, 0));
    const auto reward = lal.getAvgReward();
    std::printf("%s = %.10f\n", reward.second[0].c_str(), reward.first[0]);

    // 2. a hand gate on the server departures
    lal::Agent gate("Gate", {"open", "shut"}, "open");
    gate.passive("open", "pass", "open");
    gate.active("open", "close", 1.0, "shut");
    gate.active("shut", "reopen", 1.0, "open");
    lal::Composition gated;
    gated.add(net);
    gated.add(gate);
    gated.synchronize(gated.action(queue, EventType::DEP, jobs), std::vector<lal::ActionRef>{gate.action("pass")});
    lal::SolverCTMC gsolver(gated);
    std::printf("Gated Server DEP throughput: %.10f\n", gsolver.getAvgAct(queue, EventType::DEP, jobs));

    // 3. an open queue fed by a hand MAP source
    const Matrix<double> D0{{-3.0, 1.0}, {0.5, -2.5}};
    const Matrix<double> D1{{1.5, 0.5}, {1.0, 1.0}};
    qn::Network<double> onet("net");
    const std::size_t src = onet.add_source("Src");
    const std::size_t oq = onet.add_queue("Q", lang::SchedStrategy::FCFS);
    const std::size_t sink = onet.add_sink("Snk");
    const std::size_t ojobs = onet.add_open_class("Jobs");
    onet.set_arrival(src, ojobs, Disabled{});
    onet.set_service(oq, ojobs, Exp(4.0));
    onet.link(onet.serial_routing({src, oq, sink}));
    lal::Agent mapsrc("Src2", {"p0", "p1"}, "p0");
    const char* phases[2] = {"p0", "p1"};
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j) {
            if (i != j && D0(i, j) > 0) mapsrc.active(phases[i], "phase", D0(i, j), phases[j]);
            if (D1(i, j) > 0) mapsrc.active(phases[i], "arr", D1(i, j), phases[j]);
        }
    lal::AddOptions o;
    o.cutoff = 5;
    lal::Composition mixed{mapsrc};
    mixed.add(onet, o);
    mixed.synchronize(mapsrc.action("arr"), mixed.action(oq, EventType::ARV, ojobs));
    lal::SolverCTMC msolver(mixed);
    std::printf("Q departures %.10f, injected arrivals %.10f\n", msolver.getAvgAct(oq, EventType::DEP, ojobs),
                msolver.getAvgAct(mapsrc.action("arr")));

    // 4. an immediate branch
    lal::Agent agent("A", {"work", "choose", "a", "b"}, "work");
    agent.active("work", "done", 2.0, "choose");
    agent.immediate("choose", "left", "a", 1.0);
    agent.immediate("choose", "right", "b", 3.0);
    agent.active("a", "back", 1.0, "work");
    agent.active("b", "back2", 3.0, "work");
    const lal::Composition branch_model{agent};
    lal::SolverCTMC branch(branch_model);
    std::printf("A.done throughput %.10f (closed form %.10f)\n", branch.getAvgAct(std::string("A.done")),
                1.0 / (0.5 + 0.25 + 0.75 / 3.0));
}

LINE_EXAMPLE("advanced/lal", lal_handshake);
LINE_EXAMPLE("advanced/lal", lal_atomic_transfer);
LINE_EXAMPLE("advanced/lal", lal_fork_join);
LINE_EXAMPLE("advanced/lal", lal_ag_solver_comparison);
LINE_EXAMPLE("advanced/lal", lal_mixed_network);

}  // namespace examples
}  // namespace line
