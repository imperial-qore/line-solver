/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * `matlab/examples/basic/wfnet/`: seven workflow nets (WF-nets) on
 * `line/api/wfn/workflow_net.h`.
 *
 * Each script builds the net with `add_place`, `add_transition` and `add_arc`,
 * checks its soundness, and then either analyses one case exactly
 * (`get_cycle_time_analysis`) or compiles the net with `to_network` and reads
 * case metrics back with `get_case_metrics`. The closed forms the reference
 * asserts are asserted here as well, so a twin that drifts fails loudly.
 *
 * The PNML round trip writes into a private temporary directory rather than the
 * working directory, since an example must not leave files behind.
 */

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "examples_common.h"
#include "line/api/wfn/workflow_net.h"
#include "line/solvers/solver.h"
#include "line/util/error.h"
#include "line/util/tempdir.h"

namespace line {
namespace examples {

namespace {

using wfn::CaseMetrics;
using wfn::CycleTimeAnalysis;
using wfn::SoundnessReport;
using wfn::WorkflowNet;

const double kInf = std::numeric_limits<double>::infinity();

/** The reference's `assert`: an example that disagrees with its closed form stops. */
void expect(bool ok, const std::string& what) {
    if (!ok) throw std::runtime_error("wfnet example: " + what);
}

void add_arcs(WorkflowNet& net, std::initializer_list<std::pair<const char*, const char*>> arcs) {
    for (const auto& a : arcs) net.add_arc(a.first, a.second);
}

void print_firings(const CycleTimeAnalysis& an) {
    std::printf("%-12s %16s\n", "Transition", "ExpectedFirings");
    for (std::size_t t = 0; t < an.firings.Transition.size(); ++t)
        std::printf("%-12s %16.6f\n", an.firings.Transition[t].c_str(), an.firings.ExpectedFirings[t]);
}

void print_place_time(const CycleTimeAnalysis& an) {
    std::printf("%-12s %18s\n", "Place", "ExpectedTokenTime");
    for (std::size_t p = 0; p < an.place_time.Place.size(); ++p)
        std::printf("%-12s %18.6f\n", an.place_time.Place[p].c_str(), an.place_time.ExpectedTokenTime[p]);
}

void print_tasks(const CaseMetrics& m) {
    std::printf("%-12s %12s\n", "Task", "RespT");
    for (std::size_t t = 0; t < m.tasks.Task.size(); ++t)
        std::printf("%-12s %12.6f\n", m.tasks.Task[t].c_str(), m.tasks.RespT[t]);
}

void print_resources(const CaseMetrics& m) {
    std::printf("%-12s %8s %12s\n", "Resource", "Servers", "Utilization");
    for (std::size_t r = 0; r < m.resources.Resource.size(); ++r)
        std::printf("%-12s %8g %12.6f\n", m.resources.Resource[r].c_str(), m.resources.Servers[r],
                    m.resources.Utilization[r]);
}

/**
 * Serial workflow net: i -> Task1 -> p1 -> Task2 -> p2 -> Task3 -> o. One case
 * without contention takes Task1 + Task2 + Task3, a hypoexponential law of mean
 * 1/1 + 1/0.5 + 1.5 = 4.5, which get_cycle_time returns exactly.
 */
void wfnet_serial() {
    WorkflowNet net("serial");
    for (const char* p : {"i", "p1", "p2", "o"}) net.add_place(p);
    net.add_transition("Task1", Exp(1.0));
    net.add_transition("Task2", Exp(0.5));
    net.add_transition("Task3", Erlang::fit_mean_and_order(1.5, 3));
    add_arcs(net, {{"i", "Task1"}, {"Task1", "p1"}, {"p1", "Task2"}, {"Task2", "p2"}, {"p2", "Task3"},
                   {"Task3", "o"}});

    const SoundnessReport report = net.check_soundness();
    std::printf("Soundness: %s\n", WorkflowNet::format_report(report).c_str());
    expect(report.sound, "the serial net is sound");

    const CycleTimeAnalysis an = net.get_cycle_time_analysis();
    std::printf("Cycle time: mean %.4f, SCV %.4f, median %.4f, 95th percentile %.4f\n", an.mean, an.scv,
                an.percentile(0.5), an.percentile(0.95));
    expect(std::abs(an.mean - 4.5) < 1e-10, "mean cycle time 4.5");
    expect(std::abs(an.variance - (1 + 4 + 1.5 * 1.5 / 3)) < 1e-10, "variance 1 + 4 + 1.5^2/3");
    print_place_time(an);

    workflow::Workflow<double> wf = net.to_workflow();
    expect(std::abs(wf.to_ph().mean - an.mean) < 1e-8, "to_workflow keeps the cycle time");
}

/**
 * AND and XOR blocks: ReviewA ~ Exp(1) and ReviewB ~ Exp(2) in parallel, then
 * FastTrack ~ Exp(4) w.p. 3/4 or SlowTrack ~ Exp(0.5) w.p. 1/4, set by the
 * weights of the immediate transitions toFast and toSlow. The mean cycle time
 * is E[max(A,B)] + 3/4 * 1/4 + 1/4 * 2 with E[max(A,B)] = 1 + 1/2 - 1/3.
 */
void wfnet_and_xor() {
    WorkflowNet net("and_xor");
    for (const char* p : {"i", "a", "b", "a2", "b2", "c", "f", "s", "o"}) net.add_place(p);
    net.add_transition("split", Immediate());
    net.add_transition("ReviewA", Exp(1));
    net.add_transition("ReviewB", Exp(2));
    net.add_transition("join", Immediate());
    net.add_transition("toFast", Immediate(), kInf, 1, 3);
    net.add_transition("toSlow", Immediate(), kInf, 1, 1);
    net.add_transition("FastTrack", Exp(4));
    net.add_transition("SlowTrack", Exp(0.5));
    add_arcs(net, {{"i", "split"},      {"split", "a"},     {"split", "b"},      {"a", "ReviewA"},
                   {"ReviewA", "a2"},   {"b", "ReviewB"},   {"ReviewB", "b2"},   {"a2", "join"},
                   {"b2", "join"},      {"join", "c"},      {"c", "toFast"},     {"c", "toSlow"},
                   {"toFast", "f"},     {"toSlow", "s"},    {"f", "FastTrack"},  {"s", "SlowTrack"},
                   {"FastTrack", "o"},  {"SlowTrack", "o"}});
    const double exact = (1 + 1.0 / 2 - 1.0 / 3) + 3.0 / 4 * 1.0 / 4 + 1.0 / 4 * 2;

    const CycleTimeAnalysis an = net.get_cycle_time_analysis();
    std::printf("Exact single-case cycle time: %.6f (closed form %.6f)\n", an.mean, exact);
    expect(std::abs(an.mean - exact) < 1e-10, "and/xor closed form");
    print_firings(an);

    expect(net.is_block_structured(), "the and/xor net is block-structured");
    workflow::Workflow<double> wf = net.to_workflow();
    std::printf("Workflow.toPH mean: %.6f\n", wf.to_ph().mean);

    // an open stream of cases; every task is an infinite server, so the cycle time does not depend on the rate
    net.set_arrival_process("poisson", 0.2);
    std::shared_ptr<Network> model = net.to_network("forkjoin");
    SolverMVA solver(*model, SolverOptions().set_verbose(false));
    const CaseMetrics metrics = net.get_case_metrics(solver);
    std::printf("Fork-join network, MVA: cycle time %.6f, WIP %.6f\n", metrics.cycle_time, metrics.wip);
    print_tasks(metrics);
}

/**
 * A sound net that is not block-structured: A enables C and D, B enables only
 * D, so D waits for A and B while C waits only for A. to_workflow refuses it;
 * get_cycle_time analyses it exactly (23/8 for four Exp(1)) and the SPN target
 * simulates it.
 */
void wfnet_nonsp_sound() {
    WorkflowNet net("nonsp");
    for (const char* p : {"i", "pa", "pb", "ac", "ad", "bd", "pc", "pd", "o"}) net.add_place(p);
    net.add_transition("split", Immediate());
    for (const char* t : {"A", "B", "C", "D"}) net.add_transition(t, Exp(1));
    net.add_transition("join", Immediate());
    add_arcs(net, {{"i", "split"}, {"split", "pa"}, {"split", "pb"}, {"pa", "A"},    {"A", "ac"},
                   {"A", "ad"},    {"pb", "B"},     {"B", "bd"},     {"ac", "C"},    {"C", "pc"},
                   {"ad", "D"},    {"bd", "D"},     {"D", "pd"},     {"pc", "join"}, {"pd", "join"},
                   {"join", "o"}});
    expect(net.check_soundness().sound, "the N-shaped net is sound");
    expect(!net.is_block_structured(), "the N-shaped net is not block-structured");
    try {
        net.to_workflow();
        throw std::runtime_error("wfnet example: to_workflow should refuse a net that is not block-structured");
    } catch (const Error& err) {
        expect(err.id() == "LINE:unsupported:Structure", "to_workflow refuses with Structure");
        std::printf("toWorkflow refused: %s\n", err.what());
    }
    const CycleTimeAnalysis an = net.get_cycle_time_analysis();
    std::printf("Exact cycle time: %.6f (%zu tangible states)\n", an.mean, an.num_states);
    expect(std::abs(an.mean - 23.0 / 8) < 1e-10, "E[max(A + C, max(A,B) + D)] = 23/8");

    // one case at a time through the SPN, simulated: k/X by Little's law
    net.set_closed_cases(1);
    std::shared_ptr<Network> model = net.to_network("spn");
    SolverSSA solver(*model, SolverOptions().set_seed(23000).set_samples(200000).set_verbose(false));
    const CaseMetrics metrics = net.get_case_metrics(solver);
    std::printf("SPN, SSA: cycle time %.4f\n", metrics.cycle_time);
}

/** Unsound nets: an AND-split closed by an XOR-join, an XOR-split closed by an AND-join, and an unbounded net. */
void wfnet_unsound() {
    {
        WorkflowNet net("and_then_xor");
        for (const char* p : {"i", "a", "b", "o"}) net.add_place(p);
        net.add_transition("split", Exp(1));
        net.add_transition("X", Exp(1));
        net.add_transition("Y", Exp(2));
        add_arcs(net, {{"i", "split"}, {"split", "a"}, {"split", "b"}, {"a", "X"}, {"b", "Y"}, {"X", "o"},
                       {"Y", "o"}});
        const SoundnessReport report = net.check_soundness();
        std::printf("%s: %s\n", net.name().c_str(), WorkflowNet::format_report(report).c_str());
        expect(!report.sound && !report.improper_completion.empty(), "improper completion");
        try {
            net.get_cycle_time();
            throw std::runtime_error("wfnet example: get_cycle_time should refuse an unsound net");
        } catch (const Error& err) {
            expect(err.id() == "LINE:unsupported:Structure", "get_cycle_time refuses with Structure");
        }
    }
    {
        WorkflowNet net("xor_then_and");
        for (const char* p : {"i", "a", "b", "o"}) net.add_place(p);
        net.add_transition("X", Exp(1));
        net.add_transition("Y", Exp(2));
        net.add_transition("join", Exp(1));
        add_arcs(net, {{"i", "X"}, {"i", "Y"}, {"X", "a"}, {"Y", "b"}, {"a", "join"}, {"b", "join"},
                       {"join", "o"}});
        const SoundnessReport report = net.check_soundness();
        std::printf("%s: %s\n", net.name().c_str(), WorkflowNet::format_report(report).c_str());
        expect(!report.sound && report.deadlocks.size() == 2, "two deadlocks");
        expect(report.dead_transitions == std::vector<std::string>{"join"}, "join is dead");
    }
    {
        WorkflowNet net("unbounded");
        for (const char* p : {"i", "p", "q", "o"}) net.add_place(p);
        for (const char* t : {"start", "spawn", "finish", "collect"}) net.add_transition(t, Exp(1));
        add_arcs(net, {{"i", "start"}, {"start", "p"}, {"p", "spawn"}, {"spawn", "p"}, {"spawn", "q"},
                       {"p", "finish"}, {"finish", "o"}, {"q", "collect"}, {"collect", "o"}});
        const SoundnessReport report = net.check_soundness();
        std::printf("%s: %s\n", net.name().c_str(), WorkflowNet::format_report(report).c_str());
        expect(!report.sound && report.unbounded, "unbounded");
    }
}

/**
 * Tasks sharing a resource: Intake ~ Exp(4) and Approval ~ Exp(4) in sequence,
 * both served by one clerk, under a Poisson stream of rate 1. The clerk is an
 * M/M/1 queue with load 0.5, so each visit takes 0.5 and the cycle time is 1.
 */
void wfnet_resource() {
    WorkflowNet net("clerk");
    for (const char* p : {"i", "p", "o"}) net.add_place(p);
    net.add_transition("Intake", Exp(4));
    net.add_transition("Approval", Exp(4));
    add_arcs(net, {{"i", "Intake"}, {"Intake", "p"}, {"p", "Approval"}, {"Approval", "o"}});
    net.set_resource("Intake", "Clerk", 1);
    net.set_resource("Approval", "Clerk");
    net.set_arrival_process("poisson", 1);

    const wfn::ResourceLoads loads = net.get_resource_loads();
    std::printf("%-12s %8s %14s %8s %7s\n", "Resource", "Servers", "DemandPerCase", "Load", "Stable");
    for (std::size_t j = 0; j < loads.size(); ++j)
        std::printf("%-12s %8g %14.6f %8.4f %7s\n", loads.Resource[j].c_str(), loads.Servers[j],
                    loads.DemandPerCase[j], loads.Load[j], loads.Stable[j] ? "true" : "false");
    expect(std::abs(loads.Load[0] - 0.5) < 1e-12, "clerk load 0.5");

    // fork-join target: the clerk is a Queue, the two tasks are two classes
    std::shared_ptr<Network> model = net.to_network("forkjoin");
    SolverMVA mva(*model, SolverOptions().set_verbose(false));
    CaseMetrics metrics = net.get_case_metrics(mva);
    std::printf("Fork-join network, MVA: cycle time %.6f\n", metrics.cycle_time);
    print_resources(metrics);
    expect(std::abs(metrics.cycle_time - 1) < 1e-8, "M/M/1 cycle time 1");

    // SPN target: a waiting Intake and Approval take the free clerk with equal probability, not FCFS
    model = net.to_network("spn");
    SolverSSA ssa(*model, SolverOptions().set_seed(23000).set_samples(300000).set_verbose(false));
    metrics = net.get_case_metrics(ssa);
    std::printf("SPN, SSA: cycle time %.4f, clerk utilisation %.4f\n", metrics.cycle_time,
                metrics.resources.Utilization[0]);
}

/**
 * A fixed number of concurrent cases: three cases circulate through a serial
 * net whose two tasks share one clerk. A single FCFS server of total demand 1.5
 * is always busy with 3 cases, so X = 1/1.5 and the cycle time is 4.5.
 */
void wfnet_closed() {
    WorkflowNet net("closed");
    for (const char* p : {"i", "p", "o"}) net.add_place(p);
    net.add_transition("Intake", Exp(2));
    net.add_transition("Approval", Exp(1));
    add_arcs(net, {{"i", "Intake"}, {"Intake", "p"}, {"p", "Approval"}, {"Approval", "o"}});
    net.set_resource("Intake", "Clerk", 1);
    net.set_resource("Approval", "Clerk");
    net.set_closed_cases(3);

    const SoundnessReport report = net.check_soundness(3);
    std::printf("Soundness: %s\n", WorkflowNet::format_report(report).c_str());
    expect(report.sound, "the closed net is 3-sound");

    std::shared_ptr<Network> model = net.to_network("forkjoin");
    SolverMVA mva(*model, SolverOptions().set_verbose(false));
    CaseMetrics metrics = net.get_case_metrics(mva);
    std::printf("Fork-join network, MVA: throughput %.6f, cycle time %.6f\n", metrics.throughput,
                metrics.cycle_time);
    expect(std::abs(metrics.throughput - 1 / 1.5) < 1e-8, "throughput 1/1.5");
    expect(std::abs(metrics.cycle_time - 3 * 1.5) < 1e-8, "cycle time 4.5");

    model = net.to_network("spn");
    SolverSSA ssa(*model, SolverOptions().set_seed(23000).set_samples(200000).set_verbose(false));
    metrics = net.get_case_metrics(ssa);
    std::printf("SPN, SSA: throughput %.4f, cycle time %.4f\n", metrics.throughput, metrics.cycle_time);
}

/** PNML round trip: save_pnml writes the net with its timing; from_pnml reads it back and finds i and o. */
void wfnet_pnml() {
    WorkflowNet net("pnml_demo");
    for (const char* p : {"i", "a", "b", "a2", "b2", "o"}) net.add_place(p);
    net.add_transition("split", Exp(10));
    net.add_transition("X", Exp(1));
    net.add_transition("Y", Exp(2));
    net.add_transition("join", Exp(10));
    add_arcs(net, {{"i", "split"}, {"split", "a"}, {"split", "b"}, {"a", "X"}, {"X", "a2"}, {"b", "Y"},
                   {"Y", "b2"}, {"a2", "join"}, {"b2", "join"}, {"join", "o"}});

    const util::TempDir dir("wfnet_pnml");
    const std::string fname = dir.file("pnml_demo.pnml");
    net.save_pnml(fname);
    WorkflowNet net2 = WorkflowNet::from_pnml(fname);
    std::printf("Places: %zu -> %zu, transitions: %zu -> %zu, source %s, sink %s\n", net.num_places(),
                net2.num_places(), net.num_transitions(), net2.num_transitions(),
                net2.source_place()->name().c_str(), net2.sink_place()->name().c_str());
    expect(net2.source_place()->name() == "i" && net2.sink_place()->name() == "o", "source i and sink o");
    // 0.1 + E[max(Exp(1), Exp(2))] + 0.1
    const double mean = net.get_cycle_time().mean;
    expect(std::abs(mean - (0.2 + 1 + 1.0 / 2 - 1.0 / 3)) < 1e-10, "pnml_demo closed form");
    expect(std::abs(net2.get_cycle_time().mean - mean) < 1e-10, "the round trip keeps the timing");
}

}  // namespace

LINE_EXAMPLE("basic/wfnet", wfnet_serial);
LINE_EXAMPLE("basic/wfnet", wfnet_and_xor);
LINE_EXAMPLE("basic/wfnet", wfnet_nonsp_sound);
LINE_EXAMPLE("basic/wfnet", wfnet_unsound);
LINE_EXAMPLE("basic/wfnet", wfnet_resource);
LINE_EXAMPLE("basic/wfnet", wfnet_closed);
LINE_EXAMPLE("basic/wfnet", wfnet_pnml);

}  // namespace examples
}  // namespace line
