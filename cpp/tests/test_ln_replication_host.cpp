/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * Replicated tasks on processors with fewer (or as many) replicas.
 *
 * BUG-111: lsn_max_multiplicity bounded a processor by the threads of ONE replica
 * of each task it hosts, so a task of replication 2 and multiplicity 1 on a
 * processor of multiplicity 2 left the processor at maxmult 1 and its utilisation
 * divided by 1 instead of 2.
 *
 * BUG-110: when a task has more replicas than its processor, the processor's
 * layer holds ALL the task's replicas in one class, so the rate read there is
 * already the total; scaling it by the replication again doubled the task's
 * throughput (30 where its caller drives 15), and a host layer with replica
 * stations routed the full probability to each of them.
 *
 * The model: C (REF, 2 users, think Exp(0.1)) calls B once; B serves Exp(0.03)
 * on PB. Values are those of the MATLAB and Python SolverLN; LDES measures
 * 15.07 / 0.2251 on the second case.
 */

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

#include "doctest.h"
#include "line/api/lqn/lsn_max_multiplicity.h"
#include "line/lang/lqn/lqn_reader.h"
#include "line/solvers/ln/solver_ln.h"

using namespace line;

namespace {

std::string model_xml(int brepl, int bmult, int prepl, int pmult) {
    char buf[2048];
    std::snprintf(buf, sizeof(buf),
                  "<?xml version=\"1.0\"?>\n"
                  "<lqn-model name=\"u\">\n"
                  " <processor name=\"PC\" scheduling=\"inf\">\n"
                  "  <task name=\"C\" scheduling=\"ref\" multiplicity=\"2\" think-time=\"0.1\">\n"
                  "   <entry name=\"ec\" type=\"NONE\"/>\n"
                  "   <task-activities>\n"
                  "    <activity name=\"ac\" host-demand-mean=\"0.0\" bound-to-entry=\"ec\">\n"
                  "     <synch-call dest=\"eb\" calls-mean=\"1\"/>\n"
                  "    </activity>\n"
                  "   </task-activities>\n"
                  "  </task>\n"
                  " </processor>\n"
                  " <processor name=\"PB\" scheduling=\"ps\" replication=\"%d\" multiplicity=\"%d\" quantum=\"0.001\">\n"
                  "  <task name=\"B\" scheduling=\"fcfs\" replication=\"%d\" multiplicity=\"%d\">\n"
                  "   <entry name=\"eb\" type=\"NONE\"/>\n"
                  "   <task-activities>\n"
                  "    <activity name=\"ab\" host-demand-mean=\"0.03\" host-demand-cvsq=\"1.0\" bound-to-entry=\"eb\"/>\n"
                  "    <reply-entry name=\"eb\"><reply-activity name=\"ab\"/></reply-entry>\n"
                  "   </task-activities>\n"
                  "  </task>\n"
                  " </processor>\n"
                  "</lqn-model>\n",
                  prepl, pmult, brepl, bmult);
    return buf;
}

lqn::LqnStruct<double> read_case(int brepl, int bmult, int prepl, int pmult) {
    const std::filesystem::path p = std::filesystem::temp_directory_path() /
        ("line_ln_repl_" + std::to_string(brepl) + std::to_string(bmult) + std::to_string(prepl) +
         std::to_string(pmult) + "_" + std::to_string(::getpid()) + ".lqnx");
    {
        std::ofstream f(p);
        f << model_xml(brepl, bmult, prepl, pmult);
    }
    lqn::LqnStruct<double> l = lqn::read_lqnx<double>(p.string());
    std::filesystem::remove(p);
    return l;
}

std::size_t idx(const lqn::LqnStruct<double>& l, const std::string& name) {
    for (std::size_t i = 1; i <= l.nidx; ++i)
        if (l.names[i] == name) return i;
    FAIL("no element ", name);
    return 0;
}

struct Case {
    int brepl, bmult, prepl, pmult;
    double util, tput;
};

}  // namespace

TEST_CASE("BUG-111: a processor sustains the threads of every replica it hosts") {
    CHECK(read_case(1, 2, 1, 2).maxmult[2] == doctest::Approx(2.0));  // PB
    CHECK(read_case(2, 1, 1, 2).maxmult[2] == doctest::Approx(2.0));  // was 1
    CHECK(read_case(2, 1, 2, 1).maxmult[2] == doctest::Approx(1.0));

    // the same directly: PC PB C B ec eb ac ab
    lsn::LsnInput<double> in;
    in.dag = Matrix<double>(8, 8, 0.0);
    in.dag(2, 4) = 1.0;  // C -> ec
    in.dag(4, 6) = 1.0;  // ec -> ac
    in.dag(6, 5) = 1.0;  // ac -> eb
    in.dag(5, 7) = 1.0;  // eb -> ab
    in.dag(5, 3) = 1.0;  // eb -> B
    in.dag(2, 0) = 1.0;  // C -> PC
    in.dag(3, 1) = 1.0;  // B -> PB
    using M = lsn::Multiplicity<double>;
    in.mult = {M::inf(), M::of(2), M::of(2), M::of(1), M::inf(), M::inf(), M::inf(), M::inf()};
    using E = lsn::LsnElementType;
    in.type = {E::HOST, E::HOST, E::TASK, E::TASK, E::ENTRY, E::ENTRY, E::ACTIVITY, E::ACTIVITY};
    in.isref = {false, false, true, false, false, false, false, false};
    const auto one = lsn::lsn_max_multiplicity(in);  // no replication: one thread reaches PB
    CHECK(one[1].value == doctest::Approx(1.0));
    in.repl = {1, 1, 1, 2, 1, 2, 1, 2};
    const auto two = lsn::lsn_max_multiplicity(in);
    CHECK_FALSE(two[1].infinite);
    CHECK(two[1].value == doctest::Approx(2.0));
    CHECK(two[3].value == doctest::Approx(1.0));  // B keeps its per-replica multiplicity
}

TEST_CASE("BUG-110: a task with more replicas than its processor is not counted twice") {
    const Case cases[] = {
        {1, 2, 1, 2, 0.2308, 15.385},
        {2, 1, 1, 2, 0.2248, 15.000},
        {2, 1, 2, 1, 0.4496, 15.000},
        {4, 1, 2, 2, 0.2275, 15.164},
        {4, 1, 4, 1, 0.4555, 15.182},
    };
    for (const Case& c : cases) {
        const lqn::LqnStruct<double> l = read_case(c.brepl, c.bmult, c.prepl, c.pmult);
        for (const char* method : {"srvn.cs", "srvn.ph"}) {
            CAPTURE(c.brepl);
            CAPTURE(c.prepl);
            CAPTURE(method);
            ln::LnOptions o;
            o.method = method;
            ln::SolverLN<double> s(l, o);
            const ln::LnSolution<double> r = s.get_ensemble_avg();
            const double X = r.TN[idx(l, "C")];
            // flow balance across the call: every element of B runs at its caller's rate
            for (const char* n : {"B", "eb", "ab"}) CHECK(r.TN[idx(l, n)] == doctest::Approx(X).epsilon(1e-3));
            CHECK(r.TN[idx(l, "B")] == doctest::Approx(c.tput).epsilon(0.01));
            CHECK(r.UN[idx(l, "PB")] == doctest::Approx(c.util).epsilon(0.01));
            CHECK(r.UN[idx(l, "B")] == doctest::Approx(c.util).epsilon(0.01));
        }
    }
}
