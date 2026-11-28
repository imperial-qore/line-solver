/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * SolverSSA method `tstep` (`ssa_tstep.h`, port of solver_ssa_analyzer_tstep.m):
 * the fixed-increment time-stepped approximation of Wang, Song and Hong (WSC
 * 2023, Algorithm 1), checked against exact product-form values.
 *
 * TOLERANCES. The method is biased by O(h): within a step a job that arrives is
 * not served until the next one and a server completes at most two jobs, so
 * work is delivered slightly late and queues read slightly long or throughput
 * slightly low (the paper's upper-bound construction). At h = 0.05 the M/M/2
 * queue of the tandem has a bias of about -1.7% in throughput-related terms and
 * a little more in QN; the sampling error of a 1e6-step run (40000 time units
 * after warmup) is about 1-2% on the most loaded queue. 8% relative on queue
 * lengths and 5% on throughputs leaves margin for both while still catching a
 * wrong rule (e.g. one completion per server per step, which biases the M/M/2
 * by more than 10%, or a missing PS share). All runs are seeded.
 */

#include <cmath>
#include <string>
#include <vector>

#include "doctest.h"
#include "line/lang/qn/network_builder.h"
#include "line/solvers/auto/auto_methods.h"
#include "line/solvers/ssa/ssa_dispatch.h"

using namespace line;
using lang::Distrib;
using lang::SchedStrategy;
using D = Distrib<double>;

namespace {

double rel(double a, double b) { return std::fabs(a - b) / std::fabs(b); }

/** Exact multiclass MVA for a closed network of one Delay and one single-server PS queue. */
void mva_delay_ps(const std::vector<int>& N, const std::vector<double>& Z, const std::vector<double>& S,
                  std::vector<double>& X, std::vector<double>& Qq) {
    // populations of two classes only (sufficient for the test)
    const int n1 = N[0], n2 = N[1];
    std::vector<std::vector<double>> Q((n1 + 1) * (n2 + 1), std::vector<double>(2, 0.0));
    auto at = [n2](int a, int b) { return a * (n2 + 1) + b; };
    X.assign(2, 0.0);
    for (int a = 0; a <= n1; ++a)
        for (int b = 0; b <= n2; ++b) {
            if (a == 0 && b == 0) continue;
            const int pop[2] = {a, b};
            double x[2] = {0, 0}, rq[2] = {0, 0};
            for (int r = 0; r < 2; ++r) {
                if (pop[r] == 0) continue;
                const int prev = r == 0 ? at(a - 1, b) : at(a, b - 1);
                const double qtot = Q[prev][0] + Q[prev][1];
                rq[r] = S[r] * (1.0 + qtot);
                x[r] = pop[r] / (Z[r] + rq[r]);
            }
            for (int r = 0; r < 2; ++r) Q[at(a, b)][r] = x[r] * rq[r];
            if (a == n1 && b == n2) X = {x[0], x[1]};
        }
    Qq = Q[at(n1, n2)];
}

}  // namespace

TEST_CASE("SSA tstep: open tandem M/M/2 FCFS -> M/M/1 PS against the exact values") {
    qn::Network<double> m("tstep_tandem");
    const std::size_t src = m.add_source("Src");
    const std::size_t q1 = m.add_queue("Q1", SchedStrategy::FCFS);
    const std::size_t q2 = m.add_queue("Q2", SchedStrategy::PS);
    const std::size_t snk = m.add_sink("Sink");
    const std::size_t c = m.add_open_class("jobs");
    m.set_arrival(src, c, D::exp_rate(1.5));
    m.set_service(q1, c, D::exp_rate(1.0));
    m.set_service(q2, c, D::exp_rate(2.5));
    m.set_number_of_servers(q1, 2);
    qn::RoutingMatrix<double> P;
    P.set(src, q1, 1);
    P.set(q1, q2, 1);
    P.set(q2, snk, 1);
    m.link(P);

    ssa::SsaOptions o;
    o.method = "tstep";
    o.samples = 1000000;
    o.seed = 23000;
    o.timestep = 0.05;
    const ssa::SsaSolution s = ssa::solver_ssa(m.get_struct(), o);
    CHECK(s.method == "tstep");
    // M/M/2, a = 1.5, rho = 0.75: P0 = 1/7, Lq = 13.5/7, L = Lq + a = 24/7
    const double L1 = 24.0 / 7.0, L2 = 0.6 / 0.4;
    MESSAGE("tstep tandem QN1 " << s.QN(1, 0) << " vs " << L1 << ", QN2 " << s.QN(2, 0) << " vs " << L2
                                << ", TN1 " << s.TN(1, 0) << ", TN2 " << s.TN(2, 0) << ", UN1 " << s.UN(1, 0));
    CHECK(rel(s.QN(1, 0), L1) < 0.08);
    CHECK(rel(s.QN(2, 0), L2) < 0.08);
    CHECK(rel(s.TN(0, 0), 1.5) < 0.05);
    CHECK(rel(s.TN(1, 0), 1.5) < 0.05);
    CHECK(rel(s.TN(2, 0), 1.5) < 0.05);
    CHECK(rel(s.UN(1, 0), 0.75) < 0.05);
    CHECK(rel(s.UN(2, 0), 0.6) < 0.05);
    CHECK(rel(s.RN(1, 0), L1 / 1.5) < 0.08);
    CHECK(s.QN(0, 0) == 0.0);

    // Seeded: the same seed reproduces the run exactly; a timestep <= 0 is refused.
    const ssa::SsaSolution again = ssa::solver_ssa(m.get_struct(), o);
    CHECK(again.QN(1, 0) == s.QN(1, 0));
    o.timestep = 0.0;
    CHECK_THROWS(ssa::solver_ssa(m.get_struct(), o));
}

TEST_CASE("SSA tstep: closed Delay + FCFS c=3, N=10, default step, against the exact values") {
    qn::Network<double> m("tstep_closed_ms");
    const std::size_t dly = m.add_delay("Delay");
    const std::size_t q = m.add_queue("Q", SchedStrategy::FCFS);
    const int N = 10;
    const std::size_t c = m.add_closed_class("jobs", N, dly);
    m.set_service(dly, c, D::exp_rate(1.0));
    m.set_service(q, c, D::exp_rate(0.5));
    m.set_number_of_servers(q, 3);
    qn::RoutingMatrix<double> P;
    P.set(dly, q, 1);
    P.set(q, dly, 1);
    m.link(P);

    // exact: a birth-death chain on the queue population n,
    // p(n) ~ 1^(N-n)/(N-n)! * prod_{k<=n} 1/(0.5 min(k,3))
    std::vector<double> p(N + 1);
    double tot = 0.0;
    for (int n = 0; n <= N; ++n) {
        double w = 1.0;
        for (int k = 1; k <= N - n; ++k) w /= k;
        for (int k = 1; k <= n; ++k) w /= 0.5 * std::min(k, 3);
        p[n] = w;
        tot += w;
    }
    double Lq = 0.0, X = 0.0;
    for (int n = 0; n <= N; ++n) {
        p[n] /= tot;
        Lq += n * p[n];
        X += p[n] * 0.5 * std::min(n, 3);
    }

    ssa::SsaOptions o;
    o.method = "tstep";
    o.samples = 400000;
    o.seed = 23000;
    const ssa::SsaSolution s = ssa::solver_ssa(m.get_struct(), o);
    MESSAGE("tstep closed QN(Q) " << s.QN(1, 0) << " vs " << Lq << ", QN(Delay) " << s.QN(0, 0) << " vs "
                                  << N - Lq << ", X " << s.XN[0] << " vs " << X);
    CHECK(rel(s.QN(1, 0), Lq) < 0.05);
    CHECK(rel(s.QN(0, 0), N - Lq) < 0.08);
    CHECK(rel(s.XN[0], X) < 0.05);
    CHECK(rel(s.TN(1, 0), X) < 0.05);
    CHECK(rel(s.UN(1, 0), X / 0.5 / 3.0) < 0.05);
    CHECK(std::fabs(s.QN(0, 0) + s.QN(1, 0) - N) < 1e-9);  // closed population conserved exactly
    CHECK(rel(s.CN[0], N / X) < 0.05);
}

TEST_CASE("SSA tstep: two-class closed Delay + PS against exact MVA") {
    qn::Network<double> m("tstep_2class_ps");
    const std::size_t dly = m.add_delay("Delay");
    const std::size_t q = m.add_queue("Q", SchedStrategy::PS);
    const std::vector<int> N = {4, 3};
    const std::size_t c1 = m.add_closed_class("c1", N[0], dly);
    const std::size_t c2 = m.add_closed_class("c2", N[1], dly);
    const std::vector<double> Z = {2.0, 1.0}, S = {0.5, 1.0 / 1.5};
    m.set_service(dly, c1, D::exp_rate(1.0 / Z[0]));
    m.set_service(dly, c2, D::exp_rate(1.0 / Z[1]));
    m.set_service(q, c1, D::exp_rate(1.0 / S[0]));
    m.set_service(q, c2, D::exp_rate(1.0 / S[1]));
    qn::RoutingMatrix<double> P;
    P.set(c1, c1, dly, q, 1);
    P.set(c1, c1, q, dly, 1);
    P.set(c2, c2, dly, q, 1);
    P.set(c2, c2, q, dly, 1);
    m.link(P);

    std::vector<double> Xex, Qex;
    mva_delay_ps(N, Z, S, Xex, Qex);

    ssa::SsaOptions o;
    o.method = "tstep";
    o.samples = 400000;
    o.seed = 4242;
    const ssa::SsaSolution s = ssa::solver_ssa(m.get_struct(), o);
    for (int r = 0; r < 2; ++r) {
        MESSAGE("tstep 2-class r=" << r << " QN(Q) " << s.QN(1, r) << " vs " << Qex[r] << ", X " << s.XN[r]
                                   << " vs " << Xex[r]);
        CHECK(rel(s.QN(1, r), Qex[r]) < 0.08);
        CHECK(rel(s.XN[r], Xex[r]) < 0.05);
        CHECK(std::fabs(s.QN(0, r) + s.QN(1, r) - N[r]) < 1e-9);
    }
}

TEST_CASE("SSA tstep: multiclass FCFS is refused, and the feature set is tstep's") {
    qn::Network<double> m("tstep_mc_fcfs");
    const std::size_t dly = m.add_delay("Delay");
    const std::size_t q = m.add_queue("Q", SchedStrategy::FCFS);
    const std::size_t c1 = m.add_closed_class("c1", 2, dly);
    const std::size_t c2 = m.add_closed_class("c2", 2, dly);
    m.set_service(dly, c1, D::exp_rate(1.0));
    m.set_service(dly, c2, D::exp_rate(1.0));
    m.set_service(q, c1, D::exp_rate(2.0));
    m.set_service(q, c2, D::exp_rate(2.0));
    qn::RoutingMatrix<double> P;
    P.set(c1, c1, dly, q, 1);
    P.set(c1, c1, q, dly, 1);
    P.set(c2, c2, dly, q, 1);
    P.set(c2, c2, q, dly, 1);
    m.link(P);
    const qn::NetworkStruct<double>& sn = m.get_struct();

    const std::string why = ssa::ssa_tstep_refusal(sn);
    CHECK(why.find("single class") != std::string::npos);
    ssa::SsaOptions o;
    o.method = "tstep";
    o.samples = 1000;
    CHECK_THROWS_AS(ssa::solver_ssa(sn, o), UnsupportedError);
    CHECK(autosolver::auto_family_refusal("ssa", sn, "tstep") == why);
    // Other SSA methods still run the model.
    CHECK(autosolver::auto_family_refusal("ssa", sn, "serial").empty());

    // The envelope: SIRO is in tstep's set and not in mlmc's; a non-exponential law is outside it.
    CHECK(qn::ssa_feature_set("tstep").has(qn::Feature::SchedStrategy_SIRO));
    CHECK(qn::ssa_feature_set("ssa.tstep").has(qn::Feature::SchedStrategy_SIRO));
    CHECK_FALSE(qn::ssa_feature_set("mlmc").has(qn::Feature::SchedStrategy_SIRO));
    CHECK_FALSE(qn::ssa_feature_set("tstep").has(qn::Feature::Erlang));
}

TEST_CASE("SSA tstep: an LCFS station and non-exponential service are refused") {
    // ssa_tstep_refusal.m refuses a non-Source station whose discipline is not
    // INF, PS, FCFS or SIRO (before the per-class rules), and a visited pair
    // with a multi-phase or non-Markovian service law.
    auto closed = [](SchedStrategy sched, const D& law) {
        qn::Network<double> m("tstep_refuse");
        const std::size_t dly = m.add_delay("Delay");
        const std::size_t q = m.add_queue("Q", sched);
        const std::size_t c = m.add_closed_class("jobs", 3, dly);
        m.set_service(dly, c, D::exp_rate(1.0));
        m.set_service(q, c, law);
        qn::RoutingMatrix<double> P;
        P.set(dly, q, 1);
        P.set(q, dly, 1);
        m.link(P);
        return m;
    };
    ssa::SsaOptions o;
    o.method = "tstep";
    o.samples = 1000;

    qn::Network<double> lcfs = closed(SchedStrategy::LCFS, D::exp_rate(2.0));
    const std::string why = ssa::ssa_tstep_refusal(lcfs.get_struct());
    CHECK(why == "The 'tstep' method supports INF, PS, FCFS and SIRO stations only; station Q uses lcfs.");
    CHECK_THROWS_AS(ssa::solver_ssa(lcfs.get_struct(), o), UnsupportedError);
    CHECK_FALSE(autosolver::auto_family_refusal("ssa", lcfs.get_struct(), "tstep").empty());

    qn::Network<double> erl = closed(SchedStrategy::FCFS, D::erlang(4.0, 2));
    const std::string why2 = ssa::ssa_tstep_refusal(erl.get_struct());
    CHECK(why2 == "The 'tstep' method needs exponential service; station Q, class jobs has a 2-phase distribution.");
    CHECK_THROWS_AS(ssa::solver_ssa(erl.get_struct(), o), UnsupportedError);

    qn::Network<double> det = closed(SchedStrategy::PS, D::det(0.5));
    CHECK(ssa::ssa_tstep_refusal(det.get_struct()).find("exponential service") != std::string::npos);

    // The same model with an exponential FCFS queue is accepted.
    qn::Network<double> ok = closed(SchedStrategy::FCFS, D::exp_rate(2.0));
    CHECK(ssa::ssa_tstep_refusal(ok.get_struct()).empty());
}
