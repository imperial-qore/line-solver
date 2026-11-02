/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * First passage times in a Markov chain, and the exact cycle time along an
 * overtake-free path of a closed tree-like product-form network.
 *
 * Reference: P. G. Harrison and W. J. Knottenbelt, "Passage Time Distributions
 * in Large Markov Chains", 2002.
 *
 * Twin of matlab/examples/advanced/passageTime/passage_firstpassage.m and
 * python/examples/advanced/passageTime/passage_firstpassage.py, and of
 * passage_attackgraph.m and passage_attackgraph_redundancy.m for the first passage under a taboo set.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "examples_common.h"
#include "line/api/mc/ctmc_passage.h"
#include "line/api/pfqn/pfqn_cyclet_ofree.h"
#include "line/lang/distributions.h"
#include "line/lang/qn/nodes.h"
#include "line/solvers/solver.h"

namespace line {
namespace examples {

namespace {

double interp(const std::vector<double>& x, const std::vector<double>& y, double xq) {
    for (std::size_t i = 1; i < x.size(); ++i)
        if (x[i] >= xq) {
            const double w = (xq - x[i - 1]) / (x[i] - x[i - 1]);
            return y[i - 1] + w * (y[i] - y[i - 1]);
        }
    return y.empty() ? 0.0 : y.back();
}

}  // namespace

void passage_firstpassage() {
    using line::Matrix;
    namespace mc = line::mc;
    namespace pfqn = line::pfqn;

    // 1. The time for an M/M/1/K queue to fill from empty. This is a first
    // passage into a STATE SET, which no response-time getter can express: it
    // is the chain reaching a marking, not a job finishing service.
    const std::size_t K = 6, n = K + 1;
    const double lambda = 1.0, mu = 1.5;
    Matrix<double> Q(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        if (i + 1 < n) Q(i, i + 1) = lambda;
        if (i > 0) Q(i, i - 1) = mu;
    }
    for (std::size_t i = 0; i < n; ++i) {
        double r = 0.0;
        for (std::size_t j = 0; j < n; ++j)
            if (j != i) r += Q(i, j);
        Q(i, i) = -r;
    }

    std::vector<double> pi0(n, 0.0);
    pi0[0] = 1.0;                                   // start empty
    const std::vector<std::size_t> target{n - 1};   // the full buffer

    const mc::PassageMoments<double> pm = mc::ctmc_passage_moments(Q, pi0, target, 3);
    const double var = pm.m[1] - pm.m[0] * pm.m[0];
    std::printf("Time to fill an M/M/1/%zu from empty (lambda=%g, mu=%g)\n", K, lambda, mu);
    std::printf("  mean            = %.6f\n", pm.m[0]);
    std::printf("  variance        = %.6f\n", var);
    std::printf("  coeff. of var.  = %.6f\n", std::sqrt(var) / pm.m[0]);
    std::printf("  from state K-1  = %.6f (one arrival away)\n", pm.mall(n - 2, 0));

    std::vector<double> tset(400);
    for (std::size_t i = 0; i < tset.size(); ++i)
        tset[i] = 4.0 * pm.m[0] * double(i) / double(tset.size() - 1);
    const mc::PassageCurve<double> c = mc::ctmc_passage_time(Q, pi0, target, tset);
    std::printf("  P(fill <= mean) = %.6f\n", interp(tset, c.F, pm.m[0]));

    const std::vector<double> h = mc::ctmc_hitting_time(Q, target);
    std::printf("  hitting times   =");
    for (double v : h) std::printf(" %.3f", v);
    std::printf("\n");

    // 2. The same passage with a non-exponential sojourn (semi-Markov). The
    // embedded chain is unchanged; only the holding-time law moves. Nothing in
    // a generator can express this, which is why the semi-Markov route exists.
    Matrix<double> P(n, n);
    std::vector<double> rate(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        rate[i] = -Q(i, i);
        if (rate[i] > 0.0) {
            for (std::size_t j = 0; j < n; ++j) P(i, j) = (j == i) ? 0.0 : Q(i, j) / rate[i];
        } else {
            P(i, i) = 1.0;
        }
    }
    Matrix<double> hmom(n, 3);
    for (std::size_t i = 0; i < n; ++i) {
        const double d = 1.0 / rate[i];
        hmom(i, 0) = d;
        hmom(i, 1) = d * d;
        hmom(i, 2) = d * d * d;
    }
    const mc::PassageMoments<double> mD = mc::smp_passage_moments(P, hmom, pi0, target, 3);
    const double varD = mD.m[1] - mD.m[0] * mD.m[0];
    std::printf("\nSame embedded chain, DETERMINISTIC sojourns of equal mean:\n");
    std::printf("  mean            = %.6f (unchanged, as it must be)\n", mD.m[0]);
    std::printf("  coeff. of var.  = %.6f (was %.6f)\n", std::sqrt(varD) / mD.m[0],
                std::sqrt(var) / pm.m[0]);

    // 3. The cycle time of the tree-like network of Fig. 6 of the paper.
    const std::vector<double> mu6{3.0, 5.0, 4.0, 6.0, 2.0, 1.0};
    const double p12 = 0.2, p13 = 0.5, p14 = 0.3;
    const std::vector<double> v{1.0, p12, p13, p14, p12, p14};
    const std::vector<std::vector<std::size_t>> paths{{0, 2}, {0, 1, 4}, {0, 3, 5}};
    std::vector<double> tt;
    for (double t = 0.0; t <= 40.0 + 1e-9; t += 0.25) tt.push_back(t);
    const pfqn::CycletResult r =
        pfqn::pfqn_cyclet_ofree(v, mu6, 18, paths, tt, "auto", 3, {p13, p12, p14});
    std::printf("\nTree network of Fig. 6, N = 18 customers\n");
    std::printf("  moments  = %.5f  %.4f  %.3f\n", r.mom[0], r.mom[1], r.mom[2]);
    std::printf("  paper    = 6.12717  53.3067  612.887\n");
    std::printf("  routes   =");
    for (const pfqn::CycletPathInfo& i : r.info) std::printf(" %s", i.method.c_str());
    std::printf("\n  P(cycle <= mean) = %.6f\n", interp(tt, r.F, r.mom[0]));
}
LINE_EXAMPLE("advanced/passageTime", passage_firstpassage);

namespace {

/** One exploit of the attack graph: preconditions, postcondition, rate [1/h]. */
struct Exploit {
    std::vector<std::size_t> pre;
    std::size_t post;
    double rate;
};

/**
 * Generator of a monotone attack graph over the condition sets reachable from
 * the empty set: an exploit fires when its preconditions are held and its
 * postcondition is not. S[i] is the 0/1 condition vector of state i.
 */
Matrix<double> attack_chain(const std::vector<Exploit>& exploits, std::size_t ncond,
                            std::vector<std::vector<int>>& S) {
    S.assign(1, std::vector<int>(ncond, 0));
    struct Arc { std::size_t i, j; double rate; };
    std::vector<Arc> arcs;
    for (std::size_t i = 0; i < S.size(); ++i) {
        for (const Exploit& e : exploits) {
            bool enabled = S[i][e.post] == 0;
            for (std::size_t c : e.pre) enabled = enabled && S[i][c] == 1;
            if (!enabled) continue;
            std::vector<int> s = S[i];
            s[e.post] = 1;
            std::size_t j = std::find(S.begin(), S.end(), s) - S.begin();
            if (j == S.size()) S.push_back(s);
            arcs.push_back({i, j, e.rate});
        }
    }
    Matrix<double> Q(S.size(), S.size(), 0.0);
    for (const Arc& a : arcs) {
        Q(a.i, a.j) += a.rate;
        Q(a.i, a.i) -= a.rate;
    }
    return Q;
}

}  // namespace

/**
 * Security questions asked as first passages with a TABOO set: the passage into
 * a target set B counts only if the chain does not enter the taboo set C first.
 * In the CSL notation of Baier, Haverkort, Hermanns and Katoen (IEEE TSE 2003)
 * this is the time-bounded until P=?[ !C U<=t B ].
 *
 * Part 1 is a timed attack graph. Its state is the set of security conditions
 * the attacker holds; the attacker starts with a foothold on the web server.
 * Two exploits race to a database account (an OR), phishing yields a
 * credential, and privilege escalation needs BOTH the account and the
 * credential (an AND) to reach root. An intrusion detection system (IDS) raises
 * the alarm at a constant rate. Conditions are never lost, so the reachable
 * state space is the lattice of condition sets and is built here directly.
 *
 * Part 2 asks the same kind of question of a queueing model: a flooding attack
 * leaves a backlog in a finite buffer, and the question is whether the buffer
 * overflows before the server clears the backlog. Here the state sets are named
 * by predicates over the model's state, and SolverCTMC answers directly.
 */
void passage_attackgraph() {
    const double inf = std::numeric_limits<double>::infinity();

    // 1. Timed attack graph
    // condition bits: 0 = cred, 1 = dbuser, 2 = root, 3 = detected
    const double ids_rates[] = {0.05, 0.10};
    for (double ids_rate : ids_rates) {
        const std::vector<Exploit> exploits = {
            {{}, 0, 0.30},        // phish
            {{}, 1, 0.50},        // sqli
            {{}, 1, 0.20},        // rce
            {{0, 1}, 2, 0.40},    // privesc
            {{}, 3, ids_rate}};   // ids
        std::vector<std::vector<int>> S;
        const Matrix<double> Q = attack_chain(exploits, 4, S);
        std::vector<double> pi0(S.size(), 0.0);
        pi0[0] = 1.0;  // nothing held but the foothold
        std::vector<std::size_t> root, detected;
        for (std::size_t i = 0; i < S.size(); ++i) {
            if (S[i][2]) root.push_back(i);                 // target: root obtained
            else if (S[i][3]) detected.push_back(i);        // taboo: alarm before root
        }

        const std::vector<double> tset{1.0, 6.0, 24.0, inf};
        const auto Fu = mc::ctmc_passage_taboo(Q, pi0, root, detected, tset);
        const auto Fa = mc::ctmc_passage_taboo(Q, pi0, root, std::vector<std::size_t>(), tset);
        const auto mu = mc::ctmc_passage_taboo_moments(Q, pi0, root, detected, 2);
        const auto mttsf = mc::ctmc_passage_moments(Q, pi0, root, 1);

        std::printf("Attack graph, %zu states, IDS alarm rate %.2f/h\n", S.size(), ids_rate);
        std::printf("  t [h]   P(root before alarm by t)   P(root by t)\n");
        for (std::size_t i = 0; i < tset.size(); ++i)
            std::printf("  %-7g %-27.6f %.6f\n", tset[i], Fu.F[i], Fa.F[i]);
        std::printf("  mean time to root, given no alarm first = %.4f h (st.dev. %.4f h)\n",
                    mu.m[0], std::sqrt(mu.m[1] - mu.m[0] * mu.m[0]));
        std::printf("  mean time to root (MTTSF)               = %.4f h\n\n", mttsf.m[0]);
    }

    // 2. Flooding a finite buffer
    // M/M/1/K web server; a flood has left 3 requests queued. Does the buffer fill
    // (requests start being dropped) before the backlog is cleared?
    const double lambda = 1.2, mu = 1.0;
    const int K = 8, n0 = 3;
    Net model("flood");
    Source source(model, "Attacker");
    Queue server(model, "WebServer", SchedStrategy::FCFS);
    Sink sink(model, "Sink");
    OpenClass req(model, "Request", 0);
    source.set_arrival(req, Exp(lambda));
    server.set_service(req, Exp(mu));
    server.set_number_of_servers(1);
    server.set_capacity(K);
    Routing P;
    serial(P, {source, server, sink});
    model.link(P);

    SolverCTMC solver(model, SolverOptions().set_cutoff(K).set_verbose(false));
    const StatePredicate backlog = [&](const StateView& s) { return s.total(server) == n0; };
    const StatePredicate full = [&](const StateView& s) { return s.total(server) == K; };
    const StatePredicate cleared = [&](const StateView& s) { return s.total(server) == 0; };

    const FirstPassage RD = solver.cdf_first_passt(backlog, full, cleared, {5.0, 20.0, inf});
    const FirstPassageMoments m = solver.first_passt_moments(backlog, full, 1, cleared);
    // gambler's ruin: probability of hitting K before 0 from n0
    const double r = mu / lambda;
    const double p_exact = (1.0 - std::pow(r, n0)) / (1.0 - std::pow(r, K));
    std::printf("Flooded M/M/1/%d, lambda=%g, mu=%g, backlog %d\n", K, lambda, mu, n0);
    std::printf("  P(buffer full before backlog cleared, by t=5)  = %.6f\n", RD.F[0]);
    std::printf("  P(buffer full before backlog cleared, by t=20) = %.6f\n", RD.F[1]);
    std::printf("  P(buffer full before backlog cleared, ever)    = %.6f (gambler's ruin %.6f)\n",
                RD.reachprob, p_exact);
    std::printf("  mean time to fill, given it fills first        = %.4f\n", m.m[0]);
    std::printf("  same probability from every backlog level      = [");
    for (std::size_t i = 0; i < m.p.size(); ++i)
        std::printf("%s%.4f", i ? " " : "", std::round(m.p[i] * 1e4) / 1e4);
    std::printf("]\n");
}
LINE_EXAMPLE("advanced/passageTime", passage_attackgraph);

namespace {

/** One step of a redundancy attack plan: privilege, server type, server copy (1-based), mean time [h]. */
struct RStep {
    std::string priv, type;
    int copy;
    double tau;
    bool rep;
};

/** An attack plan: its probability and the fixed sequence of steps. */
struct RPlan {
    double weight;
    std::vector<RStep> steps;
};

/** An attack outcome: an end state of the chain, its exact weight and the servers it disrupts. */
struct ROutcome {
    std::size_t state;
    double wexact;
    std::array<int, 4> down;
};

/** Obtain PRIVS on COPIES servers of TYPE, one server after the other. */
void rstep(std::vector<RStep>& st, std::vector<std::string>& used, const std::vector<std::string>& privs,
           const std::vector<std::string>& vulns, const std::string& type, int copies) {
    for (int j = 1; j <= copies; ++j)
        for (std::size_t q = 0; q < privs.size(); ++q) {
            double tau;
            if (j > 1) tau = 4.0;                         // same exploit on an identical server
            else if (std::find(used.begin(), used.end(), vulns[q]) != used.end())
                tau = 6.0;                                // vulnerability already exploited elsewhere
            else tau = 24.0;
            st.push_back({privs[q], type, j, tau, j > 1});
            used.push_back(vulns[q]);
        }
}

void sa_part(std::vector<RStep>& st, std::vector<std::string>& used, const std::array<int, 4>& x,
             const std::string& cap, const std::vector<std::string>& preg, const std::vector<std::string>& vreg,
             const std::vector<std::string>& palt, const std::vector<std::string>& valt) {
    if (cap == "reg" || cap == "both") rstep(st, used, preg, vreg, "SA", x[0]);
    if (cap == "alt" || cap == "both") rstep(st, used, palt, valt, "SAA", x[1]);
}

std::vector<RStep> db_part(std::vector<RStep> st, std::vector<std::string> used, const std::array<int, 4>& x) {
    rstep(st, used, {"P7"}, {"V4"}, "net", 1);
    rstep(st, used, {"P8", "P9"}, {"V5", "V6"}, "SD", 1);  // one database server is a stepping stone
    rstep(st, used, {"P11"}, {"V9"}, "DB", x[3]);
    return st;
}

/**
 * Scenario 1: WebLogic exploits on the application servers. Scenario 2: the
 * database through the admin LAN. Scenario 3: the application servers through
 * their OS, then the database, reusing V4-V6.
 */
std::vector<RPlan> attack_plans(const std::array<int, 4>& x) {
    const std::vector<std::string> caps =
        x[1] > 0 ? std::vector<std::string>{"reg", "alt", "both"} : std::vector<std::string>{"reg"};
    std::vector<RPlan> plans;
    std::vector<RStep> st;
    std::vector<std::string> used;
    rstep(st, used, {"P3"}, {"V3"}, "net", 1);  // never used by scenario 1
    for (const std::string& cap : caps) {
        const double wc = 1.0 / 3.0 / double(caps.size());
        std::vector<RStep> st1;
        std::vector<std::string> used1;
        sa_part(st1, used1, x, cap, {"P1", "P2"}, {"V1", "V2"}, {"P1A", "P2A"}, {"V1A", "V2A"});
        plans.push_back({wc, st1});
        std::vector<RStep> st3 = st;
        std::vector<std::string> used3 = used;
        rstep(st3, used3, {"P4"}, {"V4"}, "net", 1);
        sa_part(st3, used3, x, cap, {"P5", "P6"}, {"V5", "V6"}, {"P5A", "P6A"}, {"V5A", "V6A"});
        plans.push_back({wc, db_part(st3, used3, x)});
    }
    plans.push_back({1.0 / 3.0, db_part(st, used, x)});  // no diversified server on this path
    return plans;
}

/** Servers made unavailable by the disruptive privileges held in steps [0, k): [SA SAA SD DB]. */
std::array<int, 4> disrupted(const std::vector<RStep>& steps, std::size_t k, const std::array<int, 4>& x) {
    const std::vector<std::string> tgt[4] = {{"P2", "P6"}, {"P2A", "P6A"}, {"P9"}, {"P11"}};
    const char* type[4] = {"SA", "SAA", "SD", "DB"};
    std::array<int, 4> down{0, 0, 0, 0};
    for (int t = 0; t < 4; ++t) {
        std::vector<bool> hit(x[t], false);
        for (std::size_t a = 0; a < k; ++a)
            if (steps[a].type == type[t] &&
                std::find(tgt[t].begin(), tgt[t].end(), steps[a].priv) != tgt[t].end())
                hit[steps[a].copy - 1] = true;
        down[t] = int(std::count(hit.begin(), hit.end(), true));
    }
    return down;
}

/**
 * One path per (scenario, capability) plan, with a detection exit after every
 * detectable step; the paths share nothing, so Q is block diagonal.
 */
Matrix<double> redundancy_chain(const std::array<int, 4>& x, double pd, int caseNo,
                                std::vector<double>& pi0, std::vector<ROutcome>& outc) {
    const std::vector<RPlan> plans = attack_plans(x);
    struct Arc { std::size_t i, j; double rate; };
    std::vector<Arc> arcs;
    std::vector<std::size_t> start;
    std::vector<double> wplan;
    std::size_t n = 0;
    outc.clear();
    for (const RPlan& p : plans) {
        const std::vector<RStep>& steps = p.steps;
        std::size_t s = n++;  // state before the first step
        start.push_back(s);
        wplan.push_back(p.weight);
        double wsurv = p.weight;
        for (std::size_t k = 0; k < steps.size(); ++k) {
            const double rate = 1.0 / steps[k].tau;
            const bool detectable = k > 0 && (!steps[k].rep || caseNo == 2);
            const std::size_t nxt = n++;
            if (detectable) {
                const std::size_t det = n++;
                arcs.push_back({s, nxt, (1.0 - pd) * rate});
                arcs.push_back({s, det, pd * rate});
                outc.push_back({det, wsurv * pd, disrupted(steps, k, x)});
                wsurv *= 1.0 - pd;
            } else {
                arcs.push_back({s, nxt, rate});
            }
            s = nxt;
        }
        outc.push_back({s, wsurv, disrupted(steps, steps.size(), x)});
    }
    Matrix<double> Q(n, n, 0.0);
    for (const Arc& a : arcs) {
        Q(a.i, a.j) += a.rate;
        Q(a.i, a.i) -= a.rate;
    }
    pi0.assign(n, 0.0);
    for (std::size_t i = 0; i < start.size(); ++i) pi0[start[i]] = wplan[i];
    return Q;
}

std::string mat2str(const std::array<int, 4>& v) {
    std::string s = "[";
    for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + std::to_string(v[i]);
    return s + "]";
}

void redundancy_report(const std::array<int, 4>& x, double pd, int caseNo) {
    std::vector<double> pi0;
    std::vector<ROutcome> outc;
    const Matrix<double> Q = redundancy_chain(x, pd, caseNo, pi0, outc);
    const std::size_t no = outc.size();
    std::vector<double> w(no), tm(no);
    double err = 0.0, sumw = 0.0;
    for (std::size_t o = 0; o < no; ++o) {
        std::vector<std::size_t> others;
        for (std::size_t q = 0; q < no; ++q)
            if (q != o) others.push_back(outc[q].state);
        std::sort(others.begin(), others.end());
        const std::vector<std::size_t> target{outc[o].state};
        w[o] = mc::ctmc_passage_taboo(Q, pi0, target, others).reachprob;
        tm[o] = mc::ctmc_passage_taboo_moments(Q, pi0, target, others, 1).m[0];
        err = std::max(err, std::fabs(w[o] - outc[o].wexact));
        sumw += w[o];
    }
    std::vector<std::array<int, 4>> avail(no);
    for (std::size_t o = 0; o < no; ++o)
        for (int t = 0; t < 4; ++t) avail[o][t] = x[t] - outc[o].down[t];
    std::printf("Allocation %s, Case %d, pd = %.1f: %zu outcomes, sum w = %.6f, "
                "max |w - (1-pd)^(m-1)*pd| = %.1e\n", mat2str(x).c_str(), caseNo, pd, no, sumw, err);
    std::printf("  available [SA SAA SD DB]   probability   mean time to disruption [h]\n");
    std::vector<std::array<int, 4>> rows = avail;
    std::sort(rows.begin(), rows.end());
    rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
    for (std::size_t r = rows.size(); r-- > 0;) {
        double pw = 0.0, pt = 0.0;
        for (std::size_t o = 0; o < no; ++o)
            if (avail[o] == rows[r]) { pw += w[o]; pt += w[o] * tm[o]; }
        if (rows[r] == x)
            std::printf("  %-26s %-13.4f (no disruption)\n", mat2str(rows[r]).c_str(), pw);
        else
            std::printf("  %-26s %-13.4f %.1f\n", mat2str(rows[r]).c_str(), pw, pt / pw);
    }
    double papp = 0.0, pdb = 0.0;
    for (std::size_t o = 0; o < no; ++o) {
        if (avail[o][0] + avail[o][1] == 0) papp += w[o];
        if (avail[o][3] == 0) pdb += w[o];
    }
    std::printf("  P(application tier fully down) = %.4f, P(database down) = %.4f\n\n", papp, pdb);
}

}  // namespace

/**
 * The attack model of J. Soikkeli, G. Casale, L. Munoz-Gonzalez, E. C. Lupu,
 * "Redundancy Planning for Cost Efficient Resilience to Cyber Attacks", IEEE
 * TDSC 2023, Sec. 5.2-5.4, solved as first passages with a TABOO set.
 *
 * Each attack scenario is a fixed plan of exploits. Step k takes an exponential
 * time of mean tau (24 h for a first exploit, 6 h when the vulnerability was
 * already used elsewhere, 4 h to repeat a privilege on another server of the
 * same type) and is detected with probability pd, which SPLITS its rate:
 * (1-pd)/tau onward, pd/tau into "contained after k-1 steps". The first step,
 * launched from outside, is never detected; in Case 1 neither are the repeats on
 * identical servers. Scenarios have weight 1/3, and on a diversified allocation
 * the attacker can exploit the regular servers, the alternative ones or both,
 * again 1/3 each. Both enter through the initial distribution.
 *
 * Every end state of the chain is an attack OUTCOME. Its weight w_M is the
 * probability of reaching it before any other end state (the others are the
 * taboo set), and the conditional mean passage time is the time at which the
 * attacker launches the disruption. The weights do not depend on tau, so they
 * must equal the paper's (1-pd)^(m-1)*pd products, which is checked below.
 *
 * Allocation x = [SA, SAA, SD, DB]: regular and alternative application servers,
 * database servers, databases. Privileges: P1/P2 user/admin WebLogic, P3 user
 * LAN, P4 server admin, P5/P6 user/admin OS of an application server, P7 DB
 * admin, P8/P9 user/admin OS of a database server, P11 admin Oracle; an A suffix
 * marks the alternative server type. Disruptive privileges: P2, P6 (SA), P2A,
 * P6A (SAA), P9 (SD), P11 (DB).
 *
 * Twin of matlab/examples/advanced/passageTime/passage_attackgraph_redundancy.m.
 */
void passage_attackgraph_redundancy() {
    const double pd = 0.3;
    const std::array<int, 4> allocs[2] = {{2, 0, 3, 1}, {2, 2, 3, 1}};
    for (const std::array<int, 4>& x : allocs)
        for (int caseNo = 1; caseNo <= 2; ++caseNo) redundancy_report(x, pd, caseNo);
}
LINE_EXAMPLE("advanced/passageTime", passage_attackgraph_redundancy);

}  // namespace examples
}  // namespace line
