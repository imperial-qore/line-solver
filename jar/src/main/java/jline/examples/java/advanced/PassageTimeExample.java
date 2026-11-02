/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.examples.java.advanced;

import jline.api.mc.Ctmc_hitting_time;
import jline.api.mc.Ctmc_makeinfgen;
import jline.api.mc.Ctmc_passage_moments;
import jline.api.mc.Ctmc_passage_taboo;
import jline.api.mc.Ctmc_passage_taboo_moments;
import jline.api.mc.Ctmc_passage_time;
import jline.api.mc.CtmcPassageTaboo;
import jline.api.mc.PassageCurve;
import jline.api.mc.PassageMomentsResult;
import jline.api.mc.Smp_passage_moments;
import jline.api.pfqn.nc.Pfqn_cyclet_ofree;
import jline.api.pfqn.nc.PfqnCycletResult;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Exp;
import jline.solvers.ctmc.SolverCTMC;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Predicate;

/**
 * First passage times in a Markov chain, and the exact cycle time along an
 * overtake-free path of a closed tree-like product-form network.
 *
 * <p>Reference: P. G. Harrison and W. J. Knottenbelt, "Passage Time
 * Distributions in Large Markov Chains", 2002.</p>
 *
 * <p>State and node indices are 0-based here and 1-based in the MATLAB
 * reference.</p>
 */
public class PassageTimeExample {

    /**
     * First passage times, semi-Markov passage times and an overtake-free cycle
     * time (passage_firstpassage.m).
     */
    public static void passage_firstpassage() {
        // 1. The time for an M/M/1/K queue to fill from empty.
        // This is a first passage into a STATE SET, which no response-time getter
        // can express: it is the chain reaching a marking, not a job finishing
        // service.
        final int K = 6;
        final double lambda = 1, mu = 1.5;
        final int n = K + 1;
        Matrix Q = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            if (i < n - 1) {
                Q.set(i, i + 1, lambda);
            }
            if (i > 0) {
                Q.set(i, i - 1, mu);
            }
        }
        Q = Ctmc_makeinfgen.ctmc_makeinfgen(Q);

        Matrix pi0 = new Matrix(1, n);
        pi0.set(0, 0, 1.0);                  // start empty
        int[] target = {n - 1};              // the full buffer

        PassageMomentsResult pm = Ctmc_passage_moments.ctmc_passage_moments(Q, pi0, target, 3);
        double[] m = pm.m;
        System.out.printf("Time to fill an M/M/1/%d from empty (lambda=%g, mu=%g)%n", K, lambda, mu);
        System.out.printf("  mean            = %.6f%n", m[0]);
        System.out.printf("  variance        = %.6f%n", m[1] - m[0] * m[0]);
        System.out.printf("  coeff. of var.  = %.6f%n",
                Math.sqrt(m[1] - m[0] * m[0]) / m[0]);
        System.out.printf("  from state K-1  = %.6f (one arrival away)%n", pm.mall.get(n - 2, 0));

        double[] tset = linspace(0, 4 * m[0], 400);
        PassageCurve curve = Ctmc_passage_time.ctmc_passage_time(Q, pi0, target, tset);
        System.out.printf("  P(fill <= mean) = %.6f%n", interp1(tset, curve.F, m[0]));

        // The mean hitting time from every state at once, the CTMC twin of
        // dtmc_hitting_time.
        Matrix h = Ctmc_hitting_time.ctmc_hitting_time(Q, target);
        double[] hr = new double[n];
        for (int i = 0; i < n; i++) {
            hr[i] = Math.round(h.get(i, 0) * 1000.0) / 1000.0;
        }
        System.out.printf("  hitting times   = %s%n", Arrays.toString(hr));

        // 2. The same passage with a non-exponential sojourn (semi-Markov).
        // The embedded chain is unchanged; only the holding-time law moves.
        // Nothing in a generator can express this, which is why the semi-Markov
        // route exists.
        double[] rate = new double[n];
        for (int i = 0; i < n; i++) {
            rate[i] = -Q.get(i, i);
        }
        Matrix P = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            if (rate[i] > 0) {
                for (int j = 0; j < n; j++) {
                    P.set(i, j, Q.get(i, j) / rate[i]);
                }
                P.set(i, i, 0.0);
            } else {
                P.set(i, i, 1.0);
            }
        }
        // Deterministic sojourns of the same mean: same embedded chain, tighter law.
        Matrix hmom = new Matrix(n, 3);
        for (int i = 0; i < n; i++) {
            double d = 1.0 / rate[i];
            hmom.set(i, 0, d);
            hmom.set(i, 1, d * d);
            hmom.set(i, 2, d * d * d);
        }
        double[] mD = Smp_passage_moments.smp_passage_moments(P, hmom, pi0, target, 3).m;
        System.out.printf("%nSame embedded chain, DETERMINISTIC sojourns of equal mean:%n");
        System.out.printf("  mean            = %.6f (unchanged, as it must be)%n", mD[0]);
        System.out.printf("  coeff. of var.  = %.6f (was %.6f)%n",
                Math.sqrt(mD[1] - mD[0] * mD[0]) / mD[0],
                Math.sqrt(m[1] - m[0] * m[0]) / m[0]);

        // 3. The cycle time of the tree-like network of Fig. 6 of the paper.
        double[] mu6 = {3, 5, 4, 6, 2, 1};
        double p12 = 0.2, p13 = 0.5, p14 = 0.3;
        double[] v = {1, p12, p13, p14, p12, p14};
        int N = 18;
        List<int[]> paths = new ArrayList<int[]>();
        paths.add(new int[]{0, 2});
        paths.add(new int[]{0, 1, 4});
        paths.add(new int[]{0, 3, 5});
        double[] pathprob = {p13, p12, p14};
        double[] tt = linspace(0, 40, 161);
        PfqnCycletResult cyc = Pfqn_cyclet_ofree.pfqn_cyclet_ofree(v, mu6, N, paths, tt,
                "auto", 3, pathprob, "euler", Pfqn_cyclet_ofree.DEFAULT_TOL);
        System.out.printf("%nTree network of Fig. 6, N = %d customers%n", N);
        System.out.printf("  moments  = %.5f  %.4f  %.3f%n",
                cyc.mom[0], cyc.mom[1], cyc.mom[2]);
        System.out.printf("  paper    = 6.12717  53.3067  612.887%n");
        System.out.printf("  routes   = %s%n", String.join(", ", cyc.method));
        System.out.printf("  P(cycle <= mean) = %.6f%n", interp1(tt, cyc.F, cyc.mom[0]));
    }

    /**
     * Security questions asked as first passages with a TABOO set
     * (passage_attackgraph.m): the passage into a target set B counts only if
     * the chain does not enter the taboo set C first. In the CSL notation of
     * Baier, Haverkort, Hermanns and Katoen (IEEE TSE 2003) this is the
     * time-bounded until P=?[ !C U&lt;=t B ].
     *
     * <p>Part 1 is a timed attack graph. Its state is the set of security
     * conditions the attacker holds; the attacker starts with a foothold on the
     * web server. Two exploits race to a database account (an OR), phishing
     * yields a credential, and privilege escalation needs BOTH the account and
     * the credential (an AND) to reach root. An intrusion detection system (IDS)
     * raises the alarm at a constant rate. Conditions are never lost, so the
     * reachable state space is the lattice of condition sets and is built here
     * directly.</p>
     *
     * <p>Part 2 asks the same kind of question of a queueing model: a flooding
     * attack leaves a backlog in a finite buffer, and the question is whether the
     * buffer overflows before the server clears the backlog. Here the state sets
     * are named by predicates over the model's aggregated state, and SolverCTMC
     * answers directly.</p>
     */
    public static void passage_attackgraph() {
        // 1. Timed attack graph
        // condition bits: 0 = cred, 1 = dbuser, 2 = root, 3 = detected
        for (double idsRate : new double[]{0.05, 0.10}) {
            // each exploit: preconditions, postcondition, rate [1/h]
            int[][] pre = {{}, {}, {}, {0, 1}, {}};      // phish, sqli, rce, privesc, ids
            int[] post = {0, 1, 1, 2, 3};
            double[] rate = {0.30, 0.50, 0.20, 0.40, idsRate};
            List<int[]> S = new ArrayList<int[]>();
            Matrix Q = attackChain(pre, post, rate, 4, S);
            int n = S.size();
            Matrix pi0 = new Matrix(1, n);
            List<Integer> rootL = new ArrayList<Integer>();
            List<Integer> detL = new ArrayList<Integer>();
            for (int i = 0; i < n; i++) {
                int[] c = S.get(i);
                if (c[0] + c[1] + c[2] + c[3] == 0) {
                    pi0.set(0, i, 1.0);              // nothing held but the foothold
                }
                if (c[2] == 1) {
                    rootL.add(i);                    // target: root obtained
                } else if (c[3] == 1) {
                    detL.add(i);                     // taboo: alarm raised before root
                }
            }
            int[] root = toArray(rootL);
            int[] detected = toArray(detL);

            double[] tset = {1, 6, 24, Double.POSITIVE_INFINITY};
            CtmcPassageTaboo Fu = Ctmc_passage_taboo.ctmc_passage_taboo(Q, pi0, root, detected, tset);
            CtmcPassageTaboo Fa = Ctmc_passage_taboo.ctmc_passage_taboo(Q, pi0, root, new int[0], tset);
            double[] mu = Ctmc_passage_taboo_moments.ctmc_passage_taboo_moments(Q, pi0, root, detected, 2).m;
            double mttsf = Ctmc_passage_moments.ctmc_passage_moments(Q, pi0, root, 1).m[0];

            System.out.printf("Attack graph, %d states, IDS alarm rate %.2f/h%n", n, idsRate);
            System.out.printf("  t [h]   P(root before alarm by t)   P(root by t)%n");
            for (int i = 0; i < tset.length; i++) {
                String ts = Double.isInfinite(tset[i]) ? "Inf" : g(tset[i]);
                System.out.printf("  %-7s %-27.6f %.6f%n", ts, Fu.F[i], Fa.F[i]);
            }
            System.out.printf("  mean time to root, given no alarm first = %.4f h (st.dev. %.4f h)%n",
                    mu[0], Math.sqrt(mu[1] - mu[0] * mu[0]));
            System.out.printf("  mean time to root (MTTSF)               = %.4f h%n%n", mttsf);
        }

        // 2. Flooding a finite buffer
        // M/M/1/K web server; a flood has left 3 requests queued. Does the buffer
        // fill (requests start being dropped) before the backlog is cleared?
        final double lambda = 1.2, mu = 1.0;
        final int K = 8, n0 = 3;
        Network model = new Network("flood");
        Source source = new Source(model, "Attacker");
        Queue server = new Queue(model, "WebServer", SchedStrategy.FCFS);
        Sink sink = new Sink(model, "Sink");
        OpenClass req = new OpenClass(model, "Request");
        source.setArrival(req, new Exp(lambda));
        server.setService(req, new Exp(mu));
        server.setNumberOfServers(1);
        server.setCapacity(K);
        model.link(Network.serialRouting(req, source, server, sink));

        SolverCTMC solver = new SolverCTMC(model, "cutoff", K, "verbose", jline.VerboseLevel.SILENT);
        // One class: the aggregated state row holds one population per station.
        final int q = server.getStationIdx();
        Predicate<Matrix> backlog = s -> s.get(0, q) == n0;
        Predicate<Matrix> full = s -> s.get(0, q) == K;
        Predicate<Matrix> cleared = s -> s.get(0, q) == 0;

        SolverCTMC.FirstPassageResult out =
                solver.getCdfFirstPassT(backlog, full, cleared, new double[]{5, 20, Double.POSITIVE_INFINITY});
        SolverCTMC.FirstPassageMomentsResult mom = solver.getFirstPassTMoments(backlog, full, 1, cleared);
        // gambler's ruin: probability of hitting K before 0 from n0
        double r = mu / lambda;
        double pExact = (1 - Math.pow(r, n0)) / (1 - Math.pow(r, K));
        // the per-state probability, listed by backlog level 0..K
        Matrix agg = solver.getStateSpaceAggr();
        double[] pLevel = new double[K + 1];
        for (int i = 0; i < agg.getNumRows(); i++) {
            pLevel[(int) agg.get(i, q)] = Math.round(mom.pB.get(i, 0) * 1e4) / 1e4;
        }
        System.out.printf("Flooded M/M/1/%d, lambda=%s, mu=%s, backlog %d%n", K, g(lambda), g(mu), n0);
        System.out.printf("  P(buffer full before backlog cleared, by t=5)  = %.6f%n", out.RD.get(0, 0));
        System.out.printf("  P(buffer full before backlog cleared, by t=20) = %.6f%n", out.RD.get(1, 0));
        System.out.printf("  P(buffer full before backlog cleared, ever)    = %.6f (gambler's ruin %.6f)%n",
                out.reachProb, pExact);
        System.out.printf("  mean time to fill, given it fills first        = %.4f%n", mom.m.get(0, 0));
        System.out.printf("  same probability from every backlog level      = %s%n", Arrays.toString(pLevel));
    }

    /**
     * The attack model of J. Soikkeli, G. Casale, L. Munoz-Gonzalez, E. C. Lupu,
     * "Redundancy Planning for Cost Efficient Resilience to Cyber Attacks", IEEE
     * TDSC 2023, Sec. 5.2-5.4, solved as first passages with a TABOO set
     * (passage_attackgraph_redundancy.m).
     *
     * <p>Each attack scenario is a fixed plan of exploits. Step k takes an
     * exponential time of mean tau (24 h for a first exploit, 6 h when the
     * vulnerability was already used elsewhere, 4 h to repeat a privilege on
     * another server of the same type) and is detected with probability pd, which
     * SPLITS its rate: (1-pd)/tau onward, pd/tau into "contained after k-1 steps".
     * The first step, launched from outside, is never detected; in Case 1 neither
     * are the repeats on identical servers. Scenarios have weight 1/3, and on a
     * diversified allocation the attacker can exploit the regular servers, the
     * alternative ones or both, again 1/3 each. Both enter through the initial
     * distribution.</p>
     *
     * <p>Every end state of the chain is an attack OUTCOME. Its weight w_M is the
     * probability of reaching it before any other end state (the others are the
     * taboo set), and the conditional mean passage time is the time at which the
     * attacker launches the disruption. The weights do not depend on tau, so they
     * must equal the paper's (1-pd)^(m-1)*pd products, which is checked below.</p>
     *
     * <p>Allocation x = [SA, SAA, SD, DB]: regular and alternative application
     * servers, database servers, databases. Privileges: P1/P2 user/admin WebLogic,
     * P3 user LAN, P4 server admin, P5/P6 user/admin OS of an application server,
     * P7 DB admin, P8/P9 user/admin OS of a database server, P11 admin Oracle; an A
     * suffix marks the alternative server type. Disruptive privileges: P2, P6
     * (SA), P2A, P6A (SAA), P9 (SD), P11 (DB).</p>
     */
    public static void passage_attackgraph_redundancy() {
        double pd = 0.3;
        for (int[] x : new int[][]{{2, 0, 3, 1}, {2, 2, 3, 1}}) {
            for (int caseNo = 1; caseNo <= 2; caseNo++) {
                redundancyReport(x, pd, caseNo);
            }
        }
    }

    /** One exploit step: privilege obtained on server copy of the given type. */
    private static final class AttackStep {
        final String priv, type;
        final int copy;
        final double tau;
        final boolean rep;

        AttackStep(String priv, String type, int copy, double tau, boolean rep) {
            this.priv = priv;
            this.type = type;
            this.copy = copy;
            this.tau = tau;
            this.rep = rep;
        }
    }

    /** An end state of the attack chain, its exact weight and the servers it disrupts. */
    static final class AttackOutcome { // shared with RandomEnvExamples.renv_lqn_attackgraph
        final int state;
        final double wexact;
        final int[] down;

        AttackOutcome(int state, double wexact, int[] down) {
            this.state = state;
            this.wexact = wexact;
            this.down = down;
        }
    }

    private static void redundancyReport(int[] x, double pd, int caseNo) {
        List<AttackOutcome> outc = new ArrayList<AttackOutcome>();
        Matrix[] qp = redundancyChain(x, pd, caseNo, outc);
        Matrix Q = qp[0], pi0 = qp[1];
        int no = outc.size();
        double[] w = new double[no];
        double[] tm = new double[no];
        double sumw = 0, err = 0;
        int[][] avail = new int[no][4];
        for (int o = 0; o < no; o++) {
            int[] target = {outc.get(o).state};
            int[] others = new int[no - 1];
            for (int k = 0, j = 0; k < no; k++) {
                if (k != o) {
                    others[j++] = outc.get(k).state;
                }
            }
            w[o] = Ctmc_passage_taboo.ctmc_passage_taboo(Q, pi0, target, others, null).reachProb;
            tm[o] = Ctmc_passage_taboo_moments.ctmc_passage_taboo_moments(Q, pi0, target, others, 1).m[0];
            sumw += w[o];
            err = Math.max(err, Math.abs(w[o] - outc.get(o).wexact));
            for (int t = 0; t < 4; t++) {
                avail[o][t] = x[t] - outc.get(o).down[t];
            }
        }
        System.out.printf("Allocation %s, Case %d, pd = %.1f: %d outcomes, sum w = %.6f, max |w - (1-pd)^(m-1)*pd| = %.1e%n",
                Arrays.toString(x).replace(",", ""), caseNo, pd, no, sumw, err);
        System.out.printf("  available [SA SAA SD DB]   probability   mean time to disruption [h]%n");
        // distinct availability rows, printed in descending lexicographic order as in MATLAB
        List<int[]> rows = new ArrayList<int[]>();
        for (int[] a : avail) {
            boolean seen = false;
            for (int[] r : rows) {
                seen = seen || Arrays.equals(r, a);
            }
            if (!seen) {
                rows.add(a);
            }
        }
        rows.sort((a, b) -> {
            for (int t = 0; t < a.length; t++) {
                if (a[t] != b[t]) {
                    return Integer.compare(b[t], a[t]);
                }
            }
            return 0;
        });
        double pApp = 0, pDb = 0;
        for (int[] r : rows) {
            double pw = 0, pt = 0;
            for (int o = 0; o < no; o++) {
                if (Arrays.equals(avail[o], r)) {
                    pw += w[o];
                    pt += w[o] * tm[o];
                }
            }
            String rs = Arrays.toString(r).replace(",", "");
            if (Arrays.equals(r, x)) {
                System.out.printf("  %-26s %-13.4f (no disruption)%n", rs, pw);
            } else {
                System.out.printf("  %-26s %-13.4f %.1f%n", rs, pw, pt / pw);
            }
        }
        for (int o = 0; o < no; o++) {
            if (avail[o][0] + avail[o][1] == 0) {
                pApp += w[o];
            }
            if (avail[o][3] == 0) {
                pDb += w[o];
            }
        }
        System.out.printf("  P(application tier fully down) = %.4f, P(database down) = %.4f%n%n", pApp, pDb);
    }

    /**
     * One path per (scenario, capability) plan, with a detection exit after every
     * detectable step; the paths share nothing, so Q is block diagonal. Returns
     * {Q, pi0} and fills outc with the end states.
     */
    static Matrix[] redundancyChain(int[] x, double pd, int caseNo, List<AttackOutcome> outc) {
        List<List<AttackStep>> plans = new ArrayList<List<AttackStep>>();
        List<Double> weights = new ArrayList<Double>();
        attackPlans(x, plans, weights);
        int n = 0;
        List<int[]> arcs = new ArrayList<int[]>();
        List<Double> vals = new ArrayList<Double>();
        List<Integer> start = new ArrayList<Integer>();
        for (int p = 0; p < plans.size(); p++) {
            List<AttackStep> steps = plans.get(p);
            int s = n++;                                // state before the first step
            start.add(s);
            double wsurv = weights.get(p);
            for (int k = 0; k < steps.size(); k++) {
                double rate = 1.0 / steps.get(k).tau;
                boolean detectable = k > 0 && (!steps.get(k).rep || caseNo == 2);
                int nxt = n++;
                if (detectable) {
                    int det = n++;
                    arcs.add(new int[]{s, nxt});
                    vals.add((1 - pd) * rate);
                    arcs.add(new int[]{s, det});
                    vals.add(pd * rate);
                    outc.add(new AttackOutcome(det, wsurv * pd, disrupted(steps.subList(0, k), x)));
                    wsurv *= 1 - pd;
                } else {
                    arcs.add(new int[]{s, nxt});
                    vals.add(rate);
                }
                s = nxt;
            }
            outc.add(new AttackOutcome(s, wsurv, disrupted(steps, x)));
        }
        Matrix Q = new Matrix(n, n);
        for (int k = 0; k < arcs.size(); k++) {
            int[] ij = arcs.get(k);
            Q.set(ij[0], ij[1], Q.get(ij[0], ij[1]) + vals.get(k));
        }
        Matrix pi0 = new Matrix(1, n);
        for (int p = 0; p < start.size(); p++) {
            pi0.set(0, start.get(p), weights.get(p));
        }
        return new Matrix[]{Ctmc_makeinfgen.ctmc_makeinfgen(Q), pi0};
    }

    /**
     * Scenario 1: WebLogic exploits on the application servers. Scenario 2: the
     * database through the admin LAN. Scenario 3: the application servers through
     * their OS, then the database, reusing V4-V6.
     */
    private static void attackPlans(int[] x, List<List<AttackStep>> plans, List<Double> weights) {
        String[] caps = x[1] > 0 ? new String[]{"reg", "alt", "both"} : new String[]{"reg"};
        List<AttackStep> st = new ArrayList<AttackStep>();
        List<String> used = new ArrayList<String>();
        attackStep(st, used, new String[]{"P3"}, new String[]{"V3"}, "net", 1);    // never used by scenario 1
        for (String cap : caps) {
            double wc = 1.0 / 3 / caps.length;
            List<AttackStep> st1 = new ArrayList<AttackStep>();
            saPart(st1, new ArrayList<String>(), x, cap, new String[]{"P1", "P2"}, new String[]{"V1", "V2"},
                    new String[]{"P1A", "P2A"}, new String[]{"V1A", "V2A"});
            plans.add(st1);
            weights.add(wc);
            List<AttackStep> st3 = new ArrayList<AttackStep>(st);
            List<String> used3 = new ArrayList<String>(used);
            attackStep(st3, used3, new String[]{"P4"}, new String[]{"V4"}, "net", 1);
            saPart(st3, used3, x, cap, new String[]{"P5", "P6"}, new String[]{"V5", "V6"},
                    new String[]{"P5A", "P6A"}, new String[]{"V5A", "V6A"});
            dbPart(st3, used3, x);
            plans.add(st3);
            weights.add(wc);
        }
        List<AttackStep> st2 = new ArrayList<AttackStep>(st);
        dbPart(st2, new ArrayList<String>(used), x);                              // no diversified server on this path
        plans.add(st2);
        weights.add(1.0 / 3);
    }

    private static void saPart(List<AttackStep> st, List<String> used, int[] x, String cap,
                               String[] preg, String[] vreg, String[] palt, String[] valt) {
        if (cap.equals("reg") || cap.equals("both")) {
            attackStep(st, used, preg, vreg, "SA", x[0]);
        }
        if (cap.equals("alt") || cap.equals("both")) {
            attackStep(st, used, palt, valt, "SAA", x[1]);
        }
    }

    private static void dbPart(List<AttackStep> st, List<String> used, int[] x) {
        attackStep(st, used, new String[]{"P7"}, new String[]{"V4"}, "net", 1);
        attackStep(st, used, new String[]{"P8", "P9"}, new String[]{"V5", "V6"}, "SD", 1);  // one DB server is a stepping stone
        attackStep(st, used, new String[]{"P11"}, new String[]{"V9"}, "DB", x[3]);
    }

    /** Obtain PRIVS on COPIES servers of TYPE, one server after the other. */
    private static void attackStep(List<AttackStep> st, List<String> used, String[] privs, String[] vulns,
                                   String type, int copies) {
        for (int j = 1; j <= copies; j++) {
            for (int q = 0; q < privs.length; q++) {
                double tau;
                if (j > 1) {
                    tau = 4;                          // same exploit on an identical server
                } else if (used.contains(vulns[q])) {
                    tau = 6;                          // vulnerability already exploited elsewhere
                } else {
                    tau = 24;
                }
                st.add(new AttackStep(privs[q], type, j, tau, j > 1));
                used.add(vulns[q]);
            }
        }
    }

    /** Servers made unavailable by the disruptive privileges held: [SA SAA SD DB]. */
    private static int[] disrupted(List<AttackStep> steps, int[] x) {
        String[][] privs = {{"P2", "P6"}, {"P2A", "P6A"}, {"P9"}, {"P11"}};
        String[] types = {"SA", "SAA", "SD", "DB"};
        int[] down = new int[4];
        for (int t = 0; t < 4; t++) {
            boolean[] hit = new boolean[x[t]];
            for (AttackStep a : steps) {
                if (Arrays.asList(privs[t]).contains(a.priv) && a.type.equals(types[t])) {
                    hit[a.copy - 1] = true;
                }
            }
            for (boolean h : hit) {
                down[t] += h ? 1 : 0;
            }
        }
        return down;
    }

    /**
     * Generator of a monotone attack graph over the condition sets reachable from
     * the empty set: an exploit fires when its preconditions are held and its
     * postcondition is not. Fills S with the 0/1 condition vector of each state.
     */
    private static Matrix attackChain(int[][] pre, int[] post, double[] rate, int ncond, List<int[]> S) {
        Map<String, Integer> index = new HashMap<String, Integer>();
        S.add(new int[ncond]);
        index.put(Arrays.toString(S.get(0)), 0);
        List<int[]> arcs = new ArrayList<int[]>();
        List<Double> vals = new ArrayList<Double>();
        for (int i = 0; i < S.size(); i++) {
            for (int e = 0; e < post.length; e++) {
                boolean enabled = S.get(i)[post[e]] == 0;
                for (int c : pre[e]) {
                    enabled = enabled && S.get(i)[c] == 1;
                }
                if (!enabled) {
                    continue;
                }
                int[] s = S.get(i).clone();
                s[post[e]] = 1;
                Integer j = index.get(Arrays.toString(s));
                if (j == null) {
                    S.add(s);
                    j = S.size() - 1;
                    index.put(Arrays.toString(s), j);
                }
                arcs.add(new int[]{i, j});
                vals.add(rate[e]);
            }
        }
        int n = S.size();
        Matrix Q = new Matrix(n, n);
        for (int k = 0; k < arcs.size(); k++) {
            int[] ij = arcs.get(k);
            Q.set(ij[0], ij[1], Q.get(ij[0], ij[1]) + vals.get(k));
        }
        return Ctmc_makeinfgen.ctmc_makeinfgen(Q);
    }

    /** The shortest decimal form of x, as MATLAB's %g prints it. */
    private static String g(double x) {
        return java.math.BigDecimal.valueOf(x).stripTrailingZeros().toPlainString();
    }

    private static int[] toArray(List<Integer> l) {
        int[] out = new int[l.size()];
        for (int i = 0; i < out.length; i++) {
            out[i] = l.get(i);
        }
        return out;
    }

    /** The MATLAB linspace, as an array of npts points from a to b inclusive. */
    private static double[] linspace(double a, double b, int npts) {
        double[] t = new double[npts];
        for (int i = 0; i < npts; i++) {
            t[i] = a + (b - a) * i / (npts - 1.0);
        }
        return t;
    }

    /** Linear interpolation of y on the increasing grid x, the MATLAB interp1. */
    private static double interp1(double[] x, double[] y, double xq) {
        if (xq <= x[0]) {
            return y[0];
        }
        if (xq >= x[x.length - 1]) {
            return y[y.length - 1];
        }
        int k = Arrays.binarySearch(x, xq);
        if (k >= 0) {
            return y[k];
        }
        k = -k - 2;
        double w = (xq - x[k]) / (x[k + 1] - x[k]);
        return y[k] + w * (y[k + 1] - y[k]);
    }

    public static void main(String[] args) {
        passage_firstpassage();
        System.out.println();
        passage_attackgraph();
        System.out.println();
        passage_attackgraph_redundancy();
    }
}
