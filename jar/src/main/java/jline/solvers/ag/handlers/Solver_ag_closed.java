/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.ag.handlers;

import jline.api.mc.Dtmc_solve;
import jline.io.ErrorId;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.line_warning;

/**
 * Population-conditioned marginals of every closed chain (MATLAB
 * {@code closed_chain_condition} in solver_ag.m).
 *
 * <p>The INAP estimators read a reversed rate off an ISOLATED component, and an
 * isolated closed component neither knows the chain population nor sees the
 * traffic equations. Left alone, the marginals do not sum to N_c and the
 * throughputs do not balance around a cycle (ag_closed_network, N = 10:
 * populations summing to 10.61, throughputs 1.4568 against 0.99485).</p>
 *
 * <p>For every closed chain whose components synchronize only with each other
 * through positive actions, the answer is replaced by the RCAT product form
 * restricted to the chain population. The convolution runs over STATIONS, not
 * over (station, class) components, because classes of one chain at one station
 * share its server:</p>
 * <ol>
 *   <li>x_a = s * v_ACT(a) * p_a, with v the visit ratios of the routing among
 *       the chain's components and s a throughput scale;</li>
 *   <li>each station gets level masses M_i(n) for the chain population n held
 *       there: a product-form single server (PS or LCFS-PR, or FCFS or SIRO
 *       with exponential service and equal rates) gives M_i(n) = rho_i^n, an
 *       infinite server M_i(n) = rho_i^n / n!, with rho_i = sum_r s v_ir / mu_ir
 *       and 1/mu_ir the mean service time; any other single server holding ONE
 *       chain class uses its isolated component solved at those rates;</li>
 *   <li>prod_i M_i(n_i) is conditioned on sum_i n_i = N_c by convolution,
 *       P_i(n) = M_i(n) G_{-i}(N_c - n) / G(N_c), and at an aggregated station
 *       the split across classes is multinomial with p_r = rho_ir / rho_i;</li>
 *   <li>s is moved until G(N_c - 1) / G(N_c) = 1 (a warning if it does not
 *       converge within maxiter).</li>
 * </ol>
 * <p>EXACT (equal to the product form of the chain, e.g. exact MVA) when every
 * station the chain visits serves no class outside the chain, is an infinite
 * server or a PS or LCFS-PR single server (any service law), or else is a single
 * server with exponential service where several chain classes meet only under
 * FCFS or SIRO with equal rates, and no signal, catastrophe or external removal
 * reaches the chain.</p>
 * <p>APPROXIMATE, with a warning, otherwise: a non-exponential component alone
 * at a single server that is not PS or LCFS-PR, or a station also serving
 * classes outside the chain, is conditioned as above (population and flow
 * balance hold, the marginals are not exact); several chain classes at a single
 * server that is not a product-form station, or a chain touched by signals or
 * losing jobs outside its components, keeps the unconditioned INAP answer.</p>
 * <p>The components of an aggregated station get their (QLen, Util, Tput) in
 * {@link INAPResult#ovr}: there a component's own marginal cannot give the
 * utilization, since its class holds the server only for the share p_r of the
 * busy time.</p>
 */
public final class Solver_ag_closed {
    private Solver_ag_closed() {}

    private static final String MFILENAME = "solver_ag";

    public static INAPResult condition(NetworkStruct sn, INAPResult res, RCATModel rcat,
                                       double tol, int maxiter) {
        int A = rcat.actionMap.size();
        int nproc = rcat.N.length;
        if (A == 0 || nproc == 0 || res.pi == null || res.pi.size() < nproc) {
            return res;
        }
        int K = sn.nclasses;
        Matrix[] Aa = new Matrix[A];
        Matrix[] Pb = new Matrix[A];
        int[] ACT = new int[A];
        int[] PSV = new int[A];
        boolean[] isNeg = new boolean[A];
        for (int a = 0; a < A; a++) {
            Aa[a] = rcat.R[a][0];
            Pb[a] = rcat.R[a][1];
            ACT[a] = (int) rcat.AP.get(a, 0);
            PSV[a] = (int) rcat.AP.get(a, 1);
            isNeg[a] = rcat.actionMap.get(a).isNegative;
        }
        Matrix[] L = new Matrix[nproc];
        int[] procStat = new int[nproc];
        int[] procClass = new int[nproc];
        for (int k = 0; k < nproc; k++) {
            L[k] = rcat.R[A][k];
        }
        for (int ist = 0; ist < sn.nstations; ist++) {
            for (int r = 0; r < K; r++) {
                int p = (int) rcat.processMap.get(ist, r);
                if (p >= 0 && p < nproc) {
                    procStat[p] = ist;
                    procClass[p] = r;
                }
            }
        }
        Matrix x = res.x.copy();
        List<Matrix> pi = new ArrayList<Matrix>(res.pi);
        double[][] ovr = new double[nproc][3];
        for (double[] row : ovr) Arrays.fill(row, Double.NaN);

        for (ChainLayout lay : layout(sn)) {
            int c = lay.chain;
            int Nc = lay.Nc;
            int[] pos = new int[nproc];
            List<Integer> kc = new ArrayList<Integer>();
            for (int k = 0; k < nproc; k++) {
                pos[k] = -1;
                if (sn.chains.get(c, procClass[k]) > 0) {
                    pos[k] = kc.size();
                    kc.add(k);
                }
            }
            if (kc.isEmpty()) continue;
            int nk = kc.size();
            boolean[] touch = new boolean[A];
            boolean any = false;
            boolean eligible = true;
            double[][] P = new double[nk][nk];
            for (int a = 0; a < A; a++) {
                touch[a] = pos[ACT[a]] >= 0 || pos[PSV[a]] >= 0;
                if (!touch[a]) continue;
                any = true;
                if (isNeg[a] || pos[ACT[a]] < 0 || pos[PSV[a]] < 0) {
                    eligible = false;
                } else {
                    P[pos[ACT[a]]][pos[PSV[a]]] += rcat.actionMap.get(a).prob;
                }
            }
            if (!any) continue;  // self-looping chain: no synchronization
            for (int i = 0; i < nk; i++) {
                int k = kc.get(i);
                int idx = procStat[k] * K + procClass[k];
                P[i][i] += sn.rt.get(idx, idx);
                if (rcat.extsig != null && rcat.extsig[k]) eligible = false;
            }
            for (int i = 0; i < nk && eligible; i++) {
                double rs = 0.0;
                for (int j = 0; j < nk; j++) rs += P[i][j];
                if (Math.abs(rs - 1.0) > 1e-10) eligible = false;
            }
            if (!eligible) {
                if (Nc > 1 && lay.kind.contains("inf")) {
                    // left unconditioned, the infinite server would be answered as a
                    // single server; infSupportsReason should have refused
                    line_error(ErrorId.unsupported("Structure"), MFILENAME, "Closed chain " + (c + 1)
                            + " visits an infinite-server station and interacts with signals or loses "
                            + "jobs outside its components, so it cannot be conditioned on its "
                            + "population; its single-server components would answer for a different "
                            + "model. Use SolverMVA, SolverNC or SolverCTMC.");
                }
                line_warning(MFILENAME, "Closed chain " + (c + 1) + " interacts with signals or loses jobs "
                        + "outside its components; its RCAT marginals are not conditioned on the chain "
                        + "population, so population and flow balance are approximate.");
                continue;
            }
            if (!lay.blocked.isEmpty()) {
                if (Nc > 1 && lay.kind.contains("inf")) {
                    line_error(ErrorId.unsupported("Structure"), MFILENAME, "Closed chain " + (c + 1)
                            + " visits an infinite-server station but cannot be conditioned on its "
                            + "population: " + lay.blocked.get(0) + ". Use SolverMVA, SolverNC or "
                            + "SolverCTMC.");
                }
                line_warning(MFILENAME, "Closed chain " + (c + 1) + ": " + lay.blocked.get(0)
                        + ". Its RCAT marginals are not conditioned on the chain population, so its "
                        + "results are approximate.");
                continue;
            }
            if (!lay.approx.isEmpty()) {
                line_warning(MFILENAME, "Closed chain " + (c + 1) + ": " + lay.approx.get(0)
                        + ". Population and flow balance are exact, the marginals are approximate.");
            }
            Matrix Pm = new Matrix(nk, nk);
            for (int i = 0; i < nk; i++) {
                for (int j = 0; j < nk; j++) Pm.set(i, j, P[i][j]);
            }
            Matrix vm = Dtmc_solve.dtmc_solve(Pm);
            double[] v = new double[nk];
            double vmax = 0.0;
            for (int i = 0; i < nk; i++) {
                v[i] = vm.get(i);
                vmax = Math.max(vmax, v[i]);
            }
            for (int i = 0; i < nk; i++) v[i] /= vmax;

            // station groups, in station order
            List<Integer> gStat = new ArrayList<Integer>();
            List<String> gKind = new ArrayList<String>();
            List<List<Integer>> gMem = new ArrayList<List<Integer>>();
            for (int g = 0; g < lay.stations.size(); g++) {
                List<Integer> mem = new ArrayList<Integer>();
                for (int i = 0; i < nk; i++) {
                    if (procStat[kc.get(i)] == lay.stations.get(g)) mem.add(i);
                }
                if (mem.isEmpty()) continue;
                gStat.add(lay.stations.get(g));
                gKind.add(lay.kind.get(g));
                gMem.add(mem);
            }
            int nst = gStat.size();
            double[] demand = new double[nk];
            for (int i = 0; i < nk; i++) {
                int k = kc.get(i);
                demand[i] = v[i] / sn.rates.get(procStat[k], procClass[k]);
            }
            double[] nfact = new double[Nc + 1];
            nfact[0] = 1.0;
            for (int n = 1; n <= Nc; n++) nfact[n] = nfact[n - 1] * n;

            // initial scale: the asymptotic throughput bound min_k mu_k / v_k
            double s = Double.POSITIVE_INFINITY;
            for (int i = 0; i < nk; i++) {
                int k = kc.get(i);
                if (v[i] > 0) s = Math.min(s, sn.rates.get(procStat[k], procClass[k]) / v[i]);
            }
            double[][] m = new double[nk][Nc + 1];
            double[][] Ms = new double[nst][Nc + 1];
            Matrix[] pik = new Matrix[nk];
            double[] G = new double[Nc + 1];
            double gamma = Double.NaN;
            boolean converged = false;
            for (int it = 0; it < maxiter; it++) {
                for (int a = 0; a < A; a++) {
                    if (touch[a]) {
                        x.set(a, 0, s * v[pos[ACT[a]]] * rcat.actionMap.get(a).prob);
                    }
                }
                for (int i = 0; i < nk; i++) {
                    int k = kc.get(i);
                    Matrix Qk = Solver_ag_inap.agentGenerator(k, x, Aa, Pb, L, ACT, PSV, A, rcat.N);
                    pik[i] = Solver_ag_inap.agentStationary(Qk, rcat, k);
                    Arrays.fill(m[i], 0.0);
                    for (int st = 0; st < rcat.N[k]; st++) {
                        m[i][rcat.level[k][st]] += pik[i].get(0, st);
                    }
                }
                for (int g = 0; g < nst; g++) {
                    if ("single".equals(gKind.get(g))) {
                        System.arraycopy(m[gMem.get(g).get(0)], 0, Ms[g], 0, Nc + 1);
                    } else {
                        double rho = 0.0;
                        for (int i : gMem.get(g)) rho += demand[i];
                        rho *= s;
                        boolean inf = "inf".equals(gKind.get(g));
                        for (int n = 0; n <= Nc; n++) {
                            Ms[g][n] = Math.pow(rho, n) / (inf ? nfact[n] : 1.0);
                        }
                    }
                }
                G = convolveAll(Ms, -1, Nc);
                gamma = G[Nc - 1] / G[Nc];
                if (Math.abs(gamma - 1.0) < tol) {
                    converged = true;
                    break;
                }
                s = s * gamma;
            }
            if (!converged) {
                line_warning(MFILENAME, String.format("Closed chain %d: the throughput scale did not "
                        + "converge in %d iterations (|G(N-1)/G(N) - 1| = %.3g > tol = %.3g); its "
                        + "conditioned marginals do not balance flow exactly.", c + 1, maxiter,
                        Math.abs(gamma - 1.0), tol));
            }
            for (int g = 0; g < nst; g++) {
                double[] Gm = convolveAll(Ms, g, Nc);
                if ("single".equals(gKind.get(g))) {
                    int i = gMem.get(g).get(0);
                    int k = kc.get(i);
                    Matrix cond = new Matrix(1, rcat.N[k]);
                    for (int st = 0; st < rcat.N[k]; st++) {
                        cond.set(0, st, pik[i].get(0, st) * Gm[Nc - rcat.level[k][st]] / G[Nc]);
                    }
                    pi.set(k, cond);
                    continue;
                }
                double[] Pst = new double[Nc + 1];
                double qst = 0.0;
                for (int n = 0; n <= Nc; n++) {
                    Pst[n] = Ms[g][n] * Gm[Nc - n] / G[Nc];
                    qst += n * Pst[n];
                }
                double busy = 1.0 - Pst[0];
                double tot = 0.0;
                for (int i : gMem.get(g)) tot += demand[i];
                for (int i : gMem.get(g)) {
                    int k = kc.get(i);
                    double p = tot > 0 ? demand[i] / tot : 0.0;
                    // multinomial thinning of the station population to class k
                    double[] Pk = new double[Nc + 1];
                    for (int j = 0; j <= Nc; j++) {
                        for (int n = j; n <= Nc; n++) {
                            Pk[j] += Pst[n] * binom(n, j) * Math.pow(p, j) * Math.pow(1.0 - p, n - j);
                        }
                    }
                    Matrix cond = new Matrix(1, rcat.N[k]);
                    for (int st = 0; st < rcat.N[k]; st++) {
                        int lv = rcat.level[k][st];
                        if (m[i][lv] > 0) cond.set(0, st, pik[i].get(0, st) * Pk[lv] / m[i][lv]);
                    }
                    pi.set(k, cond);
                    double mu = sn.rates.get(procStat[k], procClass[k]);
                    double qk = p * qst;
                    double uk = "inf".equals(gKind.get(g)) ? qk : p * busy;
                    ovr[k][0] = qk;
                    ovr[k][1] = uk;
                    ovr[k][2] = mu * uk;
                }
            }
        }
        INAPResult out = new INAPResult(x, pi, res.Q, res.iter, res.rhoProc, res.isGeomProc,
                res.geomData, res.rcatRes);
        out.ovr = ovr;
        return out;
    }

    private static double binom(int n, int j) {
        double b = 1.0;
        for (int t = 1; t <= j; t++) b = b * (n - j + t) / t;
        return b;
    }

    /**
     * Why the RCAT decomposition cannot serve an infinite-server station of this
     * model, or null when it can (MATLAB ag_inf_supports).
     *
     * <p>EVERY RCAT COMPONENT IS A SINGLE-SERVER QBD: build_rcat never reads
     * sn.sched or sn.nservers, so a Delay is decomposed as an M/PH/1 queue (and
     * 'inapinf' returns its geometric marginal). A CLOSED chain is conditioned,
     * the infinite server getting the level masses rho^n / n! (layout kind
     * "inf"), which needs no blocked station in the chain and no signal class
     * in the model (a negative action reaching the chain makes the conditioning
     * skip it; {@link #condition} raises if it would still skip such a chain).
     * An OPEN class is refused: nothing conditions it, so the component serves
     * at mu where the station serves at n*mu (an open Source -&gt; Delay(1) at
     * lambda = 0.5 reported 1.0 jobs at the Delay against the exact 0.5). A
     * self-looping class is exempt, being reported from sn.njobs. The CHAIN
     * population decides, because of class switching.
     */
    public static String infSupportsReason(NetworkStruct sn) {
        boolean anySignal = false;
        if (sn.issignal != null) {
            for (int r = 0; r < sn.nclasses; r++) {
                if (sn.issignal.get(r, 0) > 0) anySignal = true;
            }
        }
        List<ChainLayout> lay = null;
        for (int ist = 0; ist < sn.nstations; ist++) {
            if (sn.sched.get(sn.stations.get(ist)) != SchedStrategy.INF) continue;
            for (int r = 0; r < sn.nclasses; r++) {
                boolean slc = sn.isslc != null && sn.isslc.length() > r && sn.isslc.get(r) > 0;
                double rate = sn.rates.get(ist, r);
                if (slc || Double.isNaN(rate) || rate <= 0) continue;
                int c = -1;
                for (int cc = 0; cc < sn.chains.getNumRows(); cc++) {
                    if (sn.chains.get(cc, r) > 0) { c = cc; break; }
                }
                double popc = 0.0;
                for (int s = 0; s < sn.nclasses; s++) {
                    if (sn.chains.get(c, s) > 0) popc += sn.njobs.get(s);
                }
                if (Double.isInfinite(popc)) {
                    return "SolverAG decomposes every station into a single-server component "
                            + "(build_rcat never reads sn.nservers), and only a closed chain is "
                            + "conditioned back onto the infinite server, so the infinite-server "
                            + "station " + (ist + 1) + " cannot serve the open class " + (r + 1)
                            + ". Use SolverMVA, SolverNC or SolverCTMC.";
                }
                if (popc <= 1) continue;
                String pop = String.format("%g", popc);
                if (anySignal) {
                    return "SolverAG serves the infinite-server station " + (ist + 1) + " for the "
                            + "closed class " + (r + 1) + " (chain population " + pop + ") only by "
                            + "conditioning its chain on the population, and a signal class in the "
                            + "model can make that step skip the chain, leaving a single-server "
                            + "component in its place. Use SolverMVA, SolverNC or SolverCTMC.";
                }
                if (lay == null) lay = layout(sn);
                ChainLayout e = null;
                for (ChainLayout l : lay) {
                    if (l.chain == c) { e = l; break; }
                }
                if (e == null || !e.blocked.isEmpty()) {
                    String why = e == null ? "its chain is not conditioned on its population" : e.blocked.get(0);
                    return "SolverAG serves the infinite-server station " + (ist + 1) + " for the "
                            + "closed class " + (r + 1) + " (chain population " + pop + ") only by "
                            + "conditioning its chain on the population, which it cannot do here: "
                            + why + ". Use SolverMVA, SolverNC or SolverCTMC.";
                }
            }
        }
        return null;
    }

    /** How a closed chain sits on the stations (MATLAB closed_chain_layout). */
    static final class ChainLayout {
        int chain;
        int Nc;
        final List<Integer> stations = new ArrayList<Integer>();
        /** "single", "shared", "inf" or "blocked", per entry of stations. */
        final List<String> kind = new ArrayList<String>();
        /** Why the chain cannot be conditioned exactly at all. */
        final List<String> blocked = new ArrayList<String>();
        /** Why the conditioned answer is not the exact product form. */
        final List<String> approx = new ArrayList<String>();
    }

    /**
     * One entry per closed chain with a positive population: its stations, the
     * kind of each ("single" one chain class at a single server that is not PS
     * or LCFS-PR, "shared" a product-form single server, "inf" an infinite
     * server, "blocked" a server the chain cannot be conditioned at) and the
     * reasons the answer is not exact. Signals are judged on the RCAT model.
     */
    static List<ChainLayout> layout(NetworkStruct sn) {
        int M = sn.nstations;
        int K = sn.nclasses;
        List<ChainLayout> out = new ArrayList<ChainLayout>();
        boolean[][] hasProc = new boolean[M][K];
        for (int ist = 0; ist < M; ist++) {
            if (sn.nodetype.get((int) sn.stationToNode.get(ist)) == NodeType.Source) continue;
            for (int r = 0; r < K; r++) {
                boolean sig = sn.issignal != null && sn.issignal.get(r, 0) > 0;
                double rate = sn.rates.get(ist, r);
                hasProc[ist][r] = !sig && !Double.isNaN(rate) && !Double.isInfinite(rate) && rate > 0;
            }
        }
        for (int c = 0; c < sn.chains.getNumRows(); c++) {
            double popc = 0.0;
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) > 0) popc += sn.njobs.get(r);
            }
            if (Double.isInfinite(popc) || Double.isNaN(popc) || popc <= 0) continue;
            ChainLayout e = new ChainLayout();
            e.chain = c;
            e.Nc = (int) Math.round(popc);
            for (int ist = 0; ist < M; ist++) {
                List<Integer> cls = new ArrayList<Integer>();
                int foreign = -1;
                for (int r = 0; r < K; r++) {
                    if (!hasProc[ist][r]) continue;
                    if (sn.chains.get(c, r) > 0) cls.add(r);
                    else if (foreign < 0) foreign = r;
                }
                if (cls.isEmpty()) continue;
                e.stations.add(ist);
                String name = sn.nodenames.get((int) sn.stationToNode.get(ist));
                if (foreign >= 0) {
                    e.approx.add("station " + name + " also serves class " + sn.classnames.get(foreign)
                            + " outside the chain, and RCAT does not model a server shared across chains");
                }
                SchedStrategy sched = sn.sched.get(sn.stations.get(ist));
                boolean allExp = true;
                for (int r : cls) {
                    if (sn.phases == null || sn.phases.get(ist, r) != 1) allExp = false;
                }
                if (sched == SchedStrategy.INF || Double.isInfinite(sn.nservers.get(ist))) {
                    e.kind.add("inf");
                } else if (sched == SchedStrategy.PS || sched == SchedStrategy.LCFSPR) {
                    e.kind.add("shared");
                } else if (cls.size() == 1) {
                    e.kind.add("single");
                    if (!allExp) {
                        e.approx.add("class " + sn.classnames.get(cls.get(0)) + " at station " + name
                                + " is not exponential, so its population-conditioned marginal is not a "
                                + "product form");
                    }
                } else {
                    double mu0 = sn.rates.get(ist, cls.get(0));
                    boolean equal = true;
                    for (int r : cls) {
                        if (Math.abs(sn.rates.get(ist, r) - mu0) > 1e-12 * Math.abs(mu0)) equal = false;
                    }
                    if (allExp && equal && (sched == SchedStrategy.FCFS || sched == SchedStrategy.SIRO)) {
                        e.kind.add("shared");
                    } else {
                        e.kind.add("blocked");
                        StringBuilder names = new StringBuilder();
                        for (int r : cls) {
                            if (names.length() > 0) names.append(", ");
                            names.append(sn.classnames.get(r));
                        }
                        e.blocked.add("classes " + names + " of the chain share the single server of "
                                + "station " + name + ", which is not a product-form station (needs PS or "
                                + "LCFS-PR, or exponential service with equal rates under FCFS or SIRO)");
                    }
                }
            }
            out.add(e);
        }
        return out;
    }

    /** Convolution of the level masses of every row of M except SKIP, truncated at NC. */
    private static double[] convolveAll(double[][] M, int skip, int Nc) {
        double[] G = new double[Nc + 1];
        G[0] = 1.0;
        for (int i = 0; i < M.length; i++) {
            if (i == skip) continue;
            double[] H = new double[Nc + 1];
            for (int a = 0; a <= Nc; a++) {
                if (G[a] == 0.0) continue;
                for (int b = 0; a + b <= Nc; b++) {
                    H[a + b] += G[a] * M[i][b];
                }
            }
            G = H;
        }
        return G;
    }
}
