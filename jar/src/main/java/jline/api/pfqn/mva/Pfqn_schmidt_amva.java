/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.pfqn.mva;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.apache.commons.math3.util.CombinatoricsUtils;

import jline.io.Ret;
import jline.lang.constant.SchedStrategy;
import jline.util.PopulationLattice;
import jline.util.matrix.Matrix;

/**
 * Schmidt MVA algorithm for multi-class queueing networks with general scheduling
 * disciplines (INF, PS, FCFS, including class-dependent multi-server FCFS).
 *
 * <p>Port of matlab/src/api/pfqn/pfqn_schmidt.m and pfqn_schmidt_ext.m. Both take the
 * service DEMAND matrix D (M x R), as the MATLAB functions do; the pure service times
 * needed by the Bcn terms are recovered as D ./ v.</p>
 *
 * Reference: R. Schmidt, "An approximate MVA algorithm for exponential, class-dependent
 * multiple server stations," Performance Evaluation, vol. 29, no. 4, pp. 245-254, 1997.
 */
public final class Pfqn_schmidt_amva {

    private Pfqn_schmidt_amva() {}

    private static final double EPS = Math.ulp(1.0);

    /**
     * Schmidt's exact MVA, default visit ratios (ones).
     *
     * @param D     service demand matrix (M x R)
     * @param N     population vector (1 x R)
     * @param S     number of servers per station (M x 1, or M x R per class)
     * @param sched scheduling discipline per station
     */
    public static Ret.pfqnAMVASchmidt pfqn_schmidt(Matrix D, Matrix N, Matrix S, List<SchedStrategy> sched) {
        return pfqn_schmidt(D, N, S, null, sched);
    }

    /**
     * Schmidt's exact MVA for networks with general scheduling disciplines
     * ([XN,QN,UN,CN] = pfqn_schmidt(D,N,S,sched,v)).
     *
     * @param D     service demand matrix (M x R)
     * @param N     population vector (1 x R)
     * @param S     number of servers per station (M x 1, or M x R per class)
     * @param v     visit ratio matrix (M x R); null for ones
     * @param sched scheduling discipline per station
     * @return X (1 x R), Q (M x R), U (M x R) = D*X/nservers, C (M x R) residence times
     */
    public static Ret.pfqnAMVASchmidt pfqn_schmidt(
            Matrix D,
            Matrix N,
            Matrix S,
            Matrix v,
            List<SchedStrategy> sched) {
        int M = D.getNumRows();
        int R = D.getNumCols();

        Matrix XN = Matrix.zeros(1, R);
        Matrix UN = Matrix.zeros(M, R);
        Matrix CN = Matrix.zeros(M, R);
        Matrix QN = Matrix.zeros(M, R);
        List<Map<Object, Double>> PN = new ArrayList<Map<Object, Double>>();
        for (int i = 0; i < M; i++) {
            PN.add(new HashMap<Object, Double>());
        }

        if (v == null || v.isEmpty()) {
            v = Matrix.ones(M, R);
        }

        // Pure service times from demands: S_pure = D ./ max(v,1e-12); Bcn needs them
        Matrix S_pure = new Matrix(M, R);
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < R; r++) {
                S_pure.set(i, r, D.get(i, r) / Math.max(v.get(i, r), 1e-12));
            }
        }

        int C = R;
        Matrix Dc = D;
        Matrix Nc = N;
        Matrix prods = hashProds(Nc, C);
        int totalStates = (int) prod1(Nc);
        int nrowsPc = 1 + (int) Nc.elementSum();

        Matrix kvec = PopulationLattice.pprod(Nc);

        List<Matrix> L = new ArrayList<Matrix>();
        List<Matrix> Pc = new ArrayList<Matrix>();
        for (int ist = 0; ist < M; ist++) {
            L.add(Matrix.zeros(R, totalStates));
            SchedStrategy ss = sched.get(ist);
            if (ss == SchedStrategy.PS) {
                Pc.add(allOnes(S, ist) ? null : Matrix.zeros(nrowsPc, totalStates));
            } else if (ss == SchedStrategy.FCFS) {
                if (classIndependent(D, ist)) {
                    Pc.add(allOnes(S, ist) ? null : Matrix.zeros(nrowsPc, totalStates));
                } else {
                    Pc.add(Matrix.zeros(totalStates, totalStates));
                }
            } else {
                Pc.add(null);
            }
        }

        // Per-station throughput x(ist,c,hkvec) = v(ist,c)*kvec(c)/denom
        Matrix[] x = new Matrix[M];
        Matrix[] w = new Matrix[M];
        for (int i = 0; i < M; i++) {
            x[i] = Matrix.zeros(C, totalStates);
            w[i] = Matrix.zeros(C, totalStates);
        }
        for (int ist = 0; ist < M; ist++) {
            if (Pc.get(ist) != null) {
                Pc.get(ist).set(0, PopulationLattice.hashpop(kvec, Nc, C, prods), 1.0); // Pj(0|0) = 1
            }
        }

        int hkvec = PopulationLattice.hashpop(kvec, Nc, C, prods);
        // Population recursion
        while (allGE(kvec, 0) && allLE(kvec, Nc)) {
            hkvec = PopulationLattice.hashpop(kvec, Nc, C, prods);
            for (int ist = 0; ist < M; ist++) {
                for (int c = 0; c < C; c++) {
                    int hkvec_c = PopulationLattice.hashpop(oner(kvec, c), Nc, C, prods);
                    double ns = nservers(S, ist, c);
                    if (kvec.get(c) > 0) {
                        SchedStrategy ss = sched.get(ist);
                        if (ss == SchedStrategy.INF) {
                            w[ist].set(c, hkvec, D.get(ist, c));
                        } else if (ss == SchedStrategy.PS) {
                            w[ist].set(c, hkvec, multiServerWait(Dc, L.get(ist), Pc.get(ist), ist, c, hkvec_c, ns));
                        } else if (ss == SchedStrategy.FCFS) {
                            if (classIndependent(D, ist)) { // product-form case
                                w[ist].set(c, hkvec, multiServerWait(Dc, L.get(ist), Pc.get(ist), ist, c, hkvec_c, ns));
                            } else {
                                if (ns == 1.0) {
                                    double totalQueueLength = L.get(ist).sumCols(hkvec_c);
                                    w[ist].set(c, hkvec, Dc.get(ist, c) * (1 + totalQueueLength));
                                } else {
                                    // Multi-server FCFS class-dependent case
                                    double wait = 0.0;
                                    Matrix nvec = PopulationLattice.pprod(kvec);
                                    while (allGE(nvec, 0)) {
                                        if (nvec.get(c) > 0) {
                                            int hnvec_c = PopulationLattice.hashpop(oner(nvec, c), Nc, C, prods);
                                            double sumN = nvec.elementSum();
                                            double Bcn;
                                            if (sumN <= ns) {
                                                Bcn = S_pure.get(ist, c);
                                            } else {
                                                double sumVal = 0.0;
                                                for (int t = 0; t < C; t++) {
                                                    sumVal += nvec.get(t) * S_pure.get(ist, t);
                                                }
                                                Bcn = S_pure.get(ist, c) + Math.max(0, sumN - ns) / Math.max(ns * (sumN - 1), 1e-12)
                                                        * (sumVal - S_pure.get(ist, c));
                                            }
                                            wait += Bcn * Pc.get(ist).get(hnvec_c, hkvec_c);
                                        }
                                        nvec = PopulationLattice.pprod(nvec, kvec);
                                    }
                                    w[ist].set(c, hkvec, wait);
                                }
                            }
                        }
                    }
                }
            }
            // Throughputs: x(ist,c) = v(ist,c)*kvec(c)/denom, denom = sum_i v(i,c)*w(i,c)
            for (int c = 0; c < C; c++) {
                double denom = 0.0;
                for (int ist = 0; ist < M; ist++) {
                    denom += v.get(ist, c) * w[ist].get(c, hkvec);
                }
                for (int ist = 0; ist < M; ist++) {
                    x[ist].set(c, hkvec, denom > 0 ? v.get(ist, c) * kvec.get(c) / denom : 0.0);
                }
            }
            // Queue lengths and state probabilities
            for (int ist = 0; ist < M; ist++) {
                for (int c = 0; c < C; c++) {
                    L.get(ist).set(c, hkvec, x[ist].get(c, hkvec) * w[ist].get(c, hkvec));
                }
                double ns = nservers(S, ist, C - 1); // MATLAB reads S(ist,c) with c left at C
                SchedStrategy ss = sched.get(ist);
                if (ss == SchedStrategy.PS) {
                    if (ns > 1) {
                        Matrix pc = Pc.get(ist);
                        int nmax = (int) Math.min(S.get(ist, 0), kvec.elementSum());
                        for (int n = 1; n <= nmax; n++) {
                            for (int c = 0; c < C; c++) {
                                if (kvec.get(c) > 0) {
                                    int hkvec_c = PopulationLattice.hashpop(oner(kvec, c), Nc, C, prods);
                                    pc.set(n, hkvec, pc.get(n, hkvec)
                                            + Dc.get(ist, c) * (1.0 / n) * x[ist].get(c, hkvec) * pc.get(n - 1, hkvec_c));
                                }
                            }
                            pc.set(0, hkvec, Math.max(EPS, 1 - sumRange(pc, 1, nmax, hkvec)));
                        }
                    }
                } else if (ss == SchedStrategy.FCFS) {
                    if (classIndependent(D, ist)) {
                        if (ns > 1) {
                            Matrix pc = Pc.get(ist);
                            int nmax = (int) Math.min(ns, kvec.elementSum());
                            for (int n = 1; n <= nmax - 1; n++) {
                                for (int c = 0; c < C; c++) {
                                    if (kvec.get(c) > 0) {
                                        int hkvec_c = PopulationLattice.hashpop(oner(kvec, c), Nc, C, prods);
                                        pc.set(n, hkvec, pc.get(n, hkvec)
                                                + Dc.get(ist, c) * (1.0 / n) * x[ist].get(c, hkvec) * pc.get(n - 1, hkvec_c));
                                    }
                                }
                                pc.set(0, hkvec, Math.max(EPS, 1 - sumRange(pc, 1, nmax, hkvec)));
                            }
                        }
                    } else {
                        Matrix pc = Pc.get(ist);
                        Matrix nvec = PopulationLattice.pprod(kvec);
                        nvec = PopulationLattice.pprod(nvec, kvec); // skip the zero vector
                        double sumOfAllProbs = 0.0;
                        while (allGE(nvec, 0)) {
                            int hnvec = PopulationLattice.hashpop(nvec, Nc, C, prods);
                            double prob = 0.0;
                            double sumN = nvec.elementSum();
                            for (int c = 0; c < C; c++) {
                                if (nvec.get(c) > 0) {
                                    int hnvec_c = PopulationLattice.hashpop(oner(nvec, c), Nc, C, prods);
                                    int hkvec_c = PopulationLattice.hashpop(oner(kvec, c), Nc, C, prods);
                                    double Bcn = S_pure.get(ist, c);
                                    if (sumN > 1) {
                                        double sumVal = 0.0;
                                        for (int t = 0; t < C; t++) {
                                            sumVal += nvec.get(t) * S_pure.get(ist, t);
                                        }
                                        Bcn += Math.max(0, sumN - ns) / Math.max(ns * (sumN - 1), 1e-12) * (sumVal - S_pure.get(ist, c));
                                    }
                                    double capacity_inv = 1.0 / sumN;
                                    prob += Bcn * capacity_inv * x[ist].get(c, hkvec) * pc.get(hnvec_c, hkvec_c);
                                }
                            }
                            pc.set(hnvec, hkvec, prob);
                            sumOfAllProbs += prob;
                            nvec = PopulationLattice.pprod(nvec, kvec);
                        }
                        pc.set(0, hkvec, Math.max(1e-12, 1 - sumOfAllProbs));
                    }
                }
            }
            kvec = PopulationLattice.pprod(kvec, Nc);
        }

        // System throughput XN(c) = Nc(c)/sum_i w(i,c) at the full population
        for (int c = 0; c < C; c++) {
            double totalResponseTime = 0.0;
            for (int ist = 0; ist < M; ist++) {
                totalResponseTime += w[ist].get(c, hkvec);
            }
            XN.set(0, c, totalResponseTime > 0 ? Nc.get(c) / totalResponseTime : 0.0);
        }
        // Utilization law: a c-server station holds D*X/c of its capacity
        for (int m = 0; m < M; m++) {
            for (int c = 0; c < C; c++) {
                UN.set(m, c, D.get(m, c) * XN.get(0, c) / nservers(S, m, c));
            }
        }
        for (int m = 0; m < M; m++) {
            for (int c = 0; c < C; c++) {
                CN.set(m, c, w[m].get(c, hkvec));
                QN.set(m, c, L.get(m).get(c, hkvec));
            }
        }
        return new Ret.pfqnAMVASchmidt(XN, QN, UN, CN, PN);
    }

    /**
     * Extended Schmidt MVA algorithm with queue-aware alpha corrections
     * ([XN,QN,UN,CN] = pfqn_schmidt_ext(D,N,S,sched)). A queue-aware version of the
     * Schmidt algorithm that precomputes alpha values for improved accuracy in networks
     * with class-dependent FCFS scheduling.
     *
     * @param D     service demand matrix (M x R)
     * @param N     population vector (1 x R)
     * @param S     number of servers per station (M x 1)
     * @param sched scheduling discipline per station
     */
    public static Ret.pfqnAMVASchmidt pfqn_schmidt_ext(
            Matrix D,
            Matrix N,
            Matrix S,
            List<SchedStrategy> sched) {
        int M = D.getNumRows();
        int R = D.getNumCols();

        Matrix XN = Matrix.zeros(1, R);
        Matrix UN = Matrix.zeros(M, R);
        Matrix CN = Matrix.zeros(M, R);
        Matrix QN = Matrix.zeros(M, R);
        List<Map<Object, Double>> PN = new ArrayList<Map<Object, Double>>();
        for (int i = 0; i < M; i++) {
            PN.add(new HashMap<Object, Double>());
        }

        int C = R;
        Matrix Dc = D;
        Matrix Nc = N;

        // Precompute alphas for class-dependent FCFS stations
        Matrix[][] alphas = new Matrix[M][R];
        for (int i = 0; i < M; i++) {
            if (sched.get(i) == SchedStrategy.FCFS && !classIndependent(D, i)) {
                for (int r = 0; r < R; r++) {
                    // Modified problem with a tagged class-r customer
                    Matrix D_mod = new Matrix(M, R + 1);
                    Matrix N_mod = new Matrix(1, R + 1);
                    for (int k = 0; k < R; k++) {
                        N_mod.set(0, k, (k == r) ? N.get(k) - 1 : N.get(k));
                        for (int j = 0; j < M; j++) {
                            D_mod.set(j, k, D.get(j, k));
                            D_mod.set(j, R, (i == j) ? D.get(j, r) : 0.0);
                        }
                    }
                    N_mod.set(0, R, 1.0);
                    List<SchedStrategy> sched_mod = new ArrayList<SchedStrategy>(sched);
                    sched_mod.add(SchedStrategy.FCFS);
                    Ret.pfqnAMVASchmidt result = pfqn_schmidt(D_mod, N_mod, S, null, sched_mod);
                    alphas[i][r] = result.U;
                }
            }
        }

        Matrix prods = hashProds(Nc, C);
        int totalStates = (int) prod1(Nc);
        int nrowsPc = 1 + (int) Nc.elementSum();
        Matrix kvec = PopulationLattice.pprod(Nc);

        List<Matrix> L = new ArrayList<Matrix>();
        List<Matrix> Pc = new ArrayList<Matrix>();
        for (int ist = 0; ist < M; ist++) {
            L.add(Matrix.zeros(R, totalStates));
            SchedStrategy ss = sched.get(ist);
            if (ss == SchedStrategy.PS) {
                Pc.add(allOnes(S, ist) ? null : Matrix.zeros(nrowsPc, totalStates));
            } else if (ss == SchedStrategy.FCFS) {
                if (classIndependent(D, ist)) {
                    Pc.add(allOnes(S, ist) ? null : Matrix.zeros(nrowsPc, totalStates));
                } else {
                    Pc.add(Matrix.zeros(totalStates, totalStates));
                }
            } else {
                Pc.add(null);
            }
        }

        Matrix x = Matrix.zeros(C, totalStates);
        Matrix[] w = new Matrix[M];
        for (int i = 0; i < M; i++) {
            w[i] = Matrix.zeros(C, totalStates);
        }
        for (int ist = 0; ist < M; ist++) {
            if (Pc.get(ist) != null) {
                Pc.get(ist).set(0, PopulationLattice.hashpop(kvec, Nc, C, prods), 1.0);
            }
        }

        int hkvec = PopulationLattice.hashpop(kvec, Nc, C, prods);
        // Population recursion
        while (allGE(kvec, 0) && allLE(kvec, Nc)) {
            hkvec = PopulationLattice.hashpop(kvec, Nc, C, prods);
            for (int ist = 0; ist < M; ist++) {
                for (int c = 0; c < C; c++) {
                    int hkvec_c = PopulationLattice.hashpop(oner(kvec, c), Nc, C, prods);
                    double ns = nservers(S, ist, c);
                    if (kvec.get(c) > 0) {
                        SchedStrategy ss = sched.get(ist);
                        if (ss == SchedStrategy.INF) {
                            w[ist].set(c, hkvec, D.get(ist, c));
                        } else if (ss == SchedStrategy.PS) {
                            w[ist].set(c, hkvec, multiServerWait(Dc, L.get(ist), Pc.get(ist), ist, c, hkvec_c, ns));
                        } else if (ss == SchedStrategy.FCFS) {
                            if (!classIndependent(D, ist)) {
                                if (ns == 1.0) {
                                    double totalQueueLength = L.get(ist).sumCols(hkvec_c);
                                    w[ist].set(c, hkvec, Dc.get(ist, c) * (1 + totalQueueLength));
                                } else {
                                    double wait = 0.0;
                                    Matrix nvec = PopulationLattice.pprod(kvec);
                                    while (allGE(nvec, 0)) {
                                        if (nvec.get(c) > 0) {
                                            int hnvec_c = PopulationLattice.hashpop(oner(nvec, c), Nc, C, prods);
                                            double Bcn;
                                            if (Nc.get(c) > 1 && alphas[ist][c] != null) {
                                                Bcn = getBcnExt(alphas[ist][c], D, ist, c, nvec, C, ns);
                                            } else {
                                                Bcn = getBcn(D, ist, c, nvec, C, ns);
                                            }
                                            wait += Bcn * Pc.get(ist).get(hnvec_c, hkvec_c);
                                        }
                                        nvec = PopulationLattice.pprod(nvec, kvec);
                                    }
                                    w[ist].set(c, hkvec, wait);
                                }
                            } else {
                                // Class-independent: treat like PS
                                w[ist].set(c, hkvec, multiServerWait(Dc, L.get(ist), Pc.get(ist), ist, c, hkvec_c, ns));
                            }
                        }
                    }
                }
            }
            // Throughputs: x(c) = kvec(c)/sum_i w(i,c)
            for (int c = 0; c < C; c++) {
                double sumW = 0.0;
                for (int ist = 0; ist < M; ist++) {
                    sumW += w[ist].get(c, hkvec);
                }
                double xc = sumW > 0 ? kvec.get(c) / sumW : 0.0;
                x.set(c, hkvec, Double.isNaN(xc) ? 0.0 : xc);
            }
            // Queue lengths and state probabilities
            for (int ist = 0; ist < M; ist++) {
                for (int c = 0; c < C; c++) {
                    L.get(ist).set(c, hkvec, x.get(c, hkvec) * w[ist].get(c, hkvec));
                }
                double ns = nservers(S, ist, C - 1); // MATLAB reads S(ist,c) with c left at C
                SchedStrategy ss = sched.get(ist);
                if (ss == SchedStrategy.PS) {
                    if (ns > 1) {
                        Matrix pc = Pc.get(ist);
                        int nmax = (int) Math.min(S.get(ist, 0), kvec.elementSum());
                        for (int n = 1; n <= nmax; n++) {
                            for (int c = 0; c < C; c++) {
                                if (kvec.get(c) > 0) {
                                    int hkvec_c = PopulationLattice.hashpop(oner(kvec, c), Nc, C, prods);
                                    pc.set(n, hkvec, pc.get(n, hkvec)
                                            + Dc.get(ist, c) * (1.0 / n) * x.get(c, hkvec) * pc.get(n - 1, hkvec_c));
                                }
                            }
                            pc.set(0, hkvec, Math.max(EPS, 1 - sumRange(pc, 1, nmax, hkvec)));
                        }
                    }
                } else if (ss == SchedStrategy.FCFS) {
                    if (!classIndependent(D, ist)) {
                        Matrix pc = Pc.get(ist);
                        Matrix nvec = PopulationLattice.pprod(kvec);
                        nvec = PopulationLattice.pprod(nvec, kvec);
                        double sumOfAllProbs = 0.0;
                        while (allGE(nvec, 0)) {
                            int hnvec = PopulationLattice.hashpop(nvec, Nc, C, prods);
                            double prob = 0.0;
                            for (int r = 0; r < C; r++) {
                                if (nvec.get(r) > 0) {
                                    int hnvec_c = PopulationLattice.hashpop(oner(nvec, r), Nc, C, prods);
                                    int hkvec_c = PopulationLattice.hashpop(oner(kvec, r), Nc, C, prods);
                                    double Bcn;
                                    if (Nc.get(r) > 1 && alphas[ist][r] != null) {
                                        Bcn = getBcnExt(alphas[ist][r], D, ist, r, nvec, C, ns);
                                    } else {
                                        Bcn = getBcn(D, ist, r, nvec, C, ns);
                                    }
                                    double capacity_inv = 1.0 / nvec.elementSum();
                                    prob += Bcn * capacity_inv * x.get(r, hkvec) * pc.get(hnvec_c, hkvec_c);
                                }
                            }
                            pc.set(hnvec, hkvec, prob);
                            sumOfAllProbs += prob;
                            nvec = PopulationLattice.pprod(nvec, kvec);
                        }
                        pc.set(0, hkvec, Math.max(1e-12, 1 - sumOfAllProbs));
                    } else if (ns > 1) {
                        // Class-independent multi-server: binomial marginal
                        Matrix pc = Pc.get(ist);
                        int K_j = 0;
                        for (int r = 0; r < R; r++) {
                            if (D.get(ist, r) > 0) { // all classes with D > 0 visit
                                K_j += (int) Nc.get(r);
                            }
                        }
                        double meanQueueLength = L.get(ist).sumCols(hkvec);
                        int nmax = (int) Math.min(ns, kvec.elementSum());
                        for (int n = 1; n <= nmax - 1; n++) {
                            if (K_j > 0 && n <= K_j) {
                                double frac = meanQueueLength / K_j;
                                double x1 = CombinatoricsUtils.binomialCoefficientDouble(K_j, n);
                                double x2 = Math.pow(frac, n);
                                double x3 = Math.pow(1 - frac, K_j - n);
                                pc.set(n, hkvec, x1 * x2 * x3);
                            }
                        }
                        double sum1 = 0.0;
                        double sum2 = 0.0;
                        for (int r = 0; r < R; r++) {
                            sum1 += D.get(ist, r) * x.get(r, hkvec);
                        }
                        for (int n = 0; n <= (int) ns - 1 && n < pc.getNumRows(); n++) {
                            sum2 += (ns - n) * pc.get(n, hkvec);
                        }
                        double term = (sum1 + sum2) / ns;
                        pc.set(0, hkvec, Math.max(1e-12, 1 - term));
                    }
                }
            }
            kvec = PopulationLattice.pprod(kvec, Nc);
        }

        int hkvecFinal = hkvec;
        for (int c = 0; c < C; c++) {
            XN.set(0, c, x.get(c, hkvecFinal));
        }
        // Utilization law: a c-server station holds D*X/c of its capacity
        for (int m = 0; m < M; m++) {
            for (int c = 0; c < C; c++) {
                UN.set(m, c, (D.get(m, c) * XN.get(0, c)) / S.get(m, 0));
            }
        }
        for (int m = 0; m < M; m++) {
            for (int c = 0; c < C; c++) {
                CN.set(m, c, w[m].get(c, hkvecFinal));
                QN.set(m, c, L.get(m).get(c, hkvecFinal));
            }
        }
        return new Ret.pfqnAMVASchmidt(XN, QN, UN, CN, PN);
    }

    // Helper functions

    /** Multi-server PS / class-independent FCFS residence time with the idle-server correction. */
    private static double multiServerWait(Matrix Dc, Matrix Lst, Matrix pc, int ist, int c, int hkvec_c, double ns) {
        // Sum queue lengths of ALL classes (arrival theorem)
        double totalQueueLength = Lst.sumCols(hkvec_c);
        if (ns == 1.0) {
            return Dc.get(ist, c) * (1 + totalQueueLength);
        }
        double wait = (Dc.get(ist, c) / ns) * (1 + totalQueueLength);
        int nsm1 = (int) (ns - 1);
        for (int j = 0; j < nsm1 && j < pc.getNumRows(); j++) {
            // pc(j) = Pr(j jobs)
            wait += (ns - 1 - j) * pc.get(j, hkvec_c) * (Dc.get(ist, c) / ns);
        }
        return wait;
    }

    /** sum(Pc(1+(from:to), col)) in MATLAB indexing, i.e. rows from..to (0-based). */
    private static double sumRange(Matrix pc, int from, int to, int col) {
        double s = 0.0;
        for (int n = from; n <= to && n < pc.getNumRows(); n++) {
            s += pc.get(n, col);
        }
        return s;
    }

    /** ns = S(ist) if S has a single column, else S(ist,c). */
    private static double nservers(Matrix S, int ist, int c) {
        if (S.getNumCols() == 1) {
            return S.get(ist, 0);
        }
        return S.get(ist, c);
    }

    /** all(S(ist,:) == 1) */
    private static boolean allOnes(Matrix S, int ist) {
        for (int c = 0; c < S.getNumCols(); c++) {
            if (S.get(ist, c) != 1.0) {
                return false;
            }
        }
        return true;
    }

    /** all(D(ist,:) == D(ist,1)) */
    private static boolean classIndependent(Matrix D, int ist) {
        for (int r = 1; r < D.getNumCols(); r++) {
            if (D.get(ist, r) != D.get(ist, 0)) {
                return false;
            }
        }
        return true;
    }

    private static Matrix hashProds(Matrix Nc, int C) {
        Matrix prods = Matrix.zeros(1, C);
        for (int r = 0; r < C; r++) {
            double prod = 1.0;
            for (int i = 0; i < r; i++) {
                prod *= (Nc.get(i) + 1);
            }
            prods.set(0, r, prod);
        }
        return prods;
    }

    private static boolean allLE(Matrix kvec, Matrix nc) {
        for (int i = 0; i < kvec.length(); i++) {
            if (kvec.get(i) > nc.get(i)) {
                return false;
            }
        }
        return true;
    }

    private static boolean allGE(Matrix kvec, int value) {
        if (kvec == null) {
            return false;
        }
        for (int j = 0; j < kvec.length(); j++) {
            if (kvec.get(j) < value) {
                return false;
            }
        }
        return true;
    }

    /** prod(1+n) */
    private static double prod1(Matrix n) {
        if (n.isEmpty()) {
            return 1.0;
        }
        double product = 1.0;
        for (int i = 0; i < n.length(); i++) {
            if (Double.isInfinite(n.get(i))) {
                return (double) Integer.MAX_VALUE;
            }
            product *= (n.get(i) + 1);
        }
        return product;
    }

    private static Matrix oner(Matrix kvec, int c) {
        Matrix result = new Matrix(kvec);
        result.set(c, result.get(c) - 1);
        return result;
    }

    /** Standard Bcn calculation (pfqn_schmidt_ext.m getBcn). */
    private static double getBcn(Matrix D, int i, int c, Matrix nvec, int C, double ns) {
        double Bcn = D.get(i, c);
        double sumN = nvec.elementSum();
        if (sumN > 1.0) {
            double eps = 1e-12;
            double sum = 0.0;
            for (int t = 0; t < C; t++) {
                sum += nvec.get(t) * D.get(i, t);
            }
            Bcn += (Math.max(0.0, sumN - ns) / Math.max(ns * (sumN - 1), eps) * (sum - D.get(i, c)));
        }
        return Bcn;
    }

    /**
     * Extended Bcn with alpha corrections (pfqn_schmidt_ext.m getBcnExt). u is the
     * utilization matrix from the alpha computation (M x R+1); its last column is the
     * tagged customer utilization.
     */
    private static double getBcnExt(Matrix u, Matrix D, int i, int c, Matrix nvec, int C, double ns) {
        double weightedProb = 0.0;
        double totalNonPinnedTime = 0.0;
        for (int s = 0; s < C; s++) {
            totalNonPinnedTime += u.get(i, s);
        }
        totalNonPinnedTime -= u.get(i, C);
        if (totalNonPinnedTime > 0) {
            for (int s = 0; s < C; s++) {
                if (D.get(i, s) > 0) {
                    double prob = u.get(i, s) / totalNonPinnedTime;
                    weightedProb += (prob / D.get(i, s));
                }
            }
        }
        double meanInterdepartureTime = weightedProb > 0 ? 1.0 / (ns * weightedProb) : 0.0;
        double Bcn = D.get(i, c);
        if (nvec.elementSum() > 1.0) {
            Bcn += (Math.max(0.0, nvec.elementSum() - ns) * meanInterdepartureTime);
        }
        if (Double.isNaN(Bcn) || Double.isInfinite(Bcn)) {
            Bcn = 0.0;
        }
        return Bcn;
    }
}
