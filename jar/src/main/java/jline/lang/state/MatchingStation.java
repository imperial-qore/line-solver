/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.state;

import jline.io.Ret;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.EventType;
import jline.lang.constant.ImpatienceType;
import jline.lang.constant.NodeType;
import jline.lang.nodeparam.QueueNodeParam;
import jline.lang.nodes.Station;
import jline.util.Maths;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import static jline.api.mam.Map_pie.map_pie;

/**
 * State-space helpers and event handler for a Matching (SchedStrategy.FCFM)
 * station, the FCFM stochastic matching model of Comte (2022). Port of the
 * MATLAB {@code State.matchingSpace}, {@code State.matchingPhases},
 * {@code State.afterEventStationMatching} and
 * {@code solver_ctmc_matching_tput}.
 *
 * <p>The local state is the ordered word of waiting jobs, oldest first, as
 * (class, patience phase) pairs (1-based), zero-padded to the capacity W,
 * followed by the V routing variables: {@code [c_1 k_1 ... c_W k_W | vars]}.
 * The waiting classes always form an independent set of the compatibility
 * graph G ({@link QueueNodeParam#compatibility}).</p>
 *
 * <ul>
 * <li>ARV (passive): a class-r arrival is matched with the OLDEST waiting job
 * of a class s with G(r,s) = 1, which leaves the word; the arrival never
 * enters. Both leave in the same transition, so no vanishing state arises.
 * With no compatible job waiting the arrival is appended in a patience phase
 * drawn from the initial vector of its patience law, or lost when the word
 * holds W jobs.</li>
 * <li>PHASE: a waiting class-r job moves between the transient phases of its
 * phase-type patience (D0 off-diagonal).</li>
 * <li>RENEGE: a waiting class-r job in phase k abandons at rate sum(D1(k,:)).</li>
 * <li>DEP: none. Matched jobs leave inside the ARV transition; their
 * throughput is recovered from the stationary distribution by
 * {@link #matchingTput}.</li>
 * </ul>
 */
public final class MatchingStation implements Serializable {

    private static final long serialVersionUID = 1L;

    private MatchingStation() {
    }

    /** Per-class rates at a Matching station: matched, accepted and reneging. */
    public static final class Tput {
        /** Rate at which class-r jobs leave the node matched. */
        public final double[] X;
        /** Accepted class-r arrival rate (matched on arrival or admitted to wait). */
        public final double[] acc;
        /** Class-r reneging rate. */
        public final double[] reneg;

        Tput(double[] X, double[] acc, double[] reneg) {
            this.X = X;
            this.acc = acc;
            this.reneg = reneg;
        }
    }

    /** True when the node at station ist is a Matching (FCFM) station. */
    public static boolean isMatching(NetworkStruct sn, int ist) {
        return ist >= 0 && sn.sched != null && sn.stations != null && ist < sn.stations.size()
                && sn.sched.get(sn.stations.get(ist)) == jline.lang.constant.SchedStrategy.FCFM;
    }

    /** Compatibility graph of the Matching node ind (R x R, 0/1). */
    public static boolean[][] compatibility(NetworkStruct sn, int ind) {
        int R = sn.nclasses;
        boolean[][] G = new boolean[R][R];
        QueueNodeParam qp = (QueueNodeParam) sn.nodeparam.get(sn.nodes.get(ind));
        Matrix C = (qp != null) ? qp.compatibility : null;
        if (C == null) {
            return G;
        }
        for (int r = 0; r < R && r < C.getNumRows(); r++) {
            for (int s = 0; s < R && s < C.getNumCols(); s++) {
                G[r][s] = C.get(r, s) != 0;
            }
        }
        return G;
    }

    /** Capacity of station ist, or -1 when the station is uncapped. */
    public static int capacity(NetworkStruct sn, int ist) {
        double cap = sn.cap.get(ist);
        if (Double.isInfinite(cap) || cap >= Integer.MAX_VALUE) {
            return -1;
        }
        return (int) cap;
    }

    public static boolean hasPatience(NetworkStruct sn, int ist, int r) {
        if (sn.impatienceClass == null) {
            return false;
        }
        Station st = sn.stations.get(ist);
        Map<JobClass, ImpatienceType> m = sn.impatienceClass.get(st);
        return m != null && m.get(sn.jobclasses.get(r)) == ImpatienceType.RENEGING;
    }

    public static Matrix[] patienceProc(NetworkStruct sn, int ist, int r) {
        MatrixCell proc = null;
        if (sn.impatienceProc != null) {
            Map<JobClass, MatrixCell> m = sn.impatienceProc.get(sn.stations.get(ist));
            if (m != null) {
                proc = m.get(sn.jobclasses.get(r));
            }
        }
        if (proc == null || proc.get(0) == null || proc.get(1) == null) {
            throw new RuntimeException("A Matching node supports only Markovian (phase-type) patience distributions.");
        }
        return new Matrix[]{proc.get(0), proc.get(1)};
    }

    /**
     * Patience phases (1-based) a waiting class-r job can be in: {1} without
     * patience, otherwise 1..K, or only the phases with positive initial
     * probability when initialOnly is true.
     */
    public static int[] phases(NetworkStruct sn, int ist, int r, boolean initialOnly) {
        if (!hasPatience(sn, ist, r)) {
            return new int[]{1};
        }
        Matrix[] p = patienceProc(sn, ist, r);
        int K = p[0].getNumRows();
        if (!initialOnly) {
            int[] ph = new int[K];
            for (int k = 0; k < K; k++) ph[k] = k + 1;
            return ph;
        }
        Matrix alpha = map_pie(p[0], p[1]);
        List<Integer> ph = new ArrayList<Integer>();
        for (int k = 0; k < K; k++) {
            if (alpha.get(k) > 0) ph.add(k + 1);
        }
        int[] out = new int[ph.size()];
        for (int i = 0; i < out.length; i++) out[i] = ph.get(i);
        return out;
    }

    /** Initial patience phases (1-based) of a new class-r job and their probabilities. */
    private static double[][] entry(NetworkStruct sn, int ist, int r) {
        if (!hasPatience(sn, ist, r)) {
            return new double[][]{{1}, {1.0}};
        }
        Matrix[] p = patienceProc(sn, ist, r);
        Matrix alpha = map_pie(p[0], p[1]);
        int K = p[0].getNumRows();
        double tot = 0;
        int cnt = 0;
        for (int k = 0; k < K; k++) {
            if (alpha.get(k) > 0) {
                tot += alpha.get(k);
                cnt++;
            }
        }
        double[][] out = new double[2][cnt];
        int i = 0;
        for (int k = 0; k < K; k++) {
            if (alpha.get(k) > 0) {
                out[0][i] = k + 1;
                out[1][i] = alpha.get(k) / tot;
                i++;
            }
        }
        return out;
    }

    /**
     * Local states of a Matching station with per-class waiting counts n (row
     * vector). A count vector whose support is not an independent set of G, or
     * that exceeds the capacity, has no state. With initialOnly only the
     * patience phases a new job can start in are listed. An uncapped node has
     * only the empty state (one zero pair), which is all SolverNC needs.
     */
    public static Matrix space(NetworkStruct sn, int ind, Matrix n, boolean initialOnly) {
        int ist = (int) sn.nodeToStation.get(ind);
        int R = sn.nclasses;
        int W = capacity(sn, ist);
        int total = (int) Math.round(n.elementSum());
        if (W < 0) {
            if (total > 0) {
                throw new RuntimeException("A Matching node requires a finite capacity (setCap) for state-space generation.");
            }
            W = 1;
        }
        if (total == 0) {
            Matrix z = new Matrix(1, 2 * W);
            z.zero();
            return z;
        }
        if (total > W) {
            return new Matrix(0, 2 * W);
        }
        boolean[][] G = compatibility(sn, ind);
        List<Integer> supp = new ArrayList<Integer>();
        for (int r = 0; r < R; r++) {
            if (n.get(r) > 0) supp.add(r);
        }
        for (int a : supp) {
            for (int b : supp) {
                if (G[a][b]) {
                    return new Matrix(0, 2 * W);   // compatible jobs never wait together
                }
            }
        }
        Matrix vi = new Matrix(1, total);
        int c = 0;
        for (int r : supp) {
            for (int j = 0; j < (int) Math.round(n.get(r)); j++) vi.set(0, c++, r + 1);
        }
        Matrix words = Maths.multisetPerms(vi);
        List<double[]> rows = new ArrayList<double[]>();
        int[][] ph = new int[R][];
        for (int r : supp) ph[r] = phases(sn, ist, r, initialOnly);
        for (int w = 0; w < words.getNumRows(); w++) {
            List<double[]> partial = new ArrayList<double[]>();
            partial.add(new double[2 * W]);
            for (int p = 0; p < total; p++) {
                int cls = (int) words.get(w, p);
                List<double[]> next = new ArrayList<double[]>();
                for (double[] base : partial) {
                    for (int k : ph[cls - 1]) {
                        double[] row = base.clone();
                        row[2 * p] = cls;
                        row[2 * p + 1] = k;
                        next.add(row);
                    }
                }
                partial = next;
            }
            rows.addAll(partial);
        }
        Matrix out = new Matrix(rows.size(), 2 * W);
        for (int i = 0; i < rows.size(); i++) {
            for (int j = 0; j < 2 * W; j++) out.set(i, j, rows.get(i)[j]);
        }
        return out;
    }

    /** Per-class waiting counts of each row of a Matching station's local state. */
    public static Matrix countWaiting(NetworkStruct sn, int ind, Matrix state) {
        int R = sn.nclasses;
        int Vp = (int) Matrix.extractRows(sn.nvars, ind, ind + 1, null).elementSum();
        int W2 = state.getNumCols() - Vp;
        Matrix nir = new Matrix(state.getNumRows(), R);
        nir.zero();
        for (int i = 0; i < state.getNumRows(); i++) {
            for (int col = 0; col < W2; col += 2) {
                int cls = (int) state.get(i, col);
                if (cls >= 1 && cls <= R) nir.set(i, cls - 1, nir.get(i, cls - 1) + 1);
            }
        }
        return nir;
    }

    private static List<int[]> word(Matrix inspace, int row, int W2) {
        List<int[]> w = new ArrayList<int[]>();
        for (int q = 0; q + 1 < W2; q += 2) {
            int cls = (int) inspace.get(row, q);
            if (cls > 0) w.add(new int[]{cls, (int) inspace.get(row, q + 1)});
        }
        return w;
    }

    private static double[] pack(List<int[]> w, Matrix inspace, int row, int W2, int nCols) {
        double[] out = new double[nCols];
        for (int q = 0; q < w.size(); q++) {
            out[2 * q] = w.get(q)[0];
            out[2 * q + 1] = w.get(q)[1];
        }
        for (int col = W2; col < nCols; col++) out[col] = inspace.get(row, col);
        return out;
    }

    /**
     * Successor states of a Matching station after event on class jobClass
     * (0-based). See the class comment for the event semantics.
     */
    public static Ret.EventResult afterEvent(NetworkStruct sn, int ind, int ist, Matrix inspace,
                                             EventType event, int jobClass, int R, int V, boolean isSimulation) {
        int cap = capacity(sn, ist);
        if (cap < 0) {
            throw new RuntimeException("A Matching node requires a finite capacity (setCap) for state-space generation.");
        }
        boolean[][] G = compatibility(sn, ind);
        int nCols = inspace.getNumCols();
        int W2 = nCols - V;
        int r = jobClass;

        List<double[]> outRows = new ArrayList<double[]>();
        List<Double> outRate = new ArrayList<Double>();
        List<Double> outProb = new ArrayList<Double>();
        for (int row = 0; row < inspace.getNumRows(); row++) {
            List<int[]> w = word(inspace, row, W2);
            int m = w.size();
            if (event == EventType.ARV) {
                int nb = -1;
                for (int q = 0; q < m; q++) {
                    if (G[r][w.get(q)[0] - 1]) {
                        nb = q;
                        break;
                    }
                }
                if (nb >= 0) {
                    List<int[]> neww = new ArrayList<int[]>(w);
                    neww.remove(nb);
                    outRows.add(pack(neww, inspace, row, W2, nCols));
                    outRate.add(-1.0);
                    outProb.add(1.0);
                } else if (m < cap) {
                    double[][] e = entry(sn, ist, r);
                    for (int i = 0; i < e[0].length; i++) {
                        List<int[]> neww = new ArrayList<int[]>(w);
                        neww.add(new int[]{r + 1, (int) e[0][i]});
                        outRows.add(pack(neww, inspace, row, W2, nCols));
                        outRate.add(-1.0);
                        outProb.add(e[1][i]);
                    }
                }
            } else if (event == EventType.PHASE) {
                if (!hasPatience(sn, ist, r)) continue;
                Matrix D0 = patienceProc(sn, ist, r)[0];
                for (int p = 0; p < m; p++) {
                    if (w.get(p)[0] != r + 1) continue;
                    int k = w.get(p)[1] - 1;
                    for (int j = 0; j < D0.getNumCols(); j++) {
                        if (j == k || D0.get(k, j) <= 0) continue;
                        List<int[]> neww = new ArrayList<int[]>(w);
                        neww.set(p, new int[]{r + 1, j + 1});
                        outRows.add(pack(neww, inspace, row, W2, nCols));
                        outRate.add(D0.get(k, j));
                        outProb.add(1.0);
                    }
                }
            } else if (event == EventType.RENEGE) {
                if (!hasPatience(sn, ist, r)) continue;
                Matrix D1 = patienceProc(sn, ist, r)[1];
                for (int p = 0; p < m; p++) {
                    if (w.get(p)[0] != r + 1) continue;
                    int k = w.get(p)[1] - 1;
                    double a = 0;
                    for (int j = 0; j < D1.getNumCols(); j++) a += D1.get(k, j);
                    if (a <= 0) continue;
                    List<int[]> neww = new ArrayList<int[]>(w);
                    neww.remove(p);
                    outRows.add(pack(neww, inspace, row, W2, nCols));
                    outRate.add(a);
                    outProb.add(1.0);
                }
            }
        }

        if (isSimulation && outRows.size() > 1) {
            boolean arv = event == EventType.ARV;
            double tot = 0;
            for (int i = 0; i < outRows.size(); i++) tot += arv ? outProb.get(i) : outRate.get(i);
            double u = Maths.rand() * tot;
            double acc = 0;
            int pick = outRows.size() - 1;
            for (int i = 0; i < outRows.size(); i++) {
                acc += arv ? outProb.get(i) : outRate.get(i);
                if (u <= acc) {
                    pick = i;
                    break;
                }
            }
            double[] chosen = outRows.get(pick);
            outRows = new ArrayList<double[]>();
            outRows.add(chosen);
            outRate = new ArrayList<Double>();
            outRate.add(arv ? -1.0 : tot);
            outProb = new ArrayList<Double>();
            outProb.add(1.0);
        }

        int n = outRows.size();
        Matrix outspace = new Matrix(n, nCols);
        Matrix outrate = new Matrix(n, 1);
        Matrix outprob = new Matrix(n, 1);
        Matrix outstart = new Matrix(n, R);
        outstart.zero();
        for (int i = 0; i < n; i++) {
            double[] row = outRows.get(i);
            for (int col = 0; col < nCols; col++) outspace.set(i, col, row[col]);
            outrate.set(i, 0, outRate.get(i));
            outprob.set(i, 0, outProb.get(i));
        }
        return new Ret.EventResult(outspace, outrate, outprob, outstart, null);
    }

    /** Arrival rate of each class at the Source (0 when the class has none). */
    public static double[] sourceRates(NetworkStruct sn) {
        int R = sn.nclasses;
        double[] lam = new double[R];
        for (int i = 0; i < sn.nstations; i++) {
            int ind = (int) sn.stationToNode.get(i);
            if (sn.nodetype.get(ind) == NodeType.Source) {
                for (int r = 0; r < R; r++) {
                    double v = sn.rates.get(i, r);
                    lam[r] = (Double.isFinite(v) && v > 0) ? v : 0.0;
                }
                break;
            }
        }
        return lam;
    }

    /**
     * Per-class rates at Matching station ist from the probabilities prob of
     * the local states space (rows {@code [c_1 k_1 ... c_W k_W ...]}, 1-based
     * classes). A class-r arrival finding a compatible job waiting adds its
     * rate to the matched throughput of both classes.
     */
    public static Tput matchingTput(NetworkStruct sn, int ist, Matrix space, double[] prob) {
        int R = sn.nclasses;
        int ind = (int) sn.stationToNode.get(ist);
        boolean[][] G = compatibility(sn, ind);
        double[] lam = sourceRates(sn);
        int cap = capacity(sn, ist);
        int W = cap < 0 ? 1 : cap;
        boolean[] hasPat = new boolean[R];
        Matrix[] D1 = new Matrix[R];
        for (int r = 0; r < R; r++) {
            hasPat[r] = hasPatience(sn, ist, r);
            if (hasPat[r]) D1[r] = patienceProc(sn, ist, r)[1];
        }
        double[] X = new double[R];
        double[] acc = new double[R];
        double[] reneg = new double[R];
        for (int s = 0; s < space.getNumRows(); s++) {
            double p = prob[s];
            if (p <= 0) continue;
            List<int[]> w = word(space, s, 2 * W);
            int m = w.size();
            for (int r = 0; r < R; r++) {
                if (lam[r] <= 0) continue;
                int nb = -1;
                for (int q = 0; q < m; q++) {
                    if (G[r][w.get(q)[0] - 1]) {
                        nb = q;
                        break;
                    }
                }
                if (nb >= 0) {
                    X[r] += p * lam[r];
                    X[w.get(nb)[0] - 1] += p * lam[r];
                    acc[r] += p * lam[r];
                } else if (cap < 0 || m < cap) {
                    acc[r] += p * lam[r];
                }
            }
            for (int[] job : w) {
                int c = job[0] - 1;
                if (hasPat[c]) {
                    double a = 0;
                    for (int j = 0; j < D1[c].getNumCols(); j++) a += D1[c].get(job[1] - 1, j);
                    reneg[c] += p * a;
                }
            }
        }
        return new Tput(X, acc, reneg);
    }
}
