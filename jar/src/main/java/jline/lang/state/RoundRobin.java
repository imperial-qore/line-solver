/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.state;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.io.Ret;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.lang.constant.EventType;
import jline.lang.constant.RoutingStrategy;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodeparam.QueueNodeParam;
import jline.lang.nodes.Station;
import jline.lang.processes.APH;
import jline.lang.processes.Coxian;
import jline.lang.processes.Distribution;
import jline.lang.processes.Erlang;
import jline.lang.processes.Exp;
import jline.lang.processes.HyperExp;
import jline.lang.processes.Markovian;
import jline.lang.processes.PH;
import jline.util.Maths;
import jline.util.SerializableFunction;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import static jline.api.mam.Map_pie.map_pie;

/**
 * State-space helpers and event handler for round-robin (SchedStrategy.RR)
 * stations: FCFS service with a finite time slice (quantum), Haverkort (1998),
 * Sect. 6.4. Port of the MATLAB {@code State.rrInfo}, {@code State.rrSpace} and
 * {@code State.afterEventStationRR}.
 *
 * <p>The job in service runs until its service completes or its quantum
 * expires. On expiry it is preempted, keeps its service phase (preemptive
 * resume) and rejoins the TAIL of the queue, while the head of the queue enters
 * service. Every entry into service draws a fresh quantum; there is no
 * context-switch overhead.</p>
 *
 * <p>The station keeps the FCFS preempt-resume row {@code [buffer | server |
 * vars]}: the buffer holds right-aligned (class, phase) pairs, 1-based, the
 * OLDEST waiting job on the right. The node block of the vars ({@code nvars}
 * column 2R) holds the joint counts m(r,k,q) of the class-r jobs in service in
 * service phase k whose quantum is in phase q, at column
 * {@code off[r] + k*Q[r] + q} (0-based) of the block.</p>
 */
public class RoundRobin implements Serializable {

    private static final long serialVersionUID = 1L;

    /** Derived description of the round-robin node block. */
    public static class Info implements Serializable {
        private static final long serialVersionUID = 1L;
        /** Service phases per class. */
        public int[] K;
        /** Quantum phases per class. */
        public int[] Q;
        /** Block offset of each class. */
        public int[] off;
        /** Number of block columns, sum K[r]*Q[r]. */
        public int width;
        /** Quantum sub-generator D0 per class. */
        public Matrix[] qT;
        /** Quantum exit-rate column -D0*1 per class. */
        public Matrix[] qt;
        /** Quantum initial probability vector per class. */
        public Matrix[] qa;
        /** False for a quantum with no renewal phase-type form (simulation only). */
        public boolean[] markovian;
    }

    /** True when the distribution is a renewal phase-type law with a state-space form. */
    public static boolean isPhaseType(Distribution d) {
        return d instanceof Exp || d instanceof Erlang || d instanceof HyperExp || d instanceof PH
                || d instanceof APH || d instanceof Coxian;
    }

    /**
     * Derived description of the RR block at node ind, or null when the node is
     * not an RR station. Memoized on the node parameters.
     */
    public static Info info(NetworkStruct sn, int ind) {
        if (sn.isstation.get(ind, 0) == 0) {
            return null;
        }
        int ist = (int) sn.nodeToStation.get(0, ind);
        if (ist < 0) {
            return null;
        }
        Station station = sn.stations.get(ist);
        if (sn.sched.get(station) != SchedStrategy.RR) {
            return null;
        }
        NodeParam np = (sn.nodeparam == null) ? null : sn.nodeparam.get(sn.nodes.get(ind));
        QueueNodeParam qnp = (np instanceof QueueNodeParam) ? (QueueNodeParam) np : null;
        if (qnp != null && qnp.rrinfo != null) {
            return qnp.rrinfo;
        }
        int R = sn.nclasses;
        Info ri = new Info();
        ri.K = new int[R];
        ri.Q = new int[R];
        ri.off = new int[R];
        ri.qT = new Matrix[R];
        ri.qt = new Matrix[R];
        ri.qa = new Matrix[R];
        ri.markovian = new boolean[R];
        for (int r = 0; r < R; r++) {
            JobClass jc = sn.jobclasses.get(r);
            MatrixCell pr = (sn.proc == null || sn.proc.get(station) == null) ? null : sn.proc.get(station).get(jc);
            ri.K[r] = (pr == null || pr.size() == 0 || pr.get(0) == null || pr.get(0).isEmpty()) ? 1 : pr.get(0).getNumRows();
            Distribution qd = (qnp == null || qnp.rrQuantum == null) ? null : qnp.rrQuantum.get(jc);
            if (qd == null) {
                throw new LineInputException(ErrorId.input("Model"), "Round-robin station "
                        + sn.nodenames.get(ind) + " has no quantum for class " + jc.getName() + ".");
            }
            if (!isPhaseType(qd)) {
                ri.markovian[r] = false;
                ri.Q[r] = 1;
                ri.qT[r] = Matrix.singleton(-1);
                ri.qt[r] = Matrix.singleton(1);
                ri.qa[r] = Matrix.singleton(1);
                continue;
            }
            MatrixCell qp = ((Markovian) qd).getProcess();
            Matrix D0 = qp.get(0);
            ri.markovian[r] = true;
            ri.Q[r] = D0.getNumRows();
            ri.qT[r] = D0;
            Matrix t = new Matrix(D0.getNumRows(), 1);
            for (int i = 0; i < D0.getNumRows(); i++) {
                double s = 0;
                for (int j = 0; j < D0.getNumCols(); j++) {
                    s += D0.get(i, j);
                }
                t.set(i, 0, -s);
            }
            ri.qt[r] = t;
            ri.qa[r] = map_pie(qp.get(0), qp.get(1));
        }
        int acc = 0;
        for (int r = 0; r < R; r++) {
            ri.off[r] = acc;
            acc += ri.K[r] * ri.Q[r];
        }
        ri.width = acc;
        if (qnp != null) {
            qnp.rrinfo = ri;
        }
        return ri;
    }

    /** Column (0-based, inside the RR block) of m(r,k,q). */
    public static int col(Info ri, int r, int k, int q) {
        return ri.off[r] + k * ri.Q[r] + q;
    }

    /**
     * Append the RR block to the rows of space, which hold the
     * [buffer | server | modulation and routing vars] layout of the station.
     * Each row is expanded over every split of the server counts across the
     * quantum phases; with initOnly every job in service gets the first quantum
     * phase it can start in.
     */
    public static Matrix space(NetworkStruct sn, int ind, Matrix space, boolean initOnly) {
        Info ri = info(sn, ind);
        if (ri == null) {
            return space;
        }
        if (space == null || space.isEmpty() || space.getNumRows() == 0) {
            int w = (space == null) ? 0 : space.getNumCols();
            return new Matrix(0, w + ri.width);
        }
        int R = sn.nclasses;
        int sumK = 0;
        for (int r = 0; r < R; r++) sumK += ri.K[r];
        int nrv = 0;
        for (int c = 0; c < 2 * R; c++) nrv += (int) sn.nvars.get(ind, c);
        int w = space.getNumCols();
        int srv0 = w - nrv - sumK;
        List<double[]> out = new ArrayList<double[]>();
        for (int row = 0; row < space.getNumRows(); row++) {
            List<double[]> blocks = new ArrayList<double[]>();
            blocks.add(new double[0]);
            int kk = 0;
            for (int r = 0; r < R; r++) {
                for (int k = 0; k < ri.K[r]; k++) {
                    int nrk = (int) Math.round(space.get(row, srv0 + kk));
                    kk++;
                    int Q = ri.Q[r];
                    List<double[]> splits = new ArrayList<double[]>();
                    if (initOnly) {
                        int q0 = 0;
                        for (int q = 0; q < Q; q++) {
                            if (ri.qa[r].get(q) > 0) { q0 = q; break; }
                        }
                        double[] b = new double[Q];
                        b[q0] = nrk;
                        splits.add(b);
                    } else {
                        compositions(Q, nrk, new double[Q], 0, splits);
                    }
                    List<double[]> nb = new ArrayList<double[]>();
                    for (double[] a : blocks) {
                        for (double[] b : splits) {
                            double[] c = new double[a.length + b.length];
                            System.arraycopy(a, 0, c, 0, a.length);
                            System.arraycopy(b, 0, c, a.length, b.length);
                            nb.add(c);
                        }
                    }
                    blocks = nb;
                }
            }
            for (double[] b : blocks) {
                double[] full = new double[w + b.length];
                for (int c = 0; c < w; c++) full[c] = space.get(row, c);
                System.arraycopy(b, 0, full, w, b.length);
                out.add(full);
            }
        }
        Matrix res = new Matrix(out.size(), w + ri.width);
        for (int i = 0; i < out.size(); i++) {
            double[] a = out.get(i);
            for (int c = 0; c < a.length; c++) res.set(i, c, a[c]);
        }
        return res;
    }

    // Every way to place n identical jobs in Q phases, in the order of
    // State.spaceClosedSingle (the last phase varies slowest is immaterial: the
    // generator is built over the set, and the walkers sort states anyway).
    private static void compositions(int Q, int n, double[] cur, int pos, List<double[]> out) {
        if (pos == Q - 1) {
            double[] c = cur.clone();
            c[pos] = n;
            out.add(c);
            return;
        }
        for (int v = n; v >= 0; v--) {
            cur[pos] = v;
            compositions(Q, n - v, cur, pos + 1, out);
        }
        cur[pos] = 0;
    }

    private static double cdScalar(Map<Station, SerializableFunction<Matrix, Matrix>> cdscaling,
                                   Station st, double[] nir, int classIdx) {
        SerializableFunction<Matrix, Matrix> f = (cdscaling != null) ? cdscaling.get(st) : null;
        if (f == null) {
            return 1.0;
        }
        Matrix n = new Matrix(1, nir.length);
        for (int r = 0; r < nir.length; r++) n.set(0, r, nir[r]);
        Matrix v = f.apply(n);
        return v.get(Math.min(classIdx, v.length() - 1));
    }

    /**
     * Event handler of an RR station; see the class comment for the dynamics.
     * ARV is passive, DEP and PHASE (service phase move, quantum phase move,
     * quantum expiry) are active.
     */
    public static Ret.EventResult afterEventStationRR(NetworkStruct sn, int ind, int ist, Matrix inspace,
                                                      EventType event, int jobClass, boolean isSimulation,
                                                      int R, Matrix K, Matrix lldscaling, int lldlimit,
                                                      Map<Station, SerializableFunction<Matrix, Matrix>> cdscaling, int V) {
        Info ri = info(sn, ind);
        for (int r = 0; r < R; r++) {
            if (!ri.markovian[r]) {
                throw new LineUnsupportedException(ErrorId.unsupported("Det"), "The quantum of class "
                        + sn.jobclasses.get(r).getName() + " at round-robin station " + sn.nodenames.get(ind)
                        + " has no renewal phase-type form, so it has no state-space representation. Use a phase-type "
                        + "quantum (Exp, Erlang, HyperExp, APH, Coxian, PH) or simulate the model with SolverLDES.");
            }
        }
        for (int r = 0; r < R; r++) {
            if (sn.nvars.get(ind, r) > 0) {
                throw new LineUnsupportedException(ErrorId.unsupported("MAP"), "Round-robin station "
                        + sn.nodenames.get(ind) + " has a Markov-modulated (MAP) service, whose modulating phase "
                        + "would have to survive the quantum preemptions; this is not encoded.");
            }
        }
        if (event != EventType.ARV && event != EventType.DEP && event != EventType.PHASE) {
            throw new LineUnsupportedException(ErrorId.unsupported("SchedStrategy_RR"), "Event " + event
                    + " is not supported at round-robin station " + sn.nodenames.get(ind)
                    + " (no reneging, retrial, breakdown or switchover at an RR queue).");
        }
        if (event == EventType.ARV && sn.issignal != null && sn.issignal.getNumElements() > jobClass
                && sn.issignal.get(jobClass) > 0) {
            throw new LineUnsupportedException(ErrorId.unsupported("Signal"), "Signal (negative customer) arrivals "
                    + "are not supported at round-robin station " + sn.nodenames.get(ind) + ".");
        }
        Station station = sn.stations.get(ist);
        int[] Kc = new int[R];
        int[] Ksh = new int[R];
        int sumK = 0;
        for (int r = 0; r < R; r++) {
            Kc[r] = (int) K.get(r);
            Ksh[r] = sumK;
            sumK += Kc[r];
        }
        int W = inspace.getNumCols();
        int bufw = W - sumK - V;
        int nrv = 0;
        for (int c = 0; c < 2 * R; c++) nrv += (int) sn.nvars.get(ind, c);
        int rroff = bufw + sumK + nrv;
        double S = sn.nservers.get(ist);
        double cap = sn.cap.get(ist);
        int c = jobClass;
        JobClass jc = sn.jobclasses.get(c);

        List<double[]> rows = new ArrayList<double[]>();
        List<Double> rates = new ArrayList<Double>();
        List<Double> probs = new ArrayList<Double>();
        List<double[]> starts = new ArrayList<double[]>();
        List<double[]> preempts = new ArrayList<double[]>();

        for (int row = 0; row < inspace.getNumRows(); row++) {
            double[] x = new double[W];
            for (int j = 0; j < W; j++) x[j] = inspace.get(row, j);
            int nbuf = 0;
            double[] nir = new double[R];
            for (int j = 0; j < bufw; j += 2) {
                int cl = (int) x[j];
                if (cl > 0) { nbuf++; nir[cl - 1] += 1; }
            }
            int nsrv = 0;
            for (int r = 0; r < R; r++) {
                for (int k = 0; k < Kc[r]; k++) {
                    nsrv += (int) x[bufw + Ksh[r] + k];
                    nir[r] += x[bufw + Ksh[r] + k];
                }
            }
            int ni = nbuf + nsrv;
            double[] zero = new double[R];
            if (event == EventType.ARV) {
                if (sn.balkingStrategy != null && sn.balkingStrategy.get(station) != null
                        && sn.balkingStrategy.get(station).get(jc) != null) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Balking"),
                            "Balking is not supported at round-robin station " + sn.nodenames.get(ind) + ".");
                }
                if (ni + 1 > cap || nir[c] + 1 > sn.classcap.get(ist, c)) {
                    if (State.isPhysicalCapacity(sn, ist, c) && State.arrivalIsLost(sn, ist, c)) {
                        rows.add(x.clone()); rates.add(-1.0); probs.add(1.0);
                        starts.add(zero.clone()); preempts.add(zero.clone());
                    }
                    continue;
                }
                Matrix pentry = sn.pie.get(station).get(jc);
                for (int ke = 0; ke < Kc[c]; ke++) {
                    double pk = pentry.get(ke);
                    if (!(pk > 0)) continue;
                    if (nsrv < S) {
                        for (int q = 0; q < ri.Q[c]; q++) {
                            double qa = ri.qa[c].get(q);
                            if (!(qa > 0)) continue;
                            double[] y = x.clone();
                            y[bufw + Ksh[c] + ke] += 1;
                            y[rroff + col(ri, c, ke, q)] += 1;
                            double[] st = zero.clone(); st[c] = 1;
                            rows.add(y); rates.add(-1.0); probs.add(pk * qa);
                            starts.add(st); preempts.add(zero.clone());
                        }
                    } else {
                        double[] y = bufPush(x, bufw, c + 1, ke + 1);
                        rows.add(y); rates.add(-1.0); probs.add(pk);
                        starts.add(zero.clone()); preempts.add(zero.clone());
                    }
                }
            } else {
                double scale = 1.0;
                if (ni > 0) {
                    scale = cdScalar(cdscaling, station, nir, c)
                            * lldscaling.get(ist, Math.min(ni, lldlimit) - 1);
                }
                if (event == EventType.DEP) {
                    double[] xv = routeAdvance(sn, ind, R, x, bufw + sumK, c);
                    Matrix mu = sn.mu.get(station).get(jc);
                    Matrix phi = sn.phi.get(station).get(jc);
                    for (int k = 0; k < Kc[c]; k++) {
                        double tk = mu.get(k) * phi.get(k);
                        if (!(tk > 0)) continue;
                        for (int q = 0; q < ri.Q[c]; q++) {
                            double m = x[rroff + col(ri, c, k, q)];
                            if (m <= 0) continue;
                            double[] y = xv.clone();
                            y[bufw + Ksh[c] + k] -= 1;
                            y[rroff + col(ri, c, k, q)] -= 1;
                            List<double[]> ys = new ArrayList<double[]>();
                            List<Double> ps = new ArrayList<Double>();
                            List<double[]> sts = new ArrayList<double[]>();
                            promote(y, bufw, Ksh, ri, rroff, R, ys, ps, sts);
                            for (int j = 0; j < ys.size(); j++) {
                                rows.add(ys.get(j)); rates.add(scale * m * tk * ps.get(j)); probs.add(1.0);
                                starts.add(sts.get(j)); preempts.add(zero.clone());
                            }
                        }
                    }
                } else { // PHASE
                    Matrix D0 = sn.proc.get(station).get(jc).get(0);
                    Matrix T = ri.qT[c];
                    Matrix tq = ri.qt[c];
                    Matrix qa = ri.qa[c];
                    for (int k = 0; k < Kc[c]; k++) {
                        for (int q = 0; q < ri.Q[c]; q++) {
                            double m = x[rroff + col(ri, c, k, q)];
                            if (m <= 0) continue;
                            // service phase move, quantum phase kept
                            for (int kd = 0; kd < Kc[c]; kd++) {
                                if (kd == k || !(D0.get(k, kd) > 0)) continue;
                                double[] y = x.clone();
                                y[bufw + Ksh[c] + k] -= 1;
                                y[bufw + Ksh[c] + kd] += 1;
                                y[rroff + col(ri, c, k, q)] -= 1;
                                y[rroff + col(ri, c, kd, q)] += 1;
                                rows.add(y); rates.add(scale * m * D0.get(k, kd)); probs.add(1.0);
                                starts.add(zero.clone()); preempts.add(zero.clone());
                            }
                            // quantum phase move, service phase kept
                            for (int qd = 0; qd < ri.Q[c]; qd++) {
                                if (qd == q || !(T.get(q, qd) > 0)) continue;
                                double[] y = x.clone();
                                y[rroff + col(ri, c, k, q)] -= 1;
                                y[rroff + col(ri, c, k, qd)] += 1;
                                rows.add(y); rates.add(m * T.get(q, qd)); probs.add(1.0);
                                starts.add(zero.clone()); preempts.add(zero.clone());
                            }
                            // quantum expiry
                            double tqq = tq.get(q);
                            if (!(tqq > 0)) continue;
                            double[] y = x.clone();
                            y[bufw + Ksh[c] + k] -= 1;
                            y[rroff + col(ri, c, k, q)] -= 1;
                            if (nbuf == 0) {
                                for (int qd = 0; qd < ri.Q[c]; qd++) {
                                    if (!(qa.get(qd) > 0) || qd == q) continue;
                                    double[] z = y.clone();
                                    z[bufw + Ksh[c] + k] += 1;
                                    z[rroff + col(ri, c, k, qd)] += 1;
                                    rows.add(z); rates.add(m * tqq * qa.get(qd)); probs.add(1.0);
                                    starts.add(zero.clone()); preempts.add(zero.clone());
                                }
                            } else {
                                List<double[]> ys = new ArrayList<double[]>();
                                List<Double> ps = new ArrayList<Double>();
                                List<double[]> sts = new ArrayList<double[]>();
                                promote(y, bufw, Ksh, ri, rroff, R, ys, ps, sts);
                                for (int j = 0; j < ys.size(); j++) {
                                    double[] z = bufPush(ys.get(j), bufw, c + 1, k + 1);
                                    double[] pr = zero.clone(); pr[c] = 1;
                                    rows.add(z); rates.add(m * tqq * ps.get(j)); probs.add(1.0);
                                    starts.add(sts.get(j)); preempts.add(pr);
                                }
                            }
                        }
                    }
                }
            }
        }

        if (isSimulation && rows.size() > 1) {
            int pick;
            double u = Maths.rand();
            if (event == EventType.ARV) {
                double tot = 0;
                for (Double p : probs) tot += p;
                pick = sample(probs, tot, u);
                double[] r0 = rows.get(pick), s0 = starts.get(pick), p0 = preempts.get(pick);
                rows.clear(); starts.clear(); preempts.clear(); rates.clear(); probs.clear();
                rows.add(r0); starts.add(s0); preempts.add(p0); rates.add(-1.0); probs.add(1.0);
            } else {
                double tot = 0;
                for (Double p : rates) tot += p;
                pick = sample(rates, tot, u);
                double[] r0 = rows.get(pick), s0 = starts.get(pick), p0 = preempts.get(pick);
                rows.clear(); starts.clear(); preempts.clear(); rates.clear(); probs.clear();
                rows.add(r0); starts.add(s0); preempts.add(p0); rates.add(tot); probs.add(1.0);
            }
        }

        int wmax = 0;
        for (double[] a : rows) wmax = Math.max(wmax, a.length);
        int n = rows.size();
        Matrix outspace = new Matrix(n, n == 0 ? W : wmax);
        Matrix outrate = new Matrix(n, 1);
        Matrix outprob = new Matrix(n, 1);
        Matrix outstart = new Matrix(n, R);
        Matrix outpreempt = new Matrix(n, R);
        for (int i = 0; i < n; i++) {
            double[] a = rows.get(i);
            int pad = wmax - a.length; // the buffer is right-aligned: pad on the left
            for (int j = 0; j < a.length; j++) outspace.set(i, pad + j, a[j]);
            outrate.set(i, 0, rates.get(i));
            outprob.set(i, 0, probs.get(i));
            for (int r = 0; r < R; r++) {
                outstart.set(i, r, starts.get(i)[r]);
                outpreempt.set(i, r, preempts.get(i)[r]);
            }
        }
        return new Ret.EventResult(outspace, outrate, outprob, outstart, outpreempt);
    }

    private static int sample(List<Double> w, double tot, double u) {
        double acc = 0;
        for (int i = 0; i < w.size(); i++) {
            acc += w.get(i) / tot;
            if (u <= acc) return i;
        }
        return w.size() - 1;
    }

    /**
     * Put a (class cl, phase ph) job, both 1-based, at the TAIL of the
     * right-aligned buffer (the rightmost empty pair), prepending an empty pair
     * when the buffer is full.
     */
    static double[] bufPush(double[] x, int bufw, int cl, int ph) {
        int e = -1;
        for (int j = bufw - 2; j >= 0; j -= 2) {
            if (x[j] == 0) { e = j; break; }
        }
        double[] y;
        if (e < 0) {
            y = new double[x.length + 2];
            System.arraycopy(x, 0, y, 2, x.length);
            e = 0;
        } else {
            y = x.clone();
        }
        y[e] = cl;
        y[e + 1] = ph;
        return y;
    }

    /**
     * Move the HEAD of the buffer (the rightmost non-empty pair) into service
     * with its stored service phase and a fresh quantum, one successor per
     * initial quantum phase. A row with an empty buffer is returned unchanged.
     */
    static void promote(double[] y, int bufw, int[] Ksh, Info ri, int rroff, int R,
                        List<double[]> ys, List<Double> ps, List<double[]> sts) {
        int h = -1;
        for (int j = bufw - 2; j >= 0; j -= 2) {
            if (y[j] > 0) { h = j; break; }
        }
        if (h < 0) {
            ys.add(y);
            ps.add(1.0);
            sts.add(new double[R]);
            return;
        }
        int cl = (int) y[h] - 1;
        int kc = (int) y[h + 1] - 1;
        double[] z0 = y.clone();
        // shift the pairs left of the head one pair to the right, freeing the leftmost
        for (int j = h + 1; j >= 2; j--) {
            z0[j] = y[j - 2];
        }
        z0[0] = 0;
        z0[1] = 0;
        z0[bufw + Ksh[cl] + kc] += 1;
        for (int q = 0; q < ri.Q[cl]; q++) {
            double qa = ri.qa[cl].get(q);
            if (!(qa > 0)) continue;
            double[] z = z0.clone();
            z[rroff + col(ri, cl, kc, q)] += 1;
            double[] st = new double[R];
            st[cl] = 1;
            ys.add(z);
            ps.add(qa);
            sts.add(st);
        }
    }

    // Advance the round-robin routing pointer of the departing class, as the
    // FCFS DEP arm of AfterEventStation does.
    private static double[] routeAdvance(NetworkStruct sn, int ind, int R, double[] x, int varstart, int cls) {
        RoutingStrategy rs = sn.routing.get(sn.nodes.get(ind)).get(sn.jobclasses.get(cls));
        if (rs != RoutingStrategy.RROBIN && rs != RoutingStrategy.WRROBIN) {
            return x;
        }
        int nsum = 0;
        for (int j = 0; j <= R + cls; j++) nsum += (int) sn.nvars.get(ind, j);
        int slot = varstart + nsum - 1;
        double[] y = x.clone();
        if (rs == RoutingStrategy.RROBIN) {
            Matrix ol = sn.nodeparam.get(sn.nodes.get(ind)).outlinks.get(sn.jobclasses.get(cls));
            int no = ol.length();
            int idx = -1;
            for (int i = 0; i < no; i++) {
                if (y[slot] == ol.get(i)) { idx = i; break; }
            }
            if (idx >= 0) {
                y[slot] = (idx < no - 1) ? ol.get(idx + 1) : ol.get(0);
            }
        } else {
            Matrix wol = sn.nodeparam.get(sn.nodes.get(ind)).weightedOutlinks.get(sn.jobclasses.get(cls));
            int cyc = (wol == null) ? 0 : wol.length();
            if (cyc > 0) {
                int pos = (int) y[slot];
                y[slot] = (pos >= 1 && pos < cyc) ? (pos + 1) : 1;
            }
        }
        return y;
    }
}
