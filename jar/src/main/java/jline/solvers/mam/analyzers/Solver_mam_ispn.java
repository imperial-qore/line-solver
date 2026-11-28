/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.mam.analyzers;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;

import jline.api.spn.Spn_ispn;
import jline.io.ErrorId;
import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.TimingStrategy;
import jline.lang.nodeparam.TransitionNodeParam;
import jline.lang.nodes.StatefulNode;
import jline.solvers.SolverOptions;
import jline.solvers.mam.MAMResult;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import static jline.io.InputOutput.line_error;

/**
 * The 'ispn' method of SolverMAM: steady state of a stochastic Petri net with
 * exactly one unbounded place, solved as a quasi-birth-death process by the
 * matrix-geometric method (Haverkort 1998, ch. 17; {@link Spn_ispn}).
 *
 * <p>The net is flattened to (place, class) levels, place-major, so level
 * pp*R+k is class k in place pp. An open class arriving from a Source to a
 * Place becomes a timed transition with no input place, firing at the arrival
 * rate times the routing probability; tokens a mode sends to a Sink are
 * dropped. The unbounded level is {@code options.config.ispn_place} when set
 * (a place name, or "place.class" in a multiclass net), and otherwise the one
 * level no non-negative S-invariant covers.</p>
 *
 * <p>The measures follow SolverCTMC on a Petri net: QN is the mean number of
 * tokens in the place, UN = QN, TN the token rate out of the place (the sum
 * over the modes of their firing rate times the input multiplicity) and
 * RN = QN / TN. The Source row carries the arrival rate.</p>
 *
 * <p>MATLAB twin: {@code solver_mam_ispn.m}. Python twin:
 * {@code api/solvers/mam/ispn.py}.</p>
 */
public final class Solver_mam_ispn {

    private static final String CALLER = "solver_mam_ispn";

    private Solver_mam_ispn() {}

    /** The flattened net and the iSPN result of the last call, for inspection. */
    public static class Info {
        public Spn_ispn.Result res;
        public double[][] pre, post, inh;
        public double[] rate, srv, m0;
        public boolean[] imm;
        public int p0;
        public List<String> levelname = new ArrayList<String>();
        public List<String> transitionname = new ArrayList<String>();
    }

    public static MAMResult solver_mam_ispn(NetworkStruct sn, SolverOptions options) {
        return solve(sn, options, null);
    }

    /** As {@link #solver_mam_ispn}, filling INFO when it is not null. */
    public static MAMResult solve(NetworkStruct sn, SolverOptions options, Info info) {
        int R = sn.nclasses;
        int nnodes = sn.nnodes;
        List<Integer> places = new ArrayList<Integer>();
        List<Integer> transitions = new ArrayList<Integer>();
        for (int i = 0; i < nnodes; i++) {
            NodeType t = sn.nodetype.get(i);
            if (t == NodeType.Place) places.add(i);
            else if (t == NodeType.Transition) transitions.add(i);
            else if (t != NodeType.Source && t != NodeType.Sink) {
                line_error(ErrorId.unsupported("Structure"), CALLER, "node " + sn.nodenames.get(i)
                        + " is neither a Place, a Transition, a Source nor a Sink; the ispn method solves "
                        + "pure stochastic Petri nets");
            }
        }
        if (places.isEmpty()) {
            line_error(ErrorId.input("Argument"), CALLER, "the ispn method needs a model holding Place nodes");
        }
        int NP = places.size();
        int PL = NP * R;

        List<double[]> preC = new ArrayList<double[]>(), postC = new ArrayList<double[]>(),
                inhC = new ArrayList<double[]>();
        List<Double> rate = new ArrayList<Double>(), srv = new ArrayList<Double>();
        List<Boolean> imm = new ArrayList<Boolean>();
        List<String> tname = new ArrayList<String>();

        // ---- modes of the transitions
        for (int ind : transitions) {
            NodeParam np = sn.nodeparam.get(sn.nodes.get(ind));
            if (!(np instanceof TransitionNodeParam)) continue;
            TransitionNodeParam tp = (TransitionNodeParam) np;
            for (int m = 0; m < tp.nmodes; m++) {
                if (tp.firingdep != null && tp.firingdep.size() > m && tp.firingdep.get(m) != null) {
                    line_error(ErrorId.unsupported("Structure"), CALLER, String.format("mode %d of transition %s "
                            + "has a marking-dependent firing rate, which the ispn method does not support",
                            m + 1, sn.nodenames.get(ind)));
                }
                boolean isimm = tp.timing != null && tp.timing.size() > m
                        && tp.timing.get(m) == TimingStrategy.IMMEDIATE;
                double r;
                if (isimm) {
                    r = (tp.fireweight != null && tp.fireweight.getNumElements() > m) ? tp.fireweight.get(m) : 1.0;
                } else {
                    MatrixCell proc = firingProc(tp, m);
                    if (proc == null || proc.size() < 2 || proc.get(0) == null || proc.get(0).getNumRows() != 1) {
                        line_error(ErrorId.unsupported("NonExponential"), CALLER, String.format("mode %d of "
                                + "transition %s has a non-exponential firing time; the ispn method needs "
                                + "exponential or immediate transitions", m + 1, sn.nodenames.get(ind)));
                    }
                    r = proc.get(1).get(0, 0);
                }
                double[] a = new double[PL], b = new double[PL], h = new double[PL];
                for (int pp = 0; pp < NP; pp++) {
                    for (int k = 0; k < R; k++) {
                        int nd = places.get(pp);
                        a[pp * R + k] = Math.max(0.0, arc(tp.enabling, m, nd, k, 0.0));
                        b[pp * R + k] = Math.max(0.0, arc(tp.firing, m, nd, k, 0.0));
                        double ih = arc(tp.inhibiting, m, nd, k, Double.POSITIVE_INFINITY);
                        // a zero threshold is the "no arc" filler of older models
                        h[pp * R + k] = ih <= 0 ? Double.POSITIVE_INFINITY : ih;
                    }
                }
                double ns = (tp.nmodeservers != null && tp.nmodeservers.getNumElements() > m)
                        ? tp.nmodeservers.get(m) : 1.0;
                if (ns >= 1e9) ns = Double.POSITIVE_INFINITY;   // GlobalConstants.MaxInt: infinite servers
                preC.add(a); postC.add(b); inhC.add(h);
                rate.add(r); imm.add(isimm); srv.add(ns);
                String mn = (tp.modenames != null && tp.modenames.size() > m && tp.modenames.get(m) != null)
                        ? tp.modenames.get(m) : "m" + (m + 1);
                tname.add(sn.nodenames.get(ind) + "." + mn);
            }
        }
        int nmodes = rate.size();

        // ---- arrivals from Sources, as transitions with no input place
        double[] lambda = new double[R];
        int[] srcst = new int[R];
        Arrays.fill(srcst, -1);
        for (int ind = 0; ind < nnodes; ind++) {
            if (sn.nodetype.get(ind) != NodeType.Source) continue;
            int ist = (int) sn.nodeToStation.get(ind);
            for (int k = 0; k < R; k++) {
                double lk = sn.rates.get(ist, k);
                if (Double.isNaN(lk) || lk <= 0) continue;
                ProcessType pt = null;
                Map<jline.lang.JobClass, ProcessType> row = sn.procid.get(sn.stations.get(ist));
                if (row != null) pt = row.get(sn.jobclasses.get(k));
                if (pt != ProcessType.EXP) {
                    line_error(ErrorId.unsupported("NonExponential"), CALLER, "class " + sn.classnames.get(k)
                            + " arrives at the Source with a non-exponential process; the ispn method needs "
                            + "Poisson arrivals");
                }
                lambda[k] += lk;
                srcst[k] = ist;
                for (int jnd = 0; jnd < nnodes; jnd++) {
                    for (int r = 0; r < R; r++) {
                        double pr = sn.rtnodes.get(ind * R + k, jnd * R + r);
                        if (pr <= 0) continue;
                        int pp = places.indexOf(jnd);
                        if (pp < 0) {
                            line_error(ErrorId.unsupported("Structure"), CALLER, "the Source routes class "
                                    + sn.classnames.get(k) + " to " + sn.nodenames.get(jnd) + ", which is not a Place");
                        }
                        double[] b = new double[PL], h = new double[PL];
                        Arrays.fill(h, Double.POSITIVE_INFINITY);
                        b[pp * R + r] = 1.0;
                        preC.add(new double[PL]); postC.add(b); inhC.add(h);
                        rate.add(lk * pr); imm.add(false); srv.add(1.0);
                        tname.add(sn.nodenames.get(ind) + "." + sn.classnames.get(k));
                    }
                }
            }
        }
        int T = rate.size();
        double[][] pre = new double[PL][T], post = new double[PL][T], inh = new double[PL][T];
        for (int c = 0; c < T; c++) {
            for (int l = 0; l < PL; l++) {
                pre[l][c] = preC.get(c)[l];
                post[l][c] = postC.get(c)[l];
                inh[l][c] = inhC.get(c)[l];
            }
        }
        double[] rateA = new double[T], srvA = new double[T];
        boolean[] immA = new boolean[T];
        for (int c = 0; c < T; c++) {
            rateA[c] = rate.get(c);
            srvA[c] = srv.get(c);
            immA[c] = imm.get(c);
        }

        // ---- initial marking
        double[] m0 = new double[PL];
        boolean anyset = false;
        for (int pp = 0; pp < NP; pp++) {
            int isf = (int) sn.nodeToStateful.get(places.get(pp));
            if (sn.state == null || isf < 0 || isf >= sn.stateful.size()) continue;
            StatefulNode sf = sn.stateful.get(isf);
            Matrix st = sn.state.get(sf);
            if (st == null || st.getNumCols() < R || st.getNumRows() < 1) continue;
            for (int k = 0; k < R; k++) {
                m0[pp * R + k] = st.get(0, st.getNumCols() - R + k);
                anyset |= m0[pp * R + k] != 0;
            }
        }
        if (!anyset) {
            for (int k = 0; k < R; k++) {
                double nj = sn.njobs.get(k);
                if (Double.isFinite(nj) && nj > 0) {
                    int nd = (int) sn.stationToNode.get((int) sn.refstat.get(k));
                    int pp = places.indexOf(nd);
                    if (pp >= 0) m0[pp * R + k] = nj;
                }
            }
        }

        // ---- level names and the unbounded level
        List<String> lname = new ArrayList<String>();
        List<String> pnames = new ArrayList<String>();
        for (int pp = 0; pp < NP; pp++) {
            pnames.add(sn.nodenames.get(places.get(pp)));
            for (int k = 0; k < R; k++) {
                lname.add(R == 1 ? sn.nodenames.get(places.get(pp))
                        : sn.nodenames.get(places.get(pp)) + "." + sn.classnames.get(k));
            }
        }
        Object want = (options != null && options.config != null) ? options.config.get("ispn_place") : null;
        int p0 = -1;
        if (want != null && !want.toString().isEmpty()) {
            String w = want.toString();
            p0 = lname.indexOf(w);
            if (p0 < 0 && R > 1 && pnames.contains(w)) {
                int pp = pnames.indexOf(w);
                int used = -1, nused = 0;
                for (int k = 0; k < R; k++) {
                    boolean u = false;
                    for (int c = 0; c < T; c++) u |= pre[pp * R + k][c] != 0 || post[pp * R + k][c] != 0;
                    if (u) {
                        used = k;
                        nused++;
                    }
                }
                if (nused == 1) p0 = pp * R + used;
            }
            if (p0 < 0) {
                line_error(ErrorId.input("Argument"), CALLER, "options.config.ispn_place = '" + w
                        + "' names no place level; the levels are " + String.join(", ", lname));
            }
        } else {
            double[][] C = new double[PL][T];
            for (int l = 0; l < PL; l++) for (int c = 0; c < T; c++) C[l][c] = post[l][c] - pre[l][c];
            boolean[] covered = Spn_ispn.spn_ispn_covered(C);
            List<Integer> cand = new ArrayList<Integer>();
            for (int l = 0; l < PL; l++) {
                boolean used = m0[l] > 0;
                for (int c = 0; c < T; c++) used |= pre[l][c] != 0 || post[l][c] != 0;
                if (!covered[l] && used) cand.add(l);
            }
            if (cand.isEmpty()) {
                line_error(ErrorId.unsupported("Structure"), CALLER, "every place is covered by a non-negative "
                        + "S-invariant, so the net is bounded and has a finite state space; solve it with SolverCTMC");
            } else if (cand.size() > 1) {
                List<String> cn = new ArrayList<String>();
                for (int l : cand) cn.add(lname.get(l));
                line_error(ErrorId.unsupported("Structure"), CALLER, "the iSPN needs exactly one unbounded place, "
                        + "but " + cand.size() + " places are not covered by an S-invariant (" + String.join(", ", cn)
                        + "); name the unbounded one with options.config.ispn_place");
            }
            p0 = cand.get(0);
        }

        // ---- solve
        Spn_ispn.Options iopt = new Spn_ispn.Options();
        Object ml = (options != null && options.config != null) ? options.config.get("ispn_maxlevel") : null;
        if (ml instanceof Number) iopt.maxlevel = ((Number) ml).intValue();
        Spn_ispn.Result res = Spn_ispn.spn_ispn(pre, post, inh, rateA, immA, srvA, m0, p0, iopt);

        // ---- pack the analyzer contract
        int M = sn.nstations;
        Matrix QN = new Matrix(M, R), UN = new Matrix(M, R), RN = new Matrix(M, R), TN = new Matrix(M, R);
        for (int pp = 0; pp < NP; pp++) {
            int ist = (int) sn.nodeToStation.get(places.get(pp));
            for (int k = 0; k < R; k++) {
                int l = pp * R + k;
                double q = res.meanmarking[l];
                double tn = 0;
                for (int c = 0; c < nmodes; c++) tn += res.tput[c] * pre[l][c];
                QN.set(ist, k, q);
                UN.set(ist, k, q);
                TN.set(ist, k, tn);
                if (tn > 0) RN.set(ist, k, q / tn);
            }
        }
        Matrix XN = new Matrix(1, R), CN = new Matrix(1, R);
        for (int k = 0; k < R; k++) {
            if (srcst[k] >= 0) {
                TN.set(srcst[k], k, lambda[k]);
                XN.set(0, k, lambda[k]);
            } else if (sn.refstat != null && sn.refstat.get(k) >= 0 && sn.refstat.get(k) < M) {
                XN.set(0, k, TN.get((int) sn.refstat.get(k), k));
            }
            if (XN.get(0, k) > 0) {
                double s = 0;
                for (int i = 0; i < M; i++) s += QN.get(i, k);
                CN.set(0, k, s / XN.get(0, k));
            }
        }
        MAMResult out = new MAMResult();
        out.QN = QN; out.UN = UN; out.RN = RN; out.TN = TN; out.CN = CN; out.XN = XN;
        out.method = "ispn";
        out.iter = 1;
        if (info != null) {
            info.res = res; info.pre = pre; info.post = post; info.inh = inh;
            info.rate = rateA; info.srv = srvA; info.imm = immA; info.m0 = m0; info.p0 = p0;
            info.levelname = lname; info.transitionname = tname;
        }
        return out;
    }

    private static double arc(List<Matrix> mats, int m, int node, int cls, double dflt) {
        if (mats == null || mats.size() <= m || mats.get(m) == null) return dflt;
        return mats.get(m).get(node, cls);
    }

    private static MatrixCell firingProc(TransitionNodeParam tp, int m) {
        if (tp.firingproc == null) return null;
        int i = 0;
        for (Map.Entry<jline.lang.Mode, MatrixCell> en : tp.firingproc.entrySet()) {
            if (i == m) return en.getValue();
            i++;
        }
        return null;
    }
}
