/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.fluid.petri;

import jline.lang.constant.TimingStrategy;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/**
 * The closed enabling term of every transition mode, the rate of every event
 * column, and the drift Jacobian. Java twin of the MATLAB
 * {@code fluid_petri_theta}, {@code fluid_petri_rates} and
 * {@code fluid_petri_jacobian}.
 */
public final class PetriSystem {

    private PetriSystem() {
    }

    /** The enabling terms and their derivatives, for one iterate. */
    public static final class Theta {
        public double[] theta;
        public int[][] dslot;
        public double[][] dval;
        public double[] dep;
        public int[][] depslot;
        public double[][] depval;
        /** The marking-dependent multiplier of each flow of a mode; null when no flow of the mode has one. */
        public double[][] fmul;
        /** Coordinate indices and dFMUL/dX there, per mode and flow. */
        public int[][][] fmslot;
        public double[][][] fmval;
    }

    /** One entry of the closure covariance, zero where the drift never reads it. */
    private static double sig(PetriTerms t, double[] s2, int a, int b) {
        if (a >= t.pairIndex.length || b >= t.pairIndex.length) {
            return 0.0;
        }
        int i = t.pairIndex[a][b];
        return i < 0 ? 0.0 : s2[i];
    }

    /**
     * The closed enabling term of every mode, and its derivative.
     *
     * <pre>  theta_j = ( prod_b Phi((thr_b - m_b)/sd_b) ) * E[ min_a(m_a/w_a), c_j ]</pre>
     *
     * <p>Both factors collapse to their first-order form at zero variance -- Phi
     * becomes the hard indicator and the min closure becomes min() -- so the
     * mean-field limit is one code path, not two.
     *
     * <p>THE INHIBITOR GATE IS WHY A PETRI NET NEEDS A SMOOTHED CLOSURE AT ALL,
     * quite apart from accuracy: the indicator is a step, and a Newton solver
     * has no derivative to descend on a step.
     *
     * <p>THE VARIANCES ARE UNKNOWNS, NOT FUNCTIONS OF X: s2 is pinned by its own
     * consistency row in the DAE, so the derivative is with respect to the MEANS
     * only.
     */
    public static Theta theta(PetriTerms t, double[] x, double[] s2) {
        return theta(t, x, s2, 0.0);
    }

    /**
     * As {@link #theta(PetriTerms, double[], double[])}, with the zero-variance inhibitor gate
     * smoothed to Phi((thr_b - m_b)/(gateWidth*max(1,thr_b))) when gateWidth is positive. Only the
     * first-order seed asks for it: its hard step makes a discontinuous drift that chatters at
     * the threshold, and a stiff stepper then cannot get past it.
     */
    public static Theta theta(PetriTerms t, double[] x, double[] s2, double gateWidth) {
        return theta(t, x, s2, gateWidth, gateWidth);
    }

    /**
     * As {@link #theta(PetriTerms, double[], double[], double)}, with a separate zero-variance width
     * for the FLUID guards. A fluid guard is the same gate on a level: 1{f_c >= tau} closes to
     * Phi((f_c - tau)/sd_c) and 1{f_c <= tau} to Phi((tau - f_c)/sd_c), and joins the inhibitor
     * product, so a mode whose guard is closed runs no servers; it neither fires nor pumps. A fluid
     * rate dependence h(f_c) multiplies the firing multiplier dep, evaluated at the mean level.
     */
    public static Theta theta(PetriTerms t, double[] x, double[] s2, double gateWidth, double guardWidth) {
        int nmod = t.modes.size();
        Theta th = new Theta();
        th.theta = new double[nmod];
        th.dslot = new int[nmod][];
        th.dval = new double[nmod][];
        th.dep = new double[nmod];
        th.depslot = new int[nmod][];
        th.depval = new double[nmod][];
        th.fmul = new double[nmod][];
        th.fmslot = new int[nmod][][];
        th.fmval = new double[nmod][][];

        // The marking-dependent flow multipliers, read at the mean marking like the firing one, each restricted
        // to the token places its flow declares it reads.
        for (int j = 0; j < nmod; j++) {
            PetriMode md = t.modes.get(j);
            boolean any = false;
            for (jline.util.SerializableFunction<Matrix, Double> ff : md.flowDepFun) {
                any = any || ff != null;
            }
            if (!any) {
                continue;
            }
            int nfl = md.flowSlot.size();
            th.fmul[j] = new double[nfl];
            th.fmslot[j] = new int[nfl][];
            th.fmval[j] = new double[nfl][];
            for (int f = 0; f < nfl; f++) {
                if (md.flowDepFun.get(f) == null) {
                    th.fmul[j][f] = 1.0;
                    th.fmslot[j][f] = new int[0];
                    th.fmval[j][f] = new double[0];
                    continue;
                }
                MarkFun mf = markFun(t, md.flowDepFun.get(f), x, md.flowDepRead.get(f));
                th.fmul[j][f] = mf.g;
                th.fmslot[j][f] = mf.slots;
                th.fmval[j][f] = mf.vals;
            }
        }

        if (s2 == null || s2.length == 0) {
            s2 = new double[Math.max(t.npair, 1)];
        }

        for (int j = 0; j < nmod; j++) {
            PetriMode md = t.modes.get(j);
            th.dep[j] = 1.0;
            th.depslot[j] = new int[0];
            th.depval[j] = new double[0];

            int A = md.arcSlot.size();
            double[] mu = new double[A];
            for (int a = 0; a < A; a++) {
                mu[a] = x[md.arcSlot.get(a)] / md.arcW.get(a);
            }
            Matrix Sarg = null;
            if (md.closable && A > 0) {
                Sarg = new Matrix(A, A);
                Sarg.fill(0.0);
                for (int a = 0; a < A; a++) {
                    for (int b = 0; b < A; b++) {
                        double v = sig(t, s2, md.arcSlot.get(a), md.arcSlot.get(b))
                                / (md.arcW.get(a) * md.arcW.get(b));
                        Sarg.set(a, b, v);
                    }
                }
            }
            PetriClosures.MinMulti mm = PetriClosures.minMultiClosure(mu, Sarg, md.c);

            int nb = md.inhSlot.size();
            int nguard = md.guardSlot.size();
            int ng = nb + nguard;
            double[] gate = new double[ng];
            double[] dgate = new double[ng];
            int[] gslots = new int[ng];
            double ginh = 1.0;
            for (int b = 0; b < nb; b++) {
                double mb = x[md.inhSlot.get(b)];
                double thr = md.inhThr.get(b);
                double vb = sig(t, s2, md.inhSlot.get(b), md.inhSlot.get(b));
                if (vb > 0) {
                    double sd = Math.sqrt(vb);
                    double zb = (thr - mb) / sd;
                    gate[b] = PetriClosures.normCdf(zb);
                    dgate[b] = -PetriClosures.normPdf(zb) / sd;
                } else if (gateWidth > 0) {
                    double w = gateWidth * Math.max(1.0, thr);
                    double zb = (thr - mb) / w;
                    gate[b] = PetriClosures.normCdf(zb);
                    dgate[b] = -PetriClosures.normPdf(zb) / w;
                } else {
                    gate[b] = (mb < thr - PetriClosures.FINE_TOL * Math.max(1.0, thr)) ? 1.0 : 0.0;
                    dgate[b] = 0.0;
                }
                gslots[b] = md.inhSlot.get(b);
                ginh *= gate[b];
            }
            // the fluid guards, closed by the marginal of the level
            for (int b = 0; b < nguard; b++) {
                int slot = md.guardSlot.get(b);
                double fb = x[slot];
                double thr = md.guardThr.get(b);
                double sgn = md.guardSgn.get(b);
                double vb = sig(t, s2, slot, slot);
                int g = nb + b;
                if (vb > 0) {
                    double sd = Math.sqrt(vb);
                    double zb = sgn * (fb - thr) / sd;
                    gate[g] = PetriClosures.normCdf(zb);
                    dgate[g] = sgn * PetriClosures.normPdf(zb) / sd;
                } else if (guardWidth > 0) {
                    double w = guardWidth * Math.max(1.0, thr);
                    double zb = sgn * (fb - thr) / w;
                    gate[g] = PetriClosures.normCdf(zb);
                    dgate[g] = sgn * PetriClosures.normPdf(zb) / w;
                } else {
                    double tolg = PetriClosures.FINE_TOL * Math.max(1.0, thr);
                    if (sgn > 0) {
                        gate[g] = (fb >= thr - tolg) ? 1.0 : 0.0;
                    } else {
                        gate[g] = (fb <= thr + tolg) ? 1.0 : 0.0;
                    }
                    dgate[g] = 0.0;
                }
                gslots[g] = slot;
                ginh *= gate[g];
            }

            List<Integer> slots = new ArrayList<Integer>();
            List<Double> vals = new ArrayList<Double>();
            for (int a = 0; a < A; a++) {
                slots.add(md.arcSlot.get(a));
                vals.add(ginh * mm.g[a] / md.arcW.get(a));
            }
            for (int b = 0; b < ng; b++) {
                double others;
                if (gate[b] != 0) {
                    others = ginh / gate[b];
                } else {
                    others = 1.0;
                    for (int q = 0; q < ng; q++) {
                        if (q != b) {
                            others *= gate[q];
                        }
                    }
                }
                slots.add(gslots[b]);
                vals.add(mm.h * others * dgate[b]);
            }
            // an arc and an inhibitor arc may share a coordinate, so accumulate
            TreeMap<Integer, Double> acc = new TreeMap<Integer, Double>();
            for (int q = 0; q < slots.size(); q++) {
                Integer s = slots.get(q);
                Double prev = acc.get(s);
                acc.put(s, (prev == null ? 0.0 : prev.doubleValue()) + vals.get(q).doubleValue());
            }
            int[] us = new int[acc.size()];
            double[] uv = new double[acc.size()];
            int p = 0;
            for (Map.Entry<Integer, Double> e : acc.entrySet()) {
                us[p] = e.getKey().intValue();
                uv[p] = e.getValue().doubleValue();
                p++;
            }
            th.theta[j] = ginh * mm.h;
            th.dslot[j] = us;
            th.dval[j] = uv;

            if (md.dep != null) {
                depOf(t, md, x, th, j);
            }
            if (!md.fdepSlot.isEmpty()) {
                fdepOf(md, x, th, j);
            }
        }
        return th;
    }

    /**
     * The fluid-dependent firing multiplier prod_i h_i(f_i), times the marking one already in
     * th.dep[j], with the gradient of the product. Each h_i is a user function of one level, so its
     * derivative is a central difference, one-sided at the empty level where h is not defined below zero.
     */
    private static void fdepOf(PetriMode md, double[] x, Theta th, int j) {
        int nfd = md.fdepSlot.size();
        double[] hv = new double[nfd];
        double[] hd = new double[nfd];
        for (int i = 0; i < nfd; i++) {
            double f = Math.max(0.0, x[md.fdepSlot.get(i)]);
            jline.util.SerializableFunction<Double, Double> hfun = md.fdepFun.get(i);
            hv[i] = hfun.apply(f).doubleValue();
            double step = Math.max(1e-6 * Math.abs(f), 1e-6);
            double fp = f + step;
            double fn = Math.max(0.0, f - step);
            hd[i] = (hfun.apply(fp).doubleValue() - hfun.apply(fn).doubleValue()) / (fp - fn);
        }
        double H = 1.0;
        for (int i = 0; i < nfd; i++) {
            H *= hv[i];
        }
        double g0 = th.dep[j];
        TreeMap<Integer, Double> acc = new TreeMap<Integer, Double>();
        for (int q = 0; q < th.depslot[j].length; q++) {
            Integer s = th.depslot[j][q];
            Double prev = acc.get(s);
            acc.put(s, (prev == null ? 0.0 : prev.doubleValue()) + th.depval[j][q] * H);
        }
        for (int i = 0; i < nfd; i++) {
            double others = 1.0;
            for (int q = 0; q < nfd; q++) {
                if (q != i) {
                    others *= hv[q];
                }
            }
            Integer s = md.fdepSlot.get(i);
            Double prev = acc.get(s);
            acc.put(s, (prev == null ? 0.0 : prev.doubleValue()) + g0 * others * hd[i]);
        }
        th.dep[j] = g0 * H;
        th.depslot[j] = new int[acc.size()];
        th.depval[j] = new double[acc.size()];
        int p = 0;
        for (Map.Entry<Integer, Double> e : acc.entrySet()) {
            th.depslot[j][p] = e.getKey().intValue();
            th.depval[j][p] = e.getValue().doubleValue();
            p++;
        }
    }

    /**
     * The marking-dependent firing multiplier and its gradient.
     *
     * <p>g is a user function of the (nnodes x nclasses) marking, so it is
     * evaluated at the MEAN marking -- a first-order closure of g, the same
     * order at which SolverCTMC evaluates it per state and the only one
     * available without the distribution of the marking. Its gradient has no
     * analytic form, so it is taken by central differences.
     */
    private static void depOf(PetriTerms t, PetriMode md, double[] x, Theta th, int j) {
        MarkFun mf = markFun(t, md.dep, x, null);
        th.dep[j] = mf.g;
        th.depslot[j] = mf.slots;
        th.depval[j] = mf.vals;
    }

    /** A user function of the marking, its value and its nonzero gradient entries. */
    private static final class MarkFun {
        double g;
        int[] slots;
        double[] vals;
    }

    /**
     * A user function of the (nnodes x nclasses) marking matrix and its gradient. readNodes restricts the
     * matrix to those node rows, the others held at 0; null or empty reads every token coordinate.
     */
    private static MarkFun markFun(PetriTerms t, jline.util.SerializableFunction<Matrix, Double> fun, double[] x,
                                   int[] readNodes) {
        List<Integer> coords = new ArrayList<Integer>();
        for (int s = 0; s < t.nm; s++) {
            boolean keep = readNodes == null || readNodes.length == 0;
            if (!keep) {
                for (int rn : readNodes) {
                    keep = keep || t.coordNode[s] == rn;
                }
            }
            if (keep) {
                coords.add(s);
            }
        }
        Matrix mm = new Matrix(t.I, t.K);
        mm.fill(0.0);
        for (int s : coords) {
            mm.set(t.coordNode[s], t.coordClass[s], x[s]);
        }
        MarkFun out = new MarkFun();
        out.g = fun.apply(mm).doubleValue();
        List<Integer> slots = new ArrayList<Integer>();
        List<Double> vals = new ArrayList<Double>();
        for (int s : coords) {
            double h = Math.max(1e-6 * Math.abs(x[s]), 1e-6);
            int i = t.coordNode[s];
            int k = t.coordClass[s];
            Matrix mp = mm.copy();
            mp.set(i, k, mm.get(i, k) + h);
            Matrix mn = mm.copy();
            mn.set(i, k, Math.max(0.0, mm.get(i, k) - h));
            double hh = mp.get(i, k) - mn.get(i, k);
            if (hh <= 0) {
                continue;
            }
            double d = (fun.apply(mp).doubleValue() - fun.apply(mn).doubleValue()) / hh;
            if (d != 0) {
                slots.add(s);
                vals.add(d);
            }
        }
        out.slots = new int[slots.size()];
        out.vals = new double[vals.size()];
        for (int q = 0; q < out.slots.length; q++) {
            out.slots[q] = slots.get(q).intValue();
            out.vals[q] = vals.get(q).doubleValue();
        }
        return out;
    }

    /**
     * The rate of every event column.
     *
     * <pre>
     *   kind 1  firing of mode j    single phase: rateBase*theta*dep
     *                               multi  phase: rateBase*y(j,h)
     *   kind 2  internal phase change             rateBase*y(j,h)
     *   kind 3  exogenous arrival                 a constant
     *   kind 4  firing of an IMMEDIATE mode       phi_j, an algebraic unknown
     *   kind 5  the server latch                  mu_j, a free-sign unknown
     *   kind 6  fluid flow of mode j              rateBase*theta_j, per running server; dep does
     *                                             not scale it, since it times the firing, not the flow
     * </pre>
     */
    public static double[] rates(PetriTerms t, double[] x, double[] phi, double[] mu, Theta th) {
        int nmod = t.modes.size();
        int[] immPos = new int[nmod];
        int[] latchPos = new int[nmod];
        for (int j = 0; j < nmod; j++) {
            immPos[j] = -1;
            latchPos[j] = -1;
        }
        for (int q = 0; q < t.immIdx.size(); q++) {
            immPos[t.immIdx.get(q)] = q;
        }
        for (int q = 0; q < t.latchMode.size(); q++) {
            latchPos[t.latchMode.get(q)] = q;
        }
        double[] r = new double[t.nev];
        for (int e = 0; e < t.nev; e++) {
            int k = t.evKind[e];
            if (k == 3) {
                r[e] = t.rateBase[e];
            } else if (k == 4) {
                r[e] = (phi == null) ? 0.0 : phi[immPos[t.evMode[e]]];
            } else if (k == 5) {
                r[e] = (mu == null) ? 0.0 : mu[latchPos[t.evMode[e]]];
            } else if (k == 6) {
                // theta is the running-server count of a single-phase mode, and the latch pins the phase
                // block of a multi-phase mode to it, so it is right for both
                int j = t.evMode[e];
                r[e] = t.rateBase[e] * th.theta[j];
                if (th.fmul[j] != null) {
                    r[e] *= th.fmul[j][t.evFlow[e]];
                }
            } else {
                int j = t.evMode[e];
                PetriMode md = t.modes.get(j);
                if (md.nph == 1) {
                    r[e] = t.rateBase[e] * th.theta[j] * th.dep[j];
                } else {
                    r[e] = t.rateBase[e] * x[md.zblk[t.evPhase[e]]];
                }
            }
        }
        return r;
    }

    /**
     * Drift Jacobian A = D * dR/dX.
     *
     * <p>This is what the Lyapunov equation of the linear noise approximation is
     * written about, so it has to be the derivative of the SAME rate vector
     * {@link #rates} returns: a covariance solved about an inconsistent Jacobian
     * is not the covariance of anything. THE VARIANCES ARE HELD.
     */
    public static Matrix jacobian(PetriTerms t, Theta th) {
        Matrix Jr = new Matrix(Math.max(t.nev, 1), t.nstate);
        Jr.fill(0.0);
        for (int e = 0; e < t.nev; e++) {
            int k = t.evKind[e];
            if (k == 3 || k == 4 || k == 5) {
                continue;
            }
            int j = t.evMode[e];
            PetriMode md = t.modes.get(j);
            double base = t.rateBase[e];
            if (k == 6) {
                double fm = 1.0;
                if (th.fmul[j] != null) {
                    int f = t.evFlow[e];
                    fm = th.fmul[j][f];
                    for (int q = 0; q < th.fmslot[j][f].length; q++) {
                        int s = th.fmslot[j][f][q];
                        Jr.set(e, s, Jr.get(e, s) + base * th.theta[j] * th.fmval[j][f][q]);
                    }
                }
                for (int q = 0; q < th.dslot[j].length; q++) {
                    int s = th.dslot[j][q];
                    Jr.set(e, s, Jr.get(e, s) + base * fm * th.dval[j][q]);
                }
                continue;
            }
            if (md.nph == 1) {
                for (int q = 0; q < th.dslot[j].length; q++) {
                    int s = th.dslot[j][q];
                    Jr.set(e, s, Jr.get(e, s) + base * th.dep[j] * th.dval[j][q]);
                }
                for (int q = 0; q < th.depslot[j].length; q++) {
                    int s = th.depslot[j][q];
                    Jr.set(e, s, Jr.get(e, s) + base * th.theta[j] * th.depval[j][q]);
                }
            } else {
                int zc = md.zblk[t.evPhase[e]];
                Jr.set(e, zc, Jr.get(e, zc) + base);
            }
        }
        return t.D.mult(Jr);
    }

    /** Whether a mode is timed, spelled once. */
    public static boolean isTimed(PetriMode md) {
        return md.timing == TimingStrategy.TIMED;
    }
}
