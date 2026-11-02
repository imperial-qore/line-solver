/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.infer;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.TreeSet;

import jline.api.mc.Smp_stage_cif;
import jline.api.mc.Smp_stage_quad;
import jline.lang.Environment;
import jline.lang.Model;
import jline.lang.processes.Distribution;

/**
 * Maximum-likelihood fit of a fully parametric semi-Markov multi-state model to right-censored sojourn data, under
 * either of the two parameterizations of Asanjarani, Liquet and Nazarathy.
 *
 * <p>DATA. One row per observed sojourn: the process entered state from[k], stayed dur[k] &gt; 0, and then moved to
 * state to[k], or was still in from[k] when observation stopped, coded to[k] = -1 (right censoring). States are
 * 0-based, 0..E-1, as the stages of an {@link Environment}. A history J0 -&gt; J1 -&gt; ... -&gt; JN with sojourns
 * tau_1..tau_N and censoring time U contributes the rows (J0,J1,tau_1), ..., (J_{N-1},J_N,tau_N) and, unless J_N is
 * absorbing, (J_N, -1, U).
 *
 * <p>APPROACHES. "intensity" (default) fits the transition intensity functions a~_ij(t) (Approach II): each
 * transition i-&gt;j is a latent clock with its own law and the likelihood splits into one two-state censored-data
 * likelihood per transition (Eqs. 30-31), every sojourn out of i that did not end in j counting as censored for
 * i-&gt;j. "sojourn" fits Approach I: the embedded chain p_ij and the law F_ij of a sojourn that ends in j, with
 * likelihood (27); a censored sojourn in i contributes S_i(U) = sum_j p_ij S_ij(U), which couples the parameters of a
 * state, so a state with censored rows is fitted jointly (p by a softmax) and one without in closed form for p.
 * Covariates enter as a proportional-hazards factor exp(beta_ij' z) on a~_ij (Eq. 33) or on the sojourn hazard
 * alpha_ij (Eq. 32), optionally masked per transition (the "+Select" models of Sec. 4).
 *
 * <p>The maximizer is a deterministic Nelder-Mead (the Lagarias et al. variant of fminsearch, restarted from its own
 * optimum until it stops improving), the same in all four codebases; an exponential transition without covariates
 * has its closed-form MLE. Standard errors are from the central-difference Hessian of the negative log-likelihood in
 * the theta coordinates, NaN when it is not positive definite.
 *
 * <p>Port of MATLAB infer_smp.m, infer_smp_env.m, infer_smp_hazard.m and infer_smp_nelson_aalen.m.
 *
 * <p>Reference: A. Asanjarani, B. Liquet, Y. Nazarathy, Estimation of semi-Markov multi-state models: a comparison
 * of the sojourn times and transition intensities approaches, arXiv:2005.14462 (2020).
 */
public final class InferSmp {

    private InferSmp() {
    }

    /** Options of {@link #infer_smp}. */
    public static class Options {
        /** "intensity" (Approach II, default) or "sojourn" (Approach I). */
        public String approach = "intensity";
        /** Family of every transition: "weibull" (default), "exp", "gamma" or "lognormal". */
        public String dist = "weibull";
        /** Per-transition families, E x E, overriding {@link #dist}; null entries take "weibull". */
        public String[][] distTable = null;
        /** n x p subject covariates, one row per sojourn, or null. */
        public double[][] covariates = null;
        /** E x E x p mask of the covariates entering each transition, or null for all. */
        public boolean[][][] covmask = null;
        /** Number of states E, or 0 for max(from, to) + 1. */
        public int nstates = 0;
        public double tolx = 1e-9;
        public double tolf = 1e-12;
        /** Nelder-Mead iterations per run, or 0 for 2000 per parameter. */
        public int maxiter = 0;
    }

    /** One fitted transition. */
    public static class Arc {
        public int from;
        public int to;
        public String family;
        /** Unconstrained parameters. */
        public double[] theta;
        /** Natural parameters: rate | shape, scale | mu, sigma. */
        public double[] params;
        /** Covariate effects (length p, zero where masked out). */
        public double[] beta;
        /** Standard errors of [theta; beta of the unmasked covariates]. */
        public double[] se;
        /** Approach I: p_ij; Approach II: the embedded probability at z = 0. */
        public double prob;
        public int nevents;
    }

    /** A fit. */
    public static class Fit {
        public String approach;
        public int nstates;
        public int ncov;
        public List<Arc> arcs = new ArrayList<Arc>();
        public double loglik;
        public int nparams;
        public double aic;
        /** E x E embedded jump chain at z = 0. */
        public double[][] P;
    }

    /** Both hazard functions of one transition, on the instants of {@link #infer_smp_hazard}. */
    public static class Hazard {
        public int from;
        public int to;
        /** a~_ij(t), the transition intensity. */
        public double[] intensity;
        /** alpha_ij(t) = f_ij(t) / S_ij(t), the hazard of the conditional sojourn law. */
        public double[] sojourn;
        /** A~_ij(t) = int_0^t a~_ij(s) ds. */
        public double[] cumulative;
        /** CIF_ij(t) = P(sojourn &lt;= t, next state j). */
        public double[] cif;
    }

    /** Nelson-Aalen estimate of one transition's cumulative intensity. */
    public static class NelsonAalen {
        public int from;
        public int to;
        /** Distinct event times, ascending. */
        public double[] time;
        /** The estimate at those times (a right-continuous step function). */
        public double[] A;
        /** Its variance sum d/Y^2. */
        public double[] var;
    }

    /** Fit with default options. */
    public static Fit infer_smp(int[] from, int[] to, double[] dur) {
        return infer_smp(from, to, dur, new Options());
    }

    public static Fit infer_smp(int[] from, int[] to, double[] dur, Options opt) {
        int n = from.length;
        if (to.length != n || dur.length != n || n == 0) {
            throw new IllegalArgumentException("FROM, TO and DUR must be nonempty and of equal length.");
        }
        int maxState = -1;
        for (int k = 0; k < n; k++) {
            if (from[k] < 0 || to[k] < -1) {
                throw new IllegalArgumentException(
                        "FROM must hold states 0..E-1 and TO states 0..E-1, or -1 for a censored sojourn.");
            }
            if (to[k] == from[k]) {
                throw new IllegalArgumentException("A sojourn cannot end in the state it started from.");
            }
            if (!(Double.isFinite(dur[k]) && dur[k] > 0)) {
                throw new IllegalArgumentException("Every sojourn duration must be finite and positive.");
            }
            maxState = Math.max(maxState, Math.max(from[k], to[k]));
        }
        int E = opt.nstates > 0 ? opt.nstates : maxState + 1;
        if (maxState >= E) {
            throw new IllegalArgumentException("A state exceeds 'nstates'.");
        }
        double[][] Z = opt.covariates;
        int p = 0;
        if (Z != null) {
            if (Z.length != n) {
                throw new IllegalArgumentException("The covariates must be a finite n x p matrix, one row per sojourn.");
            }
            p = n > 0 ? Z[0].length : 0;
            for (double[] row : Z) {
                if (row.length != p) {
                    throw new IllegalArgumentException("The covariates must be a finite n x p matrix, one row per sojourn.");
                }
                for (double v : row) {
                    if (!Double.isFinite(v)) {
                        throw new IllegalArgumentException(
                                "The covariates must be a finite n x p matrix, one row per sojourn.");
                    }
                }
            }
        } else {
            Z = new double[n][0];
        }
        boolean[][][] mask = opt.covmask;
        if (mask == null) {
            mask = new boolean[E][E][p];
            for (boolean[][] a : mask) {
                for (boolean[] b : a) {
                    Arrays.fill(b, true);
                }
            }
        } else if (p > 0 && (mask.length != E || mask[0].length != E || mask[0][0].length != p)) {
            throw new IllegalArgumentException("The covariate mask must be E x E x p.");
        }
        String[][] fam = familyTable(opt, E);
        String approach = opt.approach == null ? "intensity" : opt.approach.toLowerCase();
        if (!"intensity".equals(approach) && !"sojourn".equals(approach)) {
            throw new IllegalArgumentException("The approach must be 'intensity' or 'sojourn'.");
        }

        Fit fit = new Fit();
        fit.approach = approach;
        fit.nstates = E;
        fit.ncov = p;
        double loglik = 0;
        int nparams = 0;
        for (int i = 0; i < E; i++) {
            List<Integer> rowsL = new ArrayList<Integer>();
            TreeSet<Integer> destSet = new TreeSet<Integer>();
            for (int k = 0; k < n; k++) {
                if (from[k] == i) {
                    rowsL.add(k);
                    if (to[k] >= 0) {
                        destSet.add(to[k]);
                    }
                }
            }
            if (rowsL.isEmpty() || destSet.isEmpty()) {
                continue;
            }
            int nr = rowsL.size();
            double[] t = new double[nr];
            int[] tt = new int[nr];
            double[][] Zi = new double[nr][];
            for (int k = 0; k < nr; k++) {
                t[k] = dur[rowsL.get(k)];
                tt[k] = to[rowsL.get(k)];
                Zi[k] = Z[rowsL.get(k)];
            }
            int[] dests = new int[destSet.size()];
            int c = 0;
            for (int j : destSet) {
                dests[c++] = j;
            }
            if ("intensity".equals(approach)) {
                for (int j : dests) {
                    int[] cov = maskIndices(mask, i, j, p);
                    boolean[] ev = new boolean[nr];
                    for (int k = 0; k < nr; k++) {
                        ev[k] = tt[k] == j;
                    }
                    double[] llOut = new double[1];
                    Arc a = fitIntensityArc(fam[i][j], t, ev, subCols(Zi, cov), opt, llOut);
                    a.from = i;
                    a.to = j;
                    a.beta = expandBeta(a.beta, cov, p);
                    a.prob = Double.NaN;
                    fit.arcs.add(a);
                    loglik += llOut[0];
                    nparams += a.theta.length + cov.length;
                }
            } else {
                double[] llOut = new double[1];
                int[] npOut = new int[1];
                List<Arc> sarcs = fitSojournState(i, dests, fam, t, tt, Zi, mask, p, opt, llOut, npOut);
                fit.arcs.addAll(sarcs);
                loglik += llOut[0];
                nparams += npOut[0];
            }
        }
        fit.loglik = loglik;
        fit.nparams = nparams;
        fit.aic = 2 * nparams - 2 * loglik;
        fit.P = new double[E][E];
        if ("sojourn".equals(approach)) {
            for (Arc a : fit.arcs) {
                fit.P[a.from][a.to] = a.prob;
            }
        } else {
            for (int i = 0; i < E; i++) {
                Distribution[] stageArcs = new Distribution[E];
                boolean any = false;
                for (Arc a : fit.arcs) {
                    if (a.from == i) {
                        stageArcs[a.to] = InferSmpFamily.dist(a.family, a.theta, 0);
                        any = true;
                    }
                }
                if (any) {
                    fit.P[i] = Smp_stage_quad.smp_stage_quad(stageArcs, null).P;
                }
            }
            for (Arc a : fit.arcs) {
                a.prob = fit.P[a.from][a.to];
            }
        }
        return fit;
    }

    private static String[][] familyTable(Options opt, int E) {
        String[][] fam = new String[E][E];
        if (opt.distTable != null) {
            if (opt.distTable.length != E || opt.distTable[0].length != E) {
                throw new IllegalArgumentException(
                        "The 'dist' option must be a family name or an E x E table of names.");
            }
            for (int i = 0; i < E; i++) {
                for (int j = 0; j < E; j++) {
                    String f = opt.distTable[i][j];
                    fam[i][j] = (f == null || f.isEmpty()) ? "weibull" : f.toLowerCase();
                }
            }
        } else {
            String f = opt.dist == null ? "weibull" : opt.dist.toLowerCase();
            for (String[] row : fam) {
                Arrays.fill(row, f);
            }
        }
        for (String[] row : fam) {
            for (String f : row) {
                InferSmpFamily.npar(f); // validates the name
            }
        }
        return fam;
    }

    private static int[] maskIndices(boolean[][][] mask, int i, int j, int p) {
        int c = 0;
        for (int q = 0; q < p; q++) {
            if (mask[i][j][q]) {
                c++;
            }
        }
        int[] idx = new int[c];
        c = 0;
        for (int q = 0; q < p; q++) {
            if (mask[i][j][q]) {
                idx[c++] = q;
            }
        }
        return idx;
    }

    private static double[][] subCols(double[][] Z, int[] cols) {
        double[][] out = new double[Z.length][cols.length];
        for (int k = 0; k < Z.length; k++) {
            for (int q = 0; q < cols.length; q++) {
                out[k][q] = Z[k][cols[q]];
            }
        }
        return out;
    }

    private static double[] expandBeta(double[] be, int[] cov, int p) {
        double[] b = new double[p];
        for (int q = 0; q < cov.length; q++) {
            b[cov[q]] = be[q];
        }
        return b;
    }

    private static double[] linearPredictor(double[][] Z, double[] be, int off) {
        double[] eta = new double[Z.length];
        for (int k = 0; k < Z.length; k++) {
            double v = 0;
            for (int q = 0; q < Z[k].length; q++) {
                v += Z[k][q] * be[off + q];
            }
            eta[k] = v;
        }
        return eta;
    }

    /** A negative log-likelihood. */
    private interface Objective {
        double value(double[] x);
    }

    // Approach II, one transition: events are the sojourns that ended in j, every other sojourn out of i is censored
    // at its duration (Eq. 31).
    private static Arc fitIntensityArc(final String family, final double[] t, final boolean[] ev, final double[][] Z,
                                       Options opt, double[] llOut) {
        final int q = Z.length > 0 ? Z[0].length : 0;
        final int npar = InferSmpFamily.npar(family);
        int d = 0;
        double texp = 0;
        for (int k = 0; k < t.length; k++) {
            if (ev[k]) {
                d++;
            }
            texp += t[k];
        }
        Objective nll = new Objective() {
            @Override
            public double value(double[] x) {
                double[] eta = q > 0 ? linearPredictor(Z, x, npar) : null;
                double[][] ls = InferSmpFamily.logfs(family, Arrays.copyOf(x, npar), t, eta);
                double v = 0;
                for (int k = 0; k < t.length; k++) {
                    v -= ev[k] ? ls[0][k] : ls[1][k];
                }
                return Double.isFinite(v) ? v : Double.POSITIVE_INFINITY;
            }
        };
        double[] x;
        if ("exp".equals(family) && q == 0) {
            x = new double[]{Math.log(d / texp)};
        } else {
            double[] tev = new double[d];
            int c = 0;
            for (int k = 0; k < t.length; k++) {
                if (ev[k]) {
                    tev[c++] = t[k];
                }
            }
            double[] th0 = InferSmpFamily.theta0(family, tev, texp);
            double[] x0 = Arrays.copyOf(th0, npar + q);
            x = nelderMead(nll, x0, opt);
        }
        Arc a = new Arc();
        a.family = family;
        a.theta = Arrays.copyOf(x, npar);
        a.params = InferSmpFamily.natural(family, a.theta);
        a.beta = Arrays.copyOfRange(x, npar, x.length);
        a.se = hessianSE(nll, x);
        a.nevents = d;
        llOut[0] = -nll.value(x);
        return a;
    }

    // Approach I, one state: the embedded probabilities of its destinations and the conditional sojourn law of each,
    // jointly when some sojourn is censored.
    private static List<Arc> fitSojournState(final int i, final int[] dests, final String[][] fam, final double[] t,
                                             final int[] to, final double[][] Z, boolean[][][] mask, int p,
                                             Options opt, double[] llOut, int[] npOut) {
        final int m = dests.length;
        final int nr = t.length;
        final int[][] cov = new int[m][];
        final int[] npar = new int[m];
        for (int k = 0; k < m; k++) {
            cov[k] = maskIndices(mask, i, dests[k], p);
            npar[k] = InferSmpFamily.npar(fam[i][dests[k]]);
        }
        final boolean[] cens = new boolean[nr];
        boolean anyCens = false;
        for (int r = 0; r < nr; r++) {
            cens[r] = to[r] < 0;
            anyCens = anyCens || cens[r];
        }
        // parameter layout: [logits of dests 2..m; theta_1; beta_1; theta_2; beta_2; ...]
        final int[] off = new int[m];
        int pos = m - 1;
        for (int k = 0; k < m; k++) {
            off[k] = pos;
            pos += npar[k] + cov[k].length;
        }
        double[] x = new double[pos];
        int[] cnt = new int[m];
        Objective[] nllDest = new Objective[m];
        for (int k = 0; k < m; k++) {
            final int kk = k;
            int d = 0;
            for (int r = 0; r < nr; r++) {
                if (to[r] == dests[k]) {
                    d++;
                }
            }
            cnt[k] = d;
            final double[] tev = new double[d];
            final double[][] Zev = new double[d][];
            double sev = 0;
            int c = 0;
            for (int r = 0; r < nr; r++) {
                if (to[r] == dests[k]) {
                    tev[c] = t[r];
                    Zev[c] = Z[r];
                    sev += t[r];
                    c++;
                }
            }
            final double[][] Zc = subCols(Zev, cov[k]);
            final String f = fam[i][dests[k]];
            nllDest[k] = new Objective() {
                @Override
                public double value(double[] y) {
                    double[] eta = cov[kk].length > 0 ? linearPredictor(Zc, y, npar[kk]) : null;
                    double[] lf = InferSmpFamily.logfs(f, Arrays.copyOf(y, npar[kk]), tev, eta)[0];
                    double v = 0;
                    for (double l : lf) {
                        v -= l;
                    }
                    return Double.isFinite(v) ? v : Double.POSITIVE_INFINITY;
                }
            };
            double[] x0k = Arrays.copyOf(InferSmpFamily.theta0(f, tev, sev), npar[k] + cov[k].length);
            double[] xk = ("exp".equals(f) && cov[k].length == 0) ? x0k : nelderMead(nllDest[k], x0k, opt);
            System.arraycopy(xk, 0, x, off[k], xk.length);
        }
        for (int k = 1; k < m; k++) {
            x[k - 1] = Math.log((double) cnt[k] / cnt[0]);
        }
        final double[][][] Zcov = new double[m][][];
        for (int k = 0; k < m; k++) {
            Zcov[k] = subCols(Z, cov[k]);
        }
        Objective nllState = new Objective() {
            @Override
            public double value(double[] y) {
                double[] pk = softmax(y, m);
                double v = 0;
                double[] Sc = new double[nr];
                for (int kk = 0; kk < m; kk++) {
                    double[] th = Arrays.copyOfRange(y, off[kk], off[kk] + npar[kk]);
                    double[] eta = new double[nr];
                    if (cov[kk].length > 0) {
                        eta = linearPredictor(Zcov[kk], y, off[kk] + npar[kk]);
                    }
                    double[][] ls = InferSmpFamily.logfs(fam[i][dests[kk]], th, t, eta);
                    double lp = Math.log(pk[kk]);
                    for (int r = 0; r < nr; r++) {
                        if (to[r] == dests[kk]) {
                            v -= lp + ls[0][r];
                        }
                        if (cens[r]) {
                            Sc[r] += pk[kk] * Math.exp(ls[1][r]);
                        }
                    }
                }
                for (int r = 0; r < nr; r++) {
                    if (cens[r]) {
                        v -= Math.log(Math.max(Sc[r], 1e-300));
                    }
                }
                return Double.isFinite(v) ? v : Double.POSITIVE_INFINITY;
            }
        };
        if (anyCens) {
            x = nelderMead(nllState, x, opt);
        }
        llOut[0] = -nllState.value(x);
        npOut[0] = pos;
        double[] Sfull = anyCens ? hessianSE(nllState, x) : null;
        double[] pr = softmax(x, m);
        List<Arc> arcs = new ArrayList<Arc>();
        for (int k = 0; k < m; k++) {
            int len = npar[k] + cov[k].length;
            Arc a = new Arc();
            a.from = i;
            a.to = dests[k];
            a.family = fam[i][dests[k]];
            a.theta = Arrays.copyOfRange(x, off[k], off[k] + npar[k]);
            a.params = InferSmpFamily.natural(a.family, a.theta);
            a.beta = expandBeta(Arrays.copyOfRange(x, off[k] + npar[k], off[k] + len), cov[k], p);
            if (anyCens) {
                a.se = Arrays.copyOfRange(Sfull, off[k], off[k] + len);
            } else {
                a.se = hessianSE(nllDest[k], Arrays.copyOfRange(x, off[k], off[k] + len));
            }
            a.prob = pr[k];
            a.nevents = cnt[k];
            arcs.add(a);
        }
        return arcs;
    }

    private static double[] softmax(double[] x, int m) {
        double[] l = new double[m];
        double mx = 0;
        for (int k = 1; k < m; k++) {
            l[k] = x[k - 1];
        }
        mx = l[0];
        for (int k = 1; k < m; k++) {
            mx = Math.max(mx, l[k]);
        }
        double s = 0;
        for (int k = 0; k < m; k++) {
            l[k] = Math.exp(l[k] - mx);
            s += l[k];
        }
        for (int k = 0; k < m; k++) {
            l[k] /= s;
        }
        return l;
    }

    // Deterministic Nelder-Mead (Lagarias et al. 1998, the fminsearch variant), restarted from its own optimum while a
    // restart improves by more than tolf.
    private static double[] nelderMead(Objective f, double[] x0, Options opt) {
        int n = x0.length;
        int maxit = opt.maxiter > 0 ? opt.maxiter : 2000 * n;
        double[] x = x0.clone();
        double fx = f.value(x);
        for (int restart = 1; restart <= 4; restart++) {
            double[] fn = new double[1];
            double[] xn = nmRun(f, x, opt.tolx, opt.tolf, maxit, fn);
            boolean improved = fx - fn[0] > opt.tolf;
            if (fn[0] <= fx) {
                x = xn;
                fx = fn[0];
            }
            if (!improved) {
                break;
            }
        }
        return x;
    }

    private static double[] nmRun(Objective f, double[] x0, double tolx, double tolf, int maxit, double[] fbOut) {
        int n = x0.length;
        double[][] v = new double[n + 1][];
        double[] fv = new double[n + 1];
        v[0] = x0.clone();
        fv[0] = f.value(v[0]);
        for (int j = 0; j < n; j++) {
            double[] y = x0.clone();
            if (y[j] != 0) {
                y[j] = 1.05 * y[j];
            } else {
                y[j] = 0.00025;
            }
            v[j + 1] = y;
            fv[j + 1] = f.value(y);
        }
        sortSimplex(v, fv);
        int it = 0;
        while (it < maxit) {
            double df = 0;
            double dx = 0;
            for (int j = 1; j <= n; j++) {
                df = Math.max(df, Math.abs(fv[0] - fv[j]));
                for (int c = 0; c < n; c++) {
                    dx = Math.max(dx, Math.abs(v[j][c] - v[0][c]));
                }
            }
            if (df <= tolf && dx <= tolx) {
                break;
            }
            double[] xbar = new double[n];
            for (int j = 0; j < n; j++) {
                for (int c = 0; c < n; c++) {
                    xbar[c] += v[j][c];
                }
            }
            for (int c = 0; c < n; c++) {
                xbar[c] /= n;
            }
            double[] xr = comb(2, xbar, -1, v[n]);
            double fr = f.value(xr);
            if (fr < fv[0]) {
                double[] xe = comb(3, xbar, -2, v[n]);
                double fe = f.value(xe);
                if (fe < fr) {
                    v[n] = xe;
                    fv[n] = fe;
                } else {
                    v[n] = xr;
                    fv[n] = fr;
                }
            } else if (fr < fv[n - 1]) {
                v[n] = xr;
                fv[n] = fr;
            } else {
                boolean shrink = false;
                if (fr < fv[n]) {
                    double[] xc = comb(1.5, xbar, -0.5, v[n]);
                    double fc = f.value(xc);
                    if (fc <= fr) {
                        v[n] = xc;
                        fv[n] = fc;
                    } else {
                        shrink = true;
                    }
                } else {
                    double[] xcc = comb(0.5, xbar, 0.5, v[n]);
                    double fcc = f.value(xcc);
                    if (fcc < fv[n]) {
                        v[n] = xcc;
                        fv[n] = fcc;
                    } else {
                        shrink = true;
                    }
                }
                if (shrink) {
                    for (int j = 1; j <= n; j++) {
                        double[] y = new double[n];
                        for (int c = 0; c < n; c++) {
                            y[c] = v[0][c] + 0.5 * (v[j][c] - v[0][c]);
                        }
                        v[j] = y;
                        fv[j] = f.value(y);
                    }
                }
            }
            sortSimplex(v, fv);
            it++;
        }
        fbOut[0] = fv[0];
        return v[0];
    }

    private static double[] comb(double a, double[] x, double b, double[] y) {
        double[] z = new double[x.length];
        for (int c = 0; c < x.length; c++) {
            z[c] = a * x[c] + b * y[c];
        }
        return z;
    }

    // stable ascending sort of the simplex by objective value, as MATLAB sort
    private static void sortSimplex(double[][] v, double[] fv) {
        Integer[] ix = new Integer[fv.length];
        for (int k = 0; k < ix.length; k++) {
            ix[k] = k;
        }
        final double[] key = fv.clone();
        Arrays.sort(ix, new Comparator<Integer>() {
            @Override
            public int compare(Integer a, Integer b) {
                return Double.compare(key[a], key[b]);
            }
        });
        double[][] v2 = new double[v.length][];
        for (int k = 0; k < ix.length; k++) {
            v2[k] = v[ix[k]];
            fv[k] = key[ix[k]];
        }
        System.arraycopy(v2, 0, v, 0, v.length);
    }

    // Standard errors from the central-difference Hessian of the negative log-likelihood f at x, NaN when the Hessian
    // is not positive definite.
    private static double[] hessianSE(Objective f, double[] x) {
        int n = x.length;
        double[] h = new double[n];
        for (int a = 0; a < n; a++) {
            h[a] = 1e-4 * Math.max(1, Math.abs(x[a]));
        }
        double[][] H = new double[n][n];
        double f0 = f.value(x);
        boolean finite = true;
        for (int a = 0; a < n; a++) {
            double[] xp = x.clone();
            double[] xm = x.clone();
            xp[a] += h[a];
            xm[a] -= h[a];
            H[a][a] = (f.value(xp) - 2 * f0 + f.value(xm)) / (h[a] * h[a]);
            for (int b = a + 1; b < n; b++) {
                double[] pp = x.clone();
                double[] pm = x.clone();
                double[] mp = x.clone();
                double[] mm = x.clone();
                pp[a] += h[a];
                pp[b] += h[b];
                pm[a] += h[a];
                pm[b] -= h[b];
                mp[a] -= h[a];
                mp[b] += h[b];
                mm[a] -= h[a];
                mm[b] -= h[b];
                H[a][b] = (f.value(pp) - f.value(pm) - f.value(mp) + f.value(mm)) / (4 * h[a] * h[b]);
                H[b][a] = H[a][b];
            }
        }
        for (double[] row : H) {
            for (double v : row) {
                finite = finite && Double.isFinite(v);
            }
        }
        double[] se = new double[n];
        // Cholesky H = R'R (R upper), then se_a = norm of row a of inv(R)
        double[][] R = new double[n][n];
        boolean ok = finite;
        for (int j = 0; j < n && ok; j++) {
            double s = H[j][j];
            for (int k = 0; k < j; k++) {
                s -= R[k][j] * R[k][j];
            }
            if (!(s > 0)) {
                ok = false;
                break;
            }
            R[j][j] = Math.sqrt(s);
            for (int c = j + 1; c < n; c++) {
                double t = H[j][c];
                for (int k = 0; k < j; k++) {
                    t -= R[k][j] * R[k][c];
                }
                R[j][c] = t / R[j][j];
            }
        }
        if (!ok) {
            Arrays.fill(se, Double.NaN);
            return se;
        }
        // Ri = inv(R), upper triangular, by back substitution
        double[][] Ri = new double[n][n];
        for (int c = 0; c < n; c++) {
            for (int r = c; r >= 0; r--) {
                double s = (r == c) ? 1 : 0;
                for (int k = r + 1; k <= c; k++) {
                    s -= R[r][k] * Ri[k][c];
                }
                Ri[r][c] = s / R[r][r];
            }
        }
        for (int a = 0; a < n; a++) {
            double s = 0;
            for (int c = 0; c < n; c++) {
                s += Ri[a][c] * Ri[a][c];
            }
            se[a] = Math.sqrt(s);
        }
        return se;
    }

    /**
     * The Environment of a fit, with models[e] the stage model of state e. An "intensity" fit becomes competing arcs
     * (addTransition), each the fitted latent clock of its transition; a "sojourn" fit becomes kernel arcs
     * (addKernelTransition) with the fitted embedded probability and conditional sojourn law. Either is solved by
     * SolverENV method 'smp'.
     *
     * @param fit    the fit
     * @param models one stage model per state
     * @param names  stage names, or null for S1..SE
     * @param types  stage types, or null for "stage"
     * @param z      covariate vector at which to evaluate the proportional-hazards factors, or null for the baseline
     * @return the environment
     */
    public static Environment infer_smp_env(Fit fit, Model[] models, String[] names, String[] types, double[] z) {
        return infer_smp_env(fit, models, names, types, z, "SMPFit");
    }

    public static Environment infer_smp_env(Fit fit, Model[] models, String[] names, String[] types, double[] z,
                                            String name) {
        int E = fit.nstates;
        if (models == null || models.length != E) {
            throw new IllegalArgumentException(String.format("MODELS must hold %d models, one per state.", E));
        }
        if (names == null) {
            names = new String[E];
            for (int e = 0; e < E; e++) {
                names[e] = "S" + (e + 1);
            }
        }
        if (types == null) {
            types = new String[E];
            Arrays.fill(types, "stage");
        }
        if (names.length != E || types.length != E) {
            throw new IllegalArgumentException(String.format("'names' and 'types' must have %d entries.", E));
        }
        double[] zz = checkZ(fit, z);
        Environment env = new Environment(name, E);
        for (int e = 0; e < E; e++) {
            env.addStage(e, names[e], types[e], models[e]);
        }
        for (Arc a : fit.arcs) {
            Distribution d = InferSmpFamily.dist(a.family, a.theta, dot(a.beta, zz));
            if ("sojourn".equals(fit.approach)) {
                env.addKernelTransition(a.from, a.to, a.prob, d);
            } else {
                env.addTransition(a.from, a.to, d);
            }
        }
        return env;
    }

    private static double[] checkZ(Fit fit, double[] z) {
        if (z == null) {
            return new double[fit.ncov];
        }
        if (z.length != fit.ncov) {
            throw new IllegalArgumentException(String.format("'z' must have %d entries, one per covariate.", fit.ncov));
        }
        return z;
    }

    private static double dot(double[] a, double[] b) {
        double s = 0;
        for (int k = 0; k < a.length; k++) {
            s += a[k] * b[k];
        }
        return s;
    }

    /**
     * Both hazard functions of every transition of a fit, on the ascending instants t &gt; 0, whichever approach
     * produced it (Asanjarani et al., Eqs. 11-15). They are related by a~_ij(t) = p_ij f_ij(t) / S_i(t), S_i the
     * holding-time survival of state i. An "intensity" fit carries a~ (the hazard of the fitted clock) and A~ in
     * closed form and obtains the CIF by the quadrature of Smp_stage_cif; alpha_ij then follows as
     * a~_ij S_i / (p_ij - CIF_ij). A "sojourn" fit carries alpha (the hazard of the fitted F_ij) and the CIF in closed
     * form; a~ follows from the relation above, and A~ is a midpoint sum on the grid
     * [0, logspace(log10(T_max)-8, log10(T_max), 2001)] joined with linspace(0, T_max, 20001) and t, which resolves an
     * integrable singularity at 0.
     *
     * @param fit the fit
     * @param t   ascending, finite, positive instants
     * @param z   covariate vector, or null for the baseline
     * @return one entry per arc of the fit, in the same order
     */
    public static List<Hazard> infer_smp_hazard(Fit fit, double[] t, double[] z) {
        double[] zz = checkZ(fit, z);
        int nt = t.length;
        if (nt == 0) {
            throw new IllegalArgumentException("T must be ascending, finite and positive.");
        }
        for (int k = 0; k < nt; k++) {
            if (!(Double.isFinite(t[k]) && t[k] > 0) || (k > 0 && !(t[k] > t[k - 1]))) {
                throw new IllegalArgumentException("T must be ascending, finite and positive.");
            }
        }
        int E = fit.nstates;
        Hazard[] out = new Hazard[fit.arcs.size()];
        TreeSet<Integer> froms = new TreeSet<Integer>();
        for (Arc a : fit.arcs) {
            froms.add(a.from);
        }
        for (int i : froms) {
            List<Integer> idx = new ArrayList<Integer>();
            for (int a = 0; a < fit.arcs.size(); a++) {
                if (fit.arcs.get(a).from == i) {
                    idx.add(a);
                }
            }
            int m = idx.size();
            double[][] lf = new double[m][];
            double[][] lS = new double[m][];
            double[][] h = new double[m][nt];
            for (int k = 0; k < m; k++) {
                Arc a = fit.arcs.get(idx.get(k));
                double[] eta = new double[nt];
                Arrays.fill(eta, dot(a.beta, zz));
                double[][] ls = InferSmpFamily.logfs(a.family, a.theta, t, eta);
                lf[k] = ls[0];
                lS[k] = ls[1];
                for (int r = 0; r < nt; r++) {
                    h[k][r] = Math.exp(lf[k][r] - lS[k][r]);
                }
            }
            if ("intensity".equals(fit.approach)) {
                Distribution[] stageArcs = new Distribution[E];
                for (int k = 0; k < m; k++) {
                    Arc a = fit.arcs.get(idx.get(k));
                    stageArcs[a.to] = InferSmpFamily.dist(a.family, a.theta, dot(a.beta, zz));
                }
                double[] P = Smp_stage_quad.smp_stage_quad(stageArcs, null).P;
                double[][] C = Smp_stage_cif.smp_stage_cif(stageArcs, null, t).C;
                double[] Si = new double[nt];
                for (int r = 0; r < nt; r++) {
                    double s = 0;
                    for (int k = 0; k < m; k++) {
                        s += lS[k][r];
                    }
                    Si[r] = Math.exp(s);
                }
                for (int k = 0; k < m; k++) {
                    Arc a = fit.arcs.get(idx.get(k));
                    Hazard hz = new Hazard();
                    hz.from = i;
                    hz.to = a.to;
                    hz.intensity = h[k];
                    hz.sojourn = new double[nt];
                    hz.cumulative = new double[nt];
                    hz.cif = new double[nt];
                    for (int r = 0; r < nt; r++) {
                        double cif = C[a.to][r];
                        hz.sojourn[r] = h[k][r] * Si[r] / Math.max(P[a.to] - cif, 0);
                        hz.cumulative[r] = -lS[k][r];
                        hz.cif[r] = cif;
                    }
                    out[idx.get(k)] = hz;
                }
            } else {
                double[] p = new double[m];
                for (int k = 0; k < m; k++) {
                    p[k] = fit.arcs.get(idx.get(k)).prob;
                }
                double[] Si = new double[nt];
                for (int r = 0; r < nt; r++) {
                    for (int k = 0; k < m; k++) {
                        Si[r] += Math.exp(lS[k][r]) * p[k];
                    }
                }
                double tmax = t[nt - 1];
                double[] lg = Smp_stage_cif.linspace(Math.log10(tmax) - 8, Math.log10(tmax), 2001);
                double[] lin = Smp_stage_cif.linspace(0, tmax, 20001);
                double[] all = new double[1 + lg.length + lin.length + nt];
                int c = 0;
                all[c++] = 0;
                for (double v : lg) {
                    all[c++] = Math.pow(10, v);
                }
                for (double v : lin) {
                    all[c++] = v;
                }
                for (double v : t) {
                    all[c++] = v;
                }
                double[] g = Smp_stage_quad.unique(all);
                int ng = g.length;
                double[] gm = new double[ng - 1];
                for (int r = 0; r < ng - 1; r++) {
                    gm[r] = (g[r] + g[r + 1]) / 2;
                }
                double[][] lfm = new double[m][];
                double[][] lSm = new double[m][];
                for (int k = 0; k < m; k++) {
                    Arc a = fit.arcs.get(idx.get(k));
                    double[] eta = new double[gm.length];
                    Arrays.fill(eta, dot(a.beta, zz));
                    double[][] ls = InferSmpFamily.logfs(a.family, a.theta, gm, eta);
                    lfm[k] = ls[0];
                    lSm[k] = ls[1];
                }
                double[] Sim = new double[gm.length];
                for (int r = 0; r < gm.length; r++) {
                    for (int k = 0; k < m; k++) {
                        Sim[r] += Math.exp(lSm[k][r]) * p[k];
                    }
                }
                int[] at = new int[nt];
                for (int r = 0; r < nt; r++) {
                    at[r] = Arrays.binarySearch(g, t[r]);
                }
                for (int k = 0; k < m; k++) {
                    Arc a = fit.arcs.get(idx.get(k));
                    double[] cum = new double[ng];
                    for (int r = 0; r < ng - 1; r++) {
                        cum[r + 1] = cum[r] + p[k] * Math.exp(lfm[k][r]) / Sim[r] * (g[r + 1] - g[r]);
                    }
                    Hazard hz = new Hazard();
                    hz.from = i;
                    hz.to = a.to;
                    hz.intensity = new double[nt];
                    hz.sojourn = h[k];
                    hz.cumulative = new double[nt];
                    hz.cif = new double[nt];
                    for (int r = 0; r < nt; r++) {
                        hz.intensity[r] = p[k] * Math.exp(lf[k][r]) / Si[r];
                        hz.cumulative[r] = cum[at[r]];
                        hz.cif[r] = p[k] * (1 - Math.exp(lS[k][r]));
                    }
                    out[idx.get(k)] = hz;
                }
            }
        }
        return new ArrayList<Hazard>(Arrays.asList(out));
    }

    /**
     * Nelson-Aalen estimate of the cumulative transition intensity A~_ij(t) of every observed transition, on the clock
     * reset at each jump, from the sojourn data of {@link #infer_smp} (to = -1 for a censored sojourn). The risk set
     * at t of transition i-&gt;j is the number of sojourns in i of duration at least t, so this is the nonparametric
     * benchmark of the "intensity" approach (Asanjarani et al., Sec. 4).
     *
     * @param nstates E, or 0 for max(from, to) + 1
     */
    public static List<NelsonAalen> infer_smp_nelson_aalen(int[] from, int[] to, double[] dur, int nstates) {
        int n = from.length;
        if (to.length != n || dur.length != n || n == 0) {
            throw new IllegalArgumentException("FROM, TO and DUR must be nonempty and of equal length.");
        }
        int maxState = -1;
        for (int k = 0; k < n; k++) {
            if (!(Double.isFinite(dur[k]) && dur[k] > 0) || from[k] < 0 || to[k] < -1 || to[k] == from[k]) {
                throw new IllegalArgumentException("Invalid sojourn data: see infer_smp for the coding.");
            }
            maxState = Math.max(maxState, Math.max(from[k], to[k]));
        }
        int E = nstates > 0 ? nstates : maxState + 1;
        List<NelsonAalen> na = new ArrayList<NelsonAalen>();
        for (int i = 0; i < E; i++) {
            List<Integer> rows = new ArrayList<Integer>();
            TreeSet<Integer> dests = new TreeSet<Integer>();
            for (int k = 0; k < n; k++) {
                if (from[k] == i) {
                    rows.add(k);
                    if (to[k] >= 0) {
                        dests.add(to[k]);
                    }
                }
            }
            for (int j : dests) {
                TreeSet<Double> tevSet = new TreeSet<Double>();
                for (int k : rows) {
                    if (to[k] == j) {
                        tevSet.add(dur[k]);
                    }
                }
                NelsonAalen e = new NelsonAalen();
                e.from = i;
                e.to = j;
                e.time = new double[tevSet.size()];
                e.A = new double[tevSet.size()];
                e.var = new double[tevSet.size()];
                double a = 0;
                double v = 0;
                int c = 0;
                for (double tk : tevSet) {
                    int d = 0;
                    int Y = 0;
                    for (int k : rows) {
                        if (dur[k] == tk && to[k] == j) {
                            d++;
                        }
                        if (dur[k] >= tk) {
                            Y++;
                        }
                    }
                    a += (double) d / Y;
                    v += (double) d / ((double) Y * Y);
                    e.time[c] = tk;
                    e.A[c] = a;
                    e.var[c] = v;
                    c++;
                }
                na.add(e);
            }
        }
        return na;
    }
}
