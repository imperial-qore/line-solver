/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.mc;

import jline.api.sim.SimDist;
import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineNumericalException;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.special.Gamma;

import java.util.ArrayList;
import java.util.List;
import java.util.function.Predicate;

/**
 * Distribution of the hitting time of a rarely visited set by regenerative
 * simulation of a continuous-time Markov chain, with the five estimators of
 * Glynn, Nakayama and Tuffin (WSC 2020): exponential, convolution, corrected
 * convolution, gamma and bootstrap.
 *
 * <p>The chain starts in the regeneration state x0, and a cycle ends at its
 * first return to x0. With T the hitting time of the target set A and tau the
 * cycle length, T = S + V, where S is the geometric sum of the M cycles
 * completed before the first one that reaches A and V is the time to reach A
 * inside that cycle. Every estimator needs p = P(T &lt; tau), which is small,
 * and some cycle statistics under the original law. They are obtained by
 * measure-specific importance sampling (Goyal et al. 1992): n*gamma cycles of
 * crude simulation (CS) estimate the cycle statistics, and the other
 * n*(1-gamma) cycles, run under the change of measure {@code options.istrans},
 * estimate p and the law H of V. The number of CS cycles is
 * floor(gamma*n + 0.5).
 * <ul>
 *   <li>{@code "exp"}: F(t) = 1 - exp(-t/mu), mu = E[T ^ tau]/p (eq. 6);</li>
 *   <li>{@code "conv"}: exponential law of S, mean eta, convolved with H (eq. 10);</li>
 *   <li>{@code "corr"}: Blanchet-Glynn corrected exponential law of S with H (Estimator 3);</li>
 *   <li>{@code "gamma"}: gamma law with the first two moments of T, E[T^2] from
 *       Proposition 1 (Estimator 4);</li>
 *   <li>{@code "boot"}: semi-parametric bootstrap of S + V (Estimator 5).</li>
 * </ul>
 * The convolutions are evaluated as E[I(V &lt;= t) G(t - V)]. The printed form of
 * Estimator 3 writes G((t - V)^+) without the indicator, which is the same thing
 * only for a law of S with no mass at 0; the corrected law has some. A field of
 * the result is NaN when its estimator is undefined on the sample: corr needs a
 * CS cycle that returned before reaching A, gamma a positive variance estimate.
 *
 * <p>The change of measure acts on the embedded jump chain only. Holding times
 * are drawn from the original total rate, so the likelihood ratio of a path is
 * the product of P(x,y)/P'(x,y) over its jumps.
 *
 * <p>CONVENTIONS. In generator mode a state is a 0-based row index of Q (MATLAB
 * uses 1-based row indices), the target is a set of 0-based indices or a
 * boolean mask, and the successors of a state are its positive off-diagonal
 * entries in ascending column order, as MATLAB's {@code find}. In function mode
 * a state is a double[]; successors equal to the state and zero rates are
 * dropped, keeping the order the transition function gave.
 *
 * <p>RANDOM NUMBERS. All draws come from one MRG32k3a stream in L'Ecuyer's
 * double-precision form, seeded from {@code options.seed} by the same affine map
 * as {@code sim_prio_tailquantile}, and consumed in a fixed order: CS cycles,
 * then IS cycles, then the bootstrap; in a cycle each jump takes the holding
 * time first and the successor second. MATLAB, Python and C++ consume the same
 * stream in the same order, so with the same inputs the four codebases draw the
 * same sample paths.
 *
 * <p>Twin of MATLAB {@code ctmc_hitting_dist} and of the Python
 * {@code api.mc.ctmc_hitting_dist}; the errors carry the same ids
 * ({@code LINE:input:Option}, {@code LINE:input:Argument},
 * {@code LINE:numerical:NoSample}, {@code LINE:numerical:Infeasible},
 * {@code LINE:numerical:MaxIter}).
 *
 * <p>Reference: P. W. Glynn, M. K. Nakayama, B. Tuffin, "Comparing
 * regenerative-simulation-based estimators of the distribution of the hitting
 * time to a rarely visited set", Proc. Winter Simulation Conference 2020,
 * 421-432.
 *
 * @since LINE 3.1.0
 */
public final class Ctmc_hitting_dist {

    private static final String CALLER = "ctmc_hitting_dist";

    private Ctmc_hitting_dist() {
    }

    /** Change of measure in function mode: the importance rates of the successors Y of x. */
    public interface ImportanceRates {
        double[] apply(double[] x, double[][] Y, double[] rates);
    }

    /** Options; every field has the MATLAB default. */
    public static final class Options {
        /** Estimate returned as F: "exp", "conv", "corr", "gamma" or "boot". */
        public String method = "conv";
        /** Total number of cycles n (integer &gt;= 4). */
        public int nsamples = 10000;
        /** Fraction of the n cycles run by crude simulation, in (0,1). */
        public double gamma = 0.5;
        /**
         * Change of measure in function mode (MATLAB options.istrans as a function
         * handle); null for no importance sampling.
         */
        public ImportanceRates istrans = null;
        /**
         * Change of measure in generator mode (MATLAB options.istrans as a matrix):
         * an importance generator of the size of Q, whose entry [x][y] is the
         * importance rate of the jump x to y; its diagonal is not read. Null for no
         * importance sampling.
         */
        public double[][] istransGenerator = null;
        /** Bootstrap replications n' (positive); -1, the default, means nsamples. */
        public int nboot = -1;
        /** Cap on the expected number of cycle draws of the bootstrap, n'(1-p)/p. */
        public double maxbootdraws = 1e8;
        /** Jumps allowed in one cycle. */
        public double maxsteps = 1e7;
        /** Quantile levels for the exponential quantile and conditional tail expectation, or null. */
        public double[] q = null;
        /** Level of the intervals. */
        public double conflevel = 0.95;
        /** Seed of the MRG32k3a stream, an integer in [0, 2^31). */
        public long seed = 23000;

        /** Sets the generator-mode change of measure from a Matrix. */
        public void setIstrans(Matrix Qis) {
            this.istransGenerator = Qis == null ? null : dense(Qis);
        }

        /** Sets the function-mode change of measure. */
        public void setIstrans(ImportanceRates f) {
            this.istrans = f;
        }
    }

    /** Estimates and diagnostics; arrays are indexed like t (and like q). */
    public static final class Result {
        /** Selected method. */
        public String method;
        /** Estimate of P(T &lt;= t) by the selected method. */
        public double[] F;
        /** mu = E[T ^ tau]/p, the mean of the exponential approximation. */
        public double mu;
        /** Delta-method interval for mu, [lower, upper]. */
        public double[] muci;
        /** Estimate of p = P(T &lt; tau). */
        public double p;
        /** E[T ^ tau]. */
        public double zeta;
        /** E[S]. */
        public double eta;
        /** Rate of the corrected law (NaN when undefined). */
        public double theta;
        /** Offset of the corrected law (NaN when undefined). */
        public double r;
        /** Gamma-law shape (NaN when undefined). */
        public double shape;
        /** Gamma-law rate (NaN when undefined). */
        public double rate;
        public int nCS;
        public int nIS;
        public int hitsCS;
        public int hitsIS;
        public double[] Fexp;
        public double[] Fconv;
        /** All NaN when the corrected estimator is undefined. */
        public double[] Fcorr;
        /** All NaN when the gamma estimator is undefined. */
        public double[] Fgamma;
        /** Bootstrap estimate; null unless the method is "boot". */
        public double[] Fboot;
        /** Quantile levels (null when options.q is not set). */
        public double[] q;
        /** Exponential quantiles -log(1-q)*mu. */
        public double[] quantile;
        /** nq-by-2 intervals of the quantiles. */
        public double[][] quantileci;
        /** Conditional tail expectations (1-log(1-q))*mu (eq. 7). */
        public double[] cte;
        /** nq-by-2 intervals of the conditional tail expectations. */
        public double[][] cteci;
    }

    // ---------------------------------------------------------------- public API

    /**
     * Function mode.
     *
     * @param trans   transition function returning the successors of a state and
     *                their rates (successors equal to x and zero rates are ignored)
     * @param x0      regeneration state, not in the target set
     * @param target  predicate true on the target set A
     * @param t       times at which the distribution is evaluated
     * @param options options (null for the defaults); options.istrans is the change of measure
     * @return estimates and diagnostics
     */
    public static Result ctmc_hitting_dist(final Cosimla.Transition trans, double[] x0,
                                           final Predicate<double[]> target, double[] t, Options options) {
        if (options == null) {
            options = new Options();
        }
        Config cfg = validate(options, t);
        if (trans == null) {
            throw arg("TRANS must be a function handle or a generator matrix.");
        }
        if (target == null) {
            throw arg("With a function TRANS, TARGET must be a function handle.");
        }
        if (x0 == null || x0.length == 0) {
            throw arg("X0 must be a 1-by-d state.");
        }
        if (options.istransGenerator != null) {
            throw new LineInputException(ErrorId.input("Option"),
                    CALLER + ": With a function TRANS, options.istrans must be a function handle.");
        }
        final double[] x0c = x0.clone();
        Stepper stepper = new Stepper() {
            @Override
            public Jump step(double[] x) {
                return functionStep(trans, x);
            }
        };
        TargetFn tf = new TargetFn() {
            @Override
            public boolean test(double[] x) {
                return target.test(x.clone());
            }
        };
        IsRates isr = null;
        if (options.istrans != null) {
            final ImportanceRates f = options.istrans;
            isr = new IsRates() {
                @Override
                public double[] rates(double[] x, Jump jp) {
                    double[][] Yc = new double[jp.Y.length][];
                    for (int j = 0; j < jp.Y.length; j++) {
                        Yc[j] = jp.Y[j].clone();
                    }
                    return f.apply(x.clone(), Yc, jp.rt.clone());
                }
            };
        }
        return run(cfg, stepper, tf, isr, x0c);
    }

    /** Function mode with the default options. */
    public static Result ctmc_hitting_dist(Cosimla.Transition trans, double[] x0,
                                           Predicate<double[]> target, double[] t) {
        return ctmc_hitting_dist(trans, x0, target, t, null);
    }

    /**
     * Generator mode with the target given as 0-based row indices.
     *
     * @param Q       generator; the successors of row x are its positive
     *                off-diagonal entries, in ascending column order
     * @param x0      0-based regeneration row, not in the target set
     * @param target  0-based row indices of the target set (non-empty)
     * @param t       times at which the distribution is evaluated
     * @param options options (null for the defaults); options.istransGenerator
     *                (or setIstrans(Matrix)) is the change of measure
     * @return estimates and diagnostics
     */
    public static Result ctmc_hitting_dist(double[][] Q, int x0, int[] target, double[] t, Options options) {
        if (options == null) {
            options = new Options();
        }
        Config cfg = validate(options, t);
        int n = checkGenerator(Q, x0);
        if (target == null || target.length == 0) {
            throw arg("TARGET must be a non-empty set of row indices of the generator.");
        }
        boolean[] isA = new boolean[n];
        for (int v : target) {
            if (v < 0 || v >= n) {
                throw arg("TARGET must be a non-empty set of row indices of the generator.");
            }
            isA[v] = true;
        }
        return runGenerator(cfg, options, Q, n, x0, isA);
    }

    /**
     * Generator mode with the target given as a boolean mask over the rows.
     *
     * @see #ctmc_hitting_dist(double[][], int, int[], double[], Options)
     */
    public static Result ctmc_hitting_dist(double[][] Q, int x0, boolean[] target, double[] t, Options options) {
        if (options == null) {
            options = new Options();
        }
        Config cfg = validate(options, t);
        int n = checkGenerator(Q, x0);
        if (target == null || target.length != n) {
            throw arg("A logical TARGET must have one entry per state.");
        }
        return runGenerator(cfg, options, Q, n, x0, target.clone());
    }

    /** Generator mode, Matrix generator, index target. */
    public static Result ctmc_hitting_dist(Matrix Q, int x0, int[] target, double[] t, Options options) {
        return ctmc_hitting_dist(Q == null ? null : dense(Q), x0, target, t, options);
    }

    /** Generator mode, Matrix generator, mask target. */
    public static Result ctmc_hitting_dist(Matrix Q, int x0, boolean[] target, double[] t, Options options) {
        return ctmc_hitting_dist(Q == null ? null : dense(Q), x0, target, t, options);
    }

    /** Generator mode with the default options. */
    public static Result ctmc_hitting_dist(double[][] Q, int x0, int[] target, double[] t) {
        return ctmc_hitting_dist(Q, x0, target, t, null);
    }

    /** Generator mode with the default options. */
    public static Result ctmc_hitting_dist(Matrix Q, int x0, int[] target, double[] t) {
        return ctmc_hitting_dist(Q, x0, target, t, null);
    }

    // ---------------------------------------------------------------- internals

    /** Successors with positive rate of one state. */
    private static final class Jump {
        final double[][] Y;
        final double[] rt;

        Jump(double[][] Y, double[] rt) {
            this.Y = Y;
            this.rt = rt;
        }
    }

    private interface Stepper {
        Jump step(double[] x);
    }

    private interface TargetFn {
        boolean test(double[] x);
    }

    private interface IsRates {
        double[] rates(double[] x, Jump jp);
    }

    /** Validated options. */
    private static final class Config {
        String method;
        int nCS;
        int nIS;
        int nboot;
        double maxbootdraws;
        double maxsteps;
        double[] q;
        double conflevel;
        long seed;
        double[] t;
    }

    private static LineInputException arg(String msg) {
        return new LineInputException(ErrorId.input("Argument"), CALLER + ": " + msg);
    }

    private static LineInputException opt(String msg) {
        return new LineInputException(ErrorId.input("Option"), CALLER + ": " + msg);
    }

    private static double[][] dense(Matrix M) {
        double[][] out = new double[M.getNumRows()][M.getNumCols()];
        for (int i = 0; i < out.length; i++) {
            for (int j = 0; j < out[i].length; j++) {
                out[i][j] = M.get(i, j);
            }
        }
        return out;
    }

    private static Config validate(Options o, double[] t) {
        String method = o.method == null ? "" : o.method.toLowerCase();
        if (!method.equals("exp") && !method.equals("conv") && !method.equals("corr")
                && !method.equals("gamma") && !method.equals("boot")) {
            throw opt("options.method must be one of exp, conv, corr, gamma, boot.");
        }
        if (o.nsamples < 4) {
            throw opt("options.nsamples must be an integer >= 4.");
        }
        if (!(o.gamma > 0 && o.gamma < 1)) {
            throw opt("options.gamma must lie in (0,1).");
        }
        int nCS = (int) Math.floor(o.gamma * o.nsamples + 0.5);
        int nIS = o.nsamples - nCS;
        if (nCS < 2 || nIS < 2) {
            throw opt("options.gamma leaves fewer than 2 cycles to crude or importance sampling.");
        }
        int nboot = o.nboot == -1 ? o.nsamples : o.nboot;
        if (nboot < 1) {
            throw opt("options.nboot must be a positive integer.");
        }
        if (!(o.maxsteps >= 1)) {
            throw opt("options.maxsteps must be a positive number.");
        }
        if (!(o.maxbootdraws >= 1)) {
            throw opt("options.maxbootdraws must be a positive number.");
        }
        if (!(o.conflevel > 0 && o.conflevel < 1)) {
            throw opt("options.conflevel must lie in (0,1).");
        }
        if (o.seed < 0 || o.seed >= 2147483648L) {
            throw opt("options.seed must be an integer in [0, 2^31).");
        }
        double[] q = o.q == null ? new double[0] : o.q.clone();
        for (double v : q) {
            if (!(v > 0 && v < 1)) {
                throw opt("options.q must lie in (0,1).");
            }
        }
        if (t == null || t.length == 0) {
            throw arg("T must be a non-empty vector of finite nonnegative times.");
        }
        for (double v : t) {
            if (!Double.isFinite(v) || v < 0) {
                throw arg("T must be a non-empty vector of finite nonnegative times.");
            }
        }
        Config c = new Config();
        c.method = method;
        c.nCS = nCS;
        c.nIS = nIS;
        c.nboot = nboot;
        c.maxbootdraws = o.maxbootdraws;
        c.maxsteps = o.maxsteps;
        c.q = q;
        c.conflevel = o.conflevel;
        c.seed = o.seed;
        c.t = t.clone();
        return c;
    }

    private static int checkGenerator(double[][] Q, int x0) {
        int n = Q == null ? 0 : Q.length;
        boolean square = n >= 2;
        for (int i = 0; square && i < n; i++) {
            if (Q[i] == null || Q[i].length != n) {
                square = false;
            }
        }
        if (!square) {
            throw arg("A generator TRANS must be a square matrix of order >= 2.");
        }
        if (x0 < 0 || x0 >= n) {
            throw arg("X0 must be a row index of the generator.");
        }
        return n;
    }

    private static Result runGenerator(Config cfg, Options options, double[][] Q, int n, int x0,
                                       final boolean[] isA) {
        final Jump[] jumps = new Jump[n];
        for (int i = 0; i < n; i++) {
            int m = 0;
            for (int j = 0; j < n; j++) {
                if (j == i) {
                    continue;
                }
                double v = Q[i][j];
                if (v < 0 || !Double.isFinite(v)) {
                    throw arg("The off-diagonal rates of the generator must be finite and nonnegative.");
                }
                if (v > 0) {
                    m++;
                }
            }
            double[][] Y = new double[m][];
            double[] rt = new double[m];
            int k = 0;
            for (int j = 0; j < n; j++) {
                if (j != i && Q[i][j] > 0) {
                    Y[k] = new double[]{j};
                    rt[k] = Q[i][j];
                    k++;
                }
            }
            jumps[i] = new Jump(Y, rt);
        }
        Stepper stepper = new Stepper() {
            @Override
            public Jump step(double[] x) {
                return jumps[(int) x[0]];
            }
        };
        TargetFn tf = new TargetFn() {
            @Override
            public boolean test(double[] x) {
                return isA[(int) x[0]];
            }
        };
        IsRates isr = null;
        if (options.istrans != null) {
            throw opt("With a generator TRANS, options.istrans must be a generator of the same size.");
        }
        if (options.istransGenerator != null) {
            final double[][] Qis = options.istransGenerator;
            boolean ok = Qis.length == n;
            for (int i = 0; ok && i < n; i++) {
                if (Qis[i] == null || Qis[i].length != n) {
                    ok = false;
                }
            }
            if (!ok) {
                throw opt("With a generator TRANS, options.istrans must be a generator of the same size.");
            }
            final double[][] ri = new double[n][];
            for (int i = 0; i < n; i++) {
                double[][] Y = jumps[i].Y;
                ri[i] = new double[Y.length];
                for (int j = 0; j < Y.length; j++) {
                    ri[i][j] = Qis[i][(int) Y[j][0]];
                }
            }
            isr = new IsRates() {
                @Override
                public double[] rates(double[] x, Jump jp) {
                    return ri[(int) x[0]];
                }
            };
        }
        return run(cfg, stepper, tf, isr, new double[]{x0});
    }

    /** Successors of x with positive rate, self-loops removed. */
    private static Jump functionStep(Cosimla.Transition trans, double[] x) {
        Cosimla.Successors s = trans.apply(x.clone());
        double[][] Y = s == null || s.states == null ? new double[0][] : s.states;
        double[] rt = s == null || s.weights == null ? new double[0] : s.weights;
        if (Y.length != rt.length) {
            throw arg("TRANS must return one rate per successor row.");
        }
        for (double v : rt) {
            if (!Double.isFinite(v) || v < 0) {
                throw arg("TRANS must return finite nonnegative rates.");
            }
        }
        List<double[]> keptY = new ArrayList<double[]>();
        List<Double> keptR = new ArrayList<Double>();
        for (int j = 0; j < rt.length; j++) {
            if (Y[j] == null || Y[j].length != x.length) {
                throw arg("TRANS must return successor rows of the width of the state.");
            }
            if (rt[j] > 0 && !sameState(Y[j], x)) {
                keptY.add(Y[j].clone());
                keptR.add(rt[j]);
            }
        }
        int m = keptR.size();
        double[] r = new double[m];
        for (int j = 0; j < m; j++) {
            r[j] = keptR.get(j);
        }
        return new Jump(keptY.toArray(new double[m][]), r);
    }

    /** MATLAB isequal on two states of the same width. */
    private static boolean sameState(double[] a, double[] b) {
        if (a.length != b.length) {
            return false;
        }
        for (int i = 0; i < a.length; i++) {
            if (!(a[i] == b[i])) {
                return false;
            }
        }
        return true;
    }

    /** Index drawn from the weights w by the uniform u, by a left-to-right scan (-1 if none is positive). */
    private static int pick(double[] w, double u) {
        double tot = 0.0;
        for (double v : w) {
            tot += v;
        }
        double target = u * tot;
        double acc = 0.0;
        int j = -1;
        for (int k = 0; k < w.length; k++) {
            if (w[k] > 0) {
                acc += w[k];
                j = k;
                if (target < acc) {
                    return j;
                }
            }
        }
        return j;
    }

    private static double sum(double[] x) {
        double acc = 0.0;
        for (double v : x) {
            acc += v;
        }
        return acc;
    }

    private static double var(double[] x) {
        int n = x.length;
        double m = sum(x) / n;
        double acc = 0.0;
        for (double v : x) {
            acc += (v - m) * (v - m);
        }
        return acc / (n - 1);
    }

    /** Outcome of one cycle. */
    private static final class CycleOut {
        double a;
        boolean hit;
        double L;
    }

    /**
     * One regenerative cycle from x0: T ^ tau, I(T &lt; tau) and the likelihood
     * ratio of the path (1 without a change of measure).
     */
    private static void cycle(Stepper stepper, TargetFn tf, IsRates isr, double[] x0, double maxsteps,
                              Mrg rng, CycleOut out) {
        double[] x = x0;
        double a = 0.0;
        double L = 1.0;
        double nsteps = 0;
        while (true) {
            Jump jp = stepper.step(x);
            double[] rt = jp.rt;
            double q = sum(rt);
            if (!(q > 0)) {
                throw arg("The chain reached an absorbing state outside the target set, so the cycle never ends.");
            }
            double u = rng.next();
            a = a - Math.log(u) / q;
            int j;
            if (isr == null) {
                u = rng.next();
                j = pick(rt, u);
            } else {
                double[] ri = isr.rates(x, jp);
                if (ri == null || ri.length != rt.length) {
                    throw opt("options.istrans must return one finite nonnegative rate per successor.");
                }
                for (double v : ri) {
                    if (!Double.isFinite(v) || v < 0) {
                        throw opt("options.istrans must return one finite nonnegative rate per successor.");
                    }
                }
                for (int k = 0; k < rt.length; k++) {
                    if (rt[k] > 0 && ri[k] <= 0) {
                        throw opt("The change of measure gives zero rate to a transition the chain can take.");
                    }
                }
                double qi = sum(ri);
                u = rng.next();
                j = pick(ri, u);
                L = L * (rt[j] / q) / (ri[j] / qi);
            }
            x = jp.Y[j];
            if (tf.test(x)) {
                out.a = a;
                out.hit = true;
                out.L = L;
                return;
            }
            if (sameState(x, x0)) {
                out.a = a;
                out.hit = false;
                out.L = L;
                return;
            }
            nsteps = nsteps + 1;
            if (nsteps >= maxsteps) {
                throw new LineNumericalException(ErrorId.numerical("MaxIter"),
                        CALLER + ": A cycle took more than options.maxsteps = " + maxsteps + " jumps.");
            }
        }
    }

    private static Result run(Config cfg, Stepper stepper, TargetFn tf, IsRates isr, double[] x0) {
        if (tf.test(x0)) {
            throw arg("The regeneration state X0 lies in the target set.");
        }
        final int nCS = cfg.nCS;
        final int nIS = cfg.nIS;
        final double[] t = cfg.t;

        // cycles
        Mrg rng = new Mrg(cfg.seed);
        CycleOut co = new CycleOut();
        double[] aCS = new double[nCS];
        boolean[] hitCS = new boolean[nCS];
        for (int i = 0; i < nCS; i++) {
            cycle(stepper, tf, null, x0, cfg.maxsteps, rng, co);
            aCS[i] = co.a;
            hitCS[i] = co.hit;
        }
        double[] aIS = new double[nIS];
        boolean[] hitIS = new boolean[nIS];
        double[] LIS = new double[nIS];
        for (int i = 0; i < nIS; i++) {
            cycle(stepper, tf, isr, x0, cfg.maxsteps, rng, co);
            aIS[i] = co.a;
            hitIS[i] = co.hit;
            LIS[i] = co.L;
        }

        // moment estimators
        double[] wIS = new double[nIS];                  // I(T' < tau') L'
        for (int i = 0; i < nIS; i++) {
            wIS[i] = LIS[i] * (hitIS[i] ? 1.0 : 0.0);
        }
        double p = sum(wIS) / nIS;
        if (!(p > 0)) {
            throw new LineNumericalException(ErrorId.numerical("NoSample"), CALLER
                    + ": No importance-sampled cycle reached the target set; increase options.nsamples or supply options.istrans.");
        }
        double zeta = sum(aCS) / nCS;
        double mu = zeta / p;
        double s1 = 0.0;                                 // E[tau I(tau < T)]
        double s2 = 0.0;
        double s3 = 0.0;
        double sq = 0.0;
        for (int i = 0; i < nCS; i++) {
            double ret = hitCS[i] ? 0.0 : 1.0;           // CS cycles with tau < T
            s1 += aCS[i] * ret;
            s2 += Math.pow(aCS[i], 2) * ret;
            s3 += Math.pow(aCS[i], 3) * ret;
            sq += Math.pow(aCS[i], 2);
        }
        s1 = s1 / nCS;
        s2 = s2 / nCS;
        s3 = s3 / nCS;
        double eta = s1 / p;

        // delta-method interval for mu (independent CS and IS samples)
        double z = SimDist.norminv(1 - (1 - cfg.conflevel) / 2);
        double varzeta = var(aCS) / nCS;
        double varp = var(wIS) / nIS;
        double semu = Math.sqrt(varzeta / Math.pow(p, 2) + Math.pow(zeta, 2) * varp / Math.pow(p, 4));
        double[] muci = new double[]{mu - z * semu, mu + z * semu};

        // law of V: atoms aIS(j) of weight wIS(j)/sum(wIS) over the hitting IS cycles
        int nv = 0;
        for (int i = 0; i < nIS; i++) {
            if (hitIS[i]) {
                nv++;
            }
        }
        double[] vval = new double[nv];
        double[] vw = new double[nv];
        int k0 = 0;
        for (int i = 0; i < nIS; i++) {
            if (hitIS[i]) {
                vval[k0] = aIS[i];
                vw[k0] = wIS[i];
                k0++;
            }
        }
        double vtot = sum(vw);
        for (int i = 0; i < nv; i++) {
            vw[i] = vw[i] / vtot;
        }

        int nt = t.length;
        double[] Fexp = new double[nt];
        for (int k = 0; k < nt; k++) {
            Fexp[k] = 1 - Math.exp(-t[k] / mu);
        }

        double[] Fconv = new double[nt];
        for (int k = 0; k < nt; k++) {
            double acc = 0.0;
            for (int i = 0; i < nv; i++) {
                double x = t[k] - vval[i];
                if (x >= 0) {
                    double g = eta > 0 ? 1 - Math.exp(-x / eta) : 1.0;   // eta = 0: S = 0 almost surely
                    acc += vw[i] * g;
                }
            }
            Fconv[k] = acc;
        }

        double theta = Double.NaN;
        double r = Double.NaN;
        double[] Fcorr = new double[nt];
        java.util.Arrays.fill(Fcorr, Double.NaN);
        if (p < 1 && s1 > 0) {
            double m1 = s1 / (1 - p);
            double m2 = s2 / (1 - p);
            double m3 = s3 / (1 - p);
            double chi1 = 1 / m1;
            double chi2 = (2 * Math.pow(m1, 2) - m2) / (2 * Math.pow(m1, 3));
            double chi3 = (3 * Math.pow(m2, 2) - 6 * m2 * Math.pow(m1, 2) + 6 * Math.pow(m1, 4) - m1 * m3)
                    / (6 * Math.pow(m1, 5));
            double del1 = (2 * Math.pow(m1, 2) - m2) / (2 * Math.pow(m1, 2));
            double del2 = (12 * Math.pow(m1, 4) - 12 * m2 * Math.pow(m1, 2) + 15 * Math.pow(m2, 2) - 8 * m3 * m1)
                    / (24 * Math.pow(m1, 4));
            theta = chi1 * p + chi2 * Math.pow(p, 2) + chi3 * Math.pow(p, 3);
            r = del1 * p + del2 * Math.pow(p, 2);
            for (int k = 0; k < nt; k++) {
                double acc = 0.0;
                for (int i = 0; i < nv; i++) {
                    double x = t[k] - vval[i];
                    if (x >= 0) {
                        double g = 1 - (1 - p) * Math.exp(-theta * x + r);
                        acc += vw[i] * g;
                    }
                }
                Fcorr[k] = acc;
            }
        }

        double ET2 = (sq / nCS + 2 * s1 * mu) / p;      // Proposition 1
        double sigma2 = ET2 - Math.pow(mu, 2);
        double shape;
        double rate;
        double[] Fgamma = new double[nt];
        if (sigma2 > 0) {
            shape = Math.pow(mu, 2) / sigma2;
            rate = mu / sigma2;
            for (int k = 0; k < nt; k++) {
                double xg = rate * t[k];
                Fgamma[k] = xg <= 0 ? 0.0 : Gamma.regularizedGammaP(shape, xg, 1e-15, Integer.MAX_VALUE);
            }
        } else {
            shape = Double.NaN;
            rate = Double.NaN;
            java.util.Arrays.fill(Fgamma, Double.NaN);
        }

        double[] Fboot = null;
        if (cfg.method.equals("boot")) {
            if (p >= 1) {
                throw new LineNumericalException(ErrorId.numerical("Infeasible"), CALLER + ": The estimate of p is "
                        + p + " >= 1, so the geometric number of cycles of the bootstrap is undefined.");
            }
            int nb = cfg.nboot;
            double draws = nb * (1 - p) / p;
            if (draws > cfg.maxbootdraws) {
                throw opt("The bootstrap would draw about " + draws + " cycles (p = " + p
                        + "); use another method or raise options.maxbootdraws.");
            }
            int nK = 0;
            for (int i = 0; i < nCS; i++) {
                if (!hitCS[i]) {
                    nK++;
                }
            }
            if (nK == 0) {
                throw new LineNumericalException(ErrorId.numerical("NoSample"), CALLER
                        + ": No crude cycle returned before reaching the target set, so the bootstrap has no cycle length to resample.");
            }
            double[] kval = new double[nK];
            int kk = 0;
            for (int i = 0; i < nCS; i++) {
                if (!hitCS[i]) {
                    kval[kk++] = aCS[i];
                }
            }
            double lq = Math.log(1 - p);
            double[] Tb = new double[nb];
            for (int l = 0; l < nb; l++) {
                double u = rng.next();
                double M = Math.floor(Math.log(u) / lq);
                double S = 0.0;
                for (double j = 1; j <= M; j++) {
                    u = rng.next();
                    S = S + kval[(int) Math.floor(u * nK)];
                }
                u = rng.next();
                Tb[l] = S + vval[pick(vw, u)];
            }
            Fboot = new double[nt];
            for (int k = 0; k < nt; k++) {
                int cnt = 0;
                for (int l = 0; l < nb; l++) {
                    if (Tb[l] <= t[k]) {
                        cnt++;
                    }
                }
                Fboot[k] = ((double) cnt) / nb;
            }
        }

        Result res = new Result();
        res.method = cfg.method;
        if (cfg.method.equals("exp")) {
            res.F = Fexp;
        } else if (cfg.method.equals("conv")) {
            res.F = Fconv;
        } else if (cfg.method.equals("corr")) {
            res.F = Fcorr;
        } else if (cfg.method.equals("gamma")) {
            res.F = Fgamma;
        } else {
            res.F = Fboot;
        }
        res.mu = mu;
        res.muci = muci;
        res.p = p;
        res.zeta = zeta;
        res.eta = eta;
        res.theta = theta;
        res.r = r;
        res.shape = shape;
        res.rate = rate;
        res.nCS = nCS;
        res.nIS = nIS;
        int hc = 0;
        for (boolean h : hitCS) {
            if (h) {
                hc++;
            }
        }
        res.hitsCS = hc;
        res.hitsIS = nv;
        res.Fexp = Fexp;
        res.Fconv = Fconv;
        res.Fcorr = Fcorr;
        res.Fgamma = Fgamma;
        res.Fboot = Fboot;
        if (cfg.q.length > 0) {
            int nq = cfg.q.length;
            res.q = cfg.q.clone();
            res.quantile = new double[nq];
            res.quantileci = new double[nq][2];
            res.cte = new double[nq];
            res.cteci = new double[nq][2];
            for (int i = 0; i < nq; i++) {
                double c = -Math.log(1 - cfg.q[i]);
                res.quantile[i] = c * mu;
                res.quantileci[i][0] = c * muci[0];
                res.quantileci[i][1] = c * muci[1];
                res.cte[i] = (1 + c) * mu;
                res.cteci[i][0] = (1 + c) * muci[0];
                res.cteci[i][1] = (1 + c) * muci[1];
            }
        }
        return res;
    }

    /**
     * L'Ecuyer's MRG32k3a in its double-precision form (SSJ's nextValue), seeded
     * from one integer by the affine map of sim_prio_tailquantile. A copy of
     * {@code Sim_prio_tailquantile.Mrg}: the arithmetic must not change, since
     * the stream is shared with the MATLAB, Python and C++ twins.
     */
    private static final class Mrg {
        private static final double M1 = 4294967087.0;
        private static final double M2 = 4294944443.0;
        private static final double NORM = 2.328306549295727688e-10;
        private final double[] s = new double[6];

        Mrg(long seed) {
            long[] a = {1, 65539, 69069, 1, 65539, 69069};
            long[] b = {12345, 54321, 98765, 13579, 24680, 11111};
            for (int i = 0; i < 6; i++) {
                long m = i < 3 ? 4294967087L : 4294944443L;
                s[i] = (double) (1 + (seed * a[i] + b[i]) % (m - 1));
            }
        }

        double next() {
            double p1 = 1403580.0 * s[1] - 810728.0 * s[0];
            p1 -= Math.floor(p1 / M1) * M1;
            if (p1 < 0.0) {
                p1 += M1;
            }
            s[0] = s[1];
            s[1] = s[2];
            s[2] = p1;
            double p2 = 527612.0 * s[5] - 1370589.0 * s[3];
            p2 -= Math.floor(p2 / M2) * M2;
            if (p2 < 0.0) {
                p2 += M2;
            }
            s[3] = s[4];
            s[4] = s[5];
            s[5] = p2;
            return p1 > p2 ? (p1 - p2) * NORM : (p1 - p2 + M1) * NORM;
        }
    }
}
