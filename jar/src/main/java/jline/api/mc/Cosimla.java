/**
 * @file COSIMLA engine shared by Ctmc_cosimla and Dtmc_cosimla
 *
 * COSIMLA (COmbined SIMulation and Linear Algebra) with a general finite
 * regeneration set, Glynn and Zheng (WSC 2023), extending Zheng, Infanger and
 * Glynn (WSC 2022). Port of matlab/src/api/mc/private/cosimla_core.m.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import jline.api.sim.SimDist;
import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineNumericalException;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.random.MersenneTwister;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Types and engine of {@link Ctmc_cosimla} and {@link Dtmc_cosimla}.
 *
 * <p>A DTMC is analysed directly. A CTMC is analysed through its embedded jump
 * chain: with q(x) the total outgoing rate, the stationary expectation is
 * E[sum r(X_j)/q(X_j)] / E[sum 1/q(X_j)] over one regenerative cycle, so the
 * paper's estimator (1) applies with the reward r/q and the holding weight 1/q
 * in place of the constant e.
 *
 * <p>The simulation draws from MT19937 seeded with {@code options.seed} through
 * genrand_res53, the stream of MATLAB's RandStream('mt19937ar'), so with the
 * same transition function the sample paths are the MATLAB ones draw for draw.
 */
public final class Cosimla {
    private Cosimla() {}

    /** Successor states and their weights (probabilities for a DTMC, rates for a CTMC). */
    public static final class Successors {
        public final double[][] states;
        public final double[] weights;

        public Successors(double[][] states, double[] weights) {
            this.states = states;
            this.weights = weights;
        }
    }

    /** One-step transition function; it must accept any state the chain can reach. */
    public interface Transition {
        Successors apply(double[] x);
    }

    /** Reward function returning one or more rewards per state. */
    public interface Reward {
        double[] apply(double[] x);
    }

    /** Options; every field has the MATLAB default. */
    public static final class Options {
        /** Paths simulated from each boundary state (at least 2). */
        public int nsamples = 1000;
        /** Seed of the MT19937 stream. */
        public int seed = 23000;
        /** Cap on the length of one excursion; reaching it is an error. */
        public double maxsteps = 1e7;
        /** Confidence level of the interval. */
        public double conflevel = 0.95;
    }

    /** Estimate, confidence interval and diagnostics. */
    public static final class Result {
        /** Estimate of pi*r, one entry per reward. */
        public double[] alpha;
        /** R-by-2 [lower, upper] delta-method confidence interval. */
        public double[][] ci;
        public double[] halfwidth;
        public double[] stderr;
        public double conflevel;
        /** Stationary law of the chain watched on K. */
        public double[] piK;
        /** Estimated transition matrix of the chain watched on K. */
        public double[][] PK;
        /** Boundary states D, in discovery order. */
        public double[][] D;
        public int nA;
        public int nK;
        public int nD;
        public int nsamples;
        /** Simulated transitions in total. */
        public long steps;
        /** Plain truncation estimate on the same center (arcs leaving A dropped). */
        public double[] alphaTrunc;
        public double latime;
        public double simtime;
    }

    private static final class Key {
        private final double[] v;
        private final int hash;

        Key(double[] x) {
            v = new double[x.length];
            for (int i = 0; i < x.length; i++) {
                v[i] = x[i] + 0.0; // folds -0 onto 0
            }
            hash = Arrays.hashCode(v);
        }

        @Override
        public boolean equals(Object o) {
            return o instanceof Key && Arrays.equals(v, ((Key) o).v);
        }

        @Override
        public int hashCode() {
            return hash;
        }
    }

    private static final class Step {
        double[][] Y;
        double[] p;
        double[] w;
        double h;
        double[] cum;
        double[] r;
    }

    private static String str(double[] x) {
        return Arrays.toString(x);
    }

    private static double[] reward(Reward reward, double[] x, String caller) {
        double[] rx = reward.apply(x.clone());
        if (rx == null || rx.length == 0) {
            throw new LineInputException(ErrorId.input("Argument"),
                    caller + ": the reward function returned an empty value at state " + str(x) + ".");
        }
        for (double v : rx) {
            if (!Double.isFinite(v)) {
                throw new LineInputException(ErrorId.input("Argument"),
                        caller + ": the reward function returned a non-finite value at state " + str(x) + ".");
            }
        }
        return rx.clone();
    }

    private static Step step(Transition trans, double[] x, boolean isctmc, String caller) {
        Successors s = trans.apply(x.clone());
        double[][] Y = s.states == null ? new double[0][] : s.states;
        double[] w = s.weights == null ? new double[0] : s.weights;
        if (Y.length != w.length) {
            throw new LineInputException(ErrorId.input("Argument"),
                    caller + ": the transition function must return one successor row of width " + x.length + " per weight.");
        }
        List<double[]> keptY = new ArrayList<double[]>();
        List<Double> keptW = new ArrayList<Double>();
        for (int j = 0; j < w.length; j++) {
            if (Y[j].length != x.length) {
                throw new LineInputException(ErrorId.input("Argument"),
                        caller + ": the transition function must return one successor row of width " + x.length + " per weight.");
            }
            if (w[j] < 0 || !Double.isFinite(w[j])) {
                throw new LineInputException(ErrorId.input("Argument"),
                        caller + ": the transition function returned a negative or non-finite weight at state " + str(x) + ".");
            }
            if (w[j] > 0 && !(isctmc && Arrays.equals(new Key(Y[j]).v, new Key(x).v))) {
                keptY.add(Y[j].clone());
                keptW.add(w[j]);
            }
        }
        Step st = new Step();
        int m = keptW.size();
        st.Y = keptY.toArray(new double[m][]);
        st.w = new double[m];
        double q = 0;
        for (int j = 0; j < m; j++) {
            st.w[j] = keptW.get(j);
            q += st.w[j];
        }
        st.p = new double[m];
        if (isctmc) {
            if (q <= 0) {
                throw new LineInputException(ErrorId.input("Argument"),
                        caller + ": state " + str(x) + " is absorbing (zero total outgoing rate): the chain is not irreducible.");
            }
            for (int j = 0; j < m; j++) {
                st.p[j] = st.w[j] / q;
            }
            st.h = 1.0 / q;
        } else {
            if (Math.abs(q - 1.0) > 1e-8) {
                throw new LineInputException(ErrorId.input("Argument"),
                        caller + ": the transition probabilities out of state " + str(x) + " sum to " + q + ", not 1.");
            }
            System.arraycopy(st.w, 0, st.p, 0, m);
            st.h = 1.0;
        }
        st.cum = new double[m];
        double acc = 0;
        for (int j = 0; j < m; j++) {
            acc += st.p[j];
            st.cum[j] = acc;
        }
        return st;
    }

    /** MATLAB's rand on an mt19937ar stream: genrand_res53. */
    private static double res53(MersenneTwister mt) {
        long a = mt.nextInt() >>> 5, b = mt.nextInt() >>> 6;
        return (a * 67108864.0 + b) / 9007199254740992.0;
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

    private static Matrix toMatrix(double[][] a, int rows, int cols) {
        Matrix M = new Matrix(rows, cols);
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                if (a[i][j] != 0.0) {
                    M.set(i, j, a[i][j]);
                }
            }
        }
        return M;
    }

    static Result run(double[][] A, int[] K, Transition trans, Reward reward, Options options,
                      boolean isctmc, String caller) {
        if (options == null) {
            options = new Options();
        }
        final int n = options.nsamples;
        if (n < 2) {
            throw new LineInputException(ErrorId.input("Option"),
                    caller + ": options.nsamples must be an integer >= 2 (it sets the variance estimate of every boundary state).");
        }
        if (!(options.conflevel > 0 && options.conflevel < 1)) {
            throw new LineInputException(ErrorId.input("Option"), caller + ": options.conflevel must lie in (0,1).");
        }
        if (!(options.maxsteps >= 1)) {
            throw new LineInputException(ErrorId.input("Option"), caller + ": options.maxsteps must be a positive number.");
        }
        if (A == null || A.length == 0) {
            throw new LineInputException(ErrorId.input("Argument"),
                    caller + ": the center set A must be a non-empty matrix with one state per row.");
        }
        final int nA = A.length;
        final int dim = A[0].length;
        boolean[] isK = new boolean[nA];
        if (K == null || K.length == 0) {
            throw new LineInputException(ErrorId.input("Argument"),
                    caller + ": the regeneration set K must be a non-empty set of row indices of A.");
        }
        for (int k : K) {
            if (k < 0 || k >= nA) {
                throw new LineInputException(ErrorId.input("Argument"),
                        caller + ": the regeneration set K must be a non-empty set of row indices of A.");
            }
            isK[k] = true;
        }
        int nK = 0;
        int[] posK = new int[nA];
        Arrays.fill(posK, -1);
        List<Integer> kList = new ArrayList<Integer>();
        List<Integer> apList = new ArrayList<Integer>();
        for (int i = 0; i < nA; i++) {
            if (isK[i]) {
                posK[i] = nK++;
                kList.add(i);
            } else {
                apList.add(i);
            }
        }
        final int nAp = apList.size();
        int[] posAp = new int[nA];
        Arrays.fill(posAp, -1);
        for (int i = 0; i < nAp; i++) {
            posAp[apList.get(i)] = i;
        }

        Map<Key, Integer> Amap = new HashMap<Key, Integer>();
        for (int i = 0; i < nA; i++) {
            if (A[i].length != dim) {
                throw new LineInputException(ErrorId.input("Argument"),
                        caller + ": every state of the center set A must have the same width.");
            }
            if (Amap.put(new Key(A[i]), i) != null) {
                throw new LineInputException(ErrorId.input("Argument"),
                        caller + ": the center set A contains the state " + str(A[i]) + " twice.");
            }
        }

        // one-step transitions out of every state of A, boundary set D
        long tla = System.nanoTime();
        Map<Key, Integer> Dmap = new HashMap<Key, Integer>();
        List<double[]> Dlist = new ArrayList<double[]>();
        int R = -1;
        double[][] rA = null, rrA = null;
        double[] hA = new double[nA];
        List<int[]> aaIdx = new ArrayList<int[]>();
        List<double[]> aaVal = new ArrayList<double[]>();  // {probability, raw weight}
        List<int[]> adIdx = new ArrayList<int[]>();
        List<Double> adVal = new ArrayList<Double>();
        for (int i = 0; i < nA; i++) {
            double[] x = A[i];
            Step st = step(trans, x, isctmc, caller);
            double[] rx = reward(reward, x, caller);
            if (R < 0) {
                R = rx.length;
                rA = new double[nA][R];
                rrA = new double[nA][R];
            } else if (rx.length != R) {
                throw new LineInputException(ErrorId.input("Argument"),
                        caller + ": the reward function must return the same number of rewards in every state.");
            }
            for (int k = 0; k < R; k++) {
                rA[i][k] = rx[k];
                rrA[i][k] = rx[k] * st.h;
            }
            hA[i] = st.h;
            for (int j = 0; j < st.Y.length; j++) {
                Key key = new Key(st.Y[j]);
                Integer ia = Amap.get(key);
                if (ia != null) {
                    aaIdx.add(new int[]{i, ia});
                    aaVal.add(new double[]{st.p[j], st.w[j]});
                } else {
                    Integer d = Dmap.get(key);
                    if (d == null) {
                        d = Dlist.size();
                        Dmap.put(key, d);
                        Dlist.add(st.Y[j].clone());
                    }
                    adIdx.add(new int[]{i, d});
                    adVal.add(st.p[j]);
                }
            }
        }
        final int nD = Dlist.size();
        double[][] PAA = new double[nA][nA];
        double[][] PAD = new double[nA][nD];
        double[][] WAA = new double[nA][nA];
        for (int t = 0; t < aaIdx.size(); t++) {
            int[] ij = aaIdx.get(t);
            PAA[ij[0]][ij[1]] += aaVal.get(t)[0];
            WAA[ij[0]][ij[1]] += aaVal.get(t)[1];
        }
        for (int t = 0; t < adIdx.size(); t++) {
            int[] ij = adIdx.get(t);
            PAD[ij[0]][ij[1]] += adVal.get(t);
        }

        // linear algebra on the center (Section 3 of the paper)
        double[][] ar = new double[nK][R];
        double[] ae = new double[nK];
        double[][] Atil = new double[nK][nK];
        double[][] F = new double[nK][nD];
        for (int a = 0; a < nK; a++) {
            int i = kList.get(a);
            for (int k = 0; k < R; k++) ar[a][k] = rrA[i][k];
            ae[a] = hA[i];
            for (int b = 0; b < nK; b++) Atil[a][b] = PAA[i][kList.get(b)];
            for (int d = 0; d < nD; d++) F[a][d] = PAD[i][d];
        }
        if (nAp > 0) {
            int ncol = R + 1 + nK + nD;
            Matrix M = new Matrix(nAp, nAp);
            Matrix B = new Matrix(nAp, ncol);
            for (int a = 0; a < nAp; a++) {
                int i = apList.get(a);
                M.set(a, a, 1.0);
                for (int b = 0; b < nAp; b++) {
                    double v = PAA[i][apList.get(b)];
                    if (v != 0.0) M.set(a, b, M.get(a, b) - v);
                }
                for (int k = 0; k < R; k++) if (rrA[i][k] != 0.0) B.set(a, k, rrA[i][k]);
                B.set(a, R, hA[i]);
                for (int b = 0; b < nK; b++) {
                    double v = PAA[i][kList.get(b)];
                    if (v != 0.0) B.set(a, R + 1 + b, v);
                }
                for (int d = 0; d < nD; d++) if (PAD[i][d] != 0.0) B.set(a, R + 1 + nK + d, PAD[i][d]);
            }
            Matrix Xm = new Matrix(nAp, ncol);
            Matrix.solve(M, B, Xm);
            double[][] X = dense(Xm);
            for (int a = 0; a < nK; a++) {
                int i = kList.get(a);
                for (int c = 0; c < nAp; c++) {
                    double p12 = PAA[i][apList.get(c)];
                    if (p12 == 0.0) continue;
                    double[] xr = X[c];
                    for (int k = 0; k < R; k++) ar[a][k] += p12 * xr[k];
                    ae[a] += p12 * xr[R];
                    for (int b = 0; b < nK; b++) Atil[a][b] += p12 * xr[R + 1 + b];
                    for (int d = 0; d < nD; d++) F[a][d] += p12 * xr[R + 1 + nK + d];
                }
            }
        }
        double latime = (System.nanoTime() - tla) / 1e9;

        // simulation of the excursions from D back to K
        long tsim = System.nanoTime();
        MersenneTwister mt = new MersenneTwister(options.seed);
        double[][] wr = new double[nD][R];
        double[] we = new double[nD];
        double[][] Hn = new double[nD][nK];
        double[][][] pathR = new double[nD][n][R];
        double[][] pathE = new double[nD][n];
        int[][] pathHit = new int[nD][n];
        Map<Key, Step> cache = new HashMap<Key, Step>();
        long totsteps = 0;
        for (int d = 0; d < nD; d++) {
            for (int s = 0; s < n; s++) {
                double[] x = Dlist.get(d);
                Key key = new Key(x);
                double[] Rsum = new double[R];
                double Esum = 0;
                long steps = 0;
                int ia;
                while (true) {
                    Step c = cache.get(key);
                    if (c == null) {
                        c = step(trans, x, isctmc, caller);
                        double[] rc = reward(reward, x, caller);
                        if (rc.length != R) {
                            throw new LineInputException(ErrorId.input("Argument"),
                                    caller + ": the reward function must return the same number of rewards in every state.");
                        }
                        c.r = new double[R];
                        for (int k = 0; k < R; k++) c.r[k] = rc[k] * c.h;
                        cache.put(key, c);
                    }
                    for (int k = 0; k < R; k++) Rsum[k] += c.r[k];
                    Esum += c.h;
                    double u = res53(mt);
                    double target = u * c.cum[c.cum.length - 1];
                    int j = c.cum.length - 1;
                    for (int t = 0; t < c.cum.length; t++) {
                        if (c.cum[t] > target) {
                            j = t;
                            break;
                        }
                    }
                    x = c.Y[j];
                    key = new Key(x);
                    steps++;
                    Integer hit = Amap.get(key);
                    if (hit != null && isK[hit]) {
                        ia = hit;
                        break;
                    }
                    if (steps >= options.maxsteps) {
                        throw new LineNumericalException(ErrorId.numerical("NonConvergence"),
                                caller + ": an excursion from boundary state " + str(Dlist.get(d))
                                        + " did not return to the regeneration set within options.maxsteps = "
                                        + options.maxsteps + " steps; the chain may not be positive recurrent, or K should be enlarged.");
                    }
                }
                totsteps += steps;
                pathR[d][s] = Rsum;
                pathE[d][s] = Esum;
                pathHit[d][s] = posK[ia];
            }
            for (int s = 0; s < n; s++) {
                for (int k = 0; k < R; k++) wr[d][k] += pathR[d][s][k];
                we[d] += pathE[d][s];
                Hn[d][pathHit[d][s]] += 1.0;
            }
            for (int k = 0; k < R; k++) wr[d][k] /= n;
            we[d] /= n;
            for (int b = 0; b < nK; b++) Hn[d][b] /= n;
        }
        double simtime = (System.nanoTime() - tsim) / 1e9;

        // estimator (1)
        double[][] PK = new double[nK][nK];
        for (int a = 0; a < nK; a++) {
            for (int b = 0; b < nK; b++) {
                double v = Atil[a][b];
                for (int d = 0; d < nD; d++) v += F[a][d] * Hn[d][b];
                PK[a][b] = v;
            }
        }
        Matrix piM = Dtmc_solve.dtmc_solve(toMatrix(PK, nK, nK));
        double[] piK = new double[nK];
        double tot = 0;
        for (int a = 0; a < nK; a++) {
            piK[a] = piM.get(a);
            tot += piK[a];
        }
        for (int a = 0; a < nK; a++) piK[a] /= tot;
        double[] num = new double[R];
        double den = 0;
        for (int a = 0; a < nK; a++) {
            double e = ae[a];
            for (int d = 0; d < nD; d++) e += F[a][d] * we[d];
            den += piK[a] * e;
            for (int k = 0; k < R; k++) {
                double v = ar[a][k];
                for (int d = 0; d < nD; d++) v += F[a][d] * wr[d][k];
                num[k] += piK[a] * v;
            }
        }
        double[] alpha = new double[R];
        for (int k = 0; k < R; k++) alpha[k] = num[k] / den;

        // delta-method confidence interval (linearization after (1))
        double z = SimDist.norminv((1.0 + options.conflevel) / 2.0);
        double[] stderr = new double[R];
        if (nD > 0) {
            double[][] Gin = new double[nK][nK];
            for (int a = 0; a < nK; a++) {
                for (int b = 0; b < nK; b++) {
                    Gin[a][b] = (a == b ? 1.0 : 0.0) - PK[a][b] + piK[b];
                }
            }
            double[][] G = dense(toMatrix(Gin, nK, nK).inv());
            double[] f = new double[nD];
            for (int d = 0; d < nD; d++) {
                for (int a = 0; a < nK; a++) f[d] += piK[a] * F[a][d];
            }
            for (int k = 0; k < R; k++) {
                double[] g = new double[nK];
                for (int a = 0; a < nK; a++) {
                    double v = ar[a][k] - alpha[k] * ae[a];
                    for (int d = 0; d < nD; d++) v += F[a][d] * (wr[d][k] - alpha[k] * we[d]);
                    g[a] = v;
                }
                double[] cv = new double[nK];
                for (int a = 0; a < nK; a++) {
                    for (int b = 0; b < nK; b++) cv[a] += G[a][b] * g[b];
                }
                double var = 0;
                for (int d = 0; d < nD; d++) {
                    double mean = 0;
                    double[] Z = new double[n];
                    for (int s = 0; s < n; s++) {
                        Z[s] = pathR[d][s][k] - alpha[k] * pathE[d][s] + cv[pathHit[d][s]];
                        mean += Z[s];
                    }
                    mean /= n;
                    double ss = 0;
                    for (int s = 0; s < n; s++) ss += (Z[s] - mean) * (Z[s] - mean);
                    var += f[d] * f[d] * (ss / (n - 1)) / n;
                }
                stderr[k] = Math.sqrt(var) / den;
            }
        }
        double[] halfwidth = new double[R];
        double[][] ci = new double[R][2];
        for (int k = 0; k < R; k++) {
            halfwidth[k] = z * stderr[k];
            ci[k][0] = alpha[k] - halfwidth[k];
            ci[k][1] = alpha[k] + halfwidth[k];
        }

        // plain truncation at the same center, for comparison
        Matrix piT;
        if (isctmc) {
            double[][] QA = new double[nA][nA];
            for (int i = 0; i < nA; i++) {
                double out = 0;
                for (int j = 0; j < nA; j++) {
                    QA[i][j] = WAA[i][j];
                    out += WAA[i][j];
                }
                QA[i][i] -= out;
            }
            piT = Ctmc_solve.ctmc_solve(toMatrix(QA, nA, nA));
        } else {
            double[][] PT = new double[nA][nA];
            for (int i = 0; i < nA; i++) {
                double lost = 0;
                for (int d = 0; d < nD; d++) lost += PAD[i][d];
                for (int j = 0; j < nA; j++) PT[i][j] = PAA[i][j];
                PT[i][i] += lost;
            }
            piT = Dtmc_solve.dtmc_solve(toMatrix(PT, nA, nA));
        }
        double[] alphaTrunc = new double[R];
        for (int i = 0; i < nA; i++) {
            for (int k = 0; k < R; k++) alphaTrunc[k] += piT.get(i) * rA[i][k];
        }

        Result res = new Result();
        res.alpha = alpha;
        res.ci = ci;
        res.halfwidth = halfwidth;
        res.stderr = stderr;
        res.conflevel = options.conflevel;
        res.piK = piK;
        res.PK = PK;
        res.D = Dlist.toArray(new double[nD][]);
        res.nA = nA;
        res.nK = nK;
        res.nD = nD;
        res.nsamples = n;
        res.steps = totsteps;
        res.alphaTrunc = alphaTrunc;
        res.latime = latime;
        res.simtime = simtime;
        return res;
    }
}
