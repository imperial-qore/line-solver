/**
 * @file Transient queue-length distribution of the M/M/1 queue
 *
 * Closed-form uniformization (Rubino 2020, eqs. (4.1)-(4.6)) and the classical
 * modified-Bessel form (Rubino 2020, eq. (3.3), exponent of I_{j+1} corrected
 * to (j-1)/2), both with rigorous error bounds. Ported at parity from MATLAB
 * api/qsys/qsys_mm1_transient.m (python twin
 * line_solver.api.qsys.qsys_mm1_transient).
 *
 * @since LINE 3.0
 */
package jline.api.qsys;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.util.FastMath;

public final class Qsys_mm1_transient {
    private Qsys_mm1_transient() {}

    /** Outputs of {@link #qsys_mm1_transient}. */
    public static final class Result {
        /** P(r, j) = P(N(t_r) = j | N(0) = n0), j = 0..nmax (nt x (nmax+1)). */
        public Matrix P;
        /** E[N(t_r)] over all states (nt x 1). */
        public Matrix EN;
        /** P(N(t_r) = 0) (nt x 1). */
        public Matrix P0;
        /** Load lambda/mu. */
        public double rho;
        /** State truncation used for P. */
        public int nmax;
        /** Requested tolerance. */
        public double tol;
        /** Method used at each time ("exact", "uniformization" or "bessel"). */
        public String[] method;
        /** Absolute error bound on every probability, per time. */
        public double[] errBound;
        /** Absolute error bound on the mean, per time. */
        public double[] errBoundMean;
        /** Computed mass beyond nmax, per time. */
        public double[] tailMass;
        /** Poisson window [nL nR] per time (NaN for 'bessel'), nt x 2. */
        public Matrix window;
    }

    private static final String FN = "qsys_mm1_transient";

    private static LineInputException argError(String msg) {
        return new LineInputException(ErrorId.input("Argument"), FN + ": " + msg);
    }

    /**
     * Transient distribution of the M/M/1 queue started with n0 jobs.
     *
     * @param lambda arrival rate (&gt; 0)
     * @param mu     service rate (&gt; 0)
     * @param n0     initial number of jobs (integer &gt;= 0)
     * @param t      nonempty vector of finite times &gt;= 0
     * @param nmax   state truncation for P, or null for the smallest index
     *               beyond which the mass is &lt;= tol at every requested time
     * @param tol    tolerance in (0, 1) (MATLAB default 1e-14)
     * @param method "auto", "uniformization" or "bessel"
     * @return distribution, mean, empty probability and error accounting
     */
    public static Result qsys_mm1_transient(double lambda, double mu, double n0, double[] t,
                                            Integer nmax, double tol, String method) {
        if (Double.isNaN(lambda) || Double.isInfinite(lambda) || lambda <= 0) {
            throw argError("lambda must be finite and positive");
        }
        if (Double.isNaN(mu) || Double.isInfinite(mu) || mu <= 0) {
            throw argError("mu must be finite and positive");
        }
        checkInt(n0, "n0", 0);
        int i = (int) n0;
        if (t == null || t.length == 0) {
            throw argError("t must be a nonempty vector of finite nonnegative times");
        }
        for (double tv : t) {
            if (Double.isNaN(tv) || Double.isInfinite(tv) || tv < 0) {
                throw argError("t must be a nonempty vector of finite nonnegative times");
            }
        }
        if (Double.isNaN(tol) || Double.isInfinite(tol) || tol <= 0 || tol >= 1) {
            throw argError("tol must lie in (0, 1)");
        }
        String meth = (method == null) ? "auto" : method.toLowerCase();
        if (!"auto".equals(meth) && !"uniformization".equals(meth) && !"bessel".equals(meth)) {
            throw argError("method must be 'auto', 'uniformization' or 'bessel'");
        }
        double lam = lambda;
        int nt = t.length;
        double[][] fulls = new double[nt][];
        double[] eb = new double[nt];
        double[] ebm = new double[nt];
        String[] meths = new String[nt];
        Matrix wins = new Matrix(nt, 2);
        for (int r = 0; r < nt; r++) {
            if (t[r] == 0) {
                double[] f = new double[i + 1];
                f[i] = 1.0;
                fulls[r] = f;
                meths[r] = "exact";
                wins.set(r, 0, 0);
                wins.set(r, 1, 0);
                continue;
            }
            double x = (lam + mu) * t[r];
            String m = meth;
            if ("auto".equals(m)) {
                m = (x <= 1000) ? "uniformization" : "bessel";
            }
            double[] out3 = new double[2];
            if ("uniformization".equals(m)) {
                int[] win = new int[2];
                fulls[r] = uniformization(lam, mu, i, t[r], tol, out3, win);
                wins.set(r, 0, win[0]);
                wins.set(r, 1, win[1]);
            } else {
                fulls[r] = bessel(lam, mu, i, t[r], out3);
                wins.set(r, 0, Double.NaN);
                wins.set(r, 1, Double.NaN);
            }
            eb[r] = out3[0];
            ebm[r] = out3[1];
            meths[r] = m;
        }
        // assemble, compute the mean over all states, then cut at nmax
        int Jall = 0;
        for (int r = 0; r < nt; r++) Jall = Math.max(Jall, fulls[r].length - 1);
        double[][] F = new double[nt][Jall + 1];
        for (int r = 0; r < nt; r++) System.arraycopy(fulls[r], 0, F[r], 0, fulls[r].length);
        double[] EN = new double[nt];
        double[][] tails = new double[nt][Jall + 1];
        for (int r = 0; r < nt; r++) {
            double s = 0.0;
            for (int j = 0; j <= Jall; j++) s += F[r][j] * j;
            EN[r] = s;
            double acc = 0.0;
            for (int j = Jall; j >= 0; j--) {
                acc += F[r][j];
                tails[r][j] = acc;
            }
        }
        int nm;
        if (nmax == null) {
            int idx = -1;
            for (int j = 0; j <= Jall; j++) {
                double mx = Double.NEGATIVE_INFINITY;
                for (int r = 0; r < nt; r++) mx = Math.max(mx, tails[r][j]);
                if (mx > tol) idx = j;
            }
            nm = (idx < 0) ? 0 : idx;
        } else {
            checkInt(nmax, "nmax", 0);
            nm = nmax;
        }
        Matrix P = new Matrix(nt, nm + 1);
        double[] tail = new double[nt];
        for (int r = 0; r < nt; r++) {
            for (int j = 0; j <= Math.min(nm, Jall); j++) P.set(r, j, F[r][j]);
            tail[r] = (nm + 1 <= Jall) ? tails[r][nm + 1] : 0.0;
        }
        Result res = new Result();
        res.P = P;
        res.EN = new Matrix(nt, 1);
        res.P0 = new Matrix(nt, 1);
        for (int r = 0; r < nt; r++) {
            res.EN.set(r, 0, EN[r]);
            res.P0.set(r, 0, P.get(r, 0));
        }
        res.rho = lam / mu;
        res.nmax = nm;
        res.tol = tol;
        res.method = meths;
        res.errBound = eb;
        res.errBoundMean = ebm;
        res.tailMass = tail;
        res.window = wins;
        return res;
    }

    /** Defaults: nmax automatic, tol = 1e-14, method 'auto'. */
    public static Result qsys_mm1_transient(double lambda, double mu, double n0, double[] t) {
        return qsys_mm1_transient(lambda, mu, n0, t, null, 1e-14, "auto");
    }

    /** Given nmax, tol = 1e-14, method 'auto'. */
    public static Result qsys_mm1_transient(double lambda, double mu, double n0, double[] t, Integer nmax) {
        return qsys_mm1_transient(lambda, mu, n0, t, nmax, 1e-14, "auto");
    }

    /** Given nmax and method, tol = 1e-14. */
    public static Result qsys_mm1_transient(double lambda, double mu, double n0, double[] t, Integer nmax, String method) {
        return qsys_mm1_transient(lambda, mu, n0, t, nmax, 1e-14, method);
    }

    private static void checkInt(double v, String name, int lo) {
        if (Double.isNaN(v) || Double.isInfinite(v) || v != FastMath.rint(v) || v < lo) {
            throw argError(name + " must be an integer >= " + lo);
        }
    }

    private static double[] uniformization(double lam, double mu, int i, double t, double tol,
                                           double[] errs, int[] win) {
        double x = (lam + mu) * t;
        QsysTransientSupport.PoisWin pw = QsysTransientSupport.poiswin(x, tol);
        double[] full = new double[i + pw.nR + 1];
        double a = lam * t;
        double b = mu * t;
        double logrho = FastMath.log(lam / mu);
        for (int n = pw.nL; n <= pw.nR; n++) {
            addRow(full, n, i, a, b, logrho);
        }
        errs[0] = pw.bound;
        errs[1] = (i + pw.nL) * pw.left + i * pw.right + x * (pw.w[pw.w.length - 1] + pw.right);
        win[0] = pw.nL;
        win[1] = pw.nR;
        return full;
    }

    /**
     * Adds the Poisson-weighted n-step row w_n (U^n)(i, 0..i+n) of the
     * uniformized chain: w_n C(n,v) p^u q^v = Pois(u; a) Pois(v; b) and
     * w_n rho^j phi_{n,k} = (n+1-2k) Pois(k; a) Pois(n+1-k; b) rho^j / b.
     */
    private static void addRow(double[] row, int n, int i, double a, double b, double logrho) {
        int vmax = Math.min(n, (n + i) / 2);
        int len = vmax + 1;                       // v = vmax, vmax-1, ..., 0
        double[] keep = new double[len];
        java.util.Arrays.fill(keep, 1.0);
        if (vmax >= i + 1) {
            // r(v) = C(n, v-i-1)/C(n, v), direct at v = vmax, then by the
            // telescoping ratio r(v-1)/r(v) = (v-i-1)(n-v+1)/(v (n-v+i+2))
            double logr0 = 0.0;
            for (int l = 0; l <= i; l++) {
                logr0 += FastMath.log1p((double) (2 * vmax - n - 1 - 2 * l) / (double) (n - vmax + 1 + l));
            }
            int nv = vmax - i;                    // entries v = vmax..i+1
            double logr = logr0;
            keep[0] = -FastMath.expm1(Math.min(logr, 0.0));
            for (int e = 1; e < nv; e++) {
                double vv = vmax - (e - 1);
                logr += FastMath.log1p(-(i + 1) / vv) + FastMath.log1p(-(i + 1) / (n - vv + i + 2));
                keep[e] = -FastMath.expm1(Math.min(logr, 0.0));
            }
        }
        for (int e = 0; e < len; e++) {
            int v = vmax - e;
            int u = n - v;
            int j = i + n - 2 * v;
            double kval = FastMath.exp(QsysTransientSupport.lpois(u, a) + QsysTransientSupport.lpois(v, b)) * keep[e];
            row[j] += kval;
        }
        if (n >= i + 1) {
            int kmax = (n - i - 1) / 2;
            double[] logphi = new double[kmax + 1];
            double logb = FastMath.log(b);
            for (int k = 0; k <= kmax; k++) {
                logphi[k] = FastMath.log(n + 1 - 2 * k) + QsysTransientSupport.lpois(k, a)
                        + QsysTransientSupport.lpois(n + 1 - k, b) - logb;
            }
            double[] logS = QsysTransientSupport.logcumsumexp(logphi);
            for (int jj = 0; jj <= n - i - 1; jj++) {
                int kk = (n - i - 1 - jj) / 2;
                row[jj] += FastMath.exp(jj * logrho + logS[kk]);
            }
        }
    }

    private static double[] bessel(double lam, double mu, int i, double t, double[] errs) {
        double rho = lam / mu;
        double logrho = FastMath.log(rho);
        double z = 2 * t * Math.sqrt(lam * mu);
        double sd = Math.sqrt(mu) - Math.sqrt(lam);
        double delta = sd * sd;
        // N(t) <= N(0) + A(t), A(t) ~ Poisson(lam t): truncate the states at J
        int J = i + (int) Math.ceil(lam * t + 12 * Math.sqrt(lam * t) + 40);
        double bound = chernoffUpper(lam * t, J - i + 1);
        int kmax = J + i + 2 + (int) Math.ceil(12 * Math.sqrt(z) + 40);
        double[] logI;
        double[] logterm;
        while (true) {
            logI = logIve(kmax, z);
            logterm = new double[kmax + 1];
            double mx = Double.NEGATIVE_INFINITY;
            for (int k = 0; k <= kmax; k++) {
                logterm[k] = -0.5 * k * logrho + logI[k] - delta * t;
                mx = Math.max(mx, logterm[k]);
            }
            double last = logterm[kmax];
            boolean tailok = last < mx + FastMath.log(Math.ulp(1.0)) - 60 && last <= logterm[kmax - 1];
            if (tailok || Double.isInfinite(last) || Double.isNaN(last)) {
                break;
            }
            kmax *= 2;
        }
        // logT[m] = log sum_{k >= m} exp(logterm[k])
        double[] rev = new double[kmax + 1];
        for (int k = 0; k <= kmax; k++) rev[k] = logterm[kmax - k];
        double[] cs = QsysTransientSupport.logcumsumexp(rev);
        double[] logT = new double[kmax + 1];
        for (int k = 0; k <= kmax; k++) logT[k] = cs[kmax - k];
        double[] full = new double[J + 1];
        double sum = 0.0;
        for (int j = 0; j <= J; j++) {
            int d = Math.abs(j - i);
            double t1 = FastMath.exp(0.5 * (j - i) * logrho + logI[d] - delta * t);
            double t2 = FastMath.exp(0.5 * (j - i - 1) * logrho + logI[j + i + 1] - delta * t);
            double t3 = (1 - rho) * FastMath.exp(j * logrho + logT[j + i + 2]);
            full[j] = Math.max(t1 + t2 + t3, 0.0);
            sum += full[j];
        }
        double defect = Math.abs(1 - sum);
        errs[1] = J * defect + lam * t * bound;
        errs[0] = Math.max(bound, defect);
        return full;
    }

    /**
     * log(exp(-z) I_k(z)), k = 0..kmax, from the ratios r_k = I_{k+1}(z)/I_k(z)
     * of the stable backward recurrence r_{k-1} = 1/(2k/z + r_k), normalized by
     * the identity exp(-z) (I_0(z) + 2 sum_{k&gt;=1} I_k(z)) = 1. Every term of the
     * normalization is positive, so there is no cancellation, and the logarithm
     * is carried throughout, so there is no underflow.
     */
    static double[] logIve(int kmax, double z) {
        // Started where the C++ twin starts it: the normalization needs every
        // order that carries mass, ~z + 40 sqrt(z), not merely max(kmax, z).
        int ks = (int) Math.max((double) kmax, Math.ceil(z + 40.0 * Math.sqrt(z))) + 60;
        double[] rr = new double[ks + 1];          // rr[k] = r_k
        rr[ks] = z / ((ks + 1) + Math.sqrt((double) (ks + 1) * (ks + 1) + z * z));
        for (int k = ks; k >= 1; k--) {
            rr[k - 1] = 1.0 / (2.0 * k / z + rr[k]);
        }
        // logP[k] = log(I_k/I_0). The running sum reaches magnitudes of
        // k^2/(2z), so it is compensated (Kahan): a plain sum loses ~1e-12
        // relative on the bulk of a z ~ 4000 window, which showed in the mean
        // at the 1e-9 level (2500.4999999966 against 2500.5 at lambda=150,
        // mu=50, t=25).
        double[] logP = new double[ks + 1];
        logP[0] = 0.0;
        double acc = 0.0;
        double comp = 0.0;
        for (int k = 1; k <= ks; k++) {
            double y = FastMath.log(rr[k - 1]) - comp;
            double tt = acc + y;
            comp = (tt - acc) - y;
            acc = tt;
            logP[k] = acc;
        }
        // normalization, summed from the small terms up
        double s = 0.0;
        for (int k = ks; k >= 1; k--) {
            s += FastMath.exp(logP[k]);
        }
        double logIve0 = -FastMath.log1p(2 * s);
        double[] out = new double[kmax + 1];
        for (int k = 0; k <= kmax; k++) {
            out[k] = logIve0 + logP[k];
        }
        return out;
    }

    private static double chernoffUpper(double x, double m) {
        double u = (m - x) / x;
        return FastMath.exp(-x * ((1 + u) * FastMath.log1p(u) - u));
    }
}
