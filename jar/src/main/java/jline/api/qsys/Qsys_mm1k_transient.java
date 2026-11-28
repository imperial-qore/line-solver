/**
 * @file Transient queue-length distribution of the M/M/1/K queue
 *
 * Takacs eigen-expansion (Rubino 2020, eqs. (3.5)-(3.6)) and Jensen's
 * uniformization with a rigorously bounded Poisson window (Rubino 2020 Sec.
 * 2.2; Rubino-Krinik 2021 Sec. 2). Ported at parity from MATLAB
 * api/qsys/qsys_mm1k_transient.m (python twin
 * line_solver.api.qsys.qsys_mm1k_transient).
 *
 * @since LINE 3.0
 */
package jline.api.qsys;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.util.FastMath;

public final class Qsys_mm1k_transient {
    private Qsys_mm1k_transient() {}

    /** Outputs of {@link #qsys_mm1k_transient}. */
    public static final class Result {
        /** P(r, j) = P(N(t_r) = j | N(0) = n0), j = 0..K (nt x (K+1)). */
        public Matrix P;
        /** E[N(t_r)] (nt x 1). */
        public Matrix EN;
        /** P(N(t_r) = 0) (nt x 1). */
        public Matrix P0;
        /** Load lambda/mu. */
        public double rho;
        /** Method used: "spectral" or "uniformization". */
        public String method;
        /** Amplification bound of the spectral form. */
        public double kappa;
        /** Absolute error bound on every probability, per time. */
        public double[] errBound;
        /** Stationary law (1 x (K+1)). */
        public Matrix pi;
        /** Requested tolerance. */
        public double tol;
    }

    private static final String FN = "qsys_mm1k_transient";

    private static LineInputException argError(String msg) {
        return new LineInputException(ErrorId.input("Argument"), FN + ": " + msg);
    }

    /**
     * Transient distribution of the M/M/1/K queue (K counts the job in service)
     * started with n0 jobs. P(:, K) is the time-t blocking probability seen by a
     * Poisson arrival.
     *
     * @param lambda arrival rate (&gt; 0)
     * @param mu     service rate (&gt; 0)
     * @param K      capacity (integer &gt;= 1)
     * @param n0     initial number of jobs (integer, 0 &lt;= n0 &lt;= K)
     * @param t      nonempty vector of finite times &gt;= 0
     * @param tol    tolerance in (0, 1) (MATLAB default 1e-14)
     * @param method "auto", "spectral" or "uniformization"
     * @return distribution, mean, empty probability and error accounting
     */
    public static Result qsys_mm1k_transient(double lambda, double mu, double K, double n0, double[] t,
                                             double tol, String method) {
        if (Double.isNaN(lambda) || Double.isInfinite(lambda) || lambda <= 0) {
            throw argError("lambda must be finite and positive");
        }
        if (Double.isNaN(mu) || Double.isInfinite(mu) || mu <= 0) {
            throw argError("mu must be finite and positive");
        }
        if (Double.isNaN(K) || Double.isInfinite(K) || K != FastMath.rint(K) || K < 1) {
            throw argError("K must be an integer >= 1");
        }
        if (Double.isNaN(n0) || Double.isInfinite(n0) || n0 != FastMath.rint(n0) || n0 < 0) {
            throw argError("n0 must be an integer >= 0");
        }
        if (n0 > K) {
            throw argError("n0 must not exceed K");
        }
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
        if (!"auto".equals(meth) && !"spectral".equals(meth) && !"uniformization".equals(meth)) {
            throw argError("method must be 'auto', 'spectral' or 'uniformization'");
        }
        double lam = lambda;
        int Kc = (int) K;
        int i = (int) n0;
        int nt = t.length;
        double rho = lam / mu;
        double sr = Math.sqrt(rho);
        double logrho = FastMath.log(rho);
        // stationary law (the t -> inf limit), in the log domain
        double[] piv = new double[Kc + 1];
        if (rho == 1) {
            java.util.Arrays.fill(piv, 1.0 / (Kc + 1));
        } else {
            double emax = Double.NEGATIVE_INFINITY;
            for (int j = 0; j <= Kc; j++) emax = Math.max(emax, j * logrho);
            double s = 0.0;
            for (int j = 0; j <= Kc; j++) {
                piv[j] = FastMath.exp(j * logrho - emax);
                s += piv[j];
            }
            for (int j = 0; j <= Kc; j++) piv[j] /= s;
        }
        double[] th = new double[Kc];
        double[] den = new double[Kc];
        for (int h = 1; h <= Kc; h++) {
            th[h - 1] = h * Math.PI / (Kc + 1);
            den[h - 1] = 1 + rho - 2 * sr * FastMath.cos(th[h - 1]);
        }
        double A = Double.NEGATIVE_INFINITY;
        for (int j = 0; j <= Kc; j++) A = Math.max(A, FastMath.exp(0.5 * (j - i) * logrho));
        double ks = 0.0;
        for (int h = 0; h < Kc; h++) ks += 2 * (1 + sr) * (1 + sr) / ((Kc + 1) * den[h]);
        double kappa = A * ks + 1;
        final double eps = Math.ulp(1.0);
        if ("auto".equals(meth)) {
            meth = (kappa * eps <= tol) ? "spectral" : "uniformization";
        }
        double[][] P = new double[nt][Kc + 1];
        double[] eb = new double[nt];
        if ("spectral".equals(meth)) {
            double[] g = new double[Kc];
            for (int h = 0; h < Kc; h++) g[h] = -(lam + mu) + 2 * Math.sqrt(lam * mu) * FastMath.cos(th[h]);
            double[][] W = new double[Kc + 1][Kc];
            for (int j = 0; j <= Kc; j++) {
                for (int h = 0; h < Kc; h++) {
                    W[j][h] = sr * FastMath.sin((j + 1) * th[h]) - FastMath.sin(j * th[h]);
                }
            }
            double[] pref = new double[Kc + 1];
            for (int j = 0; j <= Kc; j++) pref[j] = FastMath.exp(0.5 * (j - i) * logrho);
            double[] coef = new double[Kc];
            for (int h = 0; h < Kc; h++) coef[h] = W[i][h] / den[h];
            double[] v = new double[Kc];
            for (int r = 0; r < nt; r++) {
                for (int h = 0; h < Kc; h++) v[h] = FastMath.exp(g[h] * t[r]) * coef[h];
                for (int j = 0; j <= Kc; j++) {
                    double s = 0.0;
                    for (int h = 0; h < Kc; h++) s += W[j][h] * v[h];
                    P[r][j] = piv[j] + 2.0 / (Kc + 1) * pref[j] * s;
                }
                eb[r] = kappa * eps;
            }
        } else {
            double Lam = lam + mu;
            double p = lam / Lam;
            double q = mu / Lam;
            QsysTransientSupport.PoisWin[] ws = new QsysTransientSupport.PoisWin[nt];
            int nRmax = 0;
            for (int r = 0; r < nt; r++) {
                ws[r] = QsysTransientSupport.poiswin(Lam * t[r], tol);
                eb[r] = ws[r].bound;
                nRmax = Math.max(nRmax, ws[r].nR);
            }
            double[] v = new double[Kc + 1];
            double[] vn = new double[Kc + 1];
            v[i] = 1.0;
            for (int n = 0; n <= nRmax; n++) {
                for (int r = 0; r < nt; r++) {
                    if (n >= ws[r].nL && n <= ws[r].nR) {
                        double w = ws[r].w[n - ws[r].nL];
                        for (int j = 0; j <= Kc; j++) P[r][j] += w * v[j];
                    }
                }
                if (n < nRmax) {
                    vn[0] = q * v[0] + q * v[1];
                    for (int j = 1; j < Kc; j++) vn[j] = p * v[j - 1] + q * v[j + 1];
                    vn[Kc] = p * v[Kc - 1] + p * v[Kc];
                    double[] tmp = v;
                    v = vn;
                    vn = tmp;
                }
            }
        }
        Result res = new Result();
        res.P = new Matrix(nt, Kc + 1);
        res.EN = new Matrix(nt, 1);
        res.P0 = new Matrix(nt, 1);
        for (int r = 0; r < nt; r++) {
            double en = 0.0;
            for (int j = 0; j <= Kc; j++) {
                res.P.set(r, j, P[r][j]);
                en += P[r][j] * j;
            }
            res.EN.set(r, 0, en);
            res.P0.set(r, 0, P[r][0]);
        }
        res.rho = rho;
        res.method = meth;
        res.kappa = kappa;
        res.errBound = eb;
        res.pi = new Matrix(1, Kc + 1);
        for (int j = 0; j <= Kc; j++) res.pi.set(0, j, piv[j]);
        res.tol = tol;
        return res;
    }

    /** Defaults: tol = 1e-14, method 'auto'. */
    public static Result qsys_mm1k_transient(double lambda, double mu, double K, double n0, double[] t) {
        return qsys_mm1k_transient(lambda, mu, K, n0, t, 1e-14, "auto");
    }

    /** Given method, tol = 1e-14. */
    public static Result qsys_mm1k_transient(double lambda, double mu, double K, double n0, double[] t, String method) {
        return qsys_mm1k_transient(lambda, mu, K, n0, t, 1e-14, method);
    }
}
