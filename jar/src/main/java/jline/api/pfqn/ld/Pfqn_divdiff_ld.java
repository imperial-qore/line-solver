/**
 * @file Exact load-dependent normalizing constant by divided differences of a single-class constant
 *
 * Port of matlab/src/api/pfqn/pfqn_divdiff_ld.m. Evaluates the multiclass
 * load-dependent normalizing constant as the N-th order finite difference, in the
 * class populations, of a SINGLE-CLASS load-dependent constant:
 *
 *    G(N) = sum_{0<=n<=N} (-1)^(|N|-|n|) / (N_1! ... N_R!)
 *                         * prod_r nchoosek(N_r,n_r) * Gld_n(|N|)
 *
 * where |N| = sum_r N_r, |n| = sum_r n_r and Gld_n(|N|) is the normalizing constant of
 * the single-class model over the same M stations, with the same load-dependent rates
 * alpha_i(.) = mu(i,.), total population |N| and aggregated demands
 * rho_i(n) = sum_r n_r L(i,r). Since nchoosek(N_r,n_r)/N_r! = 1/(n_r! (N_r-n_r)!), the
 * coefficient is evaluated in the equivalent factorial form.
 *
 * The sum alternates in sign and its terms are much larger than the result, so it is
 * evaluated as a signed log-sum-exp: this removes the floating-point RANGE problem but
 * not the cancellation. The third output reports the decimal digits lost to cancellation
 * and a warning is raised once the loss exceeds what double precision carries.
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.ld;

import org.apache.commons.math3.util.FastMath;

import jline.io.InputOutput;
import jline.solvers.SolverOptions;
import jline.solvers.nc.SolverNC;
import jline.util.Maths;
import jline.util.PopulationLattice;
import jline.util.matrix.Matrix;

public final class Pfqn_divdiff_ld {
    private Pfqn_divdiff_ld() {}

    /** Result of the divided-difference evaluation, mirroring [lG, G, lossDigits]. */
    public static final class Result {
        /** Logarithm of the normalizing constant. */
        public final double lG;
        /** The normalizing constant. */
        public final double G;
        /** Decimal digits lost to cancellation in the alternating sum. */
        public final double lossDigits;

        public Result(double lG, double G, double lossDigits) {
            this.lG = lG;
            this.G = G;
            this.lossDigits = lossDigits;
        }
    }

    /**
     * Exact load-dependent normalizing constant by divided differences of a single-class constant.
     *
     * @param L       service demand matrix (MxR)
     * @param N       population vector (1xR)
     * @param Z       think time vector (1xR or DxR), folded in as an infinite server; may be null
     * @param mu      load-dependent rate matrix (M x sum(N)), alpha_i(j) = mu(i,j); may be null
     * @param options solver options; may be null
     * @return lG, G and the decimal digits lost to cancellation
     */
    public static Result pfqn_divdiff_ld(Matrix L, Matrix N, Matrix Z, Matrix mu, SolverOptions options) {
        Matrix Nrow = new Matrix(1, N.getNumElements());
        for (int r = 0; r < N.getNumElements(); r++) {
            Nrow.set(0, r, N.get(r));
        }
        N = Nrow;
        int R = N.getNumElements();
        double lossDigits = 0.0;
        if (N.elementSum() < 0) {
            return new Result(Double.NEGATIVE_INFINITY, 0.0, lossDigits);
        }
        if (N.elementSum() == 0) {
            return new Result(0.0, 1.0, lossDigits);
        }
        if (Z == null) {
            Z = new Matrix(1, R);
        }
        if (options == null) {
            options = SolverNC.defaultOptions();
        }
        int Nt = (int) N.elementSum();
        if (mu == null || mu.isEmpty()) {
            mu = Matrix.ones(L.getNumRows(), Nt);
        }
        if (mu.getNumRows() != L.getNumRows()) {
            throw new RuntimeException("pfqn_divdiff_ld: the load-dependent rate matrix must have one row per station of L.");
        }
        if (mu.getNumCols() < Nt) {
            throw new RuntimeException("pfqn_divdiff_ld: the load-dependent rate matrix must have at least sum(N) columns.");
        }
        // trim so that every rate used downstream is positive
        Matrix muT = new Matrix(mu.getNumRows(), Nt);
        Matrix.extract(mu, 0, mu.getNumRows(), 0, Nt, muT, 0, 0);
        mu = muT;
        if (!Z.isEmpty() && Z.elementSum() > 0) {
            Matrix Zrow = new Matrix(1, R);
            for (int r = 0; r < R; r++) {
                double zr = 0.0;
                for (int zi = 0; zi < Z.getNumRows(); zi++) zr += Z.get(zi, r);
                Zrow.set(0, r, zr);
            }
            L = Matrix.concatRows(L, Zrow, null);
            Matrix muDelay = new Matrix(1, Nt);
            for (int j = 0; j < Nt; j++) {
                muDelay.set(0, j, j + 1); // the delay is an infinite server station
            }
            mu = Matrix.concatRows(mu, muDelay, null);
        }
        if (L.isEmpty() || L.getNumRows() == 0) {
            return new Result(Double.NEGATIVE_INFINITY, 0.0, lossDigits);
        }
        for (int i = 0; i < L.getNumElements(); i++) {
            if (L.get(i) < 0) {
                throw new RuntimeException("pfqn_divdiff_ld: the demand matrix must be nonnegative.");
            }
        }
        for (int i = 0; i < mu.getNumElements(); i++) {
            if (mu.get(i) <= 0) {
                throw new RuntimeException("pfqn_divdiff_ld: the load-dependent rates must be strictly positive.");
            }
        }
        int M = L.getNumRows();
        if (R == 1) {
            // in a single class the difference operator is the identity, so the
            // recursion is used directly and no cancellation is incurred
            double lG = Pfqn_gldsingle.pfqn_gldsingle(L, Matrix.singleton((double) Nt), mu, options).lG;
            return new Result(lG, FastMath.exp(lG), lossDigits);
        }

        // ---- alternating sum over the sub-populations 0 <= n <= N ----
        int nterms = 1;
        for (int r = 0; r < R; r++) {
            nterms *= (int) (N.get(r) + 1);
        }
        double[] lterm = new double[nterms];
        double[] sterm = new double[nterms];
        java.util.Arrays.fill(lterm, Double.NEGATIVE_INFINITY);
        int idx = 0;
        Matrix n = PopulationLattice.pprod(N);
        while (n.elementMin() >= 0 && idx < nterms) {
            if (n.elementSum() > 0) {
                // n = 0 leaves every induced demand at zero, so its single-class
                // constant vanishes at sum(N)>0 and the term is left out of the sum
                Matrix Ln = new Matrix(M, 1);
                for (int i = 0; i < M; i++) {
                    double acc = 0.0;
                    for (int r = 0; r < R; r++) {
                        acc += L.get(i, r) * n.get(r);
                    }
                    Ln.set(i, 0, acc);
                }
                double lgld = Pfqn_gldsingle.pfqn_gldsingle(Ln, Matrix.singleton((double) Nt), mu, options).lG;
                double lf = 0.0;
                for (int r = 0; r < R; r++) {
                    lf += Maths.factln(n.get(r)) + Maths.factln(N.get(r) - n.get(r));
                }
                lterm[idx] = lgld - lf;
                sterm[idx] = (((int) FastMath.round(Nt - n.elementSum())) % 2 == 0) ? 1.0 : -1.0;
            }
            idx++;
            n = PopulationLattice.pprod(n, N);
        }

        double[] sl = signedlogsumexp(lterm, sterm);
        double lG = sl[0];
        double sgn = sl[1];
        lossDigits = sl[2];
        if (sgn == 0) {
            return new Result(Double.NEGATIVE_INFINITY, 0.0, lossDigits);
        } else if (sgn < 0) {
            InputOutput.line_warning("pfqn_divdiff_ld",
                    String.format("The alternating sum returned a negative value, double precision is exhausted by cancellation (%.1f digits lost). Use an exact method such as 'exact' or 'comomld'.", lossDigits));
            return new Result(Double.NaN, Double.NaN, lossDigits);
        }
        double G = FastMath.exp(lG);
        if (lossDigits > 15) {
            InputOutput.line_warning("pfqn_divdiff_ld",
                    String.format("Cancellation in the alternating sum has consumed about %.1f decimal digits, more than double precision carries. The result is unreliable, multiprecision arithmetic is required.", lossDigits));
        }
        return new Result(lG, G, lossDigits);
    }

    public static Result pfqn_divdiff_ld(Matrix L, Matrix N, Matrix Z, Matrix mu) {
        return pfqn_divdiff_ld(L, N, Z, mu, null);
    }

    /**
     * Signed log-sum-exp of S = sum_i sterm(i)*exp(lterm(i)). Returns {log|S|, sign(S),
     * decimal digits lost to cancellation}.
     */
    private static double[] signedlogsumexp(double[] lterm, double[] sterm) {
        int nkeep = 0;
        double a = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < lterm.length; i++) {
            if (Double.isFinite(lterm[i]) && sterm[i] != 0) {
                nkeep++;
                a = FastMath.max(a, lterm[i]);
            }
        }
        if (nkeep == 0) {
            return new double[]{Double.NEGATIVE_INFINITY, 0.0, 0.0};
        }
        double s = 0.0;
        for (int i = 0; i < lterm.length; i++) {
            if (Double.isFinite(lterm[i]) && sterm[i] != 0) {
                s += sterm[i] * FastMath.exp(lterm[i] - a);
            }
        }
        double sgnS = Math.signum(s);
        if (s == 0) {
            return new double[]{Double.NEGATIVE_INFINITY, 0.0, Double.POSITIVE_INFINITY};
        }
        double lS = a + FastMath.log(FastMath.abs(s));
        // max(exp(lterm-a)) is 1, so -log10|s| is the shortfall of the sum against its
        // largest term. Every one of the n terms carries a rounding error of order
        // eps*max_term, so the digits actually lost are that shortfall PLUS log10(n).
        double lossDigits = FastMath.max(0.0, FastMath.log10(nkeep / FastMath.abs(s)));
        return new double[]{lS, sgnS, lossDigits};
    }
}
