/**
 * @file Invariant Subspace method for M/G/1-type Markov chains
 *
 * Port of MG1_IS.m (SMCSolver; Akar, Sohraby).
 *
 * @since LINE 3.1.0
 */
package jline.lib.smc;

import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.apache.commons.math3.linear.QRDecomposition;

import jline.io.InputOutput;
import jline.lib.butools.mam.FluidTools;
import jline.util.matrix.Matrix;

import static jline.lib.smc.MG1Dense.*;

public final class MG1_IS {
    private MG1_IS() {}

    static final List<String> MODES = Arrays.asList("MSignStandard", "MSignBalzer", "Schur");

    /**
     * Minimal nonnegative solution of G = A0 + A1 G + ... + A_max G^max, A = [A0 A1 ... A_max],
     * by the invariant subspace method.
     *
     * <p>Optional name/value pairs: {@code Mode} ('MSignStandard', 'MSignBalzer' (default),
     * 'Schur'), {@code Verbose} (0), {@code MaxNumIt} (50). F(z) = zI - A(z) is mapped by the
     * Cayley transform onto H(s), whose deflated companion matrix Z carries G in its stable
     * invariant subspace; the subspace comes from the matrix sign iteration (with or without
     * Balzer's acceleration) or from a real Schur form ordered with the left half plane first.</p>
     */
    public static Matrix mg1_is(Matrix A, Object... optParams) {
        Map<String, Object> defaults = new HashMap<String, Object>();
        defaults.put("Mode", "MSignBalzer");
        defaults.put("Verbose", 0);
        defaults.put("MaxNumIt", 50);
        Map<String, String> types = new HashMap<String, String>();
        types.put("Mode", "char");
        types.put("Verbose", "numeric");
        types.put("MaxNumIt", "numeric");
        Map<String, List<String>> values = new HashMap<String, List<String>>();
        values.put("Mode", MODES);
        Map<String, Object> o = ParseOptPara.parse(defaults, optParams, types, values);
        return mg1_is(A, (String) o.get("Mode"), ((Number) o.get("MaxNumIt")).intValue(),
                ((Number) o.get("Verbose")).intValue());
    }

    public static Matrix mg1_is(Matrix A, String mode, int maxNumIt, int verbose) {
        if (!MODES.contains(mode)) {
            throw new IllegalArgumentException("MG1_IS: Mode '" + mode + "' is not one of " + MODES);
        }
        Matrix Geg = MG1_EG.mg1_eg(A, verbose == 1);
        if (Geg != null) {
            return Geg;
        }
        double epsilon = 1e-14;
        double[][] D = of(A);
        int m = rows(D);
        int f = cols(D) / m - 1;

        // drift = theta*beta - 1, only its sign is used
        double[][] sumD = blk(D, f, m);
        double[] beta = rowSums(sumD);
        for (int i = f - 1; i >= 1; i--) {
            sumD = add(sumD, blk(D, i, m));
            double[] rs = rowSums(sumD);
            for (int k = 0; k < m; k++) beta[k] += rs[k];
        }
        sumD = add(sumD, blk(D, 0, m));
        Matrix theta = Stat.stat(toMatrix(sumD));
        double drift = -1.0;
        for (int k = 0; k < m; k++) drift += theta.get(0, k) * beta[k];

        // Step 1, F(z) = z - A(z)
        double[][][] F = new double[f + 1][][];
        for (int i = 0; i <= f; i++) F[i] = scale(blk(D, i, m), -1.0);
        F[1] = add(eye(m), F[1]);

        // Step 2, H(s) = sum_i F_i (1-s)^(f-i) (1+s)^i = sum_i H_i s^i
        double[][][] H = new double[f + 1][][];
        for (int i = 0; i <= f; i++) H[i] = zeros(m, m);
        for (int i = 0; i <= f; i++) {
            double[] con1 = {1.0};
            double[] con2 = {1.0};
            for (int j = 1; j <= f - i; j++) con1 = conv(con1, new double[]{1.0, -1.0});
            for (int j = 1; j <= i; j++) con2 = conv(con2, new double[]{1.0, 1.0});
            double[] contrib = conv(con1, con2);
            for (int j = 0; j <= f; j++) H[j] = add(H[j], scale(F[i], contrib[j]));
        }

        // Step 3, hatH_i = H_f^{-1} H_i
        double[][] Hfinv = inv(H[f]);
        double[][][] hatH = new double[f][][];
        for (int i = 0; i < f; i++) hatH[i] = mul(Hfinv, H[i]);

        // Step 4, y and xT; x0T = [zeros(1,m) 1] / [hatH0 ones(m,1)] in the least-squares sense
        double[] y = new double[m * f];
        for (int i = 0; i < m; i++) y[i] = 1.0;
        double[][] M = zeros(m + 1, m);  // [hatH0 ones]'
        for (int r = 0; r < m; r++) {
            for (int c = 0; c < m; c++) M[c][r] = hatH[0][r][c];
            M[m][r] = 1.0;
        }
        double[][] rhs = zeros(m + 1, 1);
        rhs[m][0] = 1.0;
        double[][] x0 = new QRDecomposition(rm(M)).getSolver().solve(rm(rhs)).getData();
        double[][] x0T = transpose(x0);
        double[] xT = new double[m * f];
        for (int i = 1; i <= f - 1; i++) {
            double[][] seg = mul(x0T, hatH[i]);
            System.arraycopy(seg[0], 0, xT, (i - 1) * m, m);
        }
        System.arraycopy(x0T[0], 0, xT, (f - 1) * m, m);

        // Step 5, the companion matrix plus sign(drift) y xT
        double[][] Zold = zeros(m * f, m * f);
        for (int i = 1; i <= f - 1; i++) put(Zold, (i - 1) * m, i * m, eye(m));
        for (int i = 0; i < f; i++) put(Zold, m * (f - 1), i * m, scale(hatH[i], -1.0));
        double xy = 0.0;
        for (int i = 0; i < m * f; i++) xy += xT[i] * y[i];
        double sgn = Math.signum(drift);
        for (int r = 0; r < m * f; r++)
            for (int c = 0; c < m * f; c++) Zold[r][c] += sgn * (y[r] / xy) * xT[c];

        double[][] Tsub;
        if (!"Schur".equals(mode)) {
            // Step 6, the matrix sign function iteration
            double[][] Znew = scale(add(Zold, inv(Zold)), 0.5);
            int numit = 0;
            double check = 1.0;
            while (check > epsilon && numit < maxNumIt) {
                numit++;
                Zold = Znew;
                double determ;
                if ("MSignStandard".equals(mode)) {
                    determ = 0.5;
                } else {
                    determ = 1.0 / (1.0 + Math.pow(Math.abs(det(Zold)), 1.0 / (m * f)));
                }
                Znew = add(scale(Zold, determ), scale(inv(Zold), 1.0 - determ));
                check = norm1(sub(Znew, Zold)) / norm1(Zold);
                if (verbose == 1) {
                    System.out.printf("Check after %d iterations: %g\n", numit, check);
                }
            }
            if (numit == maxNumIt && check > epsilon) {
                InputOutput.line_warning("MG1_IS",
                        "Maximum Number of Iterations %d reached: T may not have m columns", numit);
            }
            // Step 7
            Tsub = orth(sub(Znew, eye(m * f)));
        } else {
            // ordschur(...,'lhp'): the left half plane of Z is the right half plane of -Z
            Matrix[] zt = FluidTools.orderedSchurRhp(toMatrix(scale(Zold, -1.0)));
            Tsub = sub(of(zt[0]), 0, m * f, 0, m);
        }

        // Step 8
        double[][] top = sub(Tsub, 0, m, 0, cols(Tsub));
        double[][] bot = sub(Tsub, m, m, 0, cols(Tsub));
        double[][] G = mul(add(top, bot), inv(sub(top, bot)));
        Matrix Gm = toMatrix(G);
        if (verbose == 1) {
            System.out.printf("Final Residual Error for G: %g\n", MG1_NI.residual(A, Gm));
        }
        return Gm;
    }

    private static double[] conv(double[] a, double[] b) {
        double[] c = new double[a.length + b.length - 1];
        for (int i = 0; i < a.length; i++)
            for (int j = 0; j < b.length; j++) c[i + j] += a[i] * b[j];
        return c;
    }
}
