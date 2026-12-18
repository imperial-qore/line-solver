/**
 * @file PANACEA approximation
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.nc;

import java.util.ArrayList;
import java.util.List;

import org.apache.commons.math3.util.FastMath;

import jline.GlobalConstants;
import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.InputOutput;
import jline.io.Ret;
import jline.solvers.SolverOptions;
import jline.util.matrix.Matrix;

public final class Pfqn_panacea {
    private Pfqn_panacea() {}

    public static Ret.pfqnNc pfqn_panacea(Matrix L, Matrix N, Matrix Z) {
        return pfqn_panacea(L, N, Z, new SolverOptions());
    }

    /**
     * Compute the PANACEA approximation with the default three terms of the series.
     */
    public static Ret.pfqnNc pfqn_panacea(Matrix L, Matrix N, Matrix Z, SolverOptions options) {
        return pfqn_panacea(L, N, Z, options, 3);
    }

    /**
     * Coefficients of the McKenna-Mitra normal-usage series, orders 0..order.
     *
     * <p>With N_j = beta_j Nt and x_j = sum_i gammatilde_ij v_i, v_i iid Exp(1), the PANACEA
     * integral is E[exp(S)] with S = sum_{k&gt;=2} (-1)^(k+1)/k Nt^-(k-1) sum_j beta_j x_j^k,
     * and the coefficient F_n of Nt^-n follows from the power-series exponential
     * n F_n = sum_{k=1..n} k s_k F_{n-k}, s_k = (-1)^k/(k+1) sum_j beta_j x_j^(k+1). Since
     * E[prod_j x_j^m_j] = prod_j m_j! G(gammatilde, m), element n of the result lists rows
     * {coef, a_1..a_p, m_1..m_p}: A_n = sum coef * prod_j beta_j^a_j * G(gammatilde, m), with
     * prod_j m_j! folded into coef. Terms are not merged. Orders 1 and 2 reproduce the explicit
     * A1 and A2. Shared with Pfqn_panaceald, which reads N_j for beta_j and the pseudonetwork
     * for G.</p>
     */
    public static List<List<double[]>> panaceaSeries(int p, int order) {
        List<List<double[]>> F = new ArrayList<List<double[]>>();
        List<double[]> f0 = new ArrayList<double[]>();
        double[] one = new double[1 + 2 * p];
        one[0] = 1.0;
        f0.add(one);
        F.add(f0);
        for (int n = 1; n <= order; n++) {
            List<double[]> acc = new ArrayList<double[]>();
            for (int k = 1; k <= n; k++) {
                double ck = ((double) k / n) * ((k % 2 == 0) ? 1.0 : -1.0) / (k + 1);
                for (double[] row : F.get(n - k)) {
                    for (int j = 0; j < p; j++) {
                        double[] nr = row.clone();
                        nr[0] = ck * row[0];
                        nr[1 + j] += 1;
                        nr[1 + p + j] += k + 1;
                        acc.add(nr);
                    }
                }
            }
            F.add(acc);
        }
        for (List<double[]> rows : F) {
            for (double[] row : rows) {
                double mf = 1.0;
                for (int j = 0; j < p; j++) {
                    for (int q = 2; q <= (int) row[1 + p + j]; q++) {
                        mf *= q;
                    }
                }
                row[0] *= mf;
            }
        }
        return F;
    }

    /**
     * Compute the PANACEA approximation.
     *
     * @param terms number of terms in the normal-usage asymptotic series, a positive integer;
     *              terms 1..3 are those of the original PANACEA package (Ramakrishnan-Mitra,
     *              BSTJ 61(10), 1982), higher orders follow from {@link #panaceaSeries}
     */
    public static Ret.pfqnNc pfqn_panacea(Matrix L, Matrix N, Matrix Z, SolverOptions options,
                                          int terms) {
        if (terms < 1) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "The terms parameter must be a positive integer.");
        }
        Matrix Zlocal = Z;
        String method = options.method;
        int M = L.getNumRows();
        int R = L.getNumCols();
        double lG = Double.NaN;
        double G = Double.NaN;
        if (Zlocal.isEmpty() || Zlocal.elementSum() < options.tol) {
            Zlocal = Zlocal.copy();
            Zlocal = Zlocal.add(GlobalConstants.FineTol, Zlocal);
        }

        if (L.isEmpty() || L.elementSum() < options.tol) {
            Matrix tmp1 = Zlocal.sumCols();
            for (int i = 0; i < tmp1.length(); i++) {
                tmp1.set(i, N.get(i) * FastMath.log(tmp1.get(i)));
            }
            lG = -Matrix.factln(N).elementSum() + tmp1.elementSum();
            G = FastMath.exp(lG);
            return new Ret.pfqnNc(G, lG, method);
        }

        Matrix r = new Matrix(M, R);
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < R; j++) {
                r.set(i, j, L.get(i, j) / Zlocal.get(0, j));
            }
        }

        // see _kb/03-api-layer.md for rationale
        double Nt = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < R; j++) {
                if (r.get(i, j) > 0) {
                    Nt = FastMath.max(Nt, 1.0 / r.get(i, j));
                }
            }
        }

        Matrix beta = new Matrix(1, R);
        for (int j = 0; j < R; j++) {
            beta.set(0, j, N.get(0, j) / Nt);
        }

        Matrix gamma = new Matrix(M, R);
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < R; j++) {
                gamma.set(i, j, r.get(i, j) * Nt);
            }
        }

        Matrix alpha = new Matrix(1, M);
        for (int i = 0; i < M; i++) {
            double sum = 0.0;
            for (int j = 0; j < R; j++) {
                sum += N.get(j) * r.get(i, j);
            }
            alpha.set(0, i, 1 - sum);
        }

        Matrix gammatilde = new Matrix(M, R);
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < R; j++) {
                gammatilde.set(i, j, gamma.get(i, j % R) / alpha.get(0, i));
            }
        }

        double minAlpha = Double.MAX_VALUE;
        for (int i = 0; i < M; i++) {
            minAlpha = FastMath.min(minAlpha, alpha.get(0, i));
        }
        if (minAlpha < 0) {
            InputOutput.line_warning("pfqn_panacea", "Model is not in normal usage");
            return new Ret.pfqnNc(Double.NaN, Double.NaN, method);
        }

        double A0 = 1.0;
        double A1 = 0.0;
        for (int j = 0; j < R && terms >= 2; j++) {
            Matrix m = new Matrix(1, R);
            m.set(0, j, 2.0);
            A1 -= beta.get(j) * Pfqn_ca.pfqn_ca(gammatilde, m).G;
        }

        double A2 = 0.0;
        for (int j = 0; j < R && terms >= 3; j++) {
            Matrix m = new Matrix(1, R);
            m.set(0, j, 3.0);
            A2 += 2 * beta.get(j) * Pfqn_ca.pfqn_ca(gammatilde, m).G;

            m.set(0, j, 4.0);
            A2 += 3 * FastMath.pow(beta.get(j), 2) * Pfqn_ca.pfqn_ca(gammatilde, m).G;

            for (int k = 0; k < R; k++) {
                if (k == j) continue;
                m.zero();
                m.set(0, j, 2.0);
                m.set(0, k, 2.0);
                A2 = A2 + 0.5 * beta.get(j) * beta.get(k) * Pfqn_ca.pfqn_ca(gammatilde, m).G;
            }
        }

        double[] I = new double[FastMath.max(3, terms)];
        I[0] = A0;
        I[1] = A1 / Nt;
        I[2] = A2 / (Nt * Nt);
        if (terms >= 4) {
            // orders 3.. by the general recursion; orders 0..2 stay explicit above
            List<List<double[]>> series = panaceaSeries(R, terms - 1);
            for (int n = 3; n < terms; n++) {
                double An = 0.0;
                for (double[] row : series.get(n)) {
                    double w = row[0];
                    Matrix m = new Matrix(1, R);
                    for (int j = 0; j < R; j++) {
                        w *= FastMath.pow(beta.get(j), row[1 + j]);
                        m.set(0, j, row[1 + R + j]);
                    }
                    An += w * Pfqn_ca.pfqn_ca(gammatilde, m).G;
                }
                I[n] = An / FastMath.pow(Nt, n);
            }
        }
        double sumI = 0.0;
        for (int n = 0; n < FastMath.min(terms, I.length); n++) sumI += I[n];

        Matrix tmp1 = Zlocal.sumCols();
        for (int i = 0; i < tmp1.length(); i++) {
            tmp1.set(i, N.get(i) * FastMath.log(tmp1.get(i)));
        }
        lG = -Matrix.factln(N).elementSum() + tmp1.elementSum();
        lG += FastMath.log(sumI);
        for (int s = 0; s < M; s++) {
            lG -= FastMath.log(alpha.get(0, s));
        }
        G = FastMath.exp(lG);

        if (!Double.isFinite(lG)) {
            G = Double.NaN;
            lG = Double.NaN;
        }
        return new Ret.pfqnNc(G, lG, method);
    }
}
