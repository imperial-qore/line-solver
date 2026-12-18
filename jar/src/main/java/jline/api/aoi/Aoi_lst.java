/**
 * @file Laplace-Stieltjes Transform functions for AoI analysis
 *
 * @since LINE 3.0
 */
package jline.api.aoi;

import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.complex.ComplexField;
import org.apache.commons.math3.linear.Array2DRowFieldMatrix;
import org.apache.commons.math3.linear.ArrayFieldVector;
import org.apache.commons.math3.linear.FieldLUDecomposition;
import org.apache.commons.math3.linear.FieldMatrix;
import org.apache.commons.math3.linear.FieldVector;

import jline.util.matrix.Matrix;

public final class Aoi_lst {
    private Aoi_lst() {}

    /**
     * LST for exponential distribution: H*(s) = mu / (mu + s)
     */
    public static LstFunction aoi_lst_exp(final double mu) {
        if (mu <= 0) {
            throw new IllegalArgumentException("Rate mu must be positive");
        }
        return new LstFunction() {
            @Override
            public double evaluate(double s) {
                return mu / (mu + s);
            }

            @Override
            public Complex evaluate(Complex s) {
                return new Complex(mu).divide(s.add(mu));
            }
        };
    }

    /**
     * LST for deterministic (constant) distribution: H*(s) = exp(-s * d)
     */
    public static LstFunction aoi_lst_det(final double d) {
        if (d <= 0) {
            throw new IllegalArgumentException("Constant d must be positive");
        }
        return new LstFunction() {
            @Override
            public double evaluate(double s) {
                return Math.exp(-s * d);
            }

            @Override
            public Complex evaluate(Complex s) {
                return s.multiply(-d).exp();
            }
        };
    }

    /**
     * LST for Erlang-k distribution: H*(s) = (mu / (mu + s))^k
     */
    public static LstFunction aoi_lst_erlang(final int k, final double mu) {
        if (k < 1) {
            throw new IllegalArgumentException("Shape k must be a positive integer");
        }
        if (mu <= 0) {
            throw new IllegalArgumentException("Rate mu must be positive");
        }
        return new LstFunction() {
            @Override
            public double evaluate(double s) {
                return Math.pow(mu / (mu + s), (double) k);
            }

            @Override
            public Complex evaluate(Complex s) {
                Complex base = new Complex(mu).divide(s.add(mu));
                Complex out = Complex.ONE;
                for (int i = 0; i < k; i++) {
                    out = out.multiply(base);
                }
                return out;
            }
        };
    }

    /**
     * LST for phase-type distribution: H*(s) = alpha * (s*I - T)^{-1} * (-T * e)
     */
    public static LstFunction aoi_lst_ph(final Matrix alpha, final Matrix T) {
        final int n = alpha.getNumCols();
        if (T.getNumRows() != n || T.getNumCols() != n) {
            throw new IllegalArgumentException("T must be " + n + " x " + n + " to match alpha");
        }
        Matrix ones = Matrix.ones(n, 1);
        final Matrix exitRates = T.mult(ones).scale(-1.0);

        return new LstFunction() {
            @Override
            public double evaluate(double s) {
                Matrix sIminusT = Matrix.eye(n).scale(s).sub(T);
                Matrix x = new Matrix(n, 1);
                Matrix.solveSafe(sIminusT, exitRates, x);
                return alpha.mult(x).get(0, 0);
            }

            @Override
            public Complex evaluate(Complex s) {
                // alpha * (s I - T)^{-1} * (-T e) over the complex field
                Complex[][] a = new Complex[n][n];
                Complex[] b = new Complex[n];
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < n; j++) {
                        Complex v = new Complex(-T.get(i, j));
                        a[i][j] = (i == j) ? v.add(s) : v;
                    }
                    b[i] = new Complex(exitRates.get(i, 0));
                }
                FieldMatrix<Complex> A = new Array2DRowFieldMatrix<Complex>(ComplexField.getInstance(), a);
                FieldVector<Complex> x = new FieldLUDecomposition<Complex>(A).getSolver()
                        .solve(new ArrayFieldVector<Complex>(ComplexField.getInstance(), b));
                Complex val = Complex.ZERO;
                for (int i = 0; i < n; i++) {
                    val = val.add(x.getEntry(i).multiply(alpha.get(0, i)));
                }
                return val;
            }
        };
    }
}
