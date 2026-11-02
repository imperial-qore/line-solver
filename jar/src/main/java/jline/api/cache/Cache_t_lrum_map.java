/**
 * @file Characteristic times for LRU(m) caches under MAP request streams
 *
 * TTL approximation of LRU(m) with per-item Markovian arrival processes
 * (Gast and Van Houdt, Performance Evaluation 2017, Section 3.1.2). Each
 * item is modeled by an embedded Markov chain over (list, phase) states;
 * the level probability vectors obey pi_l = pi_0 prod_s R_s with the
 * R-recursions of eqs. (6)-(7), and pi_0 is the left Perron vector of
 * R_1 e^{D0 T_1} (level-0 balance). The characteristic times T_1..T_h are
 * fixed so that the expected occupancy of each list equals its capacity.
 *
 * @since LINE 3.0
 */
package jline.api.cache;

import org.apache.commons.math3.fitting.leastsquares.LeastSquaresBuilder;
import org.apache.commons.math3.fitting.leastsquares.LeastSquaresOptimizer;
import org.apache.commons.math3.fitting.leastsquares.LeastSquaresProblem;
import org.apache.commons.math3.fitting.leastsquares.LevenbergMarquardtOptimizer;
import org.apache.commons.math3.fitting.leastsquares.MultivariateJacobianFunction;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.RealVector;
import org.apache.commons.math3.util.Pair;

import jline.util.Maths;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class Cache_t_lrum_map {
    private Cache_t_lrum_map() {}

    /**
     * Characteristic times for one MAP per item, the MATLAB signature
     * {@code t = cache_t_lrum_map(D0c, D1c, m)}: {@code D0c[k]}, {@code D1c[k]}
     * are the (d x d) hidden-transition and arrival matrices of item k.
     */
    public static Matrix cache_t_lrum_map(Matrix[] D0c, Matrix[] D1c, Matrix m) {
        int h = (int) m.length();
        MatrixCell[] D0 = new MatrixCell[D0c.length];
        MatrixCell[] D1 = new MatrixCell[D1c.length];
        for (int k = 0; k < D0c.length; k++) {
            D0[k] = new MatrixCell(h);
            D1[k] = new MatrixCell(h);
            for (int l = 0; l < h; l++) {
                D0[k].set(l, D0c[k]);
                D1[k].set(l, D1c[k]);
            }
        }
        return cache_t_lrum_map(D0, D1, m);
    }

    /**
     * Characteristic times T_1..T_h equating the expected occupancy of each
     * list to its capacity. As MATLAB, the capacity system is ROOT-SOLVED on
     * y = log(T) from y = 0 ({@code fsolve(@capres, zeros(1,h))}, MaxIter 1e4,
     * MaxFunEvals 1e5), here by Levenberg-Marquardt with a finite-difference
     * Jacobian; the residual is driven to zero rather than its norm minimised
     * to a loose tolerance. The per-list cells generalise the MATLAB inputs
     * (one MAP per item): {@code D0[k].get(l)} is the D0 of item k in list l.
     */
    public static Matrix cache_t_lrum_map(final MatrixCell[] D0, final MatrixCell[] D1, final Matrix m) {
        final int n = D0.length;
        final int h = D0[0].size();

        MultivariateJacobianFunction capres = new MultivariateJacobianFunction() {
            @Override
            public Pair<RealVector, RealMatrix> value(RealVector point) {
                double[] y = point.toArray();
                double[] F = capresLog(y, D0, D1, m, n, h);
                double[][] J = new double[h][h];
                for (int j = 0; j < h; j++) {
                    double step = 1e-7 * Math.max(1.0, Math.abs(y[j]));
                    double[] yp = y.clone();
                    yp[j] += step;
                    double[] Fp = capresLog(yp, D0, D1, m, n, h);
                    for (int i = 0; i < h; i++) {
                        J[i][j] = (Fp[i] - F[i]) / step;
                    }
                }
                return new Pair<RealVector, RealMatrix>(new ArrayRealVector(F), new Array2DRowRealMatrix(J));
            }
        };

        LeastSquaresProblem problem = new LeastSquaresBuilder()
                .start(new double[h])            // y = log(T) = 0, i.e. T = 1
                .model(capres)
                .target(new double[h])           // capres(y) = 0
                .lazyEvaluation(false)
                .maxEvaluations(100000)          // MaxFunEvals 1e5
                .maxIterations(10000)            // MaxIter 1e4
                .build();
        LeastSquaresOptimizer.Optimum optimum = new LevenbergMarquardtOptimizer().optimize(problem);
        double[] y = optimum.getPoint().toArray();

        Matrix t = new Matrix(1, h);
        for (int i = 0; i < h; i++) {
            t.set(0, i, Math.exp(y[i]));
        }
        return t;
    }

    /** MATLAB capres: occ(T) - m with T = exp(y). */
    static double[] capresLog(double[] y, MatrixCell[] D0, MatrixCell[] D1, Matrix m, int n, int h) {
        double[] T = new double[h];
        for (int l = 0; l < h; l++) {
            T[l] = Math.exp(y[l]);
        }
        double[] out = new double[h];
        Matrix F;
        try {
            F = lrummapTime(T, D0, D1, m, n, h);
        } catch (jline.io.LineNumericalException e) {
            // where MATLAB's mrdivide returns Inf (I - A singular at an extreme
            // trial T), report a large residual so the trial step is rejected
            java.util.Arrays.fill(out, 1e6);
            return out;
        }
        for (int l = 0; l < h; l++) {
            double v = -F.get(0, l); // occ - m
            out[l] = Double.isFinite(v) ? v : 1e6;
        }
        return out;
    }

    /** Capacity residuals m_l - E[occupancy of list l] for times x. */
    public static Matrix lrummapTime(double[] x, MatrixCell[] D0Matrix, MatrixCell[] D1Matrix,
                                     Matrix m, int n, int h) {
        Matrix F = new Matrix(1, h);
        double[] occ = new double[h];
        for (int k = 0; k < n; k++) {
            LevelStats st = levelStats(x, D0Matrix[k], D1Matrix[k], h);
            for (int l = 0; l < h; l++) {
                occ[l] += st.occupancy[l];
            }
        }
        for (int l = 0; l < h; l++) {
            F.set(0, l, m.get(l) - occ[l]);
        }
        return F;
    }

    /** Per-item level statistics of the embedded (list, phase) chain. */
    static final class LevelStats {
        /** Time-stationary probability of residing in list l (index 0 = out of cache). */
        final double[] prob;
        /** Occupancy contribution of lists 1..h (prob columns 1..h). */
        final double[] occupancy;
        /** Fraction of the item's requests that hit in list l=1..h (index l-1). */
        final double[] hitfrac;

        LevelStats(double[] prob, double[] occupancy, double[] hitfrac) {
            this.prob = prob;
            this.occupancy = occupancy;
            this.hitfrac = hitfrac;
        }
    }

    /**
     * Level statistics for one item with per-list MAP cells (D0c, D1c) and
     * characteristic times x, following eqs. (5)-(9) of the reference.
     */
    static LevelStats levelStats(double[] x, MatrixCell D0c, MatrixCell D1c, int h) {
        int d = D0c.get(0).getNumRows();

        Matrix[] expD0 = new Matrix[h];
        Matrix[] trans = new Matrix[h]; // A_l of the paper, l=1..h at index l-1
        Matrix[] Nh = new Matrix[h];
        for (int l = 0; l < h; l++) {
            Matrix expD0l = Maths.matrixExp(Matrix.scaleMult(D0c.get(l), x[l]));
            expD0[l] = expD0l;
            Matrix iD0 = (Matrix.negative(D0c.get(l))).inv();
            Nh[l] = Matrix.oneMinusMatrix(expD0l).mult(iD0);
            trans[l] = Nh[l].mult(D1c.get(l));
        }
        Matrix A0 = (Matrix.negative(D0c.get(0))).inv().mult(D1c.get(0));
        Matrix N0 = (Matrix.negative(D0c.get(0))).inv();

        // R recursion, eqs. (6)-(7); R[l] holds the paper's R_{l+1}
        Matrix[] R = new Matrix[h];
        for (int l = h - 1; l >= 0; l--) {
            if (l == h - 1) {
                Matrix Aprev = (h == 1) ? A0 : trans[l - 1];
                R[l] = Aprev.mult(Matrix.oneMinusMatrix(trans[l]).inv());
            } else if (l == 0) {
                R[l] = A0.mult(Matrix.oneMinusMatrix(R[l + 1].mult(expD0[l + 1])).inv());
            } else {
                R[l] = trans[l - 1].mult(Matrix.oneMinusMatrix(R[l + 1].mult(expD0[l + 1])).inv());
            }
        }

        // pi_0: left Perron vector of R_1 e^{D0 T_1} (level-0 balance)
        Matrix pi0 = perronLeft(R[0].mult(expD0[0]), d);

        Matrix[] pih = new Matrix[h];
        pih[0] = pi0.mult(R[0]);
        for (int l = 1; l < h; l++) {
            pih[l] = pih[l - 1].mult(R[l]);
        }

        Matrix e = Matrix.ones(d, 1);
        double[] holding = new double[h + 1];
        holding[0] = pi0.mult(N0).mult(e).get(0);
        for (int l = 1; l <= h; l++) {
            holding[l] = pih[l - 1].mult(Nh[l - 1]).mult(e).get(0);
        }
        double denom = 0.0;
        for (int l = 0; l <= h; l++) {
            denom += holding[l];
        }

        double[] prob = new double[h + 1];
        double[] occupancy = new double[h];
        double[] hitfrac = new double[h];
        double lambdaK = mapRate(D0c.get(0), D1c.get(0), d);
        for (int l = 0; l <= h; l++) {
            prob[l] = holding[l] / denom;
        }
        for (int l = 1; l <= h; l++) {
            occupancy[l - 1] = prob[l];
            double hitTput = pih[l - 1].mult(Nh[l - 1]).mult(D1c.get(l - 1)).mult(e).get(0) / denom;
            hitfrac[l - 1] = lambdaK > 0 ? hitTput / lambdaK : 0.0;
        }
        return new LevelStats(prob, occupancy, hitfrac);
    }

    /** Stationary request rate of the item's MAP. */
    static double mapRate(Matrix D0, Matrix D1, int d) {
        // stationary phase vector of the generator D0+D1 via power iteration
        // on the uniformized transition matrix
        Matrix Q = D0.add(1.0, D1);
        double qmax = 0.0;
        for (int i = 0; i < d; i++) {
            qmax = Math.max(qmax, -Q.get(i, i));
        }
        Matrix P = Matrix.eye(d);
        if (qmax > 0) {
            P = P.add(1.0 / (1.1 * qmax), Q);
        }
        Matrix pi = perronLeft(P, d);
        return pi.mult(D1).mult(Matrix.ones(d, 1)).get(0);
    }

    /** Left Perron vector (normalized to sum 1) of a nonnegative matrix. */
    static Matrix perronLeft(Matrix M, int d) {
        Matrix pi = new Matrix(1, d);
        pi.fill(1.0 / d);
        for (int it = 0; it < 5000; it++) {
            Matrix next = pi.mult(M);
            double s = next.elementSum();
            if (s <= 0) {
                return pi;
            }
            next = Matrix.scaleMult(next, 1.0 / s);
            double diff = 0.0;
            for (int i = 0; i < d; i++) {
                diff = Math.max(diff, Math.abs(next.get(i) - pi.get(i)));
            }
            pi = next;
            if (diff < 1e-15) {
                break;
            }
        }
        return pi;
    }
}
