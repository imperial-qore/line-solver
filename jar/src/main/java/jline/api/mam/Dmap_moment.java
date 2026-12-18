/**
 * Moment computation for discrete-time MAPs.
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import jline.io.ErrorId;
import jline.io.LineInputException;
public final class Dmap_moment {
    private Dmap_moment() {}

    /**
     * Computes the k-th raw moment of the inter-arrival time of a discrete MAP,
     * for any order k &gt;= 1.
     *
     * With A = (I-D0)^{-1} and A*D1*e = e, the rising factorial moments are
     * E[X(X+1)...(X+k-1)] = k! * pi * A^k * e, and the raw moments follow from
     * x^n = sum_k (-1)^(n-k) * S(n,k) * x(x+1)...(x+k-1), where S(n,k) are the
     * Stirling numbers of the second kind. For the first orders this gives
     *
     *   E[T]   = pi * (I-D0)^{-1} * e
     *   E[T^2] = 2*pi*(I-D0)^{-2}*e - E[T]
     *   E[T^3] = 6*pi*(I-D0)^{-3}*e - 6*pi*(I-D0)^{-2}*e + E[T]
     *
     * Port of MATLAB kpctoolbox dmap_moment.m.
     */
    public static double dmap_moment(Matrix D0, Matrix D1, int order) {
        if (order < 1) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "dmap_moment: moment orders must be positive integers, got " + order);
        }
        int n = D0.getNumRows();
        Matrix I = Matrix.eye(n);
        Matrix ImD0inv = I.add(-1.0, D0).inv();
        Matrix e = Matrix.ones(n, 1);
        Matrix pi = Dmap_pie.dmap_pie(D0, D1);

        // Stirling numbers of the second kind S(order, k), k = 1..order (index k-1)
        double[] stirling = new double[order];
        stirling[0] = 1.0;
        for (int m = 2; m <= order; m++) {
            for (int k = m; k >= 2; k--) {
                stirling[k - 1] = k * stirling[k - 1] + stirling[k - 2];
            }
        }

        Matrix v = pi;
        double moment = 0.0;
        double kfact = 1.0;
        for (int k = 1; k <= order; k++) {
            v = v.mult(ImD0inv);
            kfact *= k;
            double sign = ((order - k) % 2 == 0) ? 1.0 : -1.0;
            moment += sign * stirling[k - 1] * kfact * v.mult(e).toDouble();
        }
        return moment;
    }

    public static double dmap_moment(MatrixCell DMAP, int order) {
        return dmap_moment(DMAP.get(0), DMAP.get(1), order);
    }
}
