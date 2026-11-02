/**
 * @file Loss Network Analysis via Erlang Fixed Point
 *
 * @since LINE 3.0
 */
package jline.api.lossn;

import org.apache.commons.math3.util.FastMath;

import jline.api.da.Da_fpi;
import jline.io.Ret;
import jline.util.matrix.Matrix;

public final class Lossn_erlangfp {
    private Lossn_erlangfp() {}

    /**
     * Erlang fixed point (reduced-load) approximation for loss networks.
     *
     * <p>Calls on route r arrive as a Poisson stream of rate nu_r with unit mean
     * holding times, under the link constraints sum_r A(j,r) n(j,r) &lt;= C(j).
     * Link j sees route r offered at nu_r thinned by the blocking of r on every
     * OTHER link, and its occupancy is the Kaufman-Roberts distribution (Kaufman
     * 1981, Roberts 1981), so B(j,r) = P(more than C(j)-A(j,r) units busy). Unit
     * requirements reduce this to Kelly's Erlang fixed point; the earlier form fed
     * the multi-unit load to Erlang B, counting a call of size a as one unit. A
     * fractional row is first scaled to integers by the least common denominator
     * of A(j,:) and C(j), which leaves the admissible set unchanged.
     *
     * @param nuVec offered load of route r (1xR)
     * @param Amat  capacity requirement of link j for route r (JxR)
     * @param cVec  capacity of link j (Jx1)
     * @return QLen and Loss per route, the (JxR) blocking of route r on link j, and the sweep count
     */
    public static Ret.lossnErlangFP lossn_erlangfp(Matrix nuVec, Matrix Amat, Matrix cVec) {
        final double[] nu = nuVec.toArray1D();
        final double[][] A = Amat.toArray2D();
        final double[] c = cVec.toArray1D();
        final int R = nu.length;
        final int J = c.length;

        // Integer rows: multiply row j by the lcm of the rat(x, 1e-12) denominators of A(j,:) and C(j)
        final long[][] Aint = new long[J][R];
        final long[] Cint = new long[J];
        for (int j = 0; j < J; j++) {
            long m = 1;
            for (int r = 0; r <= R; r++) {
                long d = ratDen(r < R ? A[j][r] : c[j], 1e-12);
                m = m / gcd(m, d) * d;
            }
            for (int r = 0; r < R; r++) {
                Aint[j][r] = FastMath.round(m * A[j][r]);
            }
            Cint[j] = (long) FastMath.floor(m * c[j] + 1e-9);
        }

        Da_fpi.Options<double[][]> fpopts = new Da_fpi.Options<double[][]>(
                10000, 1e-10, new Da_fpi.Norm<double[][]>() {
            @Override
            public double eval(double[][] xnew, double[][] xref) {
                double d = 0.0;
                for (int j = 0; j < xnew.length; j++) {
                    for (int r = 0; r < xnew[j].length; r++) {
                        d = FastMath.max(d, FastMath.abs(xnew[j][r] - xref[j][r]));
                    }
                }
                return d;
            }
        });
        fpopts.nanstop = true;
        Da_fpi.Result<double[][]> fpres = Da_fpi.run(new Da_fpi.Sweep<double[][]>() {
            @Override
            public Da_fpi.SweepResult<double[][]> sweep(double[][] B, int it) {
                double[][] Bnew = new double[J][];
                for (int j = 0; j < J; j++) {
                    double[] rho = nu.clone();
                    for (int r = 0; r < R; r++) {
                        for (int i = 0; i < J; i++) {
                            if (i != j && Aint[i][r] > 0) {
                                rho[r] *= (1 - B[i][r]);
                            }
                        }
                    }
                    Bnew[j] = kaufmanRobertsBlocking(rho, Aint[j], Cint[j]);
                }
                return new Da_fpi.SweepResult<double[][]>(Bnew, B);
            }
        }, new double[J][R], fpopts);
        double[][] E = fpres.x;
        int niter = fpres.it;

        double[] QLen = new double[R];
        double[] Loss = new double[R];
        for (int r = 0; r < R; r++) {
            double pass = 1.0;
            for (int j = 0; j < J; j++) {
                pass *= (1 - E[j][r]);
            }
            QLen[r] = nu[r] * pass;
            Loss[r] = 1.0 - pass;   // blocking = 1 - carried/offered
        }

        return new Ret.lossnErlangFP(new Matrix(QLen), new Matrix(Loss), new Matrix(E), niter);
    }

    /**
     * Per-route blocking on one link of capacity c, route r asking a[r] units at
     * offered load rho[r]: n q(n) = sum_r a_r rho_r q(n - a_r), normalized, and
     * b_r = sum of q(n) over n &gt; c - a_r.
     */
    private static double[] kaufmanRobertsBlocking(double[] rho, long[] a, long c) {
        int R = rho.length;
        double[] q = new double[(int) c + 1];
        q[0] = 1.0;
        for (int n = 1; n <= c; n++) {
            double s = 0.0;
            for (int r = 0; r < R; r++) {
                if (a[r] > 0 && n - a[r] >= 0) {
                    s += a[r] * rho[r] * q[(int) (n - a[r])];
                }
            }
            q[n] = s / n;
            if (q[n] > 1e250) {
                double scale = q[n];
                for (int k = 0; k <= n; k++) {
                    q[k] /= scale;   // rescale; only the normalized distribution is used
                }
            }
        }
        double tot = 0.0;
        for (int n = 0; n <= c; n++) {
            tot += q[n];
        }
        double[] b = new double[R];
        for (int r = 0; r < R; r++) {
            if (a[r] > 0) {
                for (long n = FastMath.max(0, c - a[r] + 1); n <= c; n++) {
                    b[r] += q[(int) n] / tot;
                }
            }
        }
        return b;
    }

    /**
     * Denominator of MATLAB's rat(x, tol): the nearest-integer continued fraction
     * of x is extended until |x - n/d| &lt; tol.
     */
    private static long ratDen(double x, double tol) {
        if (Double.isNaN(x) || Double.isInfinite(x)) {
            throw new IllegalArgumentException("lossn_erlangfp: non-finite capacity requirement or capacity");
        }
        long c11 = 1, c12 = 0, c21 = 0, c22 = 1;
        double y = x;
        while (true) {
            double d = FastMath.rint(y);
            if (FastMath.abs(y) < Long.MAX_VALUE && FastMath.abs(y - d) == 0.5) {
                d = (y < 0) ? FastMath.floor(y) : FastMath.ceil(y);   // MATLAB round: half away from zero
            }
            y = y - d;
            long di = (long) d;
            long n11 = c11 * di + c12, n21 = c21 * di + c22;
            c12 = c11; c22 = c21; c11 = n11; c21 = n21;
            if (x == 0 || FastMath.abs(x - (double) c11 / c21) < tol || y == 0) {
                break;
            }
            y = 1.0 / y;
        }
        return FastMath.abs(c21);
    }

    private static long gcd(long a, long b) {
        while (b != 0) {
            long t = a % b;
            a = b;
            b = t;
        }
        return FastMath.abs(a);
    }
}
