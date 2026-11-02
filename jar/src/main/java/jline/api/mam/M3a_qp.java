/**
 * @file Strictly convex quadratic programming for the M3A marking fitters
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import java.util.ArrayList;
import java.util.List;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.LUDecomposition;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.RealVector;

/**
 * Exact solver for the strictly convex quadratic programs of the M3A fitters,
 * the counterpart of {@code matlab/lib/m3a/lib/thirdparty/QP/QP.m}:
 *
 * <pre>
 *   min 0.5 x'Hx + f'x   s.t.  Ai x &lt;= bi,  Ae x = be,  lb &lt;= x &lt;= ub
 * </pre>
 *
 * <p>MATLAB solves these with the Goldfarb-Idnani dual active-set method, which
 * terminates at the exact optimum. This is the same method: start from the
 * unconstrained minimizer, add the equalities, then repeatedly add the most
 * violated inequality, dropping any active inequality whose multiplier would turn
 * negative. Each step recomputes the primal and dual directions from the KKT
 * system of the current active set, which is affordable because the M3A programs
 * have at most a few dozen variables. Because the program is strictly convex its
 * optimum is unique, so the answer agrees with MATLAB's to rounding; an iterative
 * solver such as OSQP stops at its own tolerance instead, and that is what made
 * the JAR fitters disagree with MATLAB in the fourth digit.
 *
 * <p>Linearly dependent equality rows are allowed as long as they are consistent
 * (the M3A marking programs pass two proportional rows), mirroring the
 * 'Rank deficient Feasible Equality Constraints' outcome of MATLAB's ReduceQP.
 */
public final class M3a_qp {
    private M3a_qp() {}

    private static final double DEP_TOL = 1e-12;
    private static final double FEAS_TOL = 1e-12;

    /**
     * Solves the program. Any of Ai/bi, Ae/be, lb, ub may be null.
     *
     * @return the solution; {@link QPResult#success} is false when the program is infeasible
     */
    public static QPResult qp(double[][] H, double[] f, double[][] Ai, double[] bi,
                              double[][] Ae, double[] be, double[] lb, double[] ub) {
        int n = f.length;
        // Constraints in the form n'x >= r (inequality) or n'x = r (equality).
        List<double[]> normals = new ArrayList<double[]>();
        List<Double> rhs = new ArrayList<Double>();
        List<Boolean> isEq = new ArrayList<Boolean>();
        if (Ae != null) {
            for (int i = 0; i < Ae.length; i++) {
                normals.add(Ae[i].clone());
                rhs.add(be[i]);
                isEq.add(Boolean.TRUE);
            }
        }
        if (Ai != null) {
            for (int i = 0; i < Ai.length; i++) {
                double[] a = new double[n];
                for (int j = 0; j < n; j++) a[j] = -Ai[i][j];
                normals.add(a);
                rhs.add(-bi[i]);
                isEq.add(Boolean.FALSE);
            }
        }
        // Bounds are appended as QP.m does: upper bounds first, then lower bounds.
        if (ub != null) {
            for (int j = 0; j < n; j++) {
                if (Double.isInfinite(ub[j])) continue;
                double[] a = new double[n];
                a[j] = -1.0;
                normals.add(a);
                rhs.add(-ub[j]);
                isEq.add(Boolean.FALSE);
            }
        }
        if (lb != null) {
            for (int j = 0; j < n; j++) {
                if (Double.isInfinite(lb[j])) continue;
                double[] a = new double[n];
                a[j] = 1.0;
                normals.add(a);
                rhs.add(lb[j]);
                isEq.add(Boolean.FALSE);
            }
        }
        int m = normals.size();

        RealMatrix Hm = new Array2DRowRealMatrix(H, true);
        RealMatrix Hinv = new LUDecomposition(Hm).getSolver().getInverse();
        double[] x = Hinv.operate(new ArrayRealVector(f)).mapMultiply(-1.0).toArray();

        List<Integer> active = new ArrayList<Integer>();
        List<Double> u = new ArrayList<Double>();

        // equalities first, by full steps (they are never dropped)
        for (int i = 0; i < m; i++) {
            if (!isEq.get(i)) continue;
            double[] np = normals.get(i);
            double s = dot(np, x) - rhs.get(i);
            Directions d = directions(Hinv, normals, active, np);
            double ztn = dot(d.z, np);
            double ref = dot(np, Hinv.operate(np));
            if (ztn <= DEP_TOL * ref) {
                // dependent on the rows already active: consistent or infeasible
                if (Math.abs(s) > 1e-9 * Math.max(1.0, Math.abs(rhs.get(i)))) {
                    return new QPResult(x, objective(H, f, x), false);
                }
                continue;
            }
            double t = -s / ztn;
            for (int j = 0; j < n; j++) x[j] += t * d.z[j];
            for (int a = 0; a < active.size(); a++) u.set(a, u.get(a) - t * d.r[a]);
            active.add(i);
            u.add(t);
        }

        int maxIter = 10 * (n + m) + 100;
        for (int iter = 0; iter < maxIter; iter++) {
            // most violated inactive inequality
            int p = -1;
            double worst = 0.0;
            for (int i = 0; i < m; i++) {
                if (isEq.get(i) || active.contains(i)) continue;
                double[] ni = normals.get(i);
                double s = dot(ni, x) - rhs.get(i);
                double scale = Math.max(1.0, Math.max(Math.abs(rhs.get(i)), norm(ni) * norm(x)));
                if (s < -FEAS_TOL * scale && s < worst) {
                    worst = s;
                    p = i;
                }
            }
            if (p < 0) {
                return new QPResult(x, objective(H, f, x), true);
            }
            double[] np = normals.get(p);
            double up = 0.0;
            boolean added = false;
            for (int inner = 0; inner < maxIter && !added; inner++) {
                double s = dot(np, x) - rhs.get(p);
                Directions d = directions(Hinv, normals, active, np);
                double ztn = dot(d.z, np);
                double ref = dot(np, Hinv.operate(np));
                boolean dependent = ztn <= DEP_TOL * ref;
                // partial step: largest step keeping the active inequality multipliers >= 0
                double t1 = Double.POSITIVE_INFINITY;
                int drop = -1;
                for (int a = 0; a < active.size(); a++) {
                    if (isEq.get(active.get(a))) continue;
                    if (d.r[a] > 0) {
                        double ratio = u.get(a) / d.r[a];
                        if (ratio < t1) {
                            t1 = ratio;
                            drop = a;
                        }
                    }
                }
                double t2 = dependent ? Double.POSITIVE_INFINITY : -s / ztn;
                double t = Math.min(t1, t2);
                if (Double.isInfinite(t)) {
                    return new QPResult(x, objective(H, f, x), false);
                }
                if (dependent) {
                    // dual step only
                    for (int a = 0; a < active.size(); a++) u.set(a, u.get(a) - t * d.r[a]);
                    up += t;
                    active.remove(drop);
                    u.remove(drop);
                    continue;
                }
                for (int j = 0; j < n; j++) x[j] += t * d.z[j];
                for (int a = 0; a < active.size(); a++) u.set(a, u.get(a) - t * d.r[a]);
                up += t;
                if (t2 <= t1) {
                    active.add(p);
                    u.add(up);
                    added = true;
                } else {
                    active.remove(drop);
                    u.remove(drop);
                }
            }
            if (!added) {
                return new QPResult(x, objective(H, f, x), false);
            }
        }
        return new QPResult(x, objective(H, f, x), false);
    }

    private static final class Directions {
        final double[] z;
        final double[] r;

        Directions(double[] z, double[] r) {
            this.z = z;
            this.r = r;
        }
    }

    /**
     * Primal step z = (Hinv - Hinv N (N'Hinv N)^-1 N'Hinv) np and dual step
     * r = (N'Hinv N)^-1 N'Hinv np, with N the active normals.
     */
    private static Directions directions(RealMatrix Hinv, List<double[]> normals, List<Integer> active,
                                         double[] np) {
        int n = np.length;
        int q = active.size();
        RealVector hn = Hinv.operate(new ArrayRealVector(np));
        if (q == 0) {
            return new Directions(hn.toArray(), new double[0]);
        }
        RealMatrix N = new Array2DRowRealMatrix(n, q);
        for (int a = 0; a < q; a++) N.setColumn(a, normals.get(active.get(a)));
        RealMatrix HN = Hinv.multiply(N);
        RealMatrix M = N.transpose().multiply(HN);
        RealVector rhsv = N.transpose().operate(hn);
        double[] r = new LUDecomposition(M).getSolver().solve(rhsv).toArray();
        RealVector z = hn.subtract(HN.operate(new ArrayRealVector(r)));
        return new Directions(z.toArray(), r);
    }

    private static double dot(double[] a, double[] b) {
        double s = 0.0;
        for (int i = 0; i < a.length; i++) s += a[i] * b[i];
        return s;
    }

    private static double norm(double[] a) {
        return Math.sqrt(dot(a, a));
    }

    private static double objective(double[][] H, double[] f, double[] x) {
        double v = 0.0;
        for (int i = 0; i < x.length; i++) {
            v += f[i] * x[i];
            for (int j = 0; j < x.length; j++) v += 0.5 * x[i] * H[i][j] * x[j];
        }
        return v;
    }
}
