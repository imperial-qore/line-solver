/**
 * Markovian Arrival MAP with Marked arrivals two-state two-class fitting
 *
 * Fits MAMAP(2,2) processes for two-class systems from the class probabilities, a
 * forward (F+S) or backward (B+S) moment and the class transition probabilities sigma.
 *
 * Port of m3a mamap22_fit_fs_multiclass.m, mamap22_fit_bs_multiclass.m and the
 * mamap22_fit_gamma_{fs,bs}[_mmap|_trace].m wrappers, following the native Python
 * (line_solver.lib.m3a.mamap22) and C++ (line/api/mam/mamap22_fit_{fs,bs}.h) twins.
 * Each fitter inverts the closed-form moment system of the canonical acyclic form
 * (the coefficient tables of {@link Mamap2m_coefficients}) behind the reference's
 * ladder of degenerate branches.
 *
 * An INFEASIBLE closed form is repaired as the reference does, by the nonconvex
 * bilinear program (trivial marking against the best fit with the moment left and right
 * of the map mean), solved EXACTLY as MATLAB `mamap22_bilinear_repair` does (the
 * reference handed it to YALMIP's bmibnb until 2026-11-29):
 * for a fixed moment the program is a convex quadratic in the free marking, so its
 * global optimum lies among finitely many candidates (roots of polynomials of degree
 * at most 3), all of which are enumerated, as in the Python twin. The
 * gamma &lt; 0 degeneracy arms, which the reference used to state as YALMIP programs but whose
 * feasible set is an interval with a one-variable convex objective, are solved exactly
 * by projection, as in the Python and C++ twins.
 */
package jline.api.mam;

import java.util.ArrayList;
import java.util.List;

import jline.api.trace.Mtrace_backward_moment;
import jline.api.trace.Mtrace_forward_moment;
import jline.api.trace.Mtrace_pc;
import jline.api.trace.Mtrace_sigma;
import jline.api.trace.Trace_var;
import jline.io.ErrorId;
import jline.io.InputOutput;
import jline.io.LineInputException;
import jline.io.LineNumericalException;
import jline.util.Pair;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class Mamap22_fit_multiclass {

    private static final double DEGENTOL = 1e-6;
    private static final double DENUMTOL = 1e-12;
    /** The reference's own asymmetry: 1e-3 for F+S, 1e-4 for B+S. */
    private static final double FEASTOL_FS = 1e-3;
    private static final double FEASTOL_BS = 1e-4;

    private Mamap22_fit_multiclass() {
    }

    /** The fitted MMAP together with what it achieves on the two statistics fitted. */
    private static final class Fit {
        MatrixCell mmap;
        Matrix fX;    // achieved first-order forward (F+S) or backward (B+S) moments, one row per class
        Matrix fS;    // achieved class transition probabilities
    }

    // ------------------------------------------------------------------
    // public entry points
    // ------------------------------------------------------------------

    public static MatrixCell mamap22_fit_fs_multiclass(MatrixCell amap, Matrix P, Matrix F, Matrix S) {
        return mamap22_fit_fs_multiclass(amap, P, F, S, null, new double[]{1.0, 1.0});
    }

    /**
     * Marks a canonical AMAP(2) on its forward moment and the class transition probabilities.
     *
     * @param amap    underlying AMAP(2) in canonical acyclic form
     * @param P       the two class probabilities
     * @param F       the two target forward moments
     * @param S       target class transition matrix (only S(0,0) enters)
     * @param options unused, kept for signature compatibility
     * @param weights (forward, sigma) weights; null means (1,1)
     */
    public static MatrixCell mamap22_fit_fs_multiclass(MatrixCell amap, Matrix P, Matrix F, Matrix S,
                                                        Object options, double[] weights) {
        return fitFs(amap, P, F, S, null, weights).mmap;
    }

    public static MatrixCell mamap22_fit_bs_multiclass(MatrixCell amap, Matrix P, Matrix B, Matrix S) {
        return mamap22_fit_bs_multiclass(amap, P, B, S, null, new double[]{1.0, 1.0});
    }

    /**
     * Marks a canonical AMAP(2) on its backward moment and the class transition probabilities.
     *
     * @param amap    underlying AMAP(2) in canonical acyclic form
     * @param P       the two class probabilities
     * @param B       the two target backward moments
     * @param S       target class transition matrix (only S(0,0) enters)
     * @param options unused, kept for signature compatibility
     * @param weights (backward, sigma) weights; null means (1,1)
     */
    public static MatrixCell mamap22_fit_bs_multiclass(MatrixCell amap, Matrix P, Matrix B, Matrix S,
                                                        Object options, double[] weights) {
        return fitBs(amap, P, B, S, null, weights).mmap;
    }

    // ------------------------------------------------------------------
    // shared helpers
    // ------------------------------------------------------------------

    private static LineInputException inputError(String who, String msg) {
        return new LineInputException(ErrorId.input("Mamap22"), who + ": " + msg);
    }

    private static double[] vec(Matrix v) {
        int n = (v.getNumRows() == 1) ? v.getNumCols() : v.getNumRows();
        double[] out = new double[n];
        for (int i = 0; i < n; i++) {
            out[i] = (v.getNumRows() == 1) ? v.get(0, i) : v.get(i, 0);
        }
        return out;
    }

    private static Matrix column(double[] v) {
        Matrix m = Matrix.zeros(v.length, 1);
        for (int i = 0; i < v.length; i++) {
            m.set(i, 0, v[i]);
        }
        return m;
    }

    /** 1 when D1(1,2) = 0, 2 when D1(1,1) = 0, else the map is not a canonical acyclic form. */
    private static int canonicalForm(MatrixCell amap, String who) {
        Matrix D0 = amap.get(0);
        Matrix D1 = amap.get(1);
        if (D0.getNumRows() != 2) {
            throw inputError(who, "the underlying MAP must be second order");
        }
        if (D0.get(1, 0) != 0.0) {
            throw inputError(who, "the underlying MAP must be acyclic");
        }
        if (D1.get(0, 1) == 0.0) {
            return 1;
        } else if (D1.get(0, 0) == 0.0) {
            return 2;
        }
        throw inputError(who, "the underlying MAP must be in canonical acyclic form");
    }

    private static boolean feasible(double q, double tol) {
        return q >= -tol && q <= 1.0 + tol;
    }

    /** MATLAB's fix(): a fraction already feasible within the tolerance, restricted to [0,1]. */
    private static double clip01(double q) {
        if (q < 0.0) {
            return 0.0;
        }
        if (q > 1.0) {
            return 1.0;
        }
        return q;
    }

    /** The AMAP(2) of the given form rebuilt from its (h1, h2, r1, r2) parameters, normalized. */
    private static MatrixCell rebuild(int form, double h1, double h2, double r1, double r2) {
        Matrix D0 = Matrix.zeros(2, 2);
        Matrix D1 = Matrix.zeros(2, 2);
        D0.set(0, 0, -1.0 / h1);
        D0.set(0, 1, r1 / h1);
        D0.set(1, 1, -1.0 / h2);
        if (form == 1) {
            D1.set(0, 0, (1.0 - r1) / h1);
        } else {
            D1.set(0, 1, (1.0 - r1) / h1);
        }
        D1.set(1, 0, r2 / h2);
        D1.set(1, 1, (1.0 - r2) / h2);
        return Map_normalize.map_normalize(D0, D1);
    }

    private static MatrixCell newMmap(MatrixCell map) {
        MatrixCell mmap = new MatrixCell(4);
        mmap.set(0, map.get(0).copy());
        mmap.set(1, map.get(1).copy());
        mmap.set(2, Matrix.zeros(2, 2));
        mmap.set(3, Matrix.zeros(2, 2));
        return mmap;
    }

    /**
     * Splits the visible transitions of D1 between the two classes with fractions q1, q2, q3.
     * As in the reference (adjust = 1), fractions that are still infeasible after the branch's
     * repair raise; fractions feasible within the tolerance are then restricted to [0,1].
     */
    private static void mark(MatrixCell mmap, int form, double q1, double q2, double q3,
                             double tol, String who) {
        if (!(feasible(q1, tol) && feasible(q2, tol) && feasible(q3, tol))) {
            throw new LineNumericalException(ErrorId.numerical("Infeasible"), who
                    + ": feasibility could not be restored: q1 = " + q1 + ", q2 = " + q2 + ", q3 = " + q3);
        }
        q1 = clip01(q1);
        q2 = clip01(q2);
        q3 = clip01(q3);
        Matrix D1 = mmap.get(1);
        Matrix C1 = mmap.get(2);
        Matrix C2 = mmap.get(3);
        int c1 = (form == 1) ? 0 : 1;   // column of the first visible transition of phase 1
        C1.set(0, c1, D1.get(0, c1) * q1);
        C2.set(0, c1, D1.get(0, c1) * (1.0 - q1));
        C1.set(1, 0, D1.get(1, 0) * q2);
        C2.set(1, 0, D1.get(1, 0) * (1.0 - q2));
        C1.set(1, 1, D1.get(1, 1) * q3);
        C2.set(1, 1, D1.get(1, 1) * (1.0 - q3));
    }

    private static Fit achieved(MatrixCell mmap, boolean forward) {
        Fit f = new Fit();
        f.mmap = mmap;
        Matrix one = Matrix.singleton(1.0);
        f.fX = forward ? Mmap_forward_moment.mmap_forward_moment(mmap, one)
                       : Mmap_backward_moment.mmap_backward_moment(mmap, one);
        f.fS = Mmap_sigma.mmap_sigma(mmap);
        return f;
    }

    /**
     * Interval of x on which every (coef*x + off) lies in [0,1], intersected with [1e-6, 1e6];
     * returned as {lo, hi}.
     */
    private static double[] interval(double[] coefs, double[] offs) {
        double lo = 1e-6;
        double hi = 1e6;
        for (int i = 0; i < coefs.length; i++) {
            if (Math.abs(coefs[i]) < DENUMTOL) {
                continue;
            }
            double a = -offs[i] / coefs[i];
            double b = (1.0 - offs[i]) / coefs[i];
            lo = Math.max(lo, Math.min(a, b));
            hi = Math.min(hi, Math.max(a, b));
        }
        return new double[]{lo, hi};
    }

    private static double clamp(double x, double lo, double hi) {
        if (x < lo) {
            return lo;
        }
        if (x > hi) {
            return hi;
        }
        return x;
    }

    // ------------------------------------------------------------------
    // exact repair of an infeasible closed form (the reference's bmibnb program)
    // ------------------------------------------------------------------

    /**
     * The closed-form inverse written as q_free * (d0 + d1 x) = n2 x^2 + n1 x + n0 + c s, with the
     * two other markings affine in (x, q_free): q_i = alpha[i] + beta[i] x + gamma[i] q_free. Here x
     * is the moment (F1 or B1) and s the sigma entry S11.
     */
    private static final class InverseCoef {
        final double[] alpha;
        final double[] beta;
        final double[] gamma;
        final double d0;
        final double d1;
        final double n0;
        final double n1;
        final double n2;
        final double c;

        InverseCoef(double[] alpha, double[] beta, double[] gamma, double d0, double d1,
                    double n0, double n1, double n2, double c) {
            this.alpha = alpha;
            this.beta = beta;
            this.gamma = gamma;
            this.d0 = d0;
            this.d1 = d1;
            this.n0 = n0;
            this.n1 = n1;
            this.n2 = n2;
            this.c = c;
        }
    }

    /** The closed-form inverse evaluated at a moment x and sigma entry s, returning (q1, q2, q3). */
    private interface ClosedForm {
        double[] at(double x, double s);
    }

    /** Optimum of one side of the hybrid repair; feasible is false when the side is empty. */
    private static final class RepairSide {
        boolean feasible;
        double obj = Double.NaN;
        double x = Double.NaN;
        double s = Double.NaN;
    }

    /**
     * Real roots of c[0] + c[1] x + c[2] x^2 + c[3] x^3 (degree at most 3). Leading coefficients
     * negligible against the largest are dropped, so a cubic that is numerically a quadratic is
     * solved as one. The cubic is solved by Cardano/Viete and every root is then polished by two
     * Newton steps. The zero polynomial has no roots.
     */
    private static double[] realRoots(double[] coeffs) {
        double[] c = new double[4];
        for (int i = 0; i < coeffs.length && i < 4; i++) {
            c[i] = coeffs[i];
        }
        double scale = 0.0;
        for (int i = 0; i < 4; i++) {
            scale = Math.max(scale, Math.abs(c[i]));
        }
        if (scale == 0.0) {
            return new double[0];
        }
        int d = 3;
        while (d > 0 && Math.abs(c[d]) <= 1e-14 * scale) {
            d--;
        }
        if (d == 0) {
            return new double[0];
        }
        double[] roots;
        if (d == 1) {
            roots = new double[]{-c[0] / c[1]};
        } else if (d == 2) {
            double a = c[2];
            double b = c[1];
            double k = c[0];
            double disc = b * b - 4.0 * a * k;
            if (disc < 0.0) {
                if (disc < -1e-12 * b * b) {
                    return new double[0];
                }
                disc = 0.0;
            }
            double sq = Math.sqrt(disc);
            double qq = -0.5 * (b + (b >= 0.0 ? sq : -sq));
            roots = (qq == 0.0) ? new double[]{qq / a} : new double[]{qq / a, k / qq};
        } else {
            double a = c[2] / c[3];
            double b = c[1] / c[3];
            double k = c[0] / c[3];
            // depressed cubic t^3 + P t + Q with x = t - a/3
            double P = b - a * a / 3.0;
            double Q = 2.0 * a * a * a / 27.0 - a * b / 3.0 + k;
            double disc = (Q / 2.0) * (Q / 2.0) + (P / 3.0) * (P / 3.0) * (P / 3.0);
            if (disc > 0.0) {
                double sq = Math.sqrt(disc);
                roots = new double[]{Math.cbrt(-Q / 2.0 + sq) + Math.cbrt(-Q / 2.0 - sq) - a / 3.0};
            } else if (P == 0.0) {
                roots = new double[]{-a / 3.0};
            } else {
                double m = 2.0 * Math.sqrt(-P / 3.0);
                double arg = 3.0 * Q / (P * m);
                double th = Math.acos(Math.min(1.0, Math.max(-1.0, arg))) / 3.0;
                roots = new double[3];
                for (int j = 0; j < 3; j++) {
                    roots[j] = m * Math.cos(th - 2.0 * Math.PI * j / 3.0) - a / 3.0;
                }
            }
        }
        for (int r = 0; r < roots.length; r++) {
            double x = roots[r];
            for (int it = 0; it < 2; it++) {
                double f = c[0] + x * (c[1] + x * (c[2] + x * c[3]));
                double df = c[1] + x * (2.0 * c[2] + x * 3.0 * c[3]);
                if (df == 0.0) {
                    break;
                }
                x -= f / df;
            }
            roots[r] = x;
        }
        return roots;
    }

    private static double[] polymul(double[] a, double[] b) {
        double[] out = new double[a.length + b.length - 1];
        for (int i = 0; i < a.length; i++) {
            for (int j = 0; j < b.length; j++) {
                out[i + j] += a[i] * b[j];
            }
        }
        return out;
    }

    private static double[] polysub(double[] a, double[] b) {
        int n = Math.max(a.length, b.length);
        double[] out = new double[n];
        for (int i = 0; i < n; i++) {
            out[i] = (i < a.length ? a[i] : 0.0) - (i < b.length ? b[i] : 0.0);
        }
        return out;
    }

    private static void addAll(List<Double> out, double[] v) {
        for (double x : v) {
            out.add(x);
        }
    }

    /**
     * Evaluates the inner problem of the bilinear repair at a fixed moment x: for fixed x the
     * equality makes s affine in q, so the minimizer is s = St clamped to the interval q may take.
     * Returns {obj, x, s}, or null when x admits no feasible (q, s).
     */
    private static double[] repairEvaluate(InverseCoef k, double X, double St, double wx, double ws,
                                           double xlo, double xhi, double x) {
        final double tiny = 1e-14;
        final double feastolInner = 1e-10;
        if (!(x >= xlo - feastolInner * Math.max(1.0, Math.abs(xlo))
                && x <= xhi + feastolInner * Math.max(1.0, Math.abs(xhi)))) {
            return null;
        }
        x = Math.min(Math.max(x, xlo), xhi);
        double Dx = k.d0 + k.d1 * x;
        double Nx = k.n0 + x * (k.n1 + x * k.n2);
        double lo = 0.0;
        double hi = 1.0;
        for (int i = 0; i < 2; i++) {
            double a = k.alpha[i] + k.beta[i] * x;
            if (Math.abs(k.gamma[i]) <= tiny) {
                if (a < -feastolInner || a > 1.0 + feastolInner) {
                    return null;
                }
                continue;
            }
            double u = -a / k.gamma[i];
            double v = (1.0 - a) / k.gamma[i];
            lo = Math.max(lo, Math.min(u, v));
            hi = Math.min(hi, Math.max(u, v));
        }
        double q;
        double s;
        if (Math.abs(k.c) <= tiny) {
            // s does not enter the equality: q is pinned, s is free
            if (Math.abs(Dx) <= tiny) {
                return null;
            }
            q = Nx / Dx;
            if (q < lo - feastolInner || q > hi + feastolInner) {
                return null;
            }
            s = Math.min(Math.max(St, 0.0), 1.0);
        } else if (Math.abs(Dx) <= tiny) {
            // q drops out of the equality: s is pinned, q is free in [lo, hi]
            s = -Nx / k.c;
            if (lo > hi + feastolInner || s < -feastolInner || s > 1.0 + feastolInner) {
                return null;
            }
            s = Math.min(Math.max(s, 0.0), 1.0);
        } else {
            double u = Nx / Dx;              // q at s = 0
            double v = (Nx + k.c) / Dx;      // q at s = 1
            lo = Math.max(lo, Math.min(u, v));
            hi = Math.min(hi, Math.max(u, v));
            if (lo > hi + feastolInner) {
                return null;
            }
            q = Math.min(Math.max((Nx + k.c * St) / Dx, lo), hi);
            s = (q * Dx - Nx) / k.c;
        }
        double ex = x / X - 1.0;
        double es = s / St - 1.0;
        return new double[]{wx * ex * ex + ws * es * es, x, s};
    }

    /**
     * Global optimum of the hybrid-space repair of the MAMAP(2,2) inverse, over (x, q, s):
     * <pre>
     *   min  wx (x/X - 1)^2 + ws (s/St - 1)^2
     *   s.t. q (d1 x + d0) = n2 x^2 + n1 x + n0 + c s
     *        0 &lt;= alpha_i + beta_i x + gamma_i q &lt;= 1   (i = 1, 2)
     *        0 &lt;= q &lt;= 1,  0 &lt;= s &lt;= 1,  xlo &lt;= x &lt;= xhi
     * </pre>
     * which is the program the reference solves in mamap22_bilinear_repair. EXACT, not a local search: the
     * inner problem in q is a convex quadratic over an interval whose ends and unconstrained
     * minimizer are ratios P(x)/Q(x) with deg P &lt;= 2 and deg Q &lt;= 1, so the outer function of x
     * is piecewise smooth with breakpoints at the real roots of P_i Q_j - P_j Q_i (degree &lt;= 3).
     * Where q sits at an affine bound the objective is a quartic whose stationary points solve a
     * cubic; elsewhere it is wx (x/X - 1)^2 plus a constant, minimized at X. The global minimum is
     * attained at one of these finitely many candidates, all of which are enumerated and evaluated.
     */
    private static RepairSide bilinearRepair(InverseCoef k, double X, double St, double wx, double ws,
                                             double xlo, double xhi) {
        final double tiny = 1e-14;
        double[] D = new double[]{k.d0, k.d1};
        double[] N = new double[]{k.n0, k.n1, k.n2};

        // the rational functions of x that q is compared against: (P, Q)
        List<double[][]> funcs = new ArrayList<double[][]>();
        funcs.add(new double[][]{{0.0}, {1.0}});
        funcs.add(new double[][]{{1.0}, {1.0}});
        List<double[]> affine = new ArrayList<double[]>();   // q = a + b x for the box ends
        affine.add(new double[]{0.0, 0.0});
        affine.add(new double[]{1.0, 0.0});
        for (int i = 0; i < 2; i++) {
            if (Math.abs(k.gamma[i]) > tiny) {
                for (double kk : new double[]{0.0, 1.0}) {
                    double a = (kk - k.alpha[i]) / k.gamma[i];
                    double b = -k.beta[i] / k.gamma[i];
                    funcs.add(new double[][]{{a, b}, {1.0}});
                    affine.add(new double[]{a, b});
                }
            }
        }
        for (double kk : new double[]{0.0, 1.0, St}) {
            funcs.add(new double[][]{{k.n0 + k.c * kk, k.n1, k.n2}, D});
        }

        List<Double> cand = new ArrayList<Double>();
        cand.add(X);
        cand.add(xlo);
        if (!Double.isInfinite(xhi) && !Double.isNaN(xhi)) {
            cand.add(xhi);
        }
        if (Math.abs(k.d1) > tiny) {
            cand.add(-k.d0 / k.d1);
        }
        for (int i = 0; i < 2; i++) {
            if (Math.abs(k.beta[i]) > tiny) {
                cand.add(-k.alpha[i] / k.beta[i]);
                cand.add((1.0 - k.alpha[i]) / k.beta[i]);
            }
        }
        for (double kk : new double[]{0.0, 1.0}) {
            addAll(cand, realRoots(new double[]{k.n0 + k.c * kk, k.n1, k.n2}));
        }
        for (int i = 0; i < funcs.size(); i++) {
            for (int j = i + 1; j < funcs.size(); j++) {
                double[][] fi = funcs.get(i);
                double[][] fj = funcs.get(j);
                addAll(cand, realRoots(polysub(polymul(fi[0], fj[1]), polymul(fj[0], fi[1]))));
            }
        }
        if (Math.abs(k.c) <= tiny) {
            for (int i = 0; i < 2; i++) {
                for (double kk : new double[]{0.0, 1.0}) {
                    // alpha + beta x + gamma N/D = kk  <=>  (alpha - kk + beta x) D + gamma N = 0
                    double[] gN = new double[]{-k.gamma[i] * N[0], -k.gamma[i] * N[1], -k.gamma[i] * N[2]};
                    addAll(cand, realRoots(polysub(polymul(new double[]{k.alpha[i] - kk, k.beta[i]}, D), gN)));
                }
            }
        } else {
            double A = ws / (St * St);
            double Bw = wx / (X * X);
            for (double[] ab : affine) {
                double a = ab[0];
                double b = ab[1];
                double s2 = (b * k.d1 - k.n2) / k.c;
                double s1 = (a * k.d1 + b * k.d0 - k.n1) / k.c;
                double s0 = (a * k.d0 - k.n0) / k.c - St;
                addAll(cand, realRoots(new double[]{
                    A * s1 * s0 - Bw * X,
                    A * (s1 * s1 + 2.0 * s2 * s0) + Bw,
                    A * 3.0 * s1 * s2,
                    A * 2.0 * s2 * s2}));
            }
        }

        double[] best = null;
        for (double x : cand) {
            if (Double.isInfinite(x) || Double.isNaN(x)) {
                continue;
            }
            double[] r = repairEvaluate(k, X, St, wx, ws, xlo, xhi, x);
            if (r != null && (best == null || r[0] < best[0])) {
                best = r;
            }
        }
        RepairSide side = new RepairSide();
        if (best != null) {
            side.feasible = true;
            side.obj = best[0];
            side.x = best[1];
            side.s = best[2];
        }
        return side;
    }

    /**
     * The reference's solve_nonlinear('hybrid'): the trivial solution (all markings p, moment M1,
     * sigma p^2) against the optimum with the moment at most M1 - tol (left) and at least M1 + tol
     * (right). An infeasible side scores +infinity, and the trivial solution wins ties.
     */
    private static double[] hybridRepair(InverseCoef k, double X, double St, double wx, double ws,
                                         double M1, double p0, ClosedForm inverse) {
        final double tol = 1e-6;
        double em = M1 / X - 1.0;
        double es = p0 * p0 / St - 1.0;
        double eobj = wx * em * em + ws * es * es;
        RepairSide left = bilinearRepair(k, X, St, wx, ws, 0.0, M1 - tol);
        RepairSide right = bilinearRepair(k, X, St, wx, ws, M1 + tol, Double.POSITIVE_INFINITY);
        double lobj = left.feasible ? left.obj : Double.POSITIVE_INFINITY;
        double robj = right.feasible ? right.obj : Double.POSITIVE_INFINITY;
        if (eobj <= lobj && eobj <= robj) {
            return new double[]{p0, p0, p0};
        }
        if (lobj <= robj) {
            return inverse.at(left.x, left.s);
        }
        return inverse.at(right.x, right.s);
    }

    // ------------------------------------------------------------------
    // forward moment + sigma
    // ------------------------------------------------------------------

    private static double[] fsInverse(int form, Mamap2m_coefficients.Mamap2mCoefficients c,
                                      double p1, double vF1, double vS11) {
        Matrix G = c.first;
        Matrix U = c.second;
        Matrix Y = c.third;
        double q1;
        double q2;
        double q3;
        if (form == 1) {
            double den = p1 * (U.get(4, 0) * vF1 + U.get(5, 0));
            if (Math.abs(den) < DENUMTOL) {
                return new double[]{p1, p1, p1};
            }
            q2 = (U.get(0, 0) * vF1 * vF1 * p1 * p1 + U.get(1, 0) * vF1 * p1 * p1 + U.get(2, 0) * vS11
                    + U.get(3, 0) * p1 * p1) / den;
            q1 = -(G.get(14, 0) * p1 - vF1 * G.get(2, 0) * p1
                    + (G.get(2, 0) * G.get(13, 0) - G.get(1, 0) * G.get(14, 0)) * q2) / Y.get(1, 0);
            q3 = (G.get(12, 0) * p1 - vF1 * G.get(0, 0) * p1
                    + (G.get(0, 0) * G.get(13, 0) - G.get(1, 0) * G.get(12, 0)) * q2) / Y.get(1, 0);
        } else {
            double den = U.get(4, 0) * vF1 * p1 + U.get(5, 0) * p1;
            if (Math.abs(den) < DENUMTOL) {
                return new double[]{p1, p1, p1};
            }
            q3 = (U.get(0, 0) * vF1 * vF1 * p1 * p1 + U.get(1, 0) * vF1 * p1 * p1 + U.get(2, 0) * p1 * p1
                    + U.get(3, 0) * vS11) / den;
            q1 = -(G.get(12, 0) * p1 - vF1 * G.get(1, 0) * p1
                    + (G.get(1, 0) * G.get(13, 0) - G.get(2, 0) * G.get(12, 0)) * q3) / Y.get(1, 0);
            q2 = (G.get(11, 0) * p1 - vF1 * G.get(0, 0) * p1
                    + (G.get(0, 0) * G.get(13, 0) - G.get(2, 0) * G.get(11, 0)) * q3) / Y.get(1, 0);
        }
        return new double[]{q1, q2, q3};
    }

    /** {@link #fsInverse} in the (alpha, beta, gamma, d0, d1, n0, n1, n2, c) form of the repair. */
    private static InverseCoef fsCoef(int form, Mamap2m_coefficients.Mamap2mCoefficients c, double p1) {
        Matrix G = c.first;
        Matrix U = c.second;
        double y = c.third.get(1, 0);
        double pp = p1 * p1;
        if (form == 1) {
            // (q1, q3) affine in (F1, q2)
            return new InverseCoef(
                    new double[]{-G.get(14, 0) * p1 / y, G.get(12, 0) * p1 / y},
                    new double[]{G.get(2, 0) * p1 / y, -G.get(0, 0) * p1 / y},
                    new double[]{-(G.get(2, 0) * G.get(13, 0) - G.get(1, 0) * G.get(14, 0)) / y,
                                 (G.get(0, 0) * G.get(13, 0) - G.get(1, 0) * G.get(12, 0)) / y},
                    p1 * U.get(5, 0), p1 * U.get(4, 0),
                    U.get(3, 0) * pp, U.get(1, 0) * pp, U.get(0, 0) * pp, U.get(2, 0));
        }
        // (q1, q2) affine in (F1, q3)
        return new InverseCoef(
                new double[]{-G.get(12, 0) * p1 / y, G.get(11, 0) * p1 / y},
                new double[]{G.get(1, 0) * p1 / y, -G.get(0, 0) * p1 / y},
                new double[]{-(G.get(1, 0) * G.get(13, 0) - G.get(2, 0) * G.get(12, 0)) / y,
                             (G.get(0, 0) * G.get(13, 0) - G.get(2, 0) * G.get(11, 0)) / y},
                p1 * U.get(5, 0), p1 * U.get(4, 0),
                U.get(2, 0) * pp, U.get(1, 0) * pp, U.get(0, 0) * pp, U.get(3, 0));
    }

    private static Fit fitFs(MatrixCell amap, Matrix P, Matrix F, Matrix S, double[] classWeights, double[] fsWeights) {
        final String who = "mamap22_fit_fs_multiclass";
        int form = canonicalForm(amap, who);
        double[] p = vec(P);
        double[] f = vec(F);
        if (p.length != 2) {
            throw inputError(who, "fitting the forward moment and the transition probabilities supports "
                    + "two classes only");
        }
        if (f.length != 2) {
            throw inputError(who, "one forward moment per class is required");
        }
        if (S.getNumRows() < 1 || S.getNumCols() < 1) {
            throw inputError(who, "the transition matrix is empty");
        }
        double[] cw = (classWeights == null) ? new double[]{1.0, 1.0} : classWeights;
        double[] fw = (fsWeights == null) ? new double[]{1.0, 1.0} : fsWeights;
        double s11 = S.get(0, 0);

        MatrixCell mp = new MatrixCell(amap.get(0).copy(), amap.get(1).copy());
        double h1 = -1.0 / mp.get(0).get(0, 0);
        double h2 = -1.0 / mp.get(0).get(1, 1);
        double r1 = mp.get(0).get(0, 1) * h1;
        double r2 = mp.get(1).get(1, 1) * h2;
        MatrixCell mmap = newMmap(mp);

        // Poisson perturbation, which keeps the two-state structure. The forward
        // fitter's degeneracy is h1 - h2 + h2*r1 in BOTH forms and it perturbs h1.
        boolean degen1 = form == 1 && (r1 < DEGENTOL || r2 > 1.0 - DEGENTOL
                || Math.abs(h1 - h2 + h2 * r1) < DEGENTOL);
        boolean degen2 = form == 2 && (r2 > 1.0 - DEGENTOL || Math.abs(h1 - h2 + h2 * r1) < DEGENTOL);
        if (degen1 || degen2) {
            if (r1 < DEGENTOL) {
                r1 = DEGENTOL;
            }
            if (r2 > 1.0 - DEGENTOL) {
                r2 = 1.0 - DEGENTOL;
            }
            if (Math.abs(h1 - h2 + h2 * r1) < DEGENTOL) {
                h1 = h2 * (1.0 - r1) + DEGENTOL;
            }
            mp = rebuild(form, h1, h2, r1, r2);
            mmap = newMmap(mp);
        }

        // degenerate ladder
        if (form == 2 && r2 < DEGENTOL && Math.abs(1.0 - r1) < DEGENTOL) {
            // degenerate phase type: only the class probabilities are identifiable
            mark(mmap, form, p[0], p[0], p[0], FEASTOL_FS, who);
            return achieved(mmap, true);
        }
        if (form == 1 && r2 < DEGENTOL) {
            // canonical phase type: the reference falls back to the MAPH fitter, which fits BACKWARD
            // moments, has no forward targets to use, and so sets both to the ordinary mean
            MatrixCell aph = Map_normalize.map_normalize(mp.get(0), zeroSecondPhaseVisible(mp.get(1)));
            if (Map_scv.map_scv(aph) < 1.0 + DEGENTOL) {
                aph = Aph2_fit_map.aph2_fit_map(mp).APH;
            }
            double mean = Map_mean.map_mean(aph);
            Matrix bsub = column(new double[]{mean, mean});
            InputOutput.line_warning(who, "the canonical phase-type branch fits BACKWARD moments and had "
                    + "no forward targets to use, so both were set to the ordinary mean; fit with "
                    + "mamap22_fit_bs_multiclass instead if the forward moments matter");
            Pair<MatrixCell, Matrix> r = Maph2m_fit.maph2m_fit_multiclass(aph, P, bsub, cw);
            return achieved(r.getLeft(), true);
        }
        if (Math.abs(1.0 - r1) < DEGENTOL) {
            // non-canonical phase type: only the forward moment is identifiable, through a
            // one-variable inverse whose feasible set is an interval
            double[] q = degenForwardFs(p[0], h1, h2, r2, f[0]);
            if (!(feasible(q[0], FEASTOL_FS) && feasible(q[1], FEASTOL_FS) && feasible(q[2], FEASTOL_FS))) {
                double q2F = -p[0] / (h1 * (r2 - 1.0));
                double q2z = p[0] * h2 / (h1 * (r2 - 1.0));
                double q3F = -p[0] / (h1 * r2);
                double q3z = p[0] * (h1 + h2) / (h1 * r2);
                double[] iv = interval(new double[]{q2F, q3F}, new double[]{q2z, q3z});
                if (!(iv[0] <= iv[1])) {
                    throw new LineNumericalException(ErrorId.numerical("Infeasible"), who
                            + ": the non-canonical forward fit has an empty feasible interval for this (p, F)");
                }
                q = degenForwardFs(p[0], h1, h2, r2, clamp(f[0], iv[0], iv[1]));
            }
            mark(mmap, form, q[0], q[1], q[2], FEASTOL_FS, who);
            return achieved(mmap, true);
        }
        if (form == 2 && r2 < DEGENTOL) {
            // degenerate case for gamma < 0
            double[] q;
            if (fw[0] > fw[1]) {
                q = degenForward2Fs(p[0], h1, h2, r1, f[0]);
                if (!(feasible(q[0], FEASTOL_FS) && feasible(q[1], FEASTOL_FS) && feasible(q[2], FEASTOL_FS))) {
                    double den = (r1 - 1.0) * (h1 - h2 + h2 * r1);
                    double q1F = -p[0] * (r1 - 2.0) / den;
                    double q1z = p[0] * (r1 - 2.0) * (h1 + h2 * r1) / den;
                    double q2F = -p[0] * (r1 - 2.0) / (h1 - h2 + h2 * r1);
                    double q2z = p[0] * (r1 - 2.0) * h2 / (h1 - h2 + h2 * r1);
                    double[] iv = interval(new double[]{q1F, q2F}, new double[]{q1z, q2z});
                    if (!(iv[0] <= iv[1])) {
                        throw new LineNumericalException(ErrorId.numerical("Infeasible"), who
                                + ": the degenerate forward fit has an empty feasible interval for this (p, F)");
                    }
                    q = degenForward2Fs(p[0], h1, h2, r1, clamp(f[0], iv[0], iv[1]));
                }
            } else {
                // sigma-weighted arm: minimize (x - S11)^2 over an interval, so the projection is the
                // global optimum of the reference's one-variable convex QP
                q = degenTransition(p[0], r1, s11);
                if (q == null || !(feasible(q[0], FEASTOL_FS) && feasible(q[1], FEASTOL_FS)
                        && feasible(q[2], FEASTOL_FS))) {
                    double lo = Math.max(0.0, Math.max(p[0] * p[0] * (1.0 - (1.0 - r1) * (1.0 - r1)),
                            p[0] * p[0] - (1.0 - p[0]) * (1.0 - p[0])));
                    double hi = p[0] * p[0];
                    if (lo > hi) {
                        throw new LineNumericalException(ErrorId.numerical("Infeasible"), who
                                + ": the sigma repair of the gamma < 0 degeneracy is infeasible for this (p, r1)");
                    }
                    q = degenTransition(p[0], r1, clamp(s11, lo, hi));
                }
            }
            mark(mmap, form, q[0], q[1], q[2], FEASTOL_FS, who);
            return achieved(mmap, true);
        }

        // full form: the closed-form inverse
        Mamap2m_coefficients.Mamap2mCoefficients c = (form == 1)
                ? Mamap2m_coefficients.mamap2m_can1_coefficients(h1, h2, r1, r2)
                : Mamap2m_coefficients.mamap2m_can2_coefficients(h1, h2, r1, r2);
        double[] q = fsInverse(form, c, p[0], f[0], s11);
        if (!(feasible(q[0], FEASTOL_FS) && feasible(q[1], FEASTOL_FS) && feasible(q[2], FEASTOL_FS))) {
            // infeasible closed form: the exact global repair of the reference's bmibnb program
            final int fform = form;
            final double p1 = p[0];
            q = hybridRepair(fsCoef(form, c, p1), f[0], s11, cw[0] * fw[0], cw[0] * fw[1],
                    Map_mean.map_mean(mp), p1, (x, s) -> fsInverse(fform, c, p1, x, s));
        }
        mark(mmap, form, q[0], q[1], q[2], FEASTOL_FS, who);
        return achieved(mmap, true);
    }

    /** D1 with the visible transition of the second phase removed (the APH of a canonical form 1). */
    private static Matrix zeroSecondPhaseVisible(Matrix D1) {
        Matrix out = D1.copy();
        out.set(1, 1, 0.0);
        return out;
    }

    private static double[] degenForwardFs(double p1, double h1, double h2, double r2, double vF1) {
        return new double[]{
            p1,   // meaningless when the form is truly degenerate
            p1 * (h2 - vF1) / (h1 * (r2 - 1.0)),
            p1 * (h1 + h2 - vF1) / (h1 * r2)};
    }

    private static double[] degenForward2Fs(double p1, double h1, double h2, double r1, double vF1) {
        return new double[]{
            p1 * (r1 - 2.0) * (h1 + h2 * r1 - vF1) / ((r1 - 1.0) * (h1 - h2 + h2 * r1)),
            -p1 * (vF1 - h2) * (r1 - 2.0) / (h1 - h2 + h2 * r1),
            p1};
    }

    /**
     * The transition-probability arm of the gamma &lt; 0 degeneracy. sqrt(p1^2 - S11) is complex above
     * p1^2, where the reference's own feasibility test fails on the real part; null reports that as
     * "not feasible" so the repair is reachable from the same inputs.
     */
    private static double[] degenTransition(double p1, double r1, double vS11) {
        double root = p1 * p1 - vS11;
        double s = Math.sqrt(Math.max(root, 0.0));
        if (root < 0.0) {
            return null;
        }
        return new double[]{p1 + s / (r1 - 1.0), p1 + s, p1};
    }

    // ------------------------------------------------------------------
    // backward moment + sigma
    // ------------------------------------------------------------------

    private static double[] bsInverse(int form, Mamap2m_coefficients.Mamap2mCoefficients c,
                                      double p1, double vB1, double vS11) {
        Matrix G = c.first;
        Matrix U = c.second;
        Matrix Y = c.third;
        double den = U.get(10, 0) * vB1 * p1 + U.get(11, 0) * p1;
        if (Math.abs(den) < DENUMTOL) {
            return new double[]{p1, p1, p1};   // the inverse degenerates; only p is identifiable
        }
        double q1;
        double q2;
        double q3;
        if (form == 1) {
            q2 = (U.get(6, 0) * vB1 * vB1 * p1 * p1 + U.get(7, 0) * vB1 * p1 * p1 + U.get(8, 0) * vS11
                    + U.get(9, 0) * p1 * p1) / den;
            q1 = -(G.get(11, 0) * p1 - vB1 * G.get(2, 0) * p1
                    + (G.get(2, 0) * G.get(10, 0) - G.get(1, 0) * G.get(11, 0)) * q2) / Y.get(2, 0);
            q3 = (G.get(9, 0) * p1 - vB1 * G.get(0, 0) * p1
                    + (G.get(0, 0) * G.get(10, 0) - G.get(1, 0) * G.get(9, 0)) * q2) / Y.get(2, 0);
        } else {
            q3 = (U.get(6, 0) * vB1 * vB1 * p1 * p1 + U.get(7, 0) * vB1 * p1 * p1 + U.get(8, 0) * p1 * p1
                    + U.get(9, 0) * vS11) / den;
            q1 = (G.get(9, 0) * p1 - vB1 * G.get(1, 0) * p1
                    + (G.get(1, 0) * G.get(10, 0) - G.get(2, 0) * G.get(9, 0)) * q3) / Y.get(2, 0);
            q2 = -(G.get(8, 0) * p1 - vB1 * G.get(0, 0) * p1
                    + (G.get(0, 0) * G.get(10, 0) - G.get(2, 0) * G.get(8, 0)) * q3) / Y.get(2, 0);
        }
        return new double[]{q1, q2, q3};
    }

    /** {@link #bsInverse} in the (alpha, beta, gamma, d0, d1, n0, n1, n2, c) form of the repair. */
    private static InverseCoef bsCoef(int form, Mamap2m_coefficients.Mamap2mCoefficients c, double p1) {
        Matrix G = c.first;
        Matrix U = c.second;
        double y = c.third.get(2, 0);
        double pp = p1 * p1;
        if (form == 1) {
            // (q1, q3) affine in (B1, q2)
            return new InverseCoef(
                    new double[]{-G.get(11, 0) * p1 / y, G.get(9, 0) * p1 / y},
                    new double[]{G.get(2, 0) * p1 / y, -G.get(0, 0) * p1 / y},
                    new double[]{-(G.get(2, 0) * G.get(10, 0) - G.get(1, 0) * G.get(11, 0)) / y,
                                 (G.get(0, 0) * G.get(10, 0) - G.get(1, 0) * G.get(9, 0)) / y},
                    p1 * U.get(11, 0), p1 * U.get(10, 0),
                    U.get(9, 0) * pp, U.get(7, 0) * pp, U.get(6, 0) * pp, U.get(8, 0));
        }
        // (q1, q2) affine in (B1, q3)
        return new InverseCoef(
                new double[]{G.get(9, 0) * p1 / y, -G.get(8, 0) * p1 / y},
                new double[]{-G.get(1, 0) * p1 / y, G.get(0, 0) * p1 / y},
                new double[]{(G.get(1, 0) * G.get(10, 0) - G.get(2, 0) * G.get(9, 0)) / y,
                             -(G.get(0, 0) * G.get(10, 0) - G.get(2, 0) * G.get(8, 0)) / y},
                p1 * U.get(11, 0), p1 * U.get(10, 0),
                U.get(8, 0) * pp, U.get(7, 0) * pp, U.get(6, 0) * pp, U.get(9, 0));
    }

    private static double[] degenBackwardBs(double p1, double h1, double h2, double r1, double vB1) {
        return new double[]{
            (p1 * (r1 - 2.0) * (h2 - vB1 + h1 * r1)) / ((r1 - 1.0) * (h2 - h1 + h1 * r1)),
            -(p1 * (vB1 - h1) * (r1 - 2.0)) / (h2 - h1 + h1 * r1),
            p1};   // meaningless when the form is truly degenerate
    }

    private static Fit fitBs(MatrixCell amap, Matrix P, Matrix B, Matrix S, double[] classWeights, double[] bsWeights) {
        final String who = "mamap22_fit_bs_multiclass";
        int form = canonicalForm(amap, who);
        double[] p = vec(P);
        double[] b = vec(B);
        if (p.length != 2) {
            throw inputError(who, "fitting the backward moment and the transition probabilities supports "
                    + "two classes only");
        }
        if (b.length != 2) {
            throw inputError(who, "one backward moment per class is required");
        }
        if (S.getNumRows() < 1 || S.getNumCols() < 1) {
            throw inputError(who, "the transition matrix is empty");
        }
        double[] cw = (classWeights == null) ? new double[]{1.0, 1.0} : classWeights;
        double[] bw = (bsWeights == null) ? new double[]{1.0, 1.0} : bsWeights;
        double s11 = S.get(0, 0);

        MatrixCell mp = new MatrixCell(amap.get(0).copy(), amap.get(1).copy());
        double h1 = -1.0 / mp.get(0).get(0, 0);
        double h2 = -1.0 / mp.get(0).get(1, 1);
        double r1 = mp.get(0).get(0, 1) * h1;
        double r2 = mp.get(1).get(1, 1) * h2;
        MatrixCell mmap = newMmap(mp);

        // Poisson perturbation, which keeps the two-state structure
        boolean degen1 = form == 1 && (r1 < DEGENTOL || r2 > 1.0 - DEGENTOL
                || Math.abs(h2 - h1 * r2) < DEGENTOL);
        boolean degen2 = form == 2 && (r2 > 1.0 - DEGENTOL
                || Math.abs(h1 - h2 - h1 * r1 + h1 * r1 * r2) < DEGENTOL);
        if (degen1 || degen2) {
            if (r1 < DEGENTOL) {
                r1 = DEGENTOL;
            }
            if (r2 > 1.0 - DEGENTOL) {
                r2 = 1.0 - DEGENTOL;
            }
            if (form == 1 && Math.abs(h2 - h1 * r2) < DEGENTOL) {
                h2 = h1 * r2 + DEGENTOL;
            }
            if (form == 2 && Math.abs(h1 - h2 - h1 * r1 + h1 * r1 * r2) < DEGENTOL) {
                h1 = (h2 + DEGENTOL) / (1.0 - r1 + r1 * r2);
            }
            mp = rebuild(form, h1, h2, r1, r2);
            mmap = newMmap(mp);
        }

        // degenerate ladder, in the reference's order
        if (form == 2 && r2 < DEGENTOL && Math.abs(1.0 - r1) < DEGENTOL) {
            mark(mmap, form, p[0], p[0], p[0], FEASTOL_BS, who);   // only the class probabilities are identifiable
            return achieved(mmap, false);
        }
        if (form == 1 && r2 < DEGENTOL) {
            // a canonical APH(2): the problem IS the MAPH fit
            MatrixCell aph = Map_normalize.map_normalize(mp.get(0), zeroSecondPhaseVisible(mp.get(1)));
            Pair<MatrixCell, Matrix> r = Maph2m_fit.maph2m_fit_multiclass(aph, P, B, cw);
            return achieved(r.getLeft(), false);
        }
        if (Math.abs(1.0 - r1) < DEGENTOL) {
            // non-canonical: refit the timing as an APH(2), then mark it
            MatrixCell aph = Aph2_fit_map.aph2_fit_map(mp).APH;
            Pair<MatrixCell, Matrix> r = Maph2m_fit.maph2m_fit_multiclass(aph, P, B, cw);
            return achieved(r.getLeft(), false);
        }
        if (form == 2 && r2 < DEGENTOL) {
            // the gamma < 0 degeneracy: fit B or sigma, whichever is weighted higher
            double[] q;
            if (bw[0] > bw[1]) {
                q = degenBackwardBs(p[0], h1, h2, r1, b[0]);
                if (!(feasible(q[0], FEASTOL_BS) && feasible(q[1], FEASTOL_BS) && feasible(q[2], FEASTOL_BS))) {
                    double den = (r1 - 1.0) * (h2 - h1 + h1 * r1);
                    double q1B = -p[0] * (r1 - 2.0) / den;
                    double q1z = p[0] * (r1 - 2.0) * (h2 + h1 * r1) / den;
                    double q2B = -p[0] * (r1 - 2.0) / (h2 - h1 + h1 * r1);
                    double q2z = p[0] * (r1 - 2.0) * h1 / (h2 - h1 + h1 * r1);
                    double[] iv = interval(new double[]{q1B, q2B}, new double[]{q1z, q2z});
                    if (!(iv[0] <= iv[1])) {
                        throw new LineNumericalException(ErrorId.numerical("Infeasible"), who
                                + ": the degenerate backward fit has an empty feasible interval for this (p, B)");
                    }
                    q = degenBackwardBs(p[0], h1, h2, r1, clamp(b[0], iv[0], iv[1]));
                }
            } else {
                q = degenTransition(p[0], r1, s11);
                if (q == null || !(feasible(q[0], FEASTOL_BS) && feasible(q[1], FEASTOL_BS)
                        && feasible(q[2], FEASTOL_BS))) {
                    // the reference clamps S11 into the interval the form admits
                    double safety = 1e-10;
                    double lb = p[0] * p[0] * (1.0 - (1.0 - r1) * (1.0 - r1));
                    double ub = p[0] * p[0] - (1.0 - p[0]) * (1.0 - p[0]);
                    double s = s11;
                    if (s <= lb) {
                        s = lb + safety;
                    } else if (s >= ub) {
                        s = ub - safety;
                    }
                    q = degenTransition(p[0], r1, s);
                    if (q == null) {
                        throw new LineNumericalException(ErrorId.numerical("Infeasible"), who
                                + ": the sigma clamp of the gamma < 0 degeneracy leaves no real solution for "
                                + "this (p, r1)");
                    }
                }
            }
            mark(mmap, form, q[0], q[1], q[2], FEASTOL_BS, who);
            return achieved(mmap, false);
        }

        // full form: the closed-form inverse
        Mamap2m_coefficients.Mamap2mCoefficients c = (form == 1)
                ? Mamap2m_coefficients.mamap2m_can1_coefficients(h1, h2, r1, r2)
                : Mamap2m_coefficients.mamap2m_can2_coefficients(h1, h2, r1, r2);
        double[] q = bsInverse(form, c, p[0], b[0], s11);
        if (!(feasible(q[0], FEASTOL_BS) && feasible(q[1], FEASTOL_BS) && feasible(q[2], FEASTOL_BS))) {
            // infeasible closed form: the exact global repair of the reference's bmibnb program
            final int fform = form;
            final double p1 = p[0];
            q = hybridRepair(bsCoef(form, c, p1), b[0], s11, cw[0] * bw[0], cw[0] * bw[1],
                    Map_mean.map_mean(mp), p1, (x, s) -> bsInverse(fform, c, p1, x, s));
        }
        mark(mmap, form, q[0], q[1], q[2], FEASTOL_BS, who);
        return achieved(mmap, false);
    }

    // ------------------------------------------------------------------
    // fits over every underlying AMAP(2) form, and the wrappers
    // ------------------------------------------------------------------

    /** MMAP of a one-state (Poisson) process, each class taking its probability share of D1. */
    private static MatrixCell fitMarkedPoisson(MatrixCell amap, Matrix P) {
        double[] p = vec(P);
        MatrixCell mmap = new MatrixCell(2 + p.length);
        mmap.set(0, amap.get(0).copy());
        mmap.set(1, amap.get(1).copy());
        for (int c = 0; c < p.length; c++) {
            mmap.set(2 + c, amap.get(1).scale(p[c]));
        }
        return mmap;
    }

    /**
     * The AMAP(2) candidates of a moment set. When the moments admit only a one-state process, the
     * second and third moments are perturbed just above the exponential to recover a two-state
     * form; null is returned when that also fails (the caller then falls back to a marked Poisson).
     */
    private static List<MatrixCell> candidates(double M1, double M2, double M3, double GAMMA,
                                               MatrixCell[] poisson) {
        List<MatrixCell> amaps = Amap2_fit_gamma.amap2_fit_gamma(M1, M2, M3, GAMMA).getRight();
        if (amaps.size() == 1 && amaps.get(0).get(0).getNumRows() == 1) {
            double M2a = M2 * (1.0 + 1e-4);
            double M3a = M3 * Math.pow(M2a / M2, 1.5);
            List<MatrixCell> alt = Amap2_fit_gamma.amap2_fitall_gamma(M1, M2a, M3a, GAMMA);
            if (alt.isEmpty()) {
                poisson[0] = amaps.get(0);
                return null;
            }
            List<MatrixCell> normalized = new ArrayList<MatrixCell>();
            for (MatrixCell m : alt) {
                normalized.add(Map_normalize.map_normalize(m));
            }
            return normalized;
        }
        return amaps;
    }

    /** Squared relative error of the FIRST class's moment and of S(0,0), the reference's score. */
    private static double score(Fit fit, Matrix target, Matrix S) {
        double[] t = vec(target);
        double dx = fit.fX.get(0, 0) / t[0] - 1.0;
        double ds = fit.fS.get(0, 0) / S.get(0, 0) - 1.0;
        return dx * dx + ds * ds;
    }

    public static MatrixCell mamap22_fit_gamma_bs(double M1, double M2, double M3, double GAMMA,
                                                   Matrix P, Matrix B, Matrix S) {
        MatrixCell[] poisson = new MatrixCell[1];
        List<MatrixCell> amaps = candidates(M1, M2, M3, GAMMA, poisson);
        if (amaps == null) {
            return fitMarkedPoisson(poisson[0], P);
        }
        MatrixCell best = null;
        double bestErr = Double.POSITIVE_INFINITY;
        for (MatrixCell amap : amaps) {
            Fit fit = fitBs(amap, P, B, S, null, null);
            double err = score(fit, B, S);
            if (best == null || err < bestErr) {
                best = fit.mmap;
                bestErr = err;
            }
        }
        if (best == null) {
            throw new LineNumericalException(ErrorId.numerical("Infeasible"), "mamap22_fit_gamma_bs: "
                    + "no AMAP(2) form admits a feasible backward-plus-sigma marking for these targets");
        }
        return best;
    }

    public static MatrixCell mamap22_fit_gamma_fs(double M1, double M2, double M3, double GAMMA,
                                                   Matrix P, Matrix F, Matrix S) {
        MatrixCell[] poisson = new MatrixCell[1];
        List<MatrixCell> amaps = candidates(M1, M2, M3, GAMMA, poisson);
        if (amaps == null) {
            return fitMarkedPoisson(poisson[0], P);
        }
        MatrixCell best = null;
        double bestErr = Double.POSITIVE_INFINITY;
        for (MatrixCell amap : amaps) {
            Fit fit = fitFs(amap, P, F, S, null, null);
            double err = score(fit, F, S);
            if (best == null || err < bestErr) {
                best = fit.mmap;
                bestErr = err;
            }
        }
        if (best == null) {
            throw new LineNumericalException(ErrorId.numerical("Infeasible"), "mamap22_fit_gamma_fs: "
                    + "no AMAP(2) form admits a feasible forward-plus-sigma marking for these targets");
        }
        return best;
    }

    /** Fit of the marked trace (T, A): class labels A are 0-based, as in the Java trace API. */
    public static MatrixCell mamap22_fit_gamma_bs_trace(Matrix T, Matrix A) {
        return mamap22_fit_gamma_bs_trace(vec(T), labels(A));
    }

    public static MatrixCell mamap22_fit_gamma_bs_trace(double[] T, int[] A) {
        checkTrace(T, A, "mamap22_fit_gamma_bs_trace");
        Matrix P = Mtrace_pc.mtrace_pc(T, A);
        Matrix B = Mtrace_backward_moment.mtrace_backward_moment(T, A, new int[]{1}, 1);
        Matrix S = Mtrace_sigma.mtrace_sigma(T, A);
        return mamap22_fit_gamma_bs(mean(T, 1), mean(T, 2), mean(T, 3), Trace_var.trace_gamma(T)[0],
                P, B, S);
    }

    public static MatrixCell mamap22_fit_gamma_fs_trace(Matrix T, Matrix A) {
        return mamap22_fit_gamma_fs_trace(vec(T), labels(A));
    }

    public static MatrixCell mamap22_fit_gamma_fs_trace(double[] T, int[] A) {
        checkTrace(T, A, "mamap22_fit_gamma_fs_trace");
        Matrix P = Mtrace_pc.mtrace_pc(T, A);
        Matrix F = Mtrace_forward_moment.mtrace_forward_moment(T, A, new int[]{1});
        Matrix S = Mtrace_sigma.mtrace_sigma(T, A);
        return mamap22_fit_gamma_fs(mean(T, 1), mean(T, 2), mean(T, 3), Trace_var.trace_gamma(T)[0],
                P, F, S);
    }

    public static MatrixCell mamap22_fit_gamma_bs_mmap(MatrixCell mmap) {
        return mamap22_fit_gamma_bs(Map_moment.map_moment(mmap, 1), Map_moment.map_moment(mmap, 2),
                Map_moment.map_moment(mmap, 3), Map_gamma.map_gamma(mmap), Mmap_pc.mmap_pc(mmap),
                Mmap_backward_moment.mmap_backward_moment(mmap, Matrix.singleton(1.0)),
                Mmap_sigma.mmap_sigma(mmap));
    }

    public static MatrixCell mamap22_fit_gamma_fs_mmap(MatrixCell mmap) {
        return mamap22_fit_gamma_fs(Map_moment.map_moment(mmap, 1), Map_moment.map_moment(mmap, 2),
                Map_moment.map_moment(mmap, 3), Map_gamma.map_gamma(mmap), Mmap_pc.mmap_pc(mmap),
                Mmap_forward_moment.mmap_forward_moment(mmap, Matrix.singleton(1.0)),
                Mmap_sigma.mmap_sigma(mmap));
    }

    private static void checkTrace(double[] T, int[] A, String who) {
        if (T.length == 0 || T.length != A.length) {
            throw inputError(who, "the trace and its labels must agree in length");
        }
    }

    private static int[] labels(Matrix A) {
        double[] v = vec(A);
        int[] out = new int[v.length];
        for (int i = 0; i < v.length; i++) {
            out[i] = (int) Math.round(v[i]);
        }
        return out;
    }

    private static double mean(double[] T, int order) {
        double s = 0.0;
        for (double v : T) {
            s += Math.pow(v, order);
        }
        return s / T.length;
    }
}
