/**
 * Acyclic Markovian Arrival Process two-phase fitting with autocorrelation
 *
 * Fits AMAP(2) distributions to match moments and correlation characteristics.
 */
package jline.api.mam;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;
import jline.util.Pair;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.function.DoubleUnaryOperator;

/**
 * Top-level functions for AMAP2 gamma fitting.
 */
public final class Amap2_fit_gamma {

    private Amap2_fit_gamma() {
    }

    /**
     * Triple holder for adjustment results.
     */
    public static class Triple {
        public final double first;
        public final double second;
        public final double third;
        public Triple(double a, double b, double c) {
            this.first = a;
            this.second = b;
            this.third = c;
        }
    }

    /**
     * Finds an AMAP(2) fitting the given characteristics.
     */
    public static Pair<MatrixCell, List<MatrixCell>> amap2_fit_gamma(double M1, double M2, double M3, double GAMMA) {
        if (Math.abs(M2 - 2 * M1 * M1) < 1e-6) {
            MatrixCell poissonMap = new MatrixCell(2);
            poissonMap.set(0, new Matrix(1, 1));
            poissonMap.get(0).set(0, 0, -1.0 / M1);
            poissonMap.set(1, new Matrix(1, 1));
            poissonMap.get(1).set(0, 0, 1.0 / M1);
            List<MatrixCell> single = new ArrayList<MatrixCell>();
            single.add(poissonMap);
            return new Pair<MatrixCell, List<MatrixCell>>(poissonMap, single);
        }

        List<MatrixCell> amaps = amap2_fitall_gamma(M1, M2, M3, GAMMA);
        List<MatrixCell> normalized = new ArrayList<MatrixCell>();
        for (MatrixCell mc : amaps) normalized.add(Map_normalize.map_normalize(mc));
        amaps = normalized;

        if (amaps.isEmpty()) {
            // approximate fit: relax (M2, M3, GAMMA) into the feasible region. As in
            // amap2_fit_gamma.m, the adjusted candidates are not normalized.
            Triple adj = amap2_adjust_gamma(M1, M2, M3, GAMMA);
            amaps = amap2_fitall_gamma(M1, adj.first, adj.second, adj.third);
        }

        if (amaps.isEmpty()) {
            // adjustment failed as well: Poisson process with the same mean
            MatrixCell poissonMap = new MatrixCell(2);
            poissonMap.set(0, new Matrix(1, 1));
            poissonMap.get(0).set(0, 0, -1.0 / M1);
            poissonMap.set(1, new Matrix(1, 1));
            poissonMap.get(1).set(0, 0, 1.0 / M1);
            List<MatrixCell> single = new ArrayList<MatrixCell>();
            single.add(poissonMap);
            return new Pair<MatrixCell, List<MatrixCell>>(poissonMap, single);
        }

        return new Pair<MatrixCell, List<MatrixCell>>(amaps.get(0), amaps);
    }

    /**
     * Finds all AMAP(2) solutions for given moments and correlation.
     */
    public static List<MatrixCell> amap2_fitall_gamma(double M1, double M2, double M3, double GAMMA) {
        List<MatrixCell> solutions = new ArrayList<MatrixCell>();
        double degentol = 1e-8;
        double r12tol = 1e-6;

        double SCV = (M2 - M1 * M1) / (M1 * M1);
        double M3lb = 3 * M1 * M1 * M1 * (3 * SCV - 1 + Math.sqrt(2.0) * Math.pow(1 - SCV, 1.5));

        double tmp0;
        if (SCV <= 1 && Math.abs(M3 - M3lb) < degentol) {
            tmp0 = 0.0;
        } else {
            double term1 = M3 * M3 / 9.0;
            double term2 = (8 * M1 * M1 * M1 / 3.0 - 2 * M2 * M1) * M3;
            double term3 = -3 * M1 * M1 * M2 * M2 + 2 * M2 * M2 * M2;
            tmp0 = term1 + term2 + term3;
        }

        if (tmp0 < 0) {
            return solutions;
        }

        double tmp1 = 3 * Math.sqrt(tmp0);
        double tmp2 = M3 - 3 * M1 * M2;
        double tmp3 = 6 * M2 - 12 * M1 * M1;

        int n = (tmp0 == 0.0) ? 1 : 2;

        double[] h1v = new double[n];
        double[] h2v = new double[n];

        if (n == 1) {
            h2v[0] = tmp2 / tmp3;
            h1v[0] = h2v[0];
        } else {
            h2v[0] = (tmp2 + tmp1) / tmp3;
            h2v[1] = (tmp2 - tmp1) / tmp3;
            h1v[1] = h2v[0];
            h1v[0] = h2v[1];
        }

        double minH2 = Double.POSITIVE_INFINITY;
        for (double v : h2v) if (v < minH2) minH2 = v;
        if (minH2 <= 0) {
            return solutions;
        }

        for (int j = 0; j < n; j++) {
            double h1 = h1v[j];
            double h2 = h2v[j];

            if (GAMMA >= 0) {
                double z = M1 * M1 * GAMMA * GAMMA +
                        (2 * M1 * h1 + 2 * M1 * h2 - 4 * h1 * h2 - 2 * M1 * M1) * GAMMA +
                        M1 * M1 - 2 * M1 * h1 - 2 * M1 * h2 + h1 * h1 + 2 * h1 * h2 + h2 * h2;

                if (Math.abs(z) < degentol) {
                    double r2 = (h1 - M1 + h2 + GAMMA * M1) / (2 * h1);
                    double r1 = (M1 - h1 - M1 * r2 + h1 * r2) / (h2 - M1 * r2);

                    if (isFeasible(r1, r2, r12tol)) {
                        double fixedR1 = Math.max(Math.min(r1, 1.0), 0.0);
                        double fixedR2 = Math.max(Math.min(r2, 1.0), 0.0);
                        solutions.add(amap2_assemble(h1, h2, fixedR1, fixedR2, 1));
                    }
                } else if (z > 0) {
                    double[] r2v = new double[] {
                            (h1 - M1 + h2 - Math.sqrt(z) + GAMMA * M1) / (2 * h1),
                            (h1 - M1 + h2 + Math.sqrt(z) + GAMMA * M1) / (2 * h1)
                    };

                    for (int i = 0; i < r2v.length; i++) {
                        double r2 = r2v[i];
                        double r1 = (M1 - h1 - M1 * r2 + h1 * r2) / (h2 - M1 * r2);

                        if (isFeasible(r1, r2, r12tol)) {
                            double fixedR1 = Math.max(Math.min(r1, 1.0), 0.0);
                            double fixedR2 = Math.max(Math.min(r2, 1.0), 0.0);
                            solutions.add(amap2_assemble(h1, h2, fixedR1, fixedR2, 1));
                        }
                    }
                }
            } else {
                double r2 = (h1 - M1 + h2 + GAMMA * M1) / h1;
                double r1 = (r2 + (h1 + h2 - h1 * r2) / M1 - 2) / (r2 - 1);

                if (isFeasible(r1, r2, r12tol)) {
                    double fixedR1 = Math.max(Math.min(r1, 1.0), 0.0);
                    double fixedR2 = Math.max(Math.min(r2, 1.0), 0.0);
                    solutions.add(amap2_assemble(h1, h2, fixedR1, fixedR2, 2));
                }
            }
        }

        return solutions;
    }

    private static boolean isFeasible(double r1, double r2, double tol) {
        return !Double.isNaN(r1) && !Double.isNaN(r2) && Double.isFinite(r1) && Double.isFinite(r2) &&
                r1 >= -tol && r1 <= 1 + tol &&
                r2 >= -tol && r2 <= 1 + tol;
    }

    public static MatrixCell amap2_assemble(double l1, double l2, double p1, double p2, int form) {
        MatrixCell amap = new MatrixCell(2);
        Matrix D0 = new Matrix(2, 2);
        Matrix D1 = new Matrix(2, 2);

        if (form == 1) {
            D0.set(0, 0, -1.0 / l1);
            D0.set(0, 1, p1 / l1);
            D0.set(1, 0, 0.0);
            D0.set(1, 1, -1.0 / l2);

            D1.set(0, 0, (1 - p1) / l1);
            D1.set(0, 1, 0.0);
            D1.set(1, 0, (1 - p2) / l2);
            D1.set(1, 1, p2 / l2);
        } else if (form == 2) {
            D0.set(0, 0, -1.0 / l1);
            D0.set(0, 1, p1 / l1);
            D0.set(1, 0, 0.0);
            D0.set(1, 1, -1.0 / l2);

            D1.set(0, 0, 0.0);
            D1.set(0, 1, (1 - p1) / l1);
            D1.set(1, 0, (1 - p2) / l2);
            D1.set(1, 1, p2 / l2);
        } else {
            throw new IllegalArgumentException("Invalid form: should be either 1 (gamma > 0) or 2 (gamma < 0)");
        }

        amap.set(0, D0);
        amap.set(1, D1);
        return amap;
    }

    public static Triple amap2_adjust_gamma(double M1, double M2, double M3, double GAMMA) {
        return amap2_adjust_gamma(M1, M2, M3, GAMMA, new double[]{10.0, 1.0, 10.0}, 3, 2);
    }

    /*
     * Shared deterministic search of methods 1, 2 and 4. The constants, the
     * evaluation order of every expression and the tie rules are the same in
     * the MATLAB, JAR, Python and C++ codebases (see amap2_adjust_gamma.m), so
     * all four return the same answer up to floating-point rounding. For fixed
     * (M2, M3) the optimal GAMMA is the target clamped into its feasible
     * interval, which removes GAMMA exactly; each remaining 1-D search is a
     * 101-point grid followed by 60 golden-section steps.
     */
    private static final int AMAP2_GRID = 100;
    private static final int AMAP2_GOLDEN = 60;
    private static final double INF = Double.POSITIVE_INFINITY;

    /**
     * Nearest feasible (M2, M3, GAMMA) for an AMAP(2).
     *
     * @param weights     weights of M2, M3, GAMMA (default {10, 1, 10})
     * @param method      1: search on (M2, M3, GAMMA); 2: keep M2, search on
     *                    (M3, GAMMA); 3: prioritize M2, M3, GAMMA in closed
     *                    form; 4: prioritize M2, GAMMA, M3
     * @param constraints methods 1 and 2: 2 uses the theoretical AMAP(2)
     *                    region, 1 additionally requires amap2_fitall_gamma to
     *                    return an AMAP(2) at the point
     */
    public static Triple amap2_adjust_gamma(double M1, double M2, double M3, double GAMMA,
                                             double[] weights, int method, int constraints) {
        double tol = 1e-2;
        if (weights == null) {
            weights = new double[]{10.0, 1.0, 10.0};
        }
        if (constraints != 1 && constraints != 2) {
            throw new IllegalArgumentException("amap2_adjust_gamma: invalid constraints option " + constraints);
        }
        if (method < 1 || method > 4) {
            throw new IllegalArgumentException("Invalid method for adjusting AMAP(2) characteristics");
        }
        if (method != 3 && (M2 == 0 || M3 == 0 || GAMMA == 0)) {
            throw new IllegalArgumentException("amap2_adjust_gamma: methods 1, 2 and 4 minimize a relative "
                    + "deviation, which is undefined when a target is zero; use method 3");
        }
        switch (method) {
            case 1:
                return adjustMethod1(M1, M2, M3, GAMMA, weights, constraints, tol);
            case 2:
                return adjustMethod2(M1, M2, M3, GAMMA, weights, constraints, tol);
            case 3:
                return adjustMethod3(M1, M2, M3, GAMMA, tol);
            default:
                return adjustMethod4(M1, M2, M3, GAMMA, weights, tol);
        }
    }

    private static Triple adjustMethod3(double M1, double M2, double M3, double GAMMA, double tol) {
        Map<Integer, Double> adjusted = Aph2_adjust.aph2_adjust(M1, M2, M3, "simple");
        double M2a = adjusted.get(0);
        double M3a = adjusted.get(1);
        double[] bounds = gammaBounds(M1, M2a, M3a, tol);
        double GAMMAa = Math.max(bounds[1], Math.min(GAMMA, bounds[2]));
        return new Triple(M2a, M3a, GAMMAa);
    }

    private static Triple adjustMethod4(final double M1, double M2, final double M3, final double GAMMA,
                                        final double[] w, final double tol) {
        double M1sq = M1 * M1;
        double scv = ((M2 - M1sq) / M1sq);
        final double M2a;
        double scva;
        if (scv < 0.5) {
            M2a = 1.5 * M1sq;
            scva = ((M2a - M1sq) / M1sq);
        } else {
            M2a = M2;
            scva = scv;
        }
        double M1cu = M1 * M1 * M1;
        double M3_lb;
        double M3_ub;
        if (scva <= 1) {
            double d = 1 - scva;
            M3_lb = 3 * M1cu * (3 * scva - 1 + Math.sqrt(2.0) * d * Math.sqrt(d));
            M3_ub = 6 * M1cu * scva;
        } else {
            M3_lb = 1.5 * M1cu * (1 + scva) * (1 + scva);
            M3_ub = INF;
        }
        if (Math.abs(M3_lb - M3_ub) < tol) {
            // exponential
            return new Triple(M2a, (M3_lb + M3_ub) / 2, 0.0);
        }
        DoubleUnaryOperator eval4 = new DoubleUnaryOperator() {
            @Override
            public double applyAsDouble(double M3x) {
                double[] gb = gammaBounds(M1, M2a, M3x, tol);
                if (gb[0] == 0.0) {
                    return INF;
                }
                double G = Math.max(gb[1], Math.min(GAMMA, gb[2]));
                double dd = M3x / M3 - 1;
                double e = G / GAMMA - 1;
                return w[1] * (dd * dd) + w[2] * (e * e);
            }
        };
        double lo = M3_lb + tol;
        double F = eval4.applyAsDouble(lo);
        double[] iv = trim(lo, M3_ub, M3, F, w[1]);
        double[] best = golden1d(eval4, iv[0], iv[1]);
        if (best[1] == INF) {
            throw new IllegalArgumentException("amap2_adjust_gamma: no feasible point found");
        }
        double M3a = best[0];
        double[] gb = gammaBounds(M1, M2a, M3a, tol);
        double GAMMAa = Math.max(gb[1], Math.min(GAMMA, gb[2]));
        return new Triple(M2a, M3a, GAMMAa);
    }

    private static Triple adjustMethod1(final double M1, final double M2, final double M3, final double GAMMA,
                                        final double[] w, final int constraints, final double tol) {
        if (w[0] <= 0 || w[1] <= 0) {
            throw new IllegalArgumentException("amap2_adjust_gamma: method 1 requires positive weights on M2 and M3");
        }
        // incumbent: the closed-form method 3 point
        Map<Integer, Double> adjusted = Aph2_adjust.aph2_adjust(M1, M2, M3, "simple");
        final double F = eval12(M1, M2, M3, GAMMA, w, constraints, tol, adjusted.get(0), adjusted.get(1), true);
        final double c2 = w[1] * w[1];
        DoubleUnaryOperator outer = new DoubleUnaryOperator() {
            @Override
            public double applyAsDouble(double M2x) {
                return inner1(M1, M2, M3, GAMMA, w, constraints, tol, F, c2, M2x)[0];
            }
        };
        double[] iv = trim(1.5 * (M1 * M1), INF, M2, F, w[0] * w[0]);
        double[] best = golden1d(outer, iv[0], iv[1]);
        if (best[1] == INF) {
            throw new IllegalArgumentException("amap2_adjust_gamma: no feasible point found");
        }
        double M2a = best[0];
        double M3a = inner1(M1, M2, M3, GAMMA, w, constraints, tol, F, c2, M2a)[1];
        return new Triple(M2a, M3a, gamma12(M1, GAMMA, tol, M2a, M3a));
    }

    /** Method 1: {value, argmin} of the best M3 at fixed M2. */
    private static double[] inner1(final double M1, final double M2, final double M3, final double GAMMA,
                                   final double[] w, final int constraints, final double tol,
                                   double F, double c2, final double M2x) {
        double n2 = M2x / (M1 * M1);
        if (n2 < 1.5) {
            return new double[]{INF, M2x};
        }
        double lo;
        double hi;
        if (n2 <= 2) {
            double[] b = m3Bounds(Math.min(n2, 2 - 1e-12));
            lo = b[0] * M1 * M2x;
            hi = b[1] * M1 * M2x;
        } else {
            lo = (1.5 * n2 + 1e-8) * M1 * M2x;
            hi = INF;
        }
        double[] iv = trim(lo, hi, M3, F, c2);
        if (iv[1] < iv[0]) {
            return new double[]{INF, iv[0]};
        }
        double[] best = golden1d(new DoubleUnaryOperator() {
            @Override
            public double applyAsDouble(double y) {
                return eval12(M1, M2, M3, GAMMA, w, constraints, tol, M2x, y, true);
            }
        }, iv[0], iv[1]);
        return new double[]{best[1], best[0]};
    }

    private static Triple adjustMethod2(final double M1, final double M2, final double M3, final double GAMMA,
                                        final double[] w, final int constraints, final double tol) {
        if (w[1] <= 0) {
            throw new IllegalArgumentException("amap2_adjust_gamma: method 2 requires a positive weight on M3");
        }
        // force feasibility of the second moment
        final double M2a = Math.max(1.5 * (M1 * M1), M2);
        // the M3 interval comes from the ADJUSTED second moment
        double n2 = M2a / (M1 * M1);
        double FM3;
        double M3_LB;
        double M3_UB;
        if (1.5 <= n2 && n2 < 2) {
            double[] b = m3Bounds(n2);
            FM3 = (b[0] + (b[1] - b[0]) / 2) * M1 * M2a;
            M3_LB = b[0] * M1 * M2a;
            M3_UB = b[1] * M1 * M2a;
        } else {
            FM3 = 1.5 * M2a * M2a / M1 + tol;
            M3_LB = FM3;
            M3_UB = INF;
        }
        double F = eval12(M1, M2, M3, GAMMA, w, constraints, tol, M2a, FM3, false);
        double[] iv = trim(M3_LB, M3_UB, M3, F, w[1] * w[1]);
        double[] best = golden1d(new DoubleUnaryOperator() {
            @Override
            public double applyAsDouble(double x) {
                return eval12(M1, M2, M3, GAMMA, w, constraints, tol, M2a, x, false);
            }
        }, iv[0], iv[1]);
        if (best[1] == INF) {
            throw new IllegalArgumentException("amap2_adjust_gamma: no feasible point found");
        }
        double M3a = best[0];
        return new Triple(M2a, M3a, gamma12(M1, GAMMA, tol, M2a, M3a));
    }

    /** Grid scan then golden section around the best grid point: {xbest, fbest}. */
    private static double[] golden1d(DoubleUnaryOperator h, double a, double b) {
        double fa = h.applyAsDouble(a);
        if (!(b > a)) {
            return new double[]{a, fa};
        }
        int kbest = 0;
        double fgrid = fa;
        for (int k = 1; k <= AMAP2_GRID; k++) {
            double fk = h.applyAsDouble(gridpt(a, b, k));
            if (fk < fgrid) {
                fgrid = fk;
                kbest = k;
            }
        }
        double xgrid = gridpt(a, b, kbest);
        if (fgrid == INF) {
            return new double[]{xgrid, fgrid};
        }
        double lo = gridpt(a, b, Math.max(kbest - 1, 0));
        double hi = gridpt(a, b, Math.min(kbest + 1, AMAP2_GRID));
        double r = (3 - Math.sqrt(5.0)) / 2;
        double c = lo + r * (hi - lo);
        double d = hi - r * (hi - lo);
        double fc = h.applyAsDouble(c);
        double fd = h.applyAsDouble(d);
        for (int it = 0; it < AMAP2_GOLDEN; it++) {
            if (fc <= fd) {
                hi = d;
                d = c;
                fd = fc;
                c = lo + r * (hi - lo);
                fc = h.applyAsDouble(c);
            } else {
                lo = c;
                c = d;
                fc = fd;
                d = hi - r * (hi - lo);
                fd = h.applyAsDouble(d);
            }
        }
        double xg;
        double fg;
        if (fc <= fd) {
            xg = c;
            fg = fc;
        } else {
            xg = d;
            fg = fd;
        }
        if (fg < fgrid) {
            return new double[]{xg, fg};
        }
        return new double[]{xgrid, fgrid};
    }

    private static double gridpt(double a, double b, int k) {
        if (k == AMAP2_GRID) {
            return b;
        }
        return a + ((b - a) * k) / AMAP2_GRID;
    }

    /**
     * Cuts [lo, hi] to the points whose own term c*(x/target-1)^2 does not
     * exceed the incumbent objective F (1% margin); without a finite incumbent
     * an unbounded interval is cut at ten times its scale.
     */
    private static double[] trim(double lo, double hi, double target, double F, double c) {
        if (F < INF) {
            double s = 1.01 * Math.sqrt(F / c);
            lo = Math.max(lo, target * (1 - s));
            hi = Math.min(hi, target * (1 + s));
        } else if (hi == INF) {
            hi = 10 * Math.max(lo, target);
        }
        return new double[]{lo, hi};
    }

    /** Normalized third-moment interval {l2, u2} of an AMAP(2), 3/2 <= n2 < 2. */
    private static double[] m3Bounds(double n2) {
        double p2 = 3 * (n2 - 2) / (3 * n2) * (-2 * Math.sqrt(3.0) / Math.sqrt(12 - 6 * n2) - 1);
        double a2 = (n2 - 2) / (p2 * (1 - n2) + Math.sqrt(p2 * p2 + (2 * p2 * (n2 - 2))));
        double l2 = 3 * (a2 + 1) / (a2 * p2 + 1) - (6 * a2) / (2 + a2 * p2 * (2 * a2 + 2));
        double u2 = 6 * (n2 - 1) / n2;
        return new double[]{l2, u2};
    }

    /**
     * Theoretical GAMMA interval intersected with [-1, 1-tol]:
     * {ok (1 or 0), lo, hi}.
     */
    private static double[] gammaInterval(double n2, double n3, double tol) {
        double lb;
        double ub;
        if (n2 < 2) {
            lb = -(n2 * (n3 - 6) + 6) / (3 * n2 - 6);
            double disc = n2 * n2 - ((2 * n2) * n3) / 3;
            if (disc < 0) {
                return new double[]{0.0, 0.0, 0.0};
            }
            double t = 0.5 * (n2 - 2) + 0.5 * Math.sqrt(disc);
            ub = -(2 * t * t) / (n2 - 2);
        } else if (n2 > 2) {
            if (n3 < 9 - 12 / n2) {
                lb = -(n2 * (n3 - 6) + 6) / (3 * n2 - 6);
            } else {
                double arg = n2 * (n2 * (18 * n2 + n3 * (n3 - 18) - 27) + 24 * n3);
                if (arg < 0) {
                    return new double[]{0.0, 0.0, 0.0};
                }
                double x1 = Math.sqrt(arg);
                double x2 = n2 * (n3 - 9);
                lb = (x2 - x1 + 12) / (x2 + x1 + 12);
            }
            ub = 1.0;
        } else {
            lb = -1.0;
            ub = 1.0;
        }
        double lo = Math.max(lb, -1.0);
        double hi = Math.min(ub, 1 - tol);
        return new double[]{lo <= hi ? 1.0 : 0.0, lo, hi};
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

    private static double gamma12(double M1, double GAMMA, double tol, double M2x, double M3x) {
        double[] gi = gammaInterval(M2x / (M1 * M1), M3x / (M1 * M2x), tol);
        return clamp(GAMMA, gi[1], gi[2]);
    }

    /** Squared objective of methods 1 and 2 with GAMMA eliminated. */
    private static double eval12(double M1, double M2, double M3, double GAMMA, double[] w,
                                 int constraints, double tol, double M2x, double M3x, boolean withM2) {
        double[] gi = gammaInterval(M2x / (M1 * M1), M3x / (M1 * M2x), tol);
        if (gi[0] == 0.0) {
            return INF;
        }
        double G = clamp(GAMMA, gi[1], gi[2]);
        if (constraints == 1 && amap2_fitall_gamma(M1, M2x, M3x, G).isEmpty()) {
            return INF;
        }
        double d3 = (M3x - M3) / M3 * w[1];
        double dg = (G - GAMMA) / GAMMA * w[2];
        if (withM2) {
            double d2 = (M2x - M2) / M2 * w[0];
            return (d2 * d2 + d3 * d3) + dg * dg;
        }
        return d3 * d3 + dg * dg;
    }

    /**
     * GAMMA interval of methods 3 and 4 (upper end shrunk by tol):
     * {ok (1 or 0), lb, ub}, ok 0 when a square-root argument is negative.
     */
    private static double[] gammaBounds(double M1, double M2a, double M3a, double tol) {
        double N2a = M2a / (M1 * M1);
        double N3a = M3a / (M2a * M1);
        double ok = 1.0;
        double lb;
        double ub;
        if (N2a < 2) {
            lb = -(N2a * (N3a - 6) + 6) / (3 * N2a - 6);
            double disc = N2a * N2a - ((2 * N2a) * N3a) / 3;
            if (disc < 0) {
                ok = 0.0;
            }
            double t = 0.5 * (N2a - 2) + 0.5 * Math.sqrt(disc);
            ub = -(2 * t * t) / (N2a - 2);
            ub = ub * (1 - tol);
        } else if (N3a < 9 - 12 / N2a) {
            lb = -(N2a * (N3a - 6) + 6) / (3 * N2a - 6);
            ub = 1 - tol;
        } else {
            double arg = N2a * (N2a * (18 * N2a + N3a * (N3a - 18) - 27) + 24 * N3a);
            if (arg < 0) {
                ok = 0.0;
            }
            double x1 = Math.sqrt(arg);
            double x2 = N2a * (N3a - 9);
            lb = (x2 - x1 + 12) / (x2 + x1 + 12);
            ub = 1 - tol;
        }
        return new double[]{ok, lb, ub};
    }
}
