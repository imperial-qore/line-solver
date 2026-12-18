/**
 * @file Markovian Arrival Process construction using block matrices
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * MAP(2) from three moments and an autocorrelation decay rate, as MATLAB
 * kpctoolbox/map/map_block.m.
 *
 * <p>The four rates of D0 = diag(-mu00-mu01, -mu10-mu11), D1 = [mu00 mu01; mu10 mu11]
 * are the Maple closed-form inverse of (E1, E2, E3, G2). The algebra below is
 * GENERATED, not typed: it is a mechanical image of the expression in
 * cpp/include/line/api/mam/map_block.h, which cpp/tools/matlab_expr_to_cpp.py
 * transcribed from map_block.m. It is evaluated in complex arithmetic, because the
 * shared radicand goes negative on feasible moment sets and the imaginary parts
 * cancel in the rates; a residual imaginary part above 1e-4 rejects the fit.
 *
 * <p>A rejected or infeasible fit falls back to a MAP matching E1 and E2 only: the
 * exponential below SCV 1, the balanced hyperexponential MAP(2) carrying G2 from SCV
 * 1 to 3, and a refusal at SCV &gt;= 3, where that fallback is not a MAP.
 */
public final class Map_block {
    private Map_block() {}

    /**
     * Identifier of the SCV &gt;= 3 refusal, LINE:numerical:Infeasible in all four
     * codebases (it was the generic LINE:input:Unspecified until 2026-12-14). The
     * KPC fitting callers match this id alone and rethrow anything else.
     */
    public static final ErrorId INFEASIBLE_ID = ErrorId.numerical("Infeasible");

    public static Matrix[] map_block(double E1, double E2, double E3, double G2, String OPT) {
        double actualE2 = E2;
        if (OPT != null && OPT.equalsIgnoreCase("scv")) {
            actualE2 = (1 + E2) * E1 * E1;
        }
        Cx[] mu = rates(new Cx(E1, 0.0), new Cx(actualE2, 0.0), new Cx(E3, 0.0), new Cx(G2, 0.0));
        for (Cx m : mu) {
            if (!isFinite(m.re) || !isFinite(m.im) || Math.abs(m.im) > 1e-4) {
                return fallback(E1, actualE2, G2);
            }
        }
        double mu00 = mu[0].re, mu10 = mu[1].re, mu01 = mu[2].re, mu11 = mu[3].re;
        if (mu00 < 0 || mu11 < 0 || mu01 < 0 || mu10 < 0) {
            return fallback(E1, actualE2, G2);
        }
        Matrix D0 = new Matrix(2, 2);
        D0.set(0, 0, -mu00 - mu01);
        D0.set(1, 1, -mu10 - mu11);
        Matrix D1 = new Matrix(2, 2);
        D1.set(0, 0, mu00);
        D1.set(0, 1, mu01);
        D1.set(1, 0, mu10);
        D1.set(1, 1, mu11);
        if (!Map_isfeasible.map_isfeasible(new MatrixCell(D0, D1))) {
            return fallback(E1, actualE2, G2);
        }
        return new Matrix[]{D0, D1};
    }

    public static Matrix[] map_block(double E1, double E2, double E3, double G2) {
        return map_block(E1, E2, E3, G2, null);
    }

    /**
     * map_block.m's fallback: match E1 and E2 only, carrying G2 in the switching
     * probability p = (1 - G2)/2 of D1 = -D0 [1-p p; p 1-p].
     */
    private static Matrix[] fallback(double E1, double E2, double G2) {
        double SCV = (E2 - E1 * E1) / (E1 * E1);
        if (SCV < 1) {
            Matrix D0 = new Matrix(1, 1);
            D0.set(0, 0, -1.0 / E1);
            Matrix D1 = new Matrix(1, 1);
            D1.set(0, 0, 1.0 / E1);
            return new Matrix[]{D0, D1};
        }
        double r = Math.sqrt(Math.max(-4 * E1 * E1 + 2 * E2, 0.0));
        double mu1 = E1 - r / 2;
        double mu2 = E1 + r / 2;
        if (!(mu1 > 0)) {
            throw new LineNumericalException(INFEASIBLE_ID,
                    "map_block: the moment set is infeasible for the exact fit, and the hyperexponential "
                            + "fallback is defined only below SCV 3, where its first branch mean "
                            + "E1 (1 - sqrt((SCV-1)/2)) is still positive. Supply a feasible third moment, "
                            + "or fit with map_mmpp2");
        }
        double p = 0.5 - 0.5 * G2;
        double[][] P = {{1 - p, p}, {p, 1 - p}};
        double[] d = {-1.0 / mu1, -1.0 / mu2};
        Matrix D0 = new Matrix(2, 2);
        D0.set(0, 0, d[0]);
        D0.set(1, 1, d[1]);
        Matrix D1 = new Matrix(2, 2);
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 2; j++) {
                D1.set(i, j, -d[i] * P[i][j]);
            }
        }
        return new Matrix[]{D0, D1};
    }

    private static boolean isFinite(double x) {
        return !Double.isNaN(x) && !Double.isInfinite(x);
    }

    /** A complex number; the arithmetic below follows fitdetail::Cplx of the C++ port. */
    private static final class Cx {
        final double re;
        final double im;

        Cx(double re, double im) {
            this.re = re;
            this.im = im;
        }
    }

    private static Cx ci(long v) {
        return new Cx((double) v, 0.0);
    }

    private static Cx add(Cx a, Cx b) {
        return new Cx(a.re + b.re, a.im + b.im);
    }

    private static Cx sub(Cx a, Cx b) {
        return new Cx(a.re - b.re, a.im - b.im);
    }

    private static Cx neg(Cx a) {
        return new Cx(-a.re, -a.im);
    }

    private static Cx mul(Cx a, Cx b) {
        return new Cx(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
    }

    /** IEEE division: a zero divisor yields a non-finite value, which rejects the fit. */
    private static Cx div(Cx a, Cx b) {
        double d = b.re * b.re + b.im * b.im;
        return new Cx((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d);
    }

    private static Cx pw(Cx b, int e) {
        Cx r = new Cx(1.0, 0.0);
        for (int i = 0; i < e; i++) {
            r = mul(r, b);
        }
        return r;
    }

    /** Principal square root. */
    private static Cx csqrt(Cx a) {
        if (a.im == 0.0) {
            if (a.re >= 0.0) {
                return new Cx(Math.sqrt(a.re), 0.0);
            }
            return new Cx(0.0, Math.sqrt(-a.re));
        }
        double r = Math.sqrt(a.re * a.re + a.im * a.im);
        double u = Math.sqrt((r + a.re) / 2.0);
        double v = Math.sqrt((r - a.re) / 2.0);
        if (a.im < 0.0) {
            v = -v;
        }
        return new Cx(u, v);
    }

    /** The four Maple rates {mu00, mu10, mu01, mu11}. */
    private static Cx[] rates(Cx E1, Cx E2, Cx E3, Cx G2) {
        // ---- BEGIN GENERATED (from map_block.h, map_block.m) ----
        final Cx cse30 = mul(ci(216), pw(E1, 7));
        final Cx cse20 = mul(cse30, pw(E2, 2));
        final Cx cse21 = mul(mul(ci(24), pw(E1, 5)), pw(E3, 3));
        final Cx cse24 = mul(mul(ci(6), E1), pw(E3, 3));
        final Cx cse28 = mul(ci(162), pw(E2, 7));
        final Cx cse29 = mul(ci(567), pw(E1, 2));
        final Cx cse31 = mul(mul(ci(270), E1), E3);
        final Cx cse34 = mul(ci(24), pw(E1, 4));
        final Cx cse35 = mul(ci(18), pw(E1, 2));
        final Cx cse47 = mul(ci(9), pw(E2, 4));
        final Cx cse18 = add(add(add(sub(sub(mul(cse34, E3), mul(mul(ci(27), pw(E1, 3)), pw(E2, 2))), mul(mul(cse35, E2), E3)), mul(mul(ci(18), E1), pw(E2, 3))), mul(pw(E3, 2), E1)), csqrt(add(sub(add(add(sub(sub(sub(add(add(sub(add(add(add(add(sub(mul(mul(neg(ci(243)), pw(E1, 6)), pw(E2, 4)), mul(cse24, pw(E2, 2))), cse28), mul(cse47, pw(E3, 2))), cse21), mul(mul(ci(648), pw(E1, 4)), pw(E2, 5))), mul(cse29, pw(E2, 6))), mul(cse20, E3)), mul(mul(mul(ci(144), pw(E1, 6)), pw(E3, 2)), E2)), mul(mul(mul(ci(756), pw(E1, 5)), pw(E2, 3)), E3)), mul(mul(mul(ci(270), pw(E1, 4)), pw(E3, 2)), pw(E2, 2))), mul(mul(mul(ci(12), pw(E1, 3)), pw(E3, 3)), E2)), mul(mul(mul(ci(810), pw(E1, 3)), E3), pw(E2, 4))), mul(mul(mul(ci(108), pw(E1, 2)), pw(E3, 2)), pw(E2, 3))), mul(cse31, pw(E2, 5))), mul(pw(E3, 4), pw(E1, 2)))));
        final Cx cse19 = add(sub(sub(add(sub(add(add(mul(mul(neg(ci(3)), pw(E3, 2)), pw(E2, 2)), mul(mul(ci(48), pw(E3, 2)), pw(E1, 4))), mul(mul(ci(81), pw(E2, 4)), pw(E1, 2))), mul(mul(mul(ci(36), pw(E3, 2)), pw(E1, 2)), E2)), mul(mul(mul(ci(90), pw(E2, 3)), E3), E1)), mul(mul(mul(ci(126), pw(E2, 2)), pw(E1, 3)), E3)), mul(ci(54), pw(E2, 5))), mul(mul(ci(2), E1), pw(E3, 3)));
        final Cx cse0 = div(mul(mul(mul(mul(ci(9072), pw(E1, 9)), pw(E2, 2)), E3), cse18), cse19);
        final Cx cse1 = div(mul(mul(mul(mul(ci(1512), pw(E1, 7)), pw(E2, 2)), E3), cse18), cse19);
        final Cx cse2 = div(mul(mul(mul(mul(ci(30), pw(E1, 2)), pw(E2, 4)), E3), cse18), cse19);
        final Cx cse3 = mul(div(mul(mul(mul(ci(12), E1), pw(E3, 3)), cse18), cse19), pw(E2, 2));
        final Cx cse4 = mul(mul(div(mul(mul(ci(2), E1), cse18), cse19), pw(E3, 2)), pw(E2, 3));
        final Cx cse5 = div(mul(mul(mul(ci(3456), pw(E1, 10)), pw(E3, 2)), cse18), cse19);
        final Cx cse6 = mul(div(mul(mul(mul(ci(378), E1), E3), cse18), cse19), pw(E2, 5));
        final Cx cse7 = div(mul(mul(mul(ci(576), pw(E1, 8)), pw(E3, 2)), cse18), cse19);
        final Cx cse50 = mul(ci(4), pw(E1, 2));
        final Cx cse8 = mul(div(mul(cse50, cse18), cse19), pw(E3, 4));
        final Cx cse9 = mul(div(mul(mul(ci(9), pw(E3, 2)), cse18), cse19), pw(E2, 4));
        final Cx cse10 = div(mul(mul(mul(ci(9), E1), pw(E2, 6)), cse18), cse19);
        final Cx cse17 = div(mul(ci(3), cse18), cse19);
        final Cx cse16 = mul(cse17, E3);
        final Cx cse11 = mul(cse16, pw(E2, 5));
        final Cx cse12 = div(mul(mul(ci(5832), pw(E1, 8)), cse18), cse19);
        final Cx cse13 = mul(div(mul(ci(486), cse18), cse19), pw(E2, 8));
        final Cx cse14 = mul(div(mul(ci(162), cse18), cse19), pw(E2, 7));
        final Cx cse15 = div(mul(mul(ci(972), pw(E1, 6)), cse18), cse19);
        final Cx cse22 = mul(mul(mul(ci(16), pw(E1, 5)), E3), E2);
        final Cx cse23 = mul(mul(ci(27), E1), pw(E2, 5));
        final Cx cse25 = mul(cse47, E3);
        final Cx cse26 = mul(ci(1728), pw(E1, 10));
        final Cx cse27 = mul(ci(1296), pw(E1, 9));
        final Cx cse32 = mul(ci(648), pw(E1, 3));
        final Cx cse33 = mul(ci(288), pw(E1, 8));
        final Cx cse36 = mul(ci(16), pw(E1, 7));
        final Cx cse37 = mul(ci(12), pw(E2, 4));
        final Cx cse38 = mul(ci(36), pw(E1, 3));
        final Cx cse39 = mul(ci(36), pw(E1, 5));
        final Cx cse40 = mul(ci(84), pw(E1, 4));
        final Cx cse41 = mul(ci(40), pw(E1, 5));
        final Cx cse42 = mul(ci(72), pw(E1, 6));
        final Cx cse43 = mul(ci(16), pw(E1, 3));
        final Cx cse44 = mul(ci(32), pw(E1, 7));
        final Cx cse45 = mul(ci(96), pw(E1, 5));
        final Cx cse46 = mul(ci(72), pw(E1, 2));
        final Cx cse48 = mul(ci(3), pw(E2, 2));
        final Cx cse49 = mul(ci(3), pw(E2, 5));
        final Cx mu00 = div(div(div(neg(sub(add(sub(add(sub(add(add(add(sub(add(sub(sub(add(sub(add(sub(add(sub(sub(add(sub(sub(add(add(add(add(sub(add(sub(add(add(add(add(add(sub(sub(sub(sub(add(sub(add(sub(sub(sub(add(add(add(sub(sub(sub(sub(sub(add(sub(add(sub(add(add(add(add(add(sub(sub(add(add(add(sub(sub(add(sub(add(add(div(mul(mul(mul(ci(6), pw(E3, 4)), pw(E2, 2)), cse18), cse19), mul(mul(ci(6), pw(E3, 3)), pw(E2, 2))), cse13), mul(mul(div(mul(mul(mul(ci(18), E1), pw(E3, 3)), cse18), cse19), pw(E2, 3)), G2)), mul(mul(div(mul(mul(mul(ci(5994), pw(E1, 3)), E3), cse18), cse19), pw(E2, 5)), G2)), mul(mul(div(mul(mul(mul(ci(810), E1), E3), cse18), cse19), pw(E2, 6)), G2)), mul(mul(div(mul(mul(mul(ci(216), pw(E1, 5)), pw(E3, 3)), cse18), cse19), E2), G2)), mul(mul(div(mul(mul(mul(ci(108), pw(E1, 3)), pw(E3, 3)), cse18), cse19), pw(E2, 2)), G2)), mul(mul(div(mul(mul(mul(ci(162), pw(E1, 2)), pw(E3, 2)), cse18), cse19), pw(E2, 4)), G2)), mul(div(mul(mul(mul(mul(ci(20088), pw(E1, 7)), pw(E2, 3)), E3), cse18), cse19), G2)), mul(mul(div(mul(mul(mul(ci(7776), pw(E1, 8)), pw(E3, 2)), cse18), cse19), E2), G2)), mul(cse0, G2)), mul(div(mul(mul(mul(ci(16848), pw(E2, 4)), E3), cse18), cse19), pw(E1, 5))), mul(cse5, G2)), mul(div(mul(mul(mul(ci(9504), pw(E1, 8)), pw(E3, 2)), cse18), cse19), E2)), cse0), mul(div(mul(mul(mul(ci(3024), pw(E1, 2)), pw(E3, 2)), cse18), cse19), pw(E2, 4))), mul(div(mul(mul(mul(ci(288), E1), pw(E3, 3)), cse18), cse19), pw(E2, 3))), mul(div(mul(mul(cse32, E3), cse18), cse19), pw(E2, 5))), mul(div(mul(mul(mul(ci(2430), E1), E3), cse18), cse19), pw(E2, 6))), mul(mul(div(mul(mul(mul(ci(6264), pw(E1, 6)), pw(E3, 2)), cse18), cse19), pw(E2, 2)), G2)), mul(mul(div(mul(mul(mul(ci(2052), pw(E1, 4)), pw(E3, 2)), cse18), cse19), pw(E2, 3)), G2)), mul(div(mul(mul(mul(ci(828), pw(E1, 3)), pw(E3, 3)), cse18), cse19), pw(E2, 2))), mul(mul(mul(div(mul(ci(3645), cse18), cse19), pw(E2, 7)), pw(E1, 2)), G2)), mul(div(mul(mul(mul(ci(3024), pw(E1, 6)), pw(E3, 2)), cse18), cse19), pw(E2, 2))), mul(div(mul(mul(mul(ci(5940), pw(E1, 4)), pw(E3, 2)), cse18), cse19), pw(E2, 3))), mul(div(mul(mul(mul(ci(3024), pw(E1, 5)), pw(E3, 3)), cse18), cse19), E2)), mul(mul(div(mul(mul(ci(10206), pw(E1, 4)), cse18), cse19), pw(E2, 6)), G2)), mul(mul(cse12, G2), pw(E2, 4))), mul(mul(div(mul(mul(ci(12636), pw(E1, 6)), cse18), cse19), G2), pw(E2, 5))), mul(mul(div(mul(mul(mul(ci(16524), pw(E2, 4)), E3), cse18), cse19), pw(E1, 5)), G2)), div(mul(mul(mul(mul(ci(24624), pw(E1, 7)), pw(E2, 3)), E3), cse18), cse19)), mul(cse13, G2)), mul(div(mul(mul(ci(168), pw(E1, 4)), cse18), cse19), pw(E3, 4))), mul(div(mul(mul(ci(135), pw(E3, 2)), cse18), cse19), pw(E2, 5))), div(mul(mul(mul(ci(1872), pw(E1, 7)), pw(E3, 3)), cse18), cse19)), mul(div(mul(mul(ci(12150), pw(E1, 4)), cse18), cse19), pw(E2, 6))), mul(cse12, pw(E2, 4))), mul(div(mul(mul(ci(4), E1), cse18), cse19), pw(E3, 5))), mul(mul(div(mul(ci(2187), cse18), cse19), pw(E2, 7)), pw(E1, 2))), mul(div(mul(mul(ci(15552), pw(E1, 6)), cse18), cse19), pw(E2, 5))), mul(mul(div(mul(mul(ci(132), pw(E1, 2)), cse18), cse19), pw(E3, 4)), E2)), mul(mul(div(mul(mul(ci(27), pw(E3, 2)), cse18), cse19), pw(E2, 5)), G2)), mul(div(mul(mul(mul(ci(144), pw(E1, 7)), pw(E3, 3)), cse18), cse19), G2)), cse5), mul(mul(mul(ci(27), E3), pw(E2, 5)), G2)), mul(mul(ci(5184), pw(E1, 5)), pw(E2, 4))), mul(mul(ci(4536), pw(E1, 7)), pw(E2, 3))), mul(mul(ci(576), pw(E1, 7)), pw(E3, 2))), mul(mul(ci(81), E3), pw(E2, 5))), mul(cse26, E3)), mul(cse27, pw(E2, 2))), mul(mul(cse26, G2), E3)), mul(mul(cse27, G2), pw(E2, 2))), mul(mul(mul(ci(5616), pw(E1, 8)), E2), E3)), mul(mul(mul(ci(2592), pw(E1, 7)), pw(E2, 3)), G2)), mul(mul(mul(ci(5832), pw(E1, 6)), pw(E2, 2)), E3)), mul(mul(mul(ci(1080), pw(E1, 5)), pw(E3, 2)), E2)), mul(mul(mul(ci(1944), pw(E1, 5)), G2), pw(E2, 4))), mul(mul(mul(ci(2160), pw(E1, 4)), pw(E2, 3)), E3)), mul(mul(cse32, pw(E3, 2)), pw(E2, 2))), mul(mul(cse32, pw(E2, 5)), G2)), mul(mul(mul(ci(24), pw(E1, 2)), pw(E3, 3)), E2)), mul(mul(mul(ci(54), pw(E1, 2)), E3), pw(E2, 4))), mul(mul(mul(ci(126), E1), pw(E3, 2)), pw(E2, 3))), mul(mul(mul(ci(81), E1), pw(E2, 6)), G2)), mul(cse34, pw(E3, 3))), mul(mul(ci(2430), pw(E1, 3)), pw(E2, 5))), mul(mul(ci(405), E1), pw(E2, 6))), mul(mul(mul(mul(ci(3888), pw(E1, 8)), E2), G2), E3)), mul(mul(mul(mul(ci(3456), pw(E1, 6)), E3), G2), pw(E2, 2))), mul(mul(mul(mul(ci(1512), pw(E1, 4)), E3), pw(E2, 3)), G2)), mul(mul(mul(mul(ci(324), pw(E1, 2)), E3), G2), pw(E2, 4)))), sub(mul(mul(ci(2), E3), E1), cse48)), add(add(sub(sub(mul(mul(ci(24), E3), pw(E1, 3)), mul(mul(ci(27), pw(E2, 2)), pw(E1, 2))), mul(mul(mul(ci(18), E3), E2), E1)), pw(E3, 2)), mul(ci(18), pw(E2, 3)))), sub(sub(add(add(add(sub(sub(add(mul(neg(ci(12)), pw(E1, 4)), mul(mul(div(mul(ci(24), cse18), cse19), pw(E1, 4)), E3)), mul(mul(div(mul(ci(36), cse18), cse19), pw(E1, 3)), pw(E2, 2))), mul(mul(mul(div(mul(ci(18), cse18), cse19), pw(E1, 2)), E2), E3)), mul(mul(ci(12), E2), pw(E1, 2))), mul(mul(div(mul(ci(2), cse18), cse19), pw(E3, 2)), E1)), mul(mul(div(mul(ci(27), cse18), cse19), E1), pw(E2, 3))), mul(cse16, pw(E2, 2))), cse48));
        final Cx mu10 = mul(mul(cse17, sub(mul(ci(2), pw(E1, 2)), E2)), sub(G2, ci(1)));
        final Cx mu01 = div(mul(ci(9), sub(add(add(sub(sub(add(sub(add(sub(sub(sub(add(sub(sub(sub(add(sub(add(sub(add(add(sub(add(add(sub(add(add(add(add(sub(add(sub(sub(mul(cse36, E3), mul(mul(cse37, G2), pw(E1, 2))), mul(mul(ci(12), pw(E2, 3)), pw(E1, 4))), mul(cse49, G2)), cse49), cse4), mul(cse10, G2)), mul(cse11, G2)), mul(cse37, pw(E1, 2))), mul(div(mul(mul(cse38, pw(E2, 5)), cse18), cse19), G2)), mul(div(mul(mul(cse39, pw(E2, 4)), cse18), cse19), G2)), cse2), mul(mul(div(mul(cse40, cse18), cse19), E3), pw(E2, 3))), mul(mul(div(mul(cse41, cse18), cse19), pw(E3, 2)), E2)), mul(div(mul(cse38, cse18), cse19), pw(E2, 5))), cse10), mul(mul(div(mul(cse42, cse18), cse19), E3), pw(E2, 2))), div(mul(mul(mul(cse43, pw(E3, 2)), pw(E2, 2)), cse18), cse19)), mul(div(mul(mul(cse44, pw(E3, 2)), cse18), cse19), G2)), mul(cse4, G2)), mul(cse2, G2)), mul(div(mul(cse44, cse18), cse19), pw(E3, 2))), mul(div(mul(mul(mul(cse43, pw(E2, 2)), pw(E3, 2)), cse18), cse19), G2)), mul(div(mul(mul(mul(cse41, E2), pw(E3, 2)), cse18), cse19), G2)), mul(div(mul(cse39, cse18), cse19), pw(E2, 4))), cse11), mul(div(mul(mul(mul(cse40, pw(E2, 3)), E3), cse18), cse19), G2)), mul(div(mul(mul(mul(cse42, pw(E2, 2)), E3), cse18), cse19), G2)), mul(mul(mul(ci(4), pw(E2, 2)), pw(E1, 3)), E3)), mul(mul(cse36, G2), E3)), cse22), mul(mul(mul(ci(12), G2), pw(E2, 3)), pw(E1, 4))), mul(cse22, G2)), mul(mul(mul(mul(ci(4), pw(E1, 3)), G2), E3), pw(E2, 2)))), add(add(add(add(sub(sub(sub(add(add(sub(sub(sub(add(sub(add(sub(add(add(mul(mul(neg(ci(48)), pw(E1, 5)), pw(E3, 2)), div(mul(mul(cse45, pw(E3, 3)), cse18), cse19)), mul(mul(mul(ci(108), pw(E1, 4)), E3), pw(E2, 2))), mul(div(mul(mul(mul(ci(396), pw(E1, 4)), pw(E3, 2)), cse18), cse19), pw(E2, 2))), mul(mul(cse38, pw(E3, 2)), E2)), mul(div(mul(mul(mul(ci(72), pw(E1, 3)), pw(E3, 3)), cse18), cse19), E2)), mul(div(mul(mul(mul(ci(540), pw(E2, 4)), E3), cse18), cse19), pw(E1, 3))), mul(mul(ci(54), pw(E1, 3)), pw(E2, 4))), mul(mul(cse46, pw(E2, 3)), E3)), mul(div(mul(mul(ci(243), pw(E1, 2)), cse18), cse19), pw(E2, 6))), mul(div(mul(mul(mul(ci(288), pw(E1, 2)), pw(E3, 2)), cse18), cse19), pw(E2, 3))), cse8), mul(mul(mul(ci(6), E1), pw(E3, 2)), pw(E2, 2))), cse6), cse3), cse23), cse9), cse14), cse25));
        final Cx mu11 = div(neg(add(sub(add(add(add(add(sub(sub(add(add(add(add(sub(add(add(sub(add(sub(sub(add(add(add(sub(sub(sub(add(add(add(sub(add(sub(sub(sub(sub(sub(add(sub(sub(sub(add(sub(sub(add(sub(sub(sub(add(sub(sub(add(sub(add(mul(mul(mul(neg(ci(60)), pw(E1, 3)), pw(E3, 2)), E2), mul(mul(mul(ci(198), pw(E1, 2)), pw(E2, 3)), E3)), mul(mul(mul(ci(288), pw(E1, 4)), E3), pw(E2, 2))), cse25), mul(mul(cse47, G2), E3)), mul(mul(mul(mul(ci(324), pw(E1, 4)), G2), E3), pw(E2, 2))), mul(mul(mul(mul(ci(90), pw(E1, 2)), G2), pw(E2, 3)), E3)), mul(mul(ci(189), E1), pw(E2, 5))), mul(mul(mul(ci(12), E1), pw(E3, 2)), pw(E2, 2))), mul(mul(cse33, G2), E3)), mul(mul(cse30, G2), pw(E2, 2))), mul(mul(mul(ci(216), pw(E1, 6)), E3), E2)), mul(mul(mul(ci(324), pw(E1, 5)), pw(E2, 3)), G2)), mul(mul(mul(ci(162), pw(E1, 3)), G2), pw(E2, 4))), mul(cse23, G2)), div(mul(mul(mul(ci(120), pw(E1, 5)), pw(E3, 3)), cse18), cse19)), cse14), mul(div(mul(mul(mul(ci(84), pw(E1, 3)), pw(E3, 3)), cse18), cse19), E2)), mul(div(mul(mul(ci(81), pw(E1, 2)), cse18), cse19), pw(E2, 6))), cse8), cse9), cse7), mul(cse15, pw(E2, 4))), mul(div(mul(mul(mul(ci(216), pw(E1, 4)), pw(E3, 2)), cse18), cse19), pw(E2, 2))), mul(div(mul(mul(mul(ci(306), pw(E1, 2)), pw(E3, 2)), cse18), cse19), pw(E2, 3))), cse6), cse3), mul(div(mul(mul(ci(1134), pw(E1, 4)), cse18), cse19), pw(E2, 5))), mul(div(mul(cse28, cse18), cse19), G2)), mul(mul(div(mul(mul(mul(ci(1458), pw(E1, 3)), E3), cse18), cse19), G2), pw(E2, 4))), mul(mul(div(mul(mul(cse46, pw(E3, 2)), cse18), cse19), G2), pw(E2, 3))), mul(mul(div(mul(cse24, cse18), cse19), G2), pw(E2, 2))), mul(mul(cse15, G2), pw(E2, 4))), mul(div(mul(cse21, cse18), cse19), G2)), div(mul(mul(mul(mul(ci(1836), pw(E1, 5)), pw(E2, 3)), E3), cse18), cse19)), mul(mul(div(mul(mul(ci(1620), pw(E1, 4)), cse18), cse19), G2), pw(E2, 5))), mul(mul(div(mul(mul(ci(891), pw(E1, 2)), cse18), cse19), pw(E2, 6)), G2)), mul(mul(mul(div(mul(ci(9), cse18), cse19), pw(E3, 2)), pw(E2, 4)), G2)), mul(cse7, G2)), mul(mul(div(mul(mul(mul(ci(540), pw(E1, 4)), pw(E3, 2)), cse18), cse19), G2), pw(E2, 2))), mul(mul(div(mul(mul(mul(ci(24), pw(E1, 3)), pw(E3, 3)), cse18), cse19), G2), E2)), mul(mul(div(mul(cse31, cse18), cse19), G2), pw(E2, 5))), cse1), div(mul(mul(mul(mul(ci(720), pw(E1, 6)), E2), pw(E3, 2)), cse18), cse19)), mul(div(mul(mul(mul(mul(ci(2592), pw(E1, 5)), pw(E2, 3)), E3), cse18), cse19), G2)), mul(cse1, G2)), mul(div(mul(mul(mul(mul(ci(1008), pw(E1, 6)), E2), pw(E3, 2)), cse18), cse19), G2)), mul(mul(mul(mul(ci(504), pw(E1, 6)), E3), E2), G2)), mul(cse45, pw(E3, 2))), mul(mul(ci(378), pw(E1, 3)), pw(E2, 4))), mul(cse33, E3)), cse20), mul(cse50, pw(E3, 3)))), add(add(add(add(sub(add(sub(sub(sub(sub(add(add(sub(add(sub(add(sub(add(add(sub(add(mul(mul(neg(ci(96)), pw(E3, 2)), pw(E1, 6)), div(mul(mul(mul(ci(192), pw(E1, 6)), pw(E3, 3)), cse18), cse19)), mul(mul(div(mul(mul(ci(648), pw(E1, 5)), cse18), cse19), pw(E3, 2)), pw(E2, 2))), mul(mul(mul(ci(108), E3), pw(E2, 2)), pw(E1, 5))), mul(mul(div(mul(mul(ci(702), pw(E1, 4)), cse18), cse19), E3), pw(E2, 4))), mul(div(mul(mul(mul(ci(192), pw(E1, 4)), pw(E3, 3)), cse18), cse19), E2)), mul(mul(mul(ci(72), pw(E3, 2)), pw(E1, 4)), E2)), mul(mul(ci(4), pw(E3, 3)), pw(E1, 3))), mul(div(mul(mul(ci(8), pw(E1, 3)), cse18), cse19), pw(E3, 4))), mul(div(mul(mul(ci(243), pw(E1, 3)), cse18), cse19), pw(E2, 6))), mul(mul(div(mul(mul(ci(594), pw(E1, 3)), cse18), cse19), pw(E3, 2)), pw(E2, 3))), mul(div(mul(mul(cse35, pw(E3, 3)), cse18), cse19), pw(E2, 2))), mul(mul(ci(81), pw(E2, 5)), pw(E1, 2))), div(mul(mul(mul(cse29, pw(E2, 5)), E3), cse18), cse19)), div(mul(mul(mul(mul(ci(2), E1), pw(E3, 4)), E2), cse18), cse19)), mul(mul(div(mul(mul(ci(81), E1), cse18), cse19), pw(E3, 2)), pw(E2, 4))), div(mul(mul(mul(ci(162), E1), pw(E2, 7)), cse18), cse19)), mul(mul(mul(ci(54), E3), pw(E2, 4)), E1)), mul(mul(div(mul(ci(54), cse18), cse19), E3), pw(E2, 6))), mul(ci(54), pw(E2, 6))), mul(mul(ci(3), pw(E2, 3)), pw(E3, 2))), mul(div(mul(mul(ci(3), pw(E3, 3)), cse18), cse19), pw(E2, 3))));
        // ---- END GENERATED ----
        return new Cx[]{mu00, mu10, mu01, mu11};
    }
}
