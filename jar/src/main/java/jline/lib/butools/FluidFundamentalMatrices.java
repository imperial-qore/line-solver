package jline.lib.butools;

import java.util.HashMap;
import java.util.Map;

import org.apache.commons.math3.util.FastMath;

import jline.util.matrix.Matrix;

public final class FluidFundamentalMatrices {
    private FluidFundamentalMatrices() {}

    public static Map<String, Matrix> FluidFundamentalMatrices(
            Matrix Fpp, Matrix Fpm, Matrix Fmp, Matrix Fmm,
            Double precision_, Integer maxNumIt_, String method_) {
        Matrix Psi = Matrix.singleton(0.0);
        double precision = precision_ != null ? precision_ : 1e-14;
        int maxNumIt = maxNumIt_ != null ? maxNumIt_ : 150;
        String method = method_ != null ? method_ : "ADDA";
        int numit = 0;
        if (Fpp.getNumRows() == 0) {
            Psi = new Matrix(0, Fmm.getNumRows());
        } else if ("CR".equals(method)) {
            // Optimized cyclic reduction (Bini, Meini, Steffe, Van Houdt), as in
            // BUTools FluidFundamentalMatrices.m and fluid.py.
            int sp = Fpp.getNumRows();
            int sm = Fmm.getNumRows();
            int n = sp + sm;
            Matrix F = new Matrix(n, n);
            setBlock(F, Fpp, 0, 0);
            setBlock(F, Fpm, 0, sp);
            setBlock(F, Fmp, sp, 0);
            setBlock(F, Fmm, sp, sp);
            double lambda = Double.NEGATIVE_INFINITY;
            for (int i = 0; i < n; i++) {
                lambda = FastMath.max(lambda, -F.get(i, i));
            }
            Matrix I = Matrix.eye(n);
            Matrix scaledF = F.copy();
            scaledF.scaleEq(1.0 / lambda);
            Matrix Pf = I.add(1.0, scaledF);

            // A1 = [Pf(+,+)/2, 0; Pf(-,+), 0]
            Matrix A1 = new Matrix(n, n);
            Matrix Ppp = block(Pf, 0, sp, 0, sp);
            Ppp.scaleEq(0.5);
            setBlock(A1, Ppp, 0, 0);
            setBlock(A1, block(Pf, sp, n, 0, sp), sp, 0);
            Matrix A1hat = A1.copy();
            Matrix R1 = Matrix.eye(sp);
            R1.scaleEq(0.5);
            // N = [Pf(+,-)/2; Pf(-,-)]
            Matrix N = new Matrix(n, sm);
            Matrix Ppm = block(Pf, 0, sp, sp, n);
            Ppm.scaleEq(0.5);
            setBlock(N, Ppm, 0, 0);
            setBlock(N, block(Pf, sp, n, sp, n), sp, 0);
            Matrix N0 = N.copy();  // the right-hand side of Ghat, before N is iterated

            while (FastMath.min(Matrix.infNorm(R1), Matrix.infNorm(N)) > precision && numit < maxNumIt) {
                Matrix Xmat = I.add(-1.0, A1).inv();
                Matrix B = Xmat.mult(N);
                Matrix S1 = block(Xmat, sp, n, 0, sp).mult(R1);
                Matrix U = R1.mult(block(B, 0, sp, 0, sm));
                // A1 += [N*S1, [U; 0]]
                Matrix NS1 = N.mult(S1);
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < sp; j++) {
                        A1.set(i, j, A1.get(i, j) + NS1.get(i, j));
                    }
                }
                for (int i = 0; i < sp; i++) {
                    for (int j = 0; j < sm; j++) {
                        A1.set(i, sp + j, A1.get(i, sp + j) + U.get(i, j));
                        A1hat.set(i, sp + j, A1hat.get(i, sp + j) + U.get(i, j));
                    }
                }
                N = N.mult(block(B, sp, n, 0, sm));
                R1 = R1.mult(block(Xmat, 0, sp, 0, sp)).mult(R1);
                numit++;
            }
            Matrix Ghat = I.add(-1.0, A1hat).inv().mult(N0);
            Psi = block(Ghat, 0, sp, 0, sm);
        } else if ("ADDA".equals(method) || "SDA".equals(method)) {
            Matrix A = Fpp.copy();
            A.scaleEq(-1.0);
            Matrix B = Fpm.copy();
            Matrix C = Fmp.copy();
            Matrix D = Fmm.copy();
            D.scaleEq(-1.0);
            Matrix diag_A = Matrix.singleton(0.0);
            Matrix.extractDiag(A, diag_A);
            double gamma1 = diag_A.elementMax();
            Matrix diag_D = Matrix.singleton(0.0);
            Matrix.extractDiag(D, diag_D);
            double gamma2 = diag_D.elementMax();
            if ("SDA".equals(method)) {
                gamma1 = FastMath.max(gamma1, gamma2);
                gamma2 = gamma1;
            }
            int sA = A.getNumRows();
            int sD = D.getNumRows();
            Matrix IA = Matrix.eye(sA);
            Matrix ID = Matrix.eye(sD);
            Matrix gamma2IA = IA.copy();
            gamma2IA.scaleEq(gamma2);
            Matrix gamma1ID = ID.copy();
            gamma1ID.scaleEq(gamma1);
            A = A.add(1.0, gamma2IA);
            D = D.add(1.0, gamma1ID);
            Matrix Dginv = D.inv();
            Matrix Vginv = D.add(-1.0, C.mult(A.inv()).mult(B)).inv();
            Matrix Wginv = A.add(-1.0, B.mult(Dginv).mult(C)).inv();
            Matrix gammaVginv = Vginv.copy();
            gammaVginv.scaleEq(gamma1 + gamma2);
            Matrix Eg = ID.add(-1.0, gammaVginv);
            Matrix gammaWginV = Wginv.copy();
            gammaWginV.scaleEq(gamma1 + gamma2);
            Matrix Fg = IA.add(-1.0, gammaWginV);
            Matrix Gg = Dginv.mult(C).mult(Wginv);
            Gg.scaleEq(gamma1 + gamma2);
            Matrix Hg = Wginv.mult(B).mult(Dginv);
            Hg.scaleEq(gamma1 + gamma2);

            double diff = 1.0;
            while (diff > precision && numit < maxNumIt) {
                Vginv = Eg.mult(ID.add(-1.0, Gg.mult(Hg)).inv());
                Wginv = Fg.mult(IA.add(-1.0, Hg.mult(Gg)).inv());
                Gg = Gg.add(1.0, Vginv.mult(Gg).mult(Fg));
                Hg = Hg.add(1.0, Wginv.mult(Hg).mult(Eg));
                Eg = Vginv.mult(Eg);
                Fg = Wginv.mult(Fg);
                double neg = Matrix.firstNorm(Eg);
                double nfg = Matrix.firstNorm(Fg);
                if ("ADDA".equals(method)) {
                    double eta = FastMath.sqrt(nfg / neg);
                    Eg.scaleEq(eta);
                    Fg.scaleEq(1 / eta);
                    diff = neg * nfg;
                } else {
                    diff = FastMath.min(neg, nfg);
                }
                numit++;
            }
            Psi = Hg;
        }

        Map<String, Matrix> result = new HashMap<String, Matrix>();
        result.put("P", Psi);
        result.put("K", Fpp.add(1.0, Psi.mult(Fmp)));
        result.put("U", Fmm.add(1.0, Fmp.mult(Psi)));

        return result;
    }

    /** Copy of rows [r0, r1) and columns [c0, c1) of {@code M}. */
    private static Matrix block(Matrix M, int r0, int r1, int c0, int c1) {
        Matrix out = new Matrix(r1 - r0, c1 - c0);
        for (int i = r0; i < r1; i++) {
            for (int j = c0; j < c1; j++) {
                out.set(i - r0, j - c0, M.get(i, j));
            }
        }
        return out;
    }

    /** Writes {@code src} into {@code dst} with its top-left corner at (r0, c0). */
    private static void setBlock(Matrix dst, Matrix src, int r0, int c0) {
        for (int i = 0; i < src.getNumRows(); i++) {
            for (int j = 0; j < src.getNumCols(); j++) {
                dst.set(r0 + i, c0 + j, src.get(i, j));
            }
        }
    }
}
