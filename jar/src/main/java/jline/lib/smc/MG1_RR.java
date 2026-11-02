/**
 * @file Ramaswami Reduction for M/G/1-type Markov chains
 *
 * Port of MG1_RR.m with MG1_RR_Btemp.m, MG1_RR_tempB.m, MG1_RR_BtempFFT.m and
 * MG1_RR_tempBFFT.m (SMCSolver; Bini, Meini, Ramaswami).
 *
 * @since LINE 3.1.0
 */
package jline.lib.smc;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.io.InputOutput;
import jline.util.matrix.Matrix;

import static jline.lib.smc.MG1Dense.*;

public final class MG1_RR {
    private MG1_RR() {}

    static final List<String> MODES = Arrays.asList("Direct", "DispStruct", "DispStructFFT");

    /**
     * Minimal nonnegative solution of G = A0 + A1 G + ... + A_max G^max, A = [A0 A1 ... A_max],
     * by Ramaswami reduction.
     *
     * <p>Optional name/value pairs: {@code Mode} ('Direct' (default), 'DispStruct',
     * 'DispStructFFT'), {@code MaxNumIt} (50), {@code Verbose} (0). The chain is reduced to a
     * QBD whose level is N blocks wide and cyclic reduction runs on it in Sherman-Morrison-
     * Woodbury form; 'Direct' stores the N*m x N*m matrix B outright, the displacement modes
     * keep it as B = L(b) + L(c1) L(Z r1)' + L(c2) L(Z r2)', and 'DispStructFFT' evaluates the
     * block-Toeplitz products through FFTs.</p>
     */
    public static Matrix mg1_rr(Matrix A, Object... optParams) {
        Map<String, Object> defaults = new HashMap<String, Object>();
        defaults.put("Mode", "Direct");
        defaults.put("MaxNumIt", 50);
        defaults.put("Verbose", 0);
        Map<String, String> types = new HashMap<String, String>();
        types.put("Mode", "char");
        types.put("MaxNumIt", "numeric");
        types.put("Verbose", "numeric");
        Map<String, List<String>> values = new HashMap<String, List<String>>();
        values.put("Mode", MODES);
        Map<String, Object> o = ParseOptPara.parse(defaults, optParams, types, values);
        return mg1_rr(A, (String) o.get("Mode"), ((Number) o.get("MaxNumIt")).intValue(),
                ((Number) o.get("Verbose")).intValue());
    }

    /** The displacement representation of B, carried by its generators only. */
    private static final class Disp {
        final int N, m;
        final boolean fft;
        double[][] b, c1, c2, r1, r2;

        Disp(int N, int m, boolean fft) {
            this.N = N;
            this.m = m;
            this.fft = fft;
            b = zeros(N * m, m);
            c1 = zeros(N * m, m);
            c2 = zeros(N * m, m);
            r1 = zeros(N * m, m);
            r2 = zeros(N * m, m);
        }

        /** Zr' as a sequence, transposed blocks: Zr_0 = 0, Zr_j = r_{j-1}. */
        private List<double[][]> zrT(double[][] r) {
            List<double[][]> out = new ArrayList<double[][]>(N);
            out.add(zeros(m, m));
            for (int j = 1; j < N; j++) out.add(transpose(sub(r, (j - 1) * m, m, 0, m)));
            return out;
        }

        private static List<double[][]> reversed(List<double[][]> x) {
            List<double[][]> out = new ArrayList<double[][]>(x);
            java.util.Collections.reverse(out);
            return out;
        }

        /** L(x) P for P with N*m rows: block i = sum_{l<=i} x_{i-l} P_l. */
        private double[][] lTimes(double[][] x, double[][] P) {
            List<double[][]> z = blockConv(rowBlocks(x, m), rowBlocks(P, m), fft);
            return vcat(z.subList(0, N).toArray(new double[0][][]));
        }

        /** L(Z r)' P: block i = sum_j Zr_j' P_{i+j}. */
        private double[][] lzrTTimes(double[][] r, double[][] P) {
            List<double[][]> z = blockConv(reversed(zrT(r)), rowBlocks(P, m), fft);
            return vcat(z.subList(N - 1, 2 * N - 1).toArray(new double[0][][]));
        }

        /** P L(x) for P with N*m columns: block l = sum_k P_{l+k} x_k. */
        private double[][] timesL(double[][] P, double[][] x) {
            List<double[][]> z = blockConv(colBlocks(P, m), reversed(rowBlocks(x, m)), fft);
            return hcat(z.subList(N - 1, 2 * N - 1).toArray(new double[0][][]));
        }

        /** P L(Z r)': block l = sum_{i<=l} P_i Zr_{l-i}'. */
        private double[][] timesLzrT(double[][] P, double[][] r) {
            List<double[][]> z = blockConv(colBlocks(P, m), zrT(r), fft);
            return hcat(z.subList(0, N).toArray(new double[0][][]));
        }

        /** B * temp, MG1_RR_Btemp.m (MG1_RR_BtempFFT.m when fft). */
        double[][] right(double[][] temp) {
            double[][] out = lTimes(c1, lzrTTimes(r1, temp));
            out = add(out, lTimes(c2, lzrTTimes(r2, temp)));
            return add(out, lTimes(b, temp));
        }

        /** temp * B, MG1_RR_tempB.m (MG1_RR_tempBFFT.m when fft). */
        double[][] left(double[][] temp) {
            double[][] out = timesLzrT(timesL(temp, c1), r1);
            out = add(out, timesLzrT(timesL(temp, c2), r2));
            return add(out, timesL(temp, b));
        }
    }

    public static Matrix mg1_rr(Matrix A, String mode, int maxNumIt, int verbose) {
        if (!MODES.contains(mode)) {
            throw new IllegalArgumentException("MG1_RR: Mode '" + mode + "' is not one of " + MODES);
        }
        Matrix Geg = MG1_EG.mg1_eg(A, verbose == 1);
        if (Geg != null) {
            return Geg;
        }
        double[][] Dfull = of(A);
        int m = rows(Dfull);
        int N = cols(Dfull) / m - 1;
        if (N < 1) {
            throw new IllegalArgumentException("MG1_RR: the sequence needs at least two blocks");
        }
        double[][] I = eye(m);
        double[][] D0 = blk(Dfull, 0, m);
        double[][] vT = sub(Dfull, 0, m, m, N * m);
        double[][] vTorig = copy(vT);
        double[][] uhat = zeros(N * m, m);
        put(uhat, 0, 0, I);

        int numit = 0;
        double check;
        if ("Direct".equals(mode)) {
            double[][] B = zeros(N * m, N * m);
            for (int i = 0; i + m < N * m; i++) B[m + i][i] = 1.0;
            check = Math.min(normInf(B), normInf(D0));
            while (check > 1e-15 && numit < maxNumIt) {
                numit++;
                double[][] S = inv(sub(I, mul(vT, uhat)));
                double[][] T = mul(S, mul(vT, zzt(uhat, m)));
                double[][] mid = add(add(mul(S, sub(vT, 0, m, 0, m)), T), I);
                double[][] newD0 = mul(mul(D0, mid), D0);
                double[][] newB = mul(B, add(B, mul(uhat, mul(S, mul(vT, B)))));
                double[][] newuhat = add(uhat, mul(B, mul(mul(uhat, mid), D0)));
                double[][] newvT = add(vT, mul(mul(mul(D0, S), vT), B));
                B = newB;
                vT = newvT;
                uhat = newuhat;
                D0 = newD0;
                check = Math.min(normInf(B), normInf(D0));
                if (verbose == 1) {
                    System.out.printf("Check value of iteration %d equals %g \n", numit, check);
                }
            }
        } else {
            if (N < 2) {
                throw new IllegalArgumentException("MG1_RR: Mode '" + mode
                        + "' needs at least three blocks A0, A1, A2; use Mode 'Direct'");
            }
            Disp B = new Disp(N, m, "DispStructFFT".equals(mode));
            put(B.b, m, 0, I);
            boolean first = true;
            check = Math.min(sumAll(B.b), normInf(D0));
            while ((check > 1e-15 || first) && numit < maxNumIt) {
                numit++;
                first = false;
                // step 1
                double[][] S = inv(sub(I, mul(vT, uhat)));
                double[][] T = mul(S, mul(vT, zzt(uhat, m)));
                double[][] mid = add(add(mul(S, sub(vT, 0, m, 0, m)), T), I);
                // step 2
                double[][] newD0 = mul(mul(D0, mid), D0);
                // step 3
                double[][] newuhat = add(uhat, B.right(mul(mul(uhat, mid), D0)));
                double[][] newvT = add(vT, B.left(mul(mul(D0, S), vT)));
                // [S T; S I+T]
                double[][] ST = zeros(2 * m, 2 * m);
                put(ST, 0, 0, S);
                put(ST, 0, m, T);
                put(ST, m, 0, S);
                put(ST, m, m, add(I, T));
                // step 4: (I-A)^{-1} b through the structure of (I-A)^{-1}
                double[][] newb = B.right(invStruct(B.b, ST, vT, uhat, N, m));

                // step 5, part 1: H
                double[][] e1pZu = zeros(N * m, m);
                double[][] Z2u = zeros(N * m, m);
                double[][] e2pZ2u = zeros(N * m, m);
                put(e1pZu, 0, 0, I);
                put(e1pZu, m, 0, sub(uhat, m, (N - 1) * m, 0, m));
                put(e2pZ2u, m, 0, I);
                if (N > 2) {
                    put(Z2u, 2 * m, 0, sub(uhat, m, (N - 2) * m, 0, m));
                    put(e2pZ2u, 2 * m, 0, sub(uhat, m, (N - 2) * m, 0, m));
                }
                double[][] H = hcat(e1pZu, mul(e2pZ2u, S), add(mul(e2pZ2u, T), Z2u));
                // KT = [S*[vT(:,m+1:end) 0]; -vT; [-I 0]]
                double[][] vshift = zeros(m, N * m);
                put(vshift, 0, 0, sub(vT, 0, m, m, (N - 1) * m));
                double[][] negI = zeros(m, N * m);
                for (int i = 0; i < m; i++) negI[i][i] = -1.0;
                double[][] KT = vcat(mul(S, vshift), scale(vT, -1.0), negI);
                // W = [c1 c2 B*H B*(I-A)^{-1}[c1 c2]]
                double[][] C12 = hcat(B.c1, B.c2);
                double[][] W = hcat(C12, B.right(H), B.right(invStruct(C12, ST, vT, uhat, N, m)));
                // step 6, part 1
                double[][][] qr1 = qrEcon(W);
                // YT
                double[][] R12t = transpose(hcat(B.r1, B.r2));
                double[][] tq = mul(hcat(sub(R12t, 0, 2 * m, 0, m), mul(R12t, zzt(uhat, m))), ST);
                double[][] temp2 = mul(sub(tq, 0, 2 * m, 0, m), vT);
                put(temp2, 0, 0, add(sub(temp2, 0, 2 * m, 0, m), sub(tq, 0, 2 * m, m, m)));
                double[][] YT = vcat(B.left(add(temp2, R12t)), B.left(KT), R12t);
                // step 6, part 2
                double[][][] qr2 = qrEcon(transpose(YT));
                // step 7
                double[][][] sv = svd(mul(qr1[1], transpose(qr2[1])));
                // step 8
                double[][] US = sub(sv[0], 0, rows(sv[0]), 0, 2 * m);
                for (int i = 0; i < rows(US); i++)
                    for (int j = 0; j < 2 * m; j++) US[i][j] *= sv[1][0][j];
                double[][] cc = mul(qr1[0], US);
                double[][] rr = mul(qr2[0], sub(sv[2], 0, rows(sv[2]), 0, 2 * m));
                B.c1 = sub(cc, 0, N * m, 0, m);
                B.c2 = sub(cc, 0, N * m, m, m);
                B.r1 = sub(rr, 0, N * m, 0, m);
                B.r2 = sub(rr, 0, N * m, m, m);

                B.b = newb;
                vT = newvT;
                uhat = newuhat;
                D0 = newD0;
                check = Math.min(sumAll(B.b), normInf(D0));
                if (verbose == 1) {
                    System.out.printf("Check value of iteration %d equals %g \n", numit, check);
                }
            }
        }
        if (numit == maxNumIt && check > 1e-15) {
            InputOutput.line_warning("MG1_RR", "Maximum Number of Iterations %d reached", numit);
        }
        // G by the formula at the end of Section 3
        double[][] G = mul(inv(sub(I, mul(vTorig, uhat))), blk(Dfull, 0, m));
        Matrix Gm = toMatrix(G);
        if (verbose == 1) {
            System.out.printf("Final Residual Error for G: %g\n", MG1_NI.residual(A, Gm));
        }
        return Gm;
    }

    /** [0; uhat(m+1:end,:)] */
    private static double[][] zzt(double[][] uhat, int m) {
        double[][] z = copy(uhat);
        for (int i = 0; i < m; i++) Arrays.fill(z[i], 0.0);
        return z;
    }

    /** (I - A)^{-1} X for X with N*m rows, through the structure of (I - A)^{-1}. */
    private static double[][] invStruct(double[][] X, double[][] ST, double[][] vT, double[][] uhat,
                                        int N, int m) {
        int w = cols(X);
        double[][] t = mul(ST, vcat(mul(vT, X), sub(X, 0, m, 0, w)));
        double[][] out = zeros(N * m, w);
        put(out, 0, 0, add(sub(X, 0, m, 0, w), sub(t, 0, m, 0, w)));
        put(out, m, 0, add(sub(X, m, (N - 1) * m, 0, w),
                mul(sub(uhat, m, (N - 1) * m, 0, m), sub(t, m, m, 0, w))));
        return out;
    }
}
