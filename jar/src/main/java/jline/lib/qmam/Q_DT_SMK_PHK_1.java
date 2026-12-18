/**
 * @file Q_DT_SMK_PHK_1 - Discrete-Time SM[K]/PH[K]/1/FCFS Queue Analyzer
 *
 * Port of Q_DT_SMK_PHK_1.m of the Q-MAM library by J. F. Perez, J. Van Velthoven
 * and B. Van Houdt (VALUETOOLS 2008), checked against the native python port.
 */
package jline.lib.qmam;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import jline.io.ErrorId;
import jline.io.InputOutput;
import jline.io.LineInputException;
import jline.lib.smc.GIM1_R;
import jline.lib.smc.Stat;
import jline.util.matrix.Matrix;

public final class Q_DT_SMK_PHK_1 {
    private Q_DT_SMK_PHK_1() {}

    /**
     * Queue length, waiting time and sojourn time distributions, per type and overall.
     *
     * <p>THE REFERENCE PASSES ITS MODE WHERE GIM1_R EXPECTS ITS DUAL. Q_DT_SMK_PHK_1.m calls
     * GIM1_R(A, Mode, OptGIM1_R{:}), and Mode is never 'R' or 'A', so GIM1_R always takes its Bright dual
     * and reads its algorithm from the first entry of OptGIM1_R; without one the reference stops for want of
     * an argument. This port keeps that contract: {@code gim1Algor} is that first entry (FI, CR, NI, RR or
     * IS) and {@code gim1Opts} the name/value pairs that follow it. {@code mode} is validated and otherwise
     * unused, as in the reference.
     *
     * @param D the K arrival matrices D_k = [D_k(1) ... D_k(Imax_k)] (m x m*Imax_k): entry (j,j') of D_k(i) is
     *          the probability of a type-k arrival after i slots with the phase moving from j to j'
     * @param alpha the K initial vectors of the discrete PH service times
     * @param S the K transient matrices of the discrete PH service times
     * @param mode CR (default), FI, IS or RR
     * @param maxNumComp maximum number of components of the stationary vector
     * @param verbose k > 0 prints the accumulated mass every k iterations
     * @param gim1Algor algorithm GIM1_R solves the dual chain with
     * @param gim1Opts name/value options of that solver
     * @return the six distributions; ql trailing entries at or below 1e-14 are dropped
     */
    public static DTMMAPKPHK1Result qDtSmkPhk1(List<Matrix> D, List<Matrix> alpha, List<Matrix> S, String mode,
                                                int maxNumComp, int verbose, String gim1Algor,
                                                Object... gim1Opts) {
        if (mode == null) {
            mode = "CR";
        }
        if (!("CR".equals(mode) || "FI".equals(mode) || "IS".equals(mode) || "RR".equals(mode))) {
            throw new IllegalArgumentException("Q_DT_SMK_PHK_1: unknown Mode '" + mode
                    + "', expected CR, FI, IS or RR");
        }
        if (gim1Algor == null) {
            throw new IllegalArgumentException("Q_DT_SMK_PHK_1: GIM1_R receives the Mode as its Dual and needs "
                    + "its Algor from OptGIM1_R, e.g. gim1Algor = \"CR\"");
        }
        int K = alpha.size();
        if (S.size() != K) {
            throw new IllegalArgumentException("Number of S matrices must equal number of service types");
        }
        Q_ParsePara.dtSmk(D, "D", 1);
        for (int i = 0; i < K; i++) {
            Q_ParsePara.dtPh(alpha.get(i), "alpha_" + (i + 1), S.get(i), "S_" + (i + 1));
        }

        int m = D.get(0).getNumRows();
        int[] smk = new int[K + 1];
        for (int i = 0; i < K; i++) {
            smk[i + 1] = smk[i] + alpha.get(i).getNumCols();
        }
        int mser = smk[K];
        int mtot = mser * m;

        // Arrival blocks and the load of the queue
        int[] maxIs = new int[K];
        int maxI = 1;
        for (int k = 0; k < K; k++) {
            maxIs[k] = D.get(k).getNumCols() / m;
            maxI = Math.max(maxI, maxIs[k]);
        }
        double[][][][] blocks = new double[K][][][];
        double[][][] dsums = new double[K][m][m];
        double[][] dsum = new double[m][m];
        double[][] meanI = new double[m][m];
        for (int k = 0; k < K; k++) {
            blocks[k] = new double[maxIs[k]][m][m];
            for (int i = 0; i < maxIs[k]; i++) {
                for (int a = 0; a < m; a++) {
                    for (int b = 0; b < m; b++) {
                        double v = D.get(k).get(a, i * m + b);
                        blocks[k][i][a][b] = v;
                        dsums[k][a][b] += v;
                        meanI[a][b] += (i + 1) * v;
                    }
                }
            }
            Q_DT_MMAPK_PHK_1.addTo(dsum, dsums[k]);
        }
        Matrix piD = Stat.stat(Q_DT_MMAPK_PHK_1.mat(dsum));
        double inv = 0.0;
        for (int a = 0; a < m; a++) {
            inv += piD.get(0, a) * rowSum(meanI[a]);
        }
        double lam = 1.0 / inv;
        double[] lambdas = new double[K];
        double load = 0.0;
        for (int k = 0; k < K; k++) {
            double s = 0.0;
            for (int a = 0; a < m; a++) {
                s += piD.get(0, a) * rowSum(dsums[k][a]);
            }
            lambdas[k] = lam * s;
            Matrix imS = Matrix.eye(alpha.get(k).getNumCols()).add(-1.0, S.get(k)).inv();
            double mean = alpha.get(k).mult(imS).elementSum();
            load += lambdas[k] * mean;
        }
        if (load >= 1) {
            throw new LineInputException(ErrorId.input("Argument"), "The load " + load
                    + " of the system exceeds one");
        }

        // Dmats = [D_1(i) ... D_K(i)] stacked over i, Dmatssum the sum over k
        double[][] dmats = new double[m * maxI][m * K];
        double[][] dmatssum = new double[m * maxI][m];
        for (int k = 0; k < K; k++) {
            for (int i = 0; i < maxIs[k]; i++) {
                for (int a = 0; a < m; a++) {
                    for (int b = 0; b < m; b++) {
                        dmats[i * m + a][k * m + b] = blocks[k][i][a][b];
                        dmatssum[i * m + a][b] += blocks[k][i][a][b];
                    }
                }
            }
        }

        // Tser = blkdiag(S_k), tser = exit vector of the series of PH laws
        double[][] tser = new double[mser][mser];
        double[] tvec = new double[mser];
        for (int k = 0; k < K; k++) {
            int mk = alpha.get(k).getNumCols();
            for (int a = 0; a < mk; a++) {
                double rs = 0.0;
                for (int b = 0; b < mk; b++) {
                    tser[smk[k] + a][smk[k] + b] = S.get(k).get(a, b);
                    rs += S.get(k).get(a, b);
                }
                tvec[smk[k] + a] = 1.0 - rs;
            }
        }
        double[][] a0 = Q_DT_MMAPK_PHK_1.kron(tser, Q_DT_MMAPK_PHK_1.eye(m));
        // Temp(:, m*smk(k)+1 : m*smk(k+1)) = kron(alpha_k, Dmats_k)
        double[][] temp = new double[m * maxI][mtot];
        for (int k = 0; k < K; k++) {
            int mk = alpha.get(k).getNumCols();
            for (int r = 0; r < m * maxI; r++) {
                for (int j = 0; j < mk; j++) {
                    double al = alpha.get(k).get(0, j);
                    for (int b = 0; b < m; b++) {
                        temp[r][m * smk[k] + j * m + b] = al * dmats[r][k * m + b];
                    }
                }
            }
        }
        // A = [A0 A_1 ... A_Imax], A_i = kron(tser, Temp_i)
        double[][] A = new double[mtot][mtot * (maxI + 1)];
        for (int r = 0; r < mtot; r++) {
            System.arraycopy(a0[r], 0, A[r], 0, mtot);
        }
        for (int i = 1; i <= maxI; i++) {
            for (int s = 0; s < mser; s++) {
                for (int a = 0; a < m; a++) {
                    for (int c = 0; c < mtot; c++) {
                        A[s * m + a][i * mtot + c] = tvec[s] * temp[(i - 1) * m + a][c];
                    }
                }
            }
        }
        Matrix Amat = Q_DT_MMAPK_PHK_1.mat(A);
        Matrix R = GIM1_R.gim1_R_dual(Amat, "B", gim1Algor, gim1Opts);

        double[][] asum = Q_DT_MMAPK_PHK_1.copy(a0);
        for (int i = 1; i <= maxI; i++) {
            for (int r = 0; r < mtot; r++) {
                for (int c = 0; c < mtot; c++) {
                    asum[r][c] += A[r][i * mtot + c];
                }
            }
        }
        Matrix thetaTot = Stat.stat(Q_DT_MMAPK_PHK_1.mat(asum));

        // The reference preallocates the levels a geometric tail needs to fall below 1e-12 and keeps that
        // many rows, the unused ones zero.
        double maxEig = 0.0;
        for (org.apache.commons.math3.complex.Complex z : R.eig()) {
            maxEig = Math.max(maxEig, z.abs());
        }
        int prealloc = (int) Math.ceil(Math.log(1e-12) / Math.log(maxEig));
        List<Matrix> rows = new ArrayList<Matrix>();
        Matrix cur = thetaTot.mult(Matrix.eye(mtot).add(-1.0, R)).scale(load);
        rows.add(cur);
        double sumpi = cur.elementSum();
        int it = 2;
        while (sumpi < load * (1 - 1e-12) && it < 1 + maxNumComp) {
            cur = cur.mult(R);
            rows.add(cur);
            sumpi += cur.elementSum();
            it++;
            if (verbose > 0 && it % verbose == 0) {
                System.out.println("Accumulated mass after " + it + " iterations: " + sumpi);
            }
        }
        if (it == 1 + maxNumComp) {
            InputOutput.line_warning("Q_DT_SMK_PHK_1", "Maximum Number of Components %d reached", it - 1);
        }
        int nl = Math.max(prealloc, rows.size());
        double[][] P = new double[nl][mtot];
        for (int n = 0; n < rows.size(); n++) {
            for (int c = 0; c < mtot; c++) {
                P[n][c] = rows.get(n).get(0, c);
            }
        }

        // Sojourn time per type: the service phases summed over the arrival phase
        double[][] piS = new double[mser][nl];
        for (int n = 0; n < nl; n++) {
            for (int s = 0; s < mser; s++) {
                double v = 0.0;
                for (int a = 0; a < m; a++) {
                    v += P[n][s * m + a];
                }
                piS[s][n] = v;
            }
        }
        double[][] soj = new double[K][nl + 1];
        for (int k = 0; k < K; k++) {
            for (int n = 0; n < nl; n++) {
                double v = 0.0;
                for (int s = smk[k]; s < smk[k + 1]; s++) {
                    v += piS[s][n] * tvec[s];
                }
                soj[k][n + 1] = v / lambdas[k];
            }
        }
        double[] sojT = new double[nl + 1];
        for (int k = 0; k < K; k++) {
            for (int n = 0; n <= nl; n++) {
                sojT[n] += lambdas[k] * soj[k][n];
            }
        }
        for (int n = 0; n <= nl; n++) {
            sojT[n] /= lam;
        }

        // Waiting time per type (no deconvolution: not stable)
        int maxwait = nl - 1;
        double[] piT = new double[nl * m];
        for (int n = 0; n < nl; n++) {
            for (int b = 0; b < m; b++) {
                double v = 0.0;
                for (int s = 0; s < mser; s++) {
                    v += P[n][s * m + b] * tvec[s];
                }
                piT[n * m + b] = v;
            }
        }
        double[][] dmatse = new double[maxI * m][K];
        for (int k = 0; k < K; k++) {
            for (int r = 0; r < maxI * m; r++) {
                double v = 0.0;
                for (int b = 0; b < m; b++) {
                    v += dmats[r][k * m + b];
                }
                dmatse[r][k] = v;
            }
        }
        double[][] wait = new double[K][maxwait + 1];
        for (int k = 0; k < K; k++) {
            for (int n = 1; n <= maxwait; n++) {
                int hi = Math.min(maxwait + 1, n + maxIs[k]) * m;
                double v = 0.0;
                for (int idx = n * m; idx < hi; idx++) {
                    v += piT[idx] * dmatse[idx - n * m][k];
                }
                wait[k][n] = v;
            }
            double tot = 0.0;
            for (int n = 0; n <= maxwait; n++) {
                wait[k][n] /= lambdas[k];
                tot += wait[k][n];
            }
            wait[k][0] = 1 - tot;
        }
        double[] waitT = new double[maxwait + 1];
        double sumLambda = 0.0;
        for (int k = 0; k < K; k++) {
            sumLambda += lambdas[k];
            for (int n = 0; n <= maxwait; n++) {
                waitT[n] += lambdas[k] * wait[k][n];
            }
        }
        for (int n = 0; n <= maxwait; n++) {
            waitT[n] /= sumLambda;
        }

        // Queue length per type (arrivals of the current slot are not included)
        double[][] piTA = new double[nl][m * K];
        for (int k = 0; k < K; k++) {
            for (int j = 0; j < m; j++) {
                for (int n = 0; n < nl; n++) {
                    double v = 0.0;
                    for (int t = smk[k]; t < smk[k + 1]; t++) {
                        v += P[n][m * t + j];
                    }
                    piTA[n][m * k + j] = v;
                }
            }
        }
        double[][] piA = new double[nl][m];
        for (int n = 0; n < nl; n++) {
            for (int j = 0; j < m; j++) {
                double v = 0.0;
                for (int k = 0; k < K; k++) {
                    v += piTA[n][m * k + j];
                }
                piA[n][j] = v;
            }
        }

        List<Matrix> ql = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            double[][] dt = new double[m * maxI][nl];
            double[][] piAk = new double[nl][m];
            for (int n = 0; n < nl; n++) {
                for (int j = 0; j < m; j++) {
                    piAk[n][j] = piA[n][j] - piTA[n][m * k + j];
                }
            }
            double[] qk = new double[nl + 1];
            qk[0] = 1 - load;
            int mk = maxIs[k];
            // Dkmats = [D_k(mk) ... D_k(1)], Dnokmats = [Dnok(maxI) ... Dnok(1)]
            double[][] dkmats = new double[m][m * mk];
            for (int i = 1; i <= mk; i++) {
                for (int a = 0; a < m; a++) {
                    for (int b = 0; b < m; b++) {
                        dkmats[a][(mk - i) * m + b] = dmats[(i - 1) * m + a][k * m + b];
                    }
                }
            }
            double[][] dnokmats = new double[m][m * maxI];
            for (int i = 1; i <= maxI; i++) {
                for (int a = 0; a < m; a++) {
                    for (int b = 0; b < m; b++) {
                        dnokmats[a][(maxI - i) * m + b] = dmatssum[(i - 1) * m + a][b]
                                - dmats[(i - 1) * m + a][k * m + b];
                    }
                }
            }
            for (int a = 0; a < m; a++) {
                dt[a][0] = 1.0;
            }
            for (int i = 1; i < maxI; i++) {
                accumulate(qk, 0, piAk[i - 1], dt, (i - 1) * m, i, m);
                accumulate(qk, 1, Arrays.copyOfRange(piTA[i - 1], m * k, m * (k + 1)), dt, (i - 1) * m, i, m);
                double[][] up;
                if (i < mk) {
                    up = mulBlock(dkmats, m * (mk - i), m * i, dt, 0, i, m);
                } else {
                    up = mulBlock(dkmats, 0, m * mk, dt, (i - mk) * m, i, m);
                }
                double[][] stay = mulBlock(dnokmats, m * (maxI - i), m * i, dt, 0, i, m);
                dt = shiftBlock(dt, i * m, up, stay, m);
            }
            for (int i = maxI; i <= nl; i++) {
                accumulate(qk, 0, piAk[i - 1], dt, (maxI - 1) * m, i, m);
                accumulate(qk, 1, Arrays.copyOfRange(piTA[i - 1], m * k, m * (k + 1)), dt, (maxI - 1) * m, i, m);
                double[][] up = mulBlock(dkmats, 0, m * mk, dt, (maxI - mk) * m, i, m);
                double[][] stay = mulBlock(dnokmats, 0, m * maxI, dt, 0, i, m);
                dt = shiftBlock(dt, maxI * m, up, stay, m);
                dt = Arrays.copyOfRange(dt, m, dt.length);
            }
            ql.add(Q_DT_MMAPK_PHK_1.rowVec(Q_DT_MMAPK_PHK_1.lastAbove(qk, 1e-14)));
        }

        // Overall queue length
        double[][] dt = new double[m * maxI][nl];
        double[] qlT = new double[nl + 1];
        qlT[0] = 1 - load;
        double[][] dtmats = new double[m][m * maxI];
        for (int i = 1; i <= maxI; i++) {
            for (int a = 0; a < m; a++) {
                for (int b = 0; b < m; b++) {
                    dtmats[a][(maxI - i) * m + b] = dmatssum[(i - 1) * m + a][b];
                }
            }
        }
        for (int a = 0; a < m; a++) {
            dt[a][0] = 1.0;
        }
        for (int i = 1; i < maxI; i++) {
            accumulate(qlT, 1, piA[i - 1], dt, (i - 1) * m, i, m);
            double[][] up = mulBlock(dtmats, m * (maxI - i), m * i, dt, 0, i, m);
            dt = shiftBlock(dt, i * m, up, null, m);
        }
        for (int i = maxI; i <= nl; i++) {
            accumulate(qlT, 1, piA[i - 1], dt, (maxI - 1) * m, i, m);
            double[][] up = mulBlock(dtmats, 0, m * maxI, dt, 0, i, m);
            dt = shiftBlock(dt, maxI * m, up, null, m);
            dt = Arrays.copyOfRange(dt, m, dt.length);
        }

        List<Matrix> waitL = new ArrayList<Matrix>();
        List<Matrix> sojL = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            waitL.add(Q_DT_MMAPK_PHK_1.rowVec(wait[k]));
            sojL.add(Q_DT_MMAPK_PHK_1.rowVec(soj[k]));
        }
        return new DTMMAPKPHK1Result(ql, Q_DT_MMAPK_PHK_1.rowVec(Q_DT_MMAPK_PHK_1.lastAbove(qlT, 1e-14)),
                waitL, Q_DT_MMAPK_PHK_1.rowVec(waitT), sojL, Q_DT_MMAPK_PHK_1.rowVec(sojT));
    }

    private static double rowSum(double[] row) {
        double s = 0.0;
        for (double v : row) {
            s += v;
        }
        return s;
    }

    /** target(off : off+cols-1) += v * Y(r0 : r0+m-1, 0 : cols-1), v a row vector of length m. */
    private static void accumulate(double[] target, int off, double[] v, double[][] Y, int r0, int cols, int m) {
        for (int c = 0; c < cols; c++) {
            double s = 0.0;
            for (int a = 0; a < m; a++) {
                s += v[a] * Y[r0 + a][c];
            }
            target[off + c] += s;
        }
    }

    /**
     * X(:, xc0 : xc0+n-1) * Y(yr0 : yr0+n-1, 0 : cols-1): the product of a column slice of X with a row slice
     * of Y, an m x cols block.
     */
    private static double[][] mulBlock(double[][] X, int xc0, int n, double[][] Y, int yr0, int cols, int m) {
        double[][] out = new double[m][cols];
        for (int a = 0; a < m; a++) {
            for (int t = 0; t < n; t++) {
                double x = X[a][xc0 + t];
                if (x == 0.0) {
                    continue;
                }
                for (int c = 0; c < cols; c++) {
                    out[a][c] += x * Y[yr0 + t][c];
                }
            }
        }
        return out;
    }

    /**
     * Dtemps(row0+1 : row0+m, 1 : i+1) = [0 up] + [stay 0], then its first column set to one minus the rest of
     * the row. MATLAB grows Dtemps on assignment, so the result is padded with zeros to at least row0+m rows
     * and i+1 columns; {@code stay} may be null.
     */
    private static double[][] shiftBlock(double[][] Dt, int row0, double[][] up, double[][] stay, int m) {
        int i = stay != null ? stay[0].length : up[0].length;
        int newR = Math.max(Dt.length, row0 + m);
        int newC = Math.max(Dt[0].length, i + 1);
        double[][] out = new double[newR][newC];
        for (int r = 0; r < Dt.length; r++) {
            System.arraycopy(Dt[r], 0, out[r], 0, Dt[r].length);
        }
        for (int a = 0; a < m; a++) {
            double[] row = out[row0 + a];
            for (int c = 0; c <= i; c++) {
                double v = 0.0;
                if (c >= 1) {
                    v += up[a][c - 1];
                }
                if (stay != null && c < i) {
                    v += stay[a][c];
                }
                row[c] = v;
            }
            double s = 0.0;
            for (int c = 1; c <= i; c++) {
                s += row[c];
            }
            row[0] = 1 - s;
        }
        return out;
    }
}
