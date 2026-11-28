/**
 * @file Memory-bounded exact MVA for closed networks with multiserver stations
 *
 * Reiser (1981), "Mean-value analysis and convolution method for
 * queue-dependent servers in closed queueing networks", Performance Evaluation
 * 1, 7-18. Ported at parity from MATLAB pfqn_mvams_closed.m (python twin
 * line_solver.api.pfqn.mvams_closed).
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.mva;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.util.FastMath;

public final class Pfqn_mvams_closed {
    private Pfqn_mvams_closed() {}

    /** Outputs of {@link #pfqn_mvams_closed}. */
    public static final class Result {
        /** Class throughputs (1 x R). */
        public Matrix X;
        /** Mean queue lengths (M x R), aggregated over copies. */
        public Matrix Q;
        /** Busy probability 1-p_i(0|N) of one copy (M x 1). */
        public Matrix U;
        /** Residence times (M x R), aggregated over copies. */
        public Matrix C;
        /** Logarithm of the normalizing constant. */
        public double lG;
        /** p_i(0|N) per station (M x 1), computed without subtraction. */
        public Matrix P0;
    }

    /**
     * Exact MVA for closed product-form networks with multiserver stations
     * (Reiser 1981, limited queue-dependent servers, Sec. 6.4). A c-server
     * station keeps only its marginals p_i(j|n), j = 0..c-1, and
     * <pre>
     *   W_ir(n) = D_ir/c (1 + Q_i(n-1_r) + sum_{j=0}^{c-2} (c-1-j) p_i(j|n-1_r))
     *   p_i(j|n) = (1/j) sum_r D_ir X_r(n) p_i(j-1|n-1_r),   j = 1..c-1.
     * </pre>
     * p_i(0|n) is never obtained as 1 - sum_j p_i(j|n) (Reiser eq. 24); it
     * follows from the complement-system relation (Reiser eq. 27) in its
     * multichain form p_i(0|n) = p_i(0|n-1_r) X_r(n) / X_r^[i](n). Every
     * sub-network obtained by removing copies of multiserver stations is
     * solved in the same sweep (Reiser Sec. 6.5), the lattice is swept by
     * total population level and only two levels are kept, so the state is
     * O(B * maxlev * (R + M + sum_i c_i)) numbers, B = prod_i (mi(i)+1) over
     * the multiserver stations (1 &lt; c_i &lt; sum(N)).
     *
     * @param L  service demand matrix (M x R)
     * @param N  closed population vector (1 x R), non-negative integers
     * @param Z  think time vector (1 x R), or a matrix whose rows are summed; null means zeros
     * @param mi replication factors (M x 1) with the pfqn_mva meaning, integer at any
     *           station with more than one server; null means ones
     * @param S  number of servers per station (M x 1), positive integers or Inf; null means ones
     * @param wantP0 whether P0 of single-server stations is computed (delays and
     *           multiservers always are)
     * @return throughputs, queue lengths, busy probabilities, residence times,
     *         log normalizing constant and empty probabilities
     */
    public static Result pfqn_mvams_closed(Matrix L, Matrix N, Matrix Z, Matrix mi, Matrix S, boolean wantP0) {
        int M = L.getNumRows();
        int R = L.getNumCols();
        int[] Nv = new int[R];
        for (int r = 0; r < R; r++) {
            double v = N.get(r);
            if (Double.isNaN(v) || Double.isInfinite(v) || v < 0 || v != FastMath.rint(v)) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_mvams_closed: N must be a vector of non-negative integers.");
            }
            Nv[r] = (int) v;
        }
        double[] Zv = new double[R];
        if (Z != null && !Z.isEmpty()) {
            if (Z.getNumRows() > 1 && Z.getNumCols() == R) {
                for (int i = 0; i < Z.getNumRows(); i++) {
                    for (int r = 0; r < R; r++) Zv[r] += Z.get(i, r);
                }
            } else {
                for (int r = 0; r < R; r++) Zv[r] = Z.get(r);
            }
        }
        double[] miv = new double[M];
        double[] Sv = new double[M];
        for (int i = 0; i < M; i++) {
            miv[i] = (mi == null || mi.isEmpty()) ? 1.0 : mi.get(i);
            Sv[i] = (S == null || S.isEmpty()) ? 1.0 : S.get(i);
        }
        for (int i = 0; i < M; i++) {
            if (Sv[i] < 1 || (!Double.isInfinite(Sv[i]) && Sv[i] != FastMath.rint(Sv[i]))) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_mvams_closed: S must hold positive integers or Inf.");
            }
        }
        for (int i = 0; i < M; i++) {
            if (miv[i] < 0 || (Sv[i] > 1 && miv[i] != FastMath.rint(miv[i]))) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_mvams_closed: replication factors must be non-negative, and integer at stations with more than one server.");
            }
        }
        double[][] Lv = new double[M][R];
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < R; r++) Lv[i][r] = L.get(i, r);
        }
        Raw raw = kernel(Lv, Nv, Zv, miv, Sv, wantP0);
        Result res = new Result();
        res.X = new Matrix(1, R);
        res.Q = new Matrix(M, R);
        res.C = new Matrix(M, R);
        res.U = new Matrix(M, 1);
        res.P0 = new Matrix(M, 1);
        for (int r = 0; r < R; r++) res.X.set(0, r, raw.X[r]);
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < R; r++) {
                res.Q.set(i, r, raw.Q[i][r]);
                res.C.set(i, r, raw.C[i][r]);
            }
            res.U.set(i, 0, raw.U[i]);
            res.P0.set(i, 0, raw.P0[i]);
        }
        res.lG = raw.lG;
        return res;
    }

    /** Same as {@link #pfqn_mvams_closed(Matrix, Matrix, Matrix, Matrix, Matrix, boolean)} with P0 of every station. */
    public static Result pfqn_mvams_closed(Matrix L, Matrix N, Matrix Z, Matrix mi, Matrix S) {
        return pfqn_mvams_closed(L, N, Z, mi, S, true);
    }

    private static final class Raw {
        double[] X;
        double[][] Q;
        double[] U;
        double[][] C;
        double lG;
        double[] P0;
    }

    private static boolean degenerate(double[][] L, int[] N, double[] Z, double[] mult) {
        int R = N.length;
        for (int r = 0; r < R; r++) {
            double load = 0.0;
            for (int i = 0; i < L.length; i++) load += L[i][r] * mult[i];
            if (N[r] > 0 && Z[r] <= 0 && load <= 0) return true;
        }
        return false;
    }

    /** 0-based rank of a population vector within its level (see MATLAB mvams_closed_rank). */
    private static int rank(int[] p, long[][] Cc) {
        long rk = 0;
        int S = p[0];
        for (int r = 1; r < p.length; r++) {
            S += p[r];
            rk += Cc[r][S] - Cc[r][S - p[r]];
        }
        return (int) rk;
    }

    private static Raw kernel(double[][] L, int[] N, double[] Z, double[] mi, double[] S, boolean wantP0) {
        int M = L.length;
        int R = N.length;
        int Nt = 0;
        for (int r = 0; r < R; r++) Nt += N[r];
        Raw out = new Raw();
        out.X = new double[R];
        out.Q = new double[M][R];
        out.C = new double[M][R];
        out.U = new double[M];
        out.P0 = new double[M];
        java.util.Arrays.fill(out.P0, 1.0);
        out.lG = 0.0;
        if (Nt == 0) {
            for (int i = 0; i < M; i++) {
                for (int r = 0; r < R; r++) out.C[i][r] = L[i][r] * mi[i];
            }
            return out;
        }

        // station roles at this population
        boolean[] isdelay = new boolean[M];
        int nss = 0, ndl = 0, K = 0;
        for (int i = 0; i < M; i++) {
            isdelay[i] = Double.isInfinite(S[i]) || (S[i] > 1 && S[i] >= Nt);
            if (isdelay[i]) ndl++;
            else if (S[i] == 1) nss++;
            else if (S[i] > 1 && mi[i] > 0) K++;
        }
        int[] ss = new int[nss];
        int[] dl = new int[ndl];
        int[] ms = new int[K];
        int[] cms = new int[K];
        {
            int a = 0, b = 0, c = 0;
            for (int i = 0; i < M; i++) {
                if (isdelay[i]) dl[b++] = i;
                else if (S[i] == 1) ss[a++] = i;
                else if (S[i] > 1 && mi[i] > 0) {
                    ms[c] = i;
                    cms[c] = (int) S[i];
                    c++;
                }
            }
        }

        // sub-networks: copies kept of each multiserver station, mixed radix,
        // so that removing one copy of ms(k) lowers the index by stride(k)
        int[] radix = new int[K];
        int[] stride = new int[K];
        int NB = 1;
        for (int k = 0; k < K; k++) {
            radix[k] = (int) mi[ms[k]] + 1;
            stride[k] = NB;
            NB *= radix[k];
        }
        int[][] copies = new int[NB][K];
        for (int b = 0; b < NB; b++) {
            int rr = b;
            for (int k = 0; k < K; k++) {
                copies[b][k] = rr % radix[k];
                rr /= radix[k];
            }
        }
        int btop = NB - 1;

        if (degenerate(L, N, Z, mi)) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "pfqn_mvams_closed: a class with jobs has neither think time nor demand at any station.");
        }

        // cnt[q][s]: population vectors over the first q classes with sum s
        long[][] cnt = new long[R + 1][Nt + 1];
        cnt[0][0] = 1;
        for (int r = 1; r <= R; r++) {
            for (int s = 0; s <= Nt; s++) {
                int lo = Math.max(0, s - N[r - 1]);
                long acc = 0;
                for (int u = lo; u <= s; u++) acc += cnt[r - 1][u];
                cnt[r][s] = acc;
            }
        }
        long[][] Cc = new long[R + 1][Nt + 1];
        for (int r = 0; r <= R; r++) {
            long acc = 0;
            for (int s = 0; s <= Nt; s++) {
                acc += cnt[r][s];
                Cc[r][s] = acc;
            }
        }

        // level 0
        int[][] Pprev = new int[1][R];
        double[][][] Qprev = new double[NB][][];
        double[][][][] pprev = new double[NB][K][][];
        for (int b = 0; b < NB; b++) {
            Qprev[b] = new double[1][M];
            for (int k = 0; k < K; k++) {
                if (copies[b][k] > 0) {
                    pprev[b][k] = new double[1][cms[k]];
                    pprev[b][k][0][0] = 1.0;
                }
            }
        }
        int[] cumN = new int[R];
        int[] offs = new int[R];
        {
            int acc = 0;
            for (int r = 0; r < R; r++) {
                offs[r] = acc;
                acc += N[r];
                cumN[r] = acc;
            }
        }
        double[][] Wtop = new double[M][R];
        double[][][] Xlev = new double[NB][][];
        double lG = 0.0;

        for (int lev = 1; lev <= Nt; lev++) {
            int nL = (int) cnt[R][lev];
            int[][] P = new int[nL][];
            for (int row = 0; row < Pprev.length; row++) {
                for (int r = 0; r < R; r++) {
                    if (Pprev[row][r] < N[r]) {
                        int[] c = Pprev[row].clone();
                        c[r]++;
                        P[rank(c, Cc)] = c;
                    }
                }
            }
            // row of n-1_r in the previous level, -1 if n_r = 0
            int[][] idxPrev = new int[nL][R];
            for (int row = 0; row < nL; row++) {
                for (int r = 0; r < R; r++) {
                    if (P[row][r] > 0) {
                        P[row][r]--;
                        idxPrev[row][r] = rank(P[row], Cc);
                        P[row][r]++;
                    } else {
                        idxPrev[row][r] = -1;
                    }
                }
            }

            double[][][] XlevNew = new double[NB][][];
            double[][][] Qcur = new double[NB][][];
            double[][][][] pcur = new double[NB][K][][];
            for (int b = 0; b < NB; b++) {
                double[] mult = mi.clone();
                for (int k = 0; k < K; k++) mult[ms[k]] = copies[b][k];
                double[][] X = new double[nL][R];
                double[][] Qn = new double[nL][M];
                double[][] Qp = Qprev[b];
                boolean keepW = (b == btop) && (lev == Nt);
                double[] W = new double[M];
                for (int r = 0; r < R; r++) {
                    for (int row = 0; row < nL; row++) {
                        if (P[row][r] <= 0) continue;
                        int pr = idxPrev[row][r];
                        java.util.Arrays.fill(W, 0.0);
                        for (int a = 0; a < ss.length; a++) {
                            int i = ss[a];
                            W[i] = L[i][r] * (1 + Qp[pr][i]);
                        }
                        for (int a = 0; a < dl.length; a++) {
                            int i = dl[a];
                            W[i] = L[i][r];
                        }
                        for (int k = 0; k < K; k++) {
                            if (copies[b][k] > 0) {
                                int m = ms[k];
                                int c = cms[k];
                                double[] pp = pprev[b][k][pr];
                                double tail = 0.0;
                                for (int j = 0; j <= c - 2; j++) tail += pp[j] * (c - 1 - j);
                                W[m] = (L[m][r] / c) * (1 + Qp[pr][m] + tail);
                            }
                        }
                        // a station with no copies holds nothing
                        double den = Z[r];
                        for (int i = 0; i < M; i++) {
                            if (mult[i] <= 0) W[i] = 0.0;
                            den += W[i] * mult[i];
                        }
                        double xr = P[row][r] / den;
                        X[row][r] = xr;
                        // a class with no demand in a complement sub-network has
                        // X = Inf there and contributes nothing to any queue
                        for (int i = 0; i < M; i++) {
                            if (W[i] != 0.0) Qn[row][i] += xr * W[i];
                        }
                        if (keepW && row == 0) {
                            for (int i = 0; i < M; i++) Wtop[i][r] = W[i];
                        }
                    }
                }
                for (int k = 0; k < K; k++) {
                    if (copies[b][k] == 0) continue;
                    int m = ms[k];
                    int c = cms[k];
                    double[][] pp = pprev[b][k];
                    double[][] pm = new double[nL][c];
                    for (int r = 0; r < R; r++) {
                        if (L[m][r] <= 0) continue;
                        for (int row = 0; row < nL; row++) {
                            if (P[row][r] <= 0) continue;
                            int pr = idxPrev[row][r];
                            double f = L[m][r] * X[row][r];
                            for (int j = 1; j < c; j++) pm[row][j] += f * pp[pr][j - 1];
                        }
                    }
                    for (int row = 0; row < nL; row++) {
                        for (int j = 1; j < c; j++) pm[row][j] /= j;
                    }
                    // complement-system relation (Reiser eq. 27), multichain form,
                    // along the class with the largest complement throughput, so
                    // that a class absent from the complement (X = Inf) gives p(0) = 0
                    double[][] Xc = XlevNew[b - stride[k]];
                    for (int row = 0; row < nL; row++) {
                        int rs = -1;
                        double best = Double.NEGATIVE_INFINITY;
                        for (int r = 0; r < R; r++) {
                            double v = (P[row][r] == 0) ? Double.NEGATIVE_INFINITY : Xc[row][r];
                            if (rs < 0 || v > best) {
                                best = v;
                                rs = r;
                            }
                        }
                        double xc = Xc[row][rs];
                        double ratio = Double.isInfinite(xc) ? 0.0 : X[row][rs] / xc;
                        pm[row][0] = pp[idxPrev[row][rs]][0] * ratio;
                    }
                    pcur[b][k] = pm;
                }
                XlevNew[b] = X;
                Qcur[b] = Qn;
            }

            // log G along the path that fills class 1, then class 2, ..., as pfqn_mvald
            int q = 0;
            while (cumN[q] < lev) q++;
            int[] pathpop = new int[R];
            for (int r = 0; r < R; r++) pathpop[r] = Math.min(N[r], Math.max(0, lev - offs[r]));
            int prow = rank(pathpop, Cc);
            lG -= FastMath.log(XlevNew[btop][prow][q]);

            Pprev = P;
            Qprev = Qcur;
            pprev = pcur;
            Xlev = XlevNew;
        }

        double[] Xf = Xlev[btop][0];
        for (int r = 0; r < R; r++) {
            out.X[r] = Xf[r];
            for (int i = 0; i < M; i++) {
                if (N[r] > 0) {
                    out.C[i][r] = mi[i] * Wtop[i][r];
                    out.Q[i][r] = Xf[r] * out.C[i][r];
                } else {
                    out.C[i][r] = L[i][r] * mi[i];   // an absent class, as in pfqn_mva
                }
            }
        }
        // a single server is busy with the utilization of one copy
        for (int a = 0; a < ss.length; a++) {
            int i = ss[a];
            double u = 0.0;
            for (int r = 0; r < R; r++) u += L[i][r] * Xf[r];
            out.U[i] = u;
        }
        for (int k = 0; k < K; k++) {
            int m = ms[k];
            out.P0[m] = pprev[btop][k][0][0];
            out.U[m] = 1 - out.P0[m];
        }
        out.lG = lG;
        // p_i(0|N) from the complement network: delays always (U), single
        // servers only when P0 is requested
        int nneed = dl.length + (wantP0 ? ss.length : 0);
        int[] need = new int[nneed];
        System.arraycopy(dl, 0, need, 0, dl.length);
        if (wantP0) System.arraycopy(ss, 0, need, dl.length, ss.length);
        for (int a = 0; a < nneed; a++) {
            int i = need[a];
            if (mi[i] <= 0) {
                out.P0[i] = 1.0;
                out.U[i] = 0.0;
                continue;
            }
            if (!isdelay[i] && mi[i] < 1) {
                // a fraction of one single-server copy has no complement: its
                // empty probability is 1 - U, the only quantity defined there
                out.P0[i] = 1 - out.U[i];
                continue;
            }
            double[] mic = mi.clone();
            mic[i] -= 1;
            double p0;
            if (degenerate(L, N, Z, mic)) {
                p0 = 0.0;
            } else {
                double lGc = kernel(L, N, Z, mic, S, false).lG;
                p0 = FastMath.exp(lGc - lG);
            }
            out.P0[i] = p0;
            if (isdelay[i]) {
                out.U[i] = 1 - p0;
            }
        }
        for (int i = 0; i < M; i++) {
            if (mi[i] <= 0) out.U[i] = 0.0;
        }
        return out;
    }
}
