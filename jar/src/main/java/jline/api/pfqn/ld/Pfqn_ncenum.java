package jline.api.pfqn.ld;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.special.Gamma;

import java.util.ArrayList;
import java.util.List;

/**
 * Normalizing constant and mean measures by direct summation over the state
 * space of a mixed open/closed limited load-dependent network. Port of MATLAB
 * pfqn_ncenum.m.
 *
 * <p>Queueing station i holding the occupancy vector n_i, with total |n_i|,
 * contributes
 * <pre>
 *   f_i(n_i) = |n_i|! / prod_{j=1}^{|n_i|} a_i(j) * prod_r rho_ir^n_ir / n_ir!
 * </pre>
 * with a_i(j) = mu(i, min(j,W)) (held at its last column beyond W, all ones
 * when W = 0), rho_ir = L(i,r) on a closed chain and lambda(r) L(i,r) on an
 * open one. The delay contributes prod_r Z(r)^n_0r / n_0r! over the closed
 * chains. The sum runs over every composition of each closed population across
 * the stations it visits (the delay included) and, on an open chain, over
 * n_ir = 0..cutoff(i,r): the open state space is TRUNCATED there.
 *
 * <p>Within one station the open occupancies are summed first for every closed
 * total t, which is the same finite sum rearranged by distributivity; the
 * closed compositions are then enumerated jointly. No recursion in the
 * population. lG = log G(N) - log G(0), the closed-conditional constant
 * pfqn_ncldmx reports.
 *
 * <p>Reference: F. Baskett, K. M. Chandy, R. R. Muntz, F. G. Palacios, "Open,
 * closed and mixed networks of queues with different classes of customers",
 * J. ACM 22(2):248-260, 1975.
 */
public final class Pfqn_ncenum {

    private Pfqn_ncenum() {
    }

    /** Result of {@link #pfqn_ncenum}. */
    public static final class Result {
        /** Log of the closed-conditional normalizing constant. */
        public final double lG;
        /** Chain throughputs (1 x R). */
        public final Matrix XN;
        /** Mean queue lengths at the queueing stations (M x R). */
        public final Matrix QN;
        /** Mean queue lengths at the delay (1 x R). */
        public final Matrix QZ;

        Result(double lG, Matrix XN, Matrix QN, Matrix QZ) {
            this.lG = lG;
            this.XN = XN;
            this.QN = QN;
            this.QZ = QZ;
        }
    }

    private static LineInputException bad(String msg) {
        return new LineInputException(ErrorId.input("Argument"), "pfqn_ncenum: " + msg);
    }

    /** All vectors of {@code parts} nonnegative integers summing to {@code total}, first coordinate ascending. */
    static List<int[]> compositions(int parts, int total) {
        List<int[]> out = new ArrayList<int[]>();
        int[] cur = new int[parts];
        fill(out, cur, 0, total);
        return out;
    }

    private static void fill(List<int[]> out, int[] cur, int pos, int left) {
        if (pos == cur.length - 1) {
            cur[pos] = left;
            out.add(cur.clone());
            return;
        }
        for (int v = 0; v <= left; v++) {
            cur[pos] = v;
            fill(out, cur, pos + 1, left - v);
        }
    }

    /**
     * Direct-summation normalizing constant of a mixed LLD network.
     *
     * @param lambda arrival rates (1 x R), zero on closed chains
     * @param L      demands at the queueing stations (M x R)
     * @param N      populations (1 x R), Inf on open chains
     * @param Z      delay demands (1 x R), may be null
     * @param mu     limited load-dependent scalings (M x W), W &gt;= 0, may be null
     * @param cutoff open-chain truncation, 1 x 1 or M x R, may be null (= Inf); read on open chains only
     * @return lG, XN, QN and QZ
     */
    public static Result pfqn_ncenum(Matrix lambda, Matrix L, Matrix N, Matrix Z, Matrix mu, Matrix cutoff) {
        final int M = L.getNumRows();
        final int R = L.getNumCols();
        double[] lam = new double[R];
        double[] Nv = new double[R];
        double[] Zv = new double[R];
        for (int r = 0; r < R; r++) {
            lam[r] = lambda.get(r);
            Nv[r] = N.get(r);
            Zv[r] = (Z == null || Z.isEmpty()) ? 0.0 : Z.get(r);
        }
        final int W = (mu == null || mu.isEmpty()) ? 0 : mu.getNumCols();
        if (W > 0 && mu.getNumRows() != M) {
            throw bad(String.format("mu must have one row per queueing station (%d).", M));
        }
        double[][] cut = new double[M][R];
        if (cutoff == null || cutoff.isEmpty()) {
            for (int i = 0; i < M; i++) {
                java.util.Arrays.fill(cut[i], Double.POSITIVE_INFINITY);
            }
        } else if (cutoff.getNumElements() == 1) {
            for (int i = 0; i < M; i++) {
                java.util.Arrays.fill(cut[i], cutoff.get(0));
            }
        } else if (cutoff.getNumRows() == M && cutoff.getNumCols() == R) {
            for (int i = 0; i < M; i++) {
                for (int r = 0; r < R; r++) {
                    cut[i][r] = cutoff.get(i, r);
                }
            }
        } else {
            throw bad(String.format("cutoff must be a scalar or an %d x %d matrix (stations x chains).", M, R));
        }
        for (int r = 0; r < R; r++) {
            if (Zv[r] < 0 || lam[r] < 0) {
                throw bad("pfqn_ncenum requires nonnegative demands, think times and arrival rates, and positive load-dependent scalings.");
            }
            for (int i = 0; i < M; i++) {
                if (L.get(i, r) < 0) {
                    throw bad("pfqn_ncenum requires nonnegative demands, think times and arrival rates, and positive load-dependent scalings.");
                }
            }
        }
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < W; j++) {
                if (!(mu.get(i, j) > 0)) {
                    throw bad("pfqn_ncenum requires nonnegative demands, think times and arrival rates, and positive load-dependent scalings.");
                }
            }
        }

        boolean[] isOpen = new boolean[R];
        int[] Nc = new int[R];
        for (int r = 0; r < R; r++) {
            isOpen[r] = Double.isInfinite(Nv[r]);
            if (!isOpen[r] && lam[r] > 0) {
                throw bad("An arrival rate cannot be specified on a closed chain.");
            }
            double n = isOpen[r] ? 0.0 : Nv[r];
            if (n < 0 || Math.abs(n - Math.rint(n)) > 0) {
                throw bad("pfqn_ncenum requires nonnegative integer closed populations.");
            }
            Nc[r] = (int) Math.rint(n);
        }

        double[][] rho = new double[M][R];
        double[][] logrho = new double[M][R];
        boolean[][] openActive = new boolean[M][R];
        int[][] cutI = new int[M][R];
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < R; r++) {
                rho[i][r] = isOpen[r] ? lam[r] * L.get(i, r) : L.get(i, r);
                logrho[i][r] = rho[i][r] > 0 ? Math.log(rho[i][r]) : 0.0;
                openActive[i][r] = isOpen[r] && rho[i][r] > 0;
                if (openActive[i][r]) {
                    if (Double.isNaN(cut[i][r]) || Double.isInfinite(cut[i][r]) || cut[i][r] < 0) {
                        throw bad("Method enum truncates every open chain at options.cutoff jobs per station and chain, "
                                + "and this model has an open chain with a non-finite cutoff. Set options.cutoff to a finite value.");
                    }
                    cutI[i][r] = (int) Math.rint(cut[i][r]);
                }
            }
        }

        int Ntot = 0;
        for (int r = 0; r < R; r++) {
            Ntot += Nc[r];
        }

        // Per station: sum the open box for every closed total t = 0..Ntot
        double[][] logPhi = new double[M][Ntot + 1];
        double[][][] Eopen = new double[M][Ntot + 1][R];
        double[][] Erate = new double[M][Ntot + 1];
        for (int i = 0; i < M; i++) {
            List<Integer> oi = new ArrayList<Integer>();
            for (int r = 0; r < R; r++) {
                if (openActive[i][r]) {
                    oi.add(r);
                }
            }
            int no = oi.size();
            int boxSize = 1;
            for (int k = 0; k < no; k++) {
                boxSize *= (cutI[i][oi.get(k)] + 1);
            }
            int[][] mbox = new int[boxSize][no];
            int[] s = new int[boxSize];
            double[] logp = new double[boxSize];
            int smax = 0;
            for (int b = 0; b < boxSize; b++) {
                int rem = b;
                for (int k = 0; k < no; k++) {
                    int r = oi.get(k);
                    int base = cutI[i][r] + 1;
                    int m = rem % base;
                    rem /= base;
                    mbox[b][k] = m;
                    s[b] += m;
                    logp[b] += m * logrho[i][r] - Gamma.logGamma(m + 1.0);
                }
                smax = Math.max(smax, s[b]);
            }
            int nmax = Ntot + smax;
            double[] a = new double[nmax + 1]; // a[j] = a_i(j), j >= 1
            double[] logA = new double[nmax + 1];
            for (int j = 1; j <= nmax; j++) {
                a[j] = W == 0 ? 1.0 : mu.get(i, Math.min(j, W) - 1);
                logA[j] = logA[j - 1] + Math.log(a[j]);
            }
            double[] lw = new double[boxSize];
            for (int t = 0; t <= Ntot; t++) {
                double lmax = Double.NEGATIVE_INFINITY;
                for (int b = 0; b < boxSize; b++) {
                    int n = t + s[b];
                    lw[b] = Gamma.logGamma(n + 1.0) - logA[n] + logp[b];
                    lmax = Math.max(lmax, lw[b]);
                }
                double sw = 0;
                double[] em = new double[no];
                double er = 0;
                for (int b = 0; b < boxSize; b++) {
                    double w = Math.exp(lw[b] - lmax);
                    sw += w;
                    for (int k = 0; k < no; k++) {
                        em[k] += w * mbox[b][k];
                    }
                    if (t >= 1) {
                        int n = t + s[b];
                        er += w * a[n] / n;
                    }
                }
                logPhi[i][t] = lmax + Math.log(sw);
                for (int k = 0; k < no; k++) {
                    Eopen[i][t][oi.get(k)] = em[k] / sw;
                }
                if (t >= 1) {
                    Erate[i][t] = er / sw;
                }
            }
        }

        // Closed compositions per chain over the stations it visits plus the delay (index M)
        List<Integer> closedR = new ArrayList<Integer>();
        for (int r = 0; r < R; r++) {
            if (!isOpen[r] && Nc[r] > 0) {
                closedR.add(r);
            }
        }
        int nC = closedR.size();
        int[][][] comp = new int[nC][][];
        double[][] pre = new double[nC][];
        for (int c = 0; c < nC; c++) {
            int r = closedR.get(c);
            List<Integer> sup = new ArrayList<Integer>();
            for (int i = 0; i < M; i++) {
                if (rho[i][r] > 0) {
                    sup.add(i);
                }
            }
            if (Zv[r] > 0) {
                sup.add(M);
            }
            if (sup.isEmpty()) {
                throw bad(String.format("Closed chain %d has a positive population but no station with positive demand.", r + 1));
            }
            List<int[]> ks = compositions(sup.size(), Nc[r]);
            comp[c] = new int[ks.size()][M + 1];
            pre[c] = new double[ks.size()];
            for (int row = 0; row < ks.size(); row++) {
                int[] kk = ks.get(row);
                double v = 0;
                for (int q = 0; q < kk.length; q++) {
                    int st = sup.get(q);
                    comp[c][row][st] = kk[q];
                    double lr = st == M ? (Zv[r] > 0 ? Math.log(Zv[r]) : 0.0) : logrho[st][r];
                    v += kk[q] * lr - Gamma.logGamma(kk[q] + 1.0);
                }
                pre[c][row] = v;
            }
        }

        // Joint enumeration by odometer over every closed chain
        double G = 0;
        double ref = Double.NEGATIVE_INFINITY;
        double[][] QC = new double[M + 1][R];
        double[][] QO = new double[M][R];
        double[][] XR = new double[M][R];
        int[] idx = new int[nC];
        int[] tot = new int[M];
        long visited = 0;
        while (true) {
            if ((++visited & 0xFFFFL) == 0 && jline.util.LineTimeout.exceeded()) {
                throw jline.util.LineTimeout.timeoutError("Enumeration exceeded the wall-clock time budget (options.timeout).");
            }
            java.util.Arrays.fill(tot, 0);
            double lw = 0;
            for (int c = 0; c < nC; c++) {
                int[] row = comp[c][idx[c]];
                for (int i = 0; i < M; i++) {
                    tot[i] += row[i];
                }
                lw += pre[c][idx[c]];
            }
            for (int i = 0; i < M; i++) {
                lw += logPhi[i][tot[i]];
            }
            if (lw > ref) {
                double scale = Double.isInfinite(ref) ? 0.0 : Math.exp(ref - lw);
                G *= scale;
                scaleAll(QC, scale);
                scaleAll(QO, scale);
                scaleAll(XR, scale);
                ref = lw;
            }
            double w = Math.exp(lw - ref);
            G += w;
            for (int c = 0; c < nC; c++) {
                int r = closedR.get(c);
                int[] row = comp[c][idx[c]];
                for (int i = 0; i <= M; i++) {
                    QC[i][r] += w * row[i];
                }
                for (int i = 0; i < M; i++) {
                    if (rho[i][r] > 0 && row[i] > 0) {
                        XR[i][r] += w * row[i] * Erate[i][tot[i]];
                    }
                }
            }
            for (int i = 0; i < M; i++) {
                for (int r = 0; r < R; r++) {
                    if (openActive[i][r]) {
                        QO[i][r] += w * Eopen[i][tot[i]][r];
                    }
                }
            }
            int c = 0;
            while (c < nC) {
                if (idx[c] < comp[c].length - 1) {
                    idx[c]++;
                    break;
                }
                idx[c] = 0;
                c++;
            }
            if (c == nC) {
                break;
            }
        }

        double lGN = ref + Math.log(G);
        double lG0 = 0;
        for (int i = 0; i < M; i++) {
            lG0 += logPhi[i][0];
        }
        Matrix QN = new Matrix(M, R);
        Matrix QZ = new Matrix(1, R);
        Matrix XN = new Matrix(1, R);
        for (int r = 0; r < R; r++) {
            if (isOpen[r]) {
                for (int i = 0; i < M; i++) {
                    QN.set(i, r, QO[i][r] / G);
                }
                QZ.set(r, lam[r] * Zv[r]);
                XN.set(r, lam[r]);
            }
        }
        for (int r : closedR) {
            for (int i = 0; i < M; i++) {
                QN.set(i, r, QC[i][r] / G);
            }
            QZ.set(r, QC[M][r] / G);
            if (Zv[r] > 0) {
                XN.set(r, QZ.get(r) / Zv[r]);
            } else {
                int istar = 0;
                for (int i = 1; i < M; i++) {
                    if (rho[i][r] > rho[istar][r]) {
                        istar = i;
                    }
                }
                XN.set(r, XR[istar][r] / G / L.get(istar, r));
            }
        }
        return new Result(lGN - lG0, XN, QN, QZ);
    }

    private static void scaleAll(double[][] A, double s) {
        for (double[] row : A) {
            for (int j = 0; j < row.length; j++) {
                row[j] *= s;
            }
        }
    }
}
