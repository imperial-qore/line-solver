/**
 * @file OQNRC: approximate MVA for open queueing networks with restricted capacity
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.mva;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineNumericalException;
import jline.util.matrix.Matrix;

/**
 * Approximate MVA of R. Buitenhek, G.-J. van Houtum, H. Zijm, "Approximate MVA algorithms
 * for open queueing networks with restricted capacity" (University of Twente, 1997). Port of
 * MATLAB {@code pfqn_oqnrc.m}.
 *
 * <p>An open network whose inner system holds at most {@code Ncap[g]} jobs of the classes in
 * token pool {@code g}. Blocked arrivals wait outside (WAITQ, the paper) or are lost (DROP).
 * Each pool is a closed token chain with a load-dependent synchronization station,
 * nu(1) = lam_g/q_g, q_g = 1 - lam_g/TH_g^C(N_g) (q_g = 1 under DROP), solved by the
 * approximate MVA recursion of the paper's Appendix over the population lattice. FCFS
 * multi-server stations use the residual-service approximation, PS and INF are exact.</p>
 */
public final class Pfqn_oqnrc {
    private Pfqn_oqnrc() {}

    /** Result of {@link #pfqn_oqnrc}. */
    public static final class Result {
        /** Mean number of jobs per station and class (M x R). */
        public Matrix Q;
        /** Throughput per station and class (M x R). */
        public Matrix T;
        /** Utilization per station and class (M x R). */
        public Matrix U;
        /** Mean response time per visit (M x R). */
        public Matrix R;
        /** Carried throughput of each class (1 x R). */
        public Matrix X;
        /** Mean number of class-r arrivals waiting outside the region (1 x R, WAITQ only). */
        public Matrix Qext;
        /** Loss probability of each class (1 x R, DROP only). */
        public Matrix Ploss;
        /** Multi-pool fixed point iterations. */
        public int iter;
    }

    /**
     * Runs OQNRC.
     *
     * @param lam      external arrival rate of each class (length R)
     * @param A        arrival rate of class r at station m (M x R)
     * @param S        mean service time (M x R)
     * @param SCV      squared coefficient of variation of the service time (M x R)
     * @param nservers servers per station, Infinity at a delay (length M)
     * @param isps     true at processor-sharing stations (length M)
     * @param pool     token pool of each class, 0-based (length R)
     * @param Ncap     tokens of each pool (length G)
     * @param waitq    true when blocked arrivals wait, false when they are lost
     * @param tol      multi-pool fixed point tolerance
     * @param iterMax  multi-pool fixed point iteration cap
     * @return the result
     */
    public static Result pfqn_oqnrc(double[] lam, Matrix A, Matrix S, Matrix SCV, double[] nservers,
                                    boolean[] isps, int[] pool, int[] Ncap, boolean waitq,
                                    double tol, int iterMax) {
        int M = A.getNumRows();
        int R = A.getNumCols();
        int G = Ncap.length;
        for (int g = 0; g < G; g++) {
            if (Ncap[g] < 1) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_oqnrc: Every token pool needs a positive integer number of tokens.");
            }
        }
        double[] lamg = new double[G];
        for (int r = 0; r < R; r++) {
            lamg[pool[r]] += lam[r];
        }
        for (int g = 0; g < G; g++) {
            if (lamg[g] <= 0) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_oqnrc: Every token pool needs a positive arrival rate.");
            }
        }
        boolean[] isdelay = new boolean[M];
        for (int m = 0; m < M; m++) {
            isdelay[m] = Double.isInfinite(nservers[m]);
        }
        double[][] D = new double[M][G];
        double[][] V = new double[M][G];
        double[][] ES = new double[M][G];
        double[][] ESrem = new double[M][G];
        for (int g = 0; g < G; g++) {
            for (int m = 0; m < M; m++) {
                double asum = 0, as = 0, as2 = 0;
                for (int r = 0; r < R; r++) {
                    if (pool[r] != g) {
                        continue;
                    }
                    double a = A.get(m, r);
                    double s = S.get(m, r);
                    asum += a;
                    as += a * s;
                    as2 += a * (1 + SCV.get(m, r)) * s * s;
                }
                if (asum <= 0) {
                    continue;
                }
                V[m][g] = asum / lamg[g];
                D[m][g] = as / lamg[g];
                ES[m][g] = D[m][g] / V[m][g];
                if (!isdelay[m] && ES[m][g] > 0) {
                    double c = nservers[m];
                    double ES2 = as2 / asum;
                    ESrem[m][g] = (c - 1) / (c + 1) * ES[m][g] / c + 2 / (c + 1) * (1 / c) * ES2 / (2 * ES[m][g]);
                }
            }
        }
        Lattice cs = new Lattice(lamg, D, V, ES, ESrem, S, pool, nservers, isdelay, isps);

        double[] q = new double[G];
        java.util.Arrays.fill(q, 1.0);
        double[][] THC = new double[G][];
        int it = 0;
        if (waitq) {
            for (it = 1; it <= iterMax; it++) {
                double[] qnew = q.clone();
                for (int g = 0; g < G; g++) {
                    boolean[] hasSync = new boolean[G];
                    java.util.Arrays.fill(hasSync, true);
                    hasSync[g] = false;
                    cs.run(Ncap, hasSync, q, false);
                    int base = 0;
                    for (int h = 0; h < G; h++) {
                        if (h != g) {
                            base += Ncap[h] * cs.stride[h];
                        }
                    }
                    THC[g] = new double[Ncap[g]];
                    for (int k = 1; k <= Ncap[g]; k++) {
                        THC[g][k - 1] = cs.TH[base + k * cs.stride[g]][g];
                    }
                    double thN = THC[g][Ncap[g] - 1];
                    if (lamg[g] >= thN * (1 - 1e-12)) {
                        throw new LineNumericalException(ErrorId.numerical("Instability"), String.format(
                                "pfqn_oqnrc: Token pool %d is unstable: its arrival rate %g is not below the throughput "
                                        + "%g of the region holding N=%d tokens, so the queue of waiting arrivals grows "
                                        + "without bound.", g + 1, lamg[g], thN, Ncap[g]));
                    }
                    qnew[g] = 1 - lamg[g] / thN;
                }
                double delta = 0;
                for (int g = 0; g < G; g++) {
                    delta = Math.max(delta, Math.abs(qnew[g] - q[g]));
                }
                q = qnew;
                if (G == 1 || delta < tol) {
                    break;
                }
            }
            if (it > iterMax) {
                it = iterMax;
            }
        }
        boolean[] all = new boolean[G];
        java.util.Arrays.fill(all, true);
        cs.run(Ncap, all, q, true);
        double[] THN = cs.TH[cs.TH.length - 1];

        double[] Xg = new double[G];
        double[] Qg = new double[G];
        double[] Pg = new double[G];
        for (int g = 0; g < G; g++) {
            if (waitq) {
                Xg[g] = lamg[g];
                double pik = 1.0, sum = 0.0;
                for (int k = 0; k < Ncap[g]; k++) {
                    sum += pik;
                    pik *= lamg[g] / THC[g][k];
                }
                double rho = lamg[g] / THC[g][Ncap[g] - 1];
                double Z = sum + pik / (1 - rho);
                Qg[g] = pik * rho / ((1 - rho) * (1 - rho)) / Z;
            } else {
                Xg[g] = THN[g];
                Pg[g] = Math.max(0.0, 1 - THN[g] / lamg[g]);
            }
        }
        Result res = new Result();
        res.Q = new Matrix(M, R);
        res.T = new Matrix(M, R);
        res.U = new Matrix(M, R);
        res.R = new Matrix(M, R);
        res.X = new Matrix(1, R);
        res.Qext = new Matrix(1, R);
        res.Ploss = new Matrix(1, R);
        for (int r = 0; r < R; r++) {
            int g = pool[r];
            for (int m = 0; m < M; m++) {
                double t = A.get(m, r) * Xg[g] / lamg[g];
                double qq = THN[g] * A.get(m, r) / lamg[g] * cs.ETr[m][r];
                res.T.set(m, r, t);
                res.Q.set(m, r, qq);
                res.U.set(m, r, t * S.get(m, r) / (isdelay[m] ? 1.0 : nservers[m]));
                res.R.set(m, r, t > 0 ? qq / t : 0.0);
            }
            res.X.set(0, r, lam[r] * Xg[g] / lamg[g]);
            res.Qext.set(0, r, Qg[g] * lam[r] / lamg[g]);
            res.Ploss.set(0, r, Pg[g]);
        }
        res.iter = it;
        return res;
    }

    /** Approximate MVA over the population lattice 0..Npop (pool 0 fastest). */
    private static final class Lattice {
        final double[] lamg;
        final double[][] D, V, ES, ESrem;
        final Matrix S;
        final int[] pool;
        final double[] c;
        final boolean[] isdelay, isps;
        double[][] TH;
        int[] stride;
        double[][] ETr;

        Lattice(double[] lamg, double[][] D, double[][] V, double[][] ES, double[][] ESrem, Matrix S, int[] pool,
                double[] c, boolean[] isdelay, boolean[] isps) {
            this.lamg = lamg;
            this.D = D;
            this.V = V;
            this.ES = ES;
            this.ESrem = ESrem;
            this.S = S;
            this.pool = pool;
            this.c = c;
            this.isdelay = isdelay;
            this.isps = isps;
        }

        void run(int[] Npop, boolean[] hasSync, double[] q, boolean wantET) {
            int M = D.length;
            int G = Npop.length;
            int Rn = pool.length;
            stride = new int[G];
            int P = 1;
            for (int g = 0; g < G; g++) {
                stride[g] = P;
                P *= Npop[g] + 1;
            }
            int cmax = 1;
            for (int m = 0; m < M; m++) {
                if (!isdelay[m]) {
                    cmax = Math.max(cmax, (int) c[m]);
                }
            }
            double[][][] pm = new double[P][M][cmax];
            for (int m = 0; m < M; m++) {
                pm[0][m][0] = 1.0;
            }
            double[][][] Qh = new double[P][M][G];
            double[][][] ELh = new double[P][M][G];
            double[][] sp0 = new double[P][G];
            for (double[] row : sp0) {
                java.util.Arrays.fill(row, 1.0);
            }
            double[][] sQ = new double[P][G];
            double[][] sL = new double[P][G];
            TH = new double[P][G];
            ETr = new double[M][Rn];
            int[] n = new int[G];
            for (int idx = 1; idx < P; idx++) {
                int rr = idx;
                for (int g = G - 1; g >= 0; g--) {
                    n[g] = rr / stride[g];
                    rr -= n[g] * stride[g];
                }
                for (int g = 0; g < G; g++) {
                    if (n[g] == 0) {
                        continue;
                    }
                    int prev = idx - stride[g];
                    double den = 0.0;
                    for (int m = 0; m < M; m++) {
                        if (V[m][g] <= 0) {
                            continue;
                        }
                        double base, fac;
                        if (isdelay[m]) {
                            base = 0.0;
                            fac = 1.0;
                        } else if (isps[m]) {
                            double tot = 0;
                            for (int h = 0; h < G; h++) {
                                tot += Qh[prev][m][h] + ELh[prev][m][h];
                            }
                            base = 0.0;
                            fac = 1 + tot / c[m];
                        } else {
                            base = 0.0;
                            for (int h = 0; h < G; h++) {
                                base += Qh[prev][m][h] * ESrem[m][h] + ELh[prev][m][h] * ES[m][h] / c[m];
                            }
                            fac = 1.0;
                        }
                        den += V[m][g] * (base + fac * ES[m][g]);
                        if (wantET && idx == P - 1) {
                            for (int r = 0; r < Rn; r++) {
                                if (pool[r] == g) {
                                    ETr[m][r] = base + fac * S.get(m, r);
                                }
                            }
                        }
                    }
                    if (hasSync[g]) {
                        den += (sL[prev][g] + sQ[prev][g] + sp0[prev][g] * q[g]) / lamg[g];
                    }
                    TH[idx][g] = n[g] / den;
                }
                for (int m = 0; m < M; m++) {
                    if (isdelay[m]) {
                        continue;
                    }
                    int cm = (int) c[m];
                    for (int h = 0; h < G; h++) {
                        if (n[h] == 0 || D[m][h] <= 0) {
                            continue;
                        }
                        int prev = idx - stride[h];
                        double Qp = 0, ELp = 0;
                        for (int k = 0; k < G; k++) {
                            Qp += Qh[prev][m][k];
                            ELp += ELh[prev][m][k];
                        }
                        double coef = D[m][h] * TH[idx][h];
                        Qh[idx][m][h] = coef / cm * (Qp + pm[prev][m][cm - 1]);
                        ELh[idx][m][h] = coef / cm * (ELp + Qp);
                        for (int l = 1; l < cm; l++) {
                            pm[idx][m][l] += coef / l * pm[prev][m][l - 1];
                        }
                    }
                    double s = 0;
                    for (int l = 1; l < cm; l++) {
                        s += pm[idx][m][l];
                    }
                    for (int h = 0; h < G; h++) {
                        s += Qh[idx][m][h];
                    }
                    pm[idx][m][0] = Math.max(0.0, 1 - s);
                }
                for (int g = 0; g < G; g++) {
                    if (hasSync[g] && n[g] > 0) {
                        int prev = idx - stride[g];
                        double ETs = (sL[prev][g] + sQ[prev][g] + sp0[prev][g] * q[g]) / lamg[g];
                        sQ[idx][g] = Math.min(1.0, TH[idx][g] / lamg[g] * (sQ[prev][g] + sp0[prev][g] * q[g]));
                        sL[idx][g] = TH[idx][g] * ETs;
                        sp0[idx][g] = 1 - sQ[idx][g];
                    }
                }
            }
        }
    }
}
