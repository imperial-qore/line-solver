/**
 * QRF No-Blocking MMI (Minimize Mutual Information) Approximation.
 * Port of MATLAB qrf_noblo_mmi.m.
 * @since LINE 3.0
 */
package jline.api.mapqn;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

public final class Mapqn_qrf_noblo_mmi {
    private Mapqn_qrf_noblo_mmi() {}

    private static final double LOGTOL = 1e-6;

    public static Mapqn_solution solve(int M, int MR_input, int[] K, int N,
                                       double[][][] mu, double[][][] v, double[][] rt) {
        final int MR = 1;
        final double[][] BB = new double[1][M];
        final int[] F = new int[M];
        for (int i = 0; i < M; i++) F[i] = N;

        int Kmax = 0;
        for (int kv : K) if (kv > Kmax) Kmax = kv;
        final int KmaxF = Kmax;

        final double[][][][] q = new double[M][M][Kmax][Kmax];
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < M; j++) {
                for (int k = 0; k < K[i]; k++) {
                    for (int h = 0; h < K[i]; h++) {
                        q[i][j][k][h] = (j != i)
                                ? rt[i][j] * mu[i][k][h]
                                : v[i][k][h] + rt[i][i] * mu[i][k][h];
                    }
                }
            }
        }

        final int numVars = computeNumVars(M, N, Kmax, MR);
        double[] x0 = new double[numVars];
        double[] lb = new double[numVars];
        double[] ub = new double[numVars];
        for (int i = 0; i < numVars; i++) {
            lb[i] = 0.0;
            ub[i] = 1.0;
        }

        ConstraintSet cs = buildConstraints(q, M, MR, BB, F, N, K, Kmax, numVars);

        double[][] Aeq = cs.aeq.toArray(new double[0][]);
        double[] beq = new double[cs.beq.size()];
        for (int i = 0; i < cs.beq.size(); i++) beq[i] = cs.beq.get(i);

        double[][] Aub = cs.aub.isEmpty() ? null : cs.aub.toArray(new double[0][]);
        double[] bub = null;
        if (!cs.bub.isEmpty()) {
            bub = new double[cs.bub.size()];
            for (int i = 0; i < cs.bub.size(); i++) bub[i] = cs.bub.get(i);
        }

        final int Mf = M;
        final int Nf = N;
        final int MRf = MR;
        final int[] Kf = K;
        final int[] Ff = F;

        Mapqn_nlp_solver.ObjectiveFn objective = new Mapqn_nlp_solver.ObjectiveFn() {
            public double apply(double[] x) {
                return mmiObjective(x, Mf, Nf, Kf, KmaxF, Ff, MRf);
            }
        };
        Mapqn_nlp_solver.GradientFn gradient = new Mapqn_nlp_solver.GradientFn() {
            public void apply(double[] x, double[] gradOut) {
                mmiGradient(x, gradOut, Mf, Nf, Kf, KmaxF, Ff, MRf);
            }
        };

        double[] start = Mapqn_nlp_solver.feasibleStart(Aeq, beq, Aub, bub, numVars);
        if (start != null) x0 = start;
        double[] xOpt = Mapqn_nlp_solver.solve(objective, gradient, numVars,
                Aeq, beq, Aub, bub, lb, ub, x0);

        return extractResults(xOpt, M, N, K, Kmax, F, MR);
    }

    /**
     * Mutual-information objective, read straight off the flat variable vector.
     *
     * <p>Shared by {@code qrf.mmi} and {@code qrf.mmi.ld}: the two differ in
     * their constraint matrices (load dependence enters q), not in the
     * objective. Working on the flat array avoids rebuilding the seven-level
     * boxed array on every evaluation, which the line search performs tens of
     * times per iteration.
     */
    public static double mmiObjective(double[] x, int M, int N, int[] K, int Kmax,
                                      int[] F, int MR) {
        double fobj = 0.0;
        for (int m = 0; m < MR; m++) {
            for (int i = 0; i < M; i++) {
                for (int ki = 0; ki < K[i]; ki++) {
                    for (int j = 0; j < M; j++) {
                        if (i == j) continue;
                        for (int kj = 0; kj < K[j]; kj++) {
                            for (int ni = 0; ni <= F[i]; ni++) {   // D1: from n = 0
                                double pii = x[p2Index(i, ni, ki, i, ni, ki, m, M, N, Kmax, MR)];
                                double logPii = Math.log(LOGTOL + pii);
                                for (int nj = 0; nj <= F[j]; nj++) {   // D1: from n = 0
                                    double pij = x[p2Index(i, ni, ki, j, nj, kj, m, M, N, Kmax, MR)];
                                    double pjj = x[p2Index(j, nj, kj, j, nj, kj, m, M, N, Kmax, MR)];
                                    fobj += pij * (Math.log(LOGTOL + pij) - logPii
                                            - Math.log(LOGTOL + pjj));
                                }
                            }
                        }
                    }
                }
            }
        }
        return fobj;
    }

    /**
     * Gradient of {@link #mmiObjective}, accumulated into {@code grad}.
     *
     * <p>For a term {@code t = pij (log pij - log pii - log pjj)} the three
     * partials are {@code dt/dpij = log pij - log pii - log pjj + pij/pij'},
     * {@code dt/dpii = -pij/pii'} and {@code dt/dpjj = -pij/pjj'}, with a
     * primed denominator standing for the LOGTOL-shifted value. The joint
     * variable pij is distinct from both marginals because i != j, so no term
     * aliases its own partials.
     */
    public static void mmiGradient(double[] x, double[] grad, int M, int N, int[] K, int Kmax,
                                   int[] F, int MR) {
        for (int m = 0; m < MR; m++) {
            for (int i = 0; i < M; i++) {
                for (int ki = 0; ki < K[i]; ki++) {
                    for (int j = 0; j < M; j++) {
                        if (i == j) continue;
                        for (int kj = 0; kj < K[j]; kj++) {
                            for (int ni = 0; ni <= F[i]; ni++) {   // D1: from n = 0
                                int idxII = p2Index(i, ni, ki, i, ni, ki, m, M, N, Kmax, MR);
                                double pii = x[idxII];
                                double logPii = Math.log(LOGTOL + pii);
                                for (int nj = 0; nj <= F[j]; nj++) {   // D1: from n = 0
                                    int idxIJ = p2Index(i, ni, ki, j, nj, kj, m, M, N, Kmax, MR);
                                    int idxJJ = p2Index(j, nj, kj, j, nj, kj, m, M, N, Kmax, MR);
                                    double pij = x[idxIJ];
                                    double pjj = x[idxJJ];
                                    grad[idxIJ] += Math.log(LOGTOL + pij) - logPii
                                            - Math.log(LOGTOL + pjj) + pij / (LOGTOL + pij);
                                    grad[idxII] -= pij / (LOGTOL + pii);
                                    grad[idxJJ] -= pij / (LOGTOL + pjj);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /**
     * Maximum-entropy objective, returned as the NEGATIVE entropy of the
     * per-station marginals because the solver MINIMIZES and the AMPL model
     * states it as {@code maximize H}. Returning {@code +H} (as every port did
     * until 2026-08-29) selects the minimum-entropy face of the polytope
     * instead, under a method documented as maximum-entropy.
     */
    public static double memObjective(double[] x, int M, int N, int[] K, int Kmax,
                                      int[] F, int MR) {
        double fobj = 0.0;
        for (int m = 0; m < MR; m++) {
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K[i]; k++) {
                    for (int ni = 1; ni <= F[i]; ni++) {
                        double p = x[p2Index(i, ni, k, i, ni, k, m, M, N, Kmax, MR)];
                        fobj += p * Math.log(LOGTOL + p);
                    }
                }
            }
        }
        return fobj;
    }

    /** Gradient of {@link #memObjective}, accumulated into {@code grad}. */
    public static void memGradient(double[] x, double[] grad, int M, int N, int[] K, int Kmax,
                                   int[] F, int MR) {
        for (int m = 0; m < MR; m++) {
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K[i]; k++) {
                    for (int ni = 1; ni <= F[i]; ni++) {
                        int idx = p2Index(i, ni, k, i, ni, k, m, M, N, Kmax, MR);
                        double p = x[idx];
                        grad[idx] += Math.log(LOGTOL + p) + p / (LOGTOL + p);
                    }
                }
            }
        }
    }

    /**
     * Convex perspective Bethe / tree-reweighted free entropy at the sharp
     * global convexity threshold {@code lambda = 1/(M-1)}, the objective of
     * {@code qrf.bethe}.
     *
     * <p>On any feasible point satisfying SYMMETRY and MARGINALS (including
     * multi-configuration BAS tensors with {@code MR >= 1}),
     * {@code lambda*sum_{i!=j} I(X_i;X_j) - sum_i H(X_i)} equals the
     * perspective form
     * {@code c*sum_{m,i,x_i} p_ii*log(p_ii) + lambda*sum_{m,i!=j,x_i,x_j} p_ij*log(p_ij/p_ii)}
     * with {@code c = 1 - (M-1)*lambda}. Each term {@code p_ij*log(p_ij/p_ii)}
     * is jointly convex on the nonnegative orthant, and {@code c >= 0} iff
     * {@code lambda <= 1/(M-1)} (Heskes 2006). At {@code lambda = 1/(M-1)} for
     * {@code M >= 2}, {@code c = 0}.
     *
     * <p>Consistent mixture smoothing evaluates the perspective functional at
     * {@code p_ii~ = (1-eps)*p_ii + eps*u_i}, {@code p_ij~ = (1-eps)*p_ij + eps*u_ij}
     * with {@code S_i = (F_i+1)*K_i}, {@code u_i = 1/(S_i*MR)},
     * {@code u_ij = 1/(S_i*S_j*MR)} and {@code eps = LOGTOL}, preserving
     * marginal consistency and global convexity up to {@code p = 0}.
     */
    public static double betheObjective(double[] x, int M, int N, int[] K, int Kmax,
                                        int[] F, int MR) {
        final double eps = LOGTOL;
        final double oneMEps = 1.0 - eps;
        final double lambda = (M > 1) ? 1.0 / (M - 1) : 0.0;
        final double c = 1.0 - (M - 1) * lambda;
        final int[] S = new int[M];
        for (int i = 0; i < M; i++) S[i] = (F[i] + 1) * K[i];
        double fobj = 0.0;
        if (c != 0.0) {
            for (int m = 0; m < MR; m++) {
                for (int i = 0; i < M; i++) {
                    double ui = 1.0 / ((double) S[i] * MR);
                    for (int k = 0; k < K[i]; k++) {
                        for (int ni = 0; ni <= F[i]; ni++) {
                            double pt = oneMEps * x[p2Index(i, ni, k, i, ni, k, m, M, N, Kmax, MR)]
                                    + eps * ui;
                            fobj += c * pt * Math.log(pt);
                        }
                    }
                }
            }
        }
        if (lambda != 0.0) {
            for (int m = 0; m < MR; m++) {
                for (int i = 0; i < M; i++) {
                    double ui = 1.0 / ((double) S[i] * MR);
                    for (int ki = 0; ki < K[i]; ki++) {
                        for (int j = 0; j < M; j++) {
                            if (i == j) continue;
                            double uij = 1.0 / ((double) S[i] * S[j] * MR);
                            for (int kj = 0; kj < K[j]; kj++) {
                                for (int ni = 0; ni <= F[i]; ni++) {
                                    double piiT = oneMEps
                                            * x[p2Index(i, ni, ki, i, ni, ki, m, M, N, Kmax, MR)]
                                            + eps * ui;
                                    double logPiiT = Math.log(piiT);
                                    for (int nj = 0; nj <= F[j]; nj++) {
                                        double pijT = oneMEps
                                                * x[p2Index(i, ni, ki, j, nj, kj, m, M, N, Kmax, MR)]
                                                + eps * uij;
                                        fobj += lambda * pijT * (Math.log(pijT) - logPiiT);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        return fobj;
    }

    /**
     * Exact free-variable gradient of {@link #betheObjective}, accumulated into {@code grad}.
     *
     * <p>{@code dg/dp_ij = (1-eps)*lambda*(log p_ij~ - log p_ii~ + 1)} for {@code i != j},
     * and {@code dg/dp_ii = (1-eps)*(c*(log p_ii~ + 1) - (lambda/p_ii~)*sum_{j!=i,kj,nj} p_ij~)}.
     */
    public static void betheGradient(double[] x, double[] grad, int M, int N, int[] K, int Kmax,
                                     int[] F, int MR) {
        final double eps = LOGTOL;
        final double oneMEps = 1.0 - eps;
        final double lambda = (M > 1) ? 1.0 / (M - 1) : 0.0;
        final double c = 1.0 - (M - 1) * lambda;
        final int[] S = new int[M];
        for (int i = 0; i < M; i++) S[i] = (F[i] + 1) * K[i];
        if (c != 0.0) {
            for (int m = 0; m < MR; m++) {
                for (int i = 0; i < M; i++) {
                    double ui = 1.0 / ((double) S[i] * MR);
                    for (int k = 0; k < K[i]; k++) {
                        for (int ni = 0; ni <= F[i]; ni++) {
                            int idx = p2Index(i, ni, k, i, ni, k, m, M, N, Kmax, MR);
                            double pt = oneMEps * x[idx] + eps * ui;
                            grad[idx] += oneMEps * c * (Math.log(pt) + 1.0);
                        }
                    }
                }
            }
        }
        if (lambda != 0.0) {
            for (int m = 0; m < MR; m++) {
                for (int i = 0; i < M; i++) {
                    double ui = 1.0 / ((double) S[i] * MR);
                    for (int ki = 0; ki < K[i]; ki++) {
                        for (int j = 0; j < M; j++) {
                            if (i == j) continue;
                            double uij = 1.0 / ((double) S[i] * S[j] * MR);
                            for (int kj = 0; kj < K[j]; kj++) {
                                for (int ni = 0; ni <= F[i]; ni++) {
                                    int idxII = p2Index(i, ni, ki, i, ni, ki, m, M, N, Kmax, MR);
                                    double piiT = oneMEps * x[idxII] + eps * ui;
                                    double logPiiT = Math.log(piiT);
                                    double sumPijT = 0.0;
                                    for (int nj = 0; nj <= F[j]; nj++) {
                                        int idxIJ = p2Index(i, ni, ki, j, nj, kj, m, M, N, Kmax, MR);
                                        double pijT = oneMEps * x[idxIJ] + eps * uij;
                                        grad[idxIJ] += oneMEps * lambda
                                                * (Math.log(pijT) - logPiiT + 1.0);
                                        sumPijT += pijT;
                                    }
                                    grad[idxII] -= oneMEps * lambda * (sumPijT / piiT);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    public static int computeNumVars(int M, int N, int Kmax, int MR) {
        return M * (N + 1) * Kmax * M * (N + 1) * Kmax * MR + M * Kmax;
    }

    public static int p2Index(int j, int nj, int k, int i, int ni, int h, int m,
                              int M, int N, int Kmax, int MR) {
        int idx = (N + 1) * Kmax * M * (N + 1) * Kmax * MR * j;
        idx += Kmax * M * (N + 1) * Kmax * MR * nj;
        idx += M * (N + 1) * Kmax * MR * k;
        idx += (N + 1) * Kmax * MR * i;
        idx += Kmax * MR * ni;
        idx += MR * h;
        idx += m;
        return idx;
    }

    public static int eIndex(int i, int k, int M, int N, int Kmax, int MR) {
        int p2Size = M * (N + 1) * Kmax * M * (N + 1) * Kmax * MR;
        return p2Size + Kmax * i + k;
    }

    public static Double[][][][][][][] unflattenP2(double[] x, int M, int N, int Kmax, int MR) {
        Double[][][][][][][] p2 = new Double[M][N + 1][Kmax][M][N + 1][Kmax][MR];
        int ctr = 0;
        for (int j = 0; j < M; j++) {
            for (int nj = 0; nj <= N; nj++) {
                for (int k = 0; k < Kmax; k++) {
                    for (int i = 0; i < M; i++) {
                        for (int ni = 0; ni <= N; ni++) {
                            for (int h = 0; h < Kmax; h++) {
                                for (int m = 0; m < MR; m++) {
                                    p2[j][nj][k][i][ni][h][m] = Double.valueOf(x[ctr++]);
                                }
                            }
                        }
                    }
                }
            }
        }
        return p2;
    }

    public static Mapqn_solution extractResults(double[] xOpt, int M, int N, int[] K, int Kmax,
                                                int[] F, int MR) {
        return extractResults(xOpt, M, N, K, Kmax, F, MR, null);
    }

    /**
     * The diagonal marginals of the optimal tensor, plus the ALPHA-WEIGHTED
     * mean BN_i when a load-dependent scaling is given.
     *
     * <p>BN is the mean number of jobs actually in service: E[min(n,c)] at a
     * c-server station, E[n] at a delay and P(n &gt;= 1) where alpha is 1. It is
     * what the departure rate is proportional to, since alpha(i,n) scales the
     * completion rate, so a station's throughput is BN/stime exactly at the
     * relaxed point. With a null alpha it equals UN, which is why the
     * alpha-free arms need no separate readout.
     *
     * @param alpha (M x N) load-dependent scaling, or null for load independent
     */
    public static Mapqn_solution extractResults(double[] xOpt, int M, int N, int[] K, int Kmax,
                                                int[] F, int MR, double[][] alpha) {
        Double[][][][][][][] p2 = unflattenP2(xOpt, M, N, Kmax, MR);
        double[] UN = new double[M];
        double[] QN = new double[M];
        double[] BN = new double[M];
        for (int ti = 0; ti < M; ti++) {
            for (int m = 0; m < MR; m++) {
                for (int ni = 1; ni <= F[ti]; ni++) {
                    double a = (alpha != null && ni - 1 < alpha[ti].length)
                            ? alpha[ti][ni - 1] : 1.0;
                    for (int ki = 0; ki < K[ti]; ki++) {
                        UN[ti] += p2[ti][ni][ki][ti][ni][ki][m];
                        QN[ti] += ni * p2[ti][ni][ki][ti][ni][ki][m];
                        BN[ti] += a * p2[ti][ni][ki][ti][ni][ki][m];
                    }
                }
            }
        }
        Map<String, Double> vars = new HashMap<String, Double>();
        for (int i = 0; i < M; i++) {
            vars.put("UN_" + (i + 1), Double.valueOf(UN[i]));
            vars.put("QN_" + (i + 1), Double.valueOf(QN[i]));
            vars.put("BN_" + (i + 1), Double.valueOf(BN[i]));
        }
        return new Mapqn_solution(0.0, vars);
    }

    public static final class ConstraintSet {
        public final List<double[]> aeq;
        public final List<Double> beq;
        public final List<double[]> aub;
        public final List<Double> bub;

        public ConstraintSet(List<double[]> aeq, List<Double> beq,
                             List<double[]> aub, List<Double> bub) {
            this.aeq = aeq;
            this.beq = beq;
            this.aub = aub;
            this.bub = bub;
        }
    }

    /**
     * Population-free form, matching the q of qrboundsbas_skel.mod. Used by the
     * qrf_noblo_mmi / qrf_noblo_mem variants, which have no load dependence.
     */
    public static ConstraintSet buildConstraints(double[][][][] q, int M, int MR, double[][] BB,
                                                 int[] F, int N, int[] K, int Kmax, int numVars) {
        return buildConstraintsCore(q, null, M, MR, BB, F, N, K, Kmax, numVars);
    }

    /**
     * Load-dependent form, matching the five-index q of qrboundsrsrd_skel.mod:11
     * whose last index is the population of the EMITTING station. A 4D q cannot
     * represent load dependence: the balance families would be unable to tell
     * the rate at which station i empties at population n from the rate at n'.
     */
    public static ConstraintSet buildConstraintsLd(double[][][][][] q, int M, int MR, double[][] BB,
                                                   int[] F, int N, int[] K, int Kmax, int numVars) {
        return buildConstraintsCore(null, q, M, MR, BB, F, N, K, Kmax, numVars);
    }

    private static double qAt(double[][][][] q4, double[][][][][] q5,
                              int i, int j, int k, int h, int n) {
        return (q5 != null) ? q5[i][j][k][h][n] : q4[i][j][k][h];
    }

    private static ConstraintSet buildConstraintsCore(double[][][][] q4, double[][][][][] q5,
                                                      int M, int MR, double[][] BB,
                                                      int[] F, int N, int[] K, int Kmax,
                                                      int numVars) {
        final boolean loadDependent = (q5 != null);
        List<double[]> aeq = new ArrayList<double[]>();
        List<Double> beq = new ArrayList<Double>();
        List<double[]> aub = new ArrayList<double[]>();
        List<Double> bub = new ArrayList<Double>();

        // ONE: normalization
        for (int j = 0; j < M; j++) {
            double[] row = new double[numVars];
            for (int nj = 0; nj <= N; nj++) {
                for (int k = 0; k < K[j]; k++) {
                    for (int m = 0; m < MR; m++) {
                        row[p2Index(j, nj, k, j, nj, k, m, M, N, Kmax, MR)] += 1.0;
                    }
                }
            }
            aeq.add(row);
            beq.add(Double.valueOf(1.0));
        }

        // ZERO1: i==j and ni==nj and h!=k
        for (int j = 0; j < M; j++)
            for (int k = 0; k < K[j]; k++)
                for (int nj = 0; nj <= N; nj++)
                    for (int i = 0; i < M; i++)
                        for (int h = 0; h < K[i]; h++)
                            for (int ni = 0; ni <= N; ni++)
                                for (int m = 0; m < MR; m++) {
                                    if (i == j && nj == ni && h != k) {
                                        double[] row = new double[numVars];
                                        row[p2Index(j, nj, k, i, ni, h, m, M, N, Kmax, MR)] = 1.0;
                                        aeq.add(row);
                                        beq.add(Double.valueOf(0.0));
                                    }
                                }

        // ZERO2: i==j and nj!=ni
        for (int j = 0; j < M; j++)
            for (int k = 0; k < K[j]; k++)
                for (int nj = 0; nj <= N; nj++)
                    for (int i = 0; i < M; i++)
                        for (int h = 0; h < K[i]; h++)
                            for (int ni = 0; ni <= N; ni++)
                                for (int m = 0; m < MR; m++) {
                                    if (i == j && nj != ni) {
                                        double[] row = new double[numVars];
                                        row[p2Index(j, nj, k, i, ni, h, m, M, N, Kmax, MR)] = 1.0;
                                        aeq.add(row);
                                        beq.add(Double.valueOf(0.0));
                                    }
                                }

        // ZERO3: i!=j and nj+ni>N
        for (int j = 0; j < M; j++)
            for (int k = 0; k < K[j]; k++)
                for (int nj = 0; nj <= N; nj++)
                    for (int i = 0; i < M; i++)
                        for (int h = 0; h < K[i]; h++)
                            for (int ni = 0; ni <= N; ni++)
                                for (int m = 0; m < MR; m++) {
                                    if (i != j && nj + ni > N) {
                                        double[] row = new double[numVars];
                                        row[p2Index(j, nj, k, i, ni, h, m, M, N, Kmax, MR)] = 1.0;
                                        aeq.add(row);
                                        beq.add(Double.valueOf(0.0));
                                    }
                                }

        // ZERO5: BB[m,j]==1 for m >= 1 (0-based) => p2[j,0,...]=0.
        // Vacuous at MR==1, live for the blocking configurations.
        for (int j = 0; j < M; j++)
            for (int k = 0; k < K[j]; k++)
                for (int i = 0; i < M; i++)
                    for (int h = 0; h < K[i]; h++)
                        for (int ni = 0; ni <= F[i]; ni++)
                            for (int m = 1; m < MR; m++) {
                                if (BB[m][j] == 1.0) {
                                    double[] row = new double[numVars];
                                    row[p2Index(j, 0, k, i, ni, h, m, M, N, Kmax, MR)] = 1.0;
                                    aeq.add(row);
                                    beq.add(Double.valueOf(0.0));
                                }
                            }

        // ZERO6: nj > F[j]
        for (int j = 0; j < M; j++)
            for (int k = 0; k < K[j]; k++)
                for (int nj = F[j] + 1; nj <= N; nj++)
                    for (int i = 0; i < M; i++)
                        for (int h = 0; h < K[i]; h++)
                            for (int ni = 0; ni <= N; ni++)
                                for (int m = 0; m < MR; m++) {
                                    double[] row = new double[numVars];
                                    row[p2Index(j, nj, k, i, ni, h, m, M, N, Kmax, MR)] = 1.0;
                                    aeq.add(row);
                                    beq.add(Double.valueOf(0.0));
                                }

        // SYMMETRY
        for (int j = 0; j < M; j++)
            for (int nj = 0; nj <= N; nj++)
                for (int k = 0; k < K[j]; k++)
                    for (int i = 0; i < M; i++)
                        for (int ni = 0; ni <= N; ni++)
                            for (int h = 0; h < K[i]; h++)
                                for (int m = 0; m < MR; m++) {
                                    double[] row = new double[numVars];
                                    row[p2Index(i, ni, h, j, nj, k, m, M, N, Kmax, MR)] += 1.0;
                                    row[p2Index(j, nj, k, i, ni, h, m, M, N, Kmax, MR)] -= 1.0;
                                    aeq.add(row);
                                    beq.add(Double.valueOf(0.0));
                                }

        // MARGINALS
        for (int j = 0; j < M; j++)
            for (int k = 0; k < K[j]; k++)
                for (int nj = 0; nj <= N; nj++)
                    for (int i = 0; i < M; i++)
                        for (int m = 0; m < MR; m++) {
                            if (i != j) {
                                double[] row = new double[numVars];
                                row[p2Index(j, nj, k, j, nj, k, m, M, N, Kmax, MR)] += 1.0;
                                // see _kb/03-api-layer.md for rationale
                                for (int ni = 0; ni <= N; ni++) {
                                    for (int h = 0; h < K[i]; h++) {
                                        row[p2Index(j, nj, k, i, ni, h, m, M, N, Kmax, MR)] -= 1.0;
                                    }
                                }
                                aeq.add(row);
                                beq.add(Double.valueOf(0.0));
                            }
                        }

        // UEFF
        for (int j = 0; j < M; j++)
            for (int i = 0; i < M; i++)
                for (int ki = 0; ki < K[i]; ki++) {
                    double[] row = new double[numVars];
                    row[eIndex(i, ki, M, N, Kmax, MR)] += 1.0;
                    for (int nj = 0; nj <= N; nj++)
                        for (int kj = 0; kj < K[j]; kj++)
                            for (int m = 0; m < MR; m++)
                                for (int ni = 1; ni <= N; ni++) {
                                    if (BB[m][i] == 0.0) {
                                        row[p2Index(j, nj, kj, i, ni, ki, m, M, N, Kmax, MR)] -= 1.0;
                                    }
                                }
                    aeq.add(row);
                    beq.add(Double.valueOf(0.0));
                }

        // see _kb/03-api-layer.md for rationale
        for (int i = 0; i < M; i++)
            for (int k = 0; k < K[i]; k++) {
                double[] row = new double[numVars];
                if (loadDependent) {
                    for (int ni = 1; ni <= F[i]; ni++)
                        for (int m = 0; m < MR; m++)
                            for (int j = 0; j < M; j++)
                                for (int h = 0; h < K[i]; h++) {
                                    row[p2Index(i, ni, k, i, ni, k, m, M, N, Kmax, MR)]
                                            += q5[i][j][k][h][ni];
                                    row[p2Index(i, ni, h, i, ni, h, m, M, N, Kmax, MR)]
                                            -= q5[i][j][h][k][ni];
                                }
                } else {
                    for (int j = 0; j < M; j++)
                        for (int h = 0; h < K[i]; h++) {
                            row[eIndex(i, k, M, N, Kmax, MR)] += q4[i][j][k][h];
                        }
                    for (int j = 0; j < M; j++)
                        for (int h = 0; h < K[i]; h++) {
                            row[eIndex(i, h, M, N, Kmax, MR)] -= q4[i][j][h][k];
                        }
                }
                aeq.add(row);
                beq.add(Double.valueOf(0.0));
            }

        // THM2
        for (int j = 0; j < M; j++)
            for (int k = 0; k < K[j]; k++)
                for (int nj = 0; nj <= F[j]; nj++)
                    for (int m = 0; m < MR; m++) {
                        double[] row = new double[numVars];
                        for (int i = 0; i < M; i++)
                            for (int ni = 1; ni <= F[i]; ni++)
                                for (int ki = 0; ki < K[i]; ki++) {
                                    row[p2Index(j, nj, k, i, ni, ki, m, M, N, Kmax, MR)] += (double) ni;
                                }
                        row[p2Index(j, nj, k, j, nj, k, m, M, N, Kmax, MR)] -= (double) N;
                        aeq.add(row);
                        beq.add(Double.valueOf(0.0));
                    }

        // COR1
        double[] rowCor = new double[numVars];
        for (int m = 0; m < MR; m++)
            for (int i = 0; i < M; i++)
                for (int j = 0; j < M; j++)
                    for (int nj = 1; nj <= F[j]; nj++)
                        for (int ni = 1; ni <= F[i]; ni++)
                            for (int ki = 0; ki < K[i]; ki++)
                                for (int kj = 0; kj < K[j]; kj++) {
                                    rowCor[p2Index(j, nj, kj, i, ni, ki, m, M, N, Kmax, MR)] += (double) (ni * nj);
                                }
        aeq.add(rowCor);
        beq.add(Double.valueOf((double) (N * N)));

        // see _kb/03-api-layer.md for rationale

        // THM30 {i, u}: balance across the ni = 0 boundary of station i.
        for (int i = 0; i < M; i++)
            for (int u = 0; u < K[i]; u++) {
                double[] row = new double[numVars];
                for (int j = 0; j < M; j++) {
                    if (j == i) continue;
                    for (int nj = 1; nj <= F[j]; nj++)
                        for (int k = 0; k < K[j]; k++) {
                            double coef = 0.0;
                            for (int h = 0; h < K[j]; h++) coef += qAt(q4, q5, j, i, k, h, nj);
                            if (coef == 0.0) continue;
                            for (int m = 0; m < MR; m++) {
                                if (BB[m][j] != 0.0) continue;
                                row[p2Index(j, nj, k, i, 0, u, m, M, N, Kmax, MR)] += coef;
                            }
                        }
                }
                for (int j = 0; j < M; j++) {
                    if (j == i) continue;
                    for (int nj = 0; nj <= F[j]; nj++)
                        for (int k = 0; k < K[i]; k++) {
                            // Population index 1, not 0: the AMPL right-hand side
                            // is p2[j,nj,h, i,0+1,k, m].
                            double coef = qAt(q4, q5, i, j, k, u, 1);
                            if (coef == 0.0) continue;
                            for (int h = 0; h < K[j]; h++)
                                for (int m = 0; m < MR; m++) {
                                    if (BB[m][i] != 0.0) continue;
                                    row[p2Index(j, nj, h, i, 1, k, m, M, N, Kmax, MR)] -= coef;
                                }
                        }
                }
                aeq.add(row);
                beq.add(Double.valueOf(0.0));
            }

        // THM3 {i, ni in 0..F[i]-1}: balance across the ni -> ni+1 boundary.
        for (int i = 0; i < M; i++)
            for (int ni = 0; ni < F[i]; ni++) {
                double[] row = new double[numVars];
                for (int j = 0; j < M; j++) {
                    if (j == i) continue;
                    for (int nj = 1; nj <= F[j]; nj++)
                        for (int k = 0; k < K[j]; k++) {
                            double coef = 0.0;
                            for (int h = 0; h < K[j]; h++) coef += qAt(q4, q5, j, i, k, h, nj);
                            if (coef == 0.0) continue;
                            for (int u = 0; u < K[i]; u++)
                                for (int m = 0; m < MR; m++) {
                                    if (BB[m][j] != 0.0) continue;
                                    row[p2Index(j, nj, k, i, ni, u, m, M, N, Kmax, MR)] += coef;
                                }
                        }
                }
                for (int j = 0; j < M; j++) {
                    if (j == i) continue;
                    for (int nj = 0; nj <= F[j]; nj++)
                        for (int k = 0; k < K[i]; k++) {
                            double coef = 0.0;
                            for (int h = 0; h < K[i]; h++) coef += qAt(q4, q5, i, j, k, h, ni + 1);
                            if (coef == 0.0) continue;
                            for (int u = 0; u < K[j]; u++)
                                for (int m = 0; m < MR; m++) {
                                    if (BB[m][i] != 0.0) continue;
                                    row[p2Index(j, nj, u, i, ni + 1, k, m, M, N, Kmax, MR)] -= coef;
                                }
                        }
                }
                aeq.add(row);
                beq.add(Double.valueOf(0.0));
            }

        // THM4
        for (int j = 0; j < M; j++)
            for (int k = 0; k < K[j]; k++)
                for (int i = 0; i < M; i++)
                    for (int m = 0; m < MR; m++) {
                        double[] row = new double[numVars];
                        for (int t = 0; t < M; t++)
                            for (int h = 0; h < K[t]; h++)
                                for (int njIdx = 0; njIdx <= N; njIdx++)
                                    for (int nt = 0; nt <= N; nt++) {
                                        row[p2Index(j, njIdx, k, t, nt, h, m, M, N, Kmax, MR)] -= (double) nt;
                                    }
                        for (int h = 0; h < K[i]; h++)
                            for (int njIdx = 0; njIdx <= N; njIdx++)
                                for (int ni = 1; ni <= N; ni++) {
                                    row[p2Index(j, njIdx, k, i, ni, h, m, M, N, Kmax, MR)] += (double) N;
                                }
                        aub.add(row);
                        bub.add(Double.valueOf(0.0));
                    }

        return new ConstraintSet(aeq, beq, aub, bub);
    }
}
