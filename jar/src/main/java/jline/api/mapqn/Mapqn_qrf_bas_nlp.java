/**
 * QRF BAS-blocking NLP bounds: qrf.bas.mmi, qrf.bas.mem and qrf.bas.bethe.
 *
 * @since LINE 3.0
 */
package jline.api.mapqn;

import java.util.HashMap;
import java.util.Map;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
/**
 * Minimum-mutual-information, maximum-entropy and tree-reweighted (Bethe)
 * bounds on the BAS-blocking polytope, the JAR twin of MATLAB
 * {@code qrf_bas_mmi.m} / {@code qrf_bas_mem.m} / {@code qrf_bas_bethe.m} and of
 * native Python {@code api/mapqn/qrf_bas_nlp.py}.
 *
 * <p>The polytope is NOT re-derived here. It is the one
 * {@link Mapqn_qr_bounds_bas#buildSystem} assembles and that the LP token
 * {@code qrf.bas} is validated on against the AMPL model
 * {@code qrboundsbas_skel.mod}; only the objective differs. Re-transcribing the
 * fifteen families would duplicate the very index conventions that twice went
 * wrong in the MATLAB twin: the THM30/THM3 population-to-index shift, and a
 * MARGINALS sum whose upper limit was taken on the 1-based index rather than
 * the population.
 */
public final class Mapqn_qrf_bas_nlp {
    private Mapqn_qrf_bas_nlp() {}

    /** Shift keeping the logarithms finite, as in every QRF objective. */
    private static final double LOGTOL = 1.0e-6;

    private static final int KIND_MMI = 0;
    private static final int KIND_MEM = 1;
    private static final int KIND_BETHE = 2;

    /**
     * Minimise mutual information over the BAS polytope.
     *
     * @return a solution carrying {@code UN_i} and {@code QN_i}, 1-based
     */
    public static Mapqn_solution solveMmi(Mapqn_qr_bounds_bas_parameters params) {
        return solve(params, KIND_MMI);
    }

    /** Minimise negative entropy (maximum entropy) over the BAS polytope. */
    public static Mapqn_solution solveMem(Mapqn_qr_bounds_bas_parameters params) {
        return solve(params, KIND_MEM);
    }

    /**
     * Minimise the convex perspective Bethe / tree-reweighted free entropy over
     * the BAS polytope.
     *
     * <p>With {@code lambda = 1/(M-1)} for {@code M > 1} ({@code 0} for
     * {@code M <= 1}) and {@code c = 1 - (M-1)*lambda}, evaluates the
     * perspective form
     * {@code c*sum p_ii~*log(p_ii~) + lambda*sum p_ij~*log(p_ij~/p_ii~)}
     * under consistent mixture smoothing {@code p~ = (1-eps)*p + eps*u}
     * ({@code eps = LOGTOL}, {@code u_i = 1/(S_i*MR)},
     * {@code u_ij = 1/(S_i*S_j*MR)}, {@code S_i = (F_i+1)*K_i}). Jointly convex
     * on the entire nonnegative orthant, including multi-configuration BAS
     * tensors ({@code MR >= 1}).
     */
    public static Mapqn_solution solveBethe(Mapqn_qr_bounds_bas_parameters params) {
        return solve(params, KIND_BETHE);
    }

    private static Mapqn_solution solve(Mapqn_qr_bounds_bas_parameters params, int kind) {
        final Mapqn_qr_bounds_bas.BasSystem sys = Mapqn_qr_bounds_bas.buildSystem(params);
        final int n = sys.nCols;
        double[][] Aeq = sys.equalityMatrix();
        double[] beq = sys.equalityRhs();
        double[][] Aub = sys.inequalityMatrix();
        double[] bub = sys.inequalityRhs();
        if (Aub.length == 0) {
            Aub = null;
            bub = null;
        }

        double[] lb = new double[n];
        double[] ub = new double[n];
        for (int i = 0; i < n; i++) ub[i] = 1.0;

        double[] x0 = Mapqn_nlp_solver.feasibleStart(Aeq, beq, Aub, bub, n);
        if (x0 == null) {
            throw new LineNumericalException(ErrorId.numerical("Infeasible"),
                    "The BAS polytope is infeasible: no phase-1 point was found. Check the "
                            + "blocking parameters (F, BB, MM, ZZ, ZM).");
        }

        Mapqn_nlp_solver.ObjectiveFn objective;
        Mapqn_nlp_solver.GradientFn gradient;
        if (kind == KIND_MMI) {
            final int[][] mi = mmiTerms(sys, params, 0);
            if (mi[0].length == 0) {
                throw new IllegalStateException(
                        "The objective is empty: the model registered no joint variables at "
                                + "population one or above.");
            }
            objective = mmiObjective(mi);
            gradient = mmiGradient(mi);
        } else if (kind == KIND_MEM) {
            final int[][] diag = memTerms(sys, params, 1);
            if (diag[0].length == 0) {
                throw new IllegalStateException(
                        "The objective is empty: the model registered no marginal variables at "
                                + "population one or above.");
            }
            objective = memObjective(diag);
            gradient = memGradient(diag);
        } else {
            final BetheTerms bt = betheTerms(sys, params);
            if (bt.ij.length == 0 || bt.diag.length == 0) {
                throw new IllegalStateException(
                        "The objective is empty: the model registered no joint or marginal "
                                + "variables.");
            }
            final double lam = (params.M > 1) ? 1.0 / (params.M - 1) : 0.0;
            final double c = 1.0 - (params.M - 1) * lam;
            objective = betheObjective(bt, lam, c);
            gradient = betheGradient(bt, lam, c);
        }
        double[] x = Mapqn_nlp_solver.solve(objective, gradient, n, Aeq, beq, Aub, bub, lb, ub, x0);
        return metrics(x, sys, params);
    }

    /**
     * Column triples (ij, ii, jj) of the MI objective, i != j and ni,nj &gt;= nFrom.
     *
     * <p>nFrom is 0 for both callers: that is the AMPL source's range
     * ({@code sum {nj in 0..F[j]} sum {ni in 0..F[i]}}) and MATLAB's. This port
     * used 1 until 2026-09-03, which dropped the idle cells and made
     * {@code qrf.bas.mmi} disagree with MATLAB.
     */
    private static int[][] mmiTerms(Mapqn_qr_bounds_bas.BasSystem sys,
                                    Mapqn_qr_bounds_bas_parameters params, int nFrom) {
        int M = params.M;
        int[] K = params.K;
        int[] F = params.F;
        int MR = params.MR;
        java.util.List<int[]> triples = new java.util.ArrayList<int[]>();
        for (int m = 0; m < MR; m++) {
            for (int i = 0; i < M; i++) {
                for (int ki = 0; ki < K[i]; ki++) {
                    for (int j = 0; j < M; j++) {
                        if (i == j) continue;
                        for (int kj = 0; kj < K[j]; kj++) {
                            for (int ni = nFrom; ni <= F[i]; ni++) {
                                int cii = sys.p2Column(i, ni, ki, i, ni, ki, m);
                                if (cii < 0) continue;
                                for (int nj = nFrom; nj <= F[j]; nj++) {
                                    int cij = sys.p2Column(i, ni, ki, j, nj, kj, m);
                                    int cjj = sys.p2Column(j, nj, kj, j, nj, kj, m);
                                    if (cij < 0 || cjj < 0) continue;
                                    triples.add(new int[]{cij, cii, cjj});
                                }
                            }
                        }
                    }
                }
            }
        }
        int[][] out = new int[3][triples.size()];
        for (int t = 0; t < triples.size(); t++) {
            int[] tr = triples.get(t);
            out[0][t] = tr[0];
            out[1][t] = tr[1];
            out[2][t] = tr[2];
        }
        return out;
    }

    /** Diagonal columns of the MEM objective, ni &gt;= nFrom (1 for MEM, 0 for BETHE). */
    private static int[][] memTerms(Mapqn_qr_bounds_bas.BasSystem sys,
                                    Mapqn_qr_bounds_bas_parameters params, int nFrom) {
        int M = params.M;
        int[] K = params.K;
        int[] F = params.F;
        int MR = params.MR;
        java.util.List<Integer> cols = new java.util.ArrayList<Integer>();
        for (int m = 0; m < MR; m++) {
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K[i]; k++) {
                    for (int ni = nFrom; ni <= F[i]; ni++) {
                        int c = sys.p2Column(i, ni, k, i, ni, k, m);
                        if (c >= 0) cols.add(Integer.valueOf(c));
                    }
                }
            }
        }
        int[][] out = new int[1][cols.size()];
        for (int t = 0; t < cols.size(); t++) out[0][t] = cols.get(t).intValue();
        return out;
    }

    private static Mapqn_nlp_solver.ObjectiveFn mmiObjective(final int[][] terms) {
        return new Mapqn_nlp_solver.ObjectiveFn() {
            @Override
            public double apply(double[] x) {
                double f = 0.0;
                for (int t = 0; t < terms[0].length; t++) {
                    double pij = x[terms[0][t]];
                    double pii = x[terms[1][t]];
                    double pjj = x[terms[2][t]];
                    f += pij * (Math.log(LOGTOL + pij) - Math.log(LOGTOL + pii)
                            - Math.log(LOGTOL + pjj));
                }
                return f;
            }
        };
    }

    private static Mapqn_nlp_solver.GradientFn mmiGradient(final int[][] terms) {
        return new Mapqn_nlp_solver.GradientFn() {
            @Override
            public void apply(double[] x, double[] gradOut) {
                for (int t = 0; t < terms[0].length; t++) {
                    int aij = terms[0][t];
                    int aii = terms[1][t];
                    int ajj = terms[2][t];
                    double pij = x[aij];
                    double pii = x[aii];
                    double pjj = x[ajj];
                    gradOut[aij] += Math.log(LOGTOL + pij) - Math.log(LOGTOL + pii)
                            - Math.log(LOGTOL + pjj) + pij / (LOGTOL + pij);
                    gradOut[aii] -= pij / (LOGTOL + pii);
                    gradOut[ajj] -= pij / (LOGTOL + pjj);
                }
            }
        };
    }

    private static Mapqn_nlp_solver.ObjectiveFn memObjective(final int[][] terms) {
        return new Mapqn_nlp_solver.ObjectiveFn() {
            @Override
            public double apply(double[] x) {
                double f = 0.0;
                for (int t = 0; t < terms[0].length; t++) {
                    double p = x[terms[0][t]];
                    f += p * Math.log(LOGTOL + p);
                }
                return f;
            }
        };
    }

    private static Mapqn_nlp_solver.GradientFn memGradient(final int[][] terms) {
        return new Mapqn_nlp_solver.GradientFn() {
            @Override
            public void apply(double[] x, double[] gradOut) {
                for (int t = 0; t < terms[0].length; t++) {
                    int c = terms[0][t];
                    double p = x[c];
                    gradOut[c] += Math.log(LOGTOL + p) + p / (LOGTOL + p);
                }
            }
        };
    }

    private static final class BetheTerms {
        final int[] ij;
        final int[] ii;
        final double[] uij;
        final double[] uii;
        final int[] diag;
        final double[] udiag;

        BetheTerms(int[] ij, int[] ii, double[] uij, double[] uii, int[] diag, double[] udiag) {
            this.ij = ij;
            this.ii = ii;
            this.uij = uij;
            this.uii = uii;
            this.diag = diag;
            this.udiag = udiag;
        }
    }

    /** Columns and consistent uniform-mixture weights for the convex Bethe objective. */
    private static BetheTerms betheTerms(Mapqn_qr_bounds_bas.BasSystem sys,
                                         Mapqn_qr_bounds_bas_parameters params) {
        int M = params.M;
        int[] K = params.K;
        int[] F = params.F;
        int MR = params.MR;
        int[] S = new int[M];
        for (int i = 0; i < M; i++) S[i] = (F[i] + 1) * K[i];

        java.util.List<Integer> ijL = new java.util.ArrayList<Integer>();
        java.util.List<Integer> iiL = new java.util.ArrayList<Integer>();
        java.util.List<Double> uijL = new java.util.ArrayList<Double>();
        java.util.List<Double> uiiL = new java.util.ArrayList<Double>();
        for (int m = 0; m < MR; m++) {
            for (int i = 0; i < M; i++) {
                double ui = 1.0 / ((double) S[i] * MR);
                for (int ki = 0; ki < K[i]; ki++) {
                    for (int j = 0; j < M; j++) {
                        if (i == j) continue;
                        double uPair = 1.0 / ((double) S[i] * S[j] * MR);
                        for (int kj = 0; kj < K[j]; kj++) {
                            for (int ni = 0; ni <= F[i]; ni++) {
                                int cii = sys.p2Column(i, ni, ki, i, ni, ki, m);
                                if (cii < 0) continue;
                                for (int nj = 0; nj <= F[j]; nj++) {
                                    int cij = sys.p2Column(i, ni, ki, j, nj, kj, m);
                                    if (cij < 0) continue;
                                    ijL.add(Integer.valueOf(cij));
                                    iiL.add(Integer.valueOf(cii));
                                    uijL.add(Double.valueOf(uPair));
                                    uiiL.add(Double.valueOf(ui));
                                }
                            }
                        }
                    }
                }
            }
        }
        java.util.List<Integer> diagL = new java.util.ArrayList<Integer>();
        java.util.List<Double> udiagL = new java.util.ArrayList<Double>();
        for (int m = 0; m < MR; m++) {
            for (int i = 0; i < M; i++) {
                double ui = 1.0 / ((double) S[i] * MR);
                for (int k = 0; k < K[i]; k++) {
                    for (int ni = 0; ni <= F[i]; ni++) {
                        int c = sys.p2Column(i, ni, k, i, ni, k, m);
                        if (c >= 0) {
                            diagL.add(Integer.valueOf(c));
                            udiagL.add(Double.valueOf(ui));
                        }
                    }
                }
            }
        }
        int nPair = ijL.size();
        int[] ij = new int[nPair];
        int[] ii = new int[nPair];
        double[] uij = new double[nPair];
        double[] uii = new double[nPair];
        for (int t = 0; t < nPair; t++) {
            ij[t] = ijL.get(t).intValue();
            ii[t] = iiL.get(t).intValue();
            uij[t] = uijL.get(t).doubleValue();
            uii[t] = uiiL.get(t).doubleValue();
        }
        int nDiag = diagL.size();
        int[] diag = new int[nDiag];
        double[] udiag = new double[nDiag];
        for (int t = 0; t < nDiag; t++) {
            diag[t] = diagL.get(t).intValue();
            udiag[t] = udiagL.get(t).doubleValue();
        }
        return new BetheTerms(ij, ii, uij, uii, diag, udiag);
    }

    private static Mapqn_nlp_solver.ObjectiveFn betheObjective(final BetheTerms bt,
                                                              final double lam,
                                                              final double c) {
        final double eps = LOGTOL;
        final double oneMEps = 1.0 - eps;
        return new Mapqn_nlp_solver.ObjectiveFn() {
            @Override
            public double apply(double[] x) {
                double f = 0.0;
                if (c != 0.0) {
                    for (int t = 0; t < bt.diag.length; t++) {
                        double pt = oneMEps * x[bt.diag[t]] + eps * bt.udiag[t];
                        f += c * pt * Math.log(pt);
                    }
                }
                if (lam != 0.0) {
                    for (int t = 0; t < bt.ij.length; t++) {
                        double pijT = oneMEps * x[bt.ij[t]] + eps * bt.uij[t];
                        double piiT = oneMEps * x[bt.ii[t]] + eps * bt.uii[t];
                        f += lam * pijT * (Math.log(pijT) - Math.log(piiT));
                    }
                }
                return f;
            }
        };
    }

    private static Mapqn_nlp_solver.GradientFn betheGradient(final BetheTerms bt,
                                                             final double lam,
                                                             final double c) {
        final double eps = LOGTOL;
        final double oneMEps = 1.0 - eps;
        return new Mapqn_nlp_solver.GradientFn() {
            @Override
            public void apply(double[] x, double[] gradOut) {
                if (c != 0.0) {
                    for (int t = 0; t < bt.diag.length; t++) {
                        int idx = bt.diag[t];
                        double pt = oneMEps * x[idx] + eps * bt.udiag[t];
                        gradOut[idx] += oneMEps * c * (Math.log(pt) + 1.0);
                    }
                }
                if (lam != 0.0) {
                    for (int t = 0; t < bt.ij.length; t++) {
                        int aij = bt.ij[t];
                        int aii = bt.ii[t];
                        double pijT = oneMEps * x[aij] + eps * bt.uij[t];
                        double piiT = oneMEps * x[aii] + eps * bt.uii[t];
                        gradOut[aij] += oneMEps * lam * (Math.log(pijT) - Math.log(piiT) + 1.0);
                        gradOut[aii] -= oneMEps * lam * (pijT / piiT);
                    }
                }
            }
        };
    }

    /**
     * Utilization and queue length at the optimal point.
     *
     * UTILIZATION, not occupancy. UN used to sum the diagonal p2 over ALL
     * blocking configurations, i.e. P(n_i &gt;= 1) with the BLOCKED ones
     * included. A blocked BAS server holds a job it has already finished and
     * does no work, so that is occupancy: on the M=2, N=3, F=[2 3] cyclic model
     * it reported U2 = 1 where the exact utilization is 7/15, which the LP over
     * the SAME polytope already returns. The e variables carry the right
     * quantity -- UEFF pins e(i,ki) to the mass with n_i &gt;= 1 in the
     * configurations where i is NOT blocked.
     *
     * NO 1/M, matching the LP builder this shares: {@code Mapqn_qr_bounds_bas}
     * emits UEFF as one row per (j, i, ki), which leaves e unscaled. QN stays on
     * the diagonal p2 over every configuration, blocked included, because a
     * blocked job is still held at the station and counts towards its
     * population.
     */
    private static Mapqn_solution metrics(double[] x, Mapqn_qr_bounds_bas.BasSystem sys,
                                          Mapqn_qr_bounds_bas_parameters params) {
        int M = params.M;
        int[] K = params.K;
        int[] F = params.F;
        int MR = params.MR;
        Map<String, Double> vars = new HashMap<String, Double>();
        for (int i = 0; i < M; i++) {
            double un = 0.0;
            double qn = 0.0;
            for (int ki = 0; ki < K[i]; ki++) {
                int ec = sys.eColumn(i, ki);
                if (ec >= 0) un += x[ec];
            }
            for (int m = 0; m < MR; m++) {
                for (int ni = 1; ni <= F[i]; ni++) {
                    for (int ki = 0; ki < K[i]; ki++) {
                        int c = sys.p2Column(i, ni, ki, i, ni, ki, m);
                        if (c < 0) continue;
                        qn += ni * x[c];
                    }
                }
            }
            vars.put("UN_" + (i + 1), Double.valueOf(un));
            vars.put("QN_" + (i + 1), Double.valueOf(qn));
        }
        return new Mapqn_solution(0.0, vars);
    }
}
