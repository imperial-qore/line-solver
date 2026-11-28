/**
 * Exact higher queue-length moments (up to order three) of mixed open/closed
 * product-form queueing networks with limited load dependence.
 *
 * <p>Mirrors the MATLAB reference {@code pfqn_sens_momldmx.m}.</p>
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.sens;

import java.util.ArrayList;
import java.util.List;

import jline.io.Ret;
import jline.util.PopulationLattice;
import jline.util.matrix.Matrix;

public final class Pfqn_sens_momldmx {
    private Pfqn_sens_momldmx() {}

    /**
     * Exact moments E[Q], E[Q^2], E[Q^3], variances, skewness and covariances of
     * the queue lengths of a mixed open/closed product-form network with limited
     * load-dependent service rates. This is the load-dependent and mixed
     * counterpart of {@link Pfqn_sens_mom} and the higher-order counterpart of
     * {@link Pfqn_sens_mvaldmx}.
     *
     * <p>By Theorem 1 of Akyildiz and Strelen, with m = E[Q_(j,T)] and y_j
     * scaling the demands of the classes in T at station j:
     * Var = dm/dy_j, E[Q^3] = d^2m/dy_j^2 + (1+3m) dm/dy_j + m^3, and
     * Cov[Q_iT,Q_jT'] = dm_iT/dy_(j,T'). The derivatives come from second-order
     * forward-mode differentiation of the Bruell-Balbo-Afshari mixed
     * load-dependent MVA, i.e. the recursion of pfqn_mvaldmx.</p>
     *
     * <p>Reference: I. F. Akyildiz and J. C. Strelen, "Moment Analysis for
     * Load-Dependent Mixed Product Form Queueing Networks", IEEE Trans.
     * Communications 39(6):828-832, 1991, Theorem 1 and eq. (12)-(33).</p>
     *
     * @param lambda arrival rate vector (1 x R); zero on closed classes
     * @param D      service demand matrix (M x R)
     * @param N      population vector (1 x R); Inf denotes an open class
     * @param Z      think time vector (1 x R)
     * @param mu     load-dependent rates (M x max(1,sum(N closed))), null for ones
     * @param S      servers per station, accepted for signature compatibility; unused
     * @param groups class-to-group map (1 x R) with labels 1..G, null for ones(1,R)
     * @return the same struct as {@link Pfqn_sens_mom}
     */
    public static Ret.pfqnSensMom pfqn_sens_momldmx(Matrix lambda, Matrix D, Matrix N,
                                                    Matrix Z, Matrix mu, Matrix S,
                                                    Matrix groups) {
        int M = D.getNumRows();
        int R = D.getNumCols();

        int[] grp = new int[R];
        int G = 0;
        if (groups != null && !groups.isEmpty() && groups.length() != R) {
            throw new RuntimeException("pfqn_sens_momldmx: groups must be a (1 x R) vector of "
                    + "group labels starting at 1");
        }
        for (int r = 0; r < R; r++) {
            grp[r] = (groups == null || groups.isEmpty()) ? 1 : (int) Math.round(groups.get(r));
            if (grp[r] < 1) {
                throw new RuntimeException("pfqn_sens_momldmx: groups must be a (1 x R) vector of "
                        + "group labels starting at 1");
            }
            G = Math.max(G, grp[r]);
        }
        boolean[] seen = new boolean[G + 1];
        for (int r = 0; r < R; r++) {
            seen[grp[r]] = true;
        }
        for (int g = 1; g <= G; g++) {
            if (!seen[g]) {
                throw new RuntimeException("pfqn_sens_momldmx: groups must label the classes "
                        + "consecutively from 1 to max(groups), with no empty group");
            }
        }
        int[] g0 = new int[R];
        for (int r = 0; r < R; r++) {
            g0[r] = grp[r] - 1;
        }

        double NfiniteSum = 0.0;
        for (int r = 0; r < R; r++) {
            if (Double.isFinite(N.get(r))) {
                NfiniteSum += N.get(r);
            }
        }
        int muMin = Math.max(1, (int) NfiniteSum);
        if (mu == null) {
            mu = Matrix.ones(M, muMin);
        }
        if (mu.getNumCols() < muMin) {
            throw new RuntimeException("pfqn_sens_momldmx requires to specify the "
                    + "load-dependent rates with one job more than the maximum closed population.");
        }
        for (int r = 0; r < R; r++) {
            if (lambda.get(r) != 0.0 && N.get(r) > 0 && Double.isFinite(N.get(r))) {
                throw new RuntimeException("pfqn_sens_momldmx: Arrival rate cannot be specified "
                        + "on closed classes.");
            }
        }

        List<Integer> openClasses = new ArrayList<Integer>();
        List<Integer> closedClasses = new ArrayList<Integer>();
        for (int r = 0; r < R; r++) {
            if (Double.isInfinite(N.get(r))) {
                openClasses.add(Integer.valueOf(r));
            } else {
                closedClasses.add(Integer.valueOf(r));
            }
        }
        int C = closedClasses.size();

        // up to sum(N)+1, limited load dependence
        Matrix muExt = new Matrix(mu.getNumRows(), mu.getNumCols() + 1);
        for (int i = 0; i < mu.getNumRows(); i++) {
            for (int j = 0; j < mu.getNumCols(); j++) {
                muExt.set(i, j, mu.get(i, j));
            }
            muExt.set(i, mu.getNumCols(), mu.get(i, mu.getNumCols() - 1));
        }
        Ret.pfqnSensLdmxEc ec = Pfqn_sens_ldmx_ec.pfqn_sens_ldmx_ec(lambda, D, muExt);
        Matrix EC = ec.EC;
        Matrix E = ec.E;
        Matrix Eprime = ec.Eprime;
        Matrix dEC = ec.dEC;
        Matrix d2EC = ec.d2EC;

        double[][] Dc = new double[M][C];
        double[] Nc = new double[C];
        double[] Zc = new double[C];
        for (int c = 0; c < C; c++) {
            int cls = closedClasses.get(c).intValue();
            for (int ist = 0; ist < M; ist++) {
                Dc[ist][c] = D.get(ist, cls);
            }
            Nc[c] = N.get(cls);
            Zc[c] = Z.get(cls);
        }
        int NCtot = 0;
        for (int c = 0; c < C; c++) {
            NCtot += (int) Nc[c];
        }

        // ---- parameter list: y(h,g) multiplies D(h,r) for every r in group g --
        int P = M * G;
        int[][] pidx = new int[M][G];
        int[] pj = new int[P];
        int[] pg = new int[P];
        int p = 0;
        for (int j = 0; j < M; j++) {
            for (int g = 0; g < G; g++) {
                pidx[j][g] = p;
                pj[p] = j;
                pg[p] = g;
                p++;
            }
        }
        // eq. (21): Lo is linear in the open demands, so d2Lo = 0
        double[][] dLo = new double[M][P];
        for (int q = 0; q < P; q++) {
            for (int oi = 0; oi < openClasses.size(); oi++) {
                int o = openClasses.get(oi).intValue();
                if (g0[o] == pg[q]) {
                    dLo[pj[q]][q] += lambda.get(o) * D.get(pj[q], o);
                }
            }
        }

        // ---- population recursion ---------------------------------------------
        Matrix NcM = new Matrix(1, Math.max(C, 1));
        Matrix prods = new Matrix(1, Math.max(C, 1));
        int NT = 1;
        if (C > 0) {
            NcM = new Matrix(1, C);
            prods = new Matrix(1, C);
            for (int c = 0; c < C; c++) {
                NcM.set(0, c, Nc[c]);
            }
            for (int r = 0; r < C; r++) {
                double pd = 1.0;
                for (int i = 0; i < r; i++) {
                    pd *= (Nc[i] + 1);
                }
                prods.set(0, r, pd);
            }
            for (int c = 0; c < C; c++) {
                NT *= (int) (1 + Nc[c]);
            }
        }
        double[][][] Pc = new double[M][1 + NCtot][NT];
        double[][][][] dPc = new double[M][1 + NCtot][NT][P];
        double[][][][] d2Pc = new double[M][1 + NCtot][NT][P];
        double[][] x = new double[C][NT];
        double[][][] dx = new double[C][NT][P];
        double[][][] d2x = new double[C][NT][P];
        double[][][] w = new double[M][C][NT];
        double[][][][] dw = new double[M][C][NT][P];
        double[][][][] d2w = new double[M][C][NT][P];

        if (C == 0) {
            for (int ist = 0; ist < M; ist++) {
                Pc[ist][0][0] = 1.0;
            }
        } else {
            Matrix nvec = PopulationLattice.pprod(NcM);
            for (int ist = 0; ist < M; ist++) {
                Pc[ist][0][PopulationLattice.hashpop(nvec, NcM, C, prods)] = 1.0;   // eq. (16)
            }
            while (!(nvec.getNumRows() == 1 && nvec.getNumCols() == 1 && nvec.value() == -1.0)) {
                int hnvec = PopulationLattice.hashpop(nvec, NcM, C, prods);
                int nc = (int) nvec.elementSum();

                // ---- residence times, eq. (12)-(13) -----------------------
                for (int ist = 0; ist < M; ist++) {
                    for (int c = 0; c < C; c++) {
                        if (nvec.get(c) > 0) {
                            int hc = PopulationLattice.hashpop(
                                    Matrix.oner(nvec, Integer.valueOf(c)), NcM, C, prods);
                            int gc = g0[closedClasses.get(c).intValue()];
                            double acc = 0.0;
                            double[] dacc = new double[P];
                            double[] d2acc = new double[P];
                            for (int n = 1; n <= nc; n++) {
                                double Pp = Pc[ist][n - 1][hc];
                                double ecn = EC.get(ist, n - 1);
                                double decn = dEC.get(ist, n - 1);
                                double d2ecn = d2EC.get(ist, n - 1);
                                acc += n * ecn * Pp;
                                for (int q = 0; q < P; q++) {
                                    double dL = dLo[ist][q];
                                    double dPp = dPc[ist][n - 1][hc][q];
                                    dacc[q] += n * (decn * dL * Pp + ecn * dPp);
                                    d2acc[q] += n * (d2ecn * dL * dL * Pp + 2.0 * decn * dL * dPp
                                            + ecn * d2Pc[ist][n - 1][hc][q]);
                                }
                            }
                            w[ist][c][hnvec] = Dc[ist][c] * acc;
                            for (int q = 0; q < P; q++) {
                                double I = (pj[q] == ist && pg[q] == gc) ? 1.0 : 0.0;
                                dw[ist][c][hnvec][q] = Dc[ist][c] * (dacc[q] + I * acc);
                                d2w[ist][c][hnvec][q] = Dc[ist][c] * (d2acc[q] + 2.0 * I * dacc[q]);
                            }
                        }
                    }
                }

                // ---- throughputs, eq. (18) ---------------------------------
                for (int c = 0; c < C; c++) {
                    double sumw = 0.0;
                    for (int ist = 0; ist < M; ist++) {
                        sumw += w[ist][c][hnvec];
                    }
                    double den = Zc[c] + sumw;
                    double nv = nvec.get(c);
                    x[c][hnvec] = nv / den;
                    if (nv > 0) {
                        for (int q = 0; q < P; q++) {
                            double dden = 0.0;
                            double d2den = 0.0;
                            for (int ist = 0; ist < M; ist++) {
                                dden += dw[ist][c][hnvec][q];
                                d2den += d2w[ist][c][hnvec][q];
                            }
                            dx[c][hnvec][q] = -nv * dden / (den * den);
                            d2x[c][hnvec][q] = -nv * d2den / (den * den)
                                    + 2.0 * nv * dden * dden / (den * den * den);
                        }
                    }
                }

                // ---- conditional marginal probabilities, eq. (14)-(17) -----
                for (int ist = 0; ist < M; ist++) {
                    for (int n = 1; n <= nc; n++) {
                        for (int c = 0; c < C; c++) {
                            if (nvec.get(c) > 0) {
                                int hc = PopulationLattice.hashpop(
                                        Matrix.oner(nvec, Integer.valueOf(c)), NcM, C, prods);
                                int gc = g0[closedClasses.get(c).intValue()];
                                double Pp = Pc[ist][n - 1][hc];
                                double xc = x[c][hnvec];
                                double ecn = EC.get(ist, n - 1);
                                double decn = dEC.get(ist, n - 1);
                                double d2ecn = d2EC.get(ist, n - 1);
                                double t = ecn * xc * Pp;
                                Pc[ist][n][hnvec] += Dc[ist][c] * t;
                                for (int q = 0; q < P; q++) {
                                    double dL = dLo[ist][q];
                                    double dE1 = decn * dL;
                                    double d2E1 = d2ecn * dL * dL;
                                    double dxc = dx[c][hnvec][q];
                                    double dPp = dPc[ist][n - 1][hc][q];
                                    double dt = dE1 * xc * Pp + ecn * dxc * Pp + ecn * xc * dPp;
                                    double d2t = d2E1 * xc * Pp + ecn * d2x[c][hnvec][q] * Pp
                                            + ecn * xc * d2Pc[ist][n - 1][hc][q]
                                            + 2.0 * (dE1 * dxc * Pp + dE1 * xc * dPp + ecn * dxc * dPp);
                                    double I = (pj[q] == ist && pg[q] == gc) ? 1.0 : 0.0;
                                    dPc[ist][n][hnvec][q] += Dc[ist][c] * (dt + I * t);
                                    d2Pc[ist][n][hnvec][q] += Dc[ist][c] * (d2t + 2.0 * I * dt);
                                }
                            }
                        }
                    }
                    // eq. (17): primal floor as in pfqn_mvaldmx, exact derivatives
                    double sumpc = 0.0;
                    for (int k = 1; k <= nc; k++) {
                        sumpc += Pc[ist][k][hnvec];
                    }
                    Pc[ist][0][hnvec] = Math.max(Math.ulp(1.0), 1 - sumpc);
                    for (int q = 0; q < P; q++) {
                        double sd = 0.0;
                        double sd2 = 0.0;
                        for (int k = 1; k <= nc; k++) {
                            sd += dPc[ist][k][hnvec][q];
                            sd2 += d2Pc[ist][k][hnvec][q];
                        }
                        dPc[ist][0][hnvec][q] = -sd;
                        d2Pc[ist][0][hnvec][q] = -sd2;
                    }
                }

                nvec = PopulationLattice.pprod(nvec, NcM);
            }
        }

        // ---- measures and their derivatives at the full population ------------
        int hnvec = (C > 0) ? PopulationLattice.hashpop(NcM, NcM, C, prods) : 0;
        Matrix XN = new Matrix(1, R);
        Matrix QN = new Matrix(M, R);
        Matrix UN = new Matrix(M, R);
        Matrix CN = new Matrix(M, R);
        double[][][] dQN = new double[M][R][P];
        double[][][] d2QN = new double[M][R][P];

        // closed classes, eq. (32)
        for (int c = 0; c < C; c++) {
            int cls = closedClasses.get(c).intValue();
            XN.set(0, cls, x[c][hnvec]);
            int hc = PopulationLattice.hashpop(
                    Matrix.oner(NcM, Integer.valueOf(c)), NcM, C, prods);
            for (int ist = 0; ist < M; ist++) {
                CN.set(ist, cls, w[ist][c][hnvec]);
                QN.set(ist, cls, XN.get(0, cls) * CN.get(ist, cls));
                for (int q = 0; q < P; q++) {
                    dQN[ist][cls][q] = dx[c][hnvec][q] * w[ist][c][hnvec]
                            + x[c][hnvec] * dw[ist][c][hnvec][q];
                    d2QN[ist][cls][q] = d2x[c][hnvec][q] * w[ist][c][hnvec]
                            + 2.0 * dx[c][hnvec][q] * dw[ist][c][hnvec][q]
                            + x[c][hnvec] * d2w[ist][c][hnvec][q];
                }
                if (Nc[c] > 0) {
                    double uacc = 0.0;
                    for (int n = 1; n <= NCtot; n++) {
                        uacc += Dc[ist][c] * x[c][hnvec] * Eprime.get(ist, n - 1)
                                / E.get(ist, n - 1) * Pc[ist][n - 1][hc];
                    }
                    UN.set(ist, cls, uacc);
                }
            }
        }

        // open classes, eq. (33)
        for (int oi = 0; oi < openClasses.size(); oi++) {
            int r = openClasses.get(oi).intValue();
            double lr = lambda.get(r);
            XN.set(0, r, lr);
            for (int ist = 0; ist < M; ist++) {
                double acc = 0.0;
                double[] dacc = new double[P];
                double[] d2acc = new double[P];
                for (int n = 0; n <= NCtot; n++) {
                    double Pn = Pc[ist][n][hnvec];
                    double ecn = EC.get(ist, n);
                    double decn = dEC.get(ist, n);
                    double d2ecn = d2EC.get(ist, n);
                    acc += (n + 1) * ecn * Pn;
                    for (int q = 0; q < P; q++) {
                        double dL = dLo[ist][q];
                        double dPn = dPc[ist][n][hnvec][q];
                        dacc[q] += (n + 1) * (decn * dL * Pn + ecn * dPn);
                        d2acc[q] += (n + 1) * (d2ecn * dL * dL * Pn + 2.0 * decn * dL * dPn
                                + ecn * d2Pc[ist][n][hnvec][q]);
                    }
                }
                double scale = lr * D.get(ist, r);
                QN.set(ist, r, scale * acc);
                CN.set(ist, r, lr > 0 ? QN.get(ist, r) / lr : 0.0);
                for (int q = 0; q < P; q++) {
                    double I = (pj[q] == ist && pg[q] == g0[r]) ? 1.0 : 0.0;
                    dQN[ist][r][q] = scale * (dacc[q] + I * acc);
                    d2QN[ist][r][q] = scale * (d2acc[q] + 2.0 * I * dacc[q]);
                }
                double uacc = 0.0;
                for (int n = 0; n <= NCtot; n++) {
                    uacc += lr * Eprime.get(ist, n + 1) / E.get(ist, n + 1) * Pc[ist][n][hnvec];
                }
                UN.set(ist, r, uacc);
            }
        }

        // ---- group moments ------------------------------------------------------
        Matrix m = new Matrix(M, G);
        Matrix d2m = new Matrix(M, G);
        Matrix[][] dm = new Matrix[M][G];
        for (int i = 0; i < M; i++) {
            for (int g = 0; g < G; g++) {
                dm[i][g] = new Matrix(M, G);
            }
        }
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < R; r++) {
                int g = g0[r];
                m.set(i, g, m.get(i, g) + QN.get(i, r));
                for (int j = 0; j < M; j++) {
                    for (int g2 = 0; g2 < G; g2++) {
                        dm[i][g].set(j, g2, dm[i][g].get(j, g2) + dQN[i][r][pidx[j][g2]]);
                    }
                }
                d2m.set(i, g, d2m.get(i, g) + d2QN[i][r][pidx[i][g]]);
            }
        }

        return Pfqn_sens_mom.pack(XN, QN, UN, CN, m, dm, d2m, G);
    }

    public static Ret.pfqnSensMom pfqn_sens_momldmx(Matrix lambda, Matrix D, Matrix N,
                                                    Matrix Z, Matrix mu, Matrix S) {
        return pfqn_sens_momldmx(lambda, D, N, Z, mu, S, null);
    }
}
