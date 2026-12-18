/**
 * @file Q_DT_MMAPK_PHK_1 - Discrete-Time MMAP[K]/PH[K]/1/FCFS Queue Analyzer
 *
 * Port of Q_DT_MMAPK_PHK_1.m of the Q-MAM library by J. F. Perez, J. Van Velthoven
 * and B. Van Houdt (VALUETOOLS 2008), checked against the native python port.
 */
package jline.lib.qmam;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.lib.smc.ParseOptPara;
import jline.lib.smc.QBD_CR;
import jline.lib.smc.QBD_FI;
import jline.lib.smc.QBD_IS;
import jline.lib.smc.QBD_LR;
import jline.lib.smc.QBD_NI;
import jline.lib.smc.QBD_pi;
import jline.lib.smc.Stat;
import jline.util.matrix.Matrix;

public final class Q_DT_MMAPK_PHK_1 {
    private Q_DT_MMAPK_PHK_1() {}

    /** Default options: Mode 'CR', MaxNumComp 1000, Verbose 0, as in the reference. */
    public static DTMMAPKPHK1Result qDtMmapkPhk1(Matrix D0, List<Matrix> D, List<Matrix> alpha, List<Matrix> S) {
        return qDtMmapkPhk1(D0, D, alpha, S, "CR", 1000, 0);
    }

    /**
     * Queue length, waiting time and sojourn time distributions, per type and overall.
     *
     * @param D0 m x m matrix of the MMAP[K] transitions without arrival
     * @param D the K arrival matrices D_k, entry D_k(i,j) the probability of a type-k arrival and a move i to j
     * @param alpha the K initial vectors of the discrete PH service times
     * @param S the K transient matrices of the discrete PH service times
     * @param mode solver of R: CR (default), FI, IS, LR or NI
     * @param maxNumComp maximum number of components of the stationary vector
     * @param verbose 1 prints the progress of the computation
     * @return the six distributions; ql and qlT trailing entries at or below 1e-10 are dropped
     */
    public static DTMMAPKPHK1Result qDtMmapkPhk1(Matrix D0, List<Matrix> D, List<Matrix> alpha, List<Matrix> S,
                                                  String mode, int maxNumComp, int verbose) {
        return qDtMmapkPhk1(D0, D, alpha, S, mode, maxNumComp, verbose, new Object[0]);
    }

    /**
     * As above, with the options of the R solver selected by {@code mode}: the reference's
     * OptQBD_CR, OptQBD_FI, OptQBD_IS, OptQBD_LR or OptQBD_NI, of which only the one matching
     * Mode is ever read. They are name/value pairs handed to that solver: Mode, MaxNumIt, Verbose
     * and RAPComp for every solver, plus StartValue (a Matrix) for FI. An unknown name or a value
     * of the wrong type is warned about and ignored, as QBD_ParseOptPara does in the reference.
     *
     * @param qbdOpts name/value options of the QBD solver selected by {@code mode}
     */
    public static DTMMAPKPHK1Result qDtMmapkPhk1(Matrix D0, List<Matrix> D, List<Matrix> alpha, List<Matrix> S,
                                                  String mode, int maxNumComp, int verbose, Object... qbdOpts) {
        int K = alpha.size();
        if (D.size() != K) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "Q_DT_MMAPK_PHK_1: number of D matrices must equal number of service types");
        }
        if (S.size() != K) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "Q_DT_MMAPK_PHK_1: number of S matrices must equal number of service types");
        }
        if (mode == null) {
            mode = "CR";
        }
        if (!("CR".equals(mode) || "FI".equals(mode) || "IS".equals(mode) || "LR".equals(mode) || "NI".equals(mode))) {
            throw new LineInputException(ErrorId.input("Argument"), "Q_DT_MMAPK_PHK_1: unknown Mode '" + mode
                    + "', expected CR, FI, IS, LR or NI");
        }
        Q_ParsePara.dtMmapk(D0, "D0", D, "D");
        for (int i = 0; i < K; i++) {
            Q_ParsePara.dtPh(alpha.get(i), "alpha_" + (i + 1), S.get(i), "S_" + (i + 1));
        }

        int m = D0.getNumRows();
        int[] smk = new int[K + 1];
        for (int i = 0; i < K; i++) {
            smk[i + 1] = smk[i] + alpha.get(i).getNumCols();
        }
        int mser = smk[K];
        int mtot = mser * m;

        double[][] d0 = arr(D0);
        double[][][] d = new double[K][][];
        for (int k = 0; k < K; k++) {
            d[k] = arr(D.get(k));
        }
        double[][] dsum = copy(d0);
        for (int k = 0; k < K; k++) {
            addTo(dsum, d[k]);
        }

        // Load of the queue
        Matrix piD = Stat.stat(mat(dsum));
        double[] lambdas = new double[K];
        double[] means = new double[K];
        double load = 0;
        for (int k = 0; k < K; k++) {
            double acc = 0;
            for (int a = 0; a < m; a++) {
                double rs = 0;
                for (int b = 0; b < m; b++) {
                    rs += d[k][a][b];
                }
                acc += piD.get(0, a) * rs;
            }
            lambdas[k] = acc;
            int mk = alpha.get(k).getNumCols();
            Matrix imS = Matrix.eye(mk).sub(S.get(k)).inv();
            double mean = 0;
            for (int a = 0; a < mk; a++) {
                for (int b = 0; b < mk; b++) {
                    mean += alpha.get(k).get(0, a) * imS.get(a, b);
                }
            }
            means[k] = mean;
            load += lambdas[k] * means[k];
        }
        if (load >= 1) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "Q_DT_MMAPK_PHK_1: the load " + load + " of the system exceeds one");
        }

        // Building blocks
        double[][] L = new double[m][mtot];
        double[][] Tser = new double[mser][mser];
        double[] tser = new double[mser];
        for (int k = 0; k < K; k++) {
            int mk = alpha.get(k).getNumCols();
            for (int a = 0; a < m; a++) {
                for (int j = 0; j < mk; j++) {
                    for (int b = 0; b < m; b++) {
                        L[a][m * smk[k] + j * m + b] = alpha.get(k).get(0, j) * d[k][a][b];
                    }
                }
            }
            for (int r = 0; r < mk; r++) {
                double rs = 0;
                for (int c = 0; c < mk; c++) {
                    Tser[smk[k] + r][smk[k] + c] = S.get(k).get(r, c);
                    rs += S.get(k).get(r, c);
                }
                tser[smk[k] + r] = 1 - rs;
            }
        }
        double[][] tcol = new double[mser][1];
        for (int i = 0; i < mser; i++) {
            tcol[i][0] = tser[i];
        }

        int mm = m + mtot;
        double[][] eyeM = eye(m);
        double[][] A0 = new double[mm][mm];
        double[][] A1 = new double[mm][mm];
        double[][] A2 = new double[mm][mm];
        double[][] kronTserI = kron(Tser, eyeM);
        double[][] kronTL = kron(tcol, L);
        double[][] kronTD0 = kron(tcol, d0);
        for (int i = 0; i < mtot; i++) {
            for (int j = 0; j < mtot; j++) {
                A0[m + i][m + j] = kronTserI[i][j];
                A1[m + i][m + j] = kronTL[i][j];
            }
            for (int j = 0; j < m; j++) {
                A2[m + i][j] = kronTD0[i][j];
            }
        }
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < mtot; j++) {
                A1[i][m + j] = L[i][j];
            }
            for (int j = 0; j < m; j++) {
                A2[i][j] = d0[i][j];
            }
        }
        double[][] B0 = new double[m][mm];
        double[][] B2 = new double[mm][m];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < mtot; j++) {
                B0[i][m + j] = L[i][j];
            }
            for (int j = 0; j < m; j++) {
                B2[i][j] = d0[i][j];
            }
        }
        for (int i = 0; i < mtot; i++) {
            for (int j = 0; j < m; j++) {
                B2[m + i][j] = kronTD0[i][j];
            }
        }

        Matrix mA0 = mat(A0);
        Matrix mA1 = mat(A1);
        Matrix mA2 = mat(A2);
        Map<String, Object> qo = qbdOptions(mode, qbdOpts == null ? new Object[0] : qbdOpts);
        Integer maxNumIt = intOrNull(qo.get("MaxNumIt"));
        Integer verb = intOrNull(qo.get("Verbose"));
        if (verb == null && verbose > 0) {
            verb = Integer.valueOf(1);
        }
        String qbdMode = (String) qo.get("Mode");
        Integer rapComp = intOrNull(qo.get("RAPComp"));
        Map<String, Matrix> qbd;
        if ("FI".equals(mode)) {
            qbd = QBD_FI.QBD_FI(mA2, mA1, mA0, maxNumIt, verb, qbdMode, (Matrix) qo.get("StartValue"), rapComp);
        } else if ("LR".equals(mode)) {
            qbd = QBD_LR.QBD_LR(mA2, mA1, mA0, maxNumIt, verb, qbdMode, rapComp);
        } else if ("IS".equals(mode)) {
            qbd = QBD_IS.QBD_IS(mA2, mA1, mA0, maxNumIt, verb, qbdMode, rapComp);
        } else if ("NI".equals(mode)) {
            qbd = QBD_NI.QBD_NI(mA2, mA1, mA0, maxNumIt, verb, qbdMode, rapComp);
        } else {
            qbd = QBD_CR.QBD_CR(mA2, mA1, mA0, maxNumIt, verb, qbdMode, rapComp);
        }
        Matrix R = qbd.get("R");

        // Boundary [B0; A1 + R*A2]
        Matrix boundary = Matrix.concatRows(mat(B0), mA1.add(1.0, R.mult(mA2)), null);
        Matrix pi = QBD_pi.QBD_pi(mat(B2), mat(d0), R, maxNumComp, verbose, boundary, 0);

        // Remove the additional states: pi0, and the levels with the m auxiliary phases dropped
        int total = pi.getNumCols();
        double[] pi0 = new double[m];
        for (int a = 0; a < m; a++) {
            pi0[a] = pi.get(0, a);
        }
        int nl = (total - m) / (mm);
        double[][] lv = new double[mtot][nl];
        double c = 0;
        for (int l = 0; l < nl; l++) {
            int base = m + l * mm;
            for (int a = 0; a < m; a++) {
                c += pi.get(0, base + a);
            }
        }
        for (int a = 0; a < m; a++) {
            pi0[a] = pi0[a] / (1 - c);
        }
        for (int l = 0; l < nl; l++) {
            int base = m + l * mm + m;
            for (int r = 0; r < mtot; r++) {
                lv[r][l] = pi.get(0, base + r) / (1 - c);
            }
        }
        double sumPi0 = 0;
        for (int a = 0; a < m; a++) {
            sumPi0 += pi0[a];
        }

        double sumLambda = 0;
        for (int k = 0; k < K; k++) {
            sumLambda += lambdas[k];
        }

        // Sojourn time per type and overall
        double[][] piS = new double[mser][nl];
        for (int s = 0; s < mser; s++) {
            for (int l = 0; l < nl; l++) {
                double acc = 0;
                for (int a = 0; a < m; a++) {
                    acc += lv[s * m + a][l];
                }
                piS[s][l] = acc;
            }
        }
        double[][] soj = new double[K][nl + 1];
        for (int k = 0; k < K; k++) {
            for (int l = 0; l < nl; l++) {
                double acc = 0;
                for (int s = smk[k]; s < smk[k + 1]; s++) {
                    acc += tser[s] * piS[s][l];
                }
                soj[k][l + 1] = acc / lambdas[k];
            }
        }
        double[] sojT = new double[nl + 1];
        for (int k = 0; k < K; k++) {
            for (int l = 0; l <= nl; l++) {
                sojT[l] += lambdas[k] * soj[k][l];
            }
        }
        for (int l = 0; l <= nl; l++) {
            sojT[l] /= sumLambda;
        }

        // Waiting time per type and overall
        int maxwait = nl - 1;
        double[] piW = new double[nl * m];
        for (int l = 0; l < nl; l++) {
            for (int a = 0; a < m; a++) {
                double acc = 0;
                for (int s = 0; s < mser; s++) {
                    acc += tser[s] * lv[s * m + a][l];
                }
                piW[l * m + a] = acc;
            }
        }
        double[][] dmatse = new double[(maxwait + 1) * m][K];
        for (int k = 0; k < K; k++) {
            double[] temp = new double[m];
            for (int a = 0; a < m; a++) {
                for (int b = 0; b < m; b++) {
                    temp[a] += d[k][a][b];
                }
            }
            for (int i = 0; i <= maxwait; i++) {
                for (int a = 0; a < m; a++) {
                    dmatse[i * m + a][k] = temp[a];
                }
                double[] next = new double[m];
                for (int a = 0; a < m; a++) {
                    for (int b = 0; b < m; b++) {
                        next[a] += d0[a][b] * temp[b];
                    }
                }
                temp = next;
            }
        }
        double[][] wait = new double[K][maxwait + 1];
        for (int k = 0; k < K; k++) {
            double sw = 0;
            for (int n = 1; n <= maxwait; n++) {
                double acc = 0;
                for (int idx = n * m; idx < (maxwait + 1) * m; idx++) {
                    acc += piW[idx] * dmatse[idx - n * m][k];
                }
                wait[k][n] = acc / lambdas[k];
                sw += wait[k][n];
            }
            wait[k][0] = 1 - sw;
        }
        double[] waitT = new double[maxwait + 1];
        for (int k = 0; k < K; k++) {
            for (int n = 0; n <= maxwait; n++) {
                waitT[n] += lambdas[k] * wait[k][n];
            }
        }
        for (int n = 0; n <= maxwait; n++) {
            waitT[n] /= sumLambda;
        }

        // Queue length per type
        double[][] piTA = new double[m * K][nl];
        for (int k = 0; k < K; k++) {
            for (int j = 0; j < m; j++) {
                for (int l = 0; l < nl; l++) {
                    double acc = 0;
                    for (int s = smk[k]; s < smk[k + 1]; s++) {
                        acc += lv[s * m + j][l];
                    }
                    piTA[m * k + j][l] = acc;
                }
            }
        }
        double[][] piA = new double[m][nl];
        for (int j = 0; j < m; j++) {
            for (int l = 0; l < nl; l++) {
                double acc = 0;
                for (int k = 0; k < K; k++) {
                    acc += piTA[m * k + j][l];
                }
                piA[j][l] = acc;
            }
        }

        List<Matrix> qlList = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            double[][] dnok = new double[m][m];
            for (int a = 0; a < m; a++) {
                for (int b = 0; b < m; b++) {
                    dnok[a][b] = dsum[a][b] - d[k][a][b];
                }
            }
            double[] qk = new double[nl + 1];
            qk[0] = sumPi0;
            double[][] dtemps = new double[m][nl + 1];
            for (int a = 0; a < m; a++) {
                dtemps[a][0] = 1.0;
            }
            for (int i = 1; i <= nl; i++) {
                for (int cc = 0; cc < i; cc++) {
                    double noK = 0;
                    double inK = 0;
                    for (int a = 0; a < m; a++) {
                        noK += (piA[a][i - 1] - piTA[m * k + a][i - 1]) * dtemps[a][cc];
                        inK += piTA[m * k + a][i - 1] * dtemps[a][cc];
                    }
                    qk[cc] += noK;
                    qk[cc + 1] += inK;
                }
                dtemps = advance(dtemps, i, dnok, d[k], m);
            }
            qlList.add(rowVec(lastAbove(qk, 1e-10)));
        }

        // Overall queue length
        double[] qlTv = new double[nl + 1];
        qlTv[0] = sumPi0;
        double[][] dtemps = new double[m][nl + 1];
        for (int a = 0; a < m; a++) {
            dtemps[a][0] = 1.0;
        }
        double[][] d1 = new double[m][m];
        for (int a = 0; a < m; a++) {
            for (int b = 0; b < m; b++) {
                d1[a][b] = dsum[a][b] - d0[a][b];
            }
        }
        for (int i = 1; i <= nl; i++) {
            for (int cc = 0; cc < i; cc++) {
                double acc = 0;
                for (int a = 0; a < m; a++) {
                    acc += piA[a][i - 1] * dtemps[a][cc];
                }
                qlTv[cc + 1] += acc;
            }
            dtemps = advance(dtemps, i, d0, d1, m);
        }

        List<Matrix> sojList = new ArrayList<Matrix>();
        List<Matrix> waitList = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            sojList.add(rowVec(soj[k]));
            waitList.add(rowVec(wait[k]));
        }
        return new DTMMAPKPHK1Result(qlList, rowVec(lastAbove(qlTv, 1e-10)), waitList, rowVec(waitT),
                sojList, rowVec(sojT));
    }

    /** Dtemps(:,1:i+1) = [E*Dtemps(:,1:i) 0] + [0 F*Dtemps(:,1:i)]; i is the number of live columns. */
    private static double[][] advance(double[][] dt, int i, double[][] E, double[][] F, int m) {
        double[][] out = new double[m][dt[0].length];
        for (int a = 0; a < m; a++) {
            for (int cc = 0; cc < i; cc++) {
                double e = 0;
                double f = 0;
                for (int b = 0; b < m; b++) {
                    e += E[a][b] * dt[b][cc];
                    f += F[a][b] * dt[b][cc];
                }
                out[a][cc] += e;
                out[a][cc + 1] += f;
            }
        }
        return out;
    }

    /** x(1:max(find(x > tol))) of the reference; empty when no entry exceeds tol. */
    static double[] lastAbove(double[] x, double tol) {
        int last = -1;
        for (int i = 0; i < x.length; i++) {
            if (x[i] > tol) {
                last = i;
            }
        }
        double[] out = new double[last + 1];
        System.arraycopy(x, 0, out, 0, last + 1);
        return out;
    }

    static Matrix rowVec(double[] v) {
        Matrix out = new Matrix(1, v.length);
        for (int i = 0; i < v.length; i++) {
            out.set(0, i, v[i]);
        }
        return out;
    }

    static double[][] arr(Matrix A) {
        double[][] out = new double[A.getNumRows()][A.getNumCols()];
        for (int i = 0; i < out.length; i++) {
            for (int j = 0; j < out[i].length; j++) {
                out[i][j] = A.get(i, j);
            }
        }
        return out;
    }

    static Matrix mat(double[][] a) {
        Matrix out = new Matrix(a.length, a[0].length);
        for (int i = 0; i < a.length; i++) {
            for (int j = 0; j < a[i].length; j++) {
                out.set(i, j, a[i][j]);
            }
        }
        return out;
    }

    static double[][] copy(double[][] a) {
        double[][] out = new double[a.length][];
        for (int i = 0; i < a.length; i++) {
            out[i] = a[i].clone();
        }
        return out;
    }

    static void addTo(double[][] a, double[][] b) {
        for (int i = 0; i < a.length; i++) {
            for (int j = 0; j < a[i].length; j++) {
                a[i][j] += b[i][j];
            }
        }
    }

    static double[][] eye(int n) {
        double[][] out = new double[n][n];
        for (int i = 0; i < n; i++) {
            out[i][i] = 1.0;
        }
        return out;
    }

    static double[][] kron(double[][] a, double[][] b) {
        int ra = a.length;
        int ca = a[0].length;
        int rb = b.length;
        int cb = b[0].length;
        double[][] out = new double[ra * rb][ca * cb];
        for (int i = 0; i < ra; i++) {
            for (int j = 0; j < ca; j++) {
                double v = a[i][j];
                if (v == 0.0) {
                    continue;
                }
                for (int p = 0; p < rb; p++) {
                    for (int q = 0; q < cb; q++) {
                        out[i * rb + p][j * cb + q] = v * b[p][q];
                    }
                }
            }
        }
        return out;
    }

    /**
     * The name/value options of QBD_mode, unset entries null so the solver applies its own default.
     * The names are those of the QBD solver's OptionNames in the reference.
     */
    private static Map<String, Object> qbdOptions(String mode, Object[] opts) {
        Map<String, Object> defaults = new HashMap<String, Object>();
        Map<String, String> types = new HashMap<String, String>();
        defaults.put("Mode", null);
        types.put("Mode", "char");
        defaults.put("MaxNumIt", null);
        types.put("MaxNumIt", "numeric");
        defaults.put("Verbose", null);
        types.put("Verbose", "numeric");
        defaults.put("RAPComp", null);
        types.put("RAPComp", "numeric");
        if ("FI".equals(mode)) {
            defaults.put("StartValue", null);
        }
        return ParseOptPara.parse(defaults, opts, types, new HashMap<String, List<String>>());
    }

    private static Integer intOrNull(Object v) {
        return v == null ? null : Integer.valueOf(((Number) v).intValue());
    }
}
