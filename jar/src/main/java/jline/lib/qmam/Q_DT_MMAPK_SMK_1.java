/**
 * @file Q_DT_MMAPK_SMK_1 - Discrete-Time MMAP[K]/SM[K]/1/FCFS Queue Analyzer
 *
 * Port of Q_DT_MMAPK_SMK_1.m of the Q-MAM library by J. F. Perez, J. Van Velthoven
 * and B. Van Houdt (VALUETOOLS 2008), checked against the native python port.
 */
package jline.lib.qmam;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.lib.smc.MG1CROptions;
import jline.lib.smc.MG1FIOptions;
import jline.lib.smc.MG1PiOptions;
import jline.lib.smc.MG1_FI;
import jline.lib.smc.MG1_IS;
import jline.lib.smc.MG1_RR;
import jline.lib.smc.MG1_pi;
import jline.lib.smc.ParseOptPara;
import jline.lib.smc.Stat;
import jline.util.matrix.Matrix;

public final class Q_DT_MMAPK_SMK_1 {
    private Q_DT_MMAPK_SMK_1() {}

    /** The ShiftType values MG1_CR and MG1_FI accept (MG1_NI.SHIFT_TYPES, package-private there). */
    private static final List<String> SHIFT_TYPES = Arrays.asList("one", "tau", "dbl");

    /** Default options: Mode 'CR', MaxNumComp 1000, Verbose 0, as in the reference. */
    public static DTMMAPKPHK1Result qDtMmapkSmk1(Matrix D0, List<Matrix> D, List<Matrix> C) {
        return qDtMmapkSmk1(D0, D, C, "CR", 1000, 0);
    }

    /**
     * Waiting and sojourn time distributions, per type and overall. The queue length fields of the
     * returned object are null: the reference does not return them for this queue.
     *
     * @param D0 m_a x m_a matrix of the MMAP[K] transitions without arrival
     * @param D the K arrival matrices D_k
     * @param C the K service matrices C_k = [C_k(1) ... C_k(tmax_k)] (m_s x m_s*tmax_k): entry (j,j') of
     *          C_k(t) is the probability that a type-k service lasts t slots and moves the phase j to j'
     * @param mode solver of the G matrix of the M/G/1-type chain: CR (default), FI, IS or RR
     * @param maxNumComp maximum number of components of the stationary vector
     * @param verbose 1 prints the progress of the computation
     * @return the waiting and sojourn time distributions; trailing entries at or below 1e-10 are dropped
     */
    public static DTMMAPKPHK1Result qDtMmapkSmk1(Matrix D0, List<Matrix> D, List<Matrix> C,
                                                  String mode, int maxNumComp, int verbose) {
        return qDtMmapkSmk1(D0, D, C, mode, maxNumComp, verbose, new Object[0]);
    }

    /**
     * As above, with the options of the G solver selected by {@code mode}: the reference's
     * OptMG1_CR, OptMG1_FI, OptMG1_IS or OptMG1_RR, of which only the one matching Mode is ever
     * read. They are name/value pairs handed to that solver, with that solver's names (MG1_CR:
     * Mode, MaxNumIt, ShiftType, MaxNumRoot, EpsilonValue, Verbose; MG1_FI: Mode, MaxNumIt,
     * Verbose, ShiftType, StartValue, NonZeroBlocks; MG1_IS and MG1_RR as their own parsers read
     * them). An unknown name or a value of the wrong type is warned about and ignored, as
     * MG1_ParseOptPara does in the reference.
     *
     * @param mg1Opts name/value options of the MG1 solver selected by {@code mode}
     */
    public static DTMMAPKPHK1Result qDtMmapkSmk1(Matrix D0, List<Matrix> D, List<Matrix> C,
                                                  String mode, int maxNumComp, int verbose, Object... mg1Opts) {
        int K = D.size();
        if (mode == null) {
            mode = "CR";
        }
        if (!("CR".equals(mode) || "FI".equals(mode) || "IS".equals(mode) || "RR".equals(mode))) {
            throw new LineInputException(ErrorId.input("Argument"), "Q_DT_MMAPK_SMK_1: unknown Mode '" + mode
                    + "', expected CR, FI, IS or RR");
        }
        Object[] opts = mg1Opts == null ? new Object[0] : mg1Opts;
        Q_ParsePara.dtMmapk(D0, "D0", D, "D");
        Q_ParsePara.dtSmk(C, "C", 0);

        int ma = D0.getNumRows();
        int ms = C.get(0).getNumRows();
        int[] tmax = new int[K];
        int T = 0;
        for (int k = 0; k < K; k++) {
            tmax[k] = C.get(k).getNumCols() / ms;
            T = Math.max(T, tmax[k]);
        }
        int mtot = ma * ms;

        double[][] d0 = Q_DT_MMAPK_PHK_1.arr(D0);
        double[][][] d = new double[K][][];
        double[][] dplus = new double[ma][ma];
        for (int k = 0; k < K; k++) {
            d[k] = Q_DT_MMAPK_PHK_1.arr(D.get(k));
            Q_DT_MMAPK_PHK_1.addTo(dplus, d[k]);
        }
        // blocks[k][t] = C_k(t+1)
        double[][][][] blocks = new double[K][][][];
        for (int k = 0; k < K; k++) {
            blocks[k] = new double[tmax[k]][ms][ms];
            for (int t = 0; t < tmax[k]; t++) {
                for (int a = 0; a < ms; a++) {
                    for (int b = 0; b < ms; b++) {
                        blocks[k][t][a][b] = C.get(k).get(a, t * ms + b);
                    }
                }
            }
        }

        // Load of the queue
        double[][] dsum = Q_DT_MMAPK_PHK_1.copy(dplus);
        Q_DT_MMAPK_PHK_1.addTo(dsum, d0);
        Matrix thetaA = Stat.stat(Q_DT_MMAPK_PHK_1.mat(dsum));
        double[][] csum = new double[ms][ms];
        for (int t = 0; t < tmax[0]; t++) {
            Q_DT_MMAPK_PHK_1.addTo(csum, blocks[0][t]);
        }
        Matrix thetaS = Stat.stat(Q_DT_MMAPK_PHK_1.mat(csum));
        double[] lambdas = new double[K];
        double load = 0.0;
        for (int k = 0; k < K; k++) {
            double lam = 0.0;
            for (int a = 0; a < ma; a++) {
                lam += thetaA.get(0, a) * rowSum(d[k][a]);
            }
            lambdas[k] = lam;
            double mean = 0.0;
            for (int a = 0; a < ms; a++) {
                double w = 0.0;
                for (int t = 0; t < tmax[k]; t++) {
                    w += (t + 1) * rowSum(blocks[k][t][a]);
                }
                mean += thetaS.get(0, a) * w;
            }
            load += lam * mean;
        }
        if (load >= 1) {
            throw new LineInputException(ErrorId.input("Argument"), "The load " + load
                    + " of the system exceeds one");
        }

        // M/G/1 blocks A = [A_{-1}=D0 (x) I, A_1, ..., A_T]
        double[][] a0 = Q_DT_MMAPK_PHK_1.kron(d0, Q_DT_MMAPK_PHK_1.eye(ms));
        double[][] A = new double[mtot][(T + 1) * mtot];
        for (int i = 0; i < mtot; i++) {
            System.arraycopy(a0[i], 0, A[i], 0, mtot);
        }
        for (int k = 0; k < K; k++) {
            for (int t = 0; t < tmax[k]; t++) {
                double[][] kr = Q_DT_MMAPK_PHK_1.kron(d[k], blocks[k][t]);
                for (int i = 0; i < mtot; i++) {
                    for (int j = 0; j < mtot; j++) {
                        A[i][(t + 1) * mtot + j] += kr[i][j];
                    }
                }
            }
        }
        Matrix Amat = Q_DT_MMAPK_PHK_1.mat(A);

        Matrix G;
        if ("CR".equals(mode)) {
            G = MG1_pi.mg1_cr(Amat, crOptions(opts));
        } else if ("FI".equals(mode)) {
            G = MG1_FI.mg1_fi(Amat, fiOptions(opts));
        } else if ("IS".equals(mode)) {
            G = MG1_IS.mg1_is(Amat, opts);
        } else {
            G = MG1_RR.mg1_rr(Amat, opts);
        }
        Matrix piM = MG1_pi.mg1_pi(null, Amat, G,
                new MG1PiOptions(null, maxNumComp, 0, "FI", verbose != 0, "ShiftPWCR"));
        int nlev = piM.getNumCols() / mtot;
        double[] pi = new double[piM.getNumCols()];
        for (int i = 0; i < pi.length; i++) {
            pi[i] = piM.get(0, i);
        }

        double lambdaA = 0.0;
        for (int k = 0; k < K; k++) {
            lambdaA += lambdas[k];
        }

        // Waiting time: the levels seen at an arrival epoch of the given type(s)
        int sizeW = nlev - 1;
        double[] dplusVec = expandRows(dplus, ms);
        double[] waitTv = waitOf(pi, mtot, sizeW, dplusVec, lambdaA);
        List<Matrix> wait = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            wait.add(Q_DT_MMAPK_PHK_1.rowVec(Q_DT_MMAPK_PHK_1.lastAbove(
                    waitOf(pi, mtot, sizeW, expandRows(d[k], ms), lambdas[k]), 1e-10)));
        }
        Matrix waitT = Q_DT_MMAPK_PHK_1.rowVec(Q_DT_MMAPK_PHK_1.lastAbove(waitTv, 1e-10));

        // Sojourn time. Ct_k(:,t) = (D_k 1) (x) (C_k(t) 1): a type-k arrival brings a t-slot service.
        double[][][] ctk = new double[K][][];
        double[][] ctilde = new double[mtot][T];
        for (int k = 0; k < K; k++) {
            ctk[k] = new double[mtot][tmax[k]];
            for (int a = 0; a < ma; a++) {
                double dr = rowSum(d[k][a]);
                for (int s = 0; s < ms; s++) {
                    for (int t = 0; t < tmax[k]; t++) {
                        double v = dr * rowSum(blocks[k][t][s]);
                        ctk[k][a * ms + s][t] = v;
                        ctilde[a * ms + s][t] += v;
                    }
                }
            }
        }
        int sizeS = nlev + T;
        Matrix sojT = Q_DT_MMAPK_PHK_1.rowVec(Q_DT_MMAPK_PHK_1.lastAbove(
                sojOf(pi, mtot, nlev, sizeS, ctilde, T, lambdaA), 1e-10));
        List<Matrix> soj = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            soj.add(Q_DT_MMAPK_PHK_1.rowVec(Q_DT_MMAPK_PHK_1.lastAbove(
                    sojOf(pi, mtot, nlev, sizeS, ctk[k], tmax[k], lambdas[k]), 1e-10)));
        }
        return new DTMMAPKPHK1Result(null, null, wait, waitT, soj, sojT);
    }

    private static double rowSum(double[] row) {
        double s = 0.0;
        for (double v : row) {
            s += v;
        }
        return s;
    }

    /** kron(sum(M,2), ones(ms,1)): the row sums of M, each repeated for the ms service phases. */
    private static double[] expandRows(double[][] M, int ms) {
        double[] out = new double[M.length * ms];
        for (int a = 0; a < M.length; a++) {
            double rs = rowSum(M[a]);
            for (int s = 0; s < ms; s++) {
                out[a * ms + s] = rs;
            }
        }
        return out;
    }

    /** Dot product of the level-i block of pi with vec. */
    private static double levelDot(double[] pi, int mtot, int i, double[] vec) {
        double v = 0.0;
        for (int j = 0; j < mtot; j++) {
            v += pi[i * mtot + j] * vec[j];
        }
        return v;
    }

    /** Waiting time law: level 0 and 1 together give the empty-queue mass, level i the wait i-1. */
    private static double[] waitOf(double[] pi, int mtot, int sizeW, double[] vec, double rate) {
        double[] w = new double[Math.max(sizeW, 0)];
        if (sizeW >= 1) {
            w[0] = (levelDot(pi, mtot, 0, vec) + levelDot(pi, mtot, 1, vec)) / rate;
        }
        for (int i = 2; i <= sizeW; i++) {
            w[i - 1] = levelDot(pi, mtot, i, vec) / rate;
        }
        return w;
    }

    /** Sojourn time law, with the leading zero (a sojourn lasts at least one slot) already in place. */
    private static double[] sojOf(double[] pi, int mtot, int nlev, int sizeS, double[][] ct, int tm, double rate) {
        double[] out = new double[sizeS + 1];
        for (int n = 1; n <= sizeS; n++) {
            double v = 0.0;
            if (n <= tm) {
                for (int j = 0; j < mtot; j++) {
                    v += pi[j] * ct[j][n - 1];
                }
            }
            int lo = Math.max(1, n + 1 - tm);
            int hi = Math.min(n, nlev - 1);
            for (int lev = lo; lev <= hi; lev++) {
                for (int j = 0; j < mtot; j++) {
                    v += pi[lev * mtot + j] * ct[j][n - lev];
                }
            }
            out[n] = v / rate;
        }
        return out;
    }

    /** MG1_CR's name/value pairs over its defaults (those of MG1CROptions()). */
    private static MG1CROptions crOptions(Object[] opts) {
        Map<String, Object> d = new HashMap<String, Object>();
        d.put("Mode", "ShiftPWCR");
        d.put("MaxNumIt", 50);
        d.put("ShiftType", "one");
        d.put("MaxNumRoot", 2048);
        d.put("EpsilonValue", 1e-16);
        d.put("Verbose", 0);
        Map<String, String> t = new HashMap<String, String>();
        t.put("Mode", "char");
        t.put("MaxNumIt", "numeric");
        t.put("ShiftType", "char");
        t.put("MaxNumRoot", "numeric");
        t.put("EpsilonValue", "numeric");
        t.put("Verbose", "numeric");
        Map<String, List<String>> v = new HashMap<String, List<String>>();
        v.put("Mode", Arrays.asList("PWCR", "ShiftPWCR"));
        v.put("ShiftType", SHIFT_TYPES);
        Map<String, Object> o = ParseOptPara.parse(d, opts, t, v);
        return new MG1CROptions((String) o.get("Mode"), ((Number) o.get("MaxNumIt")).intValue(),
                ((Number) o.get("MaxNumRoot")).intValue(), ((Number) o.get("EpsilonValue")).doubleValue(),
                ((Number) o.get("Verbose")).intValue(), (String) o.get("ShiftType"));
    }

    /** MG1_FI's name/value pairs over its defaults (those of MG1FIOptions()). */
    private static MG1FIOptions fiOptions(Object[] opts) {
        Map<String, Object> d = new HashMap<String, Object>();
        d.put("Mode", "U-Based");
        d.put("MaxNumIt", 10000);
        d.put("Verbose", 0);
        d.put("ShiftType", "one");
        d.put("StartValue", null);
        d.put("NonZeroBlocks", null);
        Map<String, String> t = new HashMap<String, String>();
        t.put("Mode", "char");
        t.put("MaxNumIt", "numeric");
        t.put("Verbose", "numeric");
        t.put("ShiftType", "char");
        Map<String, List<String>> v = new HashMap<String, List<String>>();
        v.put("Mode", Arrays.asList("Traditional", "Natural", "U-Based", "ShiftTraditional",
                "ShiftNatural", "ShiftU-Based"));
        v.put("ShiftType", SHIFT_TYPES);
        Map<String, Object> o = ParseOptPara.parse(d, opts, t, v);
        return new MG1FIOptions((String) o.get("Mode"), ((Number) o.get("MaxNumIt")).intValue(),
                ((Number) o.get("Verbose")).intValue(), (String) o.get("ShiftType"),
                (Matrix) o.get("StartValue"), (int[]) o.get("NonZeroBlocks"));
    }
}
