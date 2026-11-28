/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.solvers.ba.analyzers;

import jline.io.ErrorId;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.solvers.mva.MVAResult;
import jline.util.matrix.Matrix;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * Asymptotic (ABA) and balanced job (BJB) bounds for a single-class OPEN
 * (transaction) workload, Lazowska et al. (1984), Tables 5.1 and 5.2; the
 * balanced bounds are Zahorjan et al. (1982).
 *
 * <p>With arrival rate lambda, queueing-station demands D_k = V_k/mu_k, their
 * sum D, their maximum Dmax and the mean Davg = D/K+ over the K+ stations with
 * positive demand:</p>
 * <pre>
 *   throughput   X = lambda, exact, for lambda &lt; 1/Dmax
 *   ABA          R &gt;= D, and no finite pessimistic bound exists
 *   BJB          D/(1-lambda*Davg) &lt;= R &lt;= D/(1-lambda*Dmax)
 * </pre>
 * <p>Delay stations add their demand Z to both sides. Per station, T = lambda*V
 * and U = lambda*D are exact on both sides; the per-visit residence time is
 * bracketed by 1/mu and (1/mu)/(1-lambda*Dmax) under BJB, and by 1/mu and Inf
 * under ABA. C is the system response time.</p>
 *
 * <p>Mirrors matlab/src/solvers/BA/ba_open_aba_bjb.m.</p>
 */
public final class Solver_ba_open_aba_bjb_analyzer {

    private Solver_ba_open_aba_bjb_analyzer() {
    }

    /** C's and MATLAB's %.4g: four significant digits, trailing zeros dropped. */
    public static String g4(double x) {
        String t = String.format(java.util.Locale.ROOT, "%.4g", x);
        int e = t.indexOf('e');
        String mant = e < 0 ? t : t.substring(0, e);
        String exp = e < 0 ? "" : t.substring(e);
        if (mant.indexOf('.') >= 0) {
            mant = mant.replaceAll("0+$", "").replaceAll("\\.$", "");
        }
        return mant + exp;
    }

    /** Whether METHOD (already resolved) runs the open form on SN. */
    public static boolean appliesTo(NetworkStruct sn, String method) {
        if (sn == null || sn.nclasses != 1) {
            return false;
        }
        if (!("aba.upper".equals(method) || "aba.lower".equals(method)
                || "bjb.upper".equals(method) || "bjb.lower".equals(method))) {
            return false;
        }
        for (int r = 0; r < sn.njobs.getNumCols(); r++) {
            if (!Double.isInfinite(sn.njobs.get(0, r))) {
                return false;
            }
        }
        return true;
    }

    public static MVAResult solver_ba_open_aba_bjb_analyzer(NetworkStruct sn, String method) {
        long t0 = System.nanoTime();
        int M = sn.nstations;
        Matrix Q = new Matrix(M, 1);
        Matrix U = new Matrix(M, 1);
        Matrix R = new Matrix(M, 1);
        Matrix T = new Matrix(M, 1);

        boolean[] isSource = new boolean[M];
        int src = -1;
        for (int i = 0; i < M; i++) {
            isSource[i] = sn.nodetype.get((int) sn.stationToNode.get(i)) == NodeType.Source;
            if (isSource[i] && src < 0) {
                src = i;
            }
        }
        if (src < 0) {
            line_error(ErrorId.unsupported("ClosedClass"), mfilename(new Object() {}),
                    "Method '" + method + "' on an open network needs a Source station.");
        }
        double lambda = sn.rates.get(src, 0);

        Matrix Vsf = sn.visits.get(0);
        double[] V = new double[M];
        double[] S = new double[M];
        double[] Dk = new double[M];
        boolean[] isInf = new boolean[M];
        boolean[] isQ = new boolean[M];
        for (int i = 0; i < M; i++) {
            if (isSource[i]) {
                continue;
            }
            V[i] = Vsf.get((int) sn.stationToStateful.get(i), 0);
            isInf[i] = sn.sched.get(sn.stations.get(i)) == SchedStrategy.INF;
            isQ[i] = !isInf[i];
            double s = 1.0 / sn.rates.get(i, 0);
            S[i] = (Double.isNaN(s) || Double.isInfinite(s)) ? 0.0 : s;
            Dk[i] = V[i] * S[i];
        }

        double Z = 0.0;
        double Dq = 0.0;
        double Dmax = 0.0;
        int Kplus = 0;
        for (int i = 0; i < M; i++) {
            if (isInf[i]) {
                Z += Dk[i];
            } else if (isQ[i]) {
                Dq += Dk[i];
                Dmax = Math.max(Dmax, Dk[i]);
                if (Dk[i] > 0) {
                    Kplus++;
                }
            }
        }

        if (lambda * Dmax >= 1) {
            line_error(ErrorId.numerical("Instability"), mfilename(new Object() {}),
                    String.format("Method '%s': the open workload saturates the bottleneck"
                            + " (lambda*Dmax = %s >= 1, lambda_sat = 1/Dmax = %s), so no finite"
                            + " response-time bound exists.", method, g4(lambda * Dmax), g4(1.0 / Dmax)));
        }

        for (int i = 0; i < M; i++) {
            if (!isSource[i]) {
                T.set(i, 0, lambda * V[i]);
            }
            if (isQ[i]) {
                U.set(i, 0, lambda * Dk[i]);
            }
            if (isInf[i]) {
                R.set(i, 0, S[i]);
            }
        }
        T.set(src, 0, lambda);

        double C;
        if ("aba.lower".equals(method)) {
            for (int i = 0; i < M; i++) {
                if (isQ[i]) {
                    R.set(i, 0, S[i]);
                }
            }
            C = Z + Dq;
        } else if ("aba.upper".equals(method)) {
            for (int i = 0; i < M; i++) {
                if (isQ[i]) {
                    R.set(i, 0, Double.POSITIVE_INFINITY);
                }
            }
            C = Double.POSITIVE_INFINITY;
        } else if ("bjb.lower".equals(method)) {
            for (int i = 0; i < M; i++) {
                if (isQ[i]) {
                    R.set(i, 0, S[i]);
                }
            }
            C = (Kplus > 0) ? Z + Dq / (1 - lambda * Dq / Kplus) : Z;
        } else if ("bjb.upper".equals(method)) {
            for (int i = 0; i < M; i++) {
                if (isQ[i]) {
                    R.set(i, 0, S[i] / (1 - lambda * Dmax));
                }
            }
            C = Z + Dq / (1 - lambda * Dmax);
        } else {
            line_error(ErrorId.unsupported("Method"), mfilename(new Object() {}),
                    "Method '" + method + "' has no open-network form.");
            C = Double.NaN;
        }
        // a station the class never visits holds nothing, whatever its bound on R
        for (int i = 0; i < M; i++) {
            double t = T.get(i, 0);
            Q.set(i, 0, t == 0 ? 0.0 : t * R.get(i, 0));
            if (t == 0 && !isSource[i]) {
                R.set(i, 0, 0.0);
            }
            if (isInf[i]) {
                U.set(i, 0, Q.get(i, 0));
            }
        }

        MVAResult ret = new MVAResult();
        ret.QN = Q;
        ret.UN = U;
        ret.RN = R;
        ret.TN = T;
        ret.CN = new Matrix(1, 1);
        ret.CN.set(0, 0, C);
        ret.XN = new Matrix(1, 1);
        ret.XN.set(0, 0, lambda);
        ret.iter = 1;
        ret.runtime = (System.nanoTime() - t0) / 1.0e9;
        return ret;
    }
}
