/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.solvers.fluid.analyzers;

import jline.GlobalConstants;
import jline.api.mam.Mfq_prio_queue;
import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Station;
import jline.solvers.SolverOptions;
import jline.solvers.SolverResult;
import jline.solvers.fluid.FluidMfqAdmits;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;

/**
 * The priority branch of the {@code mfq} fluid method: port of {@code solver_mfq_prio.m}.
 *
 * <p>{@code solver_fluid_analyzer.m} sends a single-queue open model (Source -> Queue -> Sink) to
 * {@code solver_mfq} when every class has the same priority and to {@code solver_mfq_prio} when they do
 * not. Each open class arrives as a MAP {D0,D1}; the per-class background chains are superposed by a
 * Kronecker sum into one joint chain modulating a (K,N) input-rate matrix, and that pair with the constant
 * drain rate d = mu is the fluid priority queue of G. Horvath, "Efficient analysis of the MMAP[K]/PH[K]/1
 * priority queue", EJOR 246(1):128-139, 2015 ({@link Mfq_prio_queue}). The fluid level of a class is read
 * as its BUFFER: the class's own service is added back, so QN = level + lambda/d and RN = sojourn + 1/d.
 * Without it a class whose peak input never exceeds d (the top class, typically) read QN = UN = RN = 0
 * while carrying throughput lambda.</p>
 *
 * <p>THE ROW ORDER IS INVERTED: LINE's classprio is a rank (smaller = higher priority) while
 * FluidPrioQueue takes the LAST row as the highest, so the open classes are sorted by classprio descending,
 * stably, as MATLAB's {@code sort(...,'descend')}.</p>
 *
 * <p>THE FALLBACK IS THE CALLER'S. The reference warns and runs the matrix method when the fluid model
 * degenerates or the fluid solve throws; the matrix method reads state-space preparation the mfq branch of
 * SolverFluid.runAnalyzer diverts around, so {@link #solve} reports the decision through
 * {@link PrioResult#fallback} and SolverFluid substitutes the method before the divert.</p>
 *
 * <p>The values returned are the ones MATLAB's getAvg reports: the analyzer's post-processing
 * ({@code solver_fluid_analyzer.m}) is applied, so a class holding no fluid has no utilization or response
 * time, the others read UN = min(1, QN/c, their throughput-weighted share of the raw total) and RN = QN/TN.
 * With the service added back QN >= lambda/d &gt; 0 for every class, so the post-processing reads UN =
 * lambda/d and RN = QN/TN = sojourn + 1/d.</p>
 */
public class MFQPrioAnalyzer implements FluidAnalyzer {

    /** The outcome of the priority solve. */
    public static final class PrioResult {
        /** True when the reference would run the matrix method instead. */
        public boolean fallback;
        /** Why, for the caller's warning. */
        public String reason = "";
        /** The (M,K) metrics as getAvg reports them, null on fallback. */
        public Matrix QN, UN, RN, TN;
        /** The raw solver_mfq_prio outputs, before the analyzer post-processing, null on fallback. */
        public Matrix rawUN, rawRN;
    }

    private final PrioResult solved;
    private Matrix xvecIt;

    /**
     * @param solved the outcome of {@link #solve}, which must not be a fallback
     */
    public MFQPrioAnalyzer(PrioResult solved) {
        if (solved == null || solved.fallback) {
            throw new IllegalArgumentException("MFQPrioAnalyzer needs a solved priority queue");
        }
        this.solved = solved;
    }

    /**
     * True when the mfq dispatch takes the priority branch: distinct class priorities over all classes, the
     * test solver_fluid_analyzer.m switches on (after the AoI arm).
     *
     * @param sn the network struct
     * @return true for the priority branch
     */
    public static boolean isPriorityModel(NetworkStruct sn) {
        if (sn.classprio == null || sn.classprio.isEmpty()) {
            return false;
        }
        double p0 = sn.classprio.get(0);
        for (int r = 1; r < sn.classprio.getNumElements(); r++) {
            if (sn.classprio.get(r) != p0) {
                return true;
            }
        }
        return false;
    }

    /**
     * Port of {@code solver_mfq_prio.m}.
     *
     * @param sn      the network struct
     * @param options the solver options, whose tol is the Riccati precision
     * @return the metrics, or the fallback decision
     */
    public static PrioResult solve(NetworkStruct sn, SolverOptions options) {
        PrioResult out = new PrioResult();
        int M = sn.nstations;
        int K = sn.nclasses;
        int[] top = FluidMfqAdmits.singleQueueStations(sn);
        if (top == null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Topology"),
                    "MFQ-prio requires single-queue topology: " + FluidMfqAdmits.singleQueueReason(sn));
        }
        int si = top[0];
        int qi = top[1];

        // open classes, the highest priority LAST; a stable insertion sort on descending classprio
        List<Integer> ord = new ArrayList<Integer>();
        for (int k = 0; k < K; k++) {
            if (Double.isInfinite(sn.njobs.get(k))) {
                int pos = ord.size();
                while (pos > 0 && sn.classprio.get(ord.get(pos - 1)) < sn.classprio.get(k)) {
                    pos--;
                }
                ord.add(pos, k);
            }
        }
        int Kc = ord.size();

        double[] mu = new double[Kc];
        for (int i = 0; i < Kc; i++) {
            mu[i] = sn.rates.get(qi, ord.get(i));
        }
        boolean invalid = Kc == 0;
        for (int i = 0; i < Kc && !invalid; i++) {
            invalid = Double.isNaN(mu[i]) || Double.isInfinite(mu[i]) || mu[i] <= 0;
        }
        if (invalid) {
            return fallback(out, "invalid service rates");
        }
        for (int i = 0; i < Kc; i++) {
            if (Math.abs(mu[i] - mu[0]) > GlobalConstants.FineTol * Math.max(1.0, mu[0])) {
                return fallback(out, "class-dependent service");
            }
        }
        double d = mu[0];

        // per-class arrival fluid: Q_k = D0 + D1, R_k = D1 * 1
        Station src = sn.stations.get(si);
        Map<JobClass, MatrixCell> srcProc = (sn.proc == null) ? null : sn.proc.get(src);
        Matrix[] Qk = new Matrix[Kc];
        Matrix[] Rk = new Matrix[Kc];
        int[] Nk = new int[Kc];
        double[] lambda = new double[Kc];
        long Njoint = 1;
        for (int i = 0; i < Kc; i++) {
            int k = ord.get(i);
            MatrixCell proc = (srcProc == null) ? null : srcProc.get(sn.jobclasses.get(k));
            if (proc == null || proc.size() < 2 || proc.get(0) == null || proc.get(1) == null) {
                return fallback(out, "non-MAP arrival");
            }
            Matrix D0 = proc.get(0);
            Matrix D1 = proc.get(1);
            int n = D0.getNumRows();
            Qk[i] = D0.add(1.0, D1);
            Rk[i] = new Matrix(n, 1);
            for (int a = 0; a < n; a++) {
                double s = 0.0;
                for (int b = 0; b < D1.getNumCols(); b++) {
                    s += D1.get(a, b);
                }
                Rk[i].set(a, 0, s);
            }
            Nk[i] = n;
            lambda[i] = sn.rates.get(si, k);
            Njoint *= n;
        }
        if (Njoint < 2) {
            return fallback(out, "non-modulated (exponential) arrivals");
        }

        // joint background CTMC (Kronecker sum) and the per-class rates in its states
        int N = (int) Njoint;
        Matrix Qjoint = new Matrix(N, N);
        for (int i = 0; i < Kc; i++) {
            Matrix term = Matrix.ones(1, 1);
            for (int j = 0; j < Kc; j++) {
                term = term.kron(j == i ? Qk[i] : Matrix.eye(Nk[j]));
            }
            Qjoint = Qjoint.add(1.0, term);
        }
        Matrix Rjoint = new Matrix(Kc, N);
        for (int i = 0; i < Kc; i++) {
            Matrix v = Matrix.ones(1, 1);
            for (int j = 0; j < Kc; j++) {
                v = v.kron(j == i ? Rk[i] : Matrix.ones(Nk[j], 1));
            }
            for (int a = 0; a < N; a++) {
                Rjoint.set(i, a, v.get(a, 0));
            }
        }

        double prec = (options != null && options.tol > 0) ? options.tol : 1e-14;
        int[] classes = new int[Kc];
        for (int i = 0; i < Kc; i++) {
            classes[i] = i + 1;
        }
        List<double[]> fl;
        List<double[]> st;
        try {
            fl = Mfq_prio_queue.mfq_prio_queue(Qjoint, Rjoint, d, classes, prec, 200, "flMoms", 1);
            st = Mfq_prio_queue.mfq_prio_queue(Qjoint, Rjoint, d, classes, prec, 200, "stMoms", 1);
        } catch (RuntimeException e) {
            // the reference catches every error of the fluid solve and falls back
            return fallback(out, String.valueOf(e.getMessage()));
        }

        Matrix QN = new Matrix(M, K);
        Matrix UN0 = new Matrix(M, K);
        Matrix RN0 = new Matrix(M, K);
        Matrix TN = new Matrix(M, K);
        for (int i = 0; i < Kc; i++) {
            int k = ord.get(i);
            // the fluid level is the BUFFER and the sojourn excludes service: add the class's own
            // service back (QN = level + lambda/d, RN = sojourn + 1/d), as solver_mfq_prio.m does
            UN0.set(qi, k, Math.min(1.0, lambda[i] / d));
            QN.set(qi, k, fl.get(i)[0] + UN0.get(qi, k));
            RN0.set(qi, k, st.get(i)[0] + 1.0 / d);
            TN.set(qi, k, lambda[i]);
            TN.set(si, k, lambda[i]);
        }

        // the analyzer post-processing (solver_fluid_analyzer.m), which is what getAvg reports
        Matrix UN = UN0.copy();
        Matrix RN = new Matrix(M, K);
        for (int ist = 0; ist < M; ist++) {
            boolean isInf = sn.sched.get(sn.stations.get(ist)) == SchedStrategy.INF;
            double usum = 0.0;
            double load = 0.0;
            for (int k = 0; k < K; k++) {
                if (QN.get(ist, k) > 0) {
                    usum += UN0.get(ist, k);
                    load += TN.get(ist, k) / sn.rates.get(ist, k);
                } else if (QN.get(ist, k) == 0) {
                    UN.set(ist, k, 0.0);
                }
            }
            for (int k = 0; k < K; k++) {
                double q = QN.get(ist, k);
                if (!(q > 0)) {
                    continue;
                }
                if (isInf) {
                    // an infinite server reads UN = QN and keeps the method's own RN
                    UN.set(ist, k, q);
                    RN.set(ist, k, RN0.get(ist, k));
                    continue;
                }
                double share = usum * (TN.get(ist, k) / sn.rates.get(ist, k)) / load;
                UN.set(ist, k, Math.min(1.0, Math.min(q / sn.nservers.get(ist), share)));
                RN.set(ist, k, TN.get(ist, k) > GlobalConstants.Zero ? q / TN.get(ist, k) : 0.0);
            }
        }
        out.QN = QN;
        out.UN = UN;
        out.RN = RN;
        out.TN = TN;
        out.rawUN = UN0;
        out.rawRN = RN0;
        return out;
    }

    private static PrioResult fallback(PrioResult out, String reason) {
        out.fallback = true;
        out.reason = reason;
        return out;
    }

    @Override
    public void analyze(NetworkStruct sn, SolverOptions options, SolverResult result) {
        result.QN = solved.QN.copy();
        result.UN = solved.UN.copy();
        result.RN = solved.RN.copy();
        result.TN = solved.TN.copy();
        result.WN = new Matrix(0, 0);
        result.AN = new Matrix(0, 0);
        xvecIt = Matrix.zeros(1, 1);
    }

    @Override
    public Matrix getXVecIt() {
        return xvecIt;
    }
}
