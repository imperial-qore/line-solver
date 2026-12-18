/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.mva.analyzers;

import java.util.Map;

import org.apache.commons.math3.util.FastMath;

import jline.api.qsys.Qsys_ddckk;
import jline.api.qsys.Qsys_mg1kk;
import jline.api.qsys.Qsys_mmckk;
import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.solvers.SolverOptions;
import jline.solvers.mva.MVAResult;
import jline.solvers.mva.SolverMVA;
import jline.util.matrix.Matrix;

import static jline.io.InputOutput.line_debug;

/**
 * Finite-source (machine repair) analyzer for the closed single-class model of
 * N jobs cycling between a Delay (the operating time of the sources) and one
 * FCFS Queue, in the variant SolverMVA.finiteSourceVariant names:
 * "mg1kk" (exponential think time, one server with a general renewal service
 * law; Qsys_mg1kk, Takacs 1962), "ddckk" (deterministic think and service
 * times, c servers; Qsys_ddckk) and "mmckk" (exponential think and service
 * times, c servers; Qsys_mmckk).
 *
 * <p>Port of {@code matlab/src/solvers/MVA/solver_mva_finite_source_analyzer.m}.
 */
public final class Solver_mva_finite_source_analyzer {

    private Solver_mva_finite_source_analyzer() {
    }

    public static MVAResult solver_mva_finite_source_analyzer(NetworkStruct sn, SolverOptions options) {
        long startTime = System.nanoTime();
        java.util.function.DoubleUnaryOperator[] lst = new java.util.function.DoubleUnaryOperator[1];
        String actualmethod = SolverMVA.finiteSourceVariant(sn, options.method, lst);
        if (actualmethod.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "no finite-source closed form for this model");
        }
        int M = sn.nstations;
        Matrix Q = new Matrix(M, 1);
        Matrix U = new Matrix(M, 1);
        Matrix R = new Matrix(M, 1);
        Matrix T = new Matrix(M, 1);
        Matrix C = new Matrix(1, 1);
        Matrix X = new Matrix(1, 1);

        int delay_ist = -1, queue_ist = -1;
        for (int i = 0; i < M; i++) {
            SchedStrategy ss = sn.sched.get(sn.stations.get(i));
            if (ss == SchedStrategy.INF) {
                if (delay_ist < 0) {
                    delay_ist = i;
                }
            } else if (queue_ist < 0) {
                queue_ist = i;
            }
        }
        int N = (int) sn.njobs.get(0);
        int c = (int) FastMath.min(sn.nservers.get(queue_ist), N);
        double EO = 1 / sn.rates.get(delay_ist, 0);
        double ES = 1 / sn.rates.get(queue_ist, 0);

        Map<String, Object> res;
        switch (actualmethod) {
            case "mg1kk":
                line_debug(options.verbose, String.format("Using M/G/1/K/K exact solution (K=%d)", N));
                // means only: the analyzer reads the Takacs means, never the chain
                res = Qsys_mg1kk.qsys_mg1kk(1 / EO, N, lst[0], ES, true);
                break;
            case "ddckk":
                line_debug(options.verbose, String.format("Using D/D/c/K/K exact solution (c=%d, K=%d)", c, N));
                res = Qsys_ddckk.qsys_ddckk(EO, ES, c, N);
                break;
            default: // "mmckk"
                line_debug(options.verbose, String.format("Using M/M/c/K/K exact solution (c=%d, K=%d)", c, N));
                res = Qsys_mmckk.qsys_mmckk(1 / EO, 1 / ES, c, N);
                break;
        }

        double Xs = (Double) res.get("throughput");
        double Qq = (Double) res.get("meanQueueLength");
        double Rq = (Double) res.get("meanSojournTime");
        Q.set(queue_ist, 0, Qq);
        R.set(queue_ist, 0, Rq);
        T.set(queue_ist, 0, Xs);
        U.set(queue_ist, 0, Xs * ES / sn.nservers.get(queue_ist));
        Q.set(delay_ist, 0, N - Qq);
        R.set(delay_ist, 0, EO);
        T.set(delay_ist, 0, Xs);
        U.set(delay_ist, 0, Q.get(delay_ist, 0));
        // one visit to each station per cycle, the reference station being the Delay
        C.set(0, 0, Rq + EO);
        X.set(0, 0, Xs);

        MVAResult out = new MVAResult();
        out.QN = Q;
        out.UN = U;
        out.RN = R;
        out.TN = T;
        out.CN = C;
        out.XN = X;
        out.AN = new Matrix(0, 0);
        out.WN = new Matrix(0, 0);
        out.logNormConstAggr = Double.NaN;
        out.runtime = (System.nanoTime() - startTime) / 1000000000.0;
        out.iter = 0;
        out.method = actualmethod;
        return out;
    }
}
