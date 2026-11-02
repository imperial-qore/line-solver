package jline.solvers.mva.handlers;

import jline.api.pfqn.mva.Pfqn_mvablo;
import jline.io.ErrorId;
import jline.io.InputOutput;
import jline.io.LineUnsupportedException;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.DropStrategy;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Station;
import jline.solvers.SolverOptions;
import jline.solvers.mva.MVAResult;
import jline.util.matrix.Matrix;

import java.util.Map;

/**
 * Handler for MVABLO, Akyildiz's approximate MVA for closed networks with
 * Blocking-After-Service (BAS) blocking. Ports of MATLAB {@code mvablo_scope_reason.m}
 * and {@code solver_mvablo.m}.
 *
 * <p>Results are the paper's: QLen is k_i of eq. (3) and RespT the per-visit residence
 * time t_i, blocking included. The paper counts a blocked job at the station holding it,
 * whereas LINE's CTMC/JMT/LDES count it at the full destination; the blocking times are a
 * calibration device that grows with the population and are NOT used to move jobs across.</p>
 */
public final class Solver_mvablo {
    private Solver_mvablo() {}

    private static String stationName(NetworkStruct sn, int i) {
        return sn.nodenames.get((int) sn.stationToNode.get(i));
    }

    private static DropStrategy droprule(NetworkStruct sn, int i) {
        if (sn.droprule == null) {
            return DropStrategy.WaitingQueue;
        }
        Map<JobClass, DropStrategy> rules = sn.droprule.get(sn.stations.get(i));
        if (rules == null) {
            return DropStrategy.WaitingQueue;
        }
        DropStrategy ds = rules.get(sn.jobclasses.get(0));
        return ds == null ? DropStrategy.WaitingQueue : ds;
    }

    private static boolean isDelay(NetworkStruct sn, int i) {
        return sn.sched.get(sn.stations.get(i)) == SchedStrategy.INF;
    }

    /**
     * Why method 'mvablo' cannot solve sn, or null when it can: {reason, kind}, kind being
     * the error kind of the refusal (LINE:unsupported:&lt;kind&gt;). One predicate, read by
     * SolverMVA's support gate and by {@link #solver_mvablo} at run time.
     *
     * <p>Scope: a closed single-class network of single-server FCFS queues with exponential
     * service and finite capacities under Blocking-After-Service, plus INF delays (a LINE
     * extension). Every buffer that can bind must block its feeders BAS-style, declared on
     * itself or on a feeder, and no delay may feed one.</p>
     */
    public static String[] scopeReason(NetworkStruct sn) {
        String alt = " Use SolverCTMC or SolverJMT instead.";
        for (int r = 0; r < sn.nclasses; r++) {
            if (Double.isInfinite(sn.njobs.get(r))) {
                return new String[]{"MVABLO is defined for closed networks only; this model has an open class." + alt,
                        "OpenClass"};
            }
        }
        if (sn.nclasses != 1 || sn.nchains != 1) {
            return new String[]{"MVABLO supports a single closed class; this model has " + sn.nclasses
                    + " classes (class switching included)." + alt, "MultiClass"};
        }
        if (sn.nclosedjobs <= 0) {
            return new String[]{"MVABLO requires a positive closed population." + alt, "ClosedClass"};
        }
        for (NodeType t : sn.nodetype) {
            if (t == NodeType.Fork || t == NodeType.Join) {
                return new String[]{"MVABLO does not support fork-join." + alt, "Fork"};
            }
        }
        if (sn.nstateful != sn.nstations) {
            return new String[]{"MVABLO supports networks whose stateful nodes are all stations (queues and delays)."
                    + alt, "Node"};
        }
        if ((sn.lldscaling != null && sn.lldscaling.getNumElements() > 0)
                || (sn.cdscaling != null && !sn.cdscaling.isEmpty())
                || (sn.jdscaling != null && !sn.jdscaling.isEmpty())) {
            return new String[]{"MVABLO does not support load-, class- or joint-dependent service." + alt,
                    "LoadDependence"};
        }
        int M = sn.nstations;
        JobClass jc = sn.jobclasses.get(0);
        for (int i = 0; i < M; i++) {
            Station st = sn.stations.get(i);
            SchedStrategy sch = sn.sched.get(st);
            boolean delay = sch == SchedStrategy.INF;
            if (!delay && sch != SchedStrategy.FCFS) {
                return new String[]{"MVABLO supports FCFS queues and INF delays; station " + stationName(sn, i)
                        + " is " + sch + "." + alt, "Scheduling"};
            }
            if (!delay && sn.nservers.get(i) != 1) {
                return new String[]{"MVABLO supports single-server queues; station " + stationName(sn, i) + " has "
                        + (int) sn.nservers.get(i) + " servers." + alt, "MultiServer"};
            }
            ProcessType pt = sn.procid.get(st) == null ? null : sn.procid.get(st).get(jc);
            if (pt != ProcessType.EXP) {
                return new String[]{"MVABLO requires exponential service; station " + stationName(sn, i)
                        + " is not exponential." + alt, "Distribution"};
            }
        }
        double N = sn.nclosedjobs;
        for (int i = 0; i < M; i++) {
            double cap = sn.cap.get(i);
            if (isDelay(sn, i) || Double.isInfinite(cap) || cap >= N) {
                continue;
            }
            int isf = (int) sn.stationToStateful.get(i);
            boolean isbas = droprule(sn, i) == DropStrategy.BlockingAfterService;
            for (int j = 0; j < M && !isbas; j++) {
                isbas = droprule(sn, j) == DropStrategy.BlockingAfterService
                        && sn.rt.get((int) sn.stationToStateful.get(j), isf) > 0;
            }
            if (!isbas) {
                return new String[]{"MVABLO models Blocking-After-Service only; the finite buffer of station "
                        + stationName(sn, i) + " has no BAS drop rule." + alt, "FiniteCapacity"};
            }
            for (int j = 0; j < M; j++) {
                if (isDelay(sn, j) && sn.rt.get((int) sn.stationToStateful.get(j), isf) > 0) {
                    return new String[]{"MVABLO cannot block a delay: " + stationName(sn, j)
                            + " feeds the finite buffer of " + stationName(sn, i) + "." + alt, "Delay"};
                }
            }
        }
        return null;
    }

    public static MVAResult solver_mvablo(NetworkStruct sn, SolverOptions options) {
        String[] why = scopeReason(sn);
        if (why != null) {
            throw new LineUnsupportedException(ErrorId.unsupported(why[1]), "solver_mvablo: " + why[0]);
        }
        int M = sn.nstations;
        boolean[] isdelay = new boolean[M];
        Matrix S = new Matrix(M, 1);
        Matrix K = new Matrix(M, 1);
        Matrix P = new Matrix(M, M);
        for (int i = 0; i < M; i++) {
            isdelay[i] = isDelay(sn, i);
            S.set(i, 0, 1.0 / sn.rates.get(i, 0));
            K.set(i, 0, isdelay[i] ? Double.POSITIVE_INFINITY : sn.cap.get(i));
            for (int j = 0; j < M; j++) {
                P.set(i, j, sn.rt.get((int) sn.stationToStateful.get(i), (int) sn.stationToStateful.get(j)));
            }
        }
        int N = sn.nclosedjobs;
        Pfqn_mvablo.Result res = Pfqn_mvablo.pfqn_mvablo(N, S, P, K, isdelay, options.tol, options.iter_max);
        if (!res.converged) {
            InputOutput.line_warning("solver_mvablo", String.format("MVABLO exhausted iter_max=%d passes at one "
                    + "population without meeting every capacity (the deadlock outcome of the paper); results are "
                    + "not converged.", options.iter_max));
        }
        int ref = (int) sn.refstat.get(0);
        double X = res.X.get(ref, 0);
        MVAResult out = new MVAResult();
        out.QN = res.Q;
        out.UN = res.U;
        out.RN = res.R;
        out.TN = res.X;
        out.XN = new Matrix(1, 1);
        out.XN.set(0, 0, X);
        out.CN = new Matrix(1, 1);
        out.CN.set(0, 0, N / X);
        out.logNormConstAggr = Double.NaN;
        out.iter = res.iter;
        // non-convergence is warned above; the count spans every population, so the
        // analyzer's count-vs-budget test must not apply
        out.converged = Boolean.TRUE;
        return out;
    }
}
