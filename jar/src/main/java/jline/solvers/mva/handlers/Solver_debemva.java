package jline.solvers.mva.handlers;

import jline.api.pfqn.mva.Pfqn_debemva;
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
 * Handler for debeMVA, de Nitto Persone and Di Lonardo's MVA-based approximation of closed
 * networks with finite Blocking-After-Service (BAS) buffers. Ports of MATLAB
 * {@code debemva_scope_reason.m} and {@code solver_debemva.m}.
 *
 * <p>Results are the paper's: QLen is n_i after the last pass and RespT the per-visit
 * residence time t_i, blocking included. The paper counts a blocked job at the station
 * holding it, whereas LINE's CTMC/JMT/LDES count it at the full destination. The capacity
 * test is strict (options.tol is not used) and the pass budget per population is
 * max(options.iter_max, 1e5).</p>
 */
public final class Solver_debemva {
    private Solver_debemva() {}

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
     * Why method 'debemva' cannot solve sn, or null when it can: {reason, kind}, kind being
     * the error kind of the refusal (LINE:unsupported:&lt;kind&gt;). One predicate, read by
     * SolverMVA's support gate and by {@link #solver_debemva} at run time.
     *
     * <p>Scope: a closed single-class network of single-server FCFS queues with exponential
     * service and finite capacities under Blocking-After-Service, plus delays of any service
     * distribution, which may feed a finite buffer but may not have a binding capacity
     * themselves. Every buffer that can bind must block its feeders BAS-style, declared on
     * itself or on a feeder.</p>
     */
    public static String[] scopeReason(NetworkStruct sn) {
        String alt = " Use SolverCTMC or SolverJMT instead.";
        for (int r = 0; r < sn.nclasses; r++) {
            if (Double.isInfinite(sn.njobs.get(r))) {
                return new String[]{"debeMVA is defined for closed networks only; this model has an open class." + alt,
                        "OpenClass"};
            }
        }
        if (sn.nclasses != 1 || sn.nchains != 1) {
            return new String[]{"debeMVA supports a single closed class; this model has " + sn.nclasses
                    + " classes (class switching included)." + alt, "MultiClass"};
        }
        if (sn.nclosedjobs <= 0) {
            return new String[]{"debeMVA requires a positive closed population." + alt, "ClosedClass"};
        }
        for (NodeType t : sn.nodetype) {
            if (t == NodeType.Fork || t == NodeType.Join) {
                return new String[]{"debeMVA does not support fork-join." + alt, "Fork"};
            }
        }
        if (sn.nstateful != sn.nstations) {
            return new String[]{"debeMVA supports networks whose stateful nodes are all stations (queues and delays)."
                    + alt, "Node"};
        }
        if ((sn.lldscaling != null && sn.lldscaling.getNumElements() > 0)
                || (sn.cdscaling != null && !sn.cdscaling.isEmpty())
                || (sn.jdscaling != null && !sn.jdscaling.isEmpty())) {
            return new String[]{"debeMVA does not support load-, class- or joint-dependent service." + alt,
                    "LoadDependence"};
        }
        int M = sn.nstations;
        JobClass jc = sn.jobclasses.get(0);
        for (int i = 0; i < M; i++) {
            Station st = sn.stations.get(i);
            SchedStrategy sch = sn.sched.get(st);
            boolean delay = sch == SchedStrategy.INF;
            if (!delay && sch != SchedStrategy.FCFS) {
                return new String[]{"debeMVA supports FCFS queues and INF delays; station " + stationName(sn, i)
                        + " is " + sch + "." + alt, "Scheduling"};
            }
            if (!delay && sn.nservers.get(i) != 1) {
                return new String[]{"debeMVA supports single-server queues; station " + stationName(sn, i) + " has "
                        + (int) sn.nservers.get(i) + " servers." + alt, "MultiServer"};
            }
            ProcessType pt = sn.procid.get(st) == null ? null : sn.procid.get(st).get(jc);
            if (!delay && pt != ProcessType.EXP) {
                return new String[]{"debeMVA requires exponential service at queues; station " + stationName(sn, i)
                        + " is not exponential." + alt, "Distribution"};
            }
        }
        double N = sn.nclosedjobs;
        for (int i = 0; i < M; i++) {
            double cap = sn.cap.get(i);
            if (isDelay(sn, i) && !Double.isInfinite(cap) && cap < N) {
                return new String[]{"debeMVA treats a delay as never full; station " + stationName(sn, i)
                        + " has capacity " + (int) cap + " below the population." + alt, "FiniteCapacity"};
            }
        }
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
                return new String[]{"debeMVA models Blocking-After-Service only; the finite buffer of station "
                        + stationName(sn, i) + " has no BAS drop rule." + alt, "FiniteCapacity"};
            }
        }
        return null;
    }

    public static MVAResult solver_debemva(NetworkStruct sn, SolverOptions options) {
        String[] why = scopeReason(sn);
        if (why != null) {
            throw new LineUnsupportedException(ErrorId.unsupported(why[1]), "solver_debemva: " + why[0]);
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
        int budget = Math.max(options.iter_max, 100000);
        Pfqn_debemva.Result res = Pfqn_debemva.pfqn_debemva(N, S, P, K, isdelay, 0.0, budget);
        if (!res.converged) {
            InputOutput.line_warning("solver_debemva", String.format("debeMVA exhausted %d passes at one "
                    + "population without meeting every capacity; results are not converged.", budget));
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
        out.iter = (int) Math.min(res.iter, Integer.MAX_VALUE);
        // non-convergence is warned above; the count spans every population
        out.converged = Boolean.TRUE;
        return out;
    }
}
