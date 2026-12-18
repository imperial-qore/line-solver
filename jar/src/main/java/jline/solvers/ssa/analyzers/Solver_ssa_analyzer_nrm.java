package jline.solvers.ssa.analyzers;

import jline.io.LineUnsupportedException;
import jline.io.ErrorId;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.StatefulNode;
import jline.solvers.SolverOptions;
import jline.solvers.ssa.SSAResult;
import jline.solvers.ssa.handlers.Solver_ssa_nrm;
import jline.solvers.ssa.handlers.SolverSSAResultNRM;
import jline.util.matrix.Matrix;

public final class Solver_ssa_analyzer_nrm {
    private Solver_ssa_analyzer_nrm() {}

    public static SSAResult solver_ssa_analyzer_nrm(
            NetworkStruct sn,
            Map<StatefulNode, Matrix> init_state,
            SolverOptions options) {
        // see _kb/06-solver-catalog.md for rationale
        Set<SchedStrategy> allowedSched = new HashSet<SchedStrategy>(Arrays.asList(
                SchedStrategy.INF, SchedStrategy.EXT, SchedStrategy.PS,
                SchedStrategy.LPS, SchedStrategy.DPS, SchedStrategy.GPS,
                SchedStrategy.PSPRIO, SchedStrategy.DPSPRIO, SchedStrategy.GPSPRIO,
                SchedStrategy.FCFS, SchedStrategy.LCFS, SchedStrategy.SIRO,
                SchedStrategy.HOL, SchedStrategy.SEPT, SchedStrategy.LEPT,
                SchedStrategy.LCFSPR, SchedStrategy.PAS, SchedStrategy.POLLING));
        for (int i = 0; i < sn.nstations; i++) {
            SchedStrategy schedPolicy = sn.sched.get(sn.stations.get(i));
            if (!allowedSched.contains(schedPolicy)) {
                throw new LineUnsupportedException(ErrorId.unsupported("SchedStrategy_" + schedPolicy.name()), "solver_ssa_analyzer_nrm:UnsupportedPolicy - the NRM method does not support the scheduling policy: " + schedPolicy);
            }
        }
        String pext = jline.api.sn.SnPollingExtension.snPollingExtension(sn);
        if (!pext.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported(pext),
                    "The NRM method has no form for the " + pext + " polling extension; use options.method='serial'.");
        }
        // see _kb/06-solver-catalog.md for rationale
        if (!Solver_ssa_analyzer.phaseNrmOK(sn)) {
            throw new LineUnsupportedException(ErrorId.unsupported("PhaseService"), "solver_ssa_analyzer_nrm:UnsupportedPhaseService - the NRM expands phase-type service only at INF/PS and non-preemptive buffered stations; use method='serial' for phase-type service at LCFSPR or POLLING stations and for MAP/MMPP2 service at FCFS stations.");
        }

        // Check state space generation configuration
        String stateSpaceGen = "default";
        if (options.config != null && options.config.state_space_gen != null) {
            stateSpaceGen = options.config.state_space_gen;
        }

        // A stochastic Petri net has no queueing state vector for the tabulating
        // runner to record (it would read Places and Transitions as routed
        // queueing nodes and leave an open net's fed Place empty), so it runs the
        // SPN runner of Solver_ssa_nrm under every state_space_gen, as MATLAB
        // solver_ssa_analyzer_nrm and the C++ analyzer do.
        boolean isSpn = false;
        for (int ind = 0; ind < sn.nnodes; ind++) {
            if (sn.nodetype.get(ind) == jline.lang.constant.NodeType.Transition) {
                isSpn = true;
                break;
            }
        }
        // The true-BAS held jobs and the servers held for a REPLY are counters beside
        // the state vector (Solver_ssa_nrm.Bas, Rep), which the tabulating runner does
        // not record, so such a model runs the counting NRM under every state_space_gen.
        boolean heldCounters = Solver_ssa_analyzer.basDeclared(sn) || !Solver_ssa_analyzer.replyNrmOK(sn);
        if ("full".equals(stateSpaceGen) && !isSpn && !heldCounters) {
            // Use the explicit state space generation version
            SSAResult spaceResult = Solver_ssa_analyzer_nrm_space.solver_ssa_analyzer_nrm_space(sn, options);
            // TN at Immediate stations from flow balance, see Solver_ssa_analyzer.immTputBalance
            Solver_ssa_analyzer.immTputBalance(sn, spaceResult);
            return spaceResult;
        } else {
            // Use the default direct metric computation version
            SolverSSAResultNRM result = Solver_ssa_nrm.solver_ssa_nrm(sn, options);
            SSAResult ssaResult = new SSAResult(result.getQN(), result.getUN(), result.getRN(), result.getTN(),
                    result.getCN(), result.getXN(), null, null, sn);
            // the derived rates are counted by the NRM engine itself, so they do
            // not depend on which back-end the dispatch picks
            ssaResult.startRate = result.StartN;
            ssaResult.preemptRate = result.PreemptN;
            ssaResult.batchStats = result.batchStats;
            // TN at Immediate stations from flow balance, see Solver_ssa_analyzer.immTputBalance
            Solver_ssa_analyzer.immTputBalance(sn, ssaResult);
            return ssaResult;
        }
    }
}
