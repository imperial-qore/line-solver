package jline.solvers.ssa.analyzers;

import jline.io.LineUnsupportedException;
import jline.io.ErrorId;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import jline.api.sn.SnNonmarkovToPh;
import jline.io.InputOutput;
import jline.lang.NetworkStruct;
import jline.lang.constant.BalkingStrategy;
import jline.lang.constant.DropStrategy;
import jline.lang.constant.ImpatienceType;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodeparam.TransitionNodeParam;
import jline.lang.nodes.StatefulNode;
import jline.solvers.SolverOptions;
import jline.util.SerializableFunction;
import jline.solvers.ssa.SSABatchStats;
import jline.solvers.ssa.SSAResult;
import jline.solvers.ssa.SolverSSA;
import jline.util.matrix.Matrix;

public final class Solver_ssa_analyzer {
    private Solver_ssa_analyzer() {}

    /**
     * Why the NRM engine is not PREFERRED for a net with marking-dependent firing rates.
     *
     * <p>NOT A REFUSAL (decision of 2026-12-06). The NRM Petri runner carries the g(marking)
     * multiplier set by {@code Transition.setFiringRateDependence} on each timed-mode record
     * ({@code SpnRx.gdep}, read on the input places) and multiplies the propensity by it at every
     * refresh of the run loop ({@code Solver_ssa_nrm.spnPropG}), on the input-place marking matrix
     * {@code State.handleFireEvent} passes to the handle in the serial engine. So an explicit
     * {@code method="nrm"} answers, while 'default' and 'parallel' keep the serial engine for such
     * a net (this sentence is the preference reason {@link #nrmEligibleReason} returns).</p>
     *
     * <p>A FLUID NET IS EXEMPT: it has one engine, the NRM Petri runner, which applies g(marking)
     * segment by segment.</p>
     *
     * @param sn network structure of the analyzed model
     * @return the preference sentence, or the empty string when no mode carries a dependence
     */
    public static String firingDependenceReason(NetworkStruct sn) {
        if (jline.api.sn.SnHasFluidPlaces.snHasFluidPlaces(sn)) {
            return "";
        }
        for (int ind = 0; ind < sn.nnodes; ind++) {
            if (sn.nodetype.get(ind) != NodeType.Transition) {
                continue;
            }
            Object np = sn.nodeparam.get(sn.nodes.get(ind));
            if (!(np instanceof TransitionNodeParam)) {
                continue;
            }
            List<SerializableFunction<Matrix, Double>> firingdep = ((TransitionNodeParam) np).firingdep;
            if (firingdep == null) {
                continue;
            }
            for (int m = 0; m < firingdep.size(); m++) {
                if (firingdep.get(m) != null) {
                    return String.format(
                            "SolverSSA: transition '%s' mode %d uses a marking-dependent firing rate "
                            + "(setFiringRateDependence); 'default' and 'parallel' run it on the serial "
                            + "engine, and an explicit method='nrm' applies it in the NRM Petri runner.",
                            sn.nodenames.get(ind), m + 1);
                }
            }
        }
        return "";
    }

    /**
     * Why SolverSSA cannot run a fluid stochastic Petri net under the given method, or "" when it can.
     *
     * <p>A fluid net has ONE engine, the NRM Petri runner (its piecewise-deterministic loop), so 'serial' and
     * 'ssa' are withdrawn and every other method is bound by that runner's reach: Place, Transition, Source and
     * Sink nodes only, exponential single-phase firing and arrivals, every Source feeding a Place, and no infinite
     * marking. A marking-dependent firing or flow rate is read by the runner, segment by segment. Returns "" for a model without fluid places. Mirrors
     * matlab/src/solvers/SSA/ssa_fluid_refusal.m.
     *
     * @param sn     network structure of the analyzed model
     * @param method the SSA method, with any "ssa." prefix removed
     * @return the refusal sentence, or the empty string
     */
    public static String fluidRefusal(NetworkStruct sn, String method) {
        if (!jline.api.sn.SnHasFluidPlaces.snHasFluidPlaces(sn)) {
            return "";
        }
        String why = jline.api.sn.SnFluidRefusal.snFluidRefusal(sn);
        if (!why.isEmpty()) {
            return "SolverSSA: " + why;
        }
        if ("serial".equals(method) || "ssa".equals(method)) {
            return "SolverSSA: the model is a fluid stochastic Petri net (Place.setFluid), whose levels only the NRM "
                    + "Petri runner moves. Use options.method='nrm' or 'default'.";
        }
        for (int ind = 0; ind < sn.nnodes; ind++) {
            NodeType nt = sn.nodetype.get(ind);
            if (nt != NodeType.Place && nt != NodeType.Transition && nt != NodeType.Source && nt != NodeType.Sink) {
                return "SolverSSA: a fluid stochastic Petri net may hold only Place, Transition, Source and Sink nodes; "
                        + "the NRM Petri runner has no hand-off between a level and a queueing station.";
            }
        }
        if (!fluidSpnReadable(sn)) {
            return "SolverSSA: the fluid net has a non-exponential firing or Source arrival, or an infinite marking, "
                    + "which the NRM Petri runner (the only engine that moves fluid levels) has no form for.";
        }
        return "";
    }

    /**
     * Whether the NRM Petri runner can read the net: every timed mode has a single-phase firing process, every
     * Source arrival is exponential and feeds a Place, and no Place holds an infinite marking.
     */
    private static boolean fluidSpnReadable(NetworkStruct sn) {
        for (int ind = 0; ind < sn.nnodes; ind++) {
            NodeType nt = sn.nodetype.get(ind);
            if (nt == NodeType.Transition) {
                Object np = sn.nodeparam.get(sn.nodes.get(ind));
                if (!(np instanceof TransitionNodeParam)) {
                    return false;
                }
                TransitionNodeParam tp = (TransitionNodeParam) np;
                List<jline.lang.Mode> modes = ((jline.lang.nodes.Transition) sn.nodes.get(ind)).getModes();
                for (int m = 0; m < tp.nmodes; m++) {
                    if (tp.timing.get(m) == jline.lang.constant.TimingStrategy.IMMEDIATE) {
                        continue;
                    }
                    double ph = (tp.firingphases != null) ? tp.firingphases.get(0, m) : Double.NaN;
                    if (Double.isNaN(ph) || ph != 1.0 || tp.firingproc == null
                            || tp.firingproc.get(modes.get(m)) == null || tp.firingproc.get(modes.get(m)).isEmpty()) {
                        return false;
                    }
                }
            } else if (nt == NodeType.Source) {
                int ist = (int) sn.nodeToStation.get(ind);
                for (int r = 0; r < sn.nclasses; r++) {
                    double lambda = sn.rates.get(ist, r);
                    if (Double.isNaN(lambda) || lambda <= 0) {
                        continue;
                    }
                    java.util.Map<jline.lang.JobClass, jline.lang.constant.ProcessType> pmap =
                            sn.procid.get(sn.stations.get(ist));
                    jline.lang.constant.ProcessType pt = (pmap != null) ? pmap.get(sn.jobclasses.get(r)) : null;
                    if (pt != null && pt != jline.lang.constant.ProcessType.EXP) {
                        return false;
                    }
                    boolean feeds = false;
                    for (int jnd = 0; jnd < sn.nnodes && !feeds; jnd++) {
                        if (sn.nodetype.get(jnd) != NodeType.Place) {
                            continue;
                        }
                        for (int s = 0; s < sn.nclasses; s++) {
                            if (sn.rtnodes.get(ind * sn.nclasses + r, jnd * sn.nclasses + s) > 0) {
                                feeds = true;
                                break;
                            }
                        }
                    }
                    if (!feeds) {
                        return false;
                    }
                }
            } else if (nt == NodeType.Place && sn.state != null && sn.nodes.get(ind) instanceof jline.lang.nodes.StatefulNode) {
                Matrix st = sn.state.get((jline.lang.nodes.StatefulNode) sn.nodes.get(ind));
                if (st != null) {
                    for (int i = 0; i < st.getNumElements(); i++) {
                        if (Double.isInfinite(st.get(i))) {
                            return false;
                        }
                    }
                }
            }
        }
        return true;
    }

    /**
     * Effective warmup (initial-transient) discard fraction of an SSA run, mirroring
     * matlab/src/solvers/SSA/ssa_warmupfrac.m.
     *
     * <p>An explicit {@code options.config.warmupfrac} is honoured as given, 0 included, clamped
     * to [0, 0.99]. When it is unset (null) the rule is the same in all four codebases: a
     * STEADY-STATE run (infinite {@code options.timespan} end) of a model with at least one OPEN
     * class drops the first 20% of its samples, the LDES default, and any other run drops none.
     * An open model starts empty, far from its stationary load; a closed model starts at a feasible
     * state of its fixed population. Transient runs and sample paths keep every sample.</p>
     *
     * @param sn      the network structure
     * @param options the solver options
     * @return the fraction of the requested samples whose tallies are discarded
     */
    public static double ssaWarmupFrac(NetworkStruct sn, SolverOptions options) {
        Double wf = (options != null && options.config != null) ? options.config.warmupfrac : null;
        if (wf != null) {
            return Math.max(0.0, Math.min(0.99, wf));
        }
        boolean steady = options == null || options.timespan == null || options.timespan.length == 0
                || Double.isInfinite(options.timespan[options.timespan.length - 1]);
        boolean open = false;
        if (sn != null && sn.njobs != null) {
            for (int k = 0; k < sn.njobs.length(); k++) {
                if (Double.isInfinite(sn.njobs.get(k))) {
                    open = true;
                    break;
                }
            }
        }
        return (steady && open) ? 0.2 : 0.0;
    }

    public static SSAResult solver_ssa_analyzer(NetworkStruct snInput, SolverOptions options, SolverSSA solverSSA) {
        return solver_ssa_analyzer(snInput, options, solverSSA, null, null);
    }

    public static SSAResult solver_ssa_analyzer(NetworkStruct snInput, SolverOptions options,
                                               SolverSSA solverSSA, Matrix grid, Matrix[][][] means) {
        // see _kb/06-solver-catalog.md for rationale
        // SSA draws a sample path, so the surrogate must be a genuine phase-type
        String phfit0 = options.config.phfit;
        options.config.phfit = "ph";
        NetworkStruct sn = SnNonmarkovToPh.snNonmarkovToPh(snInput, options, false);
        options.config.phfit = phfit0;
        // nonmkv='none' leaves the raw law, which the sample path cannot walk: refuse it as SolverCTMC does
        if ("none".equalsIgnoreCase(options.config.nonmkv)) {
            SnNonmarkovToPh.refuseUnconverted(sn, "SolverSSA");
        }
        // Multiserver MAP service: the pair form SolverCTMC applies, so both follow the one chained
        // sampler per (station, class) of JMT and LDES; a private copy, snInput is left untouched
        sn = jline.solvers.ctmc.handlers.Solver_ctmc_mapc.apply(sn);
        // Every SSA engine reads the same impatience fields, so the gate is here and not only in the serial
        // Solver_ssa: the NRM used to run a finite retrial maxAttempts as unlimited (MATLAB/Python refuse it).
        String stateWhy = jline.solvers.ctmc.CtmcStateSupports.reason(sn, "SolverSSA");
        if (!stateWhy.isEmpty()) {
            throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Structure"), stateWhy);
        }
        long Tstart = System.nanoTime();
        Map<StatefulNode, Matrix> init_state = new HashMap<StatefulNode, Matrix>();
        for (StatefulNode statefulNode : sn.state.keySet()) {
            if (sn.isfjaugmented) {
                // see _kb/06-solver-catalog.md for rationale
                init_state.put(statefulNode, sn.state.get(statefulNode));
                continue;
            }
            int node = statefulNode.getStatefulIndex();
            if (node == -1) {
                String nodeName = statefulNode.getName() != null ? statefulNode.getName() : "unknown";
                String nodeType = statefulNode.getClass().getSimpleName();
                Integer nodeByName = null;
                for (int idx = 0; idx < solverSSA.model.getStatefulNodes().size(); idx++) {
                    StatefulNode sf = solverSSA.model.getStatefulNodes().get(idx);
                    if (sf != null && nodeName.equals(sf.getName())) { nodeByName = idx; break; }
                }
                if (nodeByName != null) {
                    init_state.put(solverSSA.model.getStatefulNodes().get(nodeByName), sn.state.get(statefulNode));
                } else {
                    Integer nodeByType = null;
                    for (int idx = 0; idx < solverSSA.model.getStatefulNodes().size(); idx++) {
                        StatefulNode sf = solverSSA.model.getStatefulNodes().get(idx);
                        if (sf != null && nodeType.equals(sf.getClass().getSimpleName())) { nodeByType = idx; break; }
                    }
                    if (nodeByType != null) {
                        init_state.put(solverSSA.model.getStatefulNodes().get(nodeByType), sn.state.get(statefulNode));
                    } else {
                        if (nodeType.contains("Cache")) {
                            InputOutput.line_warning("solver_ssa_analyzer",
                                    "Skipping Cache node '%s' with invalid stateful index. This may be expected for cache nodes with class switching.",
                                    nodeName);
                        } else {
                            throw new RuntimeException("solver_ssa_analyzer: StatefulNode '" + nodeName + "' (type: " + nodeType + ") has invalid stateful index -1.");
                        }
                    }
                }
            } else {
                init_state.put(solverSSA.model.getStatefulNodes().get(node), sn.state.get(statefulNode));
            }
        }

        SSAResult res = new SSAResult();
        String method;
        if (grid != null) {
            Solver_ssa_analyzer_serial.accumulateTransient(sn, init_state, options, solverSSA, grid, means);
            return null;
        }

        // Resolve the warmup discard once, on a copy so the caller's unset value stays unset, and
        // let every engine below (NRM, serial, parallel replicas, batch-means CI) read it.
        options = options.copy();
        options.config.warmupfrac = ssaWarmupFrac(sn, options);
        SolverOptions actualOptions = options;
        boolean isDefaultMethod = false;

        // see _kb/06-solver-catalog.md for rationale
        boolean isSPN = false;
        for (NodeType nt : sn.nodetype) {
            if (nt == NodeType.Transition) { isSPN = true; break; }
        }
        // A FLUID PETRI NET HAS ONE ENGINE, the NRM Petri runner (fluidRefusal), so it is sent there under every
        // method that can reach it and refused by name under the rest, before any arm below can pick the serial one.
        if (jline.api.sn.SnHasFluidPlaces.snHasFluidPlaces(sn)) {
            String m = actualOptions.method == null ? "default" : actualOptions.method.toLowerCase();
            if (m.startsWith("ssa.")) {
                m = m.substring(4);
            }
            String flWhy = fluidRefusal(sn, m);
            if (!flWhy.isEmpty()) {
                throw new LineUnsupportedException(ErrorId.unsupported("Structure"), flWhy);
            }
            actualOptions.method = "nrm";
            res = Solver_ssa_analyzer_nrm.solver_ssa_analyzer_nrm(sn, init_state, actualOptions);
            res.method = "default/nrm";
            res.runtime = (System.nanoTime() - Tstart) / 1.0e9;
            return res;
        }
        // Fixed-increment time-stepped approximation (WanSH23, MATLAB solver_ssa_analyzer_tstep): its own engine,
        // no sample path, so no batch-means CI; Immediate throughputs from flow balance as for the other engines.
        if ("tstep".equals(actualOptions.method) || "ssa.tstep".equals(actualOptions.method)) {
            InputOutput.line_debug(options.verbose, "Using tstep method, calling solver_ssa_analyzer_tstep");
            res = Solver_ssa_analyzer_tstep.solver_ssa_analyzer_tstep(sn, actualOptions);
            immTputBalance(sn, res);
            res.method = "tstep";
            res.runtime = (System.nanoTime() - Tstart) / 1.0e9;
            res.timedOut = jline.util.LineTimeout.tripped();
            return res;
        }
        if (isSPN) {
            // A marking-dependent firing rate: an explicit 'nrm' runs the NRM Petri runner,
            // which applies g(marking) at every propensity refresh (spnPropG); every other
            // method keeps the serial engine, which applies it in State.handleFireEvent.
            boolean firingDep = !firingDependenceReason(sn).isEmpty()
                    && !"nrm".equals(actualOptions.method);
            boolean spnExplicitSerial = "serial".equals(actualOptions.method)
                    || "ssa".equals(actualOptions.method)
                    || !gdNrmOK(sn) || !replyNrmOK(sn) || !sdrNrmOK(sn) || !orbitextNrmOK(sn) || firingDep;
            if (spnExplicitSerial) {
                // see _kb/06-solver-catalog.md for rationale
                actualOptions.method = "serial";
            } else {
                boolean spnDefault = "default".equals(actualOptions.method);
                actualOptions.method = "nrm";
                res = Solver_ssa_analyzer_nrm.solver_ssa_analyzer_nrm(sn, init_state, actualOptions);
                res.method = spnDefault ? "default/nrm" : "nrm";
                res.runtime = (System.nanoTime() - Tstart) / 1.0e9;
                batchCI(res, sn, options, res.method);
                return res;
            }
        }

        if ("default".equals(actualOptions.method)) {
            boolean nrmSupported = nrmEligibleReason(sn).isEmpty();

            if (nrmSupported) {
                actualOptions.method = "nrm";
                res = Solver_ssa_analyzer_nrm.solver_ssa_analyzer_nrm(sn, init_state, actualOptions);
                res.method = "default/nrm";
                res.runtime = (System.nanoTime() - Tstart) / 1.0e9;
                batchCI(res, sn, options, res.method);
                return res;
            } else {
                actualOptions = options.copy();
                actualOptions.method = "serial";
                isDefaultMethod = true;
            }
        } else if ("nrm".equals(actualOptions.method)) {
            if (!renegeNrmOK(sn)) {
                // Phase-type patience would need the remaining-patience phase of
                // each waiting job, which the reaction network does not carry
                InputOutput.line_warning(InputOutput.mfilename(new Object() {}),
                        "NRM supports only exponential (memoryless) patience for reneging; falling back to the serial method.");
                actualOptions = options.copy();
                actualOptions.method = "serial";
            } else if (!gdNrmOK(sn)) {
                // A global (Whittle) dependence reads the whole population
                // matrix, which the per-station propensity closures do not get
                InputOutput.line_warning(InputOutput.mfilename(new Object() {}),
                        "NRM does not support a global dependence (setGlobalDependence); falling back to the serial method.");
                actualOptions = options.copy();
                actualOptions.method = "serial";
            } else if (!balkNrmOK(sn)) {
                // EXPECTED_WAIT / COMBINED balking depend on the mean waiting
                // time, which is not a function of the state vector
                InputOutput.line_warning(InputOutput.mfilename(new Object() {}),
                        "NRM only supports QUEUE_LENGTH balking; falling back to the serial method.");
                actualOptions = options.copy();
                actualOptions.method = "serial";
            } else if (!sdrNrmOK(sn)) {
                // State-dependent routing reads the routing function on every departure;
                // the reaction network draws destinations from the static routing matrix.
                InputOutput.line_warning(InputOutput.mfilename(new Object() {}),
                        "NRM does not support state-dependent routing (setStateDepRouting); falling back to the serial method.");
                actualOptions = options.copy();
                actualOptions.method = "serial";
            } else if (!basNrmOK(sn)) {
                // True BAS holds a refused job at the blocking station; the NRM carries
                // it as a held-job counter per (station, target) (Solver_ssa_nrm.Bas),
                // except at an order-independent (PAS) station, which keeps no buffer.
                InputOutput.line_warning(InputOutput.mfilename(new Object() {}),
                        "NRM cannot read the in-service count of a PAS true-BAS station; falling back to the serial method.");
                actualOptions = options.copy();
                actualOptions.method = "serial";
            } else if (!orbitextNrmOK(sn)) {
                // Non-persistent retrial customers and orbital search have no
                // reaction form; State.afterEventStation carries them.
                InputOutput.line_warning(InputOutput.mfilename(new Object() {}),
                        "NRM does not support non-persistent retrial customers or orbital search; falling back to the serial method.");
                actualOptions = options.copy();
                actualOptions.method = "serial";
            } else {
                // Cache nodes (including the retrieval/delayed-hit system) are
                // fully supported by the NRM engine; see _kb/06-solver-catalog.md
                res = Solver_ssa_analyzer_nrm.solver_ssa_analyzer_nrm(sn, init_state, actualOptions);
                res.method = "nrm";
                res.runtime = (System.nanoTime() - Tstart) / 1.0e9;
                batchCI(res, sn, options, res.method);
                return res;
            }
        } else if ("ssa".equals(actualOptions.method)) {
            actualOptions = options.copy();
            actualOptions.method = "serial";
            isDefaultMethod = true;
        }

        // 'ssa' is the reference's alias for the serial engine, NOT for the NRM:
        // solver_ssa_analyzer.m:139 sets options.method='serial' under it. It was
        // advertised by SolverSSA.listValidMethods and reached the "Unknown
        // analysis method" arm below, so a listed name always threw.
        if ("ssa".equals(actualOptions.method)) {
            actualOptions.method = "serial";
        }
        if ("serial".equals(actualOptions.method)) {
            res = Solver_ssa_analyzer_serial.solver_ssa_analyzer_serial(sn, false, init_state, actualOptions, solverSSA);
            method = isDefaultMethod ? "default/serial" : "serial";
        } else if ("para".equals(actualOptions.method) || "pana".equals(actualOptions.method) || "parallel".equals(actualOptions.method)
                || "ssa.parallel".equals(actualOptions.method)) {
            // An NRM-eligible model runs the single-run NRM instead of replicated serial simulation, on the same gate as
            // the default path (solver_ssa_analyzer.m 'para' case)
            if (nrmEligibleReason(sn).isEmpty()) {
                actualOptions = options.copy();
                actualOptions.method = "nrm";
                res = Solver_ssa_analyzer_nrm.solver_ssa_analyzer_nrm(sn, init_state, actualOptions);
                res.method = "nrm";
                res.runtime = (System.nanoTime() - Tstart) / 1.0e9;
                batchCI(res, sn, options, res.method);
                return res;
            }
            try {
                res = Solver_ssa_analyzer_parallel.solver_ssa_analyzer_parallel(sn, init_state, actualOptions, solverSSA);
                method = isDefaultMethod ? "default/parallel" : "parallel";
            } catch (Exception e) {
                if (jline.util.LineTimeout.isTimeout(e)) {
                    throw (e instanceof RuntimeException) ? (RuntimeException) e : new RuntimeException(e);
                }
                System.out.println("Parallel execution failed - falling back to serial SSA.");
                res = Solver_ssa_analyzer_serial.solver_ssa_analyzer_serial(sn, true, init_state, actualOptions, solverSSA);
                method = isDefaultMethod ? "default/serial" : "serial";
            }
        } else {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), "solver_ssa_analyzer:UnknownMethod - Unknown analysis method: " + actualOptions.method);
        }
        // TN at Immediate stations from flow balance (MATLAB solver_ssa_analyzer.m, ssa_imm_tput_balance)
        immTputBalance(sn, res);
        // A Matching (FCFM) station fires no DEP: matched jobs leave inside the ARV
        // transition. Its throughput is the time average, over the sampled path, of
        // the per-state matching rates, as SolverCTMC computes it from pi.
        matchingTputFromPath(sn, res);

        res.method = method;
        res.runtime = (System.nanoTime() - Tstart) / 1.0e9;
        // The timed-out flag is set from the tripped budget latch, by every engine
        // alike (the NRM early returns above included), in SolverSSA.runAnalyzer.
        res.timedOut = jline.util.LineTimeout.tripped();

        batchCI(res, sn, options, res.method);
        return res;
    }

    private static void matchingTputFromPath(NetworkStruct sn, SSAResult res) {
        if (res == null || res.tranSysState == null || res.tranSysState.get(0) == null
                || res.QN == null || res.TN == null) {
            return;
        }
        double[] cumt = Solver_ssa_analyzer_serial.vectorValues(res.tranSysState.get(0));
        int n = cumt.length;
        for (int ist = 0; ist < sn.nstations; ist++) {
            if (!jline.lang.state.MatchingStation.isMatching(sn, ist)) {
                continue;
            }
            int isf = (int) sn.stationToStateful.get(ist);
            Matrix X = res.tranSysState.get(1 + isf);
            if (X == null || X.getNumRows() < n || n == 0) {
                continue;
            }
            double[] pw = new double[n];
            double prev = 0.0;
            for (int t = 0; t < n; t++) {
                double c = cumt[t];
                pw[t] = c - prev;
                prev = c;
            }
            if (prev <= 0) {
                continue;
            }
            for (int t = 0; t < n; t++) {
                pw[t] /= prev;
            }
            // the station's own columns are the trailing ones of the recorded row
            int width = sn.space.get(sn.stateful.get(isf)).getNumCols();
            int c0 = Math.max(0, X.getNumCols() - width);
            Matrix space = new Matrix(n, X.getNumCols() - c0);
            for (int t = 0; t < n; t++) {
                for (int c = c0; c < X.getNumCols(); c++) {
                    space.set(t, c - c0, X.get(t, c));
                }
            }
            jline.lang.state.MatchingStation.Tput mt = jline.lang.state.MatchingStation.matchingTput(sn, ist, space, pw);
            for (int k = 0; k < sn.nclasses; k++) {
                res.TN.set(ist, k, mt.X[k]);
                if (res.UN != null) {
                    res.UN.set(ist, k, 0);
                }
                if (res.RN != null) {
                    res.RN.set(ist, k, mt.acc[k] > 0 ? res.QN.get(ist, k) / mt.acc[k] : 0);
                }
            }
        }
    }

    /**
     * Confidence half-widths from the batches the engine kept (port of MATLAB
     * ssa_confint / ssa_batch_ci). Each batch carries the engine's own point
     * estimate restricted to that batch, so every metric gets the interval of
     * the estimator it is reported with: an Immediate station takes its
     * per-batch Tput from flow balance (immTputBalance), and ArvR and ResidT
     * are derived per batch by the same maps getAvg applies to the point
     * values. The half-width is t_{1-a/2,B-1} * s / sqrt(B), with s the
     * sample standard deviation of the B batch means (Schmeiser, Oper. Res.
     * 30(3), 1982). When an interval was asked for and the engine kept no
     * batches (parallel replications, the state-space NRM, a Petri net under
     * NRM, or a path too short), it says so instead of reporting none silently.
     */
    static void batchCI(SSAResult res, NetworkStruct sn, SolverOptions options, String method) {
        if (options == null || !(options.confint > 0) || res == null) {
            return;
        }
        SSABatchStats bs = res.batchStats;
        if (bs == null || bs.numBatches() < 2) {
            InputOutput.line_warning(InputOutput.mfilename(new Object() {}),
                    "No confidence interval: the " + method + " run kept no batch means (see ssa_batch_ci); "
                            + "rerun with method='serial' or 'nrm' and more samples.");
            return;
        }
        int B = bs.numBatches();
        int M = sn.nstations;
        int K = sn.nclasses;
        double[][][] Ab = new double[B][M][K];
        double[][][] Wb = new double[B][M][K];
        jline.solvers.AvgHandle th = new jline.solvers.AvgHandle();
        jline.solvers.AvgHandle wh = new jline.solvers.AvgHandle();
        for (int ist = 0; ist < M; ist++) {
            for (int k = 0; k < K; k++) {
                wh.put(sn.stations.get(ist), sn.jobclasses.get(k), new jline.lang.Metric());
            }
        }
        for (int b = 0; b < B; b++) {
            Matrix Qb = new Matrix(M, K);
            Matrix Tb = new Matrix(M, K);
            Matrix Rb = new Matrix(M, K);
            for (int ist = 0; ist < M; ist++) {
                for (int k = 0; k < K; k++) {
                    Qb.set(ist, k, bs.Q[b][ist][k]);
                    Tb.set(ist, k, bs.T[b][ist][k]);
                    Rb.set(ist, k, bs.R[b][ist][k]);
                }
            }
            SSAResult tmp = new SSAResult();
            tmp.QN = Qb;
            tmp.TN = Tb;
            tmp.RN = Rb;
            immTputBalance(sn, tmp);
            Matrix An = jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput(sn, Tb, th);
            Matrix Wn = jline.api.sn.SnGetResidTFromRespT.snGetResidTFromRespT(sn, Rb, wh);
            for (int ist = 0; ist < M; ist++) {
                for (int k = 0; k < K; k++) {
                    bs.T[b][ist][k] = Tb.get(ist, k);
                    bs.R[b][ist][k] = Rb.get(ist, k);
                    Ab[b][ist][k] = (An == null || An.isEmpty()) ? 0.0 : An.get(ist, k);
                    double w = Wn.get(ist, k);
                    Wb[b][ist][k] = Double.isNaN(w) ? 0.0 : w;
                }
            }
        }
        double tq = jline.api.sim.SimDist.tinv(1.0 - (1.0 - options.confint) / 2.0, B - 1);
        res.QNCI = batchHalfWidth(bs.Q, tq);
        res.UNCI = batchHalfWidth(bs.U, tq);
        res.TNCI = batchHalfWidth(bs.T, tq);
        res.RNCI = batchHalfWidth(bs.R, tq);
        res.ANCI = batchHalfWidth(Ab, tq);
        res.WNCI = batchHalfWidth(Wb, tq);
    }

    /** tq * s / sqrt(B) per (station, class), s the sample std of the B batch values. */
    private static Matrix batchHalfWidth(double[][][] X, double tq) {
        int B = X.length;
        int M = X[0].length;
        int K = X[0][0].length;
        Matrix hw = new Matrix(M, K);
        for (int i = 0; i < M; i++) {
            for (int k = 0; k < K; k++) {
                double mean = 0.0;
                for (int b = 0; b < B; b++) mean += X[b][i][k];
                mean /= B;
                double var = 0.0;
                for (int b = 0; b < B; b++) {
                    double d = X[b][i][k] - mean;
                    var += d * d;
                }
                var /= (B - 1);
                hw.set(i, k, tq * Math.sqrt(var / B));
            }
        }
        return hw;
    }

    private static boolean isPopulationModel(NetworkStruct sn) {
        double totalJobs = sn.njobs.sumCols().get(0, 0);
        if (totalJobs <= 0) return false;
        for (int i = 0; i < sn.njobs.getNumCols(); i++) {
            if (sn.njobs.get(0, i) < 0) return false;
        }
        return true;
    }

    /**
     * Whether the NRM engine can run this model, as a SENTENCE.
     *
     * <p>ONE PREDICATE, TWO CALLERS. The dispatch above asks it to decide whether
     * to PREFER the NRM on the {@code default} path; {@code SolverSSA
     * .supportsModelMethod} asks it to decide whether {@code nrm} may be OFFERED
     * at all. Inlined in the dispatch it could answer only the first, so
     * {@code findSolver} reported {@code ssa.nrm} runnable on every model and an
     * explicit {@code SolverSSA(model,"nrm")} then raised from
     * {@code Solver_ssa_analyzer_nrm} on the very models this test excludes.</p>
     *
     * @param sn the network structure
     * @return empty string when the NRM can run it, else the reason it cannot
     */
    public static String nrmMethodRefusal(NetworkStruct sn) {
        // NOT nrmEligibleReason, and the difference is why there are two.
        // nrmEligibleReason asks whether the NRM should be PREFERRED on the
        // 'default' path and is deliberately wide. This asks what a GATE must
        // ask: will the name the caller typed produce an answer?
        //
        // The explicit "nrm" arm above FALLS BACK to the serial engine, with a
        // warning, for reneging patience, global dependence and balking, so a
        // model carrying any of those still gets a correct answer under 'nrm'
        // and must not be refused here. What raises instead of falling back is
        // exactly two things, both in Solver_ssa_analyzer_nrm: a scheduling
        // policy the reaction network has no form for, and phase-type service at
        // a station whose in-service multiset it does not record.
        //
        // MATLAB gates on the scheduling rule alone (its NRM analyzer has no
        // phase check) and C++ on all six (its NRM has no fallback arm). Each
        // gate states its own engine's reach; that is not a divergence. A
        // marking-dependent firing rate is served under an explicit 'nrm' in all
        // four (decision of 2026-12-06), so it is not tested here.
        Set<SchedStrategy> allowedSched = nrmAllowedSched();
        for (SchedStrategy s : sn.sched.values()) {
            if (!allowedSched.contains(s)) {
                return "The 'nrm' engine has no reaction form for the " + s
                        + " scheduling policy. Use options.method='serial'.";
            }
        }
        if (!phaseNrmOK(sn)) {
            return "The 'nrm' engine expands phase-type service only at INF/PS and "
                    + "non-preemptive buffered stations, and has no MAP memory for MAP/MMPP2 "
                    + "service at FCFS. Use options.method='serial'.";
        }
        return "";
    }

    /** The scheduling policies the NRM has a reaction form for. */
    private static Set<SchedStrategy> nrmAllowedSched() {
        Set<SchedStrategy> allowedSched = new HashSet<SchedStrategy>();
        allowedSched.add(SchedStrategy.INF);
        allowedSched.add(SchedStrategy.EXT);
        allowedSched.add(SchedStrategy.PS);
        allowedSched.add(SchedStrategy.LPS);
        allowedSched.add(SchedStrategy.DPS);
        allowedSched.add(SchedStrategy.GPS);
        allowedSched.add(SchedStrategy.PSPRIO);
        allowedSched.add(SchedStrategy.DPSPRIO);
        allowedSched.add(SchedStrategy.GPSPRIO);
        allowedSched.add(SchedStrategy.SIRO);
        allowedSched.add(SchedStrategy.HOL);
        allowedSched.add(SchedStrategy.SEPT);
        allowedSched.add(SchedStrategy.LEPT);
        allowedSched.add(SchedStrategy.FCFS);
        allowedSched.add(SchedStrategy.LCFS);
        allowedSched.add(SchedStrategy.LCFSPR);
        allowedSched.add(SchedStrategy.PAS);
        allowedSched.add(SchedStrategy.POLLING);
        return allowedSched;
    }

    public static String nrmEligibleReason(NetworkStruct sn) {
        // A polling table, load-dependent order or visit timer has no reaction
        // form: the NRM's polling controller is the plain cyclic one (MATLAB
        // ssa_nrm_guards.pollext, ssa_nrm_refusal).
        String pext = jline.api.sn.SnPollingExtension.snPollingExtension(sn);
        if (!pext.isEmpty()) {
            return "The 'nrm' engine has no reaction form for the " + pext
                    + " polling extension. Use options.method='serial'.";
        }
        Set<SchedStrategy> allowedSched = nrmAllowedSched();
        for (SchedStrategy s : sn.sched.values()) {
            if (!allowedSched.contains(s)) {
                return "The 'nrm' engine has no reaction form for the " + s
                        + " discipline. Use options.method='serial'.";
            }
        }
        // see _kb/06-solver-catalog.md for rationale
        if (!cacheNrmOK(sn)) {
            return "The 'nrm' engine cannot reproduce this cache configuration. "
                    + "Use options.method='serial'.";
        }
        // A global (Whittle) dependence reads the whole population matrix, which
        // the per-station propensity closures do not receive.
        if (!gdNrmOK(sn)) {
            return "The 'nrm' engine builds each reaction propensity from one station's "
                    + "population slice, so it cannot evaluate a global (Whittle) scaling "
                    + "handle. Use options.method='serial'.";
        }
        // see _kb/06-solver-catalog.md for rationale
        for (NodeType nt : sn.nodetype) {
            if (nt == NodeType.Fork || nt == NodeType.Join) {
                return "The 'nrm' engine has no Fork/Join node handling. "
                        + "Use options.method='serial'.";
            }
        }
        // see _kb/06-solver-catalog.md for rationale
        if (!fcrNrmOK(sn)) {
            return "The 'nrm' engine cannot evaluate this finite capacity region rule. "
                    + "Use options.method='serial'.";
        }
        // Only the state-based QUEUE_LENGTH balking strategy is a function of the
        // state vector; reneging needs memoryless patience.
        if (!balkNrmOK(sn)) {
            return "The 'nrm' engine evaluates only QUEUE_LENGTH balking, which is a function "
                    + "of the state vector; EXPECTED_WAIT and COMBINED need the mean waiting "
                    + "time. Use options.method='serial'.";
        }
        if (!renegeNrmOK(sn)) {
            return "The 'nrm' engine abandons at the aggregate rate (waiting count)*mu, which "
                    + "is exact only for memoryless patience. Use options.method='serial'.";
        }
        // see _kb/06-solver-catalog.md for rationale
        if (!phaseNrmOK(sn)) {
            return "The 'nrm' engine expands non-exponential service exactly only where every "
                    + "job present is in service; this model buffers it under a discipline "
                    + "whose in-service phase multiset it does not record. "
                    + "Use options.method='serial'.";
        }
        // Immediate feedback keeps the fed-back job on the server it just used, which
        // the serial engine expresses through State.afterEvent's noPromote arc and the
        // NRM through updateBuffers (isImmfeedSelfLoop: a START without promotion). An
        // explicit method='nrm' runs it; this test only keeps 'default' and 'parallel'
        // PREFERRING the serial engine for it, as in MATLAB and C++ (decision of
        // 2026-12-06).
        if (jline.api.sn.SnHasImmfeed.snHasImmfeed(sn)) {
            return "An immediate-feedback self-loop is preferred on the serial engine; "
                    + "an explicit options.method='nrm' models it too.";
        }
        // Servers held for a REPLY and true-BAS held jobs are carried by an explicit
        // 'nrm' (Solver_ssa_nrm.Rep, Bas); 'default' and 'parallel' keep preferring the
        // serial engine for them, as in MATLAB and C++ (decision of 2026-12-06).
        if (!replyNrmOK(sn)) {
            return "A synchronous call (REPLY signal) is preferred on the serial engine; an "
                    + "explicit options.method='nrm' carries the held servers too.";
        }
        if (!sdrNrmOK(sn)) {
            return "The 'nrm' engine draws routing from the static routing matrix, so it cannot "
                    + "evaluate state-dependent (SDR) routing. Use options.method='serial'.";
        }
        if (!orbitextNrmOK(sn)) {
            return "The 'nrm' engine's retrial reactions only move a job from the orbit to a free "
                    + "server, so it cannot evaluate non-persistent retrial customers or orbital "
                    + "search. Use options.method='serial'.";
        }
        if (basDeclared(sn)) {
            return "True BAS blocking is preferred on the serial engine; an explicit "
                    + "options.method='nrm' carries the held jobs too.";
        }
        return firingDependenceReason(sn);
    }

    /** True when some station is the blocking side of a true-BAS relation (sn.isbasblocking). */
    static boolean basDeclared(NetworkStruct sn) {
        if (sn.isbasblocking == null) {
            return false;
        }
        for (int ind = 0; ind < sn.isbasblocking.length(); ind++) {
            if (jline.lang.state.BasBlock.isBlocking(sn, ind)) {
                return true;
            }
        }
        return false;
    }

    /**
     * True when the NRM can carry the true-BAS held jobs of this model
     * (Solver_ssa_nrm.Bas): every blocking station keeps a waiting buffer the
     * free-share rate can read. An order-independent (PAS) blocking station keeps its
     * whole ordered list instead, so the model runs on the serial engine.
     */
    static boolean basNrmOK(NetworkStruct sn) {
        if (sn.isbasblocking == null) {
            return true;
        }
        for (int ind = 0; ind < sn.isbasblocking.length(); ind++) {
            if (jline.lang.state.BasBlock.isBlocking(sn, ind)) {
                int ist = (int) sn.nodeToStation.get(ind);
                if (ist >= 0 && sn.sched.get(sn.stations.get(ist)) == SchedStrategy.PAS) {
                    return false;
                }
            }
        }
        return true;
    }

    /**
     * True when no station declares non-persistent retrial customers
     * (setOrbitPersistence) or orbital search (setOrbitalSearch). The NRM's retrial
     * reactions only move a job from the orbit to a free server; the serial engine
     * walks State.afterEventStation, which carries all three branches. Mirrors
     * MATLAB ssa_nrm_guards.orbitext.
     */
    static boolean orbitextNrmOK(NetworkStruct sn) {
        if (anyProb(sn.orbitJoinProb, true) || anyProb(sn.orbitPersistProb, true)) {
            return false;
        }
        return !anyProb(sn.orbitSearchProb, false);
    }

    // below = true: any entry < 1; below = false: any entry > 0
    private static boolean anyProb(java.util.Map<jline.lang.nodes.Station, java.util.Map<jline.lang.JobClass, Double>> m, boolean below) {
        if (m == null) {
            return false;
        }
        for (java.util.Map<jline.lang.JobClass, Double> sm : m.values()) {
            if (sm == null) {
                continue;
            }
            for (Double v : sm.values()) {
                if (v != null && (below ? v < 1 : v > 0)) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * True when no node routes a class by state-dependent routing (Node.setStateDepRouting,
     * RoutingStrategy.SDR). The serial engine draws the destination from the state on every
     * departure; the NRM reads the static routing matrix and would run SDR as plain
     * probabilistic routing. Mirrors MATLAB ssa_nrm_guards.sdr.
     */
    static boolean sdrNrmOK(NetworkStruct sn) {
        if (sn.routing == null || sn.routing.isEmpty()) {
            return true;
        }
        for (java.util.Map<jline.lang.JobClass, jline.lang.constant.RoutingStrategy> m : sn.routing.values()) {
            if (m != null && m.containsValue(jline.lang.constant.RoutingStrategy.SDR)) {
                return false;
            }
        }
        return true;
    }

    /**
     * Throughput of the station-class pairs whose service is Immediate, taken from flow balance
     * rather than from the sample path (MATLAB ssa_imm_tput_balance.m).
     *
     * <p>Such a station holds a job for zero time, so its departure rate IS its arrival rate. Both
     * SSA engines estimate TN as the time integral of the departure rate, which at an Immediate
     * station is noise: each visit lasts ~Exp(Immediate) and adds rate*dt ~ Exp(1) rather than one
     * departure. TN there is replaced by the arrival rate that SnGetArvRFromTput derives from the
     * other TNs (timed stations, measured cache hit/miss split, stateless routing), swept until a
     * chain of Immediate stations settles; XN, RN of the replaced pairs and CN follow. Sources are
     * excluded, and the step is skipped under JSQ/SQ routing, whose split is not in sn.rt.</p>
     *
     * @param sn  the network structure
     * @param res the SSA result, updated in place (TN, RN, CN, XN)
     */
    public static void immTputBalance(NetworkStruct sn, SSAResult res) {
        if (res == null || res.QN == null || res.TN == null || res.RN == null) {
            return;
        }
        int M = sn.nstations;
        int R = sn.nclasses;
        boolean[][] isImm = new boolean[M][R];
        boolean anyImm = false;
        for (int ist = 0; ist < M; ist++) {
            if (sn.nodetype.get((int) sn.stationToNode.get(ist)) == NodeType.Source) {
                continue;
            }
            Map<jline.lang.JobClass, ProcessType> row = sn.procid.get(sn.stations.get(ist));
            for (int r = 0; r < R; r++) {
                isImm[ist][r] = row != null && row.get(sn.jobclasses.get(r)) == ProcessType.IMMEDIATE;
                anyImm |= isImm[ist][r];
            }
        }
        if (!anyImm) {
            return;
        }
        if (sn.routing != null) {
            for (Map<jline.lang.JobClass, jline.lang.constant.RoutingStrategy> m : sn.routing.values()) {
                if (m != null && (m.containsValue(jline.lang.constant.RoutingStrategy.JSQ)
                        || m.containsValue(jline.lang.constant.RoutingStrategy.SQ))) {
                    return;
                }
            }
        }
        Matrix TN = res.TN;
        jline.solvers.AvgHandle th = new jline.solvers.AvgHandle();
        for (int sweep = 0; sweep < M; sweep++) {
            Matrix AN = jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput(sn, TN, th);
            if (AN == null || AN.isEmpty()) {
                break;
            }
            double maxDiff = 0.0;
            for (int ist = 0; ist < M; ist++) {
                for (int r = 0; r < R; r++) {
                    if (isImm[ist][r]) {
                        maxDiff = Math.max(maxDiff, Math.abs(AN.get(ist, r) - TN.get(ist, r)));
                    }
                }
            }
            if (maxDiff <= jline.GlobalConstants.FineTol) {
                break;
            }
            for (int ist = 0; ist < M; ist++) {
                for (int r = 0; r < R; r++) {
                    if (isImm[ist][r]) {
                        TN.set(ist, r, AN.get(ist, r));
                    }
                }
            }
        }
        for (int r = 0; r < R; r++) {
            int ref = (int) sn.refstat.get(r);
            if (ref >= 0 && res.XN != null) {
                res.XN.set(0, r, TN.get(ref, r));
            }
            for (int ist = 0; ist < M; ist++) {
                if (isImm[ist][r]) {
                    double t = TN.get(ist, r);
                    res.RN.set(ist, r, t > 0 ? res.QN.get(ist, r) / t : 0.0);
                }
            }
            if (res.XN != null && res.CN != null && res.XN.get(0, r) > 0) {
                res.CN.set(0, r, sn.njobs.get(r) / res.XN.get(0, r));
            }
        }
    }

    /**
     * True when no synchronous call (REPLY signal) holds a server anywhere. Not a
     * gate for an explicit 'nrm', which carries the hold (Solver_ssa_nrm.Rep): it
     * keeps 'default' and 'parallel' preferring the serial engine for such a model,
     * and keeps a Petri net with a REPLY on the serial engine.
     */
    static boolean replyNrmOK(NetworkStruct sn) {
        return !hasReply(sn);
    }

    /** True iff some node holds a server for a synchronous call (sn.replyblock). */
    static boolean hasReply(NetworkStruct sn) {
        if (sn.replyblock == null || sn.replyblock.isEmpty()) {
            return false;
        }
        for (int i = 0; i < sn.replyblock.getNumRows(); i++) {
            for (int r = 0; r < sn.replyblock.getNumCols(); r++) {
                if (sn.replyblock.get(i, r) > 0) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * True when no station uses a balking strategy the NRM cannot evaluate.
     * QUEUE_LENGTH is a pure function of the state vector, so the NRM draws it at
     * firing time; EXPECTED_WAIT and COMBINED depend on the mean waiting time and
     * need the serial engine (State.afterEventStation rejects them likewise).
     */
    private static boolean balkNrmOK(NetworkStruct sn) {
        if (sn.balkingStrategy == null || sn.balkingStrategy.isEmpty()) {
            return true;
        }
        for (Map<jline.lang.JobClass, BalkingStrategy> smap : sn.balkingStrategy.values()) {
            if (smap == null) continue;
            for (BalkingStrategy bs : smap.values()) {
                if (bs != null && bs != BalkingStrategy.QUEUE_LENGTH) {
                    return false;
                }
            }
        }
        return true;
    }

    /**
     * True when no station reneges with non-exponential patience. The NRM abandons
     * at the aggregate rate (waiting count)*mu, which is only correct when patience
     * is memoryless; phase-type patience would need each waiting job's remaining
     * phase. The serial engine rejects the same combination outright.
     */
    private static boolean renegeNrmOK(NetworkStruct sn) {
        if (sn.impatienceClass == null || sn.impatienceClass.isEmpty()) {
            return true;
        }
        for (Map.Entry<jline.lang.nodes.Station, Map<jline.lang.JobClass, ImpatienceType>> e
                : sn.impatienceClass.entrySet()) {
            Map<jline.lang.JobClass, ImpatienceType> cmap = e.getValue();
            if (cmap == null) continue;
            for (Map.Entry<jline.lang.JobClass, ImpatienceType> ce : cmap.entrySet()) {
                if (ce.getValue() != ImpatienceType.RENEGING) continue;
                Map<jline.lang.JobClass, ProcessType> tmap =
                        (sn.impatienceType != null) ? sn.impatienceType.get(e.getKey()) : null;
                ProcessType pt = (tmap != null) ? tmap.get(ce.getKey()) : null;
                if (pt != null && pt != ProcessType.EXP) {
                    return false;
                }
            }
        }
        return true;
    }

    /**
     * True when every non-exponential service sits at a station whose rate law the
     * NRM expands exactly. The INF/PS family (INF/EXT/PS/LPS/DPS/GPS and their PRIO
     * variants) needs only the per-phase populations, since every job present is in
     * service. The non-preemptive buffered family (FCFS/LCFS/SIRO/HOL/SEPT/LEPT)
     * tracks the phases of the jobs actually in service in the auxiliary multiset
     * svcph. A preemptive (LCFSPR) or polling station with phase-type service still
     * needs the serial engine.
     */
    static boolean phaseNrmOK(NetworkStruct sn) {
        Set<SchedStrategy> exact = new HashSet<SchedStrategy>();
        exact.add(SchedStrategy.INF);
        // see _kb/06-solver-catalog.md for rationale
        exact.add(SchedStrategy.PS);
        exact.add(SchedStrategy.LPS);
        exact.add(SchedStrategy.DPS);
        exact.add(SchedStrategy.GPS);
        exact.add(SchedStrategy.PSPRIO);
        exact.add(SchedStrategy.DPSPRIO);
        exact.add(SchedStrategy.GPSPRIO);
        exact.add(SchedStrategy.FCFS);
        exact.add(SchedStrategy.LCFS);
        exact.add(SchedStrategy.SIRO);
        exact.add(SchedStrategy.HOL);
        exact.add(SchedStrategy.SEPT);
        exact.add(SchedStrategy.LEPT);
        for (Map.Entry<jline.lang.nodes.Station, Map<jline.lang.JobClass, ProcessType>> e
                : sn.procid.entrySet()) {
            SchedStrategy sched = sn.sched.get(e.getKey());
            Map<jline.lang.JobClass, ProcessType> cmap = e.getValue();
            if (cmap == null) continue;
            for (ProcessType pt : cmap.values()) {
                if (pt != ProcessType.DISABLED && pt != ProcessType.EXP && !exact.contains(sched)) {
                    return false;
                }
                // A MAP/MMPP2 service at FCFS chains its draws through a memory phase (and, with c > 1, the landing
                // phase of each draw, Solver_ctmc_mapc), which the in-service phase multiset has no column for.
                if ((pt == ProcessType.MAP || pt == ProcessType.MMPP2) && sched == SchedStrategy.FCFS) {
                    return false;
                }
            }
        }
        return true;
    }

    /**
     * True: finite capacity regions are supported under both rules. DROP is
     * reproduced by censoring the refused transition; WAITQ parks the refused job
     * in a per-region FIFO carried explicitly by the NRM engine
     * (Solver_ssa_nrm.fcrReleaseCascade) and admits it head-of-line as capacity
     * frees. No region rule forces a serial fallback.
     */
    private static boolean fcrNrmOK(NetworkStruct sn) {
        // see _kb/06-solver-catalog.md for rationale
        return true;
    }

    /**
     * True when no global (Whittle) dependence is declared. The NRM builds one
     * propensity closure per reaction from the per-station population slice; a
     * global handle reads the whole population matrix, which that closure does
     * not receive. The serial engine carries the factor, so the model runs there.
     */
    private static boolean gdNrmOK(NetworkStruct sn) {
        return sn.gdscaling == null;
    }

    private static boolean cacheNrmOK(NetworkStruct sn) {
        // see _kb/06-solver-catalog.md for rationale
        return true;
    }
}
