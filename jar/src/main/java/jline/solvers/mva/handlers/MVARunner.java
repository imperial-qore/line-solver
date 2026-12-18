/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.mva.handlers;

import jline.api.sn.SnIsMm1kLoss;
import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.io.Ret;
import jline.lang.JobClass;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.GlobalConstants;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodeparam.CacheNodeParam;
import jline.lang.nodeparam.ForkNodeParam;
import jline.lang.nodes.Cache;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Source;
import jline.lang.processes.Exp;
import jline.solvers.AvgHandle;
import jline.solvers.Solver;
import jline.solvers.SolverOptions;
import jline.solvers.SolverResult;
import jline.solvers.SolverAvgHandles;
import jline.solvers.mva.MVAResult;
import jline.solvers.mva.SolverMVA;
import jline.lang.FeatureSet;
import jline.util.Maths;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.util.FastMath;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput;
import static jline.api.sn.SnGetResidTFromRespT.snGetResidTFromRespT;
import static jline.api.sn.SnHasPolling.snHasPolling;
import static jline.api.sn.SnHasSjn.snHasSjn;
import static jline.io.InputOutput.*;
import static jline.solvers.mva.analyzers.Solver_mva_analyzer.solver_mva_analyzer;
import static jline.solvers.mva.analyzers.Solver_mva_marie_analyzer.solver_mva_marie_analyzer;
import static jline.solvers.mva.analyzers.Solver_mva_cache_analyzer.solver_mva_cache_analyzer;
import static jline.solvers.mva.analyzers.Solver_mva_cacheqn_analyzer.solver_mva_cacheqn_analyzer;
import static jline.solvers.mva.analyzers.Solver_mva_retrieval_analyzer.solver_mva_retrieval_analyzer;
import static jline.solvers.mva.analyzers.Solver_mva_polling_analyzer.solver_mva_polling_analyzer;
import static jline.solvers.mva.analyzers.Solver_mva_qsys_analyzer.solver_mva_qsys_analyzer;
import static jline.solvers.mva.analyzers.Solver_mvald_analyzer.solver_mvald_analyzer;
import jline.solvers.mva.SolverMVAOIAnalyzer;
import jline.lang.ModelAdapter;
import static jline.lang.ModelAdapter.*;
import jline.solvers.fj.FJFixedPoint;
import static jline.util.Utils.isInf;

public class MVARunner {

    private final Network model;
    private final boolean enableChecks;
    protected NetworkStruct sn;
    protected SolverOptions options;
    protected MVAResult res;
    /**
     * MMT fork-join transformation carried in from (and handed back to) the owning
     * SolverMVA, so that it can be reused across outer iterations. Null means no
     * usable cache; see runAnalyzer for the validity test.
     */
    private Ret.FJApprox mmtCache;

    /**
     * Auxiliary-class arrival rates of the fork-join (MMT) fixed point, carried in
     * from (and handed back to) the owning SolverMVA so that an outer iteration
     * such as SolverLN resumes the fixed point instead of restarting it from
     * GlobalConstants.FineTol. Null means no retained iterate.
     */
    private Matrix fjForkLambda;

    public MVARunner(Network model, SolverOptions options, boolean enableChecks) {
        this(model, options, enableChecks, null, null);
    }

    public MVARunner(Network model, SolverOptions options, boolean enableChecks, Ret.FJApprox mmtCache) {
        this(model, options, enableChecks, mmtCache, null);
    }

    /** The MMT transformation this run built or reused, for the owning solver to keep. */
    public Ret.FJApprox getMmtCache() {
        return this.mmtCache;
    }

    /** The MMT fixed-point iterate this run ended on, for the owning solver to keep. */
    public Matrix getFjForkLambda() {
        return this.fjForkLambda;
    }

    public MVARunner(Network model, SolverOptions options, boolean enableChecks, Ret.FJApprox mmtCache,
                     Matrix fjForkLambda) {
        this.mmtCache = mmtCache;
        this.fjForkLambda = fjForkLambda;
        this.model = model;
        this.options = options;
        this.enableChecks = enableChecks;
        this.sn = this.model.getStruct(false);
        this.res = null;
    }

    /**
     * runAnalyzer() method from LINE.
     *
     * @param avgHandles - the average handles for the model
     * @return - the performance measures corresponding to the given network
     */
    public SolverResult runAnalyzer(SolverAvgHandles avgHandles) {
        long T0 = System.nanoTime();
        int iter = 0;

        // Case 'java' or 'jline.amva' can be ignored, so we can remove the switch
        this.sn = this.model.getStruct(false);

        if (this.enableChecks) {
            // see _kb/06-solver-catalog.md for rationale
            // One resolution rule, shared with SolverMVA.resolveMethod: gating on
            // a name the analyzer would not dispatch is how a supported model
            // gets refused.
            String gateMethod = SolverMVA.resolveMethodForModel(this.model, this.sn, this.options.method);
            // The struct form of the table, not the name-only one: the M/M/1/K
            // FiniteCapacity grant is judged on the model, and the dispatch below
            // claims that shape by shape rather than by name.
            FeatureSet gateSet = SolverMVA.methodFeatureSet(this.sn, gateMethod);
            FeatureSet usedSet = this.model.getUsedLangFeatures();
            String reason = FeatureSet.supportsReason(gateSet, usedSet);
            if (!reason.isEmpty()) {
                line_error(FeatureSet.refusalId(gateSet, usedSet, reason), mfilename(new Object() {
                }), "This model contains features not supported by the solver. " + reason);
                return null;
            }
        }
        // see _kb/06-solver-catalog.md for rationale
        Matrix rtOrig = this.sn.rt != null ? this.sn.rt.copy() : null;
        // see _kb/06-solver-catalog.md for rationale
        FJFixedPoint.FJState fjState = new FJFixedPoint.FJState(this.mmtCache, this.fjForkLambda);
        FJFixedPoint.FJOutcome fjOut = FJFixedPoint.run(this.model, this.sn, this.options, fjState,
                new FJFixedPoint.InnerSolve() {
                    @Override
                    public MVAResult solve(jline.lang.Network net, NetworkStruct snIn, SolverOptions opts) {
                        return MVARunner.this.dispatch(snIn, opts);
                    }
                }, T0);
        MVAResult ret = fjOut.ret;
        Matrix QN = fjOut.QN;
        iter += fjOut.iter;
        this.sn = fjOut.sn;
        this.mmtCache = fjOut.state.mmtCache;
        this.fjForkLambda = fjOut.state.fjForkLambda;
        this.sn = this.model.getStruct(true);

        // see _kb/06-solver-catalog.md for rationale
        for (int ind = 0; ind < this.sn.nnodes; ind++) {
            if (this.sn.nodetype.get(ind) == NodeType.Cache) {
                Cache cacheNode = (Cache) this.model.getNodes().get(ind);
                CacheNodeParam cacheParam = (CacheNodeParam) this.sn.nodeparam.get(cacheNode);
                if (cacheParam != null) {
                    Matrix hitProb = cacheNode.getHitRatio();
                    Matrix missProb = cacheNode.getMissRatio();
                    Matrix delayedProb = cacheNode.getDelayedHitRatio();
                    Matrix hitProbList = cacheNode.getHitRatioByList();
                    if (hitProb != null && !hitProb.isEmpty()) {
                        cacheParam.actualhitprob = hitProb;
                    }
                    if (missProb != null && !missProb.isEmpty()) {
                        cacheParam.actualmissprob = missProb;
                    }
                    if (delayedProb != null && !delayedProb.isEmpty()) {
                        cacheParam.actualdelayedhitprob = delayedProb;
                    }
                    if (hitProbList != null && !hitProbList.isEmpty()) {
                        cacheParam.actualhitproblist = hitProbList;
                    }
                }
            }
        }

        // Compute average arrival rate at steady-state
        AvgHandle T = avgHandles.getAvgTputHandles();
        Matrix rtRefreshed = sn.rt;
        if (rtOrig != null) {
            sn.rt = rtOrig;
        }
        Matrix AN = snGetArvRFromTput(sn, ret.TN, T);
        // The OPEN retrieval analyzers book every fetch to the read-class column, which sn.rt does not route, so they
        // return the fetch arrival rates from their own traffic equations; use those (Python solver_mva / solver_nc).
        if (jline.solvers.nc.SolverNC.hasRetrievalCache(sn) && sn.nodetype.contains(NodeType.Source)
                && ret.AN != null && !ret.AN.isEmpty()) {
            AN = ret.AN;
        }
        if (rtRefreshed != null) {
            sn.rt = rtRefreshed;
        }

        AvgHandle W = avgHandles.getAvgResidTHandles();
        Matrix WN;
        if (ret.RN != null && !ret.RN.isEmpty()) {
            WN = snGetResidTFromRespT(sn, ret.RN, W);
        } else {
            // Handle case where RN is null or empty by creating a zero matrix
            WN = new Matrix(sn.nstations, sn.nclasses);
        }

        this.res = new MVAResult();
        this.res.method = ret.method;
        this.res.QN = ret.QN; //
        this.res.RN = ret.RN; //
        this.res.XN = ret.XN;
        this.res.UN = ret.UN; //
        this.res.TN = ret.TN; //
        this.res.CN = ret.CN;
        this.res.AN = AN;
        this.res.WN = WN;
        this.res.runtime = (System.nanoTime() - T0) / 1000000000.0;
        this.res.iter = iter;
        this.res.logNormConstAggr = ret.logNormConstAggr;
        // The runner rebuilds the result rather than forwarding the analyzer's, so
        // a field it does not copy is silently lost. The convergence flag is the
        // one signal the iteration count cannot replace on the load-dependent
        // route, where the count aggregates the nested sweeps and saturates the
        // budget on a solve whose outer residual is exactly zero.
        this.res.converged = ret.converged;
        this.res.fj = fjOut.fj; // fork-join section metrics, see NetworkSolver.getAvgFJ
        this.res.TardN = ret.TardN;       // exact priority-queue tardiness, see NetworkSolver.getAvgTard
        this.res.SysTardN = ret.SysTardN;
        // No elapsed-time flag here: SolverMVA.runAnalyzer sets timedOut from the
        // tripped latch of its budget frame (a checkpoint that actually stopped a
        // loop), so a run that finished and then overran is not mislabelled.

        return this.res;
    }

    /**
     * Check if the node types match exactly the expected types (order independent)
     */
    private boolean checkNodeTypes(List<NodeType> nodeTypes, NodeType... expectedTypes) {
        if (nodeTypes.size() != expectedTypes.length) {
            return false;
        }
        
        // Count occurrences of each node type
        Map<NodeType, Integer> actualCounts = new HashMap<>();
        Map<NodeType, Integer> expectedCounts = new HashMap<>();
        
        for (NodeType type : nodeTypes) {
            actualCounts.put(type, actualCounts.getOrDefault(type, 0) + 1);
        }
        
        for (NodeType type : expectedTypes) {
            expectedCounts.put(type, expectedCounts.getOrDefault(type, 0) + 1);
        }

        return actualCounts.equals(expectedCounts);
    }

    /**
     * True if the (Source-Queue-Sink) model is a single-server DPS queue with
     * Poisson (ca=1) arrivals and exponential (cs=1) service for every class,
     * so the numerically-exact M/M/1-DPS solver applies.
     */
    private boolean snIsDpsQsys(NetworkStruct sn) {
        int source_ist = -1;
        int queue_ist = -1;
        for (int i = 0; i < sn.nodetype.size(); i++) {
            if (sn.nodetype.get(i) == NodeType.Source) {
                source_ist = (int) sn.nodeToStation.get(i);
            } else if (sn.nodetype.get(i) == NodeType.Queue) {
                queue_ist = (int) sn.nodeToStation.get(i);
            }
        }
        if (source_ist < 0 || queue_ist < 0) {
            return false;
        }
        if (sn.sched.get(sn.stations.get(queue_ist)) != SchedStrategy.DPS) {
            return false;
        }
        double s = sn.nservers.get(queue_ist);
        if (Double.isInfinite(s) || (int) s != 1) {
            return false;
        }
        for (int r = 0; r < sn.nclasses; r++) {
            double scvA = sn.scv.get(source_ist, r);
            if (Double.isFinite(scvA) && Math.abs(scvA - 1.0) > 1e-6) {
                return false;
            }
            double scvS = sn.scv.get(queue_ist, r);
            if (Double.isFinite(scvS) && Math.abs(scvS - 1.0) > 1e-6) {
                return false;
            }
        }
        return true;
    }

    /**
     * The queue's size-based discipline, or null when it has none.
     *
     * <p>SRPT, PSJF, FB, LRPT and SETF are served by the Wierman and
     * Harchol-Balter response times; the generic AMVA path carries no
     * size-based term at all.
     */
    private SchedStrategy sizeBasedSched(NetworkStruct sn) {
        for (int i = 0; i < sn.nodetype.size(); i++) {
            if (sn.nodetype.get(i) != NodeType.Queue) {
                continue;
            }
            int ist = (int) sn.nodeToStation.get(i);
            if (ist < 0) {
                continue;
            }
            SchedStrategy sched = sn.sched.get(sn.stations.get(ist));
            if (jline.solvers.mva.analyzers.Solver_mva_qsys_sizebased_analyzer
                    .isSizeBasedPolicy(sched)) {
                return sched;
            }
        }
        return null;
    }

    /**
     * The method names Solver_mva_qsys_analyzer has an arm for.
     *
     * ONE PREDICATE FOR THE INTERCEPTION AND THE RUN. The Source-Queue-Sink shape is
     * claimed by that analyzer, which answers this FIXED list of closed forms and
     * refuses every other name. The general network methods listValidMethods offers
     * on an open model (mva, amva, sum, esum, lin, gflin, egflin, qli, fli, qd,
     * qdlin, qna) are NETWORK methods, and the general branch solves a one-queue
     * network exactly as it solves a larger one, so the interception stands aside
     * for them rather than claiming a model it cannot answer.
     *
     * Mirrors qsys_serves_method.m and detail::qsys_serves_method in
     * cpp/include/line/solvers/mva/mva_dispatch.h.
     */
    private static final Set<String> QSYS_SERVED_METHODS =
            new HashSet<String>(Arrays.asList("default", "exact", "erlanga", "mgisrgi",
                    "gigk.diffusion", "mm1", "mmk", "mg1", "mgi1", "gigk",
                    "gigk.kingman_approx", "gigk.whitt", "gig1", "gig1.allen", "gig1.kingman",
                    "gig1.heyman", "gig1.kobayashi", "gig1.klb", "gig1.marchal", "gig1.gelenbe",
                    "gig1.kimura", "gig1.extremal", "qed", "rqna", "rqt", "gm1", "gim1", "gimc"));

    public static boolean qsysServesMethod(String method) {
        return method != null && QSYS_SERVED_METHODS.contains(method);
    }

    /**
     * Whether any station declares a service rate that is a LATTICE rather than
     * a number: lldscaling (per population), cdscaling (per class occupancy) or
     * jdscaling (per occupancy row). Every single-station closed form below
     * reads mu = rates.get(queue_ist), one number, so such a model is not one of
     * theirs. SolverMVA.methodFeatureSet refuses the qsys-only names on it and
     * the interception below stands aside under "default" and "exact".
     */
    private static boolean hasStateDependentRates(NetworkStruct sn) {
        return (sn.lldscaling != null && !sn.lldscaling.isEmpty())
                || (sn.cdscaling != null && !sn.cdscaling.isEmpty())
                || (sn.jdscaling != null && !sn.jdscaling.isEmpty());
    }

    /**
     * True if the (Source-Queue-Sink) model is a single-server HOL priority
     * queue with Poisson (ca=1) arrivals for every class, so the exact
     * non-preemptive Cobham formula applies.
     */
    private boolean snIsHolQsys(NetworkStruct sn) {
        int source_ist = -1;
        int queue_ist = -1;
        for (int i = 0; i < sn.nodetype.size(); i++) {
            if (sn.nodetype.get(i) == NodeType.Source) {
                source_ist = (int) sn.nodeToStation.get(i);
            } else if (sn.nodetype.get(i) == NodeType.Queue) {
                queue_ist = (int) sn.nodeToStation.get(i);
            }
        }
        if (source_ist < 0 || queue_ist < 0) {
            return false;
        }
        if (sn.sched.get(sn.stations.get(queue_ist)) != SchedStrategy.HOL) {
            return false;
        }
        double s = sn.nservers.get(queue_ist);
        if (Double.isInfinite(s) || (int) s != 1) {
            return false;
        }
        for (int r = 0; r < sn.nclasses; r++) {
            double scv = sn.scv.get(source_ist, r);
            if (Double.isFinite(scv) && Math.abs(scv - 1.0) > 1e-6) {
                return false;
            }
        }
        return true;
    }


    /**
     * One inner solve of the MVA analyzer dispatch: pick the analyzer that fits
     * SN and return its metrics. This is the callback that
     * {@link FJFixedPoint} drives on each pass of the fork-join fixed point; on
     * a model without forks it runs exactly once.
     *
     * @param snIn the struct to solve, the transformed one under a fork-join model
     * @param opts the solver options
     * @return the metrics of that solve
     */
    private MVAResult dispatch(NetworkStruct snIn, SolverOptions opts) {
        this.sn = snIn;
        MVAResult ret = new MVAResult();

            // OI/PAS are exactly solvable via the order-independent analyzer below,
            // and a single-station open system never runs the MVA recursion: it goes
            // to a queueing-system formula (M/G/1 PK, M/M/k, Cobham, matrix-geometric,
            // ...) that holds outside product form. Both are exempt from the guard.
            boolean hasOIorPAS = false;
            for (int i = 0; i < this.sn.nstations; i++) {
                SchedStrategy s = this.sn.sched.get(this.sn.stations.get(i));
                if (s == SchedStrategy.OI || s == SchedStrategy.PAS) { hasOIorPAS = true; break; }
            }
            boolean isQsys = this.sn.nclosedjobs == 0 && this.sn.nodetype.size() == 3
                    && (checkNodeTypes(this.sn.nodetype, NodeType.Source, NodeType.Queue, NodeType.Sink)
                        || checkNodeTypes(this.sn.nodetype, NodeType.Source, NodeType.Cache, NodeType.Sink));
            // the closed Delay + FCFS Queue cycle has finite-source closed forms
            // (M/G/1/K/K, D/D/c/K/K) that hold outside product form too
            boolean isFiniteSource = !jline.solvers.mva.SolverMVA.finiteSourceVariant(this.sn, this.options.method).isEmpty();
            if (this.options.method.equals("exact") && !this.model.hasProductFormSolution() && !hasOIorPAS && !isQsys && !isFiniteSource) {
                line_error(mfilename(new Object() {
                }), "The exact method requires the model to have a product-form solution. This model does not have one.");
            }
            if (this.options.method.equals("mva") && !this.model.hasProductFormSolution() && !isQsys) {
                line_warning(mfilename(new Object() {
                }), "The exact method requires the model to have a product-form solution. This model does not have one. SolverMVA will return an approximation generated by an exact MVA algorithm.");
            }
            String method = this.options.method;
            line_debug(this.options.verbose, String.format("MVA analyzer starting: method=%s, nclasses=%d, nclosed=%d, nnodes=%d",
                method, this.sn.nclasses, this.sn.nclosedjobs, this.sn.nnodes));

            boolean hasSjnStation = snHasSjn(this.sn);
            boolean hasOpenClass = false;
            for (int r = 0; r < this.sn.njobs.length(); r++) {
                if (Double.isInfinite(this.sn.njobs.get(r))) { hasOpenClass = true; break; }
            }
            if (hasSjnStation && hasOpenClass) {
                // open: only the M/G/1 non-preemptive SJF queue (Qsys_mg1_sjf); without
                // the rejection the generic AMVA path would silently solve the station
                // as if it were size-blind, which is not what SJF means
                String sjnReason = jline.solvers.mva.SolverMVA.sjnOpenReason(this.sn);
                if (!sjnReason.isEmpty()) {
                    line_error(mfilename(new Object() {
                    }), sjnReason);
                }
            }
            // an OPEN SJF station is the M/G/1 non-preemptive SJF queue admitted above
            // on the Source-Queue-Sink shape: the size-based analyzer answers it with
            // Qsys_mg1_sjf (Phipps 1956)
            boolean openSjf = hasSjnStation && this.sn.nclosedjobs == 0;
            if (openSjf) {
                hasSjnStation = false;
            }

            // A POLLING station is served by the polling analyzer alone; a model it
            // cannot take is refused by name rather than reaching the AMVA core,
            // which has no polling arm and leaves the station's wait at zero.
            String pollReason = jline.solvers.mva.analyzers.Solver_mva_polling_analyzer
                    .pollingReason(this.sn, method);
            if (!pollReason.isEmpty()) {
                throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Structure"), pollReason);
            }
            // LCFS and the size-based family are each served by one arm on one
            // shape; anywhere else the station reached the AMVA core with a zero
            // wait (MATLAB SolverMVA.supportsLcfs / supportsSizeBased).
            String lcfsReason = jline.solvers.mva.SolverMVA.lcfsReason(this.sn, method);
            if (!lcfsReason.isEmpty()) {
                throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Structure"), lcfsReason);
            }
            String sizeBasedReason = jline.solvers.mva.SolverMVA.sizeBasedReason(this.sn, method);
            if (!sizeBasedReason.isEmpty()) {
                throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Structure"), sizeBasedReason);
            }
            // A station with breakdowns is served by the M/G/1 breakdown closed
            // form of the qsys analyzer alone (MATLAB SolverMVA.supportsBreakdown).
            String bdReason = jline.solvers.mva.SolverMVA.breakdownReason(this.sn, method);
            if (!bdReason.isEmpty()) {
                throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Structure"), bdReason);
            }

            if (hasSjnStation) {
                // closed models with shortest-job-next stations go to the Kant recursion
                line_debug(this.options.verbose, "Detected closed model with SJN scheduling, calling solver_mva_sjn_analyzer");
                ret = jline.solvers.mva.analyzers.Solver_mva_sjn_analyzer.solver_mva_sjn_analyzer(this.sn, this.options.copy());
            } else if (hasOIorPAS) {
                // Order-independent queueing network, dispatched right after SJN
                // and ahead of the single-station closed forms, as MATLAB
                // mvaDispatch does: those read only the single-job rate mu([r])
                // of an OI station. SolverMVA.orderIndependentReason is the
                // predicate supportsModelMethod asks too.
                String oiReason = jline.solvers.mva.SolverMVA.orderIndependentReason(this.sn, method);
                if (!oiReason.isEmpty()) {
                    throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Structure"), oiReason);
                }
                if (!hasOpenClass) {
                    line_debug(this.options.verbose, "Detected order-independent network, routing to SolverMVAOIAnalyzer");
                    SolverMVAOIAnalyzer analyzer = new SolverMVAOIAnalyzer(this.sn, this.options);
                    SolverMVAOIAnalyzer.AnalysisResults results = analyzer.analyze();
                    ret = new MVAResult();
                    ret.QN = new Matrix(results.QN);
                    ret.UN = new Matrix(results.UN);
                    ret.RN = new Matrix(results.RN);
                    ret.TN = new Matrix(results.TN);
                    ret.CN = new Matrix(results.CN);
                    ret.XN = new Matrix(results.XN);
                    ret.runtime = results.runtime;
                    ret.iter = results.iter;
                    ret.method = results.method;
                } else {
                    // open network: station-by-station product form (Pfqn_oi_open),
                    // the same analysis SolverNC runs; there is no population
                    // recursion to carry
                    line_debug(this.options.verbose, "Detected open order-independent network, routing to Solver_oi_open_analyzer");
                    jline.solvers.nc.SolverNC.SolverNCReturn oiRet =
                            jline.solvers.nc.handlers.Solver_oi_open_analyzer.solver_oi_open_analyzer(this.sn, this.options);
                    ret = new MVAResult();
                    ret.QN = oiRet.Q;
                    ret.UN = oiRet.U;
                    ret.RN = oiRet.R;
                    ret.TN = oiRet.T;
                    ret.CN = oiRet.STeff;
                    ret.XN = oiRet.X;
                    ret.logNormConstAggr = oiRet.lG;
                    ret.runtime = oiRet.runtime;
                    ret.iter = oiRet.it;
                    ret.method = oiRet.method;
                }
            } else if (this.sn.nclosedjobs == 0 && this.sn.nodetype.size() == 3
                    && checkNodeTypes(this.sn.nodetype, NodeType.Source, NodeType.Queue, NodeType.Sink)
                    && (openSjf || sizeBasedSched(this.sn) != null)) {
                // Open system with size-based scheduling (SRPT, PSJF, FB, LRPT, SETF):
                // the generic AMVA path has no size-based term and would solve the
                // station size-blind; see _kb/06-solver-catalog.md
                SchedStrategy sbs = openSjf ? SchedStrategy.SJF : sizeBasedSched(this.sn);
                line_debug(this.options.verbose, "Detected size-based scheduling (" + sbs
                        + "), calling solver_mva_qsys_sizebased_analyzer");
                ret = jline.solvers.mva.analyzers.Solver_mva_qsys_sizebased_analyzer
                        .solver_mva_qsys_sizebased_analyzer(this.sn, this.options.copy(), sbs);
            } else if (this.sn.nclasses == 1 && this.sn.nclosedjobs == 0 && this.sn.nodetype.size() == 3 && checkNodeTypes(this.sn.nodetype, NodeType.Source, NodeType.Queue, NodeType.Sink) && ((qsysServesMethod(method) && !hasStateDependentRates(this.sn)) || SnIsMm1kLoss.snIsMm1kLoss(this.sn))) {
                // Single-class open queueing system.
                //
                // AND ONLY FOR A STATION WHOSE RATE IS A CONSTANT. Every closed
                // form here reads mu = rates.get(queue_ist), one number, so a
                // station declaring lldscaling, cdscaling or jdscaling would be
                // answered with the UNSCALED queue. Standing aside sends it to
                // Solver_mvald_analyzer below, which carries all three lattices.
                //
                // CLAIMED ONLY FOR THE NAMES THE ANALYZER ANSWERS,
                // qsysServesMethod. Anything else -- 'qna', 'mva', 'amva', the
                // linearizers, the qd family, sum/esum -- falls through to the
                // network branches below and is solved there, as it is on every
                // larger open network. 'rqna' and 'rqt' are served
                // here: the analyzer answers them with single-queue robust formulas
                // of their own.
                //
                // THE M/M/1/K LOSS SHAPE IS THE EXCEPTION and is claimed whatever
                // the name. Its branch is chosen by the SHAPE and not by the
                // method, and finiteCapacityReason exempts exactly this shape for
                // every method but "exact", so the two have to agree on which
                // models come here.
                line_debug(this.options.verbose, "Detected open queueing system (Source-Queue-Sink), calling solver_mva_qsys_analyzer");
                ret = solver_mva_qsys_analyzer(this.sn, this.options.copy());
            } else if (this.sn.nclasses > 1 && this.sn.nclosedjobs == 0 && this.sn.nodetype.size() == 3 && checkNodeTypes(this.sn.nodetype, NodeType.Source, NodeType.Queue, NodeType.Sink) && snHasPolling(this.sn)) {
                // Multi-class open polling system
                line_debug(this.options.verbose, "Detected multi-class polling system (Source-Queue-Sink with POLLING scheduling), calling solver_mva_polling_analyzer");
                ret = solver_mva_polling_analyzer(this.sn, this.options.copy());
            } else if (isFiniteSource) {
                line_debug(this.options.verbose, "Closed Delay + FCFS Queue cycle, calling solver_mva_finite_source_analyzer");
                ret = jline.solvers.mva.analyzers.Solver_mva_finite_source_analyzer.solver_mva_finite_source_analyzer(this.sn, this.options.copy());
            } else if (!jline.solvers.mva.SolverMVA.qsysPrioVariant(this.sn).isEmpty()) {
                // Multiclass open priority queue with Poisson sources: exact Cobham
                // formula for HOL M/G/1 ('mg1.prio'), preemptive-resume M/G/1
                // ('mg1.prio.pr') and HOL M/M/c with a common rate ('mmc.prio');
                // the AMVA path applies the shadow-server approximation.
                line_debug(this.options.verbose, "Detected multi-class priority queue (Source-Queue-Sink), calling solver_mva_qsys_prio_analyzer");
                ret = jline.solvers.mva.analyzers.Solver_mva_qsys_analyzer.solver_mva_qsys_prio_analyzer(this.sn, this.options.copy());
            } else if (this.sn.nclasses > 1 && this.sn.nclasses <= 3 && this.sn.nclosedjobs == 0 && this.sn.nodetype.size() == 3 && checkNodeTypes(this.sn.nodetype, NodeType.Source, NodeType.Queue, NodeType.Sink) && !hasStateDependentRates(this.sn) && snIsDpsQsys(this.sn)) {
                // see _kb/06-solver-catalog.md for rationale
                line_debug(this.options.verbose, "Detected multi-class M/M/1-DPS queue (Source-Queue-Sink), calling solver_mva_qsys_dps_analyzer");
                ret = jline.solvers.mva.analyzers.Solver_mva_qsys_analyzer.solver_mva_qsys_dps_analyzer(this.sn, this.options.copy());
            } else if (jline.solvers.nc.SolverNC.hasRetrievalCache(this.sn)) {
                // Delayed-hit cache with a retrieval system: open (Source) -> FPI
                // analyzer; closed integrated -> da_cacheqn_retrieval driver.
                boolean hasSource = false;
                for (int i = 0; i < this.sn.nodetype.size(); i++) if (this.sn.nodetype.get(i) == NodeType.Source) { hasSource = true; break; }
                if (hasSource) {
                    line_debug(this.options.verbose, "Detected open delayed-hit retrieval cache, calling solver_mva_retrieval_analyzer");
                    ret = solver_mva_retrieval_analyzer(this.sn, this.options.copy());
                } else {
                    line_debug(this.options.verbose, "Detected closed integrated delayed-hit retrieval cache, calling solver_mva_cacheqn_retrieval_analyzer");
                    ret = jline.solvers.mva.analyzers.Solver_mva_cacheqn_retrieval_analyzer.solver_mva_cacheqn_retrieval_analyzer(this.sn, this.options.copy());
                }
                // the analyzers set the Cache results: rebuild the struct so its hit/miss routing reads them (MATLAB mvaDispatch)
                this.model.refreshStruct(true);
            } else if (this.sn.nclosedjobs == 0 && this.sn.nodetype.size() == 3 && checkNodeTypes(this.sn.nodetype, NodeType.Source, NodeType.Cache, NodeType.Sink)) {
                // Non-rentrant cache
                // Random initialisation
                for (int ind = 0; ind < this.sn.nnodes; ind++) {
                    if (this.sn.nodetype.get(ind) == NodeType.Cache) {
                        Cache cacheNode = (Cache) this.model.getNodes().get(ind);
                        Matrix prob = new Matrix(cacheNode.getHitClass());
                        for (int i = 0; i < prob.getNumRows(); i++) {
                            for (int j = 0; j < prob.getNumCols(); j++) {
                                if (prob.get(i, j) > 0) {
                                    prob.set(i, j, 0.5);
                                }
                            }
                        }
                        cacheNode.setResultHitProb(prob);
                        Matrix missProb = new Matrix(prob.getNumRows(), prob.getNumCols());
                        for (int i = 0; i < prob.getNumRows(); i++) {
                            for (int j = 0; j < prob.getNumCols(); j++) {
                                missProb.set(i, j, 1 - prob.get(i, j));
                            }
                        }
                        cacheNode.setResultMissProb(missProb);
                    }
                }
                this.model.refreshChains(true);
                // Start iteration
                line_debug(this.options.verbose, "Detected cache system (Source-Cache-Sink), calling solver_mva_cache_analyzer");
                ret = solver_mva_cache_analyzer(this.sn, this.options.copy());

                for (int ind = 0; ind < this.sn.nnodes; ind++) {
                    if (this.sn.nodetype.get(ind) == NodeType.Cache) {
                        Cache cacheNode = (Cache) this.model.getNodes().get(ind);
                        Matrix hitClass = cacheNode.getHitClass();
                        Matrix missClass = cacheNode.getMissClass();
                        Matrix hitProb = new Matrix(1, hitClass.length());
                        for (int k = 0; k < hitClass.length(); k++) {
                            int chain_k = 0;
                            for (; chain_k < this.sn.chains.getNumRows(); chain_k++) {
                                if (this.sn.chains.get(chain_k, k) > 0)
                                    break;
                            }
                            Matrix inchain = new Matrix(1, this.sn.chains.getNumCols());
                            for (int i = 0; i < inchain.getNumCols(); i++) {
                                inchain.set(0, i, this.sn.chains.get(chain_k, i) > 0 ? 1 : 0);
                            }
                            int h = (int) hitClass.get(k);
                            int m = (int) missClass.get(k);
                            if (h > -1 && m > -1) {
                                double sumXN = 0;
                                for (int i = 0; i < inchain.getNumCols(); i++) {
                                    if (inchain.get(i) > 0 && !Double.isNaN(ret.XN.get(i))) {
                                        sumXN += ret.XN.get(i);
                                    }
                                }
                                hitProb.set(k, ret.XN.get(h) / sumXN);
                            }
                        }
                        Matrix missProb = new Matrix(1, hitClass.length());
                        for (int i = 0; i < hitClass.length(); i++) {
                            missProb.set(i, 1 - hitProb.get(i));
                        }
                        cacheNode.setResultHitProb(hitProb);
                        cacheNode.setResultMissProb(missProb);
                    }
                }
                this.model.refreshStruct(true);
            } else {
                // see _kb/06-solver-catalog.md for rationale
                int noi_idx = -1;
                boolean closedNet = true;
                for (int r = 0; r < this.sn.nclasses; r++) {
                    if (Double.isInfinite(this.sn.njobs.get(0, r))) { closedNet = false; break; }
                }
                if (closedNet && this.sn.nodeparam != null) {
                    for (int i = 0; i < this.sn.nstations; i++) {
                        jline.lang.nodes.Station st = this.sn.stations.get(i);
                        jline.lang.constant.SchedStrategy s = this.sn.sched.get(st);
                        if (s != jline.lang.constant.SchedStrategy.PAS
                                && s != jline.lang.constant.SchedStrategy.OI) {
                            continue;
                        }
                        Object param = this.sn.nodeparam.get(st);
                        if (!(param instanceof jline.lang.nodeparam.QueueNodeParam)) {
                            continue;
                        }
                        jline.lang.nodeparam.QueueNodeParam qp = (jline.lang.nodeparam.QueueNodeParam) param;
                        if (qp.svcRateFun == null || qp.swapGraph == null) {
                            continue;
                        }
                        if (qp.swapGraph.isEmpty() || qp.swapGraph.elementMaxAbs() == 0) {
                            noi_idx = i;
                            break;
                        }
                    }
                }

                boolean cachePresent = false;
                for (NodeType t : this.sn.nodetype) {
                    if (t == NodeType.Cache) {
                        cachePresent = true;
                        break;
                    }
                }

                // An OI/PAS station is admissible only when every other station is
                // product-form, which is exactly the NC-oi gate.
                boolean hasOIStation = false;
                for (int i = 0; i < this.sn.nstations; i++) {
                    jline.lang.constant.SchedStrategy s = this.sn.sched.get(this.sn.stations.get(i));
                    if (s == jline.lang.constant.SchedStrategy.PAS
                            || s == jline.lang.constant.SchedStrategy.OI) {
                        hasOIStation = true;
                        break;
                    }
                }
                boolean oiMethod = "exact".equals(method) || "default".equals(method);
                boolean oiExact = noi_idx >= 0 && oiMethod
                        && jline.solvers.nc.handlers.Solver_nc_oi.nc_is_oi_model(this.sn);

                if (oiExact) {
                    // Order-independent queueing network
                    line_debug(this.options.verbose, "Detected order-independent network, routing to SolverMVAOIAnalyzer");
                    SolverMVAOIAnalyzer analyzer = new SolverMVAOIAnalyzer(this.sn, this.options);
                    SolverMVAOIAnalyzer.AnalysisResults results = analyzer.analyze();
                    ret = new MVAResult();
                    ret.QN = new Matrix(results.QN);
                    ret.UN = new Matrix(results.UN);
                    ret.RN = new Matrix(results.RN);
                    ret.TN = new Matrix(results.TN);
                    ret.CN = new Matrix(results.CN);
                    ret.XN = new Matrix(results.XN);
                    ret.runtime = results.runtime;
                    ret.iter = results.iter;
                    ret.method = results.method;
                } else if (hasOIStation) {
                    // An OI/PAS station carries a rank-rate function mu(n) of the whole
                    // per-class occupancy. The AMVA iteration only ever sees sn.rates
                    // (the single-job rates), so it cannot represent such a station and
                    // would silently return a zero queue-length there. MVA therefore
                    // supports OI/PAS stations only via the exact path above.
                    throw new RuntimeException(String.format(
                            "SolverMVA supports order-independent (OI) and pass-and-swap (PAS) stations only%n"
                            + "through its exact order-independent analyzer, which requires method 'default'%n"
                            + "or 'exact' (got '%s'), an empty/zero swap graph at every OI/PAS station, a closed%n"
                            + "model, and every other station to be product-form (INF, PS, LCFS-PR, SIRO, or%n"
                            + "class-independent-rate FCFS). Use SolverCTMC or SolverLDES for this model.", method));
                } else if (cachePresent) {
                    // Integrated Cache Queueing
                    line_debug(this.options.verbose, "Detected cache+queueing network, calling solver_mva_cacheqn_analyzer");
                    ret = solver_mva_cacheqn_analyzer(this.sn, this.options.copy());
                    for (int ind = 0; ind < this.sn.nnodes; ind++) {
                        if (this.sn.nodetype.get(ind) == NodeType.Cache) {
                            Cache cache = (Cache) this.model.getNodes().get(ind);
                            cache.setResultHitProb(Matrix.extractRows(ret.hitProb, ind, ind + 1, null));
                            cache.setResultMissProb(Matrix.extractRows(ret.missProb, ind, ind + 1, null));
                            if (ret.cacheItemProb != null && ret.cacheItemProb.containsKey(ind)) {
                                cache.setResultItemProb(ret.cacheItemProb.get(ind));
                            }
                        }
                    }
                    this.model.refreshStruct(true);
                } else {
                    // Ordinary queueing network
                    switch (method) {
                        case "marie":
                        case "amva.marie":
                            line_debug(this.options.verbose, "Using Marie aggregation-decomposition analyzer");
                            ret = solver_mva_marie_analyzer(this.sn, this.options.copy());
                            break;
                        case "aba.upper":
                        case "aba.lower":
                        case "bjb.upper":
                        case "bjb.lower":
                        case "pb.upper":
                        case "pb.lower":
                        case "gb.upper":
                        case "gb.lower":
                        case "sb.upper":
                        case "sb.lower":
                        case "harel.lower":
                        case "harel.upper":
                        case "mw.upper":
                        case "mw.lower":
                            // Bounds are served by the dedicated SolverBA solver,
                            // as in MATLAB. Redirect rather than silently answer.
                            throw new LineUnsupportedException(ErrorId.unsupported("Method"), "Bound method '" + method + "' is served by SolverBA, "
                                    + "not SolverMVA. Use SolverBA(model, \"method\", \"" + method + "\").");
                        default: // this is the main solution block for standard queueing networks
                            if ((this.sn.lldscaling != null && !this.sn.lldscaling.isEmpty()) ||
                                    (this.sn.cdscaling != null && !this.sn.cdscaling.isEmpty()) ||
                                    (this.sn.jdscaling != null && !this.sn.jdscaling.isEmpty())) {
                                line_debug(this.options.verbose, "Detected load-/class-/joint-dependent scaling, calling solver_mvald_analyzer");
                                ret = solver_mvald_analyzer(this.sn, this.options.copy());
                            } else {
                                // see _kb/06-solver-catalog.md for rationale
                                SolverOptions subopts = this.options.copy();
                                if (this.model.hasFork() && "default".equals(subopts.method)) {
                                    subopts.method = "amva";
                                }
                                line_debug(this.options.verbose, "Using standard MVA method, calling solver_mva_analyzer");
                                ret = solver_mva_analyzer(this.sn, subopts);
                            }
                    }
                }
            }
        return ret;
    }
}
