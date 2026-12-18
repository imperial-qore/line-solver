/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers;

import static jline.GlobalConstants.Inf;

import jline.GlobalConstants;
import jline.VerboseLevel;
import jline.io.Ret;
import jline.io.Ret.DistributionResult;
import jline.io.Ret.ProbabilityResult;
import jline.io.Ret.SampleResult;
import jline.lang.FeatureSet;
import jline.lang.Model;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.constant.SolverType;
import jline.api.sim.SimFdEmcfd;
import jline.api.sn.SnJoinDroprate;
import jline.api.sn.SnJoinQuorum;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodeparam.CacheNodeParam;
import jline.lang.JobClass;
import jline.lang.processes.Distribution;
import jline.api.fj.FJ_tail_forktail;
import jline.api.fj.FJ_tail_ordstat;
import jline.io.MAPQN2RENV;
import jline.solvers.env.SolverENV;
import jline.io.LineCitations;
import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineNumericalException;
import jline.io.LineUnsupportedException;
import jline.lang.processes.DistributionScaling;
import jline.lang.nodes.Cache;
import jline.lang.nodes.Node;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.nodes.Station;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.ldes.SolverLDES;
import jline.solvers.fluid.SolverFluid;
import jline.solvers.wrappers.jmt.SolverJMT;
import jline.solvers.mam.SolverMAM;
import jline.solvers.mva.SolverMVA;
import jline.solvers.nc.SolverNC;
import jline.solvers.ssa.SolverSSA;
import jline.util.matrix.MatrixCell;
import jline.util.matrix.Matrix;

import javax.xml.parsers.ParserConfigurationException;
import java.io.IOException;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;

import static jline.api.pfqn.Pfqn_respt_ps_moments.pfqn_respt_ps_moments;
import static jline.api.qsys.Qsys_mm1_ps.qsys_mm1_ps;
import jline.api.qsys.QsysMm1PsResult;
import static jline.api.pfqn.sens.Pfqn_sens.pfqn_sens;
import static jline.api.pfqn.sens.Pfqn_sens_linearizer.pfqn_sens_linearizer;
import jline.api.pfqn.sens.Pfqn_sens_mom;
import jline.api.pfqn.sens.Pfqn_sens_momldmx;
import static jline.api.pfqn.sens.Pfqn_sens_mom.pfqn_sens_mom;
import static jline.api.pfqn.sens.Pfqn_sens_mva.pfqn_sens_mva;
import jline.api.pfqn.mva.Pfqn_momlin;
import static jline.api.pfqn.sens.Pfqn_sens_mvaldmx.pfqn_sens_mvaldmx;
import static jline.api.pfqn.sens.Pfqn_sens_respt.pfqn_sens_respt;
import static jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput;
import static jline.api.sn.SnGetProductFormParams.snGetProductFormParams;
import static jline.api.sn.SnHasProductForm.snHasProductForm;
import java.lang.reflect.Constructor;
import static jline.api.sn.SnGetDemandsChain.snGetDemandsChain;
import static jline.api.sn.SnGetNodeArvRFromTput.snGetNodeArvRFromTput;
import static jline.api.sn.SnGetNodeTputFromTput.snGetNodeTputFromTput;
import static jline.api.sn.SnGetResidTFromRespT.snGetResidTFromRespT;
import static jline.io.InputOutput.*;
import static jline.util.Utils.isInf;

/**
 * Abstract base class for solvers applicable to queueing network models.
 * <p>
 * Provides the core functionality for analyzing queueing networks using various
 * solution algorithms. It manages performance metrics computation including queue lengths,
 * utilizations, response times, throughputs, and arrival rates at both steady-state and
 * transient conditions.
 * <p>
 * The solver operates on {@link Network} models and produces results through various
 * table formats for different levels of aggregation (station-level, node-level, chain-level).
 *
 * @see Network
 * @see SolverOptions
 * @see SolverResult
 */
public abstract class NetworkSolver extends Solver {

    // ========== Class Fields ==========
    
    /**
     * The queueing network model to be solved
     */
    public Network model;

    /**
     * Internal data structure describing the network model
     */
    public NetworkStruct sn;

    /**
     * Handles for steady-state average performance metrics
     */
    public SolverAvgHandles avgHandles;

    /**
     * Handles for transient performance metrics
     */
    public SolverTranHandles tranHandles;

    /**
     * Constructs a NetworkSolver with the specified model, name, and options.
     *
     * @param model   the queueing network model to solve
     * @param name    the name identifier for this solver instance
     * @param options configuration options for the solver
     * @throws RuntimeException if the model is empty (has no nodes)
     */
    protected NetworkSolver(Network model, String name, SolverOptions options) {
        super(name, options);
        this.model = model;
        // NetworkSolver.model shadows Solver.model, and the two-argument Solver
        // constructor never sets the latter: without this the base
        // supportsModelMethod dereferences a null model.
        super.model = model;
        // Allow null model for LayeredNetwork-based solvers (e.g., SolverLDES with LQN)
        if (model != null) {
            if (model.getNumberOfNodes() == 0) {
                throw new RuntimeException("The model supplied in input is empty.");
            }
            this.avgHandles = model.getAvgHandles();
            this.tranHandles = model.getTranHandles();
            this.sn = model.getStruct(true); // Force model to refresh
        }
    }

    /**
     * Constructs a NetworkSolver with the specified model and name using default options.
     *
     * @param model the queueing network model to solve
     * @param name  the name identifier for this solver instance
     */
    protected NetworkSolver(Network model, String name) {
        this(model, name, defaultOptions());
    }

    /**
     * Returns a list containing instances of all available network solvers for the given model.
     *
     * @param model the queueing network model
     * @return list of all available solver implementations
     */
    public static List<NetworkSolver> getAllSolvers(Network model) {
        SolverOptions options = new SolverOptions();
        List<NetworkSolver> solvers = new ArrayList<>();
        solvers.add(new SolverCTMC(model, options));
        solvers.add(new SolverLDES(model, options));
        solvers.add(new SolverFluid(model, options));
        solvers.add(new SolverJMT(model, options));
        solvers.add(new SolverMAM(model, options));
        solvers.add(new SolverMVA(model, options));
        solvers.add(new SolverNC(model, options));
        solvers.add(new SolverSSA(model, options));
        return solvers;
    }

    // Basic solver results
    public SolverResult avg() {
        return getAvg();
    }

    public SolverResult avg(SolverAvgHandles avgHandles) {
        return getAvg(avgHandles);
    }

    public SolverResult avg(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvg(Q, U, R, W, T, A);
    }

    // Arrival rates
    public Matrix avgArvR() {
        return getAvgArvR();
    }

    public Matrix avgArvRChain() {
        return getAvgArvRChain();
    }

    public AvgHandle avgArvRHandles() {
        return getAvgArvRHandles();
    }

    // Chain-level results
    public SolverResult avgChain() {
        return getAvgChain();
    }

    public NetworkAvgChainTable avgChainTable() {
        return getAvgChainTable();
    }

    public NetworkAvgChainTable avgChainTable(SolverAvgHandles avgHandles) {
        return getAvgChainTable(avgHandles);
    }

    public NetworkAvgChainTable avgChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgChainTable(Q, U, R, W, T, A);
    }

    public NetworkAvgChainTable avgChainTable(boolean keepDisabled) {
        return getAvgChainTable(keepDisabled);
    }

    public NetworkAvgChainTable avgChainTable(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgChainTable(avgHandles, keepDisabled);
    }

    public NetworkAvgChainTable avgChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgChainTable(Q, U, R, W, T, A, keepDisabled);
    }

    // avgChainTable -> avgChainT aliases
    public NetworkAvgChainTable avgChainT() {
        return avgChainTable();
    }

    public NetworkAvgChainTable avgChainT(SolverAvgHandles avgHandles) {
        return avgChainTable(avgHandles);
    }

    public NetworkAvgChainTable avgChainT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return avgChainTable(Q, U, R, W, T, A);
    }

    public NetworkAvgChainTable avgChainT(boolean keepDisabled) {
        return avgChainTable(keepDisabled);
    }

    public NetworkAvgChainTable avgChainT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return avgChainTable(avgHandles, keepDisabled);
    }

    public NetworkAvgChainTable avgChainT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return avgChainTable(Q, U, R, W, T, A, keepDisabled);
    }

    // Handles
    public SolverAvgHandles avgHandles() {
        return getAvgHandles();
    }

    // Node-level results
    public SolverResult avgNode() {
        return getAvgNode();
    }

    public Matrix avgNodeArvRChain() {
        return getAvgNodeArvRChain();
    }

    public SolverResult avgNodeChain() {
        return getAvgNodeChain();
    }

    public NetworkAvgNodeChainTable avgNodeChainTable() {
        return getAvgNodeChainTable();
    }

    public NetworkAvgNodeChainTable avgNodeChainTable(SolverAvgHandles avgHandles) {
        return getAvgNodeChainTable(avgHandles);
    }

    public NetworkAvgNodeChainTable avgNodeChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgNodeChainTable(Q, U, R, W, T, A);
    }

    public NetworkAvgNodeChainTable avgNodeChainTable(boolean keepDisabled) {
        return getAvgNodeChainTable(keepDisabled);
    }

    public NetworkAvgNodeChainTable avgNodeChainTable(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgNodeChainTable(avgHandles, keepDisabled);
    }

    public NetworkAvgNodeChainTable avgNodeChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgNodeChainTable(Q, U, R, W, T, A, keepDisabled);
    }

    // avgNodeChainTable -> avgNodeChainT aliases
    public NetworkAvgNodeChainTable avgNodeChainT() {
        return avgNodeChainTable();
    }

    public NetworkAvgNodeChainTable avgNodeChainT(SolverAvgHandles avgHandles) {
        return avgNodeChainTable(avgHandles);
    }

    public NetworkAvgNodeChainTable avgNodeChainT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return avgNodeChainTable(Q, U, R, W, T, A);
    }

    public NetworkAvgNodeChainTable avgNodeChainT(boolean keepDisabled) {
        return avgNodeChainTable(keepDisabled);
    }

    public NetworkAvgNodeChainTable avgNodeChainT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return avgNodeChainTable(avgHandles, keepDisabled);
    }

    public NetworkAvgNodeChainTable avgNodeChainT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return avgNodeChainTable(Q, U, R, W, T, A, keepDisabled);
    }

    public Matrix avgNodeQLenChain() {
        return getAvgNodeQLenChain();
    }

    public Matrix avgNodeResidTChain() {
        return getAvgNodeResidTChain();
    }

    public Matrix avgNodeRespTChain() {
        return getAvgNodeRespTChain();
    }

    public NetworkAvgNodeTable avgNodeTable() {
        return getAvgNodeTable();
    }

    public NetworkAvgNodeTable avgNodeTable(SolverAvgHandles avgHandles) {
        return getAvgNodeTable(avgHandles);
    }

    public NetworkAvgNodeTable avgNodeTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgNodeTable(Q, U, R, W, T, A);
    }

    public NetworkAvgNodeTable avgNodeTable(boolean keepDisabled) {
        return getAvgNodeTable(keepDisabled);
    }

    public NetworkAvgNodeTable avgNodeTable(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgNodeTable(avgHandles, keepDisabled);
    }

    public NetworkAvgNodeTable avgNodeTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgNodeTable(Q, U, R, W, T, A, keepDisabled);
    }

    // avgNodeTable -> avgNodeT aliases
    public NetworkAvgNodeTable avgNodeT() {
        return avgNodeTable();
    }

    public NetworkAvgNodeTable avgNodeT(SolverAvgHandles avgHandles) {
        return avgNodeTable(avgHandles);
    }

    public NetworkAvgNodeTable avgNodeT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return avgNodeTable(Q, U, R, W, T, A);
    }

    public NetworkAvgNodeTable avgNodeT(boolean keepDisabled) {
        return avgNodeTable(keepDisabled);
    }

    public NetworkAvgNodeTable avgNodeT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return avgNodeTable(avgHandles, keepDisabled);
    }

    public NetworkAvgNodeTable avgNodeT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return avgNodeTable(Q, U, R, W, T, A, keepDisabled);
    }

    public Matrix avgNodeTputChain() {
        return getAvgNodeTputChain();
    }

    public Matrix avgNodeUtilChain() {
        return getAvgNodeUtilChain();
    }

    // Queue lengths
    public Matrix avgQLen() {
        return getAvgQLen();
    }

    public Matrix avgQLenChain() {
        return getAvgQLenChain();
    }

    public AvgHandle avgQLenHandles() {
        return getAvgQLenHandles();
    }

    // Residence times
    public Matrix avgResidT() {
        return getAvgResidT();
    }

    public Matrix avgResidTChain() {
        return getAvgResidTChain();
    }

    public AvgHandle avgResidTHandles() {
        return getAvgResidTHandles();
    }

    // Response times
    public Matrix avgRespT() {
        return getAvgRespT();
    }

    public Matrix avgRespTChain() {
        return getAvgRespTChain();
    }

    public AvgHandle avgRespTHandles() {
        return getAvgRespTHandles();
    }

    // System-level results
    public void avgSys() {
        getAvgSys();
    }

    public Matrix avgSysRespT() {
        return getAvgSysRespT();
    }

    public NetworkAvgSysTable avgSysTable() {
        return getAvgSysTable();
    }

    public NetworkAvgSysTable avgSysTable(SolverAvgHandles avgHandles) {
        return getAvgSysTable(avgHandles);
    }

    public NetworkAvgSysTable avgSysTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgSysTable(Q, U, R, W, T, A);
    }

    // avgSysTable(boolean keepDisabled) - method signature not available
    // avgSysTable with handles and boolean - method signature not available
    // avgSysTable with 6 handles and boolean - method signature not available

    // avgSysTable -> avgSysT aliases
    public NetworkAvgSysTable avgSysT() {
        return avgSysTable();
    }

    public NetworkAvgSysTable avgSysT(SolverAvgHandles avgHandles) {
        return avgSysTable(avgHandles);
    }

    public NetworkAvgSysTable avgSysT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return avgSysTable(Q, U, R, W, T, A);
    }

    public Matrix avgSysTput() {
        return getAvgSysTput();
    }

    /**
     * Returns a fluent configurator for this solver's options, allowing chained
     * calls such as {@code solver.options().method("parallel").samples(20000)
     * .seed(1).build()}. The terminal {@code build()} returns this solver.
     *
     * @return a {@link SolverConfigurator} wrapping this solver
     */
    public SolverConfigurator options() {
        return new SolverConfigurator(this);
    }

    /**
     * Fluent configurator returned by {@link NetworkSolver#options()}.
     */
    public static class SolverConfigurator {
        private final NetworkSolver solver;

        public SolverConfigurator(NetworkSolver solver) {
            this.solver = solver;
        }

        public SolverConfigurator method(String method) {
            this.solver.options.method(method);
            return this;
        }

        public SolverConfigurator samples(int samples) {
            this.solver.options.samples(samples);
            return this;
        }

        public SolverConfigurator seed(int seed) {
            this.solver.options.seed(seed);
            return this;
        }

        public NetworkSolver build() {
            return this.solver;
        }
    }

    // Tables
    public NetworkAvgTable avgTable() {
        return getAvgTable();
    }

    public NetworkAvgTable avgTable(SolverAvgHandles avgHandles) {
        return getAvgTable(avgHandles);
    }

    public NetworkAvgTable avgTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgTable(Q, U, R, W, T, A);
    }

    public NetworkAvgTable avgTable(boolean keepDisabled) {
        return getAvgTable(keepDisabled);
    }

    public NetworkAvgTable avgTable(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgTable(avgHandles, keepDisabled);
    }

    public NetworkAvgTable avgTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgTable(Q, U, R, W, T, A, keepDisabled);
    }

    // Table -> T aliases
    public NetworkAvgTable avgT() {
        return avgTable();
    }

    public NetworkAvgTable avgT(SolverAvgHandles avgHandles) {
        return avgTable(avgHandles);
    }

    public NetworkAvgTable avgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return avgTable(Q, U, R, W, T, A);
    }

    public NetworkAvgTable avgT(boolean keepDisabled) {
        return avgTable(keepDisabled);
    }

    public NetworkAvgTable avgT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return avgTable(avgHandles, keepDisabled);
    }

    public NetworkAvgTable avgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return avgTable(Q, U, R, W, T, A, keepDisabled);
    }

    // aT aliases for getAvgTable
    public NetworkAvgTable aT() {
        return getAvgTable();
    }

    public NetworkAvgTable aT(SolverAvgHandles avgHandles) {
        return getAvgTable(avgHandles);
    }

    public NetworkAvgTable aT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgTable(Q, U, R, W, T, A);
    }

    public NetworkAvgTable aT(boolean keepDisabled) {
        return getAvgTable(keepDisabled);
    }

    public NetworkAvgTable aT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgTable(avgHandles, keepDisabled);
    }

    public NetworkAvgTable aT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgTable(Q, U, R, W, T, A, keepDisabled);
    }

    // Throughputs
    public Matrix avgTput() {
        return getAvgTput();
    }

    public Matrix avgTputChain() {
        return getAvgTputChain();
    }

    public AvgHandle avgTputHandles() {
        return getAvgTputHandles();
    }

    // Utilizations
    public Matrix avgUtil() {
        return getAvgUtil();
    }

    public Matrix avgUtilChain() {
        return getAvgUtilChain();
    }

    public AvgHandle avgUtilHandles() {
        return getAvgUtilHandles();
    }

    // Wait times
    public Matrix avgWaitT() {
        return getAvgWaitT();
    }

    // Distribution functions
    public DistributionResult cdfPassT() {
        return getCdfPassT();
    }

    public DistributionResult cdfPassT(AvgHandle R) {
        return getCdfPassT(R);
    }

    public DistributionResult cdfRespT() {
        return getCdfRespT();
    }

    public DistributionResult cdfRespT(AvgHandle R) {
        return getCdfRespT(R);
    }

    /**
     * Filters and processes performance metrics based on enabled handles and masks.
     * This internal method handles disabling metrics, applying zero masks, and
     * cleaning up numerical artifacts.
     *
     * @param avgHandle metric handle configuration
     * @param metric    raw metric matrix to filter
     * @param zeroMask  optional mask to zero out specific entries
     * @return filtered and processed metric matrix
     */
    private Matrix filterMetric(AvgHandle avgHandle, Matrix metric, Matrix zeroMask) {
        return filterMetric(avgHandle, metric, zeroMask, null);
    }

    /**
     * As {@link #filterMetric(AvgHandle, Matrix, Matrix)}, but an enabled cell flagged in
     * {@code unmeasured} whose raw value is NaN stays NaN: it is an unconverged estimate
     * (SolverResult.Unmeasured), not a disabled metric, and a 0 there reads as an empty
     * station. Mirrors MATLAB getAvg.m filterMetric.
     */
    private Matrix filterMetric(AvgHandle avgHandle, Matrix metric, Matrix zeroMask, Matrix unmeasured) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix outData = new Matrix(M, K);
        for (int k = 0; k < K; k++) {
            for (int i = 0; i < M; i++) {
                if (!avgHandle.get(this.model.getStations().get(i)).get(this.model.getClassByIndex(k)).isDisabled
                        && metric != null && !metric.isEmpty()) {
                    double value = metric.get(i, k);
                    if (value < GlobalConstants.FineTol || Double.isNaN(value)) {
                        value = 0; // Round to zero or disable the metric
                    }
                    outData.set(i, k, value);
                } else {
                    outData.set(i, k, Double.NaN); // Indicates that a metric is disabled
                }
            }
        }

        // NaN values indicate that a metric is disabled
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < K; j++) {
                if (Double.isNaN(outData.get(i, j))) {
                    outData.set(i, j, 0);
                }
            }
        }

        // Set to zero entries in the mask
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < K; j++) {
                if (zeroMask != null && !zeroMask.isEmpty() && (zeroMask.get(i, j) == 1)) {
                    outData.set(i, j, 0);
                }
            }
        }

        // Round to zero numerical perturbations
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < K; j++) {
                if (outData.get(i, j) < GlobalConstants.FineTol) {
                    outData.set(i, j, 0);
                }
            }
        }

        // set to zero metrics for classes that are unreachable;
        // skip for fork-join models where the analytical visits calculation
        // doesn't capture the parent class visiting Join and downstream nodes
        // (post-fork class-switch aux classes get measured by JMT but have
        // visits[c][i, aux] == 0 in the analytical chain matrix);
        // skip when no chains are defined (routing not specified);
        // skip for SPN models where Places don't have traditional visits.
        // Mirrors matlab/src/solvers/@NetworkSolver/getAvg.m lines 184-203.
        boolean hasSPN = sn.nodetype.contains(NodeType.Place) || sn.nodetype.contains(NodeType.Transition);
        boolean hasForkJoin = sn.nodetype.contains(NodeType.Fork) && sn.nodetype.contains(NodeType.Join);
        // A Cache node switches classes by item state, which the routing-based
        // visit equations cannot represent: visits downstream of the cache
        // solve to garbage, so trust the simulation there, like fork-join.
        boolean hasCache = sn.nodetype.contains(NodeType.Cache);

        // A chain fed by spawn-on-completion (sn.classspawn, LQN phase-2) gets
        // its jobs by injection at a station rather than by routing, so the
        // routing-based visit equations solve to zero for its classes even
        // though they are served. Trust the simulation there, like fork-join.
        boolean[] spawnFedChain = new boolean[Math.max(sn.nchains, 0)];
        if (sn.classspawn != null && !sn.classspawn.isEmpty()) {
            for (int k2 = 0; k2 < K && k2 < sn.classspawn.getNumRows(); k2++) {
                int sc2 = (int) sn.classspawn.get(k2, 0);
                if (sc2 >= 0 && sc2 < K) {
                    for (int c2 = 0; c2 < sn.nchains; c2++) {
                        if (sn.chains.get(c2, sc2) > 0) {
                            spawnFedChain[c2] = true;
                        }
                    }
                }
            }
        }

        if (sn.nchains > 0 && !hasSPN) {
            for (int k = 0; k < K; k++) {
                Matrix chainCol = sn.chains.getColumn(k);
                if (chainCol.elementMax() > 0) { // Only check if class k belongs to a chain
                    int c = (int) chainCol.find().value();
                    for (int i = 0; i < M; i++) {
                        if (sn.visits.get(c).get((int) sn.stationToStateful.get(i), k) == 0) {
                            // Fork-join exception: trust simulation when the
                            // metric value is significant. The analytical
                            // visit matrix doesn't capture the post-fork
                            // class-switch dynamics that JMT measures.
                            if ((hasForkJoin || hasCache || spawnFedChain[c]) && metric != null && !metric.isEmpty()
                                    && metric.get(i, k) > GlobalConstants.FineTol) {
                                continue;
                            }
                            outData.set(i, k, 0);
                        }
                    }
                }
            }
        }

        // A deliberate NaN survives everything above
        if (unmeasured != null && !unmeasured.isEmpty() && metric != null && !metric.isEmpty()
                && unmeasured.getNumRows() == M && unmeasured.getNumCols() == K) {
            for (int k = 0; k < K; k++) {
                for (int i = 0; i < M; i++) {
                    if (unmeasured.get(i, k) == 1 && Double.isNaN(metric.get(i, k))
                            && !avgHandle.get(this.model.getStations().get(i)).get(this.model.getClassByIndex(k)).isDisabled) {
                        outData.set(i, k, Double.NaN);
                    }
                }
            }
        }

        return outData;
    }

    /**
     * True if station index {@code ist} uses a batch Markovian service process
     * (a BMAP or BMMAPt assigned as service, i.e. bulk/BMSP service). For such stations
     * the scalar {@code sn.rates} is the per-event service rate, not the per-job
     * capacity {@code rate*E[batch]}, so throughput-based stability heuristics
     * that divide by {@code sn.rates} do not apply.
     */
    /** The fault a reflectively invoked method raised, unwrapped so it surfaces as itself. */
    static RuntimeException invocationCause(java.lang.reflect.InvocationTargetException e) {
        Throwable c = e.getCause();
        if (c instanceof Error) {
            throw (Error) c;
        }
        return (c instanceof RuntimeException) ? (RuntimeException) c : new RuntimeException(c);
    }

    /**
     * Row test of getAvgTable: true when the non-NaN values sum to a positive number.
     * NaN (an unconverged estimate, SolverResult.Unmeasured) neither keeps nor drops
     * the row: a sum through it is NaN, which hid a row whose arrival rate is positive.
     * Mirrors MATLAB getAvgTable.m and Python SolverJMT.getAvgTable.
     */
    private static boolean rowHasPositive(double... values) {
        double sum = 0;
        for (double v : values) {
            if (!Double.isNaN(v)) {
                sum += v;
            }
        }
        return sum > 0;
    }

    private static boolean isBatchServiceStation(NetworkStruct sn, int ist) {
        if (sn == null || sn.procid == null || sn.stations == null
                || ist < 0 || ist >= sn.stations.size()) {
            return false;
        }
        java.util.Map<jline.lang.JobClass, jline.lang.constant.ProcessType> pmap =
                sn.procid.get(sn.stations.get(ist));
        if (pmap == null) {
            return false;
        }
        for (jline.lang.constant.ProcessType pt : pmap.values()) {
            // MEMBERSHIP, not equality with BMAP: BMMAPT is a bulk server too, and an
            // equality test here reads it as an ordinary station.
            if (jline.lang.constant.ProcessType.isBatch(pt)) {
                return true;
            }
        }
        return false;
    }


    /**
     * Should this model be solved through the random-environment image of its
     * MAP/MMPP processes instead of natively?
     *
     * <p>True when the ONLY features the resolved method cannot consume are
     * non-renewal processes, i.e. the model becomes supported once each
     * modulated process is frozen into an exponential stage (see
     * {@link #mapEnvApprox(SolverOptions)} and jline.io.MAPQN2RENV). A model
     * that also uses some other unsupported feature keeps its original
     * rejection, since the environment image would not make it solvable.
     *
     * <p>Mirrors matlab @NetworkSolver/NetworkSolver.m needsMapEnv.
     *
     * @param options the solver options in force
     * @return true when the fallback should run in place of runAnalyzer
     */
    public boolean needsMapEnv(SolverOptions options) {
        if (!(this.model instanceof Network)) {
            return false;
        }
        if (options == null || options.config == null || options.config.map_env == null
                || options.config.map_env.equalsIgnoreCase("off")) {
            return false;
        }
        if (this instanceof jline.solvers.ba.SolverBA) {
            // A bound request must be answered with a bound: the environment image
            // is an approximation of the model, so its bounds do not bracket the
            // original one.
            return false;
        }
        FeatureSet featSupported = getMethodFeatureSet(resolveMethod(options));
        if (featSupported == null) {
            // The solver does not diverge per method: fall back to its declared
            // solver-level envelope, the static getFeatureSet(). A solver that
            // has neither (e.g. AUTO, LN) is never intercepted.
            try {
                featSupported = (FeatureSet) this.getClass().getMethod("getFeatureSet").invoke(null);
            } catch (NoSuchMethodException | IllegalAccessException e) {
                return false;
            } catch (java.lang.reflect.InvocationTargetException e) {
                throw invocationCause(e);
            }
        }
        if (featSupported == null) {
            return false;
        }
        List<String> unsupported = FeatureSet.unsupportedFeatures(
                featSupported, ((Network) this.model).getUsedLangFeatures());
        if (unsupported.isEmpty()) {
            return false;
        }
        for (String feat : unsupported) {
            if (!feat.equals("MAP") && !feat.equals("MMPP2") && !feat.equals("MMAP")
                    && !feat.equals("MPH")) {
                return false;
            }
        }
        return true;
    }

    /**
     * Copy a cache surface produced on ANOTHER model onto this solver's own
     * model, matched by node NAME, and refresh the struct so the hit/miss
     * routing follows.
     * <p>
     * Why this exists. A Cache does not report in Q/U/R/T/A/W/C/X; it reports on
     * the Cache NODE, and getAvgCacheTable reads it back off this model's nodes.
     * A driver that solves a TRANSFORMED image of the model (mapEnvApprox, which
     * hands SolverENV a map2renv environment whose stage 1 is a throwaway deep
     * copy) leaves this model's nodes untouched, so the cache surface is lost
     * and, worse, the hit/miss class throughputs silently fall back to the
     * nodevisits split: the 0.5/0.5 guess link() laid down before any cache was
     * analysed.
     * <p>
     * MATCHED BY NAME, never by index: the image and the caller agree on node
     * order today, but that is buildStage's invariant rather than a law, and a
     * mismatch must be an error rather than a cache result written onto a Sink.
     * <p>
     * ABSENT MUST CLEAR, NOT KEEP. A quantity the coupling did not produce is
     * written as null, so a previous solver's value cannot survive into this
     * one's table and leave the probabilities failing to sum to 1.
     *
     * @param cacheRec the per-cache records, or null
     * @return true when at least one hit probability was applied
     */
    public boolean applyCacheResults(java.util.List<CacheResultRecord> cacheRec) {
        if (cacheRec == null || cacheRec.isEmpty() || !(this.model instanceof Network)) {
            return false;
        }
        Network net = (Network) this.model;
        NetworkStruct sn = net.getStruct(false);
        java.util.Map<String, Cache> byName = new java.util.HashMap<String, Cache>();
        for (int ind = 0; ind < sn.nnodes; ind++) {
            if (sn.nodetype.get(ind) == NodeType.Cache) {
                Cache cacheNode = (Cache) net.getNodes().get(ind);
                byName.put(cacheNode.getName(), cacheNode);
            }
        }
        boolean applied = false;
        for (int j = 0; j < cacheRec.size(); j++) {
            CacheResultRecord rec = cacheRec.get(j);
            Cache node = byName.get(rec.name);
            if (node == null) {
                throw new RuntimeException("The environment image reports a cache named '"
                        + rec.name + "', which this model does not have. The image and the "
                        + "model must carry the same Cache nodes.");
            }
            node.setResultHitProb(rec.hitprob);
            node.setResultMissProb(rec.missprob);
            node.setResultDelayedHitProb(rec.delayedhitprob);
            node.setResultHitProbList(rec.hitproblist);
            applied = applied || (rec.hitprob != null && !rec.hitprob.isEmpty());
        }
        if (applied) {
            // The visits that carry the hit and miss classes are DERIVED from
            // the split, so the struct must be rebuilt before any node-level
            // throughput is reconstructed. This is what a native cache solve does.
            // refreshLocalVars reads the solved split back off the node into nodeparam.
            net.refreshStruct(true);
        }
        return applied;
    }

    /**
     * Solver-agnostic random-environment approximation of a network with
     * MAP/MMPP/MMAP arrival or service processes, for solvers that cannot
     * consume a non-renewal process natively.
     *
     * <p>MAPQN2RENV.map2renv turns each modulated process into a set of
     * environment stages in which that process is exponential with the
     * phase-conditional intensity, and SolverENV recombines the stages with the
     * calling solver as the stage solver. Three recombinations exist and which
     * ones are reachable is decided by the solver's transient capability:
     * 'meanfield' carries the queue state across a phase switch but needs
     * getTranAvg on the stage solver, while 'dec' (quasi-stationary limit) and
     * 'avg' (rate-averaged limit) use steady state alone.
     * options.config.map_env_method selects one; 'auto' takes 'meanfield'
     * whenever the solver supports transient analysis and otherwise compares the
     * mean stage holding time with the model relaxation time.
     *
     * <p>Mirrors matlab @NetworkSolver/mapEnvApprox.m.
     *
     * @param options the solver options in force
     */
    public void mapEnvApprox(SolverOptions options) {
        assertNetworkModel("mapEnvApprox");
        long T0 = System.nanoTime();
        Network net = (Network) this.model;
        MAPQN2RENV.RenvImage image = MAPQN2RENV.map2renvImage(net, options);

        String envMethod = options.config.map_env_method == null ? "auto" : options.config.map_env_method;
        if (envMethod.equalsIgnoreCase("auto")) {
            envMethod = supportsTransientAnalysis() ? "meanfield" : selectEnvLimit(net, image);
        }
        if (!envMethod.equalsIgnoreCase("dec") && !envMethod.equalsIgnoreCase("avg")
                && !envMethod.equalsIgnoreCase("meanfield")) {
            line_error(mfilename(new Object() {
            }), "options.config.map_env_method='" + envMethod + "' is not a supported environment recombination. "
                    + "Use 'meanfield', 'dec', 'avg' or 'auto'.");
        }
        if (envMethod.equalsIgnoreCase("meanfield") && !supportsTransientAnalysis()) {
            line_error(mfilename(new Object() {
            }), "The mean-field environment coupling integrates each stage over its sojourn, so it needs transient "
                    + "averages from the stage solver, which " + this.getClass().getSimpleName() + " does not "
                    + "produce. Use options.config.map_env_method='dec' or 'avg'.");
        }

        // Stage solvers are instances of the calling solver. The recursion guard
        // is redundant on a correct transformation (no stage model carries a MAP)
        // but keeps a mis-detected process from re-entering this driver.
        SolverOptions innerOptions = options.copy();
        innerOptions.config.map_env = "off";
        if (envMethod.equalsIgnoreCase("meanfield")) {
            // The stage transients are weighted by the sojourn density over the
            // integration grid, so the horizon must cover the sojourn distribution;
            // beyond it the weights vanish and the extra span is inert.
            innerOptions.timespan = new double[]{0, 20 * image.maxHoldTime};
        }
        Model[] stageModels = image.env.getStageModels();
        Solver[] stageSolvers = new Solver[image.nstages];
        for (int e = 0; e < image.nstages; e++) {
            try {
                stageSolvers[e] = (Solver) this.getClass()
                        .getConstructor(Network.class, SolverOptions.class)
                        .newInstance((Network) stageModels[e], innerOptions);
            } catch (Exception ex) {
                throw new RuntimeException("Cannot instantiate the stage solver "
                        + this.getClass().getSimpleName() + ": " + ex.getMessage(), ex);
            }
        }

        SolverOptions envOptions = new SolverOptions(SolverType.ENV);
        envOptions.method = envMethod.equalsIgnoreCase("meanfield") ? "default" : envMethod.toLowerCase();
        envOptions.verbose = options.verbose;
        envOptions.iter_max = options.iter_max;
        envOptions.iter_tol = options.iter_tol;

        SolverENV envSolver = new SolverENV(image.env, stageSolvers, envOptions);
        envSolver.getEnsembleAvg();
        SolverResult envResult = envSolver.result;

        // A Cache reports on the NODE, and the nodes SolverENV wrote are the
        // image's, not ours. Hand the surface back before the struct is read
        // below, so the hit/miss routing this model reconstructs is the solved
        // split rather than the 0.5/0.5 offer link() laid down.
        applyCacheResults(envSolver.getAvgCacheResults());

        NetworkStruct sn = net.getStruct(false);
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix QN = envResult.QN;
        Matrix UN = envResult.UN;
        Matrix TN = envResult.TN;
        Matrix RN = new Matrix(M, K);
        Matrix CN = new Matrix(1, K);
        Matrix XN = new Matrix(1, K);
        for (int k = 0; k < K; k++) {
            double totQ = 0;
            for (int i = 0; i < M; i++) {
                if (TN.get(i, k) > 0) {
                    RN.set(i, k, QN.get(i, k) / TN.get(i, k));
                }
                totQ += QN.get(i, k);
            }
            XN.set(0, k, TN.get((int) sn.refstat.get(k, 0), k));
            if (XN.get(0, k) > 0) {
                CN.set(0, k, totQ / XN.get(0, k));
            }
        }
        Matrix AN = snGetArvRFromTput(sn, TN, this.avgHandles.T);
        Matrix WN = snGetResidTFromRespT(sn, RN, this.avgHandles.W);

        // The system metrics read the reference station, which for an open class
        // is the Source. A stage solver whose transient does not report Source
        // throughput (SolverFluid) leaves it at zero under the mean-field
        // coupling, and the zero propagates into XN and CN. Report that rather
        // than substituting the arrival rate, which would hide whose metric is
        // missing.
        StringBuilder openZero = new StringBuilder();
        for (int k = 0; k < K; k++) {
            if (!Double.isInfinite(sn.njobs.get(k)) || XN.get(0, k) != 0) {
                continue;
            }
            double totQ = 0;
            for (int i = 0; i < M; i++) {
                totQ += QN.get(i, k);
            }
            if (totQ > 0) {
                openZero.append(openZero.length() > 0 ? ", " : "").append(k + 1);
            }
        }
        if (openZero.length() > 0) {
            line_warning(mfilename(new Object() {
            }), "The " + envMethod.toLowerCase() + " environment coupling returned no reference-station throughput "
                    + "for open class(es) " + openZero + ", so their system throughput and system response time are "
                    + "reported as zero. This stage solver does not measure Source throughput in transient mode; use "
                    + "options.config.map_env_method='dec' or 'avg' for system-level metrics.");
        }

        double runtime = (System.nanoTime() - T0) / 1000000000.0;
        String actualmethod = "env." + envMethod.toLowerCase();
        String reported = "default".equals(options.method) ? "default/" + actualmethod : options.method;
        setAvgResults(QN, UN, RN, TN, AN, WN, CN, XN, runtime, reported, 1);

        line_warning(mfilename(new Object() {
        }), "This solver has no native support for the non-renewal (MAP/MMPP) processes of this model; the reported "
                + "averages come from its " + envMethod.toLowerCase() + " random-environment approximation ("
                + image.nstages + " stages, " + (image.isMMPP ? "exact-modulation" : "intensity-matched")
                + " image). Set options.config.map_env='off' to reject the model instead.");
    }

    /**
     * Timescale test: compare the mean stage holding time of the environment
     * with the relaxation time of the model, taken as the time the slowest
     * station needs to clear the jobs it can hold. A stage that outlives the
     * relaxation time lets each stage reach its own steady state, which is the
     * quasi-stationary regime ('dec'); a stage that expires first leaves the
     * model responding to the mean rate only, which is the rate-averaged regime
     * ('avg'). The closed population enters the relaxation time because a closed
     * queue drains in N services.
     */
    private String selectEnvLimit(Network net, MAPQN2RENV.RenvImage image) {
        if (image.maxHoldTime <= 0) {
            return "dec"; // absorbing environment: every stage is its own steady state
        }
        NetworkStruct sn = net.getStruct(false);
        double minRate = Inf;
        for (int i = 0; i < sn.nstations; i++) {
            for (int k = 0; k < sn.nclasses; k++) {
                double rate = sn.rates.get(i, k);
                if (!Double.isNaN(rate) && !Double.isInfinite(rate) && rate > 0) {
                    minRate = Math.min(minRate, rate);
                }
            }
        }
        if (Double.isInfinite(minRate)) {
            return "dec";
        }
        double njobs = 0;
        for (int k = 0; k < sn.nclasses; k++) {
            double nk = sn.njobs.get(k);
            if (!Double.isInfinite(nk) && !Double.isNaN(nk)) {
                njobs += nk;
            }
        }
        double tauSys = (1 + njobs) / minRate;
        return image.maxHoldTime >= tauSys ? "dec" : "avg";
    }

    /**
     * Computes and returns average station metrics at steady-state.
     * This is the main method for obtaining steady-state performance metrics.
     *
     * @return solver result containing station-level average metrics
     * @throws RuntimeException if unable to compute results
     */
    public SolverResult getAvg() {
        assertNetworkModel("getAvg");

        if (this.avgHandles == null || this.avgHandles.Q == null || this.avgHandles.U == null || this.avgHandles.R == null ||
                this.avgHandles.T == null || this.avgHandles.A == null) {
            reset();
        }
        this.avgHandles = model.getAvgHandles();

        if (!isInf(options.timespan[1]) && !Double.isNaN(options.timespan[1])) {
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"),
                    "The getAvg method does not support the timespan option, use the getTranAvg method instead.");
        } else {
            this.options.timespan[0] = Inf;
            this.options.timespan[1] = Inf;
        }

        if (!this.hasAvgResults() || !this.options.cache) {
            // Solver console: getAvg is the entry point every accessor of the
            // averages goes through, so the narrated run is opened here and
            // closed in the finally below -- on an exception too, so a failed
            // analysis still reports what it had reached.
            jline.io.LineConsole.beginRun(this, this.options);
            try {
                // A non-renewal (MAP/MMPP/MMAP) process that the resolved method
                // cannot consume is solved through its random-environment image
                // rather than rejected; every other unsupported feature keeps its
                // rejection in runAnalyzer. see _kb/05-solvers-overview.md
                checkDeclaredMethod(this.options);
                // A closed chain visiting a station with zero servers is trapped there; see SnZeroCapacity
                NetworkStruct snz = model.getStruct(false);
                jline.api.sn.SnZeroCapacity.Result zc = jline.api.sn.SnZeroCapacity.snZeroCapacity(snz);
                if (zc.reason != null) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Structure"), zc.reason);
                }
                if (zc.anyTrapped()) {
                    getAvgZeroCapacity(snz, zc.deadstat);
                } else if (needsMapEnv(this.options)) {
                    mapEnvApprox(this.options);
                } else {
                    runAnalyzer();
                }
            // the cause is carried through: re-reporting only getMessage() drops
            // the stack trace of where the failure actually arose
            } catch (IllegalAccessException e) {
                line_error(mfilename(new Object() {
                }), "IllegalAccessException upon running runAnalyzer(): " + e.getMessage(), e);
            } catch (ParserConfigurationException e) {
                line_error(mfilename(new Object() {
                }), "ParserConfigurationException upon running runAnalyzer(): " + e.getMessage(), e);
            } catch (IOException e) {
                line_error(mfilename(new Object() {
                }), "IOException upon running runAnalyzer(): " + e.getMessage(), e);
            } catch (LineException e) {
                // already reported by line_error where it arose: re-wrapping would log it again under a longer message
                throw e;
            } catch (RuntimeException e) {
                // a timeout wrapped by a worker pool keeps its id, so a caller can tell it apart
                line_error(jline.util.LineTimeout.isTimeout(e) ? ErrorId.numerical("Timeout") : LineException.errorIdOf(e),
                        mfilename(new Object() {
                }), "RuntimeException upon running runAnalyzer(): " + e.getMessage(), e);
            } finally {
                jline.io.LineConsole.closeRun(this);
            }
            if (!this.hasAvgResults() && this.result != null && this.result.timedOut) {
                // The solve stopped on the wall-clock budget before it produced any
                // metric (an engine that reports its stop with an empty result): hand
                // back the flagged result rather than an "unable to return" error.
                return this.result;
            }
            if (!this.hasAvgResults()) {
                line_error(mfilename(new Object() {
                }), "Line is unable to return results for this model. " +
                        "The solver " + this.getName() + " may not support this model type.");
                return null;
            }
        } // else return cached value

        int M = sn.nstations;
        int K = sn.nclasses;

        int Vrows = sn.visits.get(0).getNumRows();
        int Vcols = sn.visits.get(0).getNumCols();
        int Vcells = sn.visits.size();
        Matrix V = new Matrix(Vrows, Vcols);
        for (int i = 0; i < Vrows; i++) {
            for (int j = 0; j < Vcols; j++) {
                double tmpSum = 0;
                for (int k = 0; k < Vcells; k++) {
                    tmpSum += sn.visits.get(k).get(i, j);
                }
                V.set(i, j, tmpSum);
            }
        }

        Matrix QNclass = new Matrix(0, 0);
        Matrix UNclass = new Matrix(0, 0);
        Matrix RNclass = new Matrix(0, 0);
        Matrix TNclass = new Matrix(0, 0);
        Matrix ANclass = new Matrix(0, 0);
        Matrix WNclass = new Matrix(0, 0);

        if (!this.avgHandles.R.isEmpty() && this.result.RN != null && !this.result.RN.isEmpty()) {
            RNclass = filterMetric(this.avgHandles.R, this.result.RN, null, this.result.Unmeasured);
        }

        Matrix zeroMask = new Matrix(M, K);
        for (int i = 0; i < M; i++)
            for (int r = 0; r < K; r++)
                if (RNclass.get(i, r) < 10 * GlobalConstants.FineTol)
                    zeroMask.set(i, r, 1);

        // On an SPN, do not zero Q or U from a near-zero response time: a Place holds
        // tokens rather than serving jobs, so it has no response time, yet it still has
        // a token count and (scheduling as INF) a utilization equal to that count. A
        // resident token whose class is never consumed has RespT = 0 with QLen = 1 and
        // Util = 1. Exempting only Q left such a class reporting QLen = 1 with Util = 0.
        // Mirrors matlab/src/solvers/@NetworkSolver/getAvg.m, which disables both masks
        // when hasSPN = any(nodetype == Place) || any(nodetype == Transition).
        boolean hasSPN = false;
        for (int ind = 0; ind < sn.nnodes && !hasSPN; ind++) {
            NodeType nt = sn.nodetype.get(ind);
            if (nt == NodeType.Place || nt == NodeType.Transition) {
                hasSPN = true;
            }
        }

        if (!this.avgHandles.Q.isEmpty() && this.result.QN != null && !this.result.QN.isEmpty()) {
            QNclass = filterMetric(this.avgHandles.Q, this.result.QN, hasSPN ? null : zeroMask, this.result.Unmeasured);
        }

        if (!this.avgHandles.U.isEmpty() && this.result.UN != null && !this.result.UN.isEmpty()) {
            UNclass = filterMetric(this.avgHandles.U, this.result.UN, hasSPN ? null : zeroMask, this.result.Unmeasured);
        }

        if (!this.avgHandles.T.isEmpty() && this.result.TN != null && !this.result.TN.isEmpty()) {
            TNclass = filterMetric(this.avgHandles.T, this.result.TN, null, this.result.Unmeasured);
        }

        if (!this.avgHandles.A.isEmpty()) {
            // If result.AN is available, use it; otherwise compute from throughputs
            if (this.result.AN != null && !this.result.AN.isEmpty()) {
                Matrix zeroMaskSource = Matrix.createLike(zeroMask);
                for (int ist = 0; ist < M; ist++) {
                    if (sn.nodetype.get((int) sn.stationToNode.get(ist)) == NodeType.Source) {
                        for (int r = 0; r < K; r++) {
                            zeroMaskSource.set(ist, r, 1);
                        }
                    }
                }
                ANclass = filterMetric(this.avgHandles.A, this.result.AN, zeroMaskSource, this.result.Unmeasured);
            } else if (!TNclass.isEmpty()) {
                // Compute arrival rates from throughputs when result.AN is not available
                Matrix computedAN = snGetArvRFromTput(sn, TNclass, this.avgHandles.T);
                Matrix zeroMaskSource = Matrix.createLike(zeroMask);
                for (int ist = 0; ist < M; ist++) {
                    if (sn.nodetype.get((int) sn.stationToNode.get(ist)) == NodeType.Source) {
                        for (int r = 0; r < K; r++) {
                            zeroMaskSource.set(ist, r, 1);
                        }
                    }
                }
                ANclass = filterMetric(this.avgHandles.A, computedAN, zeroMaskSource);
            }
        }

        if (!this.avgHandles.W.isEmpty()) {
            WNclass = snGetResidTFromRespT(sn, RNclass, this.avgHandles.W);
        }

        // A JSQ/SQ dispatcher's routing row holds only the static split, so the
        // stations it feeds take their arrival rate (and residence time) from flow balance.
        if (ANclass != null && !ANclass.isEmpty() && TNclass != null && !TNclass.isEmpty()) {
            Matrix[] bal = jline.api.sn.SnArvRStateDependentBalance.apply(sn, ANclass, TNclass, WNclass);
            ANclass = bal[0];
            WNclass = bal[1];
        }

        if (!UNclass.isEmpty()) {
            // A finite-server open queueing station is unstable when its offered
            // load rho = sum_r T[i,r]/(nservers[i]*rate[i,r]) >= 1. Such a station
            // is fully saturated, so its utilization is reported capped at 1.0
            // (split across classes by offered load) with a single instability
            // warning. rho is recomputed from throughput and service rate so the
            // cap is independent of whatever value the algorithm left in UN (some
            // leave 0). Source and infinite-server/delay stations are excluded.
            boolean infJobsFlag = false;
            for (int i = 0; i < sn.njobs.length(); i++) {
                if (isInf(sn.njobs.get(0, i))) {
                    infJobsFlag = true;
                    break;
                }
            }

            boolean anyUnstable = false;
            boolean[] satSt = new boolean[M];
            if (infJobsFlag && !TNclass.isEmpty() && sn.rates != null && !sn.rates.isEmpty()) {
                for (int i = 0; i < M; i++) {
                    double c = sn.nservers.get(i, 0);
                    if (Double.isInfinite(c) || c <= 0) {
                        continue; // infinite-server / delay station: never capped
                    }
                    int nodeIdx = (int) sn.stationToNode.get(i);
                    if (nodeIdx >= 0 && nodeIdx < sn.nodetype.size()
                            && sn.nodetype.get(nodeIdx) == NodeType.Source) {
                        continue; // source station
                    }
                    // AN ORDER-INDEPENDENT STATION IS NOT JUDGED BY sn.rates. Its
                    // rate is the whole function mu(n); sn.rates holds only the
                    // single-job rate mu([r]), so T/(c*rate) calls an OI M/M/3
                    // (mu(n) = min(|n|,3), one nominal server) saturated at a load
                    // of 2. Whoever solved the station decided its stability from
                    // mu itself (the analytical OI route reports Inf there;
                    // CTMC/LDES cap it with a buffer).
                    SchedStrategy schedI = sn.sched != null ? sn.sched.get(sn.stations.get(i)) : null;
                    if (schedI == SchedStrategy.OI || schedI == SchedStrategy.PAS || schedI == SchedStrategy.FCFM) {
                        continue;
                    }
                    // A STATION WITH A BINDING BUFFER CANNOT BE UNSTABLE, however
                    // heavily it is offered: the buffer bounds the queue and the
                    // excess is blocked or lost. rho = T/(c*rate) reaches exactly 1
                    // at such a station -- that is what a saturated server WITH a
                    // finite buffer looks like -- so without this the queue length
                    // of an M/M/1/K in overload is reported as Inf while the
                    // solver's own answer is the cap. CTMC escapes it only because
                    // its carried throughput lands a hair below the service rate.
                    if (hasBoundedBuffer(sn, i)) {
                        continue;
                    }
                    // A STATION CUSTOMERS ABANDON CANNOT BE UNSTABLE EITHER, and
                    // for the same reason: reneging bounds the queue however
                    // heavily it is offered, the excess leaving instead of
                    // accumulating. rho = T/(c*rate) reaches exactly 1 there --
                    // that is what a saturated server WITH abandonment looks
                    // like -- so without this the Erlang A queue length that
                    // qsys_erlanga and qsys_ggisgi_fluid compute exactly is
                    // overwritten with Inf.
                    if (hasReneging(sn, i)) {
                        continue;
                    }
                    // Batch (bulk) service station: sn.rates holds the per-event
                    // service rate, not the per-job capacity rate*E[batch], so the
                    // rho = T/(c*rate) test spuriously reads >= 1. The measured
                    // queue length/response time are trusted instead of capping.
                    if (isBatchServiceStation(sn, i)) {
                        continue;
                    }
                    // A load-dependent station serves faster than its nominal
                    // rate; without the peak scaling the test reads the rate at
                    // population one and calls a stable station saturated (e.g.
                    // the discrete-time p(n)=p*min(n,s) server of Daduna's
                    // example 2.10).
                    double lldpeak = 1.0;
                    if (sn.lldscaling != null && sn.lldscaling.getNumRows() > i) {
                        for (int k = 0; k < sn.lldscaling.getNumCols(); k++) {
                            double v = sn.lldscaling.get(i, k);
                            if (!Double.isNaN(v) && !isInf(v) && v > lldpeak) {
                                lldpeak = v;
                            }
                        }
                    }
                    double[] rho = new double[K];
                    double rhoOpen = 0.0;
                    double rhoTot = 0.0;
                    boolean hasOpen = false;
                    for (int r = 0; r < K; r++) {
                        double rate = sn.rates.get(i, r);
                        double t = TNclass.get(i, r);
                        if (rate > 0 && t > 0) {
                            rho[r] = t / (c * lldpeak * rate);
                            rhoTot += rho[r];
                            if (isInf(sn.njobs.get(0, r))) {
                                rhoOpen += rho[r];
                                hasOpen = true;
                            }
                        }
                    }
                    if (hasOpen && rhoOpen >= 1.0 && rhoTot > 0) {
                        anyUnstable = true;
                        satSt[i] = true;
                        for (int r = 0; r < K; r++) {
                            // Station total capped to 1.0, all of it carried by
                            // the open classes: a closed class gets the capacity
                            // they leave, none (chaos I21/I22).
                            UNclass.set(i, r, isInf(sn.njobs.get(0, r)) ? rho[r] / rhoOpen : 0.0);
                            // A saturated open station has unbounded backlog:
                            // report queue length and response time as Inf for
                            // its open classes (matching native-Python), so SLA
                            // constraints treat it as infeasible rather than
                            // reading a spuriously finite response time.
                            if (isInf(sn.njobs.get(0, r))) {
                                if (RNclass != null && !RNclass.isEmpty()) {
                                    RNclass.set(i, r, Double.POSITIVE_INFINITY);
                                }
                                if (QNclass != null && !QNclass.isEmpty()) {
                                    QNclass.set(i, r, Double.POSITIVE_INFINITY);
                                }
                                // Residence time too (2026-11-29): the
                                // pre-saturation RN*V was whatever iterate the
                                // analyzer stopped on.
                                if (WNclass != null && !WNclass.isEmpty()) {
                                    WNclass.set(i, r, Double.POSITIVE_INFINITY);
                                }
                            }
                        }
                    }
                }
            }

            if (anyUnstable) {
                saturateClosedChains(sn, satSt, QNclass, UNclass, RNclass, TNclass, ANclass, WNclass);
            }
            if (anyUnstable) {
                line_warning(mfilename(new Object() {
                        }),
                        "The model has unstable queues (utilization >= 1); station utilization is reported capped at 1.0, queue length and response time as Inf.");
            }
        }
        double runtime = this.result.runtime;
        // Note: this.result.reset() is intentionally not called here as it would erase
        // transient measures (QNt, UNt, TNt, t, pi_t) that may be needed for analysis
        this.result.QN = QNclass;
        this.result.UN = UNclass;
        this.result.RN = RNclass;
        this.result.AN = ANclass;
        this.result.TN = TNclass;
        this.result.WN = WNclass;
        this.result.runtime = runtime;
        return this.result;
    }

    /**
     * Solves the model without the chains trapped at a zero-capacity station, whose jobs hold no other resource, then
     * parks each trapped population there: the chain population at the dead station split by visits, X = U = A = 0
     * for the chain everywhere, R = W = Inf at the dead station for its visiting classes, chain X 0 and C Inf. When
     * every class is trapped nothing is solved. The model is restored before returning, on an exception too.
     *
     * <p>Mirrors getAvgZeroCapacity in matlab/src/solvers/@NetworkSolver/getAvg.m.
     *
     * @param sn       the struct of the unmodified model
     * @param deadstat per chain, the station trapping it or -1 (SnZeroCapacity)
     */
    private void getAvgZeroCapacity(NetworkStruct sn, int[] deadstat)
            throws IllegalAccessException, ParserConfigurationException, IOException {
        int M = sn.nstations;
        int K = sn.nclasses;
        List<Integer> trapped = new ArrayList<Integer>();
        TreeSet<Integer> trappedCls = new TreeSet<Integer>();
        TreeSet<Integer> deadSt = new TreeSet<Integer>();
        for (int c = 0; c < deadstat.length; c++) {
            if (deadstat[c] < 0) {
                continue;
            }
            trapped.add(c);
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) > 0) {
                    trappedCls.add(r);
                }
            }
            if (sn.nservers.get(deadstat[c], 0) == 0) { // a rate-zero station keeps its servers
                deadSt.add(deadstat[c]);
            }
        }
        if (trappedCls.size() == K) {
            Matrix Z = new Matrix(M, K);
            this.setAvgResults(Z, Z.copy(), Z.copy(), Z.copy(), Z.copy(), Z.copy(), new Matrix(1, K), new Matrix(1, K),
                    0, this.options.method, 0);
        } else {
            List<JobClass> classes = model.getClasses();
            List<Station> stations = model.getStations();
            double[] pop = new double[K];
            for (int r : trappedCls) {
                pop[r] = sn.njobs.get(r);
            }
            try {
                for (int r : trappedCls) {
                    ((jline.lang.ClosedClass) classes.get(r)).setPopulation(0);
                }
                for (int i : deadSt) {
                    stations.get(i).setNumberOfServers(1); // no remaining chain visits it
                }
                model.resetStruct();
                // a solver whose analyzer reads the struct it holds, not the model's, must see the reduced model
                this.sn = model.getStruct(true);
                if (needsMapEnv(this.options)) {
                    mapEnvApprox(this.options);
                } else {
                    runAnalyzer();
                }
            } finally {
                for (int r : trappedCls) {
                    ((jline.lang.ClosedClass) classes.get(r)).setPopulation(pop[r]);
                }
                for (int i : deadSt) {
                    stations.get(i).setNumberOfServers(0);
                }
                model.resetStruct();
                this.sn = model.getStruct(false);
            }
        }
        SolverResult res = this.result;
        Matrix[] perStation = new Matrix[]{res.QN, res.UN, res.TN, res.AN, res.RN, res.WN};
        for (int c : trapped) {
            int i = deadstat[c];
            int isf = (int) sn.stationToStateful.get(i);
            List<Integer> inchain = new ArrayList<Integer>();
            double vsum = 0;
            double nsum = 0;
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) > 0) {
                    inchain.add(r);
                    vsum += sn.visits.get(c).get(isf, r);
                    nsum += sn.njobs.get(r);
                }
            }
            for (Matrix F : perStation) {
                if (F == null || F.isEmpty()) {
                    continue;
                }
                for (int ist = 0; ist < F.getNumRows(); ist++) {
                    for (int r : inchain) {
                        F.set(ist, r, 0);
                    }
                }
            }
            for (int r : inchain) {
                double v = sn.visits.get(c).get(isf, r);
                res.QN.set(i, r, nsum * v / vsum);
                if (v > 0) {
                    if (res.RN != null && !res.RN.isEmpty()) {
                        res.RN.set(i, r, Double.POSITIVE_INFINITY);
                    }
                    if (res.WN != null && !res.WN.isEmpty()) {
                        res.WN.set(i, r, Double.POSITIVE_INFINITY);
                    }
                }
            }
            if (res.XN != null && res.XN.length() == K) {
                for (int r : inchain) {
                    res.XN.set(r, 0);
                    if (res.CN != null && res.CN.length() == K) {
                        res.CN.set(r, Double.POSITIVE_INFINITY);
                    }
                }
            } else if (res.XN != null && res.XN.length() == sn.nchains) {
                res.XN.set(c, 0);
                if (res.CN != null && res.CN.length() == sn.nchains) {
                    res.CN.set(c, Double.POSITIVE_INFINITY);
                }
            }
        }
    }

    /**
     * Computes and returns average station metrics at steady-state using specified handles.
     *
     * @param avgHandles custom handles for performance metrics
     * @return solver result containing station-level average metrics
     * @throws RuntimeException if unable to compute results
     */
    public SolverResult getAvg(SolverAvgHandles avgHandles) {
        assertNetworkModel("getAvg");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            return getAvg();
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    /**
     * Computes and returns average station metrics at steady-state using individual handles.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return solver result containing station-level average metrics
     * @throws RuntimeException if unable to compute results
     */
    public SolverResult getAvg(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        assertNetworkModel("getAvg");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        return getAvg(customHandles);
    }

    /**
     * Computes and returns average arrival rates at steady-state.
     * If results are not available, triggers solver execution.
     *
     * @return matrix of average arrival rates [stations x classes]
     */
    public Matrix getAvgArvR() {
        assertNetworkModel("getAvgArvR");
        if (!this.hasResults()) {
            this.getAvg();
        }
        return this.result.AN;
    }

    /**
     * Returns average arrival rates aggregated by job chains.
     *
     * @return matrix of arrival rates [stations x chains]
     */
    public Matrix getAvgArvRChain() {
        assertNetworkModel("getAvgArvRChain");
        int C = sn.nchains;
        Matrix ANclass = getAvgArvR();
        Matrix AN = new Matrix(sn.nstations, C);
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nstations; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    AN.set(i, c, AN.get(i, c) + ANclass.get(i, k));
                }
            }
        }
        return AN;
    }

    /**
     * Returns the average arrival rate metric handles.
     *
     * @return handles for arrival rate metrics
     */
    public AvgHandle getAvgArvRHandles() {
        assertNetworkModel("getAvgArvRHandles");
        return this.avgHandles.A;
    }

    /**
     * Returns average station metrics aggregated by job chains.
     *
     * @return solver result with metrics aggregated by chains
     */
    public SolverResult getAvgChain() {
        assertNetworkModel("getAvgChain");
        SolverResult res = new SolverResult();
        res.QN = this.getAvgQLenChain();
        res.UN = this.getAvgUtilChain();
        res.RN = this.getAvgRespTChain();
        res.TN = this.getAvgTputChain();
        res.AN = this.getAvgArvRChain();
        res.WN = this.getAvgResidTChain();
        // Preserve the method field from the original result
        if (this.result != null) {
            res.method = this.result.method;
            res.solver = this.result.solver;
            res.runtime = this.result.runtime;
            res.iter = this.result.iter;
        }
        // Note: Do NOT overwrite this.result here as it would replace class-level
        // results (M x K) with chain-level results (M x C), breaking subsequent
        // calls to getAvgSys() which expect class-level dimensions.
        return res;
    }

    /**
     * Returns a table of average station metrics aggregated by job chains.
     *
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getAvgChainTable() {
        assertNetworkModel("getAvgChainTable");
        return jline.io.LineResultRecorder.around(this, "chain", () -> getAvgChainTableImpl());
    }

    /**
     * Body of {@link #getAvgChainTable()}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgChainTable getAvgChainTableImpl() {

        this.sn = model.getStruct(true);

        boolean keepDisabled = false;
        this.avgHandles = model.getAvgHandles();

        int M = sn.nstations;
        int C = sn.nchains;

        SolverResult chainResult = null;
        try {
            if (!isInf(options.timespan[1]) && !Double.isNaN(options.timespan[1])) {
                this.tranHandles = model.getTranHandles();
                //getTranAvg();
            } else {
                chainResult = getAvgChain();
            }
        } catch (Exception e) {
            line_error(LineException.errorIdOf(e), mfilename(new Object() {
            }), "Unable to compute results for AvgChainTable: " + e.getMessage());
            return null;
        }

        // Use the chain-aggregated results, not this.result which has class-level dimensions
        Matrix QN = chainResult != null ? chainResult.QN : null;
        Matrix UN = chainResult != null ? chainResult.UN : null;
        Matrix RN = chainResult != null ? chainResult.RN : null;
        Matrix TN = chainResult != null ? chainResult.TN : null;
        Matrix AN = chainResult != null ? chainResult.AN : null;
        Matrix WN = chainResult != null ? chainResult.WN : null;

        if (QN == null || QN.isEmpty()) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgChainTable.");
            return null;
        }

        if (!keepDisabled) {

            List<Double> Qval = new ArrayList<>();
            List<Double> Uval = new ArrayList<>();
            List<Double> Rval = new ArrayList<>();
            List<Double> Tval = new ArrayList<>();
            List<Double> ArvR = new ArrayList<>();
            List<Double> Residval = new ArrayList<>();
            List<String> className = new ArrayList<>();
            List<String> stationName = new ArrayList<>();

            for (int i = 0; i < M; i++) {
                for (int c = 0; c < C; c++) {
                    // if (QN.get(i, k) + UN.get(i, k) + RN.get(i, k) + TN.get(i, k) > 0) {
                    Qval.add(QN.get(i, c));
                    Uval.add(UN.get(i, c));
                    Rval.add(RN.get(i, c));
                    ArvR.add(AN.get(i, c));
                    Tval.add(TN.get(i, c));
                    Residval.add(WN.get(i, c));
                    int c1 = c + 1;
                    className.add("Chain" + c1);
                    stationName.add(this.model.getStations().get(i).getName());
                }
            }
            NetworkAvgChainTable avgChainTable = new NetworkAvgChainTable(Qval, Uval, Rval, Residval, ArvR, Tval);
            avgChainTable.setOptions(this.options);
            avgChainTable.setStationNames(stationName);

            java.util.List<String> chainNames = new ArrayList<>();
            java.util.List<String> inChainNames = new ArrayList<>();
            for (int i = 0; i < M; i++) {
                for (int c = 0; c < this.sn.nchains; c++) {
                    chainNames.add("Chain" + (c + 1));
                    Matrix inchain = sn.inchain.get(c);
                    String chainMembers = "(";
                    for (int j = 0; j < inchain.length(); j++) {
                        int r = (int) inchain.get(j);
                        if (j == 0) {
                            chainMembers = chainMembers.concat(sn.classnames.get(r));
                        } else {
                            chainMembers = chainMembers.concat(" " + sn.classnames.get(r));
                        }
                    }
                    inChainNames.add(chainMembers + ")");
                }
            }
            avgChainTable.setChainNames(chainNames);
            avgChainTable.setInChainNames(inChainNames);

            return avgChainTable;
        } else {
            // Keep all entries including disabled ones (keepDisabled == true)
            List<Double> Qval = new ArrayList<>();
            List<Double> Uval = new ArrayList<>();
            List<Double> Rval = new ArrayList<>();
            List<Double> Tval = new ArrayList<>();
            List<Double> ArvR = new ArrayList<>();
            List<Double> Residval = new ArrayList<>();
            List<String> className = new ArrayList<>();
            List<String> stationName = new ArrayList<>();

            for (int i = 0; i < M; i++) {
                for (int c = 0; c < C; c++) {
                    // Include all entries regardless of their values
                    Qval.add(QN.get(i, c));
                    Uval.add(UN.get(i, c));
                    Rval.add(RN.get(i, c));
                    ArvR.add(AN.get(i, c));
                    Tval.add(TN.get(i, c));
                    Residval.add(WN.get(i, c));
                    int c1 = c + 1;
                    className.add("Chain" + c1);
                    stationName.add(this.model.getStations().get(i).getName());
                }
            }
            NetworkAvgChainTable avgChainTable = new NetworkAvgChainTable(Qval, Uval, Rval, Residval, ArvR, Tval);
            avgChainTable.setOptions(this.options);
            avgChainTable.setStationNames(stationName);

            java.util.List<String> chainNames = new ArrayList<>();
            java.util.List<String> inChainNames = new ArrayList<>();
            for (int i = 0; i < M; i++) {
                for (int c = 0; c < this.sn.nchains; c++) {
                    chainNames.add("Chain" + (c + 1));
                    Matrix inchain = sn.inchain.get(c);
                    String chainMembers = "(";
                    for (int j = 0; j < inchain.length(); j++) {
                        int r = (int) inchain.get(j);
                        if (j == 0) {
                            chainMembers = chainMembers.concat(sn.classnames.get(r));
                        } else {
                            chainMembers = chainMembers.concat(" " + sn.classnames.get(r));
                        }
                    }
                    inChainNames.add(chainMembers + ")");
                }
            }
            avgChainTable.setChainNames(chainNames);
            avgChainTable.setInChainNames(inChainNames);

            return avgChainTable;
        }
    }

    /**
     * Returns a table of average station metrics aggregated by job chains using specified handles.
     *
     * @param avgHandles custom handles for performance metrics
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getAvgChainTable(SolverAvgHandles avgHandles) {
        assertNetworkModel("getAvgChainTable");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            return getAvgChainTable();
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    /**
     * Returns a table of average station metrics aggregated by job chains using individual handles.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getAvgChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        assertNetworkModel("getAvgChainTable");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        return getAvgChainTable(customHandles);
    }

    /**
     * Returns a table of average station metrics aggregated by job chains with keepDisabled option.
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getAvgChainTable(boolean keepDisabled) {
        assertNetworkModel("getAvgChainTable");
        return jline.io.LineResultRecorder.around(this, "chain", () -> getAvgChainTableImpl(keepDisabled));
    }

    /**
     * Body of {@link #getAvgChainTable(boolean)}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgChainTable getAvgChainTableImpl(boolean keepDisabled) {
        // Modify the implementation to support keepDisabled
        this.sn = model.getStruct(true);
        this.avgHandles = model.getAvgHandles();

        int M = sn.nstations;
        int C = sn.nchains;

        SolverResult chainResult = null;
        try {
            if (!isInf(options.timespan[1]) && !Double.isNaN(options.timespan[1])) {
                this.tranHandles = model.getTranHandles();
                //getTranAvg();
            } else {
                chainResult = getAvgChain();
            }
        } catch (Exception e) {
            line_error(LineException.errorIdOf(e), mfilename(new Object() {
            }), "Unable to compute results for AvgChainTable: " + e.getMessage());
            return null;
        }

        // Use the chain-aggregated results, not this.result which has class-level dimensions
        Matrix QN = chainResult != null ? chainResult.QN : null;
        Matrix UN = chainResult != null ? chainResult.UN : null;
        Matrix RN = chainResult != null ? chainResult.RN : null;
        Matrix TN = chainResult != null ? chainResult.TN : null;
        Matrix AN = chainResult != null ? chainResult.AN : null;
        Matrix WN = chainResult != null ? chainResult.WN : null;

        if (QN == null || QN.isEmpty()) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgChainTable.");
            return null;
        }

        List<Double> Qval = new ArrayList<>();
        List<Double> Uval = new ArrayList<>();
        List<Double> Rval = new ArrayList<>();
        List<Double> Tval = new ArrayList<>();
        List<Double> ArvR = new ArrayList<>();
        List<Double> Residval = new ArrayList<>();
        List<String> className = new ArrayList<>();
        List<String> stationName = new ArrayList<>();

        for (int i = 0; i < M; i++) {
            for (int c = 0; c < C; c++) {
                // Include entry based on keepDisabled flag
                if (keepDisabled || (QN.get(i, c) + UN.get(i, c) + RN.get(i, c) + TN.get(i, c) + AN.get(i, c) + WN.get(i, c) > 0)) {
                    Qval.add(QN.get(i, c));
                    Uval.add(UN.get(i, c));
                    Rval.add(RN.get(i, c));
                    ArvR.add(AN.get(i, c));
                    Tval.add(TN.get(i, c));
                    Residval.add(WN.get(i, c));
                    int c1 = c + 1;
                    className.add("Chain" + c1);
                    stationName.add(this.model.getStations().get(i).getName());
                }
            }
        }
        NetworkAvgChainTable avgChainTable = new NetworkAvgChainTable(Qval, Uval, Rval, Residval, ArvR, Tval);
        avgChainTable.setOptions(this.options);
        avgChainTable.setStationNames(stationName);

        java.util.List<String> chainNames = new ArrayList<>();
        java.util.List<String> inChainNames = new ArrayList<>();
        for (int i = 0; i < M; i++) {
            for (int c = 0; c < this.sn.nchains; c++) {
                chainNames.add("Chain" + (c + 1));
                Matrix inchain = sn.inchain.get(c);
                String chainMembers = "(";
                for (int j = 0; j < inchain.length(); j++) {
                    int r = (int) inchain.get(j);
                    if (j == 0) {
                        chainMembers = chainMembers.concat(sn.classnames.get(r));
                    } else {
                        chainMembers = chainMembers.concat(" " + sn.classnames.get(r));
                    }
                }
                inChainNames.add(chainMembers + ")");
            }
        }
        avgChainTable.setChainNames(chainNames);
        avgChainTable.setInChainNames(inChainNames);

        return avgChainTable;
    }

    /**
     * Returns a table of average station metrics aggregated by job chains using specified handles and keepDisabled option.
     *
     * @param avgHandles custom handles for performance metrics
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getAvgChainTable(SolverAvgHandles avgHandles, boolean keepDisabled) {
        assertNetworkModel("getAvgChainTable");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            return getAvgChainTable(keepDisabled);
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    /**
     * Returns a table of average station metrics aggregated by job chains using individual handles and keepDisabled option.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getAvgChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        assertNetworkModel("getAvgChainTable");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        return getAvgChainTable(customHandles, keepDisabled);
    }

    /**
     * Alias for getAvgChainTable().
     *
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getChainAvgT() {
        return getAvgChainTable();
    }

    /**
     * Alias for getAvgChainTable(boolean keepDisabled).
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getChainAvgT(boolean keepDisabled) {
        return getAvgChainTable(keepDisabled);
    }

    /**
     * Alias for getAvgChainTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getChainAvgT(SolverAvgHandles avgHandles) {
        return getAvgChainTable(avgHandles);
    }

    /**
     * Alias for getAvgChainTable(SolverAvgHandles avgHandles, boolean keepDisabled).
     *
     * @param avgHandles the average handles to use
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getChainAvgT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgChainTable(avgHandles, keepDisabled);
    }

    /**
     * Alias for getAvgChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getChainAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgChainTable(Q, U, R, W, T, A);
    }

    /**
     * Alias for getAvgChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable getChainAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgChainTable(Q, U, R, W, T, A, keepDisabled);
    }

    /**
     * Alias for getAvgChainTable().
     *
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable chainAvgT() {
        return getAvgChainTable();
    }

    /**
     * Alias for getAvgChainTable(boolean keepDisabled).
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable chainAvgT(boolean keepDisabled) {
        return getAvgChainTable(keepDisabled);
    }

    /**
     * Alias for getAvgChainTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable chainAvgT(SolverAvgHandles avgHandles) {
        return getAvgChainTable(avgHandles);
    }

    /**
     * Alias for getAvgChainTable(SolverAvgHandles avgHandles, boolean keepDisabled).
     *
     * @param avgHandles the average handles to use
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable chainAvgT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgChainTable(avgHandles, keepDisabled);
    }

    /**
     * Alias for getAvgChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable chainAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgChainTable(Q, U, R, W, T, A);
    }

    /**
     * Alias for getAvgChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable chainAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgChainTable(Q, U, R, W, T, A, keepDisabled);
    }

    // aCT aliases for getAvgChainTable
    /**
     * Alias for getAvgChainTable().
     *
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable aCT() {
        return getAvgChainTable();
    }

    /**
     * Alias for getAvgChainTable(boolean keepDisabled).
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable aCT(boolean keepDisabled) {
        return getAvgChainTable(keepDisabled);
    }

    /**
     * Alias for getAvgChainTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable aCT(SolverAvgHandles avgHandles) {
        return getAvgChainTable(avgHandles);
    }

    /**
     * Alias for getAvgChainTable(SolverAvgHandles avgHandles, boolean keepDisabled).
     *
     * @param avgHandles the average handles to use
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable aCT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgChainTable(avgHandles, keepDisabled);
    }

    /**
     * Alias for getAvgChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable aCT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgChainTable(Q, U, R, W, T, A);
    }

    /**
     * Alias for getAvgChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station metrics organized by chains
     */
    public NetworkAvgChainTable aCT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgChainTable(Q, U, R, W, T, A, keepDisabled);
    }

    /**
     * Returns the steady-state average performance metric handles.
     *
     * @return the average handles object
     */
    public SolverAvgHandles getAvgHandles() {
        return this.avgHandles;
    }

    /**
     * Sets the steady-state average performance metric handles.
     *
     * @param handles the average handles to set
     */
    public void setAvgHandles(SolverAvgHandles handles) {
        this.avgHandles = handles;
    }


    // NOTE: the following LINE methods have not been migrated to JLINE
    // a) updateModel() - model is public and therefore no need for setter
    // b) all methods that are "not supported by this solver" - lack of existing method will suffice
    // rather than dedicated warning that method is not applicable

    /**
     * Computes average performance metrics at steady-state for all nodes.
     * Aggregates station-level metrics to node-level metrics.
     *
     * @return solver result containing node-level average metrics
     */
    public SolverResult getAvgNode() {
        assertNetworkModel("getAvgNode");
        if (this.avgHandles == null || this.avgHandles.Q == null || this.avgHandles.U == null || this.avgHandles.R == null ||
                this.avgHandles.T == null || this.avgHandles.A == null) {
            reset();
        }
        this.avgHandles = model.getAvgHandles();
        SolverResult result = getAvg();

        SolverResult noderesult = new SolverResult();
        int I = sn.nnodes;  // Physical nodes only
        int M = sn.nstations;
        int R = sn.nclasses;
        int C = sn.nchains;
        int F = sn.nregions;  // Number of FCR virtual nodes

        // Total nodes includes physical nodes + FCR virtual nodes
        int totalNodes = I + F;

        Matrix QNn = Matrix.zeros(totalNodes, R);
        Matrix UNn = Matrix.zeros(totalNodes, R);
        Matrix RNn = Matrix.zeros(totalNodes, R);
        Matrix WNn = Matrix.zeros(totalNodes, R);
        for (int ist = 0; ist < M; ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            for (int r = 0; r < R; r++) {
                QNn.set(ind, r, result.QN.get(ist, r));
                UNn.set(ind, r, result.UN.get(ist, r));
                RNn.set(ind, r, result.RN.get(ist, r));
                WNn.set(ind, r, result.WN.get(ist, r));
            }
        }

        AvgHandle T = getAvgTputHandles();
        Matrix ANn = snGetNodeArvRFromTput(sn, result.TN, T, result.AN);
        Matrix TNn = snGetNodeTputFromTput(sn, result.TN, T, ANn);

        // A cache leaves its hit/miss routing as NaN until it is solved, so the node visits split the read flow
        // evenly; re-derive the arrivals at the non-station nodes a cache feeds (ClassSwitch, Sink, a further
        // Cache) from its solved hit/miss throughput along rtnodes, then the node throughputs from those
        // arrivals. A cache feeding a cache needs one pass per level, so iterate to the fixed point.
        for (int pass = 0; pass < I; pass++) {
            boolean changed = false;
            for (int cacheInd = 0; cacheInd < I; cacheInd++) {
                if (sn.nodetype.get(cacheInd) != NodeType.Cache) continue;
                CacheNodeParam cnp = (CacheNodeParam) sn.nodeparam.get(sn.nodes.get(cacheInd));
                for (int ind = 0; ind < I; ind++) {
                    if (ind == cacheInd || sn.nodeToStation.get(ind) >= 0) continue;
                    for (int s = 0; s < R; s++) {
                        double arv = 0;
                        boolean fed = false;
                        for (int c = 0; c < R; c++) {
                            // hit/miss classes are 0-based, -1 = unset
                            boolean isOut = (cnp.hitclass != null && !cnp.hitclass.findNumber((double) c).isEmpty())
                                    || (cnp.missclass != null && !cnp.missclass.findNumber((double) c).isEmpty());
                            if (!isOut) continue;
                            double p = sn.rtnodes.get(cacheInd * R + c, ind * R + s);
                            if (p > 0) {
                                arv += TNn.get(cacheInd, c) * p;
                                fed = true;
                            }
                        }
                        if (fed && Math.abs(ANn.get(ind, s) - arv) > GlobalConstants.FineTol * Math.max(1.0, arv)) {
                            ANn.set(ind, s, arv);
                            changed = true;
                        }
                    }
                }
            }
            if (!changed) break;
            TNn = snGetNodeTputFromTput(sn, result.TN, T, ANn);
        }
        // The station arrivals were derived from routing that still split each read evenly; with the node
        // throughputs settled, re-derive them by flow balance into each station.
        if (sn.nodetype.contains(NodeType.Cache)) {
            for (int ist = 0; ist < sn.nstations; ist++) {
                int ind = (int) sn.stationToNode.get(ist);
                if (sn.nodetype.get(ind) == NodeType.Source) continue;
                for (int r = 0; r < R; r++) {
                    double arv = 0;
                    for (int j = 0; j < I; j++) {
                        for (int s = 0; s < R; s++) {
                            double p = sn.rtnodes.get(j * R + s, ind * R + r);
                            if (p > 0) arv += TNn.get(j, s) * p;
                        }
                    }
                    ANn.set(ind, r, arv);
                }
            }
        }

        // Extend ANn and TNn to include FCR rows
        if (F > 0) {
            Matrix ANnExtended = Matrix.zeros(totalNodes, R);
            Matrix TNnExtended = Matrix.zeros(totalNodes, R);
            for (int i = 0; i < I; i++) {
                for (int r = 0; r < R; r++) {
                    ANnExtended.set(i, r, ANn.get(i, r));
                    TNnExtended.set(i, r, TNn.get(i, r));
                }
            }
            ANn = ANnExtended;
            TNn = TNnExtended;
        }

        // Merge FCR metrics into node matrices at FCR node indices
        if (result.QNfcr != null && F > 0) {
            for (int f = 0; f < F; f++) {
                int fcrNodeIdx = I + f;  // FCR indices start after physical nodes
                for (int r = 0; r < R; r++) {
                    QNn.set(fcrNodeIdx, r, result.QNfcr.get(f, r));
                    UNn.set(fcrNodeIdx, r, result.UNfcr.get(f, r));
                    RNn.set(fcrNodeIdx, r, result.RNfcr.get(f, r));
                    WNn.set(fcrNodeIdx, r, result.WNfcr.get(f, r));
                    TNn.set(fcrNodeIdx, r, result.TNfcr.get(f, r));
                    ANn.set(fcrNodeIdx, r, result.ANfcr.get(f, r));
                }
            }
        }

        noderesult.QN = QNn;
        noderesult.UN = UNn;
        noderesult.RN = RNn;
        noderesult.TN = TNn;
        noderesult.AN = ANn;
        noderesult.WN = WNn;
        return noderesult;
    }

    // ========== State Probability Methods (Abstract - to be implemented by subclasses) ==========

    /**
     * Returns average node arrival rates aggregated by job chains.
     *
     * @return matrix of node arrival rates [nodes x chains]
     */
    public Matrix getAvgNodeArvRChain() {
        assertNetworkModel("getAvgNodeArvRChain");
        int C = sn.nchains;
        Matrix ANclass = getAvgNode().AN;
        Matrix AN = new Matrix(sn.nnodes, C);
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nnodes; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    AN.set(i, c, AN.get(i, c) + ANclass.get(i, k));
                }
            }
        }
        return AN;
    }

    /**
     * Returns average node metrics aggregated by job chains.
     *
     * @return solver result with node metrics aggregated by chains
     */
    public SolverResult getAvgNodeChain() {
        assertNetworkModel("getAvgNodeChain");
        SolverResult res = new SolverResult();
        res.QN = this.getAvgNodeQLenChain();
        res.UN = this.getAvgNodeUtilChain();
        res.RN = this.getAvgNodeRespTChain();
        res.TN = this.getAvgNodeTputChain();
        res.AN = this.getAvgNodeArvRChain();
        res.WN = this.getAvgNodeResidTChain();
        // NOT stored in this.result: that holds the (station x class) solution every other getter reads, and
        // overwriting it with (node x chain) matrices broke a later getAvgNodeTable or getAvgTable
        return res;
    }

    /**
     * Returns a table of average node metrics aggregated by chains.
     *
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getAvgNodeChainTable() {
        assertNetworkModel("getAvgNodeChainTable");
        return jline.io.LineResultRecorder.around(this, "nodechain", () -> getAvgNodeChainTableImpl());
    }

    /**
     * Body of {@link #getAvgNodeChainTable()}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgNodeChainTable getAvgNodeChainTableImpl() {

        this.sn = model.getStruct(true);

        boolean keepDisabled = false;
        this.avgHandles = model.getAvgHandles();

        int I = sn.nnodes;
        int M = sn.nstations;
        int C = sn.nchains;

        SolverResult chainres = this.result;
        try {
            if (!isInf(options.timespan[1]) && !Double.isNaN(options.timespan[1])) {
                this.tranHandles = model.getTranHandles();
                //getTranAvg();
            } else {
                chainres = getAvgNodeChain();
            }
        } catch (Exception e) {
            line_error(LineException.errorIdOf(e), mfilename(new Object() {
            }), "Unable to compute results for AvgNodeChainTable: " + e.getMessage(), e);
            return null;
        }

        Matrix QN = chainres.QN;
        Matrix UN = chainres.UN;
        Matrix RN = chainres.RN;
        Matrix TN = chainres.TN;
        Matrix AN = chainres.AN;
        Matrix WN = chainres.WN;

        if (QN == null || QN.isEmpty()) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgNodeChainTable.");
            return null;
        }

        if (!keepDisabled) {

            List<Double> Qval = new ArrayList<>();
            List<Double> Uval = new ArrayList<>();
            List<Double> Rval = new ArrayList<>();
            List<Double> Tval = new ArrayList<>();
            List<Double> ArvR = new ArrayList<>();
            List<Double> Residval = new ArrayList<>();
            List<String> className = new ArrayList<>();
            List<String> nodeName = new ArrayList<>();

            for (int i = 0; i < I; i++) {
                for (int c = 0; c < C; c++) {
                    //if (QN.get(i, c) + UN.get(i, c) + RN.get(i, c) + TN.get(i, c) > 0) {
                    Qval.add(QN.get(i, c));
                    Uval.add(UN.get(i, c));
                    Rval.add(RN.get(i, c));
                    ArvR.add(AN.get(i, c));
                    Tval.add(TN.get(i, c));
                    Residval.add(WN.get(i, c));
                    int c1 = c + 1;
                    className.add("Chain" + c1);
                    nodeName.add(this.model.getNodes().get(i).getName());
                    //}
                }
            }
            NetworkAvgNodeChainTable avgNodeChainTable = new NetworkAvgNodeChainTable(Qval, Uval, Rval, Residval, ArvR, Tval);
            avgNodeChainTable.setOptions(this.options);
            avgNodeChainTable.setNodeNames(nodeName);

            java.util.List<String> chainNames = new ArrayList<>();
            java.util.List<String> inChainNames = new ArrayList<>();
            for (int i = 0; i < I; i++) {
                for (int c = 0; c < this.sn.nchains; c++) {
                    chainNames.add("Chain" + (c + 1));
                    Matrix inchain = sn.inchain.get(c);
                    String chainMembers = "(";
                    for (int j = 0; j < inchain.length(); j++) {
                        int r = (int) inchain.get(j);
                        if (j == 0) {
                            chainMembers = chainMembers.concat(sn.classnames.get(r));
                        } else {
                            chainMembers = chainMembers.concat(" " + sn.classnames.get(r));
                        }
                    }
                    inChainNames.add(chainMembers + ")");
                }
            }
            avgNodeChainTable.setChainNames(chainNames);
            avgNodeChainTable.setInChainNames(inChainNames);

            return avgNodeChainTable;
        } else {
            // Keep all entries including disabled ones (keepDisabled == true)
            List<Double> Qval = new ArrayList<>();
            List<Double> Uval = new ArrayList<>();
            List<Double> Rval = new ArrayList<>();
            List<Double> Tval = new ArrayList<>();
            List<Double> ArvR = new ArrayList<>();
            List<Double> Residval = new ArrayList<>();
            List<String> className = new ArrayList<>();
            List<String> nodeName = new ArrayList<>();

            for (int i = 0; i < M; i++) {
                for (int c = 0; c < C; c++) {
                    // Include all entries regardless of their values
                    Qval.add(QN.get(i, c));
                    Uval.add(UN.get(i, c));
                    Rval.add(RN.get(i, c));
                    ArvR.add(AN.get(i, c));
                    Tval.add(TN.get(i, c));
                    Residval.add(WN.get(i, c));
                    int c1 = c + 1;
                    className.add("Chain" + c1);
                    nodeName.add(this.model.getNodes().get(i).getName());
                }
            }
            NetworkAvgNodeChainTable avgNodeChainTable = new NetworkAvgNodeChainTable(Qval, Uval, Rval, Residval, ArvR, Tval);
            avgNodeChainTable.setOptions(this.options);
            avgNodeChainTable.setNodeNames(nodeName);

            java.util.List<String> chainNames = new ArrayList<>();
            java.util.List<String> inChainNames = new ArrayList<>();
            for (int i = 0; i < M; i++) {
                for (int c = 0; c < this.sn.nchains; c++) {
                    chainNames.add("Chain" + (c + 1));
                    Matrix inchain = sn.inchain.get(c);
                    String chainMembers = "(";
                    for (int j = 0; j < inchain.length(); j++) {
                        int r = (int) inchain.get(j);
                        if (j == 0) {
                            chainMembers = chainMembers.concat(sn.classnames.get(r));
                        } else {
                            chainMembers = chainMembers.concat(" " + sn.classnames.get(r));
                        }
                    }
                    inChainNames.add(chainMembers + ")");
                }
            }
            avgNodeChainTable.setChainNames(chainNames);
            avgNodeChainTable.setInChainNames(inChainNames);

            return avgNodeChainTable;
        }
    }

    /**
     * Returns a table of average node metrics aggregated by chains using specified handles.
     *
     * @param avgHandles custom handles for performance metrics
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getAvgNodeChainTable(SolverAvgHandles avgHandles) {
        assertNetworkModel("getAvgNodeChainTable");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            return getAvgNodeChainTable();
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    /**
     * Returns a table of average node metrics aggregated by chains using individual handles.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getAvgNodeChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        assertNetworkModel("getAvgNodeChainTable");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        return getAvgNodeChainTable(customHandles);
    }

    /**
     * Returns a table of average node metrics aggregated by chains with keepDisabled option.
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getAvgNodeChainTable(boolean keepDisabled) {
        assertNetworkModel("getAvgNodeChainTable");
        return jline.io.LineResultRecorder.around(this, "nodechain", () -> getAvgNodeChainTableImpl(keepDisabled));
    }

    /**
     * Body of {@link #getAvgNodeChainTable(boolean)}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgNodeChainTable getAvgNodeChainTableImpl(boolean keepDisabled) {
        // Implement keepDisabled functionality
        this.sn = model.getStruct(true);
        this.avgHandles = model.getAvgHandles();

        int M = sn.nnodes;
        int C = sn.nchains;

        SolverResult chainres = this.result;
        try {
            if (!isInf(options.timespan[1]) && !Double.isNaN(options.timespan[1])) {
                this.tranHandles = model.getTranHandles();
                //getTranAvg();
            } else {
                chainres = getAvgNodeChain();
            }
        } catch (Exception e) {
            line_error(LineException.errorIdOf(e), mfilename(new Object() {
            }), "Unable to compute results for AvgNodeChainTable: " + e.getMessage(), e);
            return null;
        }

        Matrix QN = chainres.QN;
        Matrix UN = chainres.UN;
        Matrix RN = chainres.RN;
        Matrix TN = chainres.TN;
        Matrix AN = chainres.AN;
        Matrix WN = chainres.WN;

        if (QN == null || QN.isEmpty()) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgNodeChainTable.");
            return null;
        }

        List<Double> Qval = new ArrayList<>();
        List<Double> Uval = new ArrayList<>();
        List<Double> Rval = new ArrayList<>();
        List<Double> Tval = new ArrayList<>();
        List<Double> ArvR = new ArrayList<>();
        List<Double> Residval = new ArrayList<>();
        List<String> className = new ArrayList<>();
        List<String> nodeName = new ArrayList<>();

        for (int i = 0; i < M; i++) {
            for (int c = 0; c < C; c++) {
                // Include entry based on keepDisabled flag
                if (keepDisabled || (QN.get(i, c) + UN.get(i, c) + RN.get(i, c) + TN.get(i, c) + AN.get(i, c) + WN.get(i, c) > 0)) {
                    Qval.add(QN.get(i, c));
                    Uval.add(UN.get(i, c));
                    Rval.add(RN.get(i, c));
                    ArvR.add(AN.get(i, c));
                    Tval.add(TN.get(i, c));
                    Residval.add(WN.get(i, c));
                    int c1 = c + 1;
                    className.add("Chain" + c1);
                    nodeName.add(this.model.getNodes().get(i).getName());
                }
            }
        }
        NetworkAvgNodeChainTable avgNodeChainTable = new NetworkAvgNodeChainTable(Qval, Uval, Rval, Residval, ArvR, Tval);
        avgNodeChainTable.setOptions(this.options);
        avgNodeChainTable.setNodeNames(nodeName);

        java.util.List<String> chainNames = new ArrayList<>();
        java.util.List<String> inChainNames = new ArrayList<>();
        for (int i = 0; i < M; i++) {
            for (int c = 0; c < this.sn.nchains; c++) {
                chainNames.add("Chain" + (c + 1));
                Matrix inchain = sn.inchain.get(c);
                String chainMembers = "(";
                for (int j = 0; j < inchain.length(); j++) {
                    int r = (int) inchain.get(j);
                    if (j == 0) {
                        chainMembers = chainMembers.concat(sn.classnames.get(r));
                    } else {
                        chainMembers = chainMembers.concat(" " + sn.classnames.get(r));
                    }
                }
                inChainNames.add(chainMembers + ")");
            }
        }
        avgNodeChainTable.setChainNames(chainNames);
        avgNodeChainTable.setInChainNames(inChainNames);

        return avgNodeChainTable;
    }

    /**
     * Returns a table of average node metrics aggregated by chains using specified handles and keepDisabled option.
     *
     * @param avgHandles custom handles for performance metrics
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getAvgNodeChainTable(SolverAvgHandles avgHandles, boolean keepDisabled) {
        assertNetworkModel("getAvgNodeChainTable");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            return getAvgNodeChainTable(keepDisabled);
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    /**
     * Returns a table of average node metrics aggregated by chains using individual handles and keepDisabled option.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getAvgNodeChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        assertNetworkModel("getAvgNodeChainTable");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        return getAvgNodeChainTable(customHandles, keepDisabled);
    }

    /**
     * Alias for getAvgNodeChainTable().
     *
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getNodeChainAvgT() {
        return getAvgNodeChainTable();
    }

    /**
     * Alias for getAvgNodeChainTable(boolean keepDisabled).
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getNodeChainAvgT(boolean keepDisabled) {
        return getAvgNodeChainTable(keepDisabled);
    }

    /**
     * Alias for getAvgNodeChainTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getNodeChainAvgT(SolverAvgHandles avgHandles) {
        return getAvgNodeChainTable(avgHandles);
    }

    /**
     * Alias for getAvgNodeChainTable(SolverAvgHandles avgHandles, boolean keepDisabled).
     *
     * @param avgHandles the average handles to use
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getNodeChainAvgT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgNodeChainTable(avgHandles, keepDisabled);
    }

    /**
     * Alias for getAvgNodeChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getNodeChainAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgNodeChainTable(Q, U, R, W, T, A);
    }

    /**
     * Alias for getAvgNodeChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable getNodeChainAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgNodeChainTable(Q, U, R, W, T, A, keepDisabled);
    }

    /**
     * Alias for getAvgNodeChainTable().
     *
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable nodeChainAvgT() {
        return getAvgNodeChainTable();
    }

    /**
     * Alias for getAvgNodeChainTable(boolean keepDisabled).
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable nodeChainAvgT(boolean keepDisabled) {
        return getAvgNodeChainTable(keepDisabled);
    }

    /**
     * Alias for getAvgNodeChainTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable nodeChainAvgT(SolverAvgHandles avgHandles) {
        return getAvgNodeChainTable(avgHandles);
    }

    /**
     * Alias for getAvgNodeChainTable(SolverAvgHandles avgHandles, boolean keepDisabled).
     *
     * @param avgHandles the average handles to use
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable nodeChainAvgT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgNodeChainTable(avgHandles, keepDisabled);
    }

    /**
     * Alias for getAvgNodeChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable nodeChainAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgNodeChainTable(Q, U, R, W, T, A);
    }

    /**
     * Alias for getAvgNodeChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable nodeChainAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgNodeChainTable(Q, U, R, W, T, A, keepDisabled);
    }

    /**
     * Short alias for getAvgNodeChainTable().
     *
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable aNCT() {
        return getAvgNodeChainTable();
    }

    /**
     * Short alias for getAvgNodeChainTable(boolean keepDisabled).
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable aNCT(boolean keepDisabled) {
        return getAvgNodeChainTable(keepDisabled);
    }

    /**
     * Short alias for getAvgNodeChainTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable aNCT(SolverAvgHandles avgHandles) {
        return getAvgNodeChainTable(avgHandles);
    }

    /**
     * Short alias for getAvgNodeChainTable(SolverAvgHandles avgHandles, boolean keepDisabled).
     *
     * @param avgHandles the average handles to use
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable aNCT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgNodeChainTable(avgHandles, keepDisabled);
    }

    /**
     * Short alias for getAvgNodeChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable aNCT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgNodeChainTable(Q, U, R, W, T, A);
    }

    /**
     * Short alias for getAvgNodeChainTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics organized by job chains
     */
    public NetworkAvgNodeChainTable aNCT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgNodeChainTable(Q, U, R, W, T, A, keepDisabled);
    }

    /**
     * Returns average node queue lengths aggregated by job chains.
     *
     * @return matrix of node queue lengths [nodes x chains]
     */
    public Matrix getAvgNodeQLenChain() {
        assertNetworkModel("getAvgNodeQLenChain");
        int C = sn.nchains;
        Matrix QNclass = getAvgNode().QN;
        Matrix QN = new Matrix(sn.nnodes, C);
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nnodes; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    QN.set(i, c, QN.get(i, c) + QNclass.get(i, k));
                }
            }
        }
        return QN;
    }

    // ========== Sampling Methods (Abstract - to be implemented by subclasses) ==========

    /**
     * Returns average node residence times aggregated by job chains.
     *
     * @return matrix of node residence times [nodes x chains]
     */
    public Matrix getAvgNodeResidTChain() {
        assertNetworkModel("getAvgNodeResidTChain");
        int C = sn.nchains;
        Matrix WNclass = getAvgNode().WN;
        Matrix WN = new Matrix(sn.nnodes, C);
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nnodes; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    // a residence time already carries the visits, so the chain's is the plain sum over its
                    // classes, as in getAvgResidTChain; weighting it by alpha counted the visits twice
                    if (sn.isstation.get(i) == 1)
                        WN.set(i, c, WN.get(i, c) + WNclass.get(i, k));
                }
            }
        }
        return WN;
    }

    /**
     * Returns average node response times aggregated by job chains.
     *
     * @return matrix of node response times [nodes x chains]
     */
    public Matrix getAvgNodeRespTChain() {
        assertNetworkModel("getAvgNodeRespTChain");
        int C = sn.nchains;
        Matrix RNclass = getAvgNode().RN;
        Matrix RN = new Matrix(sn.nnodes, C);
        Matrix alpha = snGetDemandsChain(sn).alpha;
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nnodes; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    // alpha is station-indexed: a Router or ClassSwitch ahead of a station shifts the two index spaces
                    if (sn.isstation.get(i) == 1)
                        RN.set(i, c, RN.get(i, c) + RNclass.get(i, k) * alpha.get((int) sn.nodeToStation.get(i), k));
                }
            }
        }
        return RN;
    }

    /**
     * Returns a table of average node metrics organized by job classes.
     *
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getAvgNodeTable() {
        assertNetworkModel("getAvgNodeTable");
        return jline.io.LineResultRecorder.around(this, "node", () -> getAvgNodeTableImpl());
    }

    /**
     * Body of {@link #getAvgNodeTable()}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgNodeTable getAvgNodeTableImpl() {

        this.sn = model.getStruct(true);

        boolean keepDisabled = false;
        this.avgHandles = model.getAvgHandles();

        // Total nodes includes physical nodes + FCR virtual nodes
        int I = sn.nnodes + sn.nregions;
        int K = sn.nclasses;

        // Auxiliary retrieval classes (created internally by Cache.setRetrievalSystem
        // to model the delayed-hit retrieval system) are hidden from the node table.
        boolean[] hiddenClass = new boolean[K];
        for (int i = 0; i < sn.nnodes; i++) {
            if (sn.nodetype.get(i) == NodeType.Cache) {
                CacheNodeParam cnp = (CacheNodeParam) sn.nodeparam.get(sn.nodes.get(i));
                if (cnp != null && cnp.retrievalClassIndices != null) {
                    for (Integer rci : cnp.retrievalClassIndices) {
                        if (rci != null && rci >= 0 && rci < K) hiddenClass[rci] = true;
                    }
                }
            }
        }

        SolverResult noderesult = null;
        try {
            if (!isInf(options.timespan[1]) && !Double.isNaN(options.timespan[1])) {
                this.tranHandles = model.getTranHandles();
                //getTranAvg();
            } else {
                noderesult = getAvgNode();
            }
        } catch (Exception e) {
            line_error(LineException.errorIdOf(e), mfilename(new Object() {
            }), "Unable to compute results for AvgNodeTable: " + e.getMessage(), e);
            return null;
        }

        // Check if noderesult is null before accessing its fields
        if (noderesult == null) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results - solver execution failed or did not complete.");
            return null;
        }

        Matrix QN = noderesult.QN;
        Matrix UN = noderesult.UN;
        Matrix RN = noderesult.RN;
        Matrix WN = noderesult.WN;
        Matrix TN = noderesult.TN;
        Matrix AN = noderesult.AN;

        if (QN == null || QN.isEmpty()) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgNodeTable.");
            return null;
        }

        if (!keepDisabled) {
            Matrix V = new Matrix(sn.nnodes, K);
            for (int i = 0; i < sn.nodevisits.size(); i++) {
                V = V.add(1, sn.nodevisits.get(i));
            }
            if (V.isEmpty()) { // SSA
                // Implementation for SSA: sum all chain visits across all chains
                for (Integer chainIndex : sn.nodevisits.keySet()) {
                    Matrix chainVisits = sn.nodevisits.get(chainIndex);
                    if (chainVisits != null) {
                        V = V.add(1.0, chainVisits);
                    }
                }
            }

            List<Double> Qval = new ArrayList<>();
            List<Double> Uval = new ArrayList<>();
            List<Double> Rval = new ArrayList<>();
            List<Double> Tval = new ArrayList<>();
            List<Double> ArvR = new ArrayList<>();
            List<Double> Residval = new ArrayList<>();
            List<String> className = new ArrayList<>();
            List<String> nodeName = new ArrayList<>();
            for (int i = 0; i < I; i++) {
                for (int k = 0; k < K; k++) {
                    if (hiddenClass[k]) {
                        continue; // auxiliary retrieval class - omit from node table
                    }
                    int c = -1;
                    for (int row = 0; row < sn.chains.getNumRows(); row++) {
                        if (sn.chains.get(row, k) > 0) {
                            c = row;
                            break;
                        }
                    }
                    Qval.add(QN.get(i, k));
                    Uval.add(UN.get(i, k));
                    Rval.add(RN.get(i, k));
                    ArvR.add(AN.get(i, k));
                    Tval.add(TN.get(i, k));
                    className.add(model.getClasses().get(k).getName());
                    nodeName.add(sn.nodenames.get(i));
                    Residval.add(WN.get(i, k));
                }
            }
            NetworkAvgNodeTable avgTable = new NetworkAvgNodeTable(Qval, Uval, Rval, Residval, ArvR, Tval);
            avgTable.setOptions(this.options);
            avgTable.setClassNames(className);
            avgTable.setNodeNames(nodeName);

            return avgTable;
        } else {
            // Keep all entries including disabled ones (keepDisabled == true)
            Matrix V = new Matrix(sn.nnodes, K);
            for (int i = 0; i < sn.nodevisits.size(); i++) {
                V = V.add(1, sn.nodevisits.get(i));
            }
            if (V.isEmpty()) { // SSA
                // Implementation for SSA: sum all chain visits across all chains
                for (Integer chainIndex : sn.nodevisits.keySet()) {
                    Matrix chainVisits = sn.nodevisits.get(chainIndex);
                    if (chainVisits != null) {
                        V = V.add(1.0, chainVisits);
                    }
                }
            }

            List<Double> Qval = new ArrayList<>();
            List<Double> Uval = new ArrayList<>();
            List<Double> Rval = new ArrayList<>();
            List<Double> Tval = new ArrayList<>();
            List<Double> ArvR = new ArrayList<>();
            List<Double> Residval = new ArrayList<>();
            List<String> className = new ArrayList<>();
            List<String> nodeName = new ArrayList<>();
            for (int i = 0; i < I; i++) {
                for (int k = 0; k < K; k++) {
                    // Include all entries regardless of their values
                    Qval.add(QN.get(i, k));
                    Uval.add(UN.get(i, k));
                    Rval.add(RN.get(i, k));
                    ArvR.add(AN.get(i, k));
                    Tval.add(TN.get(i, k));
                    className.add(model.getClasses().get(k).getName());
                    nodeName.add(sn.nodenames.get(i));
                    Residval.add(WN.get(i, k));
                }
            }
            NetworkAvgNodeTable avgTable = new NetworkAvgNodeTable(Qval, Uval, Rval, Residval, ArvR, Tval);
            avgTable.setOptions(this.options);
            avgTable.setClassNames(className);
            avgTable.setNodeNames(nodeName);

            return avgTable;
        }
    }

    /**
     * Returns a table of average node metrics organized by job classes using specified handles.
     *
     * @param avgHandles custom handles for performance metrics
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getAvgNodeTable(SolverAvgHandles avgHandles) {
        assertNetworkModel("getAvgNodeTable");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            return getAvgNodeTable();
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    // ========== Distribution Methods (Abstract - to be implemented by subclasses) ==========

    /**
     * Returns a table of average node metrics organized by job classes using individual handles.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getAvgNodeTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        assertNetworkModel("getAvgNodeTable");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        return getAvgNodeTable(customHandles);
    }

    /**
     * Returns a table of average node metrics organized by job classes with keepDisabled option.
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getAvgNodeTable(boolean keepDisabled) {
        assertNetworkModel("getAvgNodeTable");
        return jline.io.LineResultRecorder.around(this, "node", () -> getAvgNodeTableImpl(keepDisabled));
    }

    /**
     * Body of {@link #getAvgNodeTable(boolean)}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgNodeTable getAvgNodeTableImpl(boolean keepDisabled) {
        // Implement keepDisabled functionality
        this.sn = model.getStruct(true);
        this.avgHandles = model.getAvgHandles();

        // Total nodes includes physical nodes + FCR virtual nodes
        int I = sn.nnodes + sn.nregions;
        int K = sn.nclasses;

        SolverResult noderesult = null;
        try {
            if (!isInf(options.timespan[1]) && !Double.isNaN(options.timespan[1])) {
                this.tranHandles = model.getTranHandles();
                //getTranAvg();
            } else {
                noderesult = getAvgNode();
            }
        } catch (Exception e) {
            line_error(LineException.errorIdOf(e), mfilename(new Object() {
            }), "Unable to compute results for AvgNodeTable: " + e.getMessage(), e);
            return null;
        }

        if (noderesult == null) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results - solver execution failed or did not complete.");
            return null;
        }

        Matrix QN = noderesult.QN;
        Matrix UN = noderesult.UN;
        Matrix RN = noderesult.RN;
        Matrix WN = noderesult.WN;
        Matrix TN = noderesult.TN;
        Matrix AN = noderesult.AN;

        if (QN == null || QN.isEmpty()) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgNodeTable.");
            return null;
        }

        Matrix V = new Matrix(sn.nnodes, K);
        for (int i = 0; i < sn.nodevisits.size(); i++) {
            V = V.add(1, sn.nodevisits.get(i));
        }
        if (V.isEmpty()) { // SSA
            // Implementation for SSA: sum all chain visits across all chains
            for (Integer chainIndex : sn.nodevisits.keySet()) {
                Matrix chainVisits = sn.nodevisits.get(chainIndex);
                if (chainVisits != null) {
                    V = V.add(1.0, chainVisits);
                }
            }
        }

        // Auxiliary retrieval classes (created internally by Cache.setRetrievalSystem
        // to model the delayed-hit retrieval system) are hidden from the node table:
        // they are plumbing, not user-facing classes.
        boolean[] hiddenClass = new boolean[K];
        for (int i = 0; i < sn.nnodes; i++) {
            if (sn.nodetype.get(i) == NodeType.Cache) {
                CacheNodeParam cnp = (CacheNodeParam) sn.nodeparam.get(sn.nodes.get(i));
                if (cnp != null && cnp.retrievalClassIndices != null) {
                    for (Integer rci : cnp.retrievalClassIndices) {
                        if (rci != null && rci >= 0 && rci < K) hiddenClass[rci] = true;
                    }
                }
            }
        }

        List<Double> Qval = new ArrayList<>();
        List<Double> Uval = new ArrayList<>();
        List<Double> Rval = new ArrayList<>();
        List<Double> Tval = new ArrayList<>();
        List<Double> ArvR = new ArrayList<>();
        List<Double> Residval = new ArrayList<>();
        List<String> className = new ArrayList<>();
        List<String> nodeName = new ArrayList<>();
        for (int i = 0; i < I; i++) {
            for (int k = 0; k < K; k++) {
                if (hiddenClass[k]) {
                    continue; // auxiliary retrieval class - omit from node table
                }
                // Include entry based on keepDisabled flag
                if (keepDisabled || rowHasPositive(QN.get(i, k), UN.get(i, k), RN.get(i, k), TN.get(i, k), AN.get(i, k), WN.get(i, k))) {
                    Qval.add(QN.get(i, k));
                    Uval.add(UN.get(i, k));
                    Rval.add(RN.get(i, k));
                    ArvR.add(AN.get(i, k));
                    Tval.add(TN.get(i, k));
                    className.add(model.getClasses().get(k).getName());
                    nodeName.add(sn.nodenames.get(i));
                    Residval.add(WN.get(i, k));
                }
            }
        }
        NetworkAvgNodeTable avgTable = new NetworkAvgNodeTable(Qval, Uval, Rval, Residval, ArvR, Tval);
        avgTable.setOptions(this.options);
        avgTable.setClassNames(className);
        avgTable.setNodeNames(nodeName);

        return avgTable;
    }

    /**
     * Returns a table of detailed per-class cache performance metrics for every
     * Cache node: a total row (List=0) per cache+read class plus, where the solver
     * reports per-list hit probabilities and the cache has more than one list, one
     * row per cache list. Port of matlab getAvgCacheTable.m.
     *
     * @return cache performance table
     */
    public NetworkAvgCacheTable getAvgCacheTable() {
        assertNetworkModel("getAvgCacheTable");
        return jline.io.LineResultRecorder.around(this, "cache", () -> getAvgCacheTableImpl());
    }

    /**
     * Body of {@link #getAvgCacheTable()}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgCacheTable getAvgCacheTableImpl() {
        this.sn = model.getStruct(true);
        int K = sn.nclasses;

        List<Double> List_ = new ArrayList<>(), ListCap = new ArrayList<>(), Items = new ArrayList<>();
        List<Double> HitProb = new ArrayList<>(), DelayedHitProb = new ArrayList<>(), MissProb = new ArrayList<>();
        List<Double> HitRate = new ArrayList<>(), DelayedHitRate = new ArrayList<>(), MissRate = new ArrayList<>();
        List<Double> ArvR = new ArrayList<>(), Latency = new ArrayList<>(), Cost = new ArrayList<>();
        List<Double> Item = new ArrayList<>();
        List<String> nodeName = new ArrayList<>(), className = new ArrayList<>();

        boolean anyCache = false;
        for (int i = 0; i < sn.nnodes; i++) if (sn.nodetype.get(i) == NodeType.Cache) { anyCache = true; break; }
        if (anyCache) {
            SolverResult nr = getAvgNode();
            Matrix TNnode = nr.TN;
            // Source node index: the cache read-class arrival equals that class's
            // source throughput (every read request enters the cache).
            int srcNode = -1;
            for (int i = 0; i < sn.nnodes; i++) if (sn.nodetype.get(i) == NodeType.Source) { srcNode = i; break; }
            for (int ind = 0; ind < sn.nnodes; ind++) {
                if (sn.nodetype.get(ind) != NodeType.Cache) continue;
                CacheNodeParam np = (CacheNodeParam) sn.nodeparam.get(sn.nodes.get(ind));
                Cache cache = (Cache) model.getNodes().get(ind);
                Matrix hitclass = np.hitclass;
                Matrix missclass = np.missclass;
                Matrix itemcap = np.itemcap;
                int h = (itemcap == null) ? 0 : itemcap.length();
                double totcap = 0; for (int l = 0; l < h; l++) totcap += itemcap.get(l);
                int nitems = np.nitems;
                Matrix hitp = cache.getHitRatio(), missp = cache.getMissRatio();
                Matrix dhitp = cache.getDelayedHitRatio(), lat = cache.getResidT();
                Matrix hitplist = cache.getHitRatioByList();
                Matrix listcost = cache.getListCost();
                boolean haveCost = listcost != null && !listcost.isEmpty();
                double totcost = Double.NaN;
                if (haveCost) {
                    totcost = 0;
                    for (int l = 0; l < listcost.length(); l++) totcost += listcost.get(l);
                }
                for (int r = 0; r < K; r++) {
                    if (hitclass == null || r >= hitclass.length() || hitclass.get(r) < 0) continue; // -1 = not a reader
                    double ph = nanGetAt(hitp, r), pm = nanGetAt(missp, r), pd = nanGetAt(dhitp, r);
                    if (Double.isNaN(ph) && Double.isNaN(pm) && Double.isNaN(pd)) continue;
                    if (Double.isNaN(ph)) ph = 0; if (Double.isNaN(pm)) pm = 0; if (Double.isNaN(pd)) pd = 0;
                    // Read-class arrival into the cache equals that class's source
                    // throughput (every read request enters the cache). Robust across
                    // solvers, including simulators where delayed hits are not folded
                    // into the cache hit/miss throughput.
                    // A CLOSED read class has no source row: its requests are the cache's departures in the hit and miss classes.
                    double arvr = 0;
                    if (TNnode != null && Double.isInfinite(sn.njobs.get(r))) {
                        if (srcNode >= 0 && srcNode < TNnode.getNumRows() && r < TNnode.getNumCols()) {
                            arvr = TNnode.get(srcNode, r);
                        }
                    } else if (TNnode != null) {
                        int hc = (int) hitclass.get(r);
                        int mc = (missclass != null && r < missclass.length()) ? (int) missclass.get(r) : -1;
                        arvr = (hc >= 0 ? TNnode.get(ind, hc) : 0) + (mc >= 0 ? TNnode.get(ind, mc) : 0);
                    }
                    double latr = nanGetAt(lat, r);
                    // total row (List = 0). ArvR is the read-class arrival rate arvr itself,
                    // HitRate + DelayedHitRate + MissRate. ResidT = Z (the delayed-hit expected
                    // latency, eq:latency tot / retrieval_fpi_latency) is averaged over ALL read
                    // requests, hits waiting 0, so ArvR*ResidT = sum_i(phi_i+d_i), the mean number
                    // of requests in the retrieval system (fetch job included), by Little's law.
                    Integer itemr = (np.classitem == null) ? null : np.classitem.get(r);
                    double itemOf = (itemr == null) ? 0 : itemr;
                    Item.add(itemOf);
                    nodeName.add(sn.nodenames.get(ind)); className.add(model.getClasses().get(r).getName());
                    List_.add(0.0); ListCap.add(totcap); Items.add((double) nitems);
                    HitProb.add(ph); DelayedHitProb.add(pd); MissProb.add(pm);
                    HitRate.add(arvr * ph); DelayedHitRate.add(arvr * pd); MissRate.add(arvr * pm);
                    ArvR.add(arvr); Latency.add(latr); Cost.add(totcost);
                    // per-list rows (only when a multi-list breakdown is available)
                    boolean haveList = h > 1 && hitplist != null && r < hitplist.getNumRows();
                    if (haveList) {
                        boolean allNaN = true;
                        for (int l = 0; l < hitplist.getNumCols(); l++) if (!Double.isNaN(hitplist.get(r, l))) { allNaN = false; break; }
                        if (!allNaN) {
                            for (int l = 0; l < h; l++) {
                                double phl = (l < hitplist.getNumCols()) ? hitplist.get(r, l) : Double.NaN;
                                if (Double.isNaN(phl)) phl = 0;
                                double capl = (l < itemcap.length()) ? itemcap.get(l) : Double.NaN;
                                Item.add(itemOf);
                                nodeName.add(sn.nodenames.get(ind)); className.add(model.getClasses().get(r).getName());
                                List_.add((double) (l + 1)); ListCap.add(capl); Items.add((double) nitems);
                                HitProb.add(phl); DelayedHitProb.add(Double.NaN); MissProb.add(Double.NaN);
                                HitRate.add(arvr * phl); DelayedHitRate.add(Double.NaN); MissRate.add(Double.NaN);
                                double costl = (haveCost && l < listcost.length())
                                        ? listcost.get(l) : Double.NaN;
                                ArvR.add(arvr); Latency.add(Double.NaN); Cost.add(costl);
                            }
                        }
                    }
                }
            }
        }

        NetworkAvgCacheTable t = new NetworkAvgCacheTable(List_, ListCap, Items, HitProb, DelayedHitProb,
                MissProb, HitRate, DelayedHitRate, MissRate, ArvR, Latency, Cost, Item);
        t.setOptions(this.options);
        t.setNodeNames(nodeName);
        t.setClassNames(className);
        return t;
    }

    private static double nanGetAt(Matrix v, int r) {
        if (v == null || v.isEmpty() || r >= v.length()) return Double.NaN;
        return v.get(r);
    }

    /**
     * Returns a table of item-level cache occupancy: one row per Cache node,
     * item and cache list (level), with the steady-state probability the item
     * resides in that list. Populated only where the solver computes a per-item
     * distribution (the NC/MVA cache algorithms, isolated and integrated alike,
     * the delayed-hit retrieval algorithms, and SolverCTMC); the simulators leave
     * it empty. SolverCTMC reports the TIME-WEIGHTED (time-stationary) law, a state
     * reward of the exact stationary distribution, where the NC/MVA algorithms report
     * the EMBEDDED (per-request) law of the cache-content chain seen at request
     * instants; the two coincide only under PASTA, so they differ once service times
     * distinguish hits from misses.
     * DelayedHitQLen is the mean number of secondary requests waiting on the
     * in-flight fetch of the item (exact under SolverCTMC, NaN where not computed)
     * and DelayedHitQLenFull additionally counts the triggering request.
     * Port of matlab getAvgItemTable.m.
     *
     * @return item-level cache occupancy table
     */
    public NetworkAvgItemTable getAvgItemTable() {
        assertNetworkModel("getAvgItemTable");
        return jline.io.LineResultRecorder.around(this, "item", () -> getAvgItemTableImpl());
    }

    /**
     * Body of {@link #getAvgItemTable()}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgItemTable getAvgItemTableImpl() {
        this.sn = model.getStruct(true);

        List<Double> Item = new ArrayList<>(), List_ = new ArrayList<>();
        List<Double> ListCap = new ArrayList<>(), Prob = new ArrayList<>();
        List<Double> DHQ = new ArrayList<>(), DHQF = new ArrayList<>();
        List<String> nodeName = new ArrayList<>();

        boolean anyCache = false;
        for (int i = 0; i < sn.nnodes; i++) if (sn.nodetype.get(i) == NodeType.Cache) { anyCache = true; break; }
        if (anyCache) {
            getAvgNode(); // ensure solved so cache item probabilities are filled
            for (int ind = 0; ind < sn.nnodes; ind++) {
                if (sn.nodetype.get(ind) != NodeType.Cache) continue;
                CacheNodeParam np = (CacheNodeParam) sn.nodeparam.get(sn.nodes.get(ind));
                Cache cache = (Cache) model.getNodes().get(ind);
                Matrix itemcap = np.itemcap;
                int h = (itemcap == null) ? 0 : itemcap.length();
                Matrix itemprob = cache.getItemProb();
                Matrix dhq = cache.getDelayedHitQLen();
                Matrix dhqf = cache.getDelayedHitQLenFull();
                boolean hasProb = itemprob != null && !itemprob.isEmpty();
                boolean hasDhq = dhq != null && !dhq.isEmpty();
                // A solver may compute the per-item occupancy (NC/MVA), the delayed-hit
                // queue length (CTMC), or both; emit rows whenever either is available.
                if (h == 0 || (!hasProb && !hasDhq)) continue;
                int n = hasProb ? itemprob.getNumRows() : dhq.length();
                for (int i = 0; i < n; i++) {
                    for (int l = 0; l < h; l++) {
                        double p = (hasProb && l + 1 < itemprob.getNumCols()) ? itemprob.get(i, l + 1) : Double.NaN;
                        nodeName.add(sn.nodenames.get(ind));
                        Item.add((double) (i + 1));
                        List_.add((double) (l + 1));
                        ListCap.add(itemcap.get(l));
                        Prob.add(p);
                        DHQ.add(nanGetAt(dhq, i));
                        DHQF.add(nanGetAt(dhqf, i));
                    }
                }
            }
        }

        NetworkAvgItemTable t = new NetworkAvgItemTable(Item, List_, ListCap, Prob, DHQ, DHQF);
        t.setOptions(this.options);
        t.setNodeNames(nodeName);
        return t;
    }

    /**
     * Returns a table of average node metrics organized by job classes using specified handles and keepDisabled option.
     *
     * @param avgHandles custom handles for performance metrics
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getAvgNodeTable(SolverAvgHandles avgHandles, boolean keepDisabled) {
        assertNetworkModel("getAvgNodeTable");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            return getAvgNodeTable(keepDisabled);
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    /**
     * Returns a table of average node metrics organized by job classes using individual handles and keepDisabled option.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getAvgNodeTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        assertNetworkModel("getAvgNodeTable");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        return getAvgNodeTable(customHandles, keepDisabled);
    }

    /**
     * Alias for getAvgNodeTable().
     *
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getNodeAvgT() {
        return getAvgNodeTable();
    }

    /**
     * Alias for getAvgNodeTable(boolean keepDisabled).
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getNodeAvgT(boolean keepDisabled) {
        return getAvgNodeTable(keepDisabled);
    }

    /**
     * Alias for getAvgNodeTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getNodeAvgT(SolverAvgHandles avgHandles) {
        return getAvgNodeTable(avgHandles);
    }

    /**
     * Alias for getAvgNodeTable(SolverAvgHandles avgHandles, boolean keepDisabled).
     *
     * @param avgHandles the average handles to use
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getNodeAvgT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgNodeTable(avgHandles, keepDisabled);
    }

    /**
     * Alias for getAvgNodeTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getNodeAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgNodeTable(Q, U, R, W, T, A);
    }

    /**
     * Alias for getAvgNodeTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable getNodeAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgNodeTable(Q, U, R, W, T, A, keepDisabled);
    }

    /**
     * Alias for getAvgNodeTable().
     *
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable nodeAvgT() {
        return getAvgNodeTable();
    }

    /**
     * Alias for getAvgNodeTable(boolean keepDisabled).
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable nodeAvgT(boolean keepDisabled) {
        return getAvgNodeTable(keepDisabled);
    }

    /**
     * Alias for getAvgNodeTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable nodeAvgT(SolverAvgHandles avgHandles) {
        return getAvgNodeTable(avgHandles);
    }

    /**
     * Alias for getAvgNodeTable(SolverAvgHandles avgHandles, boolean keepDisabled).
     *
     * @param avgHandles the average handles to use
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable nodeAvgT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgNodeTable(avgHandles, keepDisabled);
    }

    /**
     * Alias for getAvgNodeTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable nodeAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgNodeTable(Q, U, R, W, T, A);
    }

    /**
     * Alias for getAvgNodeTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable nodeAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgNodeTable(Q, U, R, W, T, A, keepDisabled);
    }

    // aNT aliases for getAvgNodeTable
    /**
     * Alias for getAvgNodeTable().
     *
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable aNT() {
        return getAvgNodeTable();
    }

    /**
     * Alias for getAvgNodeTable(boolean keepDisabled).
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable aNT(boolean keepDisabled) {
        return getAvgNodeTable(keepDisabled);
    }

    /**
     * Alias for getAvgNodeTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable aNT(SolverAvgHandles avgHandles) {
        return getAvgNodeTable(avgHandles);
    }

    /**
     * Alias for getAvgNodeTable(SolverAvgHandles avgHandles, boolean keepDisabled).
     *
     * @param avgHandles the average handles to use
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable aNT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgNodeTable(avgHandles, keepDisabled);
    }

    /**
     * Alias for getAvgNodeTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable aNT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgNodeTable(Q, U, R, W, T, A);
    }

    /**
     * Alias for getAvgNodeTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing node-level metrics for each class
     */
    public NetworkAvgNodeTable aNT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgNodeTable(Q, U, R, W, T, A, keepDisabled);
    }

    /**
     * Returns average node throughputs aggregated by job chains.
     *
     * @return matrix of node throughputs [nodes x chains]
     */
    public Matrix getAvgNodeTputChain() {
        assertNetworkModel("getAvgNodeTputChain");
        int C = sn.nchains;
        Matrix TNclass = getAvgNode().TN;
        Matrix TN = new Matrix(sn.nnodes, C);
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nnodes; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    TN.set(i, c, TN.get(i, c) + TNclass.get(i, k));
                }
            }
        }
        return TN;
    }

    /**
     * Returns average node utilizations aggregated by job chains.
     *
     * @return matrix of node utilizations [nodes x chains]
     */
    public Matrix getAvgNodeUtilChain() {
        assertNetworkModel("getAvgNodeUtilChain");
        int C = sn.nchains;
        Matrix UNclass = getAvgNode().UN;
        Matrix UN = new Matrix(sn.nnodes, C);
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nnodes; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    UN.set(i, c, UN.get(i, c) + UNclass.get(i, k));
                }
            }
        }
        return UN;
    }

    /**
     * Computes and returns average queue lengths at steady-state.
     * If results are not available, triggers solver execution.
     *
     * @return matrix of average queue lengths [stations x classes]
     */
    public Matrix getAvgQLen() {
        assertNetworkModel("getAvgQLen");
        if (!this.hasResults()) {
            this.getAvg();
        }
        return this.result.QN;
    }

    /**
     * Mean number of jobs waiting in the ORBIT of each retrial station, as an
     * (nstations x nclasses) matrix. Stations that are not retrial queues report 0.
     *
     * <p>A retrial station has no waiting room: a job that finds every server busy
     * joins the orbit instead of queueing, so its station population splits into the
     * jobs currently in service and the jobs orbiting. getAvgQLen reports the whole
     * station population, which is why the orbit had to be recovered by hand as
     * QLen - Util. This method reports it directly.</p>
     *
     * <p>The in-service population is obtained from the station throughput by
     * Little's law applied to the servers alone, E[in service] = X * E[S], which
     * holds for any service distribution and any number of servers, so the orbit
     * length is exact whenever QLen and Tput are.</p>
     *
     * @return the mean orbit length per station and class
     */
    public Matrix getAvgOrbit() {
        assertNetworkModel("getAvgOrbit");
        Matrix QN = getAvgQLen();
        Matrix TN = getAvgTput();
        NetworkStruct snl = this.model.getStruct(false);
        Matrix ON = new Matrix(QN.getNumRows(), QN.getNumCols());
        ON.zero();
        if (snl.retrialProc == null) {
            return ON;
        }
        for (int ist = 0; ist < ON.getNumRows(); ist++) {
            if (ist >= snl.stations.size()) {
                continue;
            }
            Map<JobClass, MatrixCell> procs = snl.retrialProc.get(snl.stations.get(ist));
            if (procs == null) {
                continue;
            }
            for (int r = 0; r < ON.getNumCols(); r++) {
                MatrixCell proc = procs.get(snl.jobclasses.get(r));
                if (proc == null) {
                    continue; // not a retrial station for this class: no orbit
                }
                double rate = snl.rates.get(ist, r);
                if (!Double.isFinite(rate) || rate <= 0) {
                    continue;
                }
                double inService = TN.get(ist, r) / rate; // Little's law on the servers
                ON.set(ist, r, Math.max(0.0, QN.get(ist, r) - inService));
            }
        }
        return ON;
    }

    /**
     * Table of the mean orbit length of every retrial station-class pair, with the
     * station population and the in-service population it decomposes into.
     *
     * <p>Reported as a separate table rather than as an extra column of getAvgTable
     * so that the average table keeps its shape for models without retrials.</p>
     *
     * @return the orbit table
     */
    public NetworkAvgOrbitTable getAvgOrbitTable() {
        assertNetworkModel("getAvgOrbitTable");
        return jline.io.LineResultRecorder.around(this, "orbit", () -> getAvgOrbitTableImpl());
    }

    /**
     * Body of {@link #getAvgOrbitTable()}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgOrbitTable getAvgOrbitTableImpl() {
        Matrix ON = getAvgOrbit();
        Matrix QN = getAvgQLen();
        Matrix TN = getAvgTput();
        NetworkStruct snl = this.model.getStruct(false);

        List<String> stationNames = new ArrayList<String>();
        List<String> classNames = new ArrayList<String>();
        List<Double> qlen = new ArrayList<Double>();
        List<Double> inservice = new ArrayList<Double>();
        List<Double> orbit = new ArrayList<Double>();

        if (snl.retrialProc != null) {
            for (int ist = 0; ist < ON.getNumRows(); ist++) {
                if (ist >= snl.stations.size()) {
                    continue;
                }
                Map<JobClass, MatrixCell> procs = snl.retrialProc.get(snl.stations.get(ist));
                if (procs == null) {
                    continue;
                }
                for (int r = 0; r < ON.getNumCols(); r++) {
                    if (procs.get(snl.jobclasses.get(r)) == null) {
                        continue;
                    }
                    stationNames.add(snl.stations.get(ist).getName());
                    classNames.add(snl.jobclasses.get(r).getName());
                    qlen.add(QN.get(ist, r));
                    double rate = snl.rates.get(ist, r);
                    if (Double.isFinite(rate) && rate > 0) {
                        inservice.add(TN.get(ist, r) / rate);
                    } else {
                        inservice.add(0.0);
                    }
                    orbit.add(ON.get(ist, r));
                }
            }
        }

        NetworkAvgOrbitTable table = new NetworkAvgOrbitTable(qlen, inservice, orbit);
        table.setStationNames(stationNames);
        table.setClassNames(classNames);
        table.setOptions(this.options);
        return table;
    }

    /**
     * Fork-join section metrics, one row per Fork/Join pair of the model (the
     * nonzeros of sn.fj, ordered by fork node and then join node) and one column
     * per job class: FJRespT, the mean time from a class-r job's arrival at the
     * Fork to its departure from the matching Join; FJTput, the class-r throughput
     * through the pair; FJQLen, the mean number of class-r jobs inside the section.
     *
     * <p>Computed by MVA, NC and Fluid (from the MMT/HT fork-join fixed point, with
     * FJQLen = FJTput .* FJRespT exactly), JMT (the 'Fork Join Response Time' and
     * 'Fork Join Number of Customers' measures, FJTput being the Join throughput)
     * and LDES (measured per fork job on the sample path, FJQLen = FJTput .*
     * FJRespT). Every other solver, and any model without a Fork/Join pair,
     * returns an empty holder. Triggers the solve if no result is available.</p>
     *
     * @return the section metrics; {@link FJResult#isEmpty()} when absent
     */
    public FJResult getAvgFJ() {
        assertNetworkModel("getAvgFJ");
        if (!this.hasResults()) {
            this.getAvg();
        }
        if (this.result == null || this.result.fj == null) {
            return new FJResult();
        }
        return this.result.fj;
    }

    /**
     * Mean class tardiness E[(R - D)^+] against the class due dates of
     * JobClass.setDeadline: {@code [0]} is the station-by-class matrix and
     * {@code [1]} the 1-by-class system tardiness. Computed by JMT (on the sample
     * path) and by MVA, exactly, on a single-station priority M/M/c queue
     * (Hafizoglu, Gel and Keskinocak 2013). Null entries when the solver does not
     * compute it. Triggers the solve if no result is available.
     *
     * @return {TardN, SysTardN}
     */
    public Matrix[] getAvgTard() {
        assertNetworkModel("getAvgTard");
        if (!this.hasResults()) {
            this.getAvg();
        }
        if (this.result == null) {
            return new Matrix[]{null, null};
        }
        return new Matrix[]{this.result.TardN, this.result.SysTardN};
    }

    /**
     * Table of the fork-join section metrics FJQLen, FJRespT and FJTput, one row
     * per Fork/Join pair and job class where any of the three is positive.
     *
     * <p>Separate from getAvgTable, whose layout is unchanged on fork-join models.
     * Empty for a model without Fork/Join pairs and for a solver that does not
     * compute these metrics. See {@link #getAvgFJ()}.</p>
     *
     * @return the fork-join table
     */
    public NetworkAvgFJTable getAvgFJTable() {
        assertNetworkModel("getAvgFJTable");
        return jline.io.LineResultRecorder.around(this, "fj", () -> getAvgFJTableImpl());
    }

    /** Body of {@link #getAvgFJTable()}, split out for {@link jline.io.LineResultRecorder}. */
    protected NetworkAvgFJTable getAvgFJTableImpl() {
        FJResult fj = getAvgFJ();
        NetworkStruct snl = this.model.getStruct(false);
        List<String> forkNames = new ArrayList<String>();
        List<String> joinNames = new ArrayList<String>();
        List<String> classNames = new ArrayList<String>();
        List<Double> qlen = new ArrayList<Double>();
        List<Double> respt = new ArrayList<Double>();
        List<Double> tput = new ArrayList<Double>();
        for (int p = 0; p < fj.getNumPairs(); p++) {
            for (int r = 0; r < fj.QLen.getNumCols(); r++) {
                double q = fj.QLen.get(p, r);
                double x = fj.RespT.get(p, r);
                double t = fj.Tput.get(p, r);
                if (q > 0 || x > 0 || t > 0) {
                    forkNames.add(snl.nodenames.get(fj.forks[p]));
                    joinNames.add(snl.nodenames.get(fj.joins[p]));
                    classNames.add(snl.classnames.get(r));
                    qlen.add(q);
                    respt.add(x);
                    tput.add(t);
                }
            }
        }
        NetworkAvgFJTable table = new NetworkAvgFJTable(qlen, respt, tput);
        table.setForkNames(forkNames);
        table.setJoinNames(joinNames);
        table.setClassNames(classNames);
        table.setOptions(this.options);
        return table;
    }

    /**
     * Returns a table of loss (drop) metrics for every station-class pair that
     * receives offered traffic: offered arrival rate, carried throughput, loss
     * rate (ArvR - Tput) and loss ratio (LossRate / ArvR). Only pairs with
     * ArvR &gt; 0 are listed, which excludes the Source. Port of MATLAB
     * getAvgLossTable.m.
     *
     * @return the loss table
     */
    public NetworkLossTable getAvgLossTable() {
        assertNetworkModel("getAvgLossTable");
        Matrix AN = getAvgArvR();
        Matrix TN = getAvgTput();
        NetworkStruct snl = this.model.getStruct(false);

        List<String> stationNames = new ArrayList<String>();
        List<String> classNames = new ArrayList<String>();
        List<Double> arvr = new ArrayList<Double>();
        List<Double> tput = new ArrayList<Double>();
        List<Double> lossRate = new ArrayList<Double>();
        List<Double> lossRatio = new ArrayList<Double>();

        // Fork-Join sibling-drop rate: at a synchronizing Join the station identity
        // LossRate = ArvR - Tput does not hold, because the two rates are in
        // different units - ArvR counts the SIBLINGS offered (N per parent job) and
        // Tput the PARENT jobs released. Reading ArvR - Tput there charges (N-1)/N
        // of the offered traffic as lost at EVERY join, standard joins included. On
        // a Join row the drop rate therefore replaces ArvR - Tput unconditionally:
        // the solver's own measurement when it supplies one (SolverLDES counts the
        // discards on its sample path), otherwise SnJoinDroprate's ArvR - K*Tput,
        // which is exact given the two rates. LossRatio stays drop / ArvR.
        Matrix dropJoin = this.result == null ? null : this.result.DropRateJoin;
        boolean anyJoin = false;
        for (int ind = 0; snl.nodetype != null && ind < snl.nodetype.size(); ind++) {
            if (snl.nodetype.get(ind) == NodeType.Join) {
                anyJoin = true;
                break;
            }
        }
        if (anyJoin && (dropJoin == null || dropJoin.getNumRows() != AN.getNumRows()
                || dropJoin.getNumCols() != AN.getNumCols())) {
            dropJoin = SnJoinDroprate.snJoinDroprate(snl, TN, AN);
        }

        for (int ist = 0; ist < AN.getNumRows(); ist++) {
            if (ist >= snl.stations.size()) {
                continue;
            }
            for (int r = 0; r < AN.getNumCols(); r++) {
                double a = AN.get(ist, r);
                if (!Double.isFinite(a) || a <= 0) {
                    continue;
                }
                double t = TN.get(ist, r);
                double d = (dropJoin != null && ist < dropJoin.getNumRows()
                        && r < dropJoin.getNumCols()) ? dropJoin.get(ist, r) : 0.0;
                int indIst = ist < snl.stationToNode.getNumElements()
                        ? (int) snl.stationToNode.get(ist) : -1;
                boolean isJoinRow = indIst >= 0 && snl.nodetype != null
                        && indIst < snl.nodetype.size()
                        && snl.nodetype.get(indIst) == NodeType.Join;
                double lr;
                double lc;
                if (isJoinRow) {
                    lr = Math.max(0.0, d);
                    lc = lr / a;
                } else {
                    lr = a - t;
                    lc = (a - t) / a;
                }
                stationNames.add(snl.stations.get(ist).getName());
                classNames.add(snl.jobclasses.get(r).getName());
                arvr.add(a);
                tput.add(t);
                lossRate.add(lr);
                lossRatio.add(lc);
            }
        }

        NetworkLossTable table = new NetworkLossTable(arvr, tput, lossRate, lossRatio);
        table.setStationNames(stationNames);
        table.setClassNames(classNames);
        table.setOptions(this.options);
        return table;
    }

    /**
     * Returns a table of loss (drop) metrics per finite-capacity region and
     * class, for regions that drop jobs (DROP rule). Each row reports the
     * offered arrival rate (carried Tput plus drop rate), the carried
     * throughput, the loss rate (region drop rate) and the loss ratio
     * (LossRate / ArvR). Only regions with offered traffic are listed; empty
     * for solvers that do not track region drops (only the LDES simulation
     * populates the FCR drop rate).
     *
     * @return the region loss table
     */
    public NetworkLossTable getAvgRegionLossTable() {
        assertNetworkModel("getAvgRegionLossTable");
        if (!this.hasResults()) {
            this.getAvg();
        }
        List<String> regionNames = new ArrayList<String>();
        List<String> classNames = new ArrayList<String>();
        List<Double> arvr = new ArrayList<Double>();
        List<Double> tput = new ArrayList<Double>();
        List<Double> lossRate = new ArrayList<Double>();
        List<Double> lossRatio = new ArrayList<Double>();

        Matrix TNfcr = this.result == null ? null : this.result.TNfcr;
        Matrix DR = this.result == null ? null : this.result.DropRateNfcr;
        if (TNfcr != null && DR != null) {
            for (int f = 0; f < DR.getNumRows(); f++) {
                for (int r = 0; r < DR.getNumCols(); r++) {
                    double t = TNfcr.get(f, r);
                    double d = DR.get(f, r);
                    double a = t + d;
                    if (!Double.isFinite(a) || a <= 0) {
                        continue;
                    }
                    regionNames.add("FCRegion" + (f + 1));
                    classNames.add(snClassName(r));
                    arvr.add(a);
                    tput.add(t);
                    lossRate.add(d);
                    lossRatio.add(d / a);
                }
            }
        }

        NetworkLossTable table = new NetworkLossTable(arvr, tput, lossRate, lossRatio);
        table.setStationNames(regionNames);
        table.setClassNames(classNames);
        table.setFirstColumnName("Region");
        table.setOptions(this.options);
        return table;
    }

    private String snClassName(int r) {
        NetworkStruct snl = this.model.getStruct(false);
        if (snl.jobclasses != null && r < snl.jobclasses.size()) {
            return snl.jobclasses.get(r).getName();
        }
        return "Class" + (r + 1);
    }

    /**
     * Returns average queue lengths aggregated by job chains.
     *
     * @return matrix of queue lengths [stations x chains]
     */
    public Matrix getAvgQLenChain() {
        assertNetworkModel("getAvgQLenChain");
        int C = sn.nchains;
        Matrix QNclass = getAvgQLen();
        Matrix QN = new Matrix(sn.nstations, C);
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nstations; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    QN.set(i, c, QN.get(i, c) + QNclass.get(i, k));
                }
            }
        }
        return QN;
    }

    /**
     * Returns the average queue length metric handles.
     *
     * @return handles for queue length metrics
     */
    public AvgHandle getAvgQLenHandles() {
        assertNetworkModel("getAvgQLenHandles");
        return this.avgHandles.Q;
    }

    // ========== Alias Methods ==========
    // Aliases for get* methods following property-style naming conventions

    /**
     * Computes and returns average residence times in queue (including service).
     * If results are not available, triggers solver execution.
     *
     * @return matrix of average residence times [stations x classes]
     */
    public Matrix getAvgResidT() {
        assertNetworkModel("getAvgResidT");
        if (!this.hasResults()) {
            this.getAvg();
        }
        return this.result.WN;
    }

    /**
     * Returns average residence times aggregated by job chains.
     *
     * @return matrix of residence times [stations x chains]
     */
    public Matrix getAvgResidTChain() {
        assertNetworkModel("getAvgResidTChain");
        int C = sn.nchains;
        Matrix WNclass = getAvgResidT();
        Matrix WN = new Matrix(sn.nstations, C);
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nstations; i++) {
                double sum = 0.0;
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    sum += WNclass.get(i, k);
                }
                WN.set(i, c, sum);
            }
        }
        return WN;
    }

    /**
     * Returns the average residence time metric handles.
     *
     * @return handles for residence time metrics
     */
    public AvgHandle getAvgResidTHandles() {
        assertNetworkModel("getAvgResidTHandles");
        return this.avgHandles.W;
    }

    /**
     * Computes and returns average response times at steady-state.
     * If results are not available, triggers solver execution.
     *
     * @return matrix of average response times [stations x classes]
     */
    public Matrix getAvgRespT() {
        assertNetworkModel("getAvgRespT");
        if (!this.hasResults()) {
            this.getAvg();
        }
        return this.result.RN;
    }

    /**
     * Returns average response times aggregated by job chains.
     *
     * @return matrix of response times [stations x chains]
     */
    public Matrix getAvgRespTChain() {
        assertNetworkModel("getAvgRespTChain");
        int C = sn.nchains;
        Matrix RNclass = getAvgRespT();
        Matrix RN = new Matrix(sn.nstations, C);
        Matrix alpha = snGetDemandsChain(sn).alpha;
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nstations; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    RN.set(i, c, RN.get(i, c) + RNclass.get(i, k) * alpha.get(i, k));
                }
            }
        }
        return RN;
    }

    /**
     * Returns the average response time metric handles.
     *
     * @return handles for response time metrics
     */
    public AvgHandle getAvgRespTHandles() {
        assertNetworkModel("getAvgRespTHandles");
        return this.avgHandles.R;
    }

    /**
     * Computes average system-level metrics at steady state.
     * This includes system response times and throughputs aggregated across all chains.
     */
    public void getAvgSys() {
        assertNetworkModel("getAvgSys");

        this.getAvg();
        // Read the struct only AFTER the solve: a Cache's hit/miss routing is set by the analyzer, and a struct taken
        // before it carries NaN in the cache rows of sn.rt (MATLAB getAvgSys; Tutorial 6 SysTput 0 / SysRespT Inf)
        this.sn = model.getStruct(true);
        // sn.rt is indexed by stateful node: absorb the non-station ones (e.g. a Cache) so rows/columns are station indexed like TN
        Matrix rtst = jline.api.sn.SnRtStations.snRtStations(sn).getLeft();

        // A LOCAL copy of RN, as MATLAB getAvgSys: the fork-join step below rewrites it, and writing into
        // this.result.RN instead would corrupt the station table and compound on every call (getAvg reuses
        // its cached result).
        Matrix RN = (this.result.RN == null || this.result.RN.isEmpty()) ? null : this.result.RN.copy();
        if (RN != null && this.model.hasJoin()) {
            // RN(join,:) = 0: whatever the solver reported at a Join is the synchronization wait, which the
            // cycle time accounts for through the fork-join delay below
            for (int i = 0; i < sn.nstations; i++) {
                if (sn.nodetype.get((int) sn.stationToNode.get(i)) == NodeType.Join) {
                    for (int r = 0; r < sn.nclasses; r++) {
                        RN.set(i, r, 0.0);
                    }
                }
            }
        }
        // The synchronization delay of each fork-join section, on OPEN chains only: a closed chain takes its
        // cycle time from Little's law, which never reads the join's response time. The join gets the
        // expected maximum of the path times and the branch stations are zeroed, so CNclass below crosses
        // the section once instead of summing its parallel branches. Must run BEFORE CNclass.
        if (RN != null && this.model.hasFork() && this.model.hasJoin() && sn.fj != null && !sn.fj.isEmpty()) {
            for (int f = 0; f < sn.nnodes; f++) {
                if (sn.nodetype.get(f) != NodeType.Fork) {
                    continue;
                }
                for (int join = 0; join < sn.nnodes; join++) {
                    if (sn.fj.get(f, join) == 0) {
                        continue;
                    }
                    int jst = (int) sn.nodeToStation.get(join);
                    if (jst < 0) {
                        continue;
                    }
                    for (int c = 0; c < sn.nchains; c++) {
                        double nJobsChain = 0;
                        for (int k = 0; k < sn.nclasses; k++) {
                            if (sn.chains.get(c, k) > 0) {
                                nJobsChain += sn.njobs.get(k);
                            }
                        }
                        if (!isInf(nJobsChain)) {
                            continue;
                        }
                        Matrix inchain = sn.inchain.get(c);
                        for (int q = 0; q < inchain.length(); q++) {
                            int r = (int) inchain.get(q);
                            if (RN.get(jst, r) != 0) {
                                continue;
                            }
                            List<Double> times = new ArrayList<Double>();
                            List<Integer> stations = new ArrayList<Integer>();
                            forkJoinPaths(sn, f, join, r, RN, 0.0, new ArrayList<Integer>(),
                                    new ArrayList<int[]>(), times, stations);
                            if (times.isEmpty()) {
                                continue;
                            }
                            RN.set(jst, r, forkJoinExpMaxMean(times));
                            for (int st : stations) {
                                RN.set(st, r, 0.0);
                            }
                        }
                    }
                }
            }
        }

        // classes in a chain may each name their own reference station; chain-level
        // throughput and cycle time are read at the chain anchor
        Matrix refstatchain = jline.api.sn.SnGetRefstatChain.snGetRefstatChain(sn);
        boolean[] completes = new boolean[sn.nclasses];
        for (int idx = 0; idx < sn.nclasses; idx++) {
            completes[idx] = model.getClasses().get(idx).getCompletes();
        }

        // Optimization: Check if the model has any open classes (infinite jobs)
        // This could be optimised by computing the statistics only for open chains
        boolean hasOpenClasses = false;
        for (int k = 0; k < sn.nclasses; k++) {
            if (isInf(sn.njobs.get(k))) {
                hasOpenClasses = true;
                break;
            }
        }
        // Note: Optimization for open classes not yet implemented - would skip closed chain calculations

        // Compute chain visits
        Matrix alpha = new Matrix(sn.nstations, sn.nclasses);
        Matrix CNclass = new Matrix(1, sn.nclasses);
        // Computed for every model (fork-join included) from the local RN, as MATLAB getAvgSys
        if (RN != null) {
            for (int c = 0; c < sn.nchains; c++) {
                Matrix inchain = sn.inchain.get(c);
                for (int i = 0; i < inchain.length(); i++) {
                    int r = (int) inchain.get(i);
                    for (int j = 0; j < sn.nstations; j++) {
                        // Not a source
                        if (!(isInf(this.sn.njobs.get(r)) && j == sn.refstat.get(r))) {
                            CNclass.set(
                                    0,
                                    r,
                                    CNclass.get(0, r)
                                            + sn.visits.get(c).get((int) sn.stationToStateful.get(j), r)
                                            * RN.get(j, r)
                                            / sn.visits
                                            .get(c)
                                            .get((int) sn.stationToStateful.get((int) sn.refstat.get(r)), r));
                        }
                    }
                }
            }
        }


        for (int c = 0; c < sn.nchains; c++) {
            Matrix inchain = sn.inchain.get(c);
            Matrix completingClasses = Matrix.extractRows(sn.chains, c, c + 1, null);
            for (int i = 0; i < completingClasses.length(); i++) {
                if (!completes[i]) {
                    completingClasses.set(0, i, Double.NaN);
                }
            }

            for (int i = 0; i < sn.nstations; i++) {
                if (sn.refclass.get(c) >= 0) {
                    // For all classes within the chain, each normalized at its own reference station
                    List<Double> intersection = Matrix.intersect(sn.refclass.findNonNegative(), inchain);
                    for (double value : intersection) {
                        int k = (int) value;
                        double sumVisits = 0.0;
                        for (int idx = 0; idx < completingClasses.length(); idx++) {
                            if (completingClasses.get(idx) == 1) {
                                sumVisits +=
                                        sn.visits
                                                .get(c)
                                                .get(
                                                        (int) sn.stationToStateful.get((int) sn.refstat.get(k)),
                                                        idx);
                            }
                        }
                        alpha.set(
                                i,
                                k,
                                alpha.get(i, k)
                                        + sn.visits.get(c).get((int) sn.stationToStateful.get(i), k) / sumVisits);
                    }
                } else {
                    // For all classes within the chain, each normalized at its own reference station
                    for (int j = 0; j < inchain.length(); j++) {
                        int k = (int) inchain.get(j);
                        double sumVisits = 0.0;
                        for (int idx = 0; idx < completingClasses.length(); idx++) {
                            if (completingClasses.get(idx) == 1) {
                                sumVisits += sn.visits.get(c).get((int) sn.stationToStateful.get((int) sn.refstat.get(k)), idx);
                            }
                        }
                        alpha.set(i, k, alpha.get(i, k) + sn.visits.get(c).get((int) sn.stationToStateful.get(i), k) / sumVisits);
                    }
                }
            }
        }
        for (int i = 0; i < sn.nstations; i++) {
            for (int k = 0; k < sn.nclasses; k++) {
                if (isInf(alpha.get(i, k)) || Double.isNaN(alpha.get(i, k))) {
                    alpha.set(i, k, 0.0);
                }
            }
        }

        // Compute average chain metrics
        this.result.CN = new Matrix(1, sn.nchains);
        this.result.XN = new Matrix(1, sn.nchains);

        for (int c = 0; c < sn.nchains; c++) {
            Matrix inchain = sn.inchain.get(c);
            Matrix completingClasses = Matrix.extractRows(sn.chains, c, c + 1, null).find();
            completingClasses = completingClasses.transpose();
            for (int i = 0; i < inchain.length(); i++) {
                int classIndex = (int) inchain.get(i);
                if (!this.model.getClasses().get(classIndex).getCompletes()) {
                    completingClasses.set(0, i, Double.NaN);
                }
            }

            if (!result.TN.isEmpty()) {
                // the chain system throughput is read at the chain anchor, which classes
                // in the chain need not individually share
                int ref = (int) refstatchain.get(c, 0);
                // We now compute the incoming system throughput to the reference station from completing
                // classes
                for (int i = 0; i < sn.nstations; i++) {
                    for (int j = 0; j < completingClasses.length(); j++) {
                        int r = (int) completingClasses.get(j);
                        if (completingClasses.get(j) >= 0) {
                            List<Double> intersection = Matrix.intersect(sn.refclass.findNonNegative(), inchain);
                            for (double value : intersection) {
                                int s = (int) value;
                                if (!Double.isNaN(this.result.TN.get(i, r))) {
                                    this.result.XN.set(
                                            0,
                                            c,
                                            this.result.XN.get(0, c)
                                                    + rtst.get(i * sn.nclasses + r, ref * sn.nclasses + s)
                                                    * this.result.TN.get(i, r));
                                }
                            }
                            for (int k = 0; k < inchain.length(); k++) {
                                int s = (int) inchain.get(k);
                                if (!Double.isNaN(this.result.TN.get(i, r))) {
                                    this.result.XN.set(
                                            0,
                                            c,
                                            this.result.XN.get(0, c)
                                                    + rtst.get(i * sn.nclasses + r, ref * sn.nclasses + s)
                                                    * this.result.TN.get(i, r));
                                }
                            }
                        }
                    }
                }
            }

            // If this is a closed chain we simply apply Little's law
            // double, not int: an open chain's population is +Inf, which an int sum truncated to Integer.MAX_VALUE
            double nJobsChain = 0;
            for (int i = 0; i < sn.chains.getNumCols(); i++) {
                if (sn.chains.get(c, i) > 0) {
                    nJobsChain += sn.njobs.get(i);
                }
            }

            if (!isInf(nJobsChain)) {
                // Closed chain: Little's law, as MATLAB getAvgSys (the alpha-weighted station sum below gave 0 on Tutorial 6)
                this.result.CN.set(0, c, nJobsChain / this.result.XN.get(0, c));
            } else {
                // Standard chain response time computation for non-fork-join networks
                if (isInf(nJobsChain)) {
                    if (inchain.length() != completingClasses.length()) {
                        throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                                "Edge-based chain definition not yet supported for open queueing networks.");
                    }
                }
                double sumFinite = 0;
                for (int i = 0; i < inchain.length(); i++) {
                    double value = alpha.get((int) refstatchain.get(c, 0), (int) inchain.get(i))
                            * CNclass.get((int) inchain.get(i));
                    if (!isInf(value) && !Double.isNaN(value))
                        sumFinite += value;
                }

                this.result.CN.set(0, c, sumFinite);
            }
        }
    }

    /**
     * Port of MATLAB {@code ModelAdapter.pathsCS} (C++ {@code chain_detail::paths_cs}): enumerate every path
     * from node {@code cur} to node {@code stop} for class {@code cls} over the support of {@code sn.rtnodes}
     * (node-major, row {@code cur*K+cls}), appending each path's total response time to {@code times} and its
     * stations to {@code stations}. A nested fork is collapsed first (its join gets its own synchronization
     * delay and its branch stations are zeroed in {@code RN}), so the outer walk crosses it as one station.
     * A routing cycle inside the section has no finite path set and is refused.
     */
    private static void forkJoinPaths(NetworkStruct sn, int cur, int stop, int cls, Matrix RN, double elapsed,
                                      List<Integer> accStations, List<int[]> onPath,
                                      List<Double> times, List<Integer> stations) {
        if (cur == stop) {
            times.add(elapsed);
            stations.addAll(accStations);
            return;
        }
        for (int[] visited : onPath) {
            if (visited[0] == cur && visited[1] == cls) {
                throw new LineUnsupportedException(ErrorId.unsupported("Fork"),
                        "getAvgSys: the fork-join section of node '" + sn.nodenames.get(cur)
                                + "' contains a routing cycle, so the set of paths from the fork to the join is"
                                + " infinite and the synchronization delay has no inclusion-exclusion form");
            }
        }
        onPath.add(new int[]{cur, cls});
        int K = sn.nclasses;
        double here = 0.0;
        List<Integer> curStations = new ArrayList<Integer>(accStations);
        int ist = (int) sn.nodeToStation.get(cur);
        if (ist >= 0) {
            here = RN.get(ist, cls);
            curStations.add(ist);
        }
        int row = cur * K + cls;
        for (int nxt = 0; nxt < sn.nnodes; nxt++) {
            for (int s = 0; s < K; s++) {
                if (sn.rtnodes.get(row, nxt * K + s) == 0) {
                    continue;
                }
                int hop = nxt;
                if (sn.nodetype.get(nxt) == NodeType.Fork) {
                    int innerJoin = -1;
                    for (int j = 0; j < sn.nnodes; j++) {
                        if (sn.fj.get(nxt, j) != 0) {
                            innerJoin = j;
                        }
                    }
                    if (innerJoin >= 0) {
                        int jst = (int) sn.nodeToStation.get(innerJoin);
                        if (jst >= 0 && RN.get(jst, s) == 0) {
                            List<Double> innerTimes = new ArrayList<Double>();
                            List<Integer> innerStations = new ArrayList<Integer>();
                            forkJoinPaths(sn, nxt, innerJoin, s, RN, 0.0, new ArrayList<Integer>(),
                                    new ArrayList<int[]>(), innerTimes, innerStations);
                            RN.set(jst, s, forkJoinExpMaxMean(innerTimes));
                            for (int st : innerStations) {
                                RN.set(st, s, 0.0);
                            }
                        }
                        hop = innerJoin;
                    }
                }
                forkJoinPaths(sn, hop, stop, s, RN, elapsed + here, curStations, onPath, times, stations);
            }
        }
        onPath.remove(onPath.size() - 1);
    }

    /**
     * Expected maximum of independent exponentials with means {@code branchTimes}, by inclusion-exclusion over
     * the nonempty subsets (MATLAB getAvgSys {@code d0}). Past 20 positive paths the 2^n alternating terms have lost every
     * significant digit to cancellation, so such a section is refused rather than reported.
     */
    private static double forkJoinExpMaxMean(List<Double> branchTimes) {
        // A zero-time path is a degenerate exponential at 0 and never the maximum, so it drops out, as in MATLAB
        // where its rate 1/0 = Inf makes every subset holding it contribute 1/Inf = 0. This is what an enclosing
        // section leaves behind when it has already absorbed and zeroed a nested one, and a fork routed straight
        // to its join.
        List<Double> positive = new ArrayList<Double>();
        for (double ri : branchTimes) {
            if (!(ri >= 0.0)) {
                throw new LineNumericalException(ErrorId.numerical("Degenerate"),
                        "getAvgSys: a path from the fork to the join has a negative or undefined total response"
                                + " time (" + ri + "), so its exponential rate is not defined");
            }
            if (ri > 0.0) {
                positive.add(ri);
            }
        }
        int n = positive.size();
        if (n == 0) {
            return 0.0;
        }
        if (n > 20) {
            throw new LineUnsupportedException(ErrorId.unsupported("Fork"),
                    "getAvgSys: the fork-join section has " + n + " parallel paths, and the synchronization delay is"
                            + " an inclusion-exclusion sum of 2^n alternating terms; past 20 paths that sum has lost"
                            + " every significant digit to cancellation, so it is refused rather than reported");
        }
        double[] lambda = new double[n];
        for (int i = 0; i < n; i++) {
            lambda[i] = 1.0 / positive.get(i);
        }
        double d0 = 0.0;
        long total = 1L << n;
        for (long mask = 1; mask < total; mask++) {
            double rate = 0.0;
            int bits = 0;
            for (int i = 0; i < n; i++) {
                if ((mask & (1L << i)) != 0) {
                    rate += lambda[i];
                    bits++;
                }
            }
            d0 += (bits % 2 == 1) ? 1.0 / rate : -1.0 / rate;
        }
        return d0;
    }

    /**
     * Computes average system-level metrics at steady state using specified handles.
     * This includes system response times and throughputs aggregated across all chains.
     *
     * @param avgHandles custom handles for performance metrics
     */
    public void getAvgSys(SolverAvgHandles avgHandles) {
        assertNetworkModel("getAvgSys");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            getAvgSys();
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    /**
     * Computes average system-level metrics at steady state using individual handles.
     * This includes system response times and throughputs aggregated across all chains.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     */
    public void getAvgSys(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        assertNetworkModel("getAvgSys");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        getAvgSys(customHandles);
    }

    /**
     * Returns average system response times at steady state.
     *
     * @return matrix of system response times by chain
     */
    public Matrix getAvgSysRespT() {
        assertNetworkModel("getAvgSysRespT");
        // Unconditionally, as MATLAB @NetworkSolver/getAvgSysRespT.m is one line of getAvgSys.
        // Guarding on hasResults() would make the shape depend on CALL ORDER: an analyzer leaves
        // a per-CLASS XN/CN in result, so after getAvgTable() this would return (1,nclasses)
        // class rates, and only a prior getAvgSys() replaces them with the (1,nchains) pair.
        this.getAvgSys();
        return this.result.CN;
    }

    /**
     * Returns a table of average system-level metrics.
     *
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable getAvgSysTable() {
        assertNetworkModel("getAvgSysTable");
        return jline.io.LineResultRecorder.around(this, "sys", () -> getAvgSysTableImpl());
    }

    /**
     * Body of {@link #getAvgSysTable()}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgSysTable getAvgSysTableImpl() {

        this.getAvgSys();

        NetworkAvgSysTable avgSysTable = new NetworkAvgSysTable(this.result.CN.toList1D(), this.result.XN.toList1D(), this.options);


        java.util.List<String> chainNames = new ArrayList<>();
        java.util.List<String> inChainNames = new ArrayList<>();
        for (int c = 0; c < this.sn.nchains; c++) {
            chainNames.add("Chain" + (c + 1));
            Matrix inchain = sn.inchain.get(c);
            String chainMembers = "(";
            for (int i = 0; i < inchain.length(); i++) {
                int r = (int) inchain.get(i);
                if (i == 0) {
                    chainMembers = chainMembers.concat(sn.classnames.get(r));
                } else {
                    chainMembers = chainMembers.concat(" " + sn.classnames.get(r));
                }
            }
            inChainNames.add(chainMembers + ")");
        }

        avgSysTable.setChainNames(chainNames);
        avgSysTable.setInChainNames(inChainNames);

        return avgSysTable;
    }

    /**
     * Returns a table of average system-level metrics using specified handles.
     *
     * @param avgHandles custom handles for performance metrics
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable getAvgSysTable(SolverAvgHandles avgHandles) {
        assertNetworkModel("getAvgSysTable");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            return getAvgSysTable();
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    /**
     * Returns a table of average system-level metrics using individual handles.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable getAvgSysTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        assertNetworkModel("getAvgSysTable");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        return getAvgSysTable(customHandles);
    }

    /**
     * Alias for getAvgSysTable().
     *
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable getSysAvgT() {
        return getAvgSysTable();
    }

    /**
     * Alias for getAvgSysTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable getSysAvgT(SolverAvgHandles avgHandles) {
        return getAvgSysTable(avgHandles);
    }

    /**
     * Alias for getAvgSysTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable getSysAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgSysTable(Q, U, R, W, T, A);
    }

    /**
     * Alias for getAvgSysTable().
     *
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable sysAvgT() {
        return getAvgSysTable();
    }

    /**
     * Alias for getAvgSysTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable sysAvgT(SolverAvgHandles avgHandles) {
        return getAvgSysTable(avgHandles);
    }

    /**
     * Alias for getAvgSysTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable sysAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgSysTable(Q, U, R, W, T, A);
    }

    /**
     * Short alias for getAvgSysTable().
     *
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable aST() {
        return getAvgSysTable();
    }

    /**
     * Short alias for getAvgSysTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable aST(SolverAvgHandles avgHandles) {
        return getAvgSysTable(avgHandles);
    }

    /**
     * Short alias for getAvgSysTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing system response times and throughputs by chain
     */
    public NetworkAvgSysTable aST(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgSysTable(Q, U, R, W, T, A);
    }

    /**
     * Returns average system throughputs at steady state.
     *
     * @return matrix of system throughputs by chain
     */
    public Matrix getAvgSysTput() {
        assertNetworkModel("getAvgSysTput");
        // Unconditionally; see getAvgSysRespT above for why a hasResults() guard is wrong.
        this.getAvgSys();
        return this.result.XN;
    }

    /**
     * Returns a table of average station metrics organized by job classes.
     *
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgTable() {
        assertNetworkModel("getAvgTable");
        return jline.io.LineResultRecorder.around(this, "avg", () -> getAvgTableImpl());
    }

    /**
     * Body of {@link #getAvgTable()}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    private static double lastTranPoint(Matrix[][] series, int i, int k) {
        if (series == null || i >= series.length || series[i] == null || k >= series[i].length) {
            return 0.0;
        }
        Matrix m = series[i][k];
        return (m == null || m.isEmpty()) ? 0.0 : m.get(m.getNumRows() - 1, 0);
    }

    private NetworkAvgTable attachTruncation(NetworkAvgTable table) {
        if (result instanceof jline.solvers.ctmc.CTMCResult) {
            jline.solvers.ctmc.CTMCResult ct = (jline.solvers.ctmc.CTMCResult) result;
            table.truncationCutoff = ct.truncationCutoff;
            table.boundaryMass = ct.boundaryMass;
        }
        return table;
    }

    protected NetworkAvgTable getAvgTableImpl() {

        this.sn = model.getStruct(true);

        boolean keepDisabled = false;
        this.avgHandles = model.getAvgHandles();

        int M = sn.nstations;
        int K = sn.nclasses;

        try {
            if (Double.isFinite(options.timespan[1])) {
                this.tranHandles = model.getTranHandles();
                getTranAvg();
            } else {
                getAvg();
            }
        } catch (LineException e) {
            throw e;
        } catch (Exception e) {
            line_error(LineException.errorIdOf(e), mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgTable: " + e.getMessage());
            return null;
        }

        // Check if result is null or incomplete before accessing fields
        if (this.result == null) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgTable.");
            return null;
        }

        Matrix QN = this.result.QN;
        Matrix UN = this.result.UN;
        Matrix RN = this.result.RN;
        Matrix WN = this.result.WN;
        Matrix TN = this.result.TN;
        Matrix AN = this.result.AN;

        // MATLAB getAvgTable.m reads the LAST point of the transient series, so a solver whose getTranAvg leaves QN empty
        // (CTMC) still tabulates; column 0 of each QNt/UNt/TNt cell is the metric in every solver.
        if (Double.isFinite(options.timespan[1]) && this.result.QNt != null && this.result.QNt.length == M) {
            QN = new Matrix(M, K);
            UN = new Matrix(M, K);
            TN = new Matrix(M, K);
            RN = new Matrix(M, K);
            WN = new Matrix(M, K);
            AN = new Matrix(M, K);
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    QN.set(i, k, lastTranPoint(this.result.QNt, i, k));
                    UN.set(i, k, lastTranPoint(this.result.UNt, i, k));
                    TN.set(i, k, lastTranPoint(this.result.TNt, i, k));
                }
            }
        }

        // For transient analysis, RN/WN/AN may not be computed (e.g., FLD passes empty WN).
        // Match MATLAB getAvgTable.m line 114: [RN, WN, AN] = deal(zeros(size(QN)))
        if (Double.isFinite(options.timespan[1]) && QN != null && !QN.isEmpty()) {
            int rows = QN.getNumRows();
            int cols = QN.getNumCols();
            if (RN == null || RN.isEmpty() || RN.getNumRows() != rows || RN.getNumCols() != cols) {
                RN = new Matrix(rows, cols);
            }
            if (WN == null || WN.isEmpty() || WN.getNumRows() != rows || WN.getNumCols() != cols) {
                WN = new Matrix(rows, cols);
            }
            if (AN == null || AN.isEmpty() || AN.getNumRows() != rows || AN.getNumCols() != cols) {
                AN = new Matrix(rows, cols);
            }
        }

        if (QN == null || QN.isEmpty()) {
            throw new RuntimeException(
                    "Unable to compute results and therefore unable to print AvgTable.");
        }

        if (!keepDisabled) {
            Matrix V = new Matrix(sn.nstateful, K);
            for (int i = 0; i < sn.visits.size(); i++) {
                V = V.add(1, sn.visits.get(i));
            }
            if (V.isEmpty()) { // SSA
                // Implementation for SSA: sum all chain visits across all chains
                for (Integer chainIndex : sn.visits.keySet()) {
                    Matrix chainVisits = sn.visits.get(chainIndex);
                    if (chainVisits != null) {
                        V = V.add(1.0, chainVisits);
                    }
                }
            }

            List<Double> Qval = new ArrayList<>();
            List<Double> Uval = new ArrayList<>();
            List<Double> Rval = new ArrayList<>();
            List<Double> Tval = new ArrayList<>();
            List<Double> ArvR = new ArrayList<>();
            List<Double> Residval = new ArrayList<>();
            List<String> className = new ArrayList<>();
            List<String> stationName = new ArrayList<>();
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    if (rowHasPositive(QN.get(i, k), UN.get(i, k), RN.get(i, k), TN.get(i, k), AN.get(i, k), WN.get(i, k))) {
                        int c = -1;
                        for (int row = 0; row < sn.chains.getNumRows(); row++) {
                            if (sn.chains.get(row, k) > 0) {
                                c = row;
                                break;
                            }
                        }
                        Qval.add(QN.get(i, k));
                        Uval.add(UN.get(i, k));
                        Rval.add(RN.get(i, k));
                        ArvR.add(AN.get(i, k));
                        Tval.add(TN.get(i, k));
                        className.add(model.getClasses().get(k).getName());
                        stationName.add(this.model.getStations().get(i).getName());
                        Residval.add(WN.get(i, k));
                    }
                }
            }
            NetworkAvgTable avgTable = new NetworkAvgTable(Qval, Uval, Rval, Residval, ArvR, Tval);
            avgTable.setOptions(this.options);
            avgTable.setClassNames(className);
            avgTable.setStationNames(stationName);
            return attachTruncation(avgTable);
        } else {
            // Keep all entries including disabled ones (keepDisabled == true)
            Matrix V = new Matrix(sn.nstateful, K);
            for (int i = 0; i < sn.visits.size(); i++) {
                V = V.add(1, sn.visits.get(i));
            }
            if (V.isEmpty()) { // SSA
                // Implementation for SSA: sum all chain visits across all chains
                for (Integer chainIndex : sn.visits.keySet()) {
                    Matrix chainVisits = sn.visits.get(chainIndex);
                    if (chainVisits != null) {
                        V = V.add(1.0, chainVisits);
                    }
                }
            }

            List<Double> Qval = new ArrayList<>();
            List<Double> Uval = new ArrayList<>();
            List<Double> Rval = new ArrayList<>();
            List<Double> Tval = new ArrayList<>();
            List<Double> ArvR = new ArrayList<>();
            List<Double> Residval = new ArrayList<>();
            List<String> className = new ArrayList<>();
            List<String> stationName = new ArrayList<>();
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    // Include all entries regardless of their values
                    Qval.add(QN.get(i, k));
                    Uval.add(UN.get(i, k));
                    Rval.add(RN.get(i, k));
                    ArvR.add(AN.get(i, k));
                    Tval.add(TN.get(i, k));
                    className.add(model.getClasses().get(k).getName());
                    stationName.add(this.model.getStations().get(i).getName());
                    Residval.add(WN.get(i, k));
                }
            }
            NetworkAvgTable avgTable = new NetworkAvgTable(Qval, Uval, Rval, Residval, ArvR, Tval);
            avgTable.setOptions(this.options);
            avgTable.setClassNames(className);
            avgTable.setStationNames(stationName);
            return attachTruncation(avgTable);
        }
    }

    /**
     * Returns a table of average station metrics organized by job classes using specified handles.
     *
     * @param avgHandles custom handles for performance metrics
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgTable(SolverAvgHandles avgHandles) {
        assertNetworkModel("getAvgTable");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            return getAvgTable();
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    /**
     * Returns a table of average station metrics organized by job classes using individual handles.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        assertNetworkModel("getAvgTable");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        return getAvgTable(customHandles);
    }

    /**
     * Returns the table of average station queue lengths: the Station, JobClass and
     * QLen columns of {@link #getAvgTable()}, row for row (MATLAB getAvgQLenTable).
     *
     * @return the per-metric view of the average table
     */
    public NetworkAvgTable getAvgQLenTable() {
        return getAvgTable().metricView("QLen");
    }

    /**
     * Returns the table of average station queue lengths, see {@link #getAvgQLenTable()}.
     *
     * @param keepDisabled whether to keep the station-class rows with all-zero metrics
     * @return the per-metric view of the average table
     */
    public NetworkAvgTable getAvgQLenTable(boolean keepDisabled) {
        return getAvgTable(keepDisabled).metricView("QLen");
    }

    /**
     * Returns the table of average station utilizations: the Station, JobClass and
     * Util columns of {@link #getAvgTable()}, row for row (MATLAB getAvgUtilTable).
     *
     * @return the per-metric view of the average table
     */
    public NetworkAvgTable getAvgUtilTable() {
        return getAvgTable().metricView("Util");
    }

    /**
     * Returns the table of average station utilizations, see {@link #getAvgUtilTable()}.
     *
     * @param keepDisabled whether to keep the station-class rows with all-zero metrics
     * @return the per-metric view of the average table
     */
    public NetworkAvgTable getAvgUtilTable(boolean keepDisabled) {
        return getAvgTable(keepDisabled).metricView("Util");
    }

    /**
     * Returns the table of average station response times: the Station, JobClass and
     * RespT columns of {@link #getAvgTable()}, row for row (MATLAB getAvgRespTTable).
     *
     * @return the per-metric view of the average table
     */
    public NetworkAvgTable getAvgRespTTable() {
        return getAvgTable().metricView("RespT");
    }

    /**
     * Returns the table of average station response times, see {@link #getAvgRespTTable()}.
     *
     * @param keepDisabled whether to keep the station-class rows with all-zero metrics
     * @return the per-metric view of the average table
     */
    public NetworkAvgTable getAvgRespTTable(boolean keepDisabled) {
        return getAvgTable(keepDisabled).metricView("RespT");
    }

    /**
     * Returns the table of average station throughputs: the Station, JobClass and
     * Tput columns of {@link #getAvgTable()}, row for row (MATLAB getAvgTputTable).
     *
     * @return the per-metric view of the average table
     */
    public NetworkAvgTable getAvgTputTable() {
        return getAvgTable().metricView("Tput");
    }

    /**
     * Returns the table of average station throughputs, see {@link #getAvgTputTable()}.
     *
     * @param keepDisabled whether to keep the station-class rows with all-zero metrics
     * @return the per-metric view of the average table
     */
    public NetworkAvgTable getAvgTputTable(boolean keepDisabled) {
        return getAvgTable(keepDisabled).metricView("Tput");
    }

    /**
     * Returns a table of average station metrics organized by job classes with keepDisabled option.
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgTable(boolean keepDisabled) {
        assertNetworkModel("getAvgTable");
        return jline.io.LineResultRecorder.around(this, "avg", () -> getAvgTableImpl(keepDisabled));
    }

    /**
     * Body of {@link #getAvgTable(boolean)}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected NetworkAvgTable getAvgTableImpl(boolean keepDisabled) {
        // Implement keepDisabled functionality
        this.sn = model.getStruct(true);
        this.avgHandles = model.getAvgHandles();

        int M = sn.nstations;
        int K = sn.nclasses;

        try {
            if (!isInf(options.timespan[1]) && !Double.isNaN(options.timespan[1])) {
                this.tranHandles = model.getTranHandles();
                //getTranAvg();
            } else {
                getAvg();
            }
        } catch (LineException e) {
            throw e;
        } catch (Exception e) {
            line_error(LineException.errorIdOf(e), mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgTable: " + e.getMessage());
            return null;
        }

        if (this.result == null) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgTable.");
            return null;
        }

        Matrix QN = this.result.QN;
        Matrix UN = this.result.UN;
        Matrix RN = this.result.RN;
        Matrix TN = this.result.TN;
        Matrix AN = this.result.AN;
        Matrix WN = this.result.WN;


        // For transient analysis, RN/WN/AN may not be computed (e.g., FLD passes empty WN).
        // Match MATLAB getAvgTable.m line 114: [RN, WN, AN] = deal(zeros(size(QN)))
        if (Double.isFinite(options.timespan[1]) && QN != null && !QN.isEmpty()) {
            int rows = QN.getNumRows();
            int cols = QN.getNumCols();
            if (RN == null || RN.isEmpty() || RN.getNumRows() != rows || RN.getNumCols() != cols) {
                RN = new Matrix(rows, cols);
            }
            if (WN == null || WN.isEmpty() || WN.getNumRows() != rows || WN.getNumCols() != cols) {
                WN = new Matrix(rows, cols);
            }
            if (AN == null || AN.isEmpty() || AN.getNumRows() != rows || AN.getNumCols() != cols) {
                AN = new Matrix(rows, cols);
            }
        }
        if (QN == null || QN.isEmpty()) {
            line_error(mfilename(new Object() {
            }), "Unable to compute results and therefore unable to print AvgTable.");
            return null;
        }

        Matrix V = new Matrix(sn.nstateful, K);
        for (int i = 0; i < sn.visits.size(); i++) {
            V = V.add(1, sn.visits.get(i));
        }
        if (V.isEmpty()) { // SSA
            // Implementation for SSA: sum all chain visits across all chains
            for (Integer chainIndex : sn.visits.keySet()) {
                Matrix chainVisits = sn.visits.get(chainIndex);
                if (chainVisits != null) {
                    V = V.add(1.0, chainVisits);
                }
            }
        }

        List<Double> Qval = new ArrayList<>();
        List<Double> Uval = new ArrayList<>();
        List<Double> Rval = new ArrayList<>();
        List<Double> Tval = new ArrayList<>();
        List<Double> ArvR = new ArrayList<>();
        List<Double> Residval = new ArrayList<>();
        List<String> className = new ArrayList<>();
        List<String> stationName = new ArrayList<>();
        for (int i = 0; i < M; i++) {
            for (int k = 0; k < K; k++) {
                // Include entry based on keepDisabled flag
                if (keepDisabled || rowHasPositive(QN.get(i, k), UN.get(i, k), RN.get(i, k), TN.get(i, k), AN.get(i, k), WN.get(i, k))) {
                    Qval.add(QN.get(i, k));
                    Uval.add(UN.get(i, k));
                    Rval.add(RN.get(i, k));
                    ArvR.add(AN.get(i, k));
                    Tval.add(TN.get(i, k));
                    className.add(model.getClasses().get(k).getName());
                    stationName.add(this.model.getStations().get(i).getName());
                    Residval.add(WN.get(i, k));
                }
            }
        }
        NetworkAvgTable avgTable = new NetworkAvgTable(Qval, Uval, Rval, Residval, ArvR, Tval);
        avgTable.setOptions(this.options);
        avgTable.setClassNames(className);
        avgTable.setStationNames(stationName);
        return attachTruncation(avgTable);
    }

    /**
     * Returns a table of average station metrics organized by job classes using specified handles and keepDisabled option.
     *
     * @param avgHandles custom handles for performance metrics
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgTable(SolverAvgHandles avgHandles, boolean keepDisabled) {
        assertNetworkModel("getAvgTable");
        SolverAvgHandles originalHandles = this.avgHandles;
        this.avgHandles = avgHandles;
        try {
            return getAvgTable(keepDisabled);
        } finally {
            this.avgHandles = originalHandles;
        }
    }

    /**
     * Returns a table of average station metrics organized by job classes using individual handles and keepDisabled option.
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        assertNetworkModel("getAvgTable");
        SolverAvgHandles customHandles = new SolverAvgHandles(Q, U, R, W, T, A);
        return getAvgTable(customHandles, keepDisabled);
    }

    /**
     * Performance sensitivities with respect to service rates.
     *
     * <p>Returns a table with one row per (Station, JobClass) giving the derivative of
     * that row's mean performance measures with respect to that station-class service
     * RATE: dTput_dRate, dRespT_dRate, dQLen_dRate and dUtil_dRate. Every derivative
     * is with respect to the row's OWN rate, i.e. the diagonal of the full parameter
     * Jacobian.</p>
     *
     * <p>Two branches produce the derivatives, selected automatically:</p>
     *
     * <p>"exact": analytic differentiation of a product-form recursion, exact to
     * machine precision and cheaper than a single extra solve. Closed networks use
     * {@code pfqn_sens} (differentiated MVA), open networks the closed-form BCMP
     * sensitivities, their stations being decoupled. Rate derivatives follow the chain
     * rule d(.)/d(rate) = -(L/rate) d(.)/dL, since L(i,r) = visits(i,r)/rate(i,r).
     * Available only on the solvers that evaluate that recursion, {@code SolverMVA}
     * and {@code SolverNC}, and only for single-server queues plus an optional delay.
     * A mixed (open+closed) model differentiates the mixed MVA of {@code pfqn_mvamx}:
     * the closed chains see the demands inflated by 1/(1-U_open) and the open classes
     * the closed queue at their arrival instants.</p>
     *
     * <p>"fd": forward or central finite differences on the CALLING solver's own
     * predictions: the service process at (station,class) is rate-scaled by (1+h), the
     * same solver with the same options is re-run, and the difference quotient is
     * formed. This costs 1+M*R solves (forward) or 2*M*R (central), and it is the only
     * branch that applies to non-product-form models, so it is what every solver other
     * than {@code SolverMVA} and {@code SolverNC} uses.</p>
     *
     * <p>The branch actually taken is reported by
     * {@link NetworkSensitivityTable#getMethod()}. The raw {@code pfqn_sens} result,
     * which carries the full Jacobian that this table shows only the diagonal of, is
     * on {@link NetworkSensitivityTable#getSens()}; it is the second output that the
     * MATLAB reference returns alongside the table, and is null on the open exact
     * branch and on the finite-difference branch.</p>
     *
     * @return table of per-class rate sensitivities
     * @see #getSensitivityTable(String, double, String)
     * @see NetworkSensitivityTable
     * @see #getMomentTable(int[])
     */
    public NetworkSensitivityTable getSensitivityTable() {
        return getSensitivityTable("auto", Double.NaN, "forward");
    }

    /**
     * Performance sensitivities with respect to service rates, with an explicit
     * branch, step and difference scheme. Counterpart of MATLAB's
     * {@code getSensitivityTable(self, 'method', M, 'step', H, 'scheme', S)}.
     *
     * @param method one of "auto" (exact where available and in scope, finite
     *               differences otherwise), "exact", "fd"
     * @param step   relative step of the rate perturbation; NaN selects the default,
     *               1e-4 for the deterministic solvers and 1e-2 for the simulators
     *               under "forward", whose Monte Carlo error would otherwise dominate
     *               the difference quotient. A simulator under "central" with NaN
     *               does not use a fixed step: the step is tuned per row by the
     *               EM-CFD scheme of Li and Lam (2020), see
     *               {@link jline.api.sim.SimFdEmcfd}. The sample budget is split
     *               into 32 replications of samples/32 each (the cost of the
     *               fixed-step central sweep); the first quarter, at varied pilot
     *               steps, estimate f''' and the noise variance, and the rest run
     *               at the MSE-optimal step. Replication k runs both perturbed
     *               solves with seed (solver seed + k - 1). The steps used are on
     *               {@link NetworkSensitivityTable#getStep()}.
     * @param scheme "forward" or "central"
     * @return table of per-class rate sensitivities
     * @throws RuntimeException if the arguments are invalid, or if "exact" is asked of
     *                          a solver or a model that is out of the analytic scope
     * @see #getSensitivityTable()
     */
    public NetworkSensitivityTable getSensitivityTable(String method, double step, String scheme) {
        assertNetworkModel("getSensitivityTable");
        String meth = (method == null) ? "auto" : method.toLowerCase();
        String sch = (scheme == null) ? "forward" : scheme.toLowerCase();
        if (!"auto".equals(meth) && !"exact".equals(meth) && !"fd".equals(meth)) {
            line_error(mfilename(new Object() {
            }), "The method must be one of 'auto', 'exact', 'fd'.");
        }
        if (!"forward".equals(sch) && !"central".equals(sch)) {
            line_error(mfilename(new Object() {
            }), "The scheme must be 'forward' or 'central'.");
        }

        NetworkStruct sn = model.getStruct();
        int R = sn.nclasses;

        List<Integer> queueIndices = new ArrayList<Integer>();
        for (int i = 0; i < sn.nodetype.size(); i++) {
            if (sn.nodetype.get(i) == NodeType.Queue) {
                queueIndices.add(Integer.valueOf(i));
            }
        }
        int Mq = queueIndices.size();

        boolean exactAvailable = supportsExactSensitivity();
        String scopeMsg = exactSensitivityScope(sn);
        boolean useExact;
        if ("exact".equals(meth)) {
            if (!exactAvailable) {
                line_error(mfilename(new Object() {
                }), "Exact analytic sensitivities differentiate a product-form recursion and are "
                        + "available on SolverMVA and SolverNC only; " + this.getClass().getSimpleName()
                        + " must use 'fd'.");
            }
            if (scopeMsg != null) {
                line_error(mfilename(new Object() {
                }), scopeMsg);
            }
            useExact = true;
        } else if ("fd".equals(meth)) {
            useExact = false;
        } else {
            useExact = exactAvailable && scopeMsg == null;
        }

        SensitivityBlocks blk;
        String methodUsed;
        if (useExact) {
            blk = sensitivityExact(sn, queueIndices, R);
            methodUsed = "exact";
        } else {
            blk = sensitivityFD(sn, queueIndices, R, step, "central".equals(sch));
            methodUsed = "fd";
        }

        List<String> stationName = new ArrayList<String>();
        List<String> className = new ArrayList<String>();
        List<Double> dTput = new ArrayList<Double>();
        List<Double> dRespT = new ArrayList<Double>();
        List<Double> dQLen = new ArrayList<Double>();
        List<Double> dUtil = new ArrayList<Double>();
        for (int ist = 0; ist < Mq; ist++) {
            int node = queueIndices.get(ist).intValue();
            for (int r = 0; r < R; r++) {
                if (!blk.mask[ist][r]) {
                    continue;
                }
                stationName.add(sn.nodenames.get(node));
                className.add(sn.classnames.get(r));
                dTput.add(Double.valueOf(blk.dTput.get(ist, r)));
                dRespT.add(Double.valueOf(blk.dRespT.get(ist, r)));
                dQLen.add(Double.valueOf(blk.dQLen.get(ist, r)));
                dUtil.add(Double.valueOf(blk.dUtil.get(ist, r)));
            }
        }

        NetworkSensitivityTable table = new NetworkSensitivityTable(dTput, dRespT, dQLen, dUtil);
        table.setOptions(this.options);
        table.setStationNames(stationName);
        table.setClassNames(className);
        table.setSens(blk.sens);
        table.setMethod(methodUsed);
        if (blk.step != null) {
            List<Double> stepUsed = new ArrayList<Double>();
            for (int ist = 0; ist < Mq; ist++) {
                for (int r = 0; r < R; r++) {
                    if (blk.mask[ist][r]) {
                        stepUsed.add(Double.valueOf(blk.step[ist][r]));
                    }
                }
            }
            table.setStep(stepUsed);
        }
        return table;
    }

    /**
     * True when the solver evaluates a product-form recursion that
     * {@link #getSensitivityTable()} can differentiate analytically. False here, so
     * that a solver reaching this base implementation obtains its sensitivities by
     * finite differences on its own predictions. Overridden by {@code SolverMVA} and
     * {@code SolverNC}.
     *
     * @return false
     */
    public boolean supportsExactSensitivity() {
        return false;
    }

    /**
     * The four derivative blocks of a sensitivity computation, plus the row mask and
     * the raw differentiated-MVA result. Java has no multiple returns; this is the
     * MATLAB helpers' output list.
     */
    private static class SensitivityBlocks {
        Matrix dTput;
        Matrix dRespT;
        Matrix dQLen;
        Matrix dUtil;
        boolean[][] mask;
        Ret.pfqnSens sens;
        /** relative step of each row on the finite-difference branch, else null */
        double[][] step;

        SensitivityBlocks(int Mq, int R) {
            this.dTput = new Matrix(Mq, R);
            this.dRespT = new Matrix(Mq, R);
            this.dQLen = new Matrix(Mq, R);
            this.dUtil = new Matrix(Mq, R);
            this.mask = new boolean[Mq][R];
            this.sens = null;
        }
    }

    /**
     * Scope of the analytic branch: single-server stations (a delay, with infinite
     * servers, is allowed), in an open, closed or mixed model. Class switching is
     * supported: the branch aggregates classes into chains before differentiating.
     *
     * @param sn the network structure
     * @return null when the model is in scope, otherwise MATLAB's rejection message
     */
    private String exactSensitivityScope(NetworkStruct sn) {
        Ret.snGetProductFormParams pf;
        try {
            pf = snGetProductFormParams(sn);
        } catch (Exception e) {
            return "getSensitivityTable could not extract the product-form parameters of this model.";
        }
        Matrix S = pf.S;
        // Multiserver stations are out of scope: pfqn_sens and the closed-form BCMP
        // branch are both single-server statements. An infinite S is a delay, which
        // is allowed. Mirrors MATLAB's any(S(isfinite(S)) > 1).
        if (S != null) {
            for (int i = 0; i < S.length(); i++) {
                double s = S.get(i);
                if (!Double.isNaN(s) && !isInf(s) && s > 1) {
                    return "getSensitivityTable supports single-server stations only.";
                }
            }
        }
        return null;
    }

    /**
     * Analytic branch: differentiated MVA (closed) or closed-form BCMP (open), both
     * evaluated at CHAIN level and then disaggregated back to the classes.
     *
     * <p>A product-form model is solved per chain, not per class: a chain carries the
     * population and the arrival rate, and a class is a share of it. With class
     * switching the two differ, the whole chain population sitting on the reference
     * class, so the recursion must see the chain demands
     * Dc(i,c) = sum_{r in c} D(i,r), Nc(c) = sum_{r in c} N(r), Zc likewise. The
     * parameter of the table is still the per-class rate mu(i,r), which enters exactly
     * one chain demand, giving the chain rule
     * d(.)/dmu(i,r) = -(D(i,r)/mu(i,r)) d(.)/dDc(i,c). The per-class measures are then
     * composed from the chain ones, which is also what fixes the visit ratios: a class
     * throughput at a station is X_c*v(i,r) and a per-visit response time is
     * Q(i,r)/T(i,r), whereas the chain quantities are per chain and per visit-chain
     * respectively.</p>
     *
     * @param sn           the network structure
     * @param queueIndices the node indices of the queues, in table order
     * @param R            the number of classes
     * @return the derivative blocks
     */
    private SensitivityBlocks sensitivityExact(NetworkStruct sn, List<Integer> queueIndices, int R) {
        Ret.snGetProductFormParams pf = snGetProductFormParams(sn);
        Matrix lambda = pf.lambda;
        Matrix D = pf.D;
        Matrix Np = pf.N;
        Matrix Z = pf.Z;
        Matrix N = sn.njobs;

        boolean isOpen = false;
        boolean anyClosed = false;
        for (int r = 0; r < R; r++) {
            if (isInf(N.get(r))) {
                isOpen = true;
            } else {
                anyClosed = true;
            }
        }
        int Mq = queueIndices.size();
        int C = sn.nchains;
        SensitivityBlocks blk = new SensitivityBlocks(Mq, R);
        double[][] rates = new double[Mq][R];
        for (int ist = 0; ist < Mq; ist++) {
            int sIdx = (int) sn.nodeToStation.get(queueIndices.get(ist).intValue());
            for (int r = 0; r < R; r++) {
                rates[ist][r] = sn.rates.get(sIdx, r);
                blk.mask[ist][r] = isFiniteRate(rates[ist][r]) && rates[ist][r] > 0
                        && D.get(ist, r) > 0;
            }
        }

        // chainOf[r] is the chain class r belongs to; Dc, Zc, Nc and lambdac
        // aggregate the per-class quantities over the classes of each chain.
        Matrix Zrow = sumColumns(Z, R);
        int[] chainOf = new int[R];
        Matrix Dc = new Matrix(Mq, C);
        double[] Zc = new double[C];
        double[] Nc = new double[C];
        double[] lambdac = new double[C];
        for (int c = 0; c < C; c++) {
            for (int r = 0; r < R; r++) {
                if (sn.chains.get(c, r) == 0) {
                    continue;
                }
                chainOf[r] = c;
                for (int ist = 0; ist < Mq; ist++) {
                    Dc.set(ist, c, Dc.get(ist, c) + D.get(ist, r));
                }
                Zc[c] += Zrow.get(0, r);
                if (!isInf(Np.get(r)) && !Double.isNaN(Np.get(r))) {
                    Nc[c] += Np.get(r);
                }
                // a class reached only by class switching has no source rate (NaN): it adds no external arrivals
                if (!Double.isNaN(lambda.get(r))) {
                    lambdac[c] += lambda.get(r);
                }
            }
        }

        if (isOpen && anyClosed) {
            // ---- mixed branch: differentiated mixed MVA (pfqn_mvamx) ---------
            // The open chains load station i with Uo(i) = sum of their
            // rho(i,r) = lambdac(c)*D(i,r). The closed chains are then solved by MVA on
            // the inflated demands Dt(i,k) = Dc(i,k)/(1-Uo(i)), and an open class sees
            // the closed queue at its arrival instants:
            //   Q(i,r) = rho(i,r)*(1+Qct(i))/(1-Uo(i)),  Qct(i) = sum_k Q(i,k).
            // A closed rate mu(i,r) enters only Dt(i,k) of its own chain, so its chain
            // factor is -D(i,r)/mu(i,r)/(1-Uo(i)); an open rate moves Uo(i), and
            // through it every Dt(i,k) at that station.
            boolean[] openClass = new boolean[R];
            for (int r = 0; r < R; r++) {
                openClass[r] = isInf(N.get(r));
            }
            int[] kOf = new int[C];
            List<Integer> closedChains = new ArrayList<Integer>();
            for (int c = 0; c < C; c++) {
                boolean hasOpen = false;
                for (int r = 0; r < R; r++) {
                    if (sn.chains.get(c, r) != 0 && openClass[r]) {
                        hasOpen = true;
                    }
                }
                if (hasOpen) {
                    kOf[c] = -1;
                } else {
                    kOf[c] = closedChains.size();
                    closedChains.add(c);
                }
            }
            int Ck = closedChains.size();
            Matrix rho = new Matrix(Mq, R);
            double[] Uo = new double[Mq];
            for (int ist = 0; ist < Mq; ist++) {
                for (int r = 0; r < R; r++) {
                    if (openClass[r] && D.get(ist, r) > 0) {
                        rho.set(ist, r, lambdac[chainOf[r]] * D.get(ist, r));
                    }
                    Uo[ist] += rho.get(ist, r);
                }
            }
            // An open load at or above 1 leaves the mixed model without a steady
            // state; the inflated demands Dc/(1-Uo) would then be negative or Inf.
            for (int ist = 0; ist < Mq; ist++) {
                if (!(Uo[ist] < 1)) {
                    // %g of the load as MATLAB prints it (6 significant digits, no trailing zeros)
                    String load = (Double.isNaN(Uo[ist]) || Double.isInfinite(Uo[ist])) ? String.valueOf(Uo[ist])
                            : new java.math.BigDecimal(Uo[ist]).round(new java.math.MathContext(6)).stripTrailingZeros().toPlainString();
                    throw new jline.io.LineInputException(ErrorId.input("Unstable"),
                            "getSensitivityTable: the open classes load station " + (ist + 1) + " to " + load
                                    + " >= 1; the mixed model is unstable and has no exact sensitivities.");
                }
            }
            Matrix Dt = new Matrix(Mq, Ck);
            Matrix Ncm = new Matrix(1, Ck);
            Matrix Zcm = new Matrix(1, Ck);
            for (int k = 0; k < Ck; k++) {
                int c = closedChains.get(k);
                Ncm.set(0, k, Nc[c]);
                Zcm.set(0, k, Zc[c]);
                for (int ist = 0; ist < Mq; ist++) {
                    Dt.set(ist, k, Dc.get(ist, c) / (1 - Uo[ist]));
                }
            }
            blk.sens = pfqn_sens(Dt, Ncm, Zcm);
            for (int ist = 0; ist < Mq; ist++) {
                double den = 1 - Uo[ist];
                double Qct = 0.0;
                for (int k = 0; k < Ck; k++) {
                    Qct += blk.sens.Q.get(ist, k);
                }
                for (int r = 0; r < R; r++) {
                    if (!blk.mask[ist][r]) {
                        continue;
                    }
                    int c = chainOf[r];
                    double rate = rates[ist][r];
                    double Dir = D.get(ist, r);
                    if (kOf[c] >= 0) {
                        int k = kOf[c];
                        double visits = Dir * rate;
                        int p = ist * Ck + k;
                        double chain = -Dir / rate;       // dDc(i,c)/dmu(i,r)
                        double chainT = chain / den;      // dDt(i,k)/dmu(i,r)
                        double Xc = blk.sens.X.get(k);
                        double Qc = blk.sens.Q.get(ist, k);
                        double dXc = blk.sens.dX.get(k, p) * chainT;
                        double dQc = blk.sens.dQ[p].get(ist, k) * chainT;
                        double alpha = Dir / Dc.get(ist, c);
                        double dalpha = chain * (Dc.get(ist, c) - Dir)
                                / (Dc.get(ist, c) * Dc.get(ist, c));
                        double Qir = alpha * Qc;
                        double dQir = dalpha * Qc + alpha * dQc;
                        double Tir = Xc * visits;
                        double dTir = dXc * visits;
                        blk.dTput.set(ist, r, dTir);
                        blk.dQLen.set(ist, r, dQir);
                        blk.dUtil.set(ist, r, dXc * Dir + Xc * chain);
                        if (Tir > 0) {
                            blk.dRespT.set(ist, r, (dQir * Tir - Qir * dTir) / (Tir * Tir));
                        }
                    } else {
                        double drho = -rho.get(ist, r) / rate;
                        double dUo = drho;                // own class only
                        // dQct(i)/dmu(i,r), through every inflated demand at station i
                        double dQct = 0.0;
                        for (int k2 = 0; k2 < Ck; k2++) {
                            int c2 = closedChains.get(k2);
                            if (Dc.get(ist, c2) <= 0) {
                                continue;
                            }
                            double dDt = Dc.get(ist, c2) * dUo / (den * den);
                            int p2 = ist * Ck + k2;
                            double sumdQ = 0.0;
                            for (int k = 0; k < Ck; k++) {
                                sumdQ += blk.sens.dQ[p2].get(ist, k);
                            }
                            dQct += sumdQ * dDt;
                        }
                        double G = 1 + Qct;
                        double svct = 1.0 / rate;
                        double dsvct = -svct / rate;
                        double rhoir = rho.get(ist, r);
                        blk.dQLen.set(ist, r, drho * G / den + rhoir * dQct / den
                                + rhoir * G * dUo / (den * den));
                        blk.dRespT.set(ist, r, dsvct * G / den + svct * dQct / den
                                + svct * G * dUo / (den * den));
                        blk.dUtil.set(ist, r, drho);
                        blk.dTput.set(ist, r, 0.0);   // open throughput = lambda*visits (fixed)
                    }
                }
            }
        } else if (!isOpen) {
            // ---- closed branch: differentiated MVA at chain level ------------
            Matrix Ncm = new Matrix(1, C);
            Matrix Zcm = new Matrix(1, C);
            for (int c = 0; c < C; c++) {
                Ncm.set(0, c, Nc[c]);
                Zcm.set(0, c, Zc[c]);
            }
            blk.sens = pfqn_sens(Dc, Ncm, Zcm);
            for (int ist = 0; ist < Mq; ist++) {
                for (int r = 0; r < R; r++) {
                    if (!blk.mask[ist][r]) {
                        continue;
                    }
                    int c = chainOf[r];
                    if (Dc.get(ist, c) <= 0) {
                        continue;
                    }
                    double rate = rates[ist][r];
                    double Dir = D.get(ist, r);
                    double visits = Dir * rate;       // chain-normalized visit ratio
                    int p = ist * C + c;
                    double chain = -Dir / rate;       // dDc(i,c)/dmu(i,r)
                    double Xc = blk.sens.X.get(c);
                    double Qc = blk.sens.Q.get(ist, c);
                    double dXc = blk.sens.dX.get(c, p) * chain;
                    double dQc = blk.sens.dQ[p].get(ist, c) * chain;
                    // Class share of the chain queue at this station, and its own
                    // dependence on the rate.
                    double alpha = Dir / Dc.get(ist, c);
                    double dalpha = chain * (Dc.get(ist, c) - Dir)
                            / (Dc.get(ist, c) * Dc.get(ist, c));
                    double Qir = alpha * Qc;
                    double dQir = dalpha * Qc + alpha * dQc;
                    double Tir = Xc * visits;
                    double dTir = dXc * visits;
                    blk.dTput.set(ist, r, dTir);
                    blk.dQLen.set(ist, r, dQir);
                    blk.dUtil.set(ist, r, dXc * Dir + Xc * chain);
                    if (Tir > 0) {
                        // Per-visit response time by Little's law, R = Q/T.
                        blk.dRespT.set(ist, r, (dQir * Tir - Qir * dTir) / (Tir * Tir));
                    }
                }
            }
        } else {
            // ---- open branch: exact closed-form BCMP -------------------------
            // rho(i,r) = lambdac(c)*D(i,r) with c the chain of r; U(i) = sum_r
            // rho(i,r). The stations decouple, so only the own service rate mu(i,r)
            // moves the measures at (i,r). The throughput T(i,r) = lambdac(c)*v(i,r)
            // is fixed by the arrival rate, hence its rate derivative is exactly zero.
            Matrix rho = new Matrix(Mq, R);
            for (int ist = 0; ist < Mq; ist++) {
                for (int r = 0; r < R; r++) {
                    if (D.get(ist, r) > 0) {
                        rho.set(ist, r, lambdac[chainOf[r]] * D.get(ist, r));
                    }
                }
            }
            for (int ist = 0; ist < Mq; ist++) {
                double Ui = 0.0;
                for (int r = 0; r < R; r++) {
                    Ui += rho.get(ist, r);
                }
                double denom = 1 - Ui;
                for (int r = 0; r < R; r++) {
                    if (!blk.mask[ist][r]) {
                        continue;
                    }
                    double rate = rates[ist][r];
                    double svct = 1.0 / rate;         // per-visit service time
                    double drho = -rho.get(ist, r) / rate;
                    double dU = drho;                 // own class only
                    double dsvct = -svct / rate;
                    blk.dRespT.set(ist, r, (dsvct * denom + svct * dU) / (denom * denom));
                    blk.dQLen.set(ist, r, (drho * denom + rho.get(ist, r) * dU) / (denom * denom));
                    blk.dUtil.set(ist, r, drho);
                    blk.dTput.set(ist, r, 0.0);   // open throughput = lambda*visits (fixed)
                }
            }
        }
        return blk;
    }

    /**
     * Finite-difference branch: re-run the calling solver on rate-perturbed copies of
     * the model. The perturbation is a pure time scaling of the service process, so
     * the shape of the distribution, and in particular its SCV, is preserved and only
     * the rate moves.
     *
     * @param sn           the network structure
     * @param queueIndices the node indices of the queues, in table order
     * @param R            the number of classes
     * @param step         the relative rate step, or NaN for the default
     * @param central      true for central differences, false for forward
     * @return the derivative blocks
     */
    private SensitivityBlocks sensitivityFD(NetworkStruct sn, List<Integer> queueIndices, int R,
                                            double step, boolean central) {
        int Mq = queueIndices.size();
        boolean isSimulation = (this instanceof SolverSSA) || (this instanceof SolverJMT)
                || (this instanceof SolverLDES);

        double h = step;
        if (Double.isNaN(h)) {
            h = isSimulation ? 1e-2 : 1e-4;
        }
        if (Double.isInfinite(h) || h <= 0 || h >= 1) {
            line_error(mfilename(new Object() {
            }), "The finite-difference step must be a scalar in (0,1).");
        }
        if (isSimulation && this.options != null && this.options.seed <= 0) {
            // Common random numbers: the base and perturbed runs must share a seed,
            // otherwise the difference quotient measures Monte Carlo noise. Every run
            // reuses this solver's options object, so pinning it here pins it for all.
            this.options.seed = 23000;
        }
        // A simulator differenced centrally with no step given takes the tuned step.
        boolean tuned = central && Double.isNaN(step) && isSimulation;

        // The rates are read before any perturbation: refreshProcesses rewrites
        // sn.rates in place, and the difference quotient needs the unperturbed value.
        Matrix rates0 = sn.rates.copy();
        boolean[][] visited = visitMask(sn);
        SensitivityBlocks blk = new SensitivityBlocks(Mq, R);
        for (int ist = 0; ist < Mq; ist++) {
            int sIdx = (int) sn.nodeToStation.get(queueIndices.get(ist).intValue());
            for (int r = 0; r < R; r++) {
                double rate = rates0.get(sIdx, r);
                blk.mask[ist][r] = isFiniteRate(rate) && rate > 0 && visited[sIdx][r];
            }
        }
        blk.step = new double[Mq][R];
        for (int ist = 0; ist < Mq; ist++) {
            Arrays.fill(blk.step[ist], h);
        }
        if (tuned) {
            sensitivityTuned(sn, queueIndices, R, rates0, blk);
            return blk;
        }

        SolverResult base = solveOnceForSensitivity();

        List<Station> stations = model.getStations();
        List<JobClass> classes = model.getClasses();
        for (int ist = 0; ist < Mq; ist++) {
            int sIdx = (int) sn.nodeToStation.get(queueIndices.get(ist).intValue());
            Station station = stations.get(sIdx);
            for (int r = 0; r < R; r++) {
                if (!blk.mask[ist][r]) {
                    continue;
                }
                JobClass jobclass = classes.get(r);
                double rate = rates0.get(sIdx, r);
                Distribution baseDist = station.getServiceProcess(jobclass);
                SolverResult plus;
                SolverResult minus;
                double denom;
                try {
                    setServiceForSensitivity(station, jobclass,
                            DistributionScaling.scaleRate(baseDist, 1 + h));
                    plus = solveOnceForSensitivity();
                    if (central) {
                        setServiceForSensitivity(station, jobclass,
                                DistributionScaling.scaleRate(baseDist, 1 - h));
                        minus = solveOnceForSensitivity();
                        denom = 2 * rate * h;
                    } else {
                        minus = base;
                        denom = rate * h;
                    }
                } finally {
                    setServiceForSensitivity(station, jobclass, baseDist);
                }
                blk.dTput.set(ist, r, (plus.TN.get(sIdx, r) - minus.TN.get(sIdx, r)) / denom);
                blk.dRespT.set(ist, r, (plus.RN.get(sIdx, r) - minus.RN.get(sIdx, r)) / denom);
                blk.dQLen.set(ist, r, (plus.QN.get(sIdx, r) - minus.QN.get(sIdx, r)) / denom);
                blk.dUtil.set(ist, r, (plus.UN.get(sIdx, r) - minus.UN.get(sIdx, r)) / denom);
            }
        }
        return blk;
    }

    /** Replications of the tuned simulator central branch. */
    private static final int FD_EMCFD_PAIRS = 32;
    /** E-stage allocation ratio of the tuned simulator central branch. */
    private static final double FD_EMCFD_LAMBDA = 0.25;

    /**
     * Central differences of a simulator at the EM-CFD step of Li and Lam (2020), see
     * {@link jline.api.sim.SimFdEmcfd}. The differentiation variable is the relative
     * rate perturbation x, mu -> mu*(1+x), so d(.)/dmu = f'(0)/mu, and the pilot law
     * and the step bounds are unit-free. The sample budget of the fixed-step central
     * sweep (two solves of options.samples each) is split evenly over the pairs, and
     * pair k runs both its solves with seed (solver seed + k - 1).
     */
    private void sensitivityTuned(NetworkStruct sn, List<Integer> queueIndices, int R,
                                  Matrix rates0, SensitivityBlocks blk) {
        final SolverOptions baseOptions = getOptions();
        final int seed0 = baseOptions.seed;
        final int repSamples = Math.max(1, (int) Math.ceil(baseOptions.samples / (double) FD_EMCFD_PAIRS));
        List<Station> stations = model.getStations();
        List<JobClass> classes = model.getClasses();
        for (int ist = 0; ist < queueIndices.size(); ist++) {
            final int sIdx = (int) sn.nodeToStation.get(queueIndices.get(ist).intValue());
            final Station station = stations.get(sIdx);
            for (int r = 0; r < R; r++) {
                if (!blk.mask[ist][r]) {
                    continue;
                }
                final JobClass jobclass = classes.get(r);
                final int rr = r;
                double rate = rates0.get(sIdx, r);
                final Distribution baseDist = station.getServiceProcess(jobclass);
                SimFdEmcfd.Result out;
                try {
                    out = SimFdEmcfd.sim_fd_emcfd(new SimFdEmcfd.Evaluator() {
                        @Override
                        public double[] eval(double x, int k) {
                            setServiceForSensitivity(station, jobclass,
                                    DistributionScaling.scaleRate(baseDist, 1 + x));
                            SolverOptions opts = baseOptions.copy();
                            opts.seed = seed0 + k - 1;
                            opts.samples = repSamples;
                            SolverResult res = solveOnceForSensitivity(opts);
                            return new double[]{res.TN.get(sIdx, rr), res.RN.get(sIdx, rr),
                                    res.QN.get(sIdx, rr), res.UN.get(sIdx, rr)};
                        }
                    }, 0.0, FD_EMCFD_PAIRS, FD_EMCFD_LAMBDA, 0.1, 1e-4, 0.5, null);
                } finally {
                    setServiceForSensitivity(station, jobclass, baseDist);
                }
                blk.dTput.set(ist, r, out.grad[0] / rate);
                blk.dRespT.set(ist, r, out.grad[1] / rate);
                blk.dQLen.set(ist, r, out.grad[2] / rate);
                blk.dUtil.set(ist, r, out.grad[3] / rate);
                blk.step[ist][r] = out.delta;
            }
        }
    }

    /**
     * Solves with a fresh instance of the calling solver class, carrying its options
     * over so that seeds, tolerances and method selection are those of the caller. A
     * fresh instance is used because a solver caches its results, and a reset alone
     * would not discard a warm start.
     *
     * @return the mean performance measures under this solver's method
     */
    private SolverResult solveOnceForSensitivity() {
        return solveOnceForSensitivity(getOptions());
    }

    /**
     * Solves with a fresh instance of the calling solver class under the given options.
     *
     * @param opts the options of the fresh instance
     * @return the mean performance measures under this solver's method
     */
    private SolverResult solveOnceForSensitivity(SolverOptions opts) {
        return newSolverForRerun(this.model, opts).getAvg();
    }

    private NetworkSolver newSolverForRerun(Network network, SolverOptions opts) {
        try {
            Constructor<? extends NetworkSolver> ctor =
                    getClass().getConstructor(Network.class, SolverOptions.class);
            return ctor.newInstance(network, opts);
        } catch (java.lang.reflect.InvocationTargetException e) {
            throw LineException.propagate(e.getCause());
        } catch (ReflectiveOperationException e) {
            throw LineException.create(ErrorId.internal("Invariant"), "Cannot instantiate "
                    + getClass().getSimpleName() + " with (Network, SolverOptions)", e);
        }
    }

    /**
     * Installs a service process at a station-class and refreshes the model, so that
     * the cached structure carries the perturbed rate.
     *
     * @param jobclass the job class
     * @param distrib  the service process to install
     */
    private void setServiceForSensitivity(Station station, JobClass jobclass, Distribution distrib) {
        station.setService(jobclass, distrib);
        model.refreshProcesses();
    }

    /**
     * A (nstations x nclasses) mask of the station-class pairs that carry visits, used
     * in place of the demand matrix, which a non-product-form model may not admit.
     *
     * @param sn the network structure
     * @return the visit mask
     */
    private static boolean[][] visitMask(NetworkStruct sn) {
        boolean[][] visited = new boolean[sn.nstations][sn.nclasses];
        for (int c = 0; c < sn.nchains; c++) {
            Matrix V = sn.visits.get(Integer.valueOf(c));
            if (V == null || V.isEmpty()) {
                continue;
            }
            for (int i = 0; i < sn.nstations; i++) {
                for (int r = 0; r < sn.nclasses; r++) {
                    if (V.get(i, r) > GlobalConstants.Zero) {
                        visited[i][r] = true;
                    }
                }
            }
        }
        return visited;
    }

    /**
     * MATLAB's isfinite for a rate: false for both NaN and an infinite rate.
     *
     * @return true if the rate is a finite number
     */
    private static boolean isFiniteRate(double rate) {
        return !Double.isNaN(rate) && !isInf(rate);
    }

    /**
     * Number of population points the exact moment recursion would visit, prod(N+1)
     * over the closed classes.
     */
    private static double latticePoints(Matrix Np) {
        double pts = 1.0;
        for (int r = 0; r < Np.length(); r++) {
            double nr = Np.get(r);
            if (!isInf(nr) && nr > 0) {
                pts *= (nr + 1.0);
            }
        }
        return pts;
    }

    /**
     * Whether the approximate queue-length branch is taken. The exact recursion is
     * exponential in the number of CLASSES, not in the population, which is what the
     * lattice gate guards against.
     */
    private static boolean useMomlinBranch(String momMethod, Matrix Np) {
        if ("momlin".equals(momMethod)) {
            return true;
        }
        if ("exact".equals(momMethod)) {
            return false;
        }
        return latticePoints(Np) > 1e6;
    }

    /**
     * Reshapes Pfqn_momlin's cross-station covariance tensor into the per-station
     * R x R blocks that Pfqn_sens_mva returns, so both branches fill
     * {@code NetworkMomentResult.QCov} identically.
     */
    private static Matrix[] momlinStationBlocks(Matrix[][] QCovFull, int M, int R) {
        Matrix[] blocks = new Matrix[M];
        for (int i = 0; i < M; i++) {
            Matrix b = new Matrix(R, R);
            for (int r = 0; r < R; r++) {
                for (int s = 0; s < R; s++) {
                    double v = 0.5 * (QCovFull[i][r].get(i, s) + QCovFull[i][s].get(i, r));
                    b.set(r, s, v);
                }
            }
            blocks[i] = b;
        }
        return blocks;
    }

    /**
     * Exact higher moments of the per-class performance measures, up to the second
     * moment.
     *
     * @return table of per-class queue-length and response-time moments
     * @see #getMomentTable(int[])
     */
    public NetworkMomentTable getMomentTable() {
        return getMomentTable(2);
    }

    /**
     * Exact higher moments of the per-class performance measures, up to the given
     * moment order.
     *
     * <p>A scalar order k is read as the set 1..k, "everything up to order k", so
     * that {@code getMomentTable(2)} means "up to the second moment" and not "the
     * second moment alone". Use {@link #getMomentTable(int[])} to select an explicit
     * set of orders.</p>
     *
     * @param order the highest moment order to report, an integer in 1..3
     * @return table of per-class queue-length and response-time moments
     * @see #getMomentTable(int[])
     */
    public NetworkMomentTable getMomentTable(int order) {
        return getMomentTable(momentOrderUpTo(order, 3));
    }

    /**
     * Exact higher moments of the per-class performance measures.
     *
     * <p>Returns a table with one row per (Station, JobClass) giving, in addition to
     * the means that {@link #getAvgTable()} reports, the higher moments of that
     * row's queue length and response time. {@code order} is a SET of moment orders,
     * taken literally: order 1 contributes QLen and RespT, order 2 contributes
     * QLenVar, QLenSCV, RespTVar and RespTSCV, order 3 contributes QLenSkew and
     * RespTSkew. So {@code new int[]{1,2}} is the default and is the same as the
     * scalar 2, while {@code new int[]{2,3}} selects the second moments and the
     * skewness without the means.</p>
     *
     * <p>Order 3 also adds QLenSkew, the skewness of the per-class queue length.
     * That quantity is reachable because the generating parameter need not scale a
     * whole demand column: scaling L(i,r) alone is Theorem 1 of Akyildiz and Strelen
     * with the class subset T = {r}, and it generates the moments of n(i,r) itself.
     * QLenSkew comes from {@code Pfqn_sens_mom} on closed single-server models and
     * from {@code Pfqn_sens_momldmx} (load-dependent, mixed or purely open) on every
     * other model the table supports.</p>
     *
     * <p>All of it is exact, not simulated and not approximated. The queue-length
     * moments come from the product-form identity Cov[n(i,r),n(j,s)] = L(j,s)
     * dQ(i,r)/dL(j,s), evaluated by the {@code Pfqn_sens_*} family.</p>
     *
     * <p>RESPONSE-TIME MOMENTS ARE FCFS OR PROCESSOR-SHARING. RespTVar, RespTSCV and
     * RespTSkew are NaN at any station that is neither, and at an LCFS center in
     * particular, because the sojourn-time distribution there is not known in general
     * (Strelen 1990, Section 4) and a wrong value is worse than a blank. The mean
     * RespT is always reported, since it needs no distributional result.</p>
     *
     * <p>The FCFS moments come from {@code Pfqn_sens_respt} and are closed-model
     * only. The processor-sharing moments come from Mitra and Morrison (1983) and
     * cover two configurations, both requiring exponential single-server service:
     * purely open, where {@code Qsys_mm1_ps} is exact at any PS station whose
     * arrivals are Poisson, that is, that lies on no routing cycle; and purely
     * closed, where {@code Pfqn_respt_ps_moments} covers the terminal-driven system
     * the paper analyses, one PS station visited once per think cycle with delay
     * stations holding the think time. A PS station outside those configurations
     * keeps RespTVar = NaN.</p>
     *
     * <p>Scope by model type: closed single-server uses {@code pfqn_sens_mva};
     * closed multiserver and mixed open/closed use {@code pfqn_sens_mvaldmx}; purely
     * open single-server uses the exact BCMP closed form; purely open multiserver is
     * not supported.</p>
     *
     * <p>The raw results, including the full covariance matrices that this table
     * shows only the diagonal of, are on {@link NetworkMomentTable#getMoments()}.</p>
     *
     * @param order the set of moment orders to report; each must be an integer in
     *              1..3. Null or empty selects the default, up to the second moment.
     * @return table of per-class queue-length and response-time moments
     * @see #getMomentStationTable(int[])
     * @see #getAvgTable()
     */
    public NetworkMomentTable getMomentTable(int[] order) {
        return getMomentTable(order, "");
    }

    /**
     * Higher moments of the per-class performance measures, selecting how the
     * queue-length moments are obtained on a closed single-server model.
     *
     * <p>{@code method} is "" (or null) for the default, "exact" to force the
     * {@code Pfqn_sens_*} recursion however large the population lattice, and
     * "momlin" to force {@code Pfqn_momlin}: the same covariance identity, but with
     * the demand derivatives taken by linearizing the Schweitzer-Bard fixed point
     * instead of the exact recursion. The default is exact unless the lattice
     * prod(N+1) exceeds 1e6 points, in which case momlin is used and a warning is
     * raised. The cost of the exact recursion is exponential in the number of
     * CLASSES, not in the population, which is what the gate guards against. On the
     * momlin branch BOTH moments carry the AMVA error, and
     * {@code NetworkMomentResult.qlenMomlin} is non-null.</p>
     *
     * <p>{@code method} is ignored on multiserver, mixed and purely open models,
     * which have no momlin path.</p>
     *
     * @param order  the set of moment orders to report; each an integer in 1..3
     * @param method "", "exact" or "momlin"
     * @return table of per-class queue-length and response-time moments
     */
    public NetworkMomentTable getMomentTable(int[] order, String method) {
        assertNetworkModel("getMomentTable");
        if (order == null || order.length == 0) {
            order = momentOrderUpTo(2, 3);
        }
        order = validateMomentOrder(order, 3);
        String momMethod = (method == null) ? "" : method.toLowerCase();
        if ("default".equals(momMethod)) {
            momMethod = "";
        }
        if (!"".equals(momMethod) && !"exact".equals(momMethod) && !"momlin".equals(momMethod)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), "getMomentTable: unknown moment method '" + method
                    + "'. Supported: \"\" (auto), 'exact', 'momlin'.");
        }
        int maxOrder = order[order.length - 1];

        NetworkStruct snl = model.getStruct();
        int R = snl.nclasses;
        Matrix N = snl.njobs;

        // Same refusal as getMomentStationTable/getMomentChainTable (product-form identity Cov = L dQ/dL).
        if (!snHasProductForm(snl)) {
            line_error(mfilename(new Object() {
            }), "getMomentTable requires a product-form model: the moment identity "
                    + "Cov[n,n] = L dQ/dL holds only under product form, so no correct value "
                    + "exists here. Use SolverCTMC (exact distribution) or SolverLDES with "
                    + "setReward for the moments of a non-product-form model.");
        }

        Ret.snGetProductFormParams pf = snGetProductFormParams(snl);
        Matrix lambda = pf.lambda;
        Matrix D = pf.D;
        Matrix Np = pf.N;
        Matrix Z = pf.Z;
        Matrix mu = pf.mu;
        Matrix Ssrv = pf.S;

        List<Integer> queueIndices = new ArrayList<Integer>();
        for (int i = 0; i < snl.nodetype.size(); i++) {
            if (snl.nodetype.get(i) == NodeType.Queue) {
                queueIndices.add(Integer.valueOf(i));
            }
        }
        int Mq = queueIndices.size();
        Matrix Ztot = sumColumns(Z, R);

        boolean isOpen = false;
        boolean isClosed = false;
        for (int r = 0; r < R; r++) {
            double nr = N.get(r);
            if (isInf(nr)) {
                isOpen = true;
            } else if (nr > 0) {
                isClosed = true;
            }
        }
        boolean isMixed = isOpen && isClosed;

        NetworkMomentResult mom = new NetworkMomentResult();
        Matrix QLen = new Matrix(Mq, R);
        Matrix QLenVar = new Matrix(Mq, R);

        // ---- queue-length moments ------------------------------------------
        if (!isOpen) {
            boolean allSingleServer = true;
            for (int i = 0; i < Ssrv.length(); i++) {
                if (Ssrv.get(i) != 1.0) {
                    allSingleServer = false;
                    break;
                }
            }
            if (allSingleServer && useMomlinBranch(momMethod, Np)) {
                // Approximate branch: the exact recursion is exponential in the
                // number of classes, so above the lattice gate it is not run at
                // all. Announced, never silent.
                if ("".equals(momMethod)) {
                    line_warning(mfilename(new Object() {}),
                            "The exact moment recursion needs " + latticePoints(Np)
                            + " population points; falling back to the Pfqn_momlin approximation. "
                            + "Pass \"exact\" to force the recursion, or \"momlin\" to select this branch explicitly.");
                }
                mom.qlenMomlin = Pfqn_momlin.pfqn_momlin(D, Np, Ztot);
                mom.X = mom.qlenMomlin.X;
                mom.QCov = momlinStationBlocks(mom.qlenMomlin.QCov, D.getNumRows(), R);
                QLen = mom.qlenMomlin.Q;
                QLenVar = mom.qlenMomlin.QVar;
            } else if (allSingleServer) {
                mom.qlenMva = pfqn_sens_mva(D, Np, Ztot);
                mom.X = mom.qlenMva.X;
                mom.QCov = mom.qlenMva.QCov;
                QLen = mom.qlenMva.Q;
                QLenVar = mom.qlenMva.QVar;
            } else {
                mom.qlenLdmx = pfqn_sens_mvaldmx(new Matrix(1, R), D, Np, Ztot, mu, Ssrv);
                mom.X = mom.qlenLdmx.X;
                mom.QCov = mom.qlenLdmx.QCov;
                QLen = mom.qlenLdmx.Q;
                QLenVar = mom.qlenLdmx.QVar;
            }
        } else if (isMixed) {
            mom.qlenLdmx = pfqn_sens_mvaldmx(lambda, D, Np, Ztot, mu, Ssrv);
            mom.X = mom.qlenLdmx.X;
            mom.QCov = mom.qlenLdmx.QCov;
            QLen = mom.qlenLdmx.Q;
            QLenVar = mom.qlenLdmx.QVar;
        } else {
            // Purely open. The moment analysis of the Pfqn_sens_* family needs at
            // least one closed class to have a population lattice to recurse on, but
            // a purely open BCMP single-server station has a closed-form joint law
            // that needs no recursion at all: with rho(i,r) = lambda(r)*D(i,r) and
            // rho_i = sum_r rho(i,r) < 1,
            //   P(n_i) = (1-rho_i)*(sum_r n(i,r))!/prod_r n(i,r)! * prod_r rho(i,r)^n(i,r)
            // so the total n_i is geometric with parameter rho_i and, conditionally
            // on n_i, the classes are multinomial with p_r = rho(i,r)/rho_i.
            // Compounding,
            //   Cov[n(i,r),n(i,s)] = E[n_i]*(delta_rs*p_r - p_r*p_s) + p_r*p_s*Var[n_i]
            for (int i = 0; i < Ssrv.length(); i++) {
                if (Ssrv.get(i) > 1) {
                    line_error(ErrorId.unsupported("MultiServer"), mfilename(new Object() {
                    }), "getMomentTable does not support multiserver stations in a purely open "
                            + "model: the queue-length law is not geometric there. Add a closed "
                            + "class, or use a single-server model.");
                }
            }
            Matrix rho = new Matrix(Mq, R);
            for (int ist = 0; ist < Mq; ist++) {
                for (int r = 0; r < R; r++) {
                    if (isInf(N.get(r))) {
                        rho.set(ist, r, lambda.get(r) * D.get(ist, r));
                    }
                }
            }
            for (int ist = 0; ist < Mq; ist++) {
                double ri = 0.0;
                for (int r = 0; r < R; r++) {
                    ri += rho.get(ist, r);
                }
                if (ri >= 1) {
                    line_error(ErrorId.numerical("Instability"), mfilename(new Object() {
                    }), String.format("Station %s is unstable (utilization %.4f >= 1); its "
                                    + "queue-length moments do not exist.",
                            snl.nodenames.get(queueIndices.get(ist).intValue()), ri));
                }
                if (ri <= 0) {
                    continue;
                }
                double En = ri / (1 - ri);
                double Vn = ri / ((1 - ri) * (1 - ri));
                for (int r = 0; r < R; r++) {
                    double pr = rho.get(ist, r) / ri;
                    QLen.set(ist, r, pr * En);
                    QLenVar.set(ist, r, En * (pr - pr * pr) + pr * pr * Vn);
                }
            }
        }
        mom.Q = QLen;
        mom.QVar = QLenVar;

        // ---- per-class queue-length skewness (closed, single-server only) ----
        // Pfqn_sens_mom with groups = 1..R scales one class at a time, which is the
        // class-subset parameter T = {r} of Akyildiz and Strelen's Theorem 1, so it
        // yields the moments of n(i,r) rather than of the station total.
        Matrix QLenSkew = new Matrix(Mq, R);
        for (int ist = 0; ist < Mq; ist++) {
            for (int r = 0; r < R; r++) {
                QLenSkew.set(ist, r, Double.NaN);
            }
        }
        boolean allSingleServerSkew = true;
        for (int i = 0; i < Ssrv.length(); i++) {
            if (Ssrv.get(i) != 1.0) {
                allSingleServerSkew = false;
                break;
            }
        }
        if (hasOrder(order, 3) && !isOpen && allSingleServerSkew) {
            mom.qlenmom = pfqn_sens_mom(D, Np, Ztot, Matrix.ones(1, Mq),
                    Pfqn_sens_mom.perClassGroups(R));
            QLenSkew = mom.qlenmom.Skew;
        } else if (hasOrder(order, 3)) {
            // closed multiserver, mixed or purely open: the load-dependent mixed
            // version of the same Theorem 1 moments
            mom.qlenmom = Pfqn_sens_momldmx.pfqn_sens_momldmx(isOpen ? lambda : new Matrix(1, R),
                    D, Np, Ztot, mu, Ssrv, Pfqn_sens_mom.perClassGroups(R));
            QLenSkew = mom.qlenmom.Skew;
        }

        // ---- response-time moments (FCFS only) ------------------------------
        Matrix RespT = new Matrix(Mq, R);
        Matrix RespTVar = new Matrix(Mq, R);
        Matrix RespTSkew = new Matrix(Mq, R);
        for (int ist = 0; ist < Mq; ist++) {
            for (int r = 0; r < R; r++) {
                RespTVar.set(ist, r, Double.NaN);
                RespTSkew.set(ist, r, Double.NaN);
            }
        }
        // Pfqn_sens_respt carries one service time S(i) per station, but S enters its
        // queue-length recursion ONLY through the product rho(i,r) = S(i)*V(i,r) =
        // the demand. The rate mu(i) = 1/S(i) is read directly by equation (4.5)
        // alone, and (4.5) is only evaluated at FCFS stations. So a non-FCFS station
        // may keep class-dependent demands: give it any nominal S and let V absorb
        // the rest. Only the FCFS stations must have class-independent rates, which
        // BCMP requires of them anyway.
        boolean respAvail = !isOpen && fcfsRatesAreClassIndependent(snl, queueIndices, R);
        if (respAvail) {
            Matrix Ssvc = Matrix.ones(Mq, 1);
            Matrix Vq = new Matrix(Mq, R);
            for (int ist = 0; ist < Mq; ist++) {
                int sIdx = (int) snl.nodeToStation.get(queueIndices.get(ist).intValue());
                if (snl.sched.get(snl.stations.get(sIdx)) == SchedStrategy.FCFS) {
                    double st = serviceTimeOf(snl, sIdx, R);
                    if (st > 0) {
                        Ssvc.set(ist, 0, st);   // the true per-visit rate; (4.5) needs it
                    }
                }
                for (int r = 0; r < R; r++) {
                    Vq.set(ist, r, D.get(ist, r) / Ssvc.get(ist, 0));
                }
            }
            mom.respt = pfqn_sens_respt(Ssvc, Vq, Np, Ztot, Ssrv, maxOrder);
        }
        for (int ist = 0; ist < Mq; ist++) {
            int sIdx = (int) snl.nodeToStation.get(queueIndices.get(ist).intValue());
            for (int r = 0; r < R; r++) {
                if (D.get(ist, r) <= 0) {
                    continue;
                }
                // Mean response time per visit, by Little's law at the station: the
                // arrival rate of class r to station i is X(r) times the visit ratio
                // V(i,r) = D(i,r)/S(i,r) = D(i,r)*rate(i,r). This needs no
                // distributional result, so it is always reported.
                double xr = throughputOf(mom, lambda, N, r);
                double Vir = D.get(ist, r) * snl.rates.get(sIdx, r);
                if (xr > 0 && Vir > 0) {
                    RespT.set(ist, r, QLen.get(ist, r) / (xr * Vir));
                }
            }
            // The variance needs the sojourn-time distribution, which is known only
            // at FCFS centers; elsewhere RespTVar stays NaN.
            if (mom.respt != null && snl.sched.get(snl.stations.get(sIdx)) == SchedStrategy.FCFS) {
                for (int r = 0; r < R; r++) {
                    if (D.get(ist, r) > 0) {
                        RespT.set(ist, r, mom.respt.W.get(ist, r));
                        if (maxOrder >= 2) {
                            RespTVar.set(ist, r, mom.respt.WVar.get(ist, r));
                        }
                        if (maxOrder >= 3) {
                            RespTSkew.set(ist, r, mom.respt.WSkew.get(ist, r));
                        }
                    }
                }
            }
        }

        // ---- response-time moments at processor-sharing stations ------------
        // Mitra and Morrison (1983) supply the sojourn-time moments the FCFS block
        // above cannot reach: exactly at an open PS station fed by Poisson streams,
        // and by expansion (or by exact enumeration when small) in the closed
        // terminal-driven system. see _kb/05-solvers-overview.md for the scope
        if (hasOrder(order, 2) && !isMixed && Mq > 0) {
            List<Integer> psQueues = new ArrayList<Integer>();
            for (int ist = 0; ist < Mq; ist++) {
                int sIdx = (int) snl.nodeToStation.get(queueIndices.get(ist).intValue());
                if (snl.sched.get(snl.stations.get(sIdx)) == SchedStrategy.PS) {
                    psQueues.add(Integer.valueOf(ist));
                }
            }
            if (isOpen) {
                for (int qi = 0; qi < psQueues.size(); qi++) {
                    int ist = psQueues.get(qi).intValue();
                    int sIdx = (int) snl.nodeToStation.get(queueIndices.get(ist).intValue());
                    List<Integer> visiting = new ArrayList<Integer>();
                    for (int r = 0; r < R; r++) {
                        if (D.get(ist, r) > 0) {
                            visiting.add(Integer.valueOf(r));
                        }
                    }
                    if (Ssrv.get(ist) != 1 || !ratesAreExponential(snl, sIdx, visiting)
                            || !stationIsFeedbackFree(snl, sIdx, R)) {
                        continue;
                    }
                    double[] muSt = new double[R];
                    double[] lamSt = new double[R];
                    double util = 0.0;
                    for (int r = 0; r < R; r++) {
                        muSt[r] = 1.0;
                        lamSt[r] = 0.0;
                    }
                    for (int vi = 0; vi < visiting.size(); vi++) {
                        int r = visiting.get(vi).intValue();
                        muSt[r] = snl.rates.get(sIdx, r);
                        lamSt[r] = lambda.get(r) * D.get(ist, r) * snl.rates.get(sIdx, r);
                        util += lamSt[r] / muSt[r];
                    }
                    if (util >= 1) {
                        continue;
                    }
                    QsysMm1PsResult ps = qsys_mm1_ps(lamSt, muSt);
                    for (int vi = 0; vi < visiting.size(); vi++) {
                        int r = visiting.get(vi).intValue();
                        RespTVar.set(ist, r, ps.W2[r] - ps.W[r] * ps.W[r]);
                    }
                }
            } else if (psQueues.size() == 1 && Mq == 1) {
                // the paper's closed system: terminals in series with one PS CPU
                int ist = psQueues.get(0).intValue();
                int sIdx = (int) snl.nodeToStation.get(queueIndices.get(ist).intValue());
                List<Integer> visiting = new ArrayList<Integer>();
                for (int r = 0; r < R; r++) {
                    if (D.get(ist, r) > 0) {
                        visiting.add(Integer.valueOf(r));
                    }
                }
                boolean singleVisit = true;
                boolean hasThink = true;
                for (int vi = 0; vi < visiting.size(); vi++) {
                    int r = visiting.get(vi).intValue();
                    double v = D.get(ist, r) * snl.rates.get(sIdx, r);
                    if (Math.abs(v - 1) > GlobalConstants.CoarseTol) {
                        singleVisit = false;
                    }
                    if (Ztot.get(r) <= 0) {
                        hasThink = false;
                    }
                }
                if (Ssrv.get(ist) == 1 && ratesAreExponential(snl, sIdx, visiting)
                        && singleVisit && hasThink) {
                    double[] Sps = new double[R];
                    double[] Zps = new double[R];
                    double[] Nps = new double[R];
                    for (int r = 0; r < R; r++) {
                        Sps[r] = 1.0;
                        Zps[r] = 1.0;
                        Nps[r] = 0.0;
                    }
                    for (int vi = 0; vi < visiting.size(); vi++) {
                        int r = visiting.get(vi).intValue();
                        Sps[r] = 1.0 / snl.rates.get(sIdx, r);
                        Zps[r] = Ztot.get(r);
                        Nps[r] = N.get(r);
                    }
                    mom.psrespt = pfqn_respt_ps_moments(Sps, Nps, Zps);
                    for (int vi = 0; vi < visiting.size(); vi++) {
                        int r = visiting.get(vi).intValue();
                        RespTVar.set(ist, r, mom.psrespt.W2[r]
                                - mom.psrespt.W[r] * mom.psrespt.W[r]);
                    }
                }
            }
        }

        // ---- assemble -------------------------------------------------------
        List<String> stationName = new ArrayList<String>();
        List<String> className = new ArrayList<String>();
        List<Double> QLenv = new ArrayList<Double>();
        List<Double> QLenVarv = new ArrayList<Double>();
        List<Double> QLenSCVv = new ArrayList<Double>();
        List<Double> RespTv = new ArrayList<Double>();
        List<Double> RespTVarv = new ArrayList<Double>();
        List<Double> RespTSCVv = new ArrayList<Double>();
        List<Double> RespTSkewv = new ArrayList<Double>();
        List<Double> QLenSkewv = new ArrayList<Double>();
        for (int ist = 0; ist < Mq; ist++) {
            int node = queueIndices.get(ist).intValue();
            for (int r = 0; r < R; r++) {
                if (D.get(ist, r) <= 0) {
                    continue;   // class r does not visit this station
                }
                stationName.add(snl.nodenames.get(node));
                className.add(snl.classnames.get(r));
                QLenv.add(Double.valueOf(QLen.get(ist, r)));
                QLenVarv.add(Double.valueOf(QLenVar.get(ist, r)));
                QLenSCVv.add(Double.valueOf(momentScv(QLenVar.get(ist, r), QLen.get(ist, r))));
                RespTv.add(Double.valueOf(RespT.get(ist, r)));
                RespTVarv.add(Double.valueOf(RespTVar.get(ist, r)));
                RespTSCVv.add(Double.valueOf(momentScv(RespTVar.get(ist, r), RespT.get(ist, r))));
                RespTSkewv.add(Double.valueOf(RespTSkew.get(ist, r)));
                QLenSkewv.add(Double.valueOf(QLenSkew.get(ist, r)));
            }
        }

        List<String> names = new ArrayList<String>();
        List<List<Double>> cols = new ArrayList<List<Double>>();
        if (hasOrder(order, 1)) {
            names.add("QLen");
            cols.add(QLenv);
        }
        if (hasOrder(order, 2)) {
            names.add("QLenVar");
            cols.add(QLenVarv);
            names.add("QLenSCV");
            cols.add(QLenSCVv);
        }
        if (hasOrder(order, 3)) {
            names.add("QLenSkew");
            cols.add(QLenSkewv);
        }
        if (hasOrder(order, 1)) {
            names.add("RespT");
            cols.add(RespTv);
        }
        if (hasOrder(order, 2)) {
            names.add("RespTVar");
            cols.add(RespTVarv);
            names.add("RespTSCV");
            cols.add(RespTSCVv);
        }
        if (hasOrder(order, 3)) {
            names.add("RespTSkew");
            cols.add(RespTSkewv);
        }

        NetworkMomentTable table = new NetworkMomentTable(names, cols);
        table.setOptions(this.options);
        table.setStationNames(stationName);
        table.setClassNames(className);
        table.setMoments(mom);
        return table;
    }

    /**
     * Higher moments of the total queue length, up to the second moment.
     *
     * @return table of per-station total queue-length moments
     * @see #getMomentStationTable(int[])
     */
    public NetworkMomentStationTable getMomentStationTable() {
        return getMomentStationTable(momentOrderUpTo(2, 3));
    }

    /**
     * Higher moments of the total queue length, up to the given moment order.
     *
     * @param order the highest moment order to report, an integer in 1..3
     * @return table of per-station total queue-length moments
     * @see #getMomentStationTable(int[])
     */
    public NetworkMomentStationTable getMomentStationTable(int order) {
        return getMomentStationTable(momentOrderUpTo(order, 3));
    }

    /**
     * Higher moments of the total queue length.
     *
     * <p>Returns a table with one row per Station giving the moments of the TOTAL
     * queue length at that station, Q_i = sum_r n(i,r). {@code order} is a SET of
     * moment orders, taken literally: order 1 contributes QLen, order 2 contributes
     * QLenVar and QLenSCV, order 3 contributes QLenM3 and QLenSkew. So
     * {@code new int[]{1,3}} gives the mean and the third moment without the
     * variance.</p>
     *
     * <p>Why this is a separate table from {@link #getMomentTable(int[])}. The
     * generating parameter here is x_i, the reciprocal of the capacity of station i,
     * which scales the service times of ALL classes at that station at once, so the
     * moments it produces are those of the station total. The per-class and
     * per-chain groupings of the same recursion are in
     * {@link #getMomentTable(int[])} and {@link #getMomentChainTable(int[])}
     * respectively; all three are Theorem 1 of Akyildiz and Strelen under different
     * class subsets T, of which Strelen's whole-column x_i is the case T = all
     * classes. The three are consistent: Var[Q_i] here equals the sum of the
     * per-class covariances of {@link #getMomentTable(int[])} at station i over all
     * class pairs.</p>
     *
     * <p>The ALGORITHM is chosen by the solver's method, set at construction, not by
     * an argument here: a method is a property of the solver object, so passing one
     * per call would let a single solver answer with two different algorithms.</p>
     *
     * <ul>
     *   <li>{@code new SolverMVA(model)} -&gt; {@code pfqn_sens_mom}, exact, but it
     *       walks the whole population lattice at a cost of prod(N+1), so it is
     *       unusable once the populations are large.</li>
     *   <li>{@code new SolverMVA(model,"method","lin")} -&gt;
     *       {@code pfqn_sens_linearizer}, approximate and polynomial-time. The
     *       reference reports relative errors below 2.1% on E[Q], 4.1% on E[Q^2] and
     *       6.2% on E[Q^3].</li>
     * </ul>
     *
     * <p>Any Linearizer-family method ({@code "lin"}, {@code "amva.lin"},
     * {@code "egflin"}, {@code "gflin"}) takes the approximate path; every other
     * method takes the exact one.</p>
     *
     * <p>Restricted to closed single-server models. Mixed and open second moments
     * are available per class from {@link #getMomentTable(int[])}; the higher moments
     * of the reference are stated for closed load-independent networks only.</p>
     *
     * <p>Reference: J. C. Strelen, "Moment Analysis for Closed Queuing Networks and
     * its Linearizer", Performance Evaluation 11:127-142, 1990, Theorem 3.1 and
     * equation (3.2).</p>
     *
     * @param order the set of moment orders to report; each must be an integer in
     *              1..3. Null or empty selects the default, up to the second moment.
     * @return table of per-station total queue-length moments
     * @see #getMomentTable(int[])
     */
    public NetworkMomentStationTable getMomentStationTable(int[] order) {
        assertNetworkModel("getMomentStationTable");
        if (order == null || order.length == 0) {
            order = momentOrderUpTo(2, 3);
        }
        order = validateMomentOrder(order, 3);
        // The algorithm is a property of the solver, not of this call: it comes from
        // the method set at construction, e.g. new SolverMVA(model,"method","lin").
        // Taking a per-call method argument here would have given the same solver
        // object two disagreeing methods.
        String method = getOptions().method;

        NetworkStruct snl = model.getStruct();
        int R = snl.nclasses;
        Matrix N = snl.njobs;

        Ret.snGetProductFormParams pf = snGetProductFormParams(snl);
        Matrix D = pf.D;
        Matrix Np = pf.N;
        Matrix Z = pf.Z;
        Matrix Ssrv = pf.S;

        List<Integer> queueIndices = new ArrayList<Integer>();
        for (int i = 0; i < snl.nodetype.size(); i++) {
            if (snl.nodetype.get(i) == NodeType.Queue) {
                queueIndices.add(Integer.valueOf(i));
            }
        }
        int Mq = queueIndices.size();
        Matrix Ztot = sumColumns(Z, R);

        // The moments rest on the product-form identity Cov = L dQ/dL, which is a
        // theorem about the product form: it follows from a d/da log G = E[n], which
        // needs the state distribution to be exponential-family in the demands.
        // Outside product form, L dQ/dL remains computable and is simply NOT a
        // covariance, so differentiating a non-product-form solver would return a
        // confident wrong number. Refuse rather than do that; exact moments of such a
        // model come from SolverCTMC's stationary distribution, or from LDES via
        // setReward.
        if (!snHasProductForm(snl)) {
            line_error(mfilename(new Object() {
            }), "getMomentStationTable requires a product-form model: the moment identity "
                    + "Cov[n,n] = L dQ/dL holds only under product form, so no correct value "
                    + "exists here. Use SolverCTMC (exact distribution) or SolverLDES with "
                    + "setReward for the moments of a non-product-form model.");
        }
        for (int r = 0; r < R; r++) {
            if (isInf(N.get(r))) {
                line_error(mfilename(new Object() {
                }), "getMomentStationTable supports closed models only. Per-class second moments "
                        + "of an open or mixed model are available from getMomentTable.");
            }
        }
        for (int i = 0; i < Ssrv.length(); i++) {
            if (Ssrv.get(i) > 1) {
                line_error(mfilename(new Object() {
                }), "getMomentStationTable supports single-server stations only: the "
                        + "higher-moment recursion of the reference is stated for "
                        + "load-independent stations. Per-class second moments of a multiserver "
                        + "model are available from getMomentTable.");
            }
        }

        // Three paths exist, and the solver's method selects between them: the two
        // hand-differentiated algorithms where they apply, and the general
        // numerical-derivative oracle everywhere else. The solver has already rejected
        // methods it does not support via listValidMethods, so no further validation
        // is needed here.
        NetworkMomentStationResult mom = new NetworkMomentStationResult();
        if (isLinearizerMethod(method)) {
            mom.linearizer = pfqn_sens_linearizer(D, Np, Ztot);
            mom.m = mom.linearizer.m;
            mom.Var = mom.linearizer.Var;
            mom.Cov = mom.linearizer.Cov;
            mom.M2 = mom.linearizer.M2;
            mom.M3 = mom.linearizer.M3;
            mom.Skew = mom.linearizer.Skew;
            mom.CovAsym = mom.linearizer.CovAsym;
        } else if (isExactMvaMethod(method)) {
            mom.exact = pfqn_sens_mom(D, Np, Ztot);
            mom.m = mom.exact.m;
            mom.Var = mom.exact.Var;
            mom.Cov = mom.exact.Cov;
            mom.CovG = mom.exact.CovG;
            mom.M2 = mom.exact.M2;
            mom.M3 = mom.exact.M3;
            mom.Skew = mom.exact.Skew;
            mom.CovAsym = mom.exact.CovAsym;
        } else {
            // A method with no hand-differentiated counterpart. The identity does not
            // care HOW the mean queue lengths were obtained, so THIS solver is used as
            // a mean-value oracle and differentiated numerically. This is exactly the
            // move the Linearizer makes analytically (Strelen Sec. 5: differentiate the
            // approximate fixed point, then apply the exact identity), generalized to
            // any product-form solver and method. The moments inherit the accuracy of
            // that method's means, so an exact oracle gives exact moments.
            mom = momentsByFiniteDifference(snl, queueIndices);
        }

        List<String> stationName = new ArrayList<String>();
        List<Double> QLen = new ArrayList<Double>();
        List<Double> QLenVar = new ArrayList<Double>();
        List<Double> QLenSCV = new ArrayList<Double>();
        List<Double> QLenM3 = new ArrayList<Double>();
        List<Double> QLenSkew = new ArrayList<Double>();
        for (int ist = 0; ist < Mq; ist++) {
            boolean visited = false;
            for (int r = 0; r < R; r++) {
                if (D.get(ist, r) > 0) {
                    visited = true;
                    break;
                }
            }
            if (!visited) {
                continue;   // no class visits this station
            }
            stationName.add(snl.nodenames.get(queueIndices.get(ist).intValue()));
            QLen.add(Double.valueOf(mom.m.get(ist)));
            QLenVar.add(Double.valueOf(mom.Var.get(ist)));
            if (mom.m.get(ist) > 0) {
                QLenSCV.add(Double.valueOf(mom.Var.get(ist) / (mom.m.get(ist) * mom.m.get(ist))));
            } else {
                QLenSCV.add(Double.valueOf(Double.NaN));
            }
            QLenM3.add(Double.valueOf(mom.M3.get(ist)));
            QLenSkew.add(Double.valueOf(mom.Skew.get(ist)));
        }

        List<String> names = new ArrayList<String>();
        List<List<Double>> cols = new ArrayList<List<Double>>();
        if (hasOrder(order, 1)) {
            names.add("QLen");
            cols.add(QLen);
        }
        if (hasOrder(order, 2)) {
            names.add("QLenVar");
            cols.add(QLenVar);
            names.add("QLenSCV");
            cols.add(QLenSCV);
        }
        if (hasOrder(order, 3)) {
            names.add("QLenM3");
            cols.add(QLenM3);
            names.add("QLenSkew");
            cols.add(QLenSkew);
        }

        NetworkMomentStationTable table = new NetworkMomentStationTable(names, cols);
        table.setOptions(this.options);
        table.setStationNames(stationName);
        table.setMoments(mom);
        return table;
    }

    /**
     * Higher moments of the per-chain queue length, up to the second moment.
     *
     * @return table of per-(Station, Chain) queue-length moments
     * @see #getMomentChainTable(int[])
     */
    public NetworkMomentChainTable getMomentChainTable() {
        return getMomentChainTable(momentOrderUpTo(2, 3));
    }

    /**
     * Higher moments of the per-chain queue length, up to the given moment order.
     *
     * @param order the highest moment order to report, an integer in 1..3
     * @return table of per-(Station, Chain) queue-length moments
     * @see #getMomentChainTable(int[])
     */
    public NetworkMomentChainTable getMomentChainTable(int order) {
        return getMomentChainTable(momentOrderUpTo(order, 3));
    }

    /**
     * Higher moments of the per-chain queue length.
     *
     * <p>Returns a table with one row per (Station, Chain) giving the moments of the
     * queue length of that chain at that station, Q_(i,c) = sum_(r in chain c)
     * n(i,r). This is the chain-level analogue of {@link #getAvgChainTable()}, and it
     * sits between the two other moment tables: {@link #getMomentTable(int[])} is per
     * class, {@link #getMomentStationTable(int[])} is per station total, and
     * this one is per chain, i.e. per group of classes that circulate together.</p>
     *
     * <p>Unlike the per-class table, order 3 is fully available here. All three
     * tables are the same recursion under different groupings of the classes: the
     * generating parameter scales the service times of a class subset T at a station,
     * and the moments it produces are those of sum_(r in T) n(i,r). T = {r} gives
     * {@link #getMomentTable(int[])}, T = chain gives this table, T = all classes
     * gives {@link #getMomentStationTable(int[])}. That is Theorem 1 of
     * Akyildiz and Strelen; Strelen's own x_i is the last case.</p>
     *
     * <p>The ALGORITHM is chosen by the solver's method, set at construction, not by
     * an argument here; see {@link #getMomentStationTable(int[])}. A
     * Linearizer-family method approximates the per-station totals only, so it cannot
     * express a per-chain grouping and is rejected here unless every class already
     * sits in one chain, in which case the chain IS the station total.</p>
     *
     * <p>Restricted to closed, single-server models, which is the scope of
     * {@code Pfqn_sens_mom}.</p>
     *
     * <p>Reference: I. F. Akyildiz and J. C. Strelen, "Moment Analysis for
     * Load-Dependent Mixed Product Form Queueing Networks", IEEE Trans.
     * Communications 39(6):828-832, 1991, Theorem 1; J. C. Strelen, "Moment Analysis
     * for Closed Queuing Networks and its Linearizer", Performance Evaluation
     * 11:127-142, 1990, equation (3.2).</p>
     *
     * @param order the set of moment orders to report; each must be an integer in
     *              1..3. Null or empty selects the default, up to the second moment.
     * @return table of per-(Station, Chain) queue-length moments
     * @see #getMomentTable(int[])
     * @see #getMomentStationTable(int[])
     */
    public NetworkMomentChainTable getMomentChainTable(int[] order) {
        assertNetworkModel("getMomentChainTable");
        if (order == null || order.length == 0) {
            order = momentOrderUpTo(2, 3);
        }
        order = validateMomentOrder(order, 3);
        // The algorithm is a property of the solver, not of this call; see
        // getMomentStationTable.
        String method = getOptions().method;

        NetworkStruct snl = model.getStruct();
        int R = snl.nclasses;
        Matrix N = snl.njobs;

        Ret.snGetProductFormParams pf = snGetProductFormParams(snl);
        Matrix D = pf.D;
        Matrix Np = pf.N;
        Matrix Z = pf.Z;
        Matrix Ssrv = pf.S;

        List<Integer> queueIndices = new ArrayList<Integer>();
        for (int i = 0; i < snl.nodetype.size(); i++) {
            if (snl.nodetype.get(i) == NodeType.Queue) {
                queueIndices.add(Integer.valueOf(i));
            }
        }
        int Mq = queueIndices.size();
        Matrix Ztot = sumColumns(Z, R);

        // See getMomentStationTable: the moment identity Cov = L dQ/dL is a theorem
        // about the product form, so outside it L dQ/dL is not a covariance and no
        // correct value exists to return.
        if (!snHasProductForm(snl)) {
            line_error(mfilename(new Object() {
            }), "getMomentChainTable requires a product-form model: the moment identity "
                    + "Cov[n,n] = L dQ/dL holds only under product form, so no correct value "
                    + "exists here. Use SolverCTMC (exact distribution) or SolverLDES with "
                    + "setReward for the moments of a non-product-form model.");
        }
        for (int r = 0; r < R; r++) {
            if (isInf(N.get(r))) {
                line_error(mfilename(new Object() {
                }), "getMomentChainTable supports closed models only. Per-class second moments "
                        + "of an open or mixed model are available from getMomentTable.");
            }
        }
        for (int i = 0; i < Ssrv.length(); i++) {
            if (Ssrv.get(i) > 1) {
                line_error(mfilename(new Object() {
                }), "getMomentChainTable supports single-server stations only: the higher-moment "
                        + "recursion of the reference is stated for load-independent stations.");
            }
        }

        // the chain of each class; sn.chains is (nchains x nclasses)
        int[] rawChain = new int[R];
        for (int r = 0; r < R; r++) {
            int c = -1;
            for (int j = 0; j < snl.chains.getNumRows(); j++) {
                if (snl.chains.get(j, r) != 0.0) {
                    c = j;
                    break;
                }
            }
            if (c < 0) {
                line_error(mfilename(new Object() {
                }), String.format("class %s belongs to no chain", snl.classnames.get(r)));
            }
            rawChain[r] = c;
        }
        // Pfqn_sens_mom requires the group labels to be consecutive from 1, so drop
        // any chain that holds no class rather than leaving a hole in the numbering
        TreeSet<Integer> usedSet = new TreeSet<Integer>();
        for (int r = 0; r < R; r++) {
            usedSet.add(Integer.valueOf(rawChain[r]));
        }
        int Cg = usedSet.size();
        int[] used = new int[Cg];
        int jj = 0;
        for (Integer v : usedSet) {
            used[jj++] = v.intValue();
        }
        Matrix groups = new Matrix(1, R);
        int[] grp = new int[R];
        for (int r = 0; r < R; r++) {
            int g = 0;
            while (used[g] != rawChain[r]) {
                g++;
            }
            grp[r] = g;
            groups.set(0, r, g + 1);
        }

        // See getMomentStationTable: the solver's method selects the algorithm. The
        // Linearizer approximates the per-station totals only, so it cannot express a
        // per-chain grouping unless every class already sits in one chain, in which
        // case the chain IS the station total.
        NetworkMomentStationResult mom = new NetworkMomentStationResult();
        if (isLinearizerMethod(method)) {
            if (Cg > 1) {
                line_error(mfilename(new Object() {
                }), String.format("the solver method '%s' approximates the per-station totals, "
                        + "so it cannot produce a per-chain grouping of %d chains. Use an exact "
                        + "method, or getMomentStationTable.", method, Cg));
            }
            mom.linearizer = pfqn_sens_linearizer(D, Np, Ztot);
            mom.m = mom.linearizer.m;
            mom.Var = mom.linearizer.Var;
            mom.Cov = mom.linearizer.Cov;
            mom.M2 = mom.linearizer.M2;
            mom.M3 = mom.linearizer.M3;
            mom.Skew = mom.linearizer.Skew;
            mom.CovAsym = mom.linearizer.CovAsym;
        } else if (isExactMvaMethod(method)) {
            mom.exact = pfqn_sens_mom(D, Np, Ztot, Matrix.ones(1, Mq), groups);
            mom.m = mom.exact.m;
            mom.Var = mom.exact.Var;
            mom.Cov = mom.exact.Cov;
            mom.CovG = mom.exact.CovG;
            mom.M2 = mom.exact.M2;
            mom.M3 = mom.exact.M3;
            mom.Skew = mom.exact.Skew;
            mom.CovAsym = mom.exact.CovAsym;
        } else {
            // See getMomentStationTable: this solver supplies the means and the
            // derivatives are taken numerically. Here the parameter scales the demands
            // of one CHAIN's classes at one station, which is the class subset T of
            // Akyildiz-Strelen Theorem 1, so the moments it generates are those of that
            // chain's queue length.
            mom = chainMomentsByFiniteDifference(snl, queueIndices, grp, Cg);
        }

        List<String> stationName = new ArrayList<String>();
        List<String> chainName = new ArrayList<String>();
        List<Double> QLen = new ArrayList<Double>();
        List<Double> QLenVar = new ArrayList<Double>();
        List<Double> QLenSCV = new ArrayList<Double>();
        List<Double> QLenM3 = new ArrayList<Double>();
        List<Double> QLenSkew = new ArrayList<Double>();
        for (int ist = 0; ist < Mq; ist++) {
            for (int g = 0; g < Cg; g++) {
                boolean visited = false;
                for (int r = 0; r < R; r++) {
                    if (grp[r] == g && D.get(ist, r) > 0) {
                        visited = true;
                        break;
                    }
                }
                if (!visited) {
                    continue;   // no class of this chain visits this station
                }
                stationName.add(snl.nodenames.get(queueIndices.get(ist).intValue()));
                chainName.add("Chain" + (used[g] + 1));
                QLen.add(Double.valueOf(mom.m.get(ist, g)));
                QLenVar.add(Double.valueOf(mom.Var.get(ist, g)));
                if (mom.m.get(ist, g) > 0) {
                    QLenSCV.add(Double.valueOf(mom.Var.get(ist, g)
                            / (mom.m.get(ist, g) * mom.m.get(ist, g))));
                } else {
                    QLenSCV.add(Double.valueOf(Double.NaN));
                }
                QLenM3.add(Double.valueOf(mom.M3.get(ist, g)));
                QLenSkew.add(Double.valueOf(mom.Skew.get(ist, g)));
            }
        }

        List<String> names = new ArrayList<String>();
        List<List<Double>> cols = new ArrayList<List<Double>>();
        if (hasOrder(order, 1)) {
            names.add("QLen");
            cols.add(QLen);
        }
        if (hasOrder(order, 2)) {
            names.add("QLenVar");
            cols.add(QLenVar);
            names.add("QLenSCV");
            cols.add(QLenSCV);
        }
        if (hasOrder(order, 3)) {
            names.add("QLenM3");
            cols.add(QLenM3);
            names.add("QLenSkew");
            cols.add(QLenSkew);
        }

        NetworkMomentChainTable table = new NetworkMomentChainTable(names, cols);
        table.setOptions(this.options);
        table.setStationNames(stationName);
        table.setChainNames(chainName);
        table.setMoments(mom);
        return table;
    }

    /**
     * True for the Linearizer family of solver methods. Everything else maps to the
     * exact recursion: the moment analysis has only these two algorithms, and the
     * exact one is the right default for a method with no approximate counterpart.
     *
     * @param method the solver's method name
     * @return true if the method selects the Linearizer approximation
     */
    private static boolean isLinearizerMethod(String method) {
        if (method == null) {
            return false;
        }
        return method.equalsIgnoreCase("lin")
                || method.equalsIgnoreCase("amva.lin")
                || method.equalsIgnoreCase("egflin")
                || method.equalsIgnoreCase("gflin");
    }

    /**
     * Methods whose means are the exact MVA recursion, so {@code Pfqn_sens_mom}'s
     * analytic derivatives apply directly.
     *
     * @param method the solver's method name
     * @return true if the method selects the exact recursion
     */
    private static boolean isExactMvaMethod(String method) {
        if (method == null) {
            return false;
        }
        return method.equalsIgnoreCase("default")
                || method.equalsIgnoreCase("mva")
                || method.equalsIgnoreCase("exact");
    }

    /**
     * Mean queue lengths of a perturbed structure, under this solver's own method.
     *
     * <p>This is the mean-value oracle behind the numerical-derivative path of
     * {@link #getMomentChainTable(int[])} and {@link #getMomentStationTable(int[])}.
     * The moment identity Cov[n,n] = L dQ/dL does not care HOW the mean queue lengths
     * were obtained, only that they are the means of a product-form model as a
     * function of its demands. So rather than hand-differentiating each algorithm, the
     * solver is re-run on a perturbed structure and differentiated numerically.</p>
     *
     * <p>Running THIS solver, rather than one chosen algorithm, is what makes the path
     * general: it covers every method of every solver, including the
     * normalizing-constant methods of {@code SolverNC} (comom, ca, le, mom, ...) and
     * the summation methods of {@code SolverMVA} (sum, esum), none of which any
     * hand-differentiated implementation reaches. Restricting the oracle to one
     * analyzer would restrict the moments to that analyzer's methods for no
     * mathematical reason.</p>
     *
     * <p>The perturbed sn is injected by copying the model and overwriting its cached
     * structure, then constructing a fresh solver of this class with this solver's
     * options. The copy matters: {@link Network} is a reference type, so writing sn on
     * the caller's model would corrupt it; {@code setHasStruct(true)} matters so the
     * copy does not regenerate the struct and discard the perturbation; and the fresh
     * solver matters because a solver caches its results and would otherwise return
     * the unperturbed answer.</p>
     *
     * @param sn the perturbed network structure
     * @return the mean queue lengths (stations x classes) under this solver's method
     */
    private Matrix solveMeansForStruct(NetworkStruct sn) {
        Network m2 = this.model.copy();
        m2.setStruct(sn);
        m2.setHasStruct(true);   // the copy must not regenerate and discard the perturbation
        return newSolverForRerun(m2, getOptions()).getAvgQLen();
    }

    /**
     * Moments of the per-station totals from any solver and method, by central
     * differences of that method's OWN mean queue lengths.
     *
     * <p>The identity does not care how the means were obtained, so this solver is
     * used as a mean-value oracle via {@link #solveMeansForStruct(NetworkStruct)}. The
     * parameter is y_i, a scaling of
     * station i's whole demand column, which is Strelen's x_i; at y = 1 the
     * y-derivatives are the scaled x-derivatives that (3.2) asks for. Because
     * D(i,r) = visits(i,r)/rate(i,r), scaling station i's rates by 1/f scales its
     * whole demand column by f, which is exactly the column perturbation wanted.</p>
     *
     * <p>Unlike MATLAB, whose NetworkStruct is a plain struct and therefore copies by
     * value, the JAR's {@link NetworkStruct} is a reference type, so the perturbation
     * is applied to a deep {@link jline.lang.Copyable#copy()} and the caller's sn is
     * left untouched.</p>
     *
     * <p>Cost: 2*M extra solves. Accuracy: the moments inherit the accuracy of the
     * method's means, and the second derivative inherits the usual h^2 truncation.</p>
     *
     * @param sn           the (unperturbed) network struct
     * @param queueIndices node indices of the queueing stations
     * @return the moment result built from numerically obtained derivatives
     */
    private NetworkMomentStationResult momentsByFiniteDifference(NetworkStruct sn,
            List<Integer> queueIndices) {
        int M = queueIndices.size();
        double h = 1e-4;
        int[] qst = new int[M];
        for (int i = 0; i < M; i++) {
            qst[i] = (int) sn.nodeToStation.get(queueIndices.get(i).intValue());
        }
        Matrix m0 = solveTotals(sn, qst);
        Matrix dm = new Matrix(M, M);
        Matrix d2m = new Matrix(M, 1);
        for (int hcol = 0; hcol < M; hcol++) {
            Matrix mp = solveTotals(scaleDemandColumn(sn, qst[hcol], 1 + h), qst);
            Matrix mm = solveTotals(scaleDemandColumn(sn, qst[hcol], 1 - h), qst);
            for (int i = 0; i < M; i++) {
                dm.set(i, hcol, (mp.get(i, 0) - mm.get(i, 0)) / (2 * h));
            }
            d2m.set(hcol, 0,
                    (mp.get(hcol, 0) - 2 * m0.get(hcol, 0) + mm.get(hcol, 0)) / (h * h));
        }
        return packFiniteDifference(m0, dm, d2m);
    }

    /**
     * Scales one station's whole demand column by {@code factor}, via its service
     * rates, on a deep copy of the struct.
     *
     * @param sn      the struct to perturb; not modified
     * @param station station index whose demand column is scaled
     * @param factor  the demand scaling factor
     * @return a copy of {@code sn} with the station's rates divided by {@code factor}
     */
    private static NetworkStruct scaleDemandColumn(NetworkStruct sn, int station,
            double factor) {
        NetworkStruct sn2 = sn.copy();
        for (int r = 0; r < sn.rates.getNumCols(); r++) {
            sn2.rates.set(station, r, sn.rates.get(station, r) / factor);
        }
        return sn2;
    }

    /**
     * Station totals under this solver's own method.
     *
     * @param sn  the struct to solve
     * @param qst station indices of the queueing stations
     * @return M x 1 vector of per-station total mean queue lengths
     */
    private Matrix solveTotals(NetworkStruct sn, int[] qst) {
        Matrix QN = solveMeansForStruct(sn);
        int M = qst.length;
        Matrix m = new Matrix(M, 1);
        for (int i = 0; i < M; i++) {
            double s = 0;
            for (int r = 0; r < QN.getNumCols(); r++) {
                s += QN.get(qst[i], r);
            }
            m.set(i, 0, s);
        }
        return m;
    }

    /**
     * Equation (3.2), applied to numerically obtained derivatives.
     *
     * @param m   M x 1 means
     * @param dm  M x M first derivatives
     * @param d2m M x 1 second derivatives
     * @return the assembled moment result
     */
    private static NetworkMomentStationResult packFiniteDifference(Matrix m, Matrix dm,
            Matrix d2m) {
        int M = m.getNumRows();
        NetworkMomentStationResult mom = new NetworkMomentStationResult();
        mom.m = m;
        Matrix Cov = new Matrix(M, M);
        double covAsym = 0;
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < M; j++) {
                Cov.set(i, j, (dm.get(i, j) + dm.get(j, i)) / 2);
                covAsym = Math.max(covAsym, Math.abs(dm.get(i, j) - dm.get(j, i)));
            }
        }
        mom.Cov = Cov;
        mom.CovAsym = covAsym;
        Matrix Var = new Matrix(M, 1);
        Matrix M2 = new Matrix(M, 1);
        Matrix M3 = new Matrix(M, 1);
        Matrix Skew = new Matrix(M, 1);
        for (int i = 0; i < M; i++) {
            double mi = m.get(i, 0);
            double d1 = dm.get(i, i);
            Var.set(i, 0, d1);
            M2.set(i, 0, d1 + mi * mi);
            double m3 = d2m.get(i, 0) + (1 + 3 * mi) * d1 + mi * mi * mi;
            M3.set(i, 0, m3);
            double mu3 = m3 - 3 * mi * M2.get(i, 0) + 2 * mi * mi * mi;
            if (d1 > 0) {
                Skew.set(i, 0, mu3 / Math.pow(d1, 1.5));
            } else {
                Skew.set(i, 0, Double.NaN);
            }
        }
        mom.Var = Var;
        mom.M2 = M2;
        mom.M3 = M3;
        mom.Skew = Skew;
        return mom;
    }

    /**
     * Per-chain moments from any solver and method, by central differences.
     *
     * <p>The parameter y_(i,g) scales the demands of group g's classes at station i,
     * which is the class-subset parameter T of Akyildiz-Strelen Theorem 1; the moments
     * it generates are those of Q_(i,g) = sum_(r in g) n(i,r). Since
     * D(i,r) = visits(i,r)/rate(i,r), the perturbation is applied to the rates of that
     * group's classes at that station alone, leaving the other classes' demands at the
     * same station untouched. That per-class granularity is what separates this from
     * {@link #momentsByFiniteDifference(NetworkStruct, List)}, which scales a whole
     * column.</p>
     *
     * <p>Cost: 2*M*Cg extra solves.</p>
     *
     * @param sn           the (unperturbed) network struct
     * @param queueIndices node indices of the queueing stations
     * @param grp          zero-based group label of each class
     * @param Cg           number of groups (chains) that hold at least one class
     * @return the moment result, with per-(station, group) entries
     */
    private NetworkMomentStationResult chainMomentsByFiniteDifference(NetworkStruct sn,
            List<Integer> queueIndices, int[] grp, int Cg) {
        int M = queueIndices.size();
        double h = 1e-4;
        int[] qst = new int[M];
        for (int i = 0; i < M; i++) {
            qst[i] = (int) sn.nodeToStation.get(queueIndices.get(i).intValue());
        }
        Matrix m0 = solveGroupTotals(sn, qst, grp, Cg);
        // dm is the 4-index derivative d m(i,g) / d y(hi,hg), held flat under the
        // bijection p(i,g) = i*Cg + g. Any consistent bijection gives the same
        // symmetrization and the same asymmetry residual, so the choice is free.
        Matrix dm = new Matrix(M * Cg, M * Cg);
        Matrix d2m = new Matrix(M, Cg);
        for (int hi = 0; hi < M; hi++) {
            for (int hg = 0; hg < Cg; hg++) {
                Matrix mp = solveGroupTotals(scaleGroupDemands(sn, qst[hi], grp, hg, 1 + h),
                        qst, grp, Cg);
                Matrix mm = solveGroupTotals(scaleGroupDemands(sn, qst[hi], grp, hg, 1 - h),
                        qst, grp, Cg);
                for (int i = 0; i < M; i++) {
                    for (int g = 0; g < Cg; g++) {
                        dm.set(i * Cg + g, hi * Cg + hg,
                                (mp.get(i, g) - mm.get(i, g)) / (2 * h));
                    }
                }
                d2m.set(hi, hg,
                        (mp.get(hi, hg) - 2 * m0.get(hi, hg) + mm.get(hi, hg)) / (h * h));
            }
        }
        return packChainFiniteDifference(m0, dm, d2m, Cg);
    }

    /**
     * Scales the demands of group g's classes at one station by {@code factor}, via
     * rates, on a deep copy of the struct.
     *
     * @param sn      the struct to perturb; not modified
     * @param station station index whose rates are scaled
     * @param grp     zero-based group label of each class
     * @param g       the group whose classes are scaled
     * @param factor  the demand scaling factor
     * @return a copy of {@code sn} with that group's rates at that station scaled
     */
    private static NetworkStruct scaleGroupDemands(NetworkStruct sn, int station, int[] grp,
            int g, double factor) {
        NetworkStruct sn2 = sn.copy();
        for (int r = 0; r < grp.length; r++) {
            if (grp[r] == g) {
                sn2.rates.set(station, r, sn.rates.get(station, r) / factor);
            }
        }
        return sn2;
    }

    /**
     * Per-(station, group) mean queue lengths under the solver's own method.
     *
     * @param sn  the struct to solve
     * @param qst station indices of the queueing stations
     * @param grp zero-based group label of each class
     * @param Cg  number of groups
     * @return M x Cg matrix of per-(station, group) mean queue lengths
     */
    private Matrix solveGroupTotals(NetworkStruct sn, int[] qst, int[] grp, int Cg) {
        Matrix QN = solveMeansForStruct(sn);
        int M = qst.length;
        Matrix mg = new Matrix(M, Cg);
        for (int i = 0; i < M; i++) {
            for (int g = 0; g < Cg; g++) {
                double s = 0;
                for (int r = 0; r < grp.length; r++) {
                    if (grp[r] == g) {
                        s += QN.get(qst[i], r);
                    }
                }
                mg.set(i, g, s);
            }
        }
        return mg;
    }

    /**
     * Equation (3.2), applied to numerically obtained derivatives, per (station, group).
     *
     * @param m   M x Cg means
     * @param dm  (M*Cg) x (M*Cg) flat first derivatives under p(i,g) = i*Cg + g
     * @param d2m M x Cg second derivatives
     * @param Cg  number of groups
     * @return the assembled moment result
     */
    private static NetworkMomentStationResult packChainFiniteDifference(Matrix m, Matrix dm,
            Matrix d2m, int Cg) {
        int M = m.getNumRows();
        int P = M * Cg;
        NetworkMomentStationResult mom = new NetworkMomentStationResult();
        mom.m = m;
        Matrix sym = new Matrix(P, P);
        double covAsym = 0;
        for (int a = 0; a < P; a++) {
            for (int b = 0; b < P; b++) {
                sym.set(a, b, (dm.get(a, b) + dm.get(b, a)) / 2);
                covAsym = Math.max(covAsym, Math.abs(dm.get(a, b) - dm.get(b, a)));
            }
        }
        mom.CovAsym = covAsym;
        if (Cg == 1) {
            // one group per station: the chain IS the station total, so the covariance
            // collapses to the M x M cross-station form the station table carries
            mom.Cov = sym;
        } else {
            // more than one group: cross-chain and cross-station covariances both
            // exist, so only the general (M x Cg x M x Cg) form can hold them
            Matrix[][] CovG = new Matrix[M][Cg];
            for (int i = 0; i < M; i++) {
                for (int g = 0; g < Cg; g++) {
                    Matrix blk = new Matrix(M, Cg);
                    for (int j = 0; j < M; j++) {
                        for (int g2 = 0; g2 < Cg; g2++) {
                            blk.set(j, g2, sym.get(i * Cg + g, j * Cg + g2));
                        }
                    }
                    CovG[i][g] = blk;
                }
            }
            mom.CovG = CovG;
        }
        Matrix Var = new Matrix(M, Cg);
        Matrix M2 = new Matrix(M, Cg);
        Matrix M3 = new Matrix(M, Cg);
        Matrix Skew = new Matrix(M, Cg);
        for (int i = 0; i < M; i++) {
            for (int g = 0; g < Cg; g++) {
                double mig = m.get(i, g);
                double d1 = dm.get(i * Cg + g, i * Cg + g);
                Var.set(i, g, d1);
                M2.set(i, g, d1 + mig * mig);
                double m3 = d2m.get(i, g) + (1 + 3 * mig) * d1 + mig * mig * mig;
                M3.set(i, g, m3);
                double mu3 = m3 - 3 * mig * M2.get(i, g) + 2 * mig * mig * mig;
                if (d1 > 0) {
                    Skew.set(i, g, mu3 / Math.pow(d1, 1.5));
                } else {
                    Skew.set(i, g, Double.NaN);
                }
            }
        }
        mom.Var = Var;
        mom.M2 = M2;
        mom.M3 = M3;
        mom.Skew = Skew;
        return mom;
    }

    /**
     * The set 1..order, the meaning a scalar moment order carries: "everything up to
     * order k", not "order k alone".
     */
    private static int[] momentOrderUpTo(int order, int maxorder) {
        if (order < 1 || order > maxorder) {
            line_error(mfilename(new Object() {
            }), String.format("order must be an integer in 1..%d, or a vector of such integers.",
                    maxorder));
        }
        int[] out = new int[order];
        for (int k = 0; k < order; k++) {
            out[k] = k + 1;
        }
        return out;
    }

    /**
     * Validates a set of moment orders and returns it sorted and deduplicated.
     *
     * <p>A set of more than one order is taken literally. A ONE-ELEMENT set takes the
     * scalar path instead, i.e. {@code {k}} expands to 1..k: MATLAB's
     * {@code isscalar([2])} is true, so {@code getMomentTable([2])} means "up to the
     * second moment" there, and the Python port reproduces it. Diverging here would
     * make the same argument mean different things in different codebases.</p>
     */
    private static int[] validateMomentOrder(int[] order, int maxorder) {
        if (order.length == 1) {
            return momentOrderUpTo(order[0], maxorder);
        }
        TreeSet<Integer> set = new TreeSet<Integer>();
        for (int k = 0; k < order.length; k++) {
            if (order[k] < 1 || order[k] > maxorder) {
                line_error(mfilename(new Object() {
                }), String.format("order must be an integer in 1..%d, or a vector of such "
                        + "integers.", maxorder));
            }
            set.add(Integer.valueOf(order[k]));
        }
        if (set.isEmpty()) {
            line_error(mfilename(new Object() {
            }), String.format("order must be an integer in 1..%d, or a vector of such integers.",
                    maxorder));
        }
        int[] out = new int[set.size()];
        int j = 0;
        for (Integer v : set) {
            out[j++] = v.intValue();
        }
        return out;
    }

    /**
     * Whether a moment order belongs to a validated (sorted) order set.
     */
    private static boolean hasOrder(int[] order, int k) {
        for (int j = 0; j < order.length; j++) {
            if (order[j] == k) {
                return true;
            }
        }
        return false;
    }

    /**
     * Column sums of a matrix, as a 1 x R row.
     */
    private static Matrix sumColumns(Matrix A, int R) {
        Matrix out = new Matrix(1, R);
        for (int r = 0; r < R; r++) {
            double acc = 0.0;
            for (int i = 0; i < A.getNumRows(); i++) {
                acc += A.get(i, r);
            }
            out.set(0, r, acc);
        }
        return out;
    }

    /**
     * Squared coefficient of variation. NaN when the mean is zero, since the SCV is
     * then undefined rather than infinite in any useful sense.
     */
    private static double momentScv(double variance, double meanv) {
        if (Double.isNaN(variance) || meanv <= 0) {
            return Double.NaN;
        }
        return variance / (meanv * meanv);
    }

    /**
     * An FCFS station in a BCMP network must serve every class at the same
     * exponential rate; that is the precondition for reading a per-visit rate off
     * it. Non-FCFS stations are unconstrained here, see the caller.
     */
    private static boolean fcfsRatesAreClassIndependent(NetworkStruct snl,
                                                        List<Integer> queueIndices, int R) {
        for (int ist = 0; ist < queueIndices.size(); ist++) {
            int sIdx = (int) snl.nodeToStation.get(queueIndices.get(ist).intValue());
            if (snl.sched.get(snl.stations.get(sIdx)) != SchedStrategy.FCFS) {
                continue;
            }
            double ref = -1;
            for (int r = 0; r < R; r++) {
                double rate = snl.rates.get(sIdx, r);
                if (!Double.isFinite(rate) || rate <= 0) {
                    continue;
                }
                if (ref < 0) {
                    ref = rate;
                } else if (Math.abs(rate - ref) > GlobalConstants.FineTol * Math.max(1, ref)) {
                    return false;
                }
            }
        }
        return true;
    }

    /**
     * True when every class in {@code classes} has exponential service at station
     * {@code sIdx}. The PS sojourn-time moments of Mitra and Morrison assume it; a
     * phase-type service leaves the mean intact but not the moments.
     */
    private static boolean ratesAreExponential(NetworkStruct snl, int sIdx,
                                               List<Integer> classes) {
        if (snl.procid == null) {
            return false;
        }
        java.util.Map<JobClass, jline.lang.constant.ProcessType> pmap =
                snl.procid.get(snl.stations.get(sIdx));
        if (pmap == null) {
            return false;
        }
        for (int i = 0; i < classes.size(); i++) {
            JobClass jobClass = snl.jobclasses.get(classes.get(i).intValue());
            if (pmap.get(jobClass) != jline.lang.constant.ProcessType.EXP) {
                return false;
            }
        }
        return true;
    }

    /**
     * True when no job can return to station {@code sIdx}. An open PS station sees
     * Poisson arrivals only under this condition, which is Melamed's: the station
     * must lie on no routing cycle. The test aggregates the classes, so a cycle
     * closed through a class switch also disqualifies the station. The source and
     * the sink emit no edges here: jobs never leave a sink, and the rt arc that
     * leads back to the source is bookkeeping.
     */
    private static boolean stationIsFeedbackFree(NetworkStruct snl, int sIdx, int R) {
        int M = snl.nstations;
        boolean[][] adj = new boolean[M][M];
        for (int i = 0; i < M; i++) {
            NodeType nt = snl.nodetype.get((int) snl.stationToNode.get(i));
            if (nt == NodeType.Source || nt == NodeType.Sink) {
                continue;
            }
            for (int j = 0; j < M; j++) {
                boolean any = false;
                for (int r = 0; r < R && !any; r++) {
                    for (int s = 0; s < R; s++) {
                        if (snl.rt.get(i * R + r, j * R + s) > 0) {
                            any = true;
                            break;
                        }
                    }
                }
                adj[i][j] = any;
            }
        }
        boolean[] reach = new boolean[M];
        java.util.ArrayDeque<Integer> frontier = new java.util.ArrayDeque<Integer>();
        for (int j = 0; j < M; j++) {
            if (adj[sIdx][j]) {
                reach[j] = true;
                frontier.add(Integer.valueOf(j));
            }
        }
        while (!frontier.isEmpty()) {
            int i = frontier.poll().intValue();
            for (int j = 0; j < M; j++) {
                if (adj[i][j] && !reach[j]) {
                    reach[j] = true;
                    frontier.add(Integer.valueOf(j));
                }
            }
        }
        return !reach[sIdx];
    }

    /**
     * The common service time of a station, i.e. the reciprocal of the
     * class-independent rate. Zero if no class is served here.
     */
    private static double serviceTimeOf(NetworkStruct snl, int sIdx, int R) {
        for (int r = 0; r < R; r++) {
            double rate = snl.rates.get(sIdx, r);
            if (Double.isFinite(rate) && rate > 0) {
                return 1 / rate;
            }
        }
        return 0;
    }

    /**
     * The throughput of class r: the arrival rate for an open class, the computed
     * throughput of the queue-length recursion for a closed one.
     */
    private static double throughputOf(NetworkMomentResult mom, Matrix lambda, Matrix N, int r) {
        if (isInf(N.get(r))) {
            return lambda.get(r);
        } else if (mom.hasQlen()) {
            return mom.X.get(r);
        }
        return 0;
    }

    /**
     * Alias for getAvgTable().
     *
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgT() {
        return getAvgTable();
    }

    /**
     * Alias for getAvgTable(boolean keepDisabled).
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgT(boolean keepDisabled) {
        return getAvgTable(keepDisabled);
    }

    /**
     * Alias for getAvgTable(SolverAvgHandles avgHandles).
     *
     * @param avgHandles the average handles to use
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgT(SolverAvgHandles avgHandles) {
        return getAvgTable(avgHandles);
    }

    /**
     * Alias for getAvgTable(SolverAvgHandles avgHandles, boolean keepDisabled).
     *
     * @param avgHandles the average handles to use
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgT(SolverAvgHandles avgHandles, boolean keepDisabled) {
        return getAvgTable(avgHandles, keepDisabled);
    }

    /**
     * Alias for getAvgTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A) {
        return getAvgTable(Q, U, R, W, T, A);
    }

    /**
     * Alias for getAvgTable(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled).
     *
     * @param Q queue length handle
     * @param U utilization handle
     * @param R response time handle
     * @param W residence time handle
     * @param T throughput handle
     * @param A arrival rate handle
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing station-level metrics for each class
     */
    public NetworkAvgTable getAvgT(AvgHandle Q, AvgHandle U, AvgHandle R, AvgHandle W, AvgHandle T, AvgHandle A, boolean keepDisabled) {
        return getAvgTable(Q, U, R, W, T, A, keepDisabled);
    }

    // ===== Table -> T shorthand aliases for the auxiliary result tables =====
    // (moment/sensitivity/cache/item/orbit), mirroring aT/avgT/getAvgT.

    // getMomentTable
    public NetworkMomentTable momentT() { return getMomentTable(); }
    public NetworkMomentTable momentT(int order) { return getMomentTable(order); }
    public NetworkMomentTable momentT(int[] order) { return getMomentTable(order); }
    public NetworkMomentTable mT() { return getMomentTable(); }
    public NetworkMomentTable mT(int order) { return getMomentTable(order); }
    public NetworkMomentTable mT(int[] order) { return getMomentTable(order); }
    public NetworkMomentTable getMomentT() { return getMomentTable(); }
    public NetworkMomentTable getMomentT(int order) { return getMomentTable(order); }
    public NetworkMomentTable getMomentT(int[] order) { return getMomentTable(order); }

    // getMomentChainTable
    public NetworkMomentChainTable momentChainT() { return getMomentChainTable(); }
    public NetworkMomentChainTable momentChainT(int order) { return getMomentChainTable(order); }
    public NetworkMomentChainTable momentChainT(int[] order) { return getMomentChainTable(order); }
    public NetworkMomentChainTable mCT() { return getMomentChainTable(); }
    public NetworkMomentChainTable mCT(int order) { return getMomentChainTable(order); }
    public NetworkMomentChainTable mCT(int[] order) { return getMomentChainTable(order); }
    public NetworkMomentChainTable getMomentChainT() { return getMomentChainTable(); }
    public NetworkMomentChainTable getMomentChainT(int order) { return getMomentChainTable(order); }
    public NetworkMomentChainTable getMomentChainT(int[] order) { return getMomentChainTable(order); }

    // getMomentStationTable
    public NetworkMomentStationTable momentStationT() { return getMomentStationTable(); }
    public NetworkMomentStationTable momentStationT(int order) { return getMomentStationTable(order); }
    public NetworkMomentStationTable momentStationT(int[] order) { return getMomentStationTable(order); }
    public NetworkMomentStationTable mST() { return getMomentStationTable(); }
    public NetworkMomentStationTable mST(int order) { return getMomentStationTable(order); }
    public NetworkMomentStationTable mST(int[] order) { return getMomentStationTable(order); }
    public NetworkMomentStationTable getMomentStationT() { return getMomentStationTable(); }
    public NetworkMomentStationTable getMomentStationT(int order) { return getMomentStationTable(order); }
    public NetworkMomentStationTable getMomentStationT(int[] order) { return getMomentStationTable(order); }

    // getSensitivityTable
    public NetworkSensitivityTable sensitivityT() { return getSensitivityTable(); }
    public NetworkSensitivityTable sensitivityT(String method, double step, String scheme) { return getSensitivityTable(method, step, scheme); }
    public NetworkSensitivityTable sT() { return getSensitivityTable(); }
    public NetworkSensitivityTable sT(String method, double step, String scheme) { return getSensitivityTable(method, step, scheme); }
    public NetworkSensitivityTable getSensitivityT() { return getSensitivityTable(); }
    public NetworkSensitivityTable getSensitivityT(String method, double step, String scheme) { return getSensitivityTable(method, step, scheme); }

    // getAvgCacheTable
    public NetworkAvgCacheTable cacheAvgT() { return getAvgCacheTable(); }
    public NetworkAvgCacheTable aCaT() { return getAvgCacheTable(); }
    public NetworkAvgCacheTable getAvgCacheT() { return getAvgCacheTable(); }

    // getAvgItemTable
    public NetworkAvgItemTable itemAvgT() { return getAvgItemTable(); }
    public NetworkAvgItemTable aIT() { return getAvgItemTable(); }
    public NetworkAvgItemTable getAvgItemT() { return getAvgItemTable(); }

    // getAvgOrbitTable
    public NetworkAvgOrbitTable orbitAvgT() { return getAvgOrbitTable(); }
    public NetworkAvgOrbitTable aOT() { return getAvgOrbitTable(); }
    public NetworkAvgOrbitTable getAvgOrbitT() { return getAvgOrbitTable(); }

    // getAvgFJTable
    public NetworkAvgFJTable fjAvgT() { return getAvgFJTable(); }
    public NetworkAvgFJTable aFJT() { return getAvgFJTable(); }
    public NetworkAvgFJTable getAvgFJT() { return getAvgFJTable(); }

    // getAvgLossTable
    public NetworkLossTable lossAvgT() { return getAvgLossTable(); }
    public NetworkLossTable aLT() { return getAvgLossTable(); }
    public NetworkLossTable getAvgLossT() { return getAvgLossTable(); }

    // getAvgRegionLossTable
    public NetworkLossTable regionLossAvgT() { return getAvgRegionLossTable(); }
    public NetworkLossTable aRLT() { return getAvgRegionLossTable(); }
    public NetworkLossTable getAvgRegionLossT() { return getAvgRegionLossTable(); }

    /**
     * Returns a table of deadline-related metrics (response time and tardiness) organized by station and job class.
     *
     * @return table containing response time and tardiness metrics, or null if tardiness data is not available
     */
    public NetworkAvgTable getDeadlineTable() {
        assertNetworkModel("getDeadlineTable");
        this.sn = model.getStruct(true);

        int M = sn.nstations;
        int K = sn.nclasses;

        try {
            if (Double.isFinite(options.timespan[1])) {
                this.tranHandles = model.getTranHandles();
                getTranAvg();
            } else {
                getAvg();
            }
        } catch (Exception e) {
            line_error(LineException.errorIdOf(e), mfilename(new Object() {
            }), "Unable to compute results and therefore unable to get deadline table: " + e.getMessage());
            return null;
        }

        if (this.result == null || this.result.TardN == null || this.result.SysTardN == null) {
            return null;
        }

        Matrix RN = this.result.RN;
        Matrix TardN = this.result.TardN;
        Matrix SysTardN = this.result.SysTardN;

        if (TardN.isEmpty() || SysTardN.isEmpty()) {
            return null;
        }

        List<Double> Rval = new ArrayList<>();
        List<Double> Tardval = new ArrayList<>();
        List<Double> SysTardval = new ArrayList<>();
        List<String> className = new ArrayList<>();
        List<String> stationName = new ArrayList<>();

        for (int i = 0; i < M; i++) {
            for (int k = 0; k < K; k++) {
                if (RN.get(i, k) > 0 || TardN.get(i, k) > 0 || SysTardN.get(0, k) > 0) {
                    Rval.add(RN.get(i, k));
                    Tardval.add(TardN.get(i, k));
                    SysTardval.add(SysTardN.get(0, k));
                    className.add(model.getClasses().get(k).getName());
                    stationName.add(this.model.getStations().get(i).getName());
                }
            }
        }

        NetworkAvgTable deadlineTable = new NetworkAvgTable(
                new ArrayList<>(), new ArrayList<>(), Rval,
                new ArrayList<>(), new ArrayList<>(), new ArrayList<>(),
                Tardval, SysTardval);
        deadlineTable.setOptions(this.options);
        deadlineTable.setClassNames(className);
        deadlineTable.setStationNames(stationName);
        return deadlineTable;
    }

    /**
     * Third-party libraries this solver will use on the given model, named once
     * per session by {@link #showLibraryAttribution}.
     *
     * <p>LINE bundles ports of BUTools, Q-MAM, MAMSolver, rmf_tool and others
     * under {@code jline/lib}, and credits them so a user knows whose
     * algorithms produced the numbers. This is distinct from
     * {@code InputOutput.line_ack}, which credits an external TOOL a wrapper
     * solver shells out to (JMT, LQNS, qnsolver). Solvers that use no bundled
     * library inherit the empty list.
     *
     * @param sn the model structure, may be null
     * @param options the solver options, may be null
     * @return the library names, possibly empty
     */
    public List<String> getLibrariesUsed(NetworkStruct sn, SolverOptions options) {
        return new ArrayList<String>();
    }

    /**
     * Bibliographic references for the algorithms this solver used.
     *
     * <p>The references follow what the run actually did: the method the
     * analyzer resolved to (not merely the one requested), the fork-join
     * transformation if the model has forks, and the percentile method of the
     * last getPerctRespT call. Mirrors MATLAB @NetworkSolver/citations.m and
     * python NetworkSolver.citations.
     *
     * <p>The bibliography key on each entry is internal shorthand for
     * doc/latex/biblio.bib and is not meant to be displayed.
     *
     * @return one entry per distinct paper
     */
    public List<LineCitations.Citation> citations() {
        String family = "";
        String cls = this.getClass().getSimpleName();
        if (cls.equals("SolverCTMC")) { family = "ctmc"; }
        else if (cls.equals("SolverSSA")) { family = "ssa"; }
        else if (cls.equals("SolverFluid") || cls.equals("SolverFLD")) { family = "fld"; }
        else if (cls.equals("SolverLN")) { family = "ln"; }
        else if (cls.equals("SolverJMT")) { family = "jmt"; }
        else if (cls.equals("SolverLQNS")) { family = "lqns"; }
        else if (cls.equals("SolverENV")) { family = "env"; }
        else if (cls.equals("SolverMVA")) { family = "mva"; }
        else if (cls.equals("SolverNC")) { family = "nc"; }
        else if (cls.equals("SolverMAM")) { family = "mam"; }
        else if (cls.equals("SolverBA")) { family = "ba"; }

        List<String> tokens = new ArrayList<String>();
        if (family.equals("ctmc") || family.equals("ssa") || family.equals("fld")
                || family.equals("ln") || family.equals("jmt") || family.equals("lqns")
                || family.equals("env")) {
            tokens.add(family);
        }
        if (this.options != null && this.options.method != null) {
            addMethodToken(tokens, family, this.options.method);
        }
        if (this.result != null && this.result.method != null) {
            // the reported name is 'default/<actual>' when dispatch chose
            for (String part : this.result.method.split("/")) {
                addMethodToken(tokens, family, part);
            }
        }
        // the layering strategy of a layered solve, when it is not the default one
        if (family.equals("ln") && this.options != null && this.options.config != null
                && this.options.config.layering != null
                && (this.options.config.layering.equalsIgnoreCase("flat")
                    || this.options.config.layering.equalsIgnoreCase("squashed"))) {
            tokens.add("ln.flat");
        }
        try {
            if (this.model != null && this.model.hasFork()) {
                String fjm = (this.options != null && this.options.config != null
                        && this.options.config.fork_join != null)
                        ? this.options.config.fork_join.toLowerCase() : "mmt";
                if (fjm.equals("default") || fjm.equals("fjt") || fjm.isEmpty()) {
                    fjm = "mmt";
                } else if (fjm.equals("heidelberger-trivedi")) {
                    fjm = "ht";
                }
                tokens.add(fjm);
                // a quorum join is a second method on top of the transformation: the
                // synchronisation delay it charges is an order statistic, not a maximum
                if (jline.api.sn.SnHasQuorumJoin.snHasQuorumJoin(this.model.getStruct())) {
                    tokens.add("quorum");
                }
            }
        } catch (Exception e) {
            // a model that cannot report its topology contributes no token
        }
        // round-robin with a finite quantum (Haverkort 1998, Sect. 6.4), when the
        // model has an RR station: the time-slice discipline the run encoded
        if (this.model instanceof Network) {
            try {
                NetworkStruct snq = ((Network) this.model).getStruct();
                if (snq.sched != null && snq.sched.containsValue(SchedStrategy.RR)) {
                    tokens.add("rr");
                }
            } catch (Exception e) {
                // a model that cannot report its struct contributes no token
            }
        }
        // an NNPP arrival stream is generated by thinning (Lewis-Shedler), and by
        // SCIATA (Liu, Kuhl, Liu, Wilson) when its dispersion ratio, entry 3 of the
        // sn.proc cell, is not 1. A dispersion that cannot be read is attributed to both.
        if (this.model instanceof Network) {
            try {
                NetworkStruct snn = ((Network) this.model).getStruct();
                boolean hasNnpp = false;
                boolean hasSciata = false;
                if (snn.procid != null) {
                    for (Map.Entry<Station, Map<JobClass, jline.lang.constant.ProcessType>> pe : snn.procid.entrySet()) {
                        for (Map.Entry<JobClass, jline.lang.constant.ProcessType> ce : pe.getValue().entrySet()) {
                            if (ce.getValue() != jline.lang.constant.ProcessType.NNPP) {
                                continue;
                            }
                            hasNnpp = true;
                            double disp = Double.NaN;
                            try {
                                disp = snn.proc.get(pe.getKey()).get(ce.getKey()).get(3).get(0);
                            } catch (Exception ex) {
                                // unreadable dispersion: attribute SCIATA too
                            }
                            if (disp != 1.0) {
                                hasSciata = true;
                            }
                        }
                    }
                }
                if (hasNnpp) {
                    tokens.add("nnpp");
                }
                if (hasSciata) {
                    tokens.add("sciata");
                }
            } catch (Exception e) {
                // a model that cannot report its struct contributes no token
            }
        }
        // the delayed-hit (retrieval-system) cache analyzers, when the model has one: both
        // MVA paths (open and closed) run the FPI, while NC evaluates the exact constant
        if ((family.equals("mva") || family.equals("nc")) && this.model instanceof Network) {
            try {
                NetworkStruct snr = ((Network) this.model).getStruct();
                int ciCache = snr.nodetype.indexOf(NodeType.Cache);
                if (ciCache >= 0) {
                    jline.lang.NodeParam np = snr.nodeparam.get(snr.nodes.get(ciCache));
                    if (np instanceof CacheNodeParam
                            && ((CacheNodeParam) np).retrievalSystemCapacity > 0) {
                        tokens.add(family.equals("mva") ? "retrieval.fpi" : "retrieval.exact");
                    }
                }
            } catch (Exception e) {
                // a model that cannot report its topology contributes no token
            }
        }
        // THE OPEN FORMS OF ABA AND BJB. On a single-class open network 'aba.*'
        // and 'bjb.*' run the transaction-workload bounds of Lazowska et al.
        // (1984), Tables 5.1-5.2, which the closed-network references do not
        // state. No SolverBA alias resolves to either family, so the name as
        // given is the one that ran.
        if (family.equals("ba") && this.model instanceof Network
                && this.options != null && this.options.method != null) {
            try {
                NetworkStruct snb = ((Network) this.model).getStruct(false);
                boolean allOpen = snb.nclasses == 1;
                for (int r = 0; allOpen && r < snb.njobs.length(); r++) {
                    allOpen = Double.isInfinite(snb.njobs.get(r));
                }
                if (allOpen) {
                    String mb = this.options.method;
                    if (mb.startsWith("aba.")) {
                        tokens.add("aba.open");
                    } else if (mb.startsWith("bjb.") && !mb.startsWith("bjbh")) {
                        tokens.add("bjb.open");
                    }
                }
            } catch (Exception e) {
                // a model that cannot report its struct contributes no token
            }
        }
        // AN LCFS-PR STATION UNDER SOLVERMAM is solved by Takine's matrix product
        // form (Solver_mam_basic), whichever method name reached it.
        if (family.equals("mam") && this.model instanceof Network) {
            try {
                NetworkStruct snl = ((Network) this.model).getStruct(false);
                for (int i = 0; i < snl.nstations; i++) {
                    if (snl.sched.get(snl.stations.get(i)) == SchedStrategy.LCFSPR) {
                        tokens.add("mam.lcfspr");
                        break;
                    }
                }
            } catch (Exception e) {
                // a model that cannot report its struct contributes no token
            }
        }
        // A FLOW-EQUIVALENT SERVER WHOSE RATES ARE NOT PRODUCT-FORM.
        // options.config.fes_solver solves the collapsed subsystem as built
        // rather than by MVA; the decomposition is then the approximation of
        // Lazowska et al. (1984), 8.5.
        if (family.equals("ctmc") && this.options != null && this.options.config != null) {
            Object fs = this.options.config.get("fes_solver");
            Object st = this.options.config.get("fes_stations");
            boolean hasStations = st != null
                    && ((st instanceof int[] && ((int[]) st).length > 0)
                    || (st instanceof Matrix && !((Matrix) st).isEmpty())
                    || (st instanceof java.util.Collection && !((java.util.Collection<?>) st).isEmpty())
                    || (st instanceof double[] && ((double[]) st).length > 0));
            if (fs != null && !fs.toString().isEmpty() && !"mva".equalsIgnoreCase(fs.toString())
                    && hasStations) {
                tokens.add("ctmc.fes.nonpf");
            }
        }
        // THE DAE ROUTE CARRIES THREE METHODS BESIDE ITS CLOSURE, and a user writing
        // the run up needs all three: the Rosenbrock integrator that takes the
        // singular mass matrix, the active set that decides which capacity limits
        // bind, and -- when a finite horizon was asked for with a cap present -- the
        // event location that cuts the trajectory into segments.
        // THE RCAT ROUTE CARRIES ITS QBD, and a user writing the run up needs it:
        // every isolated component is a quasi-birth-death process over
        // (queue length, phase), and its open tail is Neuts' rate matrix R
        // rather than a scalar ratio.
        for (int t = 0; t < tokens.size(); t++) {
            String tk = tokens.get(t);
            if ("inap".equals(tk) || "inaprc".equals(tk) || "inapinf".equals(tk)
                    || "ag.inap".equals(tk) || "ag.inaprc".equals(tk)
                    || "ag.inapinf".equals(tk)
                    || "mam.inap".equals(tk) || "mam.inaprc".equals(tk)
                    || "mam.inapinf".equals(tk)) {
                tokens.add("rcat.qbd");
                break;
            }
        }

        // THE BETHE ARM CARRIES ITS OBJECTIVE. The polytope, the quadratic
        // reduction and the metric readout of 'qrf.bethe' are the QRF paper's;
        // the functional minimised over them is the tree-reweighted free
        // entropy, and the weight lambda = 1/M is chosen by the spanning-tree
        // polytope condition of Wainwright, Jaakkola and Willsky. Both papers
        // are needed to write the run up.
        for (int t = 0; t < tokens.size(); t++) {
            String tk = tokens.get(t);
            if ("qrf.bethe".equals(tk) || "ba.qrf.bethe".equals(tk)
                    || "qrf.bas.bethe".equals(tk) || "ba.qrf.bas.bethe".equals(tk)) {
                tokens.add("qrf.trw");
                break;
            }
        }

        // THE LOAD-DEPENDENT DIVDIFF ROUTE CARRIES TWO PAPERS. The outer divided
        // difference over the class populations is Casale (SIGMETRICS 2017); only
        // the single-class kernel it substitutes is the limited load-dependent
        // closed form of Casale, Harrison and Ong. A run write-up needs both.
        for (int t = 0; t < tokens.size(); t++) {
            String tk = tokens.get(t);
            if ("divdiff.ld".equals(tk) || "nc.divdiff.ld".equals(tk)) {
                tokens.add("divdiff");
                break;
            }
        }

        boolean isDae = false;
        for (int t = 0; t < tokens.size(); t++) {
            String tk = tokens.get(t);
            isDae |= "dae".equals(tk) || tk.endsWith(".dae");
        }
        if (isDae) {
            tokens.add("dae.integrator");
            try {
                NetworkStruct snc = this.model.getStruct();
                double total = 0;
                boolean allFinite = true;
                for (int r = 0; r < snc.njobs.length(); r++) {
                    if (!Double.isFinite(snc.njobs.get(r))) { allFinite = false; }
                    else { total += snc.njobs.get(r); }
                }
                if (!allFinite) { total = Double.POSITIVE_INFINITY; }
                // a cap the population cannot reach is not a cap: refreshCapacity
                // derives a FINITE classcap at every station of every closed model
                boolean binds = snc.nregions > 0;
                if (!binds && snc.cap != null) {
                    for (int i = 0; i < snc.cap.length(); i++) {
                        double c = snc.cap.get(i);
                        binds |= Double.isFinite(c) && c < total && c < Integer.MAX_VALUE;
                    }
                }
                if (!binds && snc.classcap != null) {
                    for (int i = 0; i < snc.classcap.getNumRows(); i++) {
                        for (int r = 0; r < snc.classcap.getNumCols() && r < snc.njobs.length(); r++) {
                            double c = snc.classcap.get(i, r);
                            binds |= Double.isFinite(c) && c < snc.njobs.get(r);
                        }
                    }
                }
                if (binds) {
                    tokens.add("dae.activeset");
                    if (this.options != null && this.options.timespan != null
                            && this.options.timespan.length > 1
                            && Double.isFinite(this.options.timespan[1])) {
                        tokens.add("dae.events");
                    }
                }
            } catch (Exception e) {
                // a model that cannot report its struct contributes no further token
            }
        }
        // THE LDQBD METHOD CARRIES A SECOND CONSTRUCTION when the queue is a
        // multiserver with phase-type service: the level's inner coordinate is then
        // the MULTISET of the phases the busy servers sit in, which is Asmussen and
        // Moller's state space rather than Phung-Duc's recursion. Only that shape
        // uses it -- exponential service, or a single server, needs no
        // configuration coordinate at all.
        boolean isLdqbd = false;
        for (int t = 0; t < tokens.size(); t++) {
            String tk = tokens.get(t);
            isLdqbd |= "ldqbd".equals(tk) || tk.endsWith(".ldqbd");
        }
        if (isLdqbd) {
            try {
                NetworkStruct snq = this.model.getStruct();
                // a Delay carries nservers = Inf and the open Source is exponential
                // by the method's own guard, so a finite c > 1 with a non-EXP
                // process is the queue
                boolean isMultiserver = false;
                for (int i = 0; i < snq.nservers.length(); i++) {
                    double c = snq.nservers.get(i);
                    isMultiserver |= Double.isFinite(c) && c > 1;
                }
                boolean isPHservice = false;
                if (snq.procid != null) {
                    for (int i = 0; i < snq.nstations; i++) {
                        java.util.Map<jline.lang.JobClass, jline.lang.constant.ProcessType> pm =
                                snq.procid.get(snq.stations.get(i));
                        if (pm == null) continue;
                        for (int r = 0; r < snq.nclasses; r++) {
                            jline.lang.constant.ProcessType pt = pm.get(snq.jobclasses.get(r));
                            double rate = snq.rates.get(i, r);
                            isPHservice |= pt != null && pt != jline.lang.constant.ProcessType.EXP
                                    && Double.isFinite(rate) && rate > 0;
                        }
                    }
                }
                if (isMultiserver && isPHservice) {
                    tokens.add("ldqbd_mphc");
                }
            } catch (Exception e) {
                // a model that cannot report its struct contributes no further token
            }
        }
        // EXACT MVA IS TWO PAPERS, and which one runs is a property of the MODEL,
        // not of the method name the user asked for. pfqn_mvams sends a model that
        // has an open class AND a multiserver station to pfqn_mvaldms, i.e. to
        // Bruell-Balbo-Afshari's effective-capacity recursion; everything else
        // reaches Reiser-Lavenberg. Without this the open multiserver route, which
        // dispatch takes on its own, would be written up under the wrong reference.
        if ("mva".equals(family)) {
            boolean isExact = false;
            for (int t = 0; t < tokens.size(); t++) {
                String tk = tokens.get(t);
                isExact |= "exact".equals(tk) || "mva.exact".equals(tk);
            }
            if (isExact) {
                NetworkStruct snq = this.model.getStruct();
                boolean hasOpenClass = false;
                for (int r = 0; r < snq.njobs.length(); r++) {
                    hasOpenClass |= Double.isInfinite(snq.njobs.get(r));
                }
                boolean hasMultiserver = false;
                for (int i = 0; i < snq.nservers.length(); i++) {
                    double c = snq.nservers.get(i);
                    hasMultiserver |= Double.isFinite(c) && c > 1;
                }
                if (hasOpenClass && hasMultiserver) {
                    tokens.add("mvaldmx");
                }
            }
        }
        // THE TBI ROUTE CARRIES ITS RELAXATION SCHEME: the cell decomposition is one
        // method and the sweep that reconciles the cells is another, so a user
        // writing the run up needs Lelarasmee's waveform relaxation beside the TBI
        // paper.
        boolean isTbi = false;
        for (int t = 0; t < tokens.size(); t++) {
            String tk = tokens.get(t);
            isTbi |= "tbi".equals(tk) || tk.endsWith(".tbi");
        }
        if (isTbi) {
            tokens.add("tbi.relaxation");
        }
        // THE COUPLED LAYERED TRANSIENT IS THE SAME RELAXATION over the LQN
        // ensemble. It only runs when a finite horizon was asked for: without one
        // getTranAvg falls back to the decoupled, frozen-demand transient and no
        // sweep happens.
        if (family.equals("ln") && this.options != null && this.options.timespan != null
                && this.options.timespan.length > 1
                && Double.isFinite(this.options.timespan[0])
                && Double.isFinite(this.options.timespan[1])) {
            String lnTran = (this.options.config != null && this.options.config.ln_transient != null
                    && !this.options.config.ln_transient.isEmpty())
                    ? this.options.config.ln_transient : "coupled";
            if (lnTran.equalsIgnoreCase("coupled")) {
                tokens.add("ln.transient.coupled");
            }
        }
        // the random-environment image of the MAP/MMPP processes, when the run
        // was dispatched through it rather than solving the model natively
        if (this.result != null && this.result.method != null && this.result.method.contains("env.")) {
            tokens.add("env");
            tokens.add("map2renv");
            tokens.add(this.result.method.contains("env.dec") ? "env.dec" : "env.avg");
        }
        // the exact class-deadline tardiness of the MVA priority M/M/c arm (getAvgTard)
        if (family.equals("mva") && this.result != null && this.result.SysTardN != null
                && !this.result.SysTardN.isEmpty()) {
            tokens.add("mmc.prio.tard");
        }
        // The MVA polling analyzer reports 'stationtime' for every polling type; a
        // polling table or a k-limited station with K>1 is answered by its own
        // formula, so the model says which one ran.
        if (family.equals("mva") && this.model instanceof Network && this.result != null
                && this.result.method != null && this.result.method.contains("stationtime")) {
            NetworkStruct snp = ((Network) this.model).getStruct();
            for (int ist = 0; ist < snp.nstations; ist++) {
                if (snp.sched.get(snp.stations.get(ist)) != SchedStrategy.POLLING) {
                    continue;
                }
                jline.lang.NodeParam npc = snp.nodeparam == null ? null
                        : snp.nodeparam.get(snp.nodes.get((int) snp.stationToNode.get(ist)));
                if (!(npc instanceof jline.lang.nodeparam.QueueNodeParam)) {
                    continue;
                }
                jline.lang.nodeparam.QueueNodeParam qn = (jline.lang.nodeparam.QueueNodeParam) npc;
                if (qn.pollingType == null) {
                    continue;
                }
                if (qn.pollingTable != null && !qn.pollingTable.isEmpty()) {
                    tokens.add("polling.table");
                } else if (qn.pollingType == jline.lang.constant.PollingType.KLIMITED
                        && qn.pollingPar != null && qn.pollingPar > 1) {
                    tokens.add("polling.klimited");
                }
            }
        }
        if (this.lastPerctMethod != null && !this.lastPerctMethod.isEmpty()) {
            tokens.add(this.lastPerctMethod);
        }
        // the permanent engine of the last getProbSysMarg call, if any. The
        // identity behind the metric is Ryser's expansion in every case, so
        // "perm" is reported alongside the estimator that evaluated it.
        if (this.lastPermEngine != null && !this.lastPermEngine.isEmpty()) {
            tokens.add("perm");
            if (!"exact".equalsIgnoreCase(this.lastPermEngine)) {
                tokens.add("perm." + this.lastPermEngine.toLowerCase());
            }
        }
        return LineCitations.citationsFor(tokens);
    }

    private static void addMethodToken(List<String> tokens, String family, String method) {
        if (method == null) {
            return;
        }
        String m = method.trim().toLowerCase();
        if (m.isEmpty() || m.equals("default")) {
            return;
        }
        tokens.add(family.isEmpty() ? m : family + "." + m);
    }

    /**
     * Third-party libraries this solver will use on its own model, without
     * printing anything.
     *
     * <p>Attribution in LINE is pull-based, in the spirit of Sage's
     * {@code sage.misc.citation.get_systems}: nothing is written to the console
     * during a solve, and the user asks for the list when citing. The wrapper
     * acknowledgement ({@code InputOutput.line_ack}) follows the same rule: it
     * prints only at {@link VerboseLevel#DEBUG}.
     *
     * @return the library names, possibly empty
     */
    public List<String> libraries() {
        NetworkStruct sn = null;
        try {
            sn = this.model.getStruct(false);
        } catch (Exception e) {
            sn = null;
        }
        return getLibrariesUsed(sn, this.options);
    }

    /**
     * Prints the library attribution once per session, honouring the verbosity.
     * Not called automatically: see {@link #libraries()}.
     *
     * @param sn the model structure, may be null
     * @param options the solver options, may be null
     */
    public void showLibraryAttribution(NetworkStruct sn, SolverOptions options) {
        if (options != null && options.verbose == VerboseLevel.SILENT) {
            return;
        }
        if (GlobalConstants.Verbose == VerboseLevel.SILENT) {
            return;
        }
        if (jline.lang.GlobalConstants.isLibraryAttributionShown()) {
            return;
        }
        List<String> libs = getLibrariesUsed(sn, options);
        if (libs == null || libs.isEmpty()) {
            return;
        }
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < libs.size(); i++) {
            if (i > 0) {
                sb.append(", ");
            }
            sb.append(libs.get(i));
        }
        System.out.println("The solver will leverage " + sb + ".");
        jline.lang.GlobalConstants.setLibraryAttributionShown(true);
    }

    /** Percentile extraction method of the last getPerctRespT call, for citations(). */
    protected String lastPerctMethod = "";

    /**
     * Permanent engine of the last getProbSysMarg call ("exact", "bethe", ...),
     * so that citations() reports the estimator that produced the number rather
     * than only the identity behind the metric.
     */
    protected String lastPermEngine = "";

    /**
     * Predicts fork-join request response time percentiles with the ForkTail
     * approximation.
     *
     * <p>ForkTail needs only the mean and variance of the per-branch task
     * response times, so it applies to heterogeneous branches and mixed service
     * laws. The branch arrival rate is read from the solved throughputs and the
     * service moments from the node distributions; see
     * {@link jline.api.fj.FJ_tail_forktail}.
     *
     * <p>The topology gate is strict, because the approximation is defined on a
     * per-branch M/G/1 task response time: exactly one fork with a matching
     * join, and every branch a single station feeding that join.
     *
     * <p>Being a heavy-traffic result, it under-predicts at low load, the more
     * so the more variable the service; a warning is issued when the busiest
     * branch is below 0.5 utilization.
     *
     * @param percentiles percentiles, fractions in (0,1) or percentages in (0,100)
     * @param method extraction method, only "forktail" is supported here
     * @return matrix [classes x percentiles] of predicted request response times,
     *         with NaN rows for classes that do not traverse the fork
     */
    public Matrix getPerctRespT(double[] percentiles, String method) {
        assertNetworkModel("getPerctRespT");
        this.lastPerctMethod = method == null ? "" : method.toLowerCase();
        if (method == null || !"forktail".equalsIgnoreCase(method)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"),
                "Unsupported percentile method '" + method + "'; only 'forktail' is available here.");
        }
        NetworkStruct sn = this.model.getStruct(false);

        java.util.List<Integer> forks = new java.util.ArrayList<Integer>();
        for (int i = 0; i < sn.nnodes; i++) {
            if (sn.nodetype.get(i) == jline.lang.constant.NodeType.Fork) {
                forks.add(i);
            }
        }
        if (forks.isEmpty()) {
            throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Structure"), "The forktail method requires a model with a Fork node.");
        }
        if (forks.size() > 1) {
            throw new RuntimeException(
                "The forktail method supports a single fork-join pair; this model has " + forks.size() + " forks.");
        }
        int f = forks.get(0);
        int joinIdx = -1;
        for (int j = 0; j < sn.nnodes; j++) {
            if (sn.fj != null && sn.fj.get(f, j) > 0) {
                joinIdx = j;
                break;
            }
        }
        if (joinIdx < 0) {
            throw new RuntimeException("The fork node has no matching join; the request response time is undefined.");
        }

        java.util.List<Integer> branches = new java.util.ArrayList<Integer>();
        for (int j = 0; j < sn.nnodes; j++) {
            if (sn.connmatrix.get(f, j) > 0) {
                if (sn.isstation.get(j) == 0) {
                    throw new RuntimeException("Branch node " + sn.nodenames.get(j)
                        + " is not a station; the forktail method needs one queueing station per branch.");
                }
                if (sn.connmatrix.get(j, joinIdx) == 0) {
                    throw new RuntimeException("Branch station " + sn.nodenames.get(j)
                        + " does not feed the join directly; the forktail method needs one station per branch.");
                }
                branches.add(j);
            }
        }

        Matrix TN = this.getAvgTput();
        Matrix UN = this.getAvgUtil();
        int K = sn.nclasses;
        Matrix out = new Matrix(K, percentiles.length);
        for (int r = 0; r < K; r++) {
            double[] ET = new double[branches.size()];
            double[] VT = new double[branches.size()];
            double maxrho = 0.0;
            boolean traverses = true;
            for (int bi = 0; bi < branches.size(); bi++) {
                int ist = (int) sn.nodeToStation.get(branches.get(bi));
                double lambda = TN.get(ist, r);
                if (lambda <= GlobalConstants.FineTol) {
                    traverses = false;
                    break;
                }
                Distribution svc = ((jline.lang.nodes.ServiceStation) this.model.getNodes().get(branches.get(bi)))
                    .getServiceProcess(this.model.getClassByIndex(r));
                double ES = svc.getMean();
                double VS = svc.getVar();
                double ES2 = VS + ES * ES;
                double ES3 = svc.getSkewness() * Math.pow(VS, 1.5) + 3 * ES * ES2 - 2 * ES * ES * ES;
                FJ_tail_forktail.ResptMoments m = FJ_tail_forktail.fj_mg1_respt_moments(lambda, ES, ES2, ES3);
                ET[bi] = m.mean;
                VT[bi] = m.variance;
                maxrho = Math.max(maxrho, UN.get(ist, r));
            }
            // The request completes on the kreq-th branch, not on the last one: a quorum
            // join fires early and the stragglers are discarded. Reading the maximum there
            // returns the AND-join tail under a quorum's name, which is the same number
            // for every k. See FJ_tail_ordstat.
            int kreq = SnJoinQuorum.snJoinQuorum(sn, this.model.getNodes().get(joinIdx),
                    this.model.getClassByIndex(r), branches.size());
            for (int pi = 0; pi < percentiles.length; pi++) {
                out.set(r, pi, traverses
                    ? FJ_tail_ordstat.fj_tail_ordstat(ET, VT, percentiles[pi], kreq)
                    : Double.NaN);
            }
            if (traverses && maxrho < 0.5) {
                line_warning(mfilename(new Object(){}), String.format(
                    "ForkTail is a heavy-traffic approximation; the busiest branch is at utilization %.2f, "
                    + "so the tail is likely under-predicted.\n", maxrho));
            }
        }
        return out;
    }

    /**
     * Computes and returns average throughputs at steady-state.
     * If results are not available, triggers solver execution.
     *
     * @return matrix of average throughputs [stations x classes]
     */
    public Matrix getAvgTput() {
        assertNetworkModel("getAvgTput");
        if (!this.hasResults()) {
            this.getAvg();
        }
        return this.result.TN;
    }

    /**
     * Returns average throughputs aggregated by job chains.
     *
     * @return matrix of throughputs [stations x chains]
     */
    public Matrix getAvgTputChain() {
        assertNetworkModel("getAvgTputChain");
        int C = sn.nchains;
        Matrix TNclass = getAvgTput();
        Matrix TN = new Matrix(sn.nstations, C);
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nstations; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    TN.set(i, c, TN.get(i, c) + TNclass.get(i, k));
                }
            }
        }
        return TN;
    }

    /**
     * Returns the average throughput metric handles.
     *
     * @return handles for throughput metrics
     */
    public AvgHandle getAvgTputHandles() {
        assertNetworkModel("getAvgTputHandles");
        return this.avgHandles.T;
    }

    /**
     * Computes and returns average server utilizations at steady-state.
     * If results are not available, triggers solver execution.
     *
     * @return matrix of average utilizations [stations x classes]
     */
    public Matrix getAvgUtil() {
        assertNetworkModel("getAvgUtil");
        if (!this.hasResults()) {
            this.getAvg();
        }
        return this.result.UN;
    }

    /**
     * Returns average server utilizations aggregated by job chains.
     *
     * @return matrix of utilizations [stations x chains]
     */
    public Matrix getAvgUtilChain() {
        assertNetworkModel("getAvgUtilChain");
        int C = sn.nchains;
        Matrix UNclass = getAvgUtil();
        Matrix UN = new Matrix(sn.nstations, C);
        for (int c = 0; c < C; c++) {
            Matrix inchain = sn.inchain.get(c);
            for (int i = 0; i < sn.nstations; i++) {
                for (int k1 = 0; k1 < inchain.length(); k1++) {
                    int k = (int) inchain.get(k1);
                    UN.set(i, c, UN.get(i, c) + UNclass.get(i, k));
                }
            }
        }
        return UN;
    }

    /**
     * Returns the average utilization metric handles.
     *
     * @return handles for utilization metrics
     */
    public AvgHandle getAvgUtilHandles() {
        assertNetworkModel("getAvgUtilHandles");
        return this.avgHandles.U;
    }

    /**
     * Computes and returns average waiting times in queue excluding service time.
     * Waiting time = Response time - Service time (1/rate)
     *
     * @return matrix of average waiting times [stations x classes]
     */
    public Matrix getAvgWaitT() {
        assertNetworkModel("getAvgWaitT");
        if (!this.hasResults()) {
            this.getAvg();
        }

        Matrix RN = this.result.RN;
        if (RN == null || RN.isEmpty()) {
            return new Matrix(0, 0);
        }

        // Get service rates for waiting time calculation
        this.sn = model.getStruct(true);
        Matrix WT = RN.copy();

        // Calculate waiting time = response time - service time (1/rate)
        for (int i = 0; i < sn.nstations; i++) {
            for (int k = 0; k < sn.nclasses; k++) {
                double serviceTime = 1.0 / sn.rates.get(i, k);
                WT.set(i, k, RN.get(i, k) - serviceTime);

                // Set waiting time to 0 for source nodes (they don't have queues)
                if (sn.nodetype.get((int) sn.stationToNode.get(i)) == NodeType.Source) {
                    WT.set(i, k, 0.0);
                }

                // Ensure non-negative waiting times (numerical safety)
                if (WT.get(i, k) < 0) {
                    WT.set(i, k, 0.0);
                }
            }
        }

        return WT;
    }

    /**
     * Returns cumulative distribution functions of passage times at steady-state.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @param R response time handles (optional)
     * @return result containing CDFs for passage times
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public DistributionResult getCdfPassT(AvgHandle R) {
        assertNetworkModel("getCdfPassT");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getCdfPassT is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Returns cumulative distribution functions of passage times at steady-state.
     * Uses default response time handles.
     *
     * @return result containing CDFs for passage times
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public DistributionResult getCdfPassT() {
        return getCdfPassT(getAvgRespTHandles());
    }

    /**
     * Returns cumulative distribution functions of response times at steady-state.
     * Uses an exponential approximation based on average response times.
     *
     * @param R response time handles (optional)
     * @return result containing CDFs for response times [stations x classes]
     */
    public DistributionResult getCdfRespT(AvgHandle R) {
        double[] levels = new double[100];
        for (int j = 0; j < levels.length; ++j) levels[j] = 0.001 + 0.998 * j / (levels.length - 1);
        return defaultResponseQuantiles(levels, true);
    }

    protected DistributionResult defaultResponseQuantiles(double[] levels, boolean includeDegenerate) {
        assertNetworkModel("getCdfRespT");
        NetworkStruct sn = this.sn;
        if (sn == null) {
            sn = model.getStruct(false);
        }
        int M = sn.nstations;
        int K = sn.nclasses;

        DistributionResult dr = new DistributionResult(M, K, "response_time");

        if (!this.hasAvgResults()) {
            getAvg();
        }

        if (this.result == null || this.result.RN == null) {
            return dr;
        }

        int n = levels.length;
        dr.methods = new String[M][K];
        for (int i = 0; i < M; i++) {
            if (sn.nodetype.get((int) sn.stationToNode.get(i)) != NodeType.Source) {
                for (int c = 0; c < K; c++) {
                    double respT = this.result.RN.get(i, c);
                    if (Double.isFinite(respT) && respT > 0) {
                        Distribution law = sn.stations.get(i) instanceof jline.lang.nodes.Delay
                                ? ((jline.lang.nodes.Delay) sn.stations.get(i)).getServiceProcess(sn.jobclasses.get(c)) : null;
                        if (law != null && Math.abs(law.getMean() - respT) > 1e-8 * respT) law = null;
                        dr.methods[i][c] = law == null ? "exponential-fit" : "service-law";
                        Matrix cdf = new Matrix(n, 2);
                        for (int q = 0; q < n; q++) {
                            double p = levels[q];
                            double t;
                            if (law == null) t = -respT * Math.log1p(-p);
                            else if (law instanceof jline.lang.processes.Det) t = law.getMean();
                            else if (law instanceof jline.lang.processes.Exp) t = -law.getMean() * Math.log1p(-p);
                            else t = jline.lang.processes.Prior.quantile(law, p);
                            cdf.set(q, 0, p);
                            cdf.set(q, 1, t);
                        }
                        dr.setCdf(i, c, cdf);
                    } else if (includeDegenerate) {
                        Matrix cdf = new Matrix(1, 2);
                        cdf.set(0, 0, 1.0);
                        cdf.set(0, 1, 0.0);
                        dr.setCdf(i, c, cdf);
                    }
                }
            }
        }
        return dr;
    }

    /**
     * Returns cumulative distribution functions of response times at steady-state.
     * Uses default response time handles.
     *
     * @return result containing CDFs for response times [stations x classes]
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public DistributionResult getCdfRespT() {
        return getCdfRespT(getAvgRespTHandles());
    }

    /**
     * Returns the queueing network model being solved.
     *
     * @return the network model
     */
    public Network getModel() {
        return model;
    }

    /**
     * Whether this solver was built from a LAL composition rather than a
     * Network. False here; SolverAG, SolverCTMC, SolverSSA and SolverMAM
     * override it. A composition-built solver has no Network model, so every
     * inherited entry point that needs stations and classes refuses through
     * {@link #assertNetworkModel(String)} instead of dereferencing a null model.
     *
     * @return true when the solver was built from a LAL composition
     */
    public boolean isLALComposition() {
        return false;
    }

    /**
     * Refuses a queueing-network entry point on a LAL composition, with the
     * refusal of the Python reference ({@code _assert_not_chain_model}).
     *
     * @param caller name of the refused entry point
     * @throws LineUnsupportedException {@code LINE:unsupported:Metric} on a composition
     */
    protected final void assertNetworkModel(String caller) {
        if (isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Metric"), lalNetworkRefusal(caller));
        }
    }

    /**
     * The refusal text of {@link #assertNetworkModel(String)}. The default is
     * the wording of Python SolverCTMC; SolverSSA overrides it with the wording
     * of Python SolverSSA ({@code _require_network_metrics}).
     *
     * @param caller name of the refused entry point
     * @return the refusal message
     */
    protected String lalNetworkRefusal(String caller) {
        return caller + " requires queueing-network station and class metrics; "
                + "a general LAL composition provides state and action tables instead.";
    }

    /**
     * Refuses an entry point that maps network states (per-station or
     * per-class marginals) on a LAL composition, with the refusal of the
     * Python reference ({@code _assert_phasetype_states}).
     *
     * @param caller name of the refused entry point
     * @throws LineUnsupportedException {@code LINE:unsupported:Metric} on a composition
     */
    protected final void assertNetworkStateMapping(String caller) {
        if (isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Metric"), caller
                    + " requires network-specific state mappings; "
                    + "use getStateSpace and getProbSys for a LAL composition.");
        }
    }

    /**
     * Warm-start the solver from the steady-state solution of an auxiliary
     * solver. The auxiliary solver's steady-state distribution decides an
     * integer job placement (see {@link WarmStart#warmStartPlacement}): with
     * SolverCTMC the mode of the exact aggregate stationary distribution, with
     * any other solver the rounded mean queue lengths conserving each
     * closed-class population. The placement is applied as the model initial
     * state via initFromMarginal, which the state-driven solvers honor:
     * SolverFluid starts the ODE integration from it, SolverSSA starts the
     * simulated trajectory from it, and SolverJMT preloads the stations with
     * it. Note that this modifies the initial state of the model object shared
     * with any other solver instance.
     *
     * @param initSolver auxiliary solver used to compute the steady-state distribution
     * @return this solver, for chaining
     */
    public NetworkSolver initFromSolver(NetworkSolver initSolver) {
        assertNetworkModel("initFromSolver");
        NetworkStruct snModel = this.model.getStruct(true);
        Matrix placement = WarmStart.warmStartPlacement(initSolver, snModel);
        this.model.initFromMarginal(placement);
        // Re-sync the solver's cached struct: getStruct(true) re-populates
        // sn.state from the node states just assigned by initFromMarginal,
        // which analyzers reading this.sn (e.g. SolverSSA) would otherwise
        // miss having snapshotted the default state at construction time.
        this.sn = this.model.getStruct(true);
        return this;
    }

    /**
     * Sets the queueing network model to be solved.
     *
     * @param model the network model to set
     */
    public void setModel(Network model) {
        this.model = model;
    }

    /**
     * Returns marginal state probabilities for a specific node and state.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @param node  the node index for which to compute probabilities
     * @param state the state vector to query (optional, null for all states)
     * @return result containing marginal state probabilities
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProb(int node, Matrix state) {
        assertNetworkStateMapping("getProb");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getProb is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Returns marginal state probabilities for a specific node (all states).
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @param node the node index for which to compute probabilities
     * @return result containing marginal state probabilities
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProb(int node) {
        return getProb(node, null);
    }

    /**
     * Probability of a SPECIFIC per-class job distribution at a station.
     * Returns P(n1 jobs of class 1, n2 jobs of class 2, ...) for given state.
     *
     * <p>Compare with {@link #getProbMarg}: returns queue-length distribution for a
     * single class, i.e., P(n jobs of class r) for n=0,1,...,N(r).</p>
     *
     * @param node    the node index for which to compute probabilities
     * @param state_a per-class job counts, e.g., [2,1] = 2 class-1, 1 class-2
     * @return scalar probability in [0,1]
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProbAggr(int node, Matrix state_a) {
        assertNetworkStateMapping("getProbAggr");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getProbAggr is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Probability of a SPECIFIC per-class job distribution at a station (current state).
     * Returns P(n1 jobs of class 1, n2 jobs of class 2, ...).
     *
     * <p>Compare with {@link #getProbMarg}: returns queue-length distribution for a
     * single class, i.e., P(n jobs of class r) for n=0,1,...,N(r).</p>
     *
     * @param node the node index for which to compute probabilities
     * @return scalar probability in [0,1]
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProbAggr(int node) {
        return getProbAggr(node, null);
    }

    /**
     * Probability distribution for queue length of a SINGLE class at a station.
     * Returns P(n jobs of class r) for n=0,1,...,N(r).
     *
     * <p>Compare with {@link #getProbAggr}: returns probability of a specific per-class
     * distribution, e.g., P(2 class-1, 1 class-2) as a scalar.</p>
     *
     * @param node     the node index for which to compute probabilities
     * @param jobclass the job class index for marginalization
     * @param state_m  specific states to query, or null for all
     * @return vector where element n+1 = P(n jobs of this class)
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProbMarg(int node, int jobclass, Matrix state_m) {
        assertNetworkStateMapping("getProbMarg");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getProbMarg is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Probability distribution for queue length of a SINGLE class at a station (all states).
     * Returns P(n jobs of class r) for n=0,1,...,N(r).
     *
     * <p>Compare with {@link #getProbAggr}: returns probability of a specific per-class
     * distribution, e.g., P(2 class-1, 1 class-2) as a scalar.</p>
     *
     * @param node     the node index for which to compute probabilities
     * @param jobclass the job class index for marginalization
     * @return vector where element n+1 = P(n jobs of this class)
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProbMarg(int node, int jobclass) {
        return getProbMarg(node, jobclass, null);
    }

    /**
     * Returns the logarithm of the normalizing constant of state probabilities.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @return result containing the log normalizing constant
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProbNormConstAggr() {
        assertNetworkStateMapping("getProbNormConstAggr");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getProbNormConstAggr is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Returns joint state probabilities for the entire system.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @return result containing joint state probabilities
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProbSys() {
        assertNetworkStateMapping("getProbSys");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getProbSys is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Returns aggregated joint state probabilities for the entire system.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @return result containing aggregated joint state probabilities
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProbSysAggr() {
        assertNetworkStateMapping("getProbSysAggr");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getProbSysAggr is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Returns the joint probability of the per-station TOTAL queue lengths, all
     * classes summed out. Unlike getProbSysAggr this is not a product form: it
     * sums the per-class joint over every table with these row sums, which
     * SolverNC does through a permanent.
     *
     * @param nvec per-station total job counts
     * @return result containing the joint probability
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProbSysMarg(Matrix nvec) {
        assertNetworkStateMapping("getProbSysMarg");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getProbSysMarg is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Returns the joint probability of the per-station total queue lengths,
     * evaluated with a chosen permanent engine.
     *
     * @param nvec   per-station total job counts
     * @param engine permanent engine
     * @return result containing the joint probability
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public ProbabilityResult getProbSysMarg(Matrix nvec, String engine) {
        assertNetworkStateMapping("getProbSysMarg");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getProbSysMarg is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Returns a table of average stage metrics organized by job classes.
     * For non-environment models, this returns the same as getAvgTable()
     * since there is only one implicit stage.
     *
     * @return table containing stage-level metrics for each class
     */
    public NetworkAvgTable getStageTable() {
        return getAvgTable();
    }

    /**
     * Returns a table of average stage metrics organized by job classes with keepDisabled option.
     * For non-environment models, this returns the same as getAvgTable(keepDisabled)
     * since there is only one implicit stage.
     *
     * @param keepDisabled whether to include disabled metrics in the table
     * @return table containing stage-level metrics for each class
     */
    public NetworkAvgTable getStageTable(boolean keepDisabled) {
        return getAvgTable(keepDisabled);
    }

    /**
     * Computes transient average station metrics over the specified time interval.
     * The timespan is defined in the solver options.
     */
    public void getTranAvg() {
        assertNetworkModel("getTranAvg");

        this.tranHandles = model.getTranHandles();

        // NOTE: This was in LINE, but I believe is legacy as 'matrix' method can provide tran results
    /*    if (!Objects.equals(options.method, "default")) {
      System.err.println(
          "getTranAvg is not offered by the specified method. Setting the solution method to \"closing\".");
      resetResults();
    }
    options.method = "closing";*/

        sn = model.getStruct(true);
        // MATLAB min(sn.rates(isfinite(sn.rates))): a Petri net's places carry NaN rates, which elementMin propagates
        double minRate = Double.POSITIVE_INFINITY;
        for (int i = 0; i < sn.rates.getNumRows(); i++) {
            for (int j = 0; j < sn.rates.getNumCols(); j++) {
                double rv = sn.rates.get(i, j);
                if (Double.isFinite(rv)) {
                    minRate = Math.min(minRate, rv);
                }
            }
        }
        if (!hasTranResults()) {
            if (isInf(options.timespan[0]) && isInf(options.timespan[1])) {
                options.timespan[0] = 0;
                options.timespan[1] = 30 / minRate;
                if (options.verbose != VerboseLevel.SILENT) {
                    System.out.format(
                            "Timespan of transient analysis unspecified, setting the timespan option to [0, %f].\n",
                            options.timespan[1]);
                }
            } else if (isInf(options.timespan[0])) {
                options.timespan[0] = 0;
                if (options.verbose != VerboseLevel.SILENT) {
                    System.out.format(
                            "Start time of transient analysis unspecified, setting the timespan option to [0, %f].\n",
                            options.timespan[1]);
                }
            } else if (isInf(options.timespan[1])) {
                options.timespan[1] = 30 / minRate;
                if (options.verbose != VerboseLevel.SILENT) {
                    System.out.format(
                            "End time of transient analysis unspecified, setting the timespan option to [%f, %f].\n",
                            options.timespan[0], options.timespan[1]);
                }
            }
            try {
                checkDeclaredMethod(this.options);
                runAnalyzer();
            } catch (IllegalAccessException e) {
                line_error(mfilename(new Object(){}), "IllegalAccessException upon running runAnalyzer()");
            } catch (ParserConfigurationException e) {
                line_error(mfilename(new Object(){}), "ParserConfigurationException upon running runAnalyzer()");
            } catch (IOException e) {
                line_error(mfilename(new Object(){}), "IOException upon running runAnalyzer()");
            }
        }

        // The analyzer stores the transient tables itself, through setTranAvgResults
        // (result.QNt/UNt/RNt/TNt, column 0 the value and column 1 the time), where
        // hasTranResults and the per-solver transient getters read them. This is
        // where MATLAB getTranAvg reads self.result.Tran.Avg after runAnalyzer.
    }

    /**
     * Returns cumulative distribution functions of passage times during transient analysis.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @param R response time handles (optional)
     * @return result containing transient CDFs for passage times
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public DistributionResult getTranCdfPassT(AvgHandle R) {
        assertNetworkModel("getTranCdfPassT");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getTranCdfPassT is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Returns cumulative distribution functions of passage times during transient analysis.
     * Uses default response time handles.
     *
     * @return result containing transient CDFs for passage times
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public DistributionResult getTranCdfPassT() {
        return getTranCdfPassT(getAvgRespTHandles());
    }

    /**
     * Returns cumulative distribution functions of response times during transient analysis.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @param R response time handles (optional)
     * @return result containing transient CDFs for response times
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public DistributionResult getTranCdfRespT(AvgHandle R) {
        assertNetworkModel("getTranCdfRespT");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getTranCdfRespT is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Returns cumulative distribution functions of response times during transient analysis.
     * Uses default response time handles.
     *
     * @return result containing transient CDFs for response times
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public DistributionResult getTranCdfRespT() {
        return getTranCdfRespT(getAvgRespTHandles());
    }

    /**
     * Returns the transient performance metric handles.
     *
     * @return the transient handles object
     */
    public SolverTranHandles getTranHandles() {
        return this.tranHandles;
    }

    /**
     * Sets the transient performance metric handles.
     *
     * @param handles the transient handles to set
     */
    public void setTranHandles(SolverTranHandles handles) {
        this.tranHandles = handles;
    }

    /**
     * Checks if the solver has computed steady-state average metrics.
     *
     * @return true if steady-state results are available, false otherwise
     */
    protected boolean hasAvgResults() {
        return !(result == null) && (!((result.QN == null || result.QN.isEmpty()) &&
                (result.UN == null || result.UN.isEmpty()) &&
                (result.RN == null || result.RN.isEmpty()) &&
                (result.TN == null || result.TN.isEmpty()) &&
                (result.CN == null || result.CN.isEmpty()) &&
                (result.XN == null || result.XN.isEmpty())));
    }

    /**
     * Checks if the solver has computed steady-state distribution metrics.
     *
     * @return true if distribution results are available
     */
    public boolean hasDistribResults() {
        // Check if any distribution methods have been implemented and can return results
        try {
            DistributionResult cdfResult = getCdfRespT();
            return cdfResult != null && cdfResult.cdfData != null && !cdfResult.cdfData.isEmpty();
        } catch (RuntimeException e) {
            // Distribution methods not implemented for this solver
            return false;
        }
    }

    /**
     * Helper method to check if a matrix array contains NaN values.
     *
     * @param matrices 2D array of matrices to check
     * @return true if any matrix contains NaN values, false otherwise
     */
    private boolean hasNaNValues(Matrix[][] matrices) {
        if (matrices == null) {
            return false;
        }
        for (Matrix[] matrixRow : matrices) {
            if (matrixRow == null) {
                continue;
            }
            for (Matrix matrix : matrixRow) {
                if (matrix != null && matrix.hasNaN()) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Checks if the solver has computed transient average metrics.
     *
     * @return true if transient results are available, false otherwise
     */
    public boolean hasTranResults() {
        if (this.hasResults() && result.QNt != null) {
            return result.QNt.length > 0 && result.QNt[0].length > 0
                    && result.QNt[0][0] != null && !result.QNt[0][0].isEmpty();
        }
        return false;
    }

    /**
     * Initializes performance metric handles from the model.
     * Retrieves and sets both average and transient handles.
     */
    protected void initHandles() {
        this.avgHandles = model.getAvgHandles();
        this.tranHandles = model.getTranHandles();
        // Force model to refresh struct if needed
        this.sn = model.getStruct(true);
    }

    // Model
    public Network model() {
        return getModel();
    }

    /**
     * Detailed print function that displays all contents of the NetworkSolver.
     * Prints actual values, not reference addresses, and includes ALL fields
     * from both NetworkSolver and its parent Solver class for comprehensive comparison.
     */
    public void print() {
        // NetworkSolver fields
        System.out.println("name: " + (this.name != null ? "\"" + this.name + "\"" : "null"));
        System.out.println("model: " + (this.model != null ? "\"" + this.model.getName() + "\"" : "null"));
        System.out.println("enableChecks: " + this.enableChecks);
        System.out.println("options: " + (this.options != null ? this.options.toString() : "null"));
        System.out.println("result: " + (this.result != null ? "SolverResult[" + this.result.getClass().getSimpleName() + "]" : "null"));
        System.out.println("avgHandles: " + (this.avgHandles != null ? "SolverAvgHandles[" + this.avgHandles.getClass().getSimpleName() + "]" : "null"));
        System.out.println("tranHandles: " + (this.tranHandles != null ? "SolverTranHandles[" + this.tranHandles.getClass().getSimpleName() + "]" : "null"));

        // NetworkStruct (sn) information
        if (this.sn == null) {
            System.out.println("sn: null");
        } else {
            this.sn.print();
        }
    }

    // Probabilities
    public ProbabilityResult prob(int node) {
        return getProb(node);
    }

    public ProbabilityResult prob(int node, Matrix state_a) {
        return getProb(node, state_a);
    }

    public ProbabilityResult probAggr(int node) {
        return getProbAggr(node);
    }

    public ProbabilityResult probAggr(int node, Matrix state_a) {
        return getProbAggr(node, state_a);
    }

    public ProbabilityResult probMarg(int node, int jobclass) {
        return getProbMarg(node, jobclass);
    }

    public ProbabilityResult probMarg(int node, int jobclass, Matrix state_m) {
        return getProbMarg(node, jobclass, state_m);
    }

    public ProbabilityResult probNormConstAggr() {
        return getProbNormConstAggr();
    }

    public ProbabilityResult probSys() {
        return getProbSys();
    }

    public ProbabilityResult probSysAggr() {
        return getProbSysAggr();
    }

    /**
     * Validates model compatibility and method support before analysis.
     *
     * @param options solver options containing method specification
     * @throws RuntimeException if model contains unsupported features or method is invalid
     */
    public void runAnalyzerChecks(SolverOptions options) {
        assertNetworkModel("runAnalyzerChecks");
        // Propagate solver verbose level to global so that model-level
        // messages (e.g., priority info in refreshStruct) respect it
        if (options != null) {
            GlobalConstants.Verbose = options.verbose;
        }
        checkDeclaredMethod(options);
        // Basic model validation - check for empty model
        if (model == null) {
            throw new RuntimeException("Model cannot be null");
        }

        if (model.getNumberOfNodes() == 0) {
            throw new RuntimeException("Model must contain at least one node");
        }

        // Basic options validation
        if (options == null) {
            throw new RuntimeException("SolverOptions cannot be null");
        }

        // Additional model structure validation
        NetworkStruct sn = model.getStruct(false);
        if (sn == null) {
            throw new RuntimeException("Unable to obtain model structure");
        }

        // Check for finite timespan values if applicable
        if (options.timespan != null && options.timespan.length >= 2) {
            if (options.timespan[0] < 0 || (Double.isFinite(options.timespan[1]) && options.timespan[1] <= options.timespan[0])) {
                throw new RuntimeException("Invalid timespan configuration: start time must be non-negative and end time must be greater than start time");
            }
        }
    }

    /**
     * THE PER-SOLVER METHOD GATE: a method outside this solver's own
     * {@code listValidMethods} is refused before any analyzer sees it.
     *
     * <p>It went missing in the JAR, and that is what let the lists drift.
     * {@code Solver.runAnalyzerChecks} gates against the flat cross-solver blob
     * of {@code listValidOptions().allMethods}, which names every method of
     * every solver, {@code NetworkSolver.runAnalyzerChecks} replaced it with
     * nothing, and only SolverNC and SolverFluid called that method at all -- so
     * in the JAR alone a name could be advertised by listValidMethods and never
     * dispatched (SolverSSA 'ssa', SolverFluid 'softmin'), or dispatched and
     * never advertised (SolverMAM 'dec.source.mmap'), with nothing to catch
     * either. MATLAB gates on the solver's OWN list in
     * {@code @NetworkSolver/NetworkSolver.m:218} and python in
     * {@code solvers/base.py} runAnalyzerChecks; this is called from getAvg and
     * getTranAvg, the two entry points every accessor reaches, so no solver has
     * to remember to.
     *
     * <p>{@code enableChecks} exempts it, which is how a SolverLN layer backend
     * keeps passing its layer method through.
     *
     * <p>IT ASKS WHAT THE SOLVER IMPLEMENTS, NOT WHAT THIS MODEL CAN RUN. Where a
     * solver publishes {@code listAllMethods()} that is the list, because
     * {@code listValidMethods()} narrows to the model in hand and gating on it
     * replaces a rejection the analyzer would have EXPLAINED with a flat "the
     * method is unsupported by this solver". SolverBA already made that
     * distinction for its own dispatcher (see the {@code listAllMethods, NOT
     * listValidMethods} comment there); this gate sits above the dispatcher and
     * has to make it too, or `qrf.mmi` on a model with a delay station reports
     * "unsupported by this solver" instead of naming the infinite-server
     * station that actually rules it out.
     *
     * @param options the options carrying the requested method
     */
    protected void checkDeclaredMethod(SolverOptions options) {
        if (!this.enableChecks || options == null || options.method == null) {
            return;
        }
        List<String> declared = declaredAllMethods();
        if (declared == null || declared.isEmpty()) {
            declared = declaredValidMethods();
        }
        if (declared != null && !declared.isEmpty() && !declared.contains(options.method)) {
            // A solver that can SAY something about the name says it instead.
            // This gate sits above every dispatcher, so without the ask it
            // silently outranks them: SolverMAM's "the inap method moved to
            // SolverAG, use new SolverAG(model, \"inap\")" would never reach a
            // caller, who would be told only that the method was unsupported.
            String moved = unsupportedMethodReason(options.method);
            if (moved != null && !moved.trim().isEmpty()) {
                line_error(ErrorId.unsupported("Method"), mfilename(new Object() {
                }), moved);
                return;
            }
            // a registered name dropped for THIS model is not an unknown name: say why it does not apply
            String regName = getName().replaceFirst("^Solver", "");
            if (MethodRegistry.solvers().contains(regName) && MethodRegistry.methods(regName).contains(options.method)) {
                String why = supportsModelMethod(options.method);
                if (why == null || why.trim().isEmpty()) {
                    why = "listValidMethods names the methods that do.";
                }
                line_error(ErrorId.unsupported("Method"), mfilename(new Object() {
                }), "The '" + options.method + "' method does not apply to this model. " + why);
                return;
            }
            line_error(ErrorId.unsupported("Method"), mfilename(new Object() {
            }), "The '" + options.method + "' method is unsupported by this solver. Valid methods: "
                    + String.join(", ", declared) + ".");
        }
    }

    /**
     * A BY-NAME explanation for a method this solver does not implement, or an
     * empty string when it has none.
     *
     * <p>It answers about the NAME and not about the model, which is what makes
     * it safe to call from {@link #checkDeclaredMethod}: that gate runs before
     * the struct is necessarily usable, so an override must not reach for
     * {@code getStruct()} or for anything else that depends on the model. A
     * reason that depends on the model belongs in
     * {@link #supportsModelMethod(String)}, which runs later and is allowed to.
     *
     * <p>The case this exists for is a method that MOVED. Dropping the name
     * from {@code listValidMethods} is what makes the solver refuse it, and it
     * is also what loses the forwarding address, so the two have to be declared
     * together. C++ has always ordered the two this way -- {@code check_method}
     * calls {@code rcat_moved_to_ag} BEFORE its unlisted-method throw -- and
     * this is the JAR counterpart of that helper.
     *
     * @param method the requested method name
     * @return the explanation, or "" when the solver has none
     */
    protected String unsupportedMethodReason(String method) {
        return "";
    }

    /**
     * Every method this solver IMPLEMENTS, from its own {@code listAllMethods()},
     * or null when it publishes no such list.
     *
     * <p>Static on the solvers that have it, so the lookup is by name and not
     * through an instance method; the {@code String[]}/{@code List<String>}
     * normalisation is the same as {@link #declaredValidMethods(Object)}.
     */
    @SuppressWarnings("unchecked")
    protected List<String> declaredAllMethods() {
        try {
            java.lang.reflect.Method m = this.getClass().getMethod("listAllMethods");
            Object own = m.invoke(this);
            if (own instanceof String[]) {
                return Arrays.asList((String[]) own);
            }
            if (own instanceof List) {
                return (List<String>) own;
            }
            return null;
        } catch (NoSuchMethodException | IllegalAccessException e) {
            // the solver publishes no such list
            return null;
        } catch (java.lang.reflect.InvocationTargetException e) {
            throw invocationCause(e);
        }
    }

    /**
     * This solver's own {@code listValidMethods()}, as a list, or null when it
     * declares none.
     *
     * <p>The signature is not uniform across the solvers -- some return
     * {@code String[]} and some {@code List<String>} -- and there is no common
     * declaration to override, so the lookup is reflective and normalises both
     * shapes. A solver with no such method, or one that throws while building
     * its list (e.g. because the struct is not ready), contributes null and is
     * not gated: no claim, no gate.
     *
     * @return the declared method names, or null when the solver declares none
     */
    protected List<String> declaredValidMethods() {
        return declaredValidMethods(this);
    }

    /**
     * The same lookup for any solver instance, so that SolverAUTO can build the
     * union over its candidates without repeating the {@code String[]} versus
     * {@code List<String>} normalisation (casting every candidate's answer to
     * {@code String[]} throws for the List-returning half).
     *
     * @param solver the solver to interrogate
     * @return the declared method names, or null when the solver declares none
     */
    @SuppressWarnings("unchecked")
    public static List<String> declaredValidMethods(Object solver) {
        if (solver == null) {
            return null;
        }
        try {
            java.lang.reflect.Method m = solver.getClass().getMethod("listValidMethods");
            Object own = m.invoke(solver);
            if (own instanceof String[]) {
                return Arrays.asList((String[]) own);
            }
            if (own instanceof List) {
                return (List<String>) own;
            }
            return null;
        } catch (NoSuchMethodException | IllegalAccessException e) {
            // the solver publishes no such list
            return null;
        } catch (java.lang.reflect.InvocationTargetException e) {
            throw invocationCause(e);
        }
    }

    /**
     * The {@code listAllMethods()} lookup for any solver instance, the
     * model-INDEPENDENT counterpart of {@link #declaredValidMethods(Object)}, so
     * that SolverAUTO can build its method name universe without repeating the
     * {@code String[]} versus {@code List<String>} normalisation.
     *
     * @param solver the solver to interrogate
     * @return every method the solver implements, or null when it publishes no
     *         such list
     */
    @SuppressWarnings("unchecked")
    public static List<String> declaredAllMethods(Object solver) {
        if (solver == null) {
            return null;
        }
        try {
            java.lang.reflect.Method m = solver.getClass().getMethod("listAllMethods");
            Object own = m.invoke(solver);
            if (own instanceof String[]) {
                return Arrays.asList((String[]) own);
            }
            if (own instanceof List) {
                return (List<String>) own;
            }
            return null;
        } catch (NoSuchMethodException | IllegalAccessException e) {
            // the solver publishes no such list
            return null;
        } catch (java.lang.reflect.InvocationTargetException e) {
            throw invocationCause(e);
        }
    }

    /**
     * Samples state trajectories for a specific node.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @param node      the node index to sample from
     * @param numEvents the number of events to sample
     * @return result containing sampled state trajectories
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public SampleResult sample(int node, int numEvents) {
        assertNetworkModel("sample");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "sample is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Samples aggregated state trajectories for a specific node.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @param node      the node index to sample from
     * @param numEvents the number of events to sample
     * @return result containing sampled aggregated state trajectories
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public SampleResult sampleAggr(int node, int numEvents) {
        assertNetworkModel("sampleAggr");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "sampleAggr is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Samples joint system state trajectories.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @param numEvents the number of events to sample
     * @return result containing sampled joint system state trajectories
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public SampleResult sampleSys(int numEvents) {
        assertNetworkModel("sampleSys");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "sampleSys is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Samples aggregated joint system state trajectories.
     * This is an abstract method that must be implemented by concrete solver subclasses.
     *
     * @param numEvents the number of events to sample
     * @return result containing sampled aggregated joint system state trajectories
     * @throws RuntimeException if not implemented by the concrete solver
     */
    public SampleResult sampleSysAggr(int numEvents) {
        assertNetworkModel("sampleSysAggr");
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "sampleSysAggr is not supported by " + this.getClass().getSimpleName());
    }

    /**
     * Zeroes every Source row of a station-by-class metric, in place.
     *
     * A Source holds no jobs and occupies no server, so its queue length and
     * utilization are zero BY DISCIPLINE, not by sign. Applied at the single
     * sink for SolverResult so a caller reading result.QN directly sees what
     * the average table shows. Individual solvers may leave arbitrary values in
     * that row (e.g. Q=Inf), which the table layer would suppress only
     * incidentally, via a threshold on RESPONSE TIME. Twin of MATLAB
     * NetworkSolver.zeroSourceMetrics.
     *
     * @param M station-by-class metric, possibly null or empty
     * @return the same matrix, with Source rows set to zero
     */
    private Matrix zeroSourceMetrics(Matrix M) {
        if (M == null || M.isEmpty()) {
            return M;
        }
        NetworkStruct sn = model.getStruct();
        if (sn == null || sn.nodetype == null || sn.nodeToStation == null) {
            return M;
        }
        for (int i = 0; i < sn.nnodes; i++) {
            if (sn.nodetype.get(i) != NodeType.Source) {
                continue;
            }
            int ist = (int) sn.nodeToStation.get(i);
            if (ist < 0 || ist >= M.getNumRows()) {
                continue;
            }
            for (int r = 0; r < M.getNumCols(); r++) {
                M.set(ist, r, 0.0);
            }
        }
        return M;
    }

    /**
     * Stores computed average metrics at steady-state in the solver result.
     *
     * @param Q       queue length matrix [stations x classes]
     * @param U       utilization matrix [stations x classes]
     * @param R       response time matrix [stations x classes]
     * @param T       throughput matrix [stations x classes]
     * @param A       arrival rate matrix [stations x classes]
     * @param W       residence time matrix [stations x classes]
     * @param C       system response time vector [chains]
     * @param X       system throughput vector [chains]
     * @param runtime computation time in seconds
     * @param method  solution algorithm used
     * @param iter    number of iterations performed
     */
    public void setAvgResults(Matrix Q, Matrix U, Matrix R, Matrix T, Matrix A, Matrix W, Matrix C, Matrix X,
                              double runtime, String method, int iter) {
        storeAvgResults(Q, U, R, T, A, W, C, X, runtime, method, iter);
        printAvgBanner(iter);
    }

    /**
     * Stores the steady-state averages exactly as {@link #setAvgResults} does, without printing the completion banner:
     * for an intermediate store that the caller completes with a setAvgResults of its own, so one solve prints one line.
     */
    protected void storeAvgResults(Matrix Q, Matrix U, Matrix R, Matrix T, Matrix A, Matrix W, Matrix C, Matrix X,
                                   double runtime, String method, int iter) {
        this.result.solver = this.getName();
        this.result.QN = zeroSourceMetrics(Q.copy());
        this.result.UN = zeroSourceMetrics(U.copy());
        this.result.RN = R.copy();
        this.result.TN = T.copy();
        this.result.AN = A.copy();
        this.result.WN = W.copy();
        this.result.CN = C.copy();
        this.result.XN = X.copy();
        this.result.runtime = runtime;
        this.result.method = method;
        // Store the iteration count on SolverResult.iter, as MATLAB does in
        // result.Avg.iter, so API callers can read it and not only see it printed:
        // it is what distinguishes a converged AMVA solve from one that exhausted
        // options.iter_max.
        this.result.iter = iter;
        // A Join row's loss is NOT ArvR - Tput: the two rates are in sibling and in
        // parent units. Derive the sibling-drop rate for any solver that did not
        // measure one on its own sample path. See SnJoinDroprate and
        // getAvgLossTable.
        if (this.result.DropRateJoin == null && this.model != null) {
            NetworkStruct snd = this.model.getStruct(false);
            if (snd != null && snd.fj != null && snd.fj.getNumRows() > 0) {
                this.result.DropRateJoin = SnJoinDroprate.snJoinDroprate(snd, this.result.TN,
                        this.result.AN);
            }
        }
    }

    private void printAvgBanner(int iter) {
        // with the console on this line is held until after DONE
        if (this.options.verbose != VerboseLevel.SILENT) {
            if (iter <= 1) {
                jline.io.LineConsole.deferPrint(
                        "%s analysis [method: %s; type: %s; lang: %s; env: %s] completed in %fs.\n",
                        this.name.replaceFirst("^Solver", ""),   // solver name with prefix stripped
                        this.result.method,                      // algorithm/method
                        MethodType.of(this.name, this.result.method),   // accuracy and randomness
                        "java",                                  // language label
                        System.getProperty("java.version"),      // actual JVM version in use
                        this.result.runtime                      // elapsed time in seconds
                );
            } else {
                jline.io.LineConsole.deferPrint(
                        "%s analysis [method: %s; type: %s; lang: %s; env: %s] completed in %fs. Iterations: %d.\n",
                        this.name.replaceFirst("^Solver", ""),   // solver name with prefix stripped
                        this.result.method,                      // algorithm/method
                        MethodType.of(this.name, this.result.method),   // accuracy and randomness
                        "java",                                  // language label
                        System.getProperty("java.version"),      // actual JVM version in use
                        this.result.runtime,                     // elapsed time in seconds
                        iter                                     // iteration count
                );
            }
            System.out.flush();
        }
    }

    /**
     * Stores distribution metrics at steady-state.
     *
     * @param RD      distribution data [stations x classes] containing CDFs
     * @param runtime computation time for distribution analysis
     */
    protected final void setDistribResults(Matrix RD, double runtime) {
        this.result.solver = this.getName();
        //this.result.RD = RD.copy();
        this.result.runtime = runtime;
    }

    /**
     * Sets the language for solver execution.
     * Configures the solver to use either MATLAB or Java backend.
     */
    protected void setLang() {
        // Java implementation always uses Java backend
        // Provided for consistency with the MATLAB interface
    }

    /**
     * Stores computed transient average metrics.
     *
     * @param Qt       transient queue length matrices [time][stations x classes]
     * @param Ut       transient utilization matrices [time][stations x classes]
     * @param Rt       transient response time matrices [time][stations x classes]
     * @param Tt       transient throughput matrices [time][stations x classes]
     * @param Ct       transient system response time matrices [time][chains]
     * @param Xt       transient system throughput matrices [time][chains]
     * @param runtimet computation time for transient analysis
     */
    public void setTranAvgResults(Matrix[][] Qt, Matrix[][] Ut, Matrix[][] Rt, Matrix[][] Tt, Matrix[][]
            Ct, Matrix[][] Xt, double runtimet) {
        this.result.solver = getName();
        this.result.method = getOptions().method;
        // NaN values in transient metrics are normal (e.g., throughput at time 0
        // when no jobs exist at a station), so store the arrays as-is
        this.result.QNt = Qt != null ? Qt.clone() : new Matrix[0][0];
        this.result.UNt = Ut != null ? Ut.clone() : new Matrix[0][0];
        this.result.RNt = Rt != null ? Rt.clone() : new Matrix[0][0];
        this.result.TNt = Tt != null ? Tt.clone() : new Matrix[0][0];
        this.result.CNt = Ct != null ? Ct.clone() : new Matrix[0][0];
        this.result.XNt = Xt != null ? Xt.clone() : new Matrix[0][0];
        this.result.runtime = runtimet;
    }

    /**
     * Stores transient probability distributions.
     *
     * @param t        time points vector
     * @param pi_t     transient probability distributions
     * @param SS       steady-state distribution
     * @param runtimet computation time for transient analysis
     */
    protected final void setTranProb(Matrix t, Matrix pi_t, Matrix SS, double runtimet) {
        this.result.solver = getName();
        this.result.method = getOptions().method;
        this.result.t = t.copy();
        this.result.pi_t = pi_t.copy();
        this.result.SS = SS.copy();
        this.result.runtime = runtimet;
    }

    // Stage table
    public Object stageTable() {
        return getStageTable();
    }

    // stageTable -> stageT aliases
    public Object stageT() {
        return stageTable();
    }

    public NetworkAvgTable getStageT() {
        return getStageTable();
    }

    public NetworkAvgTable getStageT(boolean keepDisabled) {
        return getStageTable(keepDisabled);
    }

    // Transient analysis
    public void tranAvg() {
        getTranAvg();
    }

    public DistributionResult tranCdfPassT() {
        return getTranCdfPassT();
    }

    public DistributionResult tranCdfPassT(AvgHandle R) {
        return getTranCdfPassT(R);
    }

    public DistributionResult tranCdfRespT() {
        return getTranCdfRespT();
    }

    public DistributionResult tranCdfRespT(AvgHandle R) {
        return getTranCdfRespT(R);
    }

    public SolverTranHandles tranHandles() {
        return getTranHandles();
    }

    /**
     * Whether any class at station {@code i} declares reneging, i.e. a waiting
     * job may abandon. Such a station has a bounded queue at every offered load,
     * so the saturation test in getAvg does not apply to it.
     *
     * @param sn the network struct
     * @param i  station index
     * @return true if some class at the station reneges
     */
    public static boolean hasReneging(NetworkStruct sn, int i) {
        if (sn.impatienceClass == null || sn.stations == null || i >= sn.stations.size()) {
            return false;
        }
        java.util.Map<JobClass, jline.lang.constant.ImpatienceType> m =
                sn.impatienceClass.get(sn.stations.get(i));
        if (m == null) {
            return false;
        }
        for (jline.lang.constant.ImpatienceType t : m.values()) {
            if (t == jline.lang.constant.ImpatienceType.RENEGING) {
                return true;
            }
        }
        return false;
    }

    /**
     * Whether station {@code i} has a buffer that bounds its queue: its own finite
     * capacity, a finite per-class capacity, or membership of a finite capacity
     * region. Such a station cannot be unstable no matter how heavily it is
     * offered, which is what the saturation guard in {@link #getAvg()} needs to
     * know before reporting an infinite queue length.
     */
    /**
     * A CLOSED CHAIN GETS NO CAPACITY AT A SATURATED STATION (chaos I21, I22;
     * decided 2026-11-29), as MATLAB {@code @NetworkSolver/getAvg.m}. The open
     * classes there already offer at least the whole server, so a closed job that
     * reaches it is never served: the chain's throughput, utilization and arrival
     * rate are 0 everywhere, its population sits at the saturated stations it
     * visits (split by visit ratio when there are several), and its response and
     * residence times are Inf there and 0 elsewhere. A chain carrying an open
     * class is left to the open rule. Matrices are updated in place; null or
     * empty ones are skipped.
     */
    static void saturateClosedChains(NetworkStruct sn, boolean[] satSt, Matrix QN, Matrix UN,
                                     Matrix RN, Matrix TN, Matrix AN, Matrix WN) {
        if (sn.visits == null || sn.chains == null) {
            return;
        }
        int M = satSt.length;
        for (int c = 0; c < sn.nchains; c++) {
            java.util.List<Integer> inchain = new java.util.ArrayList<Integer>();
            boolean open = false;
            double pop = 0.0;
            for (int r = 0; r < sn.chains.getNumCols(); r++) {
                if (sn.chains.get(c, r) > 0) {
                    inchain.add(r);
                    double nj = sn.njobs.get(r);
                    if (Double.isInfinite(nj)) {
                        open = true;
                    } else {
                        pop += nj;
                    }
                }
            }
            Matrix V = sn.visits.get(c);
            if (open || inchain.isEmpty() || V == null) {
                continue;
            }
            double[][] vsat = new double[M][inchain.size()];
            double vtot = 0.0;
            for (int i = 0; i < M; i++) {
                if (!satSt[i]) {
                    continue;
                }
                int isf = (int) sn.stationToStateful.get(i);
                for (int k = 0; k < inchain.size(); k++) {
                    vsat[i][k] = V.get(isf, inchain.get(k));
                    vtot += vsat[i][k];
                }
            }
            if (!(vtot > 0)) {
                continue;
            }
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < inchain.size(); k++) {
                    int r = inchain.get(k);
                    double t = vsat[i][k] > 0 ? Double.POSITIVE_INFINITY : 0.0;
                    if (TN != null && !TN.isEmpty()) TN.set(i, r, 0.0);
                    if (UN != null && !UN.isEmpty()) UN.set(i, r, 0.0);
                    if (AN != null && !AN.isEmpty()) AN.set(i, r, 0.0);
                    if (QN != null && !QN.isEmpty()) QN.set(i, r, pop * vsat[i][k] / vtot);
                    if (RN != null && !RN.isEmpty()) RN.set(i, r, t);
                    if (WN != null && !WN.isEmpty()) WN.set(i, r, t);
                }
            }
        }
    }

    public static boolean hasBoundedBuffer(NetworkStruct sn, int i) {
        if (sn == null) {
            return false;
        }
        if (sn.cap != null && i < sn.cap.length()) {
            double c = sn.cap.get(i);
            if (Double.isFinite(c) && c >= 0 && c < Integer.MAX_VALUE) {
                return true;
            }
        }
        // Only an OPEN class's classcap bounds the open queue: a closed class's
        // classcap is its chain population at every station, so counting it
        // skipped every mixed model (chaos I21).
        if (sn.classcap != null && i < sn.classcap.getNumRows()) {
            for (int r = 0; r < sn.classcap.getNumCols(); r++) {
                if (sn.njobs == null || r >= sn.njobs.length() || !Double.isInfinite(sn.njobs.get(r))) {
                    continue;
                }
                double c = sn.classcap.get(i, r);
                if (Double.isFinite(c) && c >= 0 && c < Integer.MAX_VALUE) {
                    return true;
                }
            }
        }
        if (sn.nregions > 0 && sn.regionmembers != null) {
            for (int f = 0; f < sn.regionmembers.size(); f++) {
                Matrix mm = sn.regionmembers.get(f);
                if (mm != null && i < mm.length() && mm.get(i) != 0) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Which solvers to point at when a finite capacity is refused. The two lists
     * differ, and naming the wrong one sends the user to a solver that also refuses.
     * <p>
     * An OPEN refused arrival is LOST, which SolverJMT reproduces (its queue
     * section carries the drop rule directly). A CLOSED one BLOCKS: LINE disables
     * the upstream departure and holds the job where it is, and no JMT drop
     * strategy expresses that -- "waiting queue" does not enforce the size at all
     * and "BAS blocking" completes the service before blocking, a different
     * queueing model. SolverJMT refuses the closed case by name (see
     * {@code SaveHandlers.jmtStationCapAssert} and BUG-81), so it must not be
     * advertised here for it.
     * </p>
     */
    private static String capacityFallbackAdvice(boolean isOpenClass) {
        return isOpenClass ? "Use SolverCTMC, SolverJMT or SolverLDES."
                           : "Use SolverCTMC, SolverSSA or SolverLDES.";
    }

    /**
     * Shared structural gate for finite station capacity (setCapacity) and
     * finite per-class buffers (setClassCap), used by the product-form solvers
     * (MVA, NC). A product-form solver has no representation of a finite
     * buffer, so without this gate it silently returns the UNCONSTRAINED
     * answer (e.g. QLen=4 instead of the M/M/1/2 value 0.8525). This mirrors
     * the MATLAB NetworkSolver.checkBindingCapacity and the
     * native-Python check in solvers/solver_mva/solver_mva.py.
     * <p>
     * THE TEST ITSELF IS {@code Network.findBindingCapacity}, one predicate with
     * two callers: this gate, which words the refusal, and
     * {@code Network.getUsedLangFeatures}, which marks the registry name
     * {@code FiniteCapacity} on the same answer, so a solver method that does not
     * declare the name is refused by the feature set on exactly the models this
     * gate refuses. The rules (node-level caps, not sn.cap/sn.classcap; only a
     * capacity that can BIND; open classes always bind; Cache models exempt) are
     * documented on the helper, which reads the class populations from the class
     * objects rather than from {@code sn}.
     *
     * @param model      - the network model
     * @param sn - unused; kept so that the call sites, which all pass the model's
     *             own struct, need not change
     * @param solverName - solver name used in the returned message
     * @return null if no capacity can bind, otherwise the reason naming the
     *         offending station
     */
    public static String bindingCapacityReason(Network model, NetworkStruct sn, String solverName) {
        Network.BindingCapacity binding = model.findBindingCapacity();
        if (!binding.binds) {
            return null;
        }
        if (binding.classIndex < 0) {
            return "Finite station capacity (setCapacity=" + (long) binding.cap + ") at station '"
                    + binding.station.getName() + "' is not supported by " + solverName
                    + ". " + capacityFallbackAdvice(binding.isOpen);
        }
        return "Finite per-class capacity (setClassCap=" + (long) binding.cap + " for class '"
                + binding.jobClass.getName() + "') at station '" + binding.station.getName()
                + "' is not supported by " + solverName
                + ". " + capacityFallbackAdvice(binding.isOpen);
    }

}
