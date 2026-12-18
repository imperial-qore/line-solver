/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 *
 * Integration note: Enhanced with changes from fyp25-yiran-generalized-blending.git
 * integrated from commit 83efd675f3c291737f199674f3e982427b0c0212 onwards.
 */

package jline.solvers.env;

import jline.io.LineUnsupportedException;
import jline.io.LineInputException;
import jline.io.ErrorId;
import jline.GlobalConstants;
import static jline.GlobalConstants.Inf;
import static jline.io.InputOutput.line_debug;
import static jline.io.InputOutput.line_warning;
import static jline.io.InputOutput.line_warning_always;

import jline.io.Ret;
import jline.lang.*;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.SolverType;
import jline.lang.nodes.StatefulNode;
import jline.lang.nodes.Station;
import jline.lang.nodes.ServiceStation;
import jline.lang.nodes.Source;
import jline.lang.processes.Markovian;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.solvers.*;
import jline.solvers.ctmc.CTMCResult;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.ldes.SolverLDES;
import jline.lang.Model;
import jline.lang.layered.LayeredNetwork;
import jline.solvers.Solver;
import jline.solvers.ln.SolverLN;
import jline.solvers.fluid.SolverFluid;
import jline.solvers.fluid.FluidResult;
import jline.lang.nodeparam.CacheNodeParam;
import jline.solvers.fluid.analyzers.FluidCacheTran;
import jline.solvers.fluid.analyzers.CacheTranResult;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixEntry;
import jline.util.matrix.MatrixCell;
import jline.util.Pair;
import jline.VerboseLevel;
import org.apache.commons.math3.analysis.interpolation.SplineInterpolator;
import org.apache.commons.math3.analysis.polynomials.PolynomialSplineFunction;
import org.apache.commons.math3.util.FastMath;

import java.text.NumberFormat;
import java.util.*;
import java.util.List;
import java.util.Set;
import java.util.HashSet;
import java.util.Comparator;
import java.util.Arrays;
import java.util.function.Function;

import static java.lang.Math.*;
import static jline.api.mam.Map_cdf.map_cdf;
import static jline.api.mam.Map_mean.map_mean;
import static jline.api.mam.Map_normalize.map_normalize;
import static jline.api.mam.Map_pie.map_pie;
import static jline.api.mc.Ctmc_makeinfgen.ctmc_makeinfgen;
import static jline.api.mc.Ctmc_solve.ctmc_solve;
import static jline.api.mc.Ctmc_kms.ctmc_kms;
import static jline.api.mc.Ctmc_takahashi.ctmc_takahashi;
import static jline.api.mc.Ctmc_multigrid.ctmc_multigrid;
import static jline.api.mc.Dtmc_solve.dtmc_solve;
import static jline.api.mam.Map_mean.map_mean;
import static jline.util.Utils.isInf;

import jline.lang.processes.Exp;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.mam.SolverMAM;
import jline.solvers.ctmc.ResultCTMC;
import jline.solvers.ctmc.handlers.Solver_ctmc;
import jline.solvers.ctmc.handlers.Ctmc_avg_from_pi;
import jline.solvers.mam.handlers.Solver_mam_ldqbd_statevec;
import jline.api.mc.Ctmc_timeaverage;
import jline.api.mc.Ctmc_solve_reducible;
import jline.util.Pair;

/**
 * ENV - Ensemble environment solver for models immersed in a random environment.
 */
public class SolverENV extends EnsembleSolver {

    // User-supplied representation of each stage transition
    private Environment envObj;
    // see _kb/06-solver-catalog.md (JAR-only implementation notes: stage-model/stage-solver adapters)
    private Model[] envModels;
    private Solver[] envSolvers;
    private NetworkStruct[] sn;
    private Environment.ResetQueueLengthsFunction[][] resetFromMarginal;
    private Environment.ResetEnvRatesFunction[][] resetEnvRates;
    private MatrixCell ServerNum;
    private MatrixCell SRates;
    private String stateDepMethod;
    private Matrix E0;
    private Matrix Eutil;
    private Matrix pi;
    private Function<Double, Double>[] sojournCdfs;
    private Function<Double, Double>[] sojournCdfsUtil;
    private Function<Double, Double>[][] transitionCdfs;
    private Matrix dtmcP;
    private Matrix holdTime;
    private long startTime;
    private int ref = 0;
    private boolean SMPMethod = false;
    private boolean compression = false;
    private Compression_result compressionResult;
    private int Ecompress;
    // The micro environment and its stage state, restored by init before compressing again
    private Object[] uncompressed;
    private List<Matrix[][]> UNtStages;
    private MatrixCell tStages;

    // ---- 'meancov' working data -------------------------------------------
    // The within-stage covariance each stage solver reported at the last
    // analyze(), on that stage's own time grid. Cached here rather than on the
    // per-iteration SolverResult because deepCopy carries the base fields only,
    // and because only one method ever asks for it.
    private Matrix[] stageQCovTimes;
    private Matrix[][] stageQCovSeries;
    // What finish() reports: the environment-wide queue-length covariance over
    // the (station,class) pairs, and its diagonal reshaped.
    private Matrix envQCov;
    private Matrix envQVar;

    // ---- State-vector analyzer (options.method='statevec') working data ----
    private boolean statevecMethod;
    // Mean-field coupling, discrete (CTMC) stages: the mean-preserving entry prior of each stage, built by
    // EnvStagePrior.dependentRounding. Null until the first handoff (MATLAB SolverENV.stagePrior).
    private EnvStagePrior[] stagePrior;
    private Matrix E0rate;            // raw env rate matrix (zero diagonal); cf. MATLAB self.E0
    private SvStage[] svStages;       // per-stage generator + backend metadata
    private Matrix[] piEnter;         // per-stage entry distribution
    private Matrix[] piEnterPrev;     // previous-iteration entry distribution
    private Matrix[][] piExitDest;    // per-stage per-destination exit distribution
    private Matrix[] piTimeAvg;       // per-stage sojourn-end distribution
    private Matrix occupation;        // method 'occupation': expected time in each stage (1 x E)
    private Matrix occupationWeight;  // method 'occupation': weight of each stage in getAvg (1 x E)

    /**
     * Gives every stage its own SolverOptions instance.
     *
     * SolverENV hands a stage its entry state by WRITING into that stage
     * solver's own options (options.config.init_qlen and, under 'meancov',
     * init_qcov; also timespan, init_sol and tranpoints). Solver's constructor
     * copies the options it is given, so a solver built normally already owns
     * its own -- but options is a public field, and assigning one shared
     * instance to every stage after construction
     *
     *     for (int e = 0; e &lt; E; e++) solvers[e].options = fluidOptions;
     *
     * is a natural-looking line that makes every stage alias ONE object. The
     * last stage's handoff then overwrites the others and all stages solve from
     * the same seed, silently: the run converges and reports plausible numbers
     * that ignore the environment's per-stage entry state entirely. MATLAB
     * copies its options by value and python copies again inside the stage
     * solver, so this is a JAR-only hazard. De-aliasing here makes the
     * per-stage handoff sound however the array was built.
     *
     * @param solvers the per-stage solvers, mutated in place
     */
    private static void silenceStages(Solver[] solvers, SolverOptions envOptions) {
        // a stage solver prints a completion line per transient solve, dozens per ENV run: keep them for DEBUG
        if (solvers == null || (envOptions != null && envOptions.verbose == VerboseLevel.DEBUG)) {
            return;
        }
        for (Solver s : solvers) {
            if (s != null && s.options != null) {
                s.options.verbose = VerboseLevel.SILENT;
            }
        }
    }

    private static void dealiasStageOptions(Solver[] solvers) {
        if (solvers == null) {
            return;
        }
        for (int e = 0; e < solvers.length; e++) {
            if (solvers[e] == null || solvers[e].options == null) {
                continue;
            }
            for (int f = 0; f < e; f++) {
                if (solvers[f] != null && solvers[f].options == solvers[e].options) {
                    solvers[e].options = solvers[e].options.copy();
                    break;
                }
            }
        }
    }

    /** Per-stage state-vector working data (CTMC or MAM/LDQBD backend). */
    private static final class SvStage {
        String backend;               // "ctmc" or "mam"
        Matrix Q;                     // per-stage generator
        // CTMC backend
        Matrix SS;
        Matrix SSaggr;
        double[][][] arvRates;
        double[][][] depRates;
        NetworkStruct snE;
        // MAM/LDQBD backend
        Solver_mam_ldqbd_statevec.Ld ld;
        int[] levelOf;
    }

    public SolverENV(Environment renv, Solver[] solvers) {
        super(renv, "SolverENV", new SolverOptions(SolverType.ENV));
        this.envObj = renv;
        this.envModels = renv.getStageModels();
        dealiasStageOptions(solvers);
        silenceStages(solvers, this.options);
        this.envSolvers = solvers;
        int E = getNumberOfModels();
        this.sn = new NetworkStruct[E];
        this.resetFromMarginal = new Environment.ResetQueueLengthsFunction[E][E];
        this.resetEnvRates = new Environment.ResetEnvRatesFunction[E][E];
        this.result = new SolverResult();
        line_debug(options.verbose, String.format("ENV solver starting: %d stages", E));

        for (int e = 0; e < E; e++) {
            this.sn[e] = envStructOf(this.envModels[e]);
             if (!solverSupportsStage(envSolvers[e], envModels[e])) {
               throw new LineUnsupportedException(ErrorId.unsupported("Structure"), "Model is not supported by the solver.");
             }
            System.arraycopy(renv.resetQLFun[e], 0, resetFromMarginal[e], 0, E);
            System.arraycopy(renv.resetEnvRatesFun[e], 0, resetEnvRates[e], 0, E);
        }

        // Auto-detect state-dependent environment
        boolean hasStateDependentRates = false;
        for (int e = 0; e < E && !hasStateDependentRates; e++) {
            for (int h = 0; h < E; h++) {
                if (resetEnvRates[e][h] != null) {
                    // Non-null resetEnvRates indicates state-dependent transitions
                    hasStateDependentRates = true;
                    break;
                }
            }
        }

        if (hasStateDependentRates) {
            this.stateDepMethod = "statedep";
            line_debug(options.verbose, "ENV: auto-detected state-dependent environment rates");
        }

        // Validate incompatible method combinations
        if (this.SMPMethod && "statedep".equalsIgnoreCase(this.stateDepMethod)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"),
                "SMP method (method='smp') is incompatible with state-dependent environments.\n" +
                "SMP method computes environment probabilities once at initialization,\n" +
                "but state-dependent environments modify transition rates during iterations.\n" +
                "Please use either method='smp' OR state-dependent rates, but not both.");
        }

        refuseMethod();
    }

    public SolverENV(Environment renv, Solver[] solvers, SolverOptions options) {
        super(renv, "SolverENV", options);

        // Enable SMP method if specified in options
        if (options != null && options.method != null && options.method.equalsIgnoreCase("smp")) {
            this.SMPMethod = true;
            if (options.verbose == VerboseLevel.DEBUG) {
                System.out.println("ENV solver: SMP method enabled via options.method='smp'");
            }
        }

        this.envObj = renv;
        this.envModels = renv.getStageModels();
        dealiasStageOptions(solvers);
        silenceStages(solvers, this.options);
        this.envSolvers = solvers;
        int E = getNumberOfModels();
        this.sn = new NetworkStruct[E];
        this.resetFromMarginal = new Environment.ResetQueueLengthsFunction[E][E];
        this.resetEnvRates = new Environment.ResetEnvRatesFunction[E][E];
        this.result = new SolverResult();

        for (int e = 0; e < E; e++) {
            this.sn[e] = envStructOf(this.envModels[e]);
             if (!solverSupportsStage(envSolvers[e], envModels[e])) {
               throw new LineUnsupportedException(ErrorId.unsupported("Structure"), "Model is not supported by the solver.");
             }
            System.arraycopy(renv.resetQLFun[e], 0, resetFromMarginal[e], 0, E);
            System.arraycopy(renv.resetEnvRatesFun[e], 0, resetEnvRates[e], 0, E);
        }

        // Auto-detect state-dependent environment
        boolean hasStateDependentRates = false;
        for (int e = 0; e < E && !hasStateDependentRates; e++) {
            for (int h = 0; h < E; h++) {
                if (resetEnvRates[e][h] != null) {
                    // Non-null resetEnvRates indicates state-dependent transitions
                    hasStateDependentRates = true;
                    break;
                }
            }
        }

        if (hasStateDependentRates) {
            this.stateDepMethod = "statedep";
            if (options != null && options.verbose == VerboseLevel.DEBUG) {
                System.out.println("ENV solver: Auto-detected state-dependent environment rates");
            }
        }

        // Validate incompatible method combinations
        if (this.SMPMethod && "statedep".equalsIgnoreCase(this.stateDepMethod)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"),
                "SMP method (method='smp') is incompatible with state-dependent environments.\n" +
                "SMP method computes environment probabilities once at initialization,\n" +
                "but state-dependent environments modify transition rates during iterations.\n" +
                "Please use either method='smp' OR state-dependent rates, but not both.");
        }

        refuseMethod();
    }

    public static FeatureSet getFeatureSet() {
        FeatureSet featSupported = new FeatureSet();
        featSupported.setTrue(
                new String[]{
                        // Nodes
                        "ClassSwitch",
                        "Delay",
                        "DelayStation",
                        "Queue",
                        "Sink",
                        "JobSink",
                        "Source",
                        // Distributions
                        "Coxian",
                        "Cox2",
                        "Erlang",
                        "Exp",
                        "HyperExp",
                        // Sections
                        "StatelessClassSwitcher",
                        "InfiniteServer",
                        "SharedServer",
                        "Buffer",
                        "Dispatcher",
                        "Server",
                        "RandomSource",
                        "ServiceTunnel",
                        // Scheduling strategies
                        "SchedStrategy_INF",
                        "SchedStrategy_PS",
                        "SchedStrategy_FCFS",
                        "RoutingStrategy_PROB",
                        "RoutingStrategy_RAND",
                        "RoutingStrategy_RROBIN",
                        // Customer Classes
                        "ClosedClass",
                        "OpenClass"
                });
        return featSupported;
    }

    @Override
    public boolean supports(Network model) {
        FeatureSet featUsed = model.getUsedLangFeatures();
        FeatureSet featSupported = SolverENV.getFeatureSet();
        return FeatureSet.supports(featSupported, featUsed);
    }

    public static SolverOptions defaultOptions() {
        return new SolverOptions(SolverType.ENV);
    }

    public void setStateDepMethod(String method) {
        if (method == null || method.isEmpty()) {
            throw new IllegalArgumentException("State-dependent method cannot be null or empty.");
        }
        this.stateDepMethod = method;
    }

    public void setSMPMethod(boolean SMPMethod) {
        this.SMPMethod = SMPMethod;
    }

    public void setCompression(boolean compression) {
        this.compression = compression;
    }

    /**
     * Refuses, by name, an environment the selected method cannot solve (MATLAB SolverENV.methodRefusal, rule 1).
     * Every method but 'smp' reads each stage's holding time as a (D0,D1) race of its transitions (holdTime[e] a MAP,
     * statevec's generator, the cache drift's phase process), which a Det, Gamma or Weibull arc, or a kernel arc, does
     * not have. 'smp' solves the semi-Markov environment from the arc CDFs (Environment.init, Smp_stage_quad), except
     * under the all-fluid cache fixed point, which integrates the holding time as a phase process.
     */
    private void refuseMethod() {
        int E = getNumberOfModels();
        if (options != null && "occupation".equalsIgnoreCase(options.method)) {
            refuseOccupation();
            return;
        }
        for (int e = 1; e < E; e++) {
            if (envModels[e] instanceof LayeredNetwork && envModels[0] instanceof LayeredNetwork
                    && ((LayeredNetwork) envModels[e]).getNumberOfStatefulNodes()
                    != ((LayeredNetwork) envModels[0]).getNumberOfStatefulNodes()) {
                String method = (options != null && options.method != null) ? options.method : "default";
                throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                        "Stages 1 and %d are layered networks whose layers differ (a zero-capacity element removes "
                                + "the layers only a trapped reference task reaches), and method '%s' couples the "
                                + "stages layer by layer. Use method 'occupation'.", e + 1, method));
            }
        }
        String envMethodCheck = (options != null && options.method != null)
                ? options.method.toLowerCase() : "default";
        boolean needsTransientStages = !("avg".equals(envMethodCheck)
                || "dec".equals(envMethodCheck)
                || "occupation".equals(envMethodCheck)
                || "statevec".equals(envMethodCheck));
        if (needsTransientStages) {
            for (int e = 0; e < E; e++) {
                if (envSolvers[e] instanceof NetworkSolver
                        && !(envModels[e] instanceof LayeredNetwork)
                        && !envSolvers[e].supportsTransientAnalysis()) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                            "SolverENV: the mean-field environment coupling integrates each stage over its "
                                    + "sojourn, so it needs transient averages from the stage solver, which %s "
                                    + "(stage %d) does not produce. Use a transient stage solver (e.g. SolverFluid "
                                    + "or SolverCTMC), or method='dec', 'avg' or 'occupation'.",
                            envSolvers[e].getClass().getSimpleName(), e + 1));
                }
            }
        }
        if (!this.SMPMethod) {
            String method = (options != null && options.method != null) ? options.method : "default";
            for (int e = 0; e < E; e++) {
                if (envObj.isKernelStage(e)) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                            "Stage %d has kernel transitions (addKernelTransition), which only method 'smp' of %s solves: "
                                    + "the other couplings read each stage's holding time as a Markovian (D0,D1) race of "
                                    + "its transitions.", e + 1, getName()));
                }
                for (int h = 0; h < E; h++) {
                    Distribution arc = envObj.env[e][h];
                    if (arc == null || arc instanceof jline.lang.processes.Disabled || arc instanceof Markovian) {
                        continue;
                    }
                    throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                            "The distribution of the environment transition from stage %d to %d is a %s, which is not "
                                    + "Markovian: method '%s' reads every arc as a (D0,D1) process to build the "
                                    + "holding-time laws. Use method 'smp', which solves the semi-Markov environment, or "
                                    + "fit the arc to a phase-type law, e.g. APH.fitMeanAndSCV.",
                            e + 1, h + 1, arc.getClass().getSimpleName(), method));
                }
            }
        } else if (envObj.isSemiMarkov() && sn[0] != null && sn[0].nodetype != null
                && sn[0].nodetype.contains(jline.lang.constant.NodeType.Cache)) {
            boolean allFluid = true;
            for (int e = 0; e < E; e++) {
                allFluid = allFluid && (envSolvers[e] instanceof SolverFluid);
            }
            if (allFluid) {
                throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                        "The mean-field cache fixed point integrates each stage's holding time as a phase process inside "
                                + "the cache drift, which a semi-Markov stage (a non-Markovian or kernel transition) does "
                                + "not have. Fit the transitions to phase-type laws, or use a non-fluid stage solver.");
            }
        }
    }

    /**
     * Evaluates the per-stage sojourn-time CDF Pr{S_e &lt;= t} for stage {@code e}: the holding-time law
     * Environment.init built, the MAP of a Markovian stage or the arc race or kernel mixture of a semi-Markov one.
     * Only available when the semi-Markov method (method='smp') has been used,
     * which is when the per-stage sojourn CDFs are computed.
     *
     * @param e the stage index (0-based)
     * @param t the time at which to evaluate the CDF
     * @return Pr{S_e &lt;= t}
     */
    public double computeSojournCdf(int e, double t) {
        if (sojournCdfs == null || sojournCdfs[e] == null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"),
                "Sojourn-time CDFs are only available with the semi-Markov method (options.method='smp').");
        }
        return sojournCdfs[e].apply(t);
    }

    // Convergence test at iteration it
    @Override
    protected boolean converged(int it) {

        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        int E;
        E = getNumberOfModels();

        boolean converged = true;
        if (it <= 1) {
            return false;
        }
        for (int k = 0; k < K; k++) {
            Matrix QEntry = new Matrix(M, E);
            Matrix QExit = new Matrix(M, E);
            for (int e = 0; e < E; e++) {
                SolverResult resPrev = results.get(it - 1).get(e);
                SolverResult resCurr = results.get(it).get(e);
                if (resPrev != null && resPrev.QN != null) {
                    QEntry.setColumn(e, resPrev.QN.getColumn(k));
                }
                if (resCurr != null && resCurr.QN != null) {
                    QExit.setColumn(e, resCurr.QN.getColumn(k));
                }
            }
            double tol = options.iter_tol;
            // Match MATLAB maxpe(): max(abs(1 - approx./exact)) for exact > 0
            double maxDiff = 0;
            for (int idx = 0; idx < QEntry.getNumElements(); idx++) {
                double exact = QEntry.get(idx);
                double approx = QExit.get(idx);
                if (exact > 0) {
                    double relDiff = Math.abs(1.0 - approx / exact);
                    maxDiff = Math.max(maxDiff, relDiff);
                }
            }
            if (Double.isNaN(maxDiff) || Double.isInfinite(maxDiff) || maxDiff >= tol) {
                converged = false;
            }
        }
        return converged;
    }

    @Override
    public int getNumberOfModels() {
        return envModels != null ? envModels.length : 0;
    }

    // see _kb/06-solver-catalog.md (JAR-only implementation notes: stage-model/stage-solver adapters)

    private NetworkStruct envStructOf(Model m) {
        if (m instanceof LayeredNetwork) return ((LayeredNetwork) m).getEnvStruct();
        return ((Network) m).getStruct(true);
    }

    private void initFromMarginalOf(Model m, Matrix qn) {
        if (m instanceof LayeredNetwork) ((LayeredNetwork) m).initFromMarginal(qn);
        else ((Network) m).initFromMarginal(qn);
    }

    private java.util.List<Station> stationsOf(Model m) {
        if (m instanceof LayeredNetwork) return ((LayeredNetwork) m).getStations();
        return ((Network) m).getStations();
    }

    private int nodesOf(Model m) {
        if (m instanceof LayeredNetwork) return ((LayeredNetwork) m).getNumberOfNodes();
        return ((Network) m).getNumberOfNodes();
    }

    private void solverTranAvgOf(Solver s) {
        if (s instanceof SolverLN) ((SolverLN) s).getTranAvg();
        else if (s instanceof NetworkSolver) ((NetworkSolver) s).getTranAvg();
    }

    /**
     * The stage's own STEADY-STATE tables, the exit value of any metric for
     * which its transient carries no trajectory.
     *
     * A METRIC WITH NO TRAJECTORY IS NOT A METRIC WORTH ZERO. A stage solver
     * reports a transient only for the quantities its integration actually
     * advances; what it leaves out it holds CONSTANT over the stage, so the
     * value at the exit instant is that constant whatever the sojourn was.
     * Seeding the exit tables with zeros instead and blending the zeros ZEROES
     * THE WHOLE ANSWER, e.g. on an open cache model: a Cache is a StatefulNode
     * and a Sink is no station, so the only station is the Source, whose
     * throughput neither the fluid nor the CTMC stage integrates.
     *
     * READ THE RESULT FIRST, THEN ASK WITHOUT A HORIZON. The transient solve in
     * analyze() may already have left the averages on the stage solver, and
     * when it has, this costs nothing. WHEN IT HAS NOT, THE TABLES MUST BE
     * ASKED FOR: reading result alone and stopping leaves this seed all zeros,
     * since `SolverFluid` run for a transient leaves `result.QN/UN/TN` null. It is
     * NOT results.get(it).get(e), whose QN/UN/TN analyze() deliberately
     * overwrites with the t=0 values the convergence test compares.
     */
    private Matrix[] stageSteady(int e, int M, int K) {
        Matrix[] out = new Matrix[]{new Matrix(M, K), new Matrix(M, K), new Matrix(M, K)};
        if (this.envSolvers == null || e >= this.envSolvers.length || this.envSolvers[e] == null) {
            return out;
        }
        SolverResult res = this.envSolvers[e].result;
        Matrix qa = (res == null) ? null : res.QN;
        Matrix ua = (res == null) ? null : res.UN;
        Matrix ta = (res == null) ? null : res.TN;
        if (ta == null || ta.isEmpty()) {
            Matrix[] asked = stageSteadyAsk(e, res);
            if (asked != null) {
                qa = asked[0];
                ua = asked[1];
                ta = asked[2];
            }
        }
        copyFiniteBlock(qa, out[0]);
        copyFiniteBlock(ua, out[1]);
        copyFiniteBlock(ta, out[2]);
        return out;
    }

    /**
     * The stage's steady tables asked for directly, WITH THE STAGE HORIZON PUT
     * ASIDE FOR THE DURATION.
     *
     * getAvg refuses a finite timespan by name ("use the getTranAvg method
     * instead"), and SolverENV leaves the stage horizon sitting on
     * options.timespan for the whole run, so asking blind raises every time and
     * the caller keeps the zeros it was trying to replace. The horizon is
     * restored afterwards, and so is the stage solver's untouched result: the
     * coupling is mid-iteration and post()/finish() still read the transient
     * that getAvg would otherwise have overwritten.
     *
     * ONLY A FLAT STAGE IS ASKED. getAvg answers in the (station, class) space
     * the coupling blends in only when the stage is a Network; SolverLN is an
     * EnsembleSolver whose getAvg is getEnsembleAvg, ONE ROW over the LQN's own
     * nodes (hosts, tasks, entries, activities), and pasting that into an
     * (M, K) aggregate reads LQN node k as class k. A layered stage needs no
     * seed anyway: every cell it owns is on-block and carries a trajectory.
     *
     * @param e    the stage index
     * @param keep the stage solver's result, put back before returning
     * @return {QN, UN, TN} as the stage solver reports them, or null
     */
    private Matrix[] stageSteadyAsk(int e, SolverResult keep) {
        if (!(this.envSolvers[e] instanceof NetworkSolver) || !(this.envModels[e] instanceof Network)) {
            return null;
        }
        NetworkSolver solver = (NetworkSolver) this.envSolvers[e];
        double[] tsSaved = solver.options.timespan;
        solver.options.timespan = new double[]{Inf, Inf};
        SolverResult asked;
        try {
            asked = solver.getAvg();
        } finally {
            solver.options.timespan = tsSaved;
            solver.result = keep;
        }
        if (asked == null) {
            return null;
        }
        return new Matrix[]{asked.QN, asked.UN, asked.TN};
    }

    /** The leading block of SRC into DST, every non-finite entry left at zero:
     *  a NaN is ABSENT, not a number, and must not enter the probEnv blend. */
    private static void copyFiniteBlock(Matrix src, Matrix dst) {
        if (src == null) return;
        int m = Math.min(dst.getNumRows(), src.getNumRows());
        int k = Math.min(dst.getNumCols(), src.getNumCols());
        for (int i = 0; i < m; i++) {
            for (int r = 0; r < k; r++) {
                double v = src.get(i, r);
                if (!Double.isNaN(v) && !Double.isInfinite(v)) dst.set(i, r, v);
            }
        }
    }

    private void solverAvgOf(Solver s) {
        if (s instanceof SolverLN) ((SolverLN) s).getEnsembleAvg();
        else if (s instanceof NetworkSolver) ((NetworkSolver) s).getAvg();
    }

    private boolean solverSupportsStage(Solver s, Model m) {
        // Flat stages use the existing feature check; LQN stages defer to the
        // per-layer support check inside SolverLN.getEnsembleAvg.
        if (s instanceof NetworkSolver && m instanceof Network) {
            return ((NetworkSolver) s).supports((Network) m);
        }
        return true;
    }

    @Override
    protected void init() {
        // the smp path reaches finish() through EnsembleSolver.iterate(), which never set the clock: it reported uptime
        startTime = System.nanoTime();
        if (uncompressed != null) {
            envObj = (Environment) uncompressed[0];
            envModels = (Model[]) uncompressed[1];
            envSolvers = (Solver[]) uncompressed[2];
            ensemble = (Network[]) uncompressed[3];
            solvers = (NetworkSolver[]) uncompressed[4];
            sn = (NetworkStruct[]) uncompressed[5];
            resetFromMarginal = (Environment.ResetQueueLengthsFunction[][]) uncompressed[6];
            resetEnvRates = (Environment.ResetEnvRatesFunction[][]) uncompressed[7];
            uncompressed = null;
        }
        envObj.init();
        stagePrior = new EnvStagePrior[getNumberOfModels()];
        compressionResult = null;
        if (compression) {
            if (envObj.isSemiMarkov()) {
                throw new LineUnsupportedException(ErrorId.unsupported("Structure"), "Compression aggregates the "
                        + "environment through its transition RATES, which a semi-Markov environment (a non-Markovian or "
                        + "kernel transition) does not have.");
            }
            applyCompression();
        }

        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        int E = getNumberOfModels();
        line_debug(options.verbose, String.format("ENV init: %d stages, %d stations, %d classes, SMPMethod=%b, stateDepMethod=%s",
            E, M, K, SMPMethod, stateDepMethod != null ? stateDepMethod : "none"));

        // see _kb/06-solver-catalog.md (JAR-only implementation notes: ODE MaxStep tuning for ENV convergence)
        for (int e = 0; e < E; e++) {
            if (Double.isInfinite(this.envSolvers[e].options.odesolvers.odemaxstep)) {
                double tEnd = this.envSolvers[e].options.timespan[1];
                if (!Double.isInfinite(tEnd) && tEnd > 0) {
                    this.envSolvers[e].options.setODEMaxStep(tEnd / 100.0);
                }
            }
        }

        // Initialize UNtStages and tStages before any analyze() calls
        UNtStages = new ArrayList<>();
        tStages = new MatrixCell(E);

        // Flat station x class tables, read only by the flat-network analyzers; skipped for LQN stages, whose
        // aggregate layer space can differ between stages (a zero-capacity stage drops layers), as MATLAB init does.
        ServerNum = new MatrixCell(K);
        SRates = new MatrixCell(K);
        for (int k = 0; k < K && !(envModels[0] instanceof LayeredNetwork); k++) {
            Matrix serverNumPerClass = new Matrix(M, E);
            Matrix ratesPerClass = new Matrix(M, E);
            for (int e = 0; e < E; e++) {
                for (int m = 0; m < M; m++) {
                    serverNumPerClass.set(m, e, sn[e].nservers.get(m, 0));
                    ratesPerClass.set(m, e, sn[e].rates.get(m, k));
                }
            }
            ServerNum.set(k, serverNumPerClass);
            SRates.set(k, ratesPerClass);
        }

        final Distribution[][] E1 = envObj.env;
        final Matrix ELocal = new Matrix(E, E);
        for (int i = 0; i < E; i++) {
            for (int j = 0; j < E; j++) {
                if (E1[i][j] != null && E1[i][j] instanceof Markovian) {
                    ELocal.set(i, j, ((Markovian) E1[i][j]).getRate());
                } else {
                    ELocal.set(i, j, 0.0);
                }
            }
        }
        Eutil = ctmc_makeinfgen(ELocal);
        E0 = new Matrix(Eutil);
        // see _kb/06-solver-catalog.md (JAR-only implementation notes: E0 vs E0rate distinction)
        this.E0rate = new Matrix(ELocal);
        this.pi = envObj.probEnv;

        // see _kb/06-solver-catalog.md (JAR-only implementation notes: embweight CTMC-generator gate)
        Matrix embweight = new Matrix(E, E);
        double[] piArray = pi.toArray1D();
        // An absorbing environment has no probEnv (Environment.init leaves it empty), and no entry weights either
        for (int e = 0; e < E && piArray.length == E; e++) {
            double sum = 0.0;
            for (int h = 0; h < E; h++) {
                if (h != e) {
                    sum += piArray[h] * E0.get(h, e);
                }
            }
            for (int k = 0; k < E; k++) {
                if (k == e) {
                    embweight.set(k, e, 0);
                } else {
                    embweight.set(k, e, piArray[k] * E0.get(k, e) / sum);
                }
            }
        }
        // Only overwrite probOrig for state-dependent methods. Under 'smp' the semi-Markov probOrig(h,e) =
        // pie(h) P(h,e) normalized over h is the one Environment.init computed; the CTMC entry rule above reads the
        // arc rates 1/E[arc] and is wrong for any arc that is not exponential.
        if ("statedep".equalsIgnoreCase(stateDepMethod) && !SMPMethod) {
            this.envObj.probOrig = embweight;
        }


        @SuppressWarnings("unchecked")
        Function<Double,Double>[][] transitionCdfs = (Function<Double,Double>[][]) new Function[E][E];
        this.transitionCdfs = transitionCdfs;
        // calculate transition CDFs
        for (int k = 0; k < E; k++) {
            final int kk = k;
            for (int h = 0; h < E; h++) {
                final int hh = h;
                this.transitionCdfs[k][h] = (Double t) -> {
                    Distribution dist = envObj.env[kk][hh];
                    if (dist == null || !(dist instanceof Markovian)) {
                        return 0.0;
                    }
                    Markovian m = (Markovian) dist;
                    double Fkh = m.evalCDF(t);
                    this.transitionCdfs[kk][hh] = m::evalCDF;
                    return Fkh;
                };
            }
        }

            @SuppressWarnings("unchecked")
            Function<Double,Double>[] sojournCdfs = (Function<Double,Double>[]) new Function[E];
            for (int k = 0; k < E; k++) {
                final int kk = k;
                final int finalE = E;
                if (envObj.isSemiMarkovStage(k)) {
                    // the semi-Markov holding-time law: the arc race, or the kernel mixture
                    sojournCdfs[k] = (Double t) -> envObj.holdTimeCdf(kk, new double[]{t})[0];
                    continue;
                }
                sojournCdfs[k] = (Double t) -> {
                    double surv = 1.0;
                    for (int i = 0; i < finalE; i++) {
                        if (i == kk) continue;
                        surv *= (1.0 - this.transitionCdfs[kk][i].apply(t));
                    }
                    return 1.0 - surv;
                };
            }
            this.sojournCdfs = sojournCdfs;
            @SuppressWarnings("unchecked")
            Function<Double,Double>[] sojournCdfsUtil = (Function<Double,Double>[]) new Function[E];
            this.sojournCdfsUtil = sojournCdfsUtil;
            System.arraycopy(sojournCdfs, 0, sojournCdfsUtil, 0, E);

        // SMPMethod: the semi-Markov stage probabilities, which Environment.init has already computed: the embedded jump
        // chain P(k,e) = CIF_ke(Inf) and the mean holding times, exactly from the MAP for a Markovian stage and by
        // Smp_stage_quad for a semi-Markov one. probEnv = pie(k) hold(k) normalized and probOrig(h,e) = pie(h) P(h,e)
        // normalized over h are the semi-Markov ones. Before 2026-10-19 this block recomputed P by its own quadrature
        // and rebuilt probOrig from the arc rates 1/E[arc] (the CTMC entry rule), wrong for any non-exponential arc.
        if (SMPMethod) {
            dtmcP = envObj.probEmb;
            this.holdTime = envObj.holdMean;
            this.pi = envObj.probEnv;
        }
        if (!statevecMethod) {
            warnNonSmpCompetingArcs();
        }
    }

    /**
     * The mean-field coupling without 'smp' averages a stage's exit over the holding-time CDF alone, whatever the
     * destination. That is exact when the competing transitions are exponential (the race leaves the exit time
     * independent of the winner) and biased otherwise. The numbers are kept (owner decision 2026-12-06) and the user
     * is pointed at setSMPMethod(true), whose exits are resolved by destination. The stages named are exactly those
     * destResolved resolves under 'smp'. MATLAB SolverENV.warnNonSmpCompetingArcs_.
     */
    private void warnNonSmpCompetingArcs() {
        if (SMPMethod) {
            return;
        }
        if (options != null && options.sojourn != null && options.sojourn.equalsIgnoreCase("deterministic")) {
            return; // every exit is read at d_e, by destination or not
        }
        StringBuilder stages = new StringBuilder();
        int E = envObj.probEmb.getNumRows();
        for (int e = 0; e < E; e++) {
            int succ = 0;
            for (int h = 0; h < envObj.probEmb.getNumCols(); h++) {
                if (envObj.probEmb.get(e, h) > 0) {
                    succ++;
                }
            }
            if (succ < 2) {
                continue;
            }
            boolean flag = envObj.isKernelStage(e);
            if (!flag) {
                for (Distribution arc : envObj.getStageArcs(e)) {
                    if (arc != null && !(arc instanceof Exp)) {
                        flag = true;
                        break;
                    }
                }
            }
            if (flag) {
                if (stages.length() > 0) {
                    stages.append(", ");
                }
                stages.append(e + 1);
            }
        }
        if (stages.length() > 0) {
            // unsuppressed: a correctness limitation is flagged for every model (InputOutput.line_warning_always)
            line_warning_always("SolverENV", "The mean-field coupling weights the exit of stage(s) %s by the holding-time "
                    + "distribution alone, which is exact only for competing exponential transitions; these stages "
                    + "have two or more destinations and a non-exponential transition. Call setSMPMethod(true) to "
                    + "weight each exit by its destination.", stages.toString());
        }
    }

    // Numerical integration for sojourn time using discrete time points
    private void getHoldTime(int E, MatrixCell tVectors) {
        Matrix holdTime = new Matrix(1, E);
        double epsilon = 1e-6;

        for (int k = 0; k < E; k++) {
            int kk = k;
            double[] tVec = tVectors.get(kk).toArray1D();
            Function<Double, Double> survFunc = t -> 1.0 - sojournCdfsUtil[kk].apply(t);

            double integral = 0.0;
            for (int i = 0; i < tVec.length - 1; i++) {
                double t1 = tVec[i];
                double t2 = tVec[i + 1];
                double mid = 0.5 * (t1 + t2);

                double survMid = survFunc.apply(mid);
                if (survMid < epsilon) break;

                double dt = t2 - t1;
                integral += survMid * dt;
            }

            holdTime.set(0, kk, integral);
        }
        this.holdTime = holdTime;
    }


    @Override
    protected void pre(int it) {

        int E = getNumberOfModels();

        if (it == 1) {
            for (int e = 0; e < E; e++) {
                if (!(envSolvers[e] instanceof SolverFluid) && !(envModels[e] instanceof LayeredNetwork)) {
                    roundStageState(e);
                }
                try {
                    if (isInf(this.envSolvers[e].options.timespan[1])) {
                        solverAvgOf(this.envSolvers[e]);
                    } else {
                        solverTranAvgOf(this.envSolvers[e]);
                    }
                    // Match MATLAB: extract last time point from transient for initial state
                    // MATLAB pre(): QN(i,k) = QNt{i,k}.metric(end)
                    SolverResult preResult = this.envSolvers[e].result;
                    int M = sn[0].nstations;
                    int K = sn[0].nclasses;
                    Matrix QN = new Matrix(M, K);
                    if (preResult.QNt != null) {
                        for (int i = 0; i < M; i++) {
                            for (int k = 0; k < K; k++) {
                                if (preResult.QNt[i] != null && preResult.QNt[i][k] != null) {
                                    int lastRow = preResult.QNt[i][k].getNumRows() - 1;
                                    QN.set(i, k, preResult.QNt[i][k].get(lastRow, 0));
                                }
                            }
                        }
                    } else if (preResult.QN != null) {
                        QN = preResult.QN;
                    }
                    if (!(envSolvers[e] instanceof SolverFluid) && !(envModels[e] instanceof LayeredNetwork)) {
                        roundMarginalForDiscreteSolver(QN, sn[0]);
                    }
                    initFromMarginalOf(this.envModels[e], QN);
                } catch (Exception ex) {
                    // Skip pre-initialization for stages where getAvg fails
                }
            }
        }
    }

    @Override
    protected void post(int it) {
        line_debug(options.verbose, String.format("ENV post: iteration %d", it));

        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        int E = getNumberOfModels();
        Matrix[][] QExit = new Matrix[E][E];
        Matrix[][] UExit = new Matrix[E][E];
        Matrix[][] TExit = new Matrix[E][E];
        Matrix[] QEntry = new Matrix[E]; // Average entry queue-length

        // see _kb/06-solver-catalog.md (JAR-only implementation notes: EXT/Source skip in QExit)
        boolean[] isExtStation = new boolean[M];
        {
            java.util.List<jline.lang.nodes.Station> stationList = stationsOf(envModels[0]);
            for (int i = 0; i < M; i++) {
                SchedStrategy s = sn[0].sched.get(stationList.get(i));
                isExtStation[i] = (s == SchedStrategy.EXT);
            }
        }

        for (int e = 0; e < E; e++) {
            // Skip stages where analysis failed (empty result)
            SolverResult resultE = results.get(it).get(e);
            // THE SEED IS THE STAGE'S OWN STEADY STATE, NEVER ZERO: see
            // stageSteady. Every cell the weighted average below does not reach
            // -- an EXT station, a metric with no trajectory, a stage that
            // produced no transient at all -- keeps the value the stage holds
            // constant over its sojourn, which IS its exit value.
            Matrix[] steady = stageSteady(e, M, K);
            if (resultE == null || resultE.t == null || resultE.QNt == null) {
                for (int h = 0; h < E; h++) {
                    QExit[e][h] = steady[0].copy();
                    UExit[e][h] = steady[1].copy();
                    TExit[e][h] = steady[2].copy();
                }
                continue;
            }
            // THE WEIGHT IS THE STAGE SOJOURN, NOT THE e -> h CLOCK: competing
            // exponentials leave the exit TIME independent of which destination
            // won, so the exit average does not depend on h -- h enters only
            // through the reset applied on the way in. Weighting by
            // `proc[e][h]` reads the transient over the mean of ONE risk rather
            // than of their minimum: a stage competing a 0.5 self arc with a 0.5
            // arc back has a mean of 2 per risk against the sojourn's 1.
            // COPIED because map_normalize rescales IN PLACE, and holdTime is
            // the environment's own, read again by every later iteration.
            // The weight lives on the sojourn scale, so the grid summed over
            // has to as well; see refineForCdf. The stage carries ONE grid
            // for every (i,r), so it is refined once here.
            boolean smpStage = envObj.isSemiMarkovStage(e);
            Matrix D0 = null;
            Matrix D1 = null;
            CdfGrid grid;
            if (smpStage) {
                grid = refineForCdf(resultE.t, envObj.holdTimeMean(e));
            } else {
                D0 = envObj.holdTime[e].get(0).copy();
                D1 = envObj.holdTime[e].get(1).copy();
                map_normalize(D0, D1);
                grid = refineForCdf(resultE.t, D0, D1);
            }
            // THE WEIGHT IS LOOP-INVARIANT, so it is built ONCE PER STAGE: it
            // reads D0, D1 and the grid, and not one of those depends on the
            // station, the class or the DESTINATION -- which is what the note
            // above says about the exit time. Do not move it into the (i, r) or
            // the (e, h) loop: refineForCdf always returns CdfGrid.NINTERP = 5000
            // instants and map_cdf runs one Fox-Glynn uniformization per instant,
            // so each extra rebuild of one answer costs 2 x 5000 of them.
            // stageExitCov and the transient twin below hoist to the stage too.
            Matrix wE = new Matrix(1, 1);
            if (smpStage) {
                wE = smpHoldWeights(e, grid.t);
            } else {
            Matrix cdf1 =
                    map_cdf(
                            D0, D1,
                            Matrix.extractRows(
                                    grid.t, 1, grid.t.getNumRows(), null));

            Matrix cdf2 =
                    map_cdf(
                            D0, D1,
                            Matrix.extractRows(
                                    grid.t,
                                    0,
                                    grid.t.getNumRows() - 1,
                                    null));

            Matrix cdfDiff = cdf1.sub(1, cdf2); // probability of leaving stage e to h, which is also \pi
            cdfDiff = cdfDiff.transpose();
            wE = Matrix.concatRows(wE, cdfDiff, null);
            }

            // A NaN weight left every (i, r) untouched when the guard stood
            // inside the loop, so skipping the loop outright is the same
            // result: the exit metrics keep the stage steady state seeded above.
            Matrix qE = steady[0].copy();
            Matrix uE = steady[1].copy();
            Matrix tE = steady[2].copy();
            if (!wE.hasNaN()) {
                double wSum = wE.elementSum();
                for (int i = 0; i < M; i++) {
                    if (isExtStation[i]) continue; // Skip Source stations (disabled in MATLAB)
                    for (int r = 0; r < K; r++) {
                        qE.set(
                                i,
                                r,
                                grid.on(resultE.QNt[i][r]).transpose().mult(wE, null).value()
                                        / wSum);
                        uE.set(
                                i,
                                r,
                                grid.on(resultE.UNt[i][r]).transpose().mult(wE, null).value()
                                        / wSum);
                        tE.set(
                                i,
                                r,
                                grid.on(resultE.TNt[i][r]).transpose().mult(wE, null).value()
                                        / wSum);
                    }
                }
            }
            // COPIED into each destination slot rather than shared: the entry
            // pass below hands QExit[h][e] to a reset map, and a reset is free
            // to write into the matrix it is given.
            for (int h = 0; h < E; h++) {
                QExit[e][h] = qE.copy();
                UExit[e][h] = uE.copy();
                TExit[e][h] = tE.copy();
            }
            if (destResolved(e)) {
                exitByDestination(e, resultE, grid, isExtStation, steady, QExit[e], UExit[e], TExit[e]);
            }
        }

        // 'meancov' carries a COVARIANCE beside the mean. Independent of the DESTINATION,
        // exactly as QExit is: the sojourn weight reads holdTime[e] alone, because competing
        // exponentials leave the exit time independent of where the switch goes.
        boolean meancov = isMeanCov();
        Matrix[] CExit = new Matrix[E];
        if (meancov) {
            for (int e = 0; e < E; e++) {
                CExit[e] = stageExitCov(it, e, M, K);
            }
        }

        for (int e = 0; e < E; e++) {
            // Skip stages where analysis failed (no valid results)
            SolverResult resultEForEntry = results.get(it).get(e);
            if (resultEForEntry == null || resultEForEntry.t == null || resultEForEntry.QNt == null) {
                continue;
            }
            QEntry[e] = new Matrix(M, K);
            Matrix sEntry = new Matrix(M * K, M * K); // second moment about zero
            double[] mEntry = new double[M * K];
            for (int h = 0; h < E; h++) {
                // Probability of coming from h to e \times resetFun(Qexit from h to e
                if (envObj.probOrig.get(h, e) > 0) {
                    Matrix mh = resetFromMarginal[h][e].reset(QExit[h][e]);
                    Matrix partialQEntry = new Matrix(0, 0);
                    mh.scaleEq(envObj.probOrig.get(h, e), partialQEntry);
                    QEntry[e] = QEntry[e].add(1, partialQEntry);
                    if (meancov) {
                        // The reset is an arbitrary map on the means, so the covariance
                        // crosses it by the delta method. Then the MIXTURE over origins is
                        // taken on the SECOND MOMENT, not on the covariances: a convex
                        // combination of the C_h alone drops the spread of the per-origin
                        // means, which is most of the variance when the stages differ.
                        double[][] rhe = resetJacobian(resetFromMarginal[h][e], QExit[h][e], M, K);
                        Matrix che = congruence(rhe, CExit[h], M * K);
                        double p = envObj.probOrig.get(h, e);
                        for (int a = 0; a < M * K; a++) {
                            double ma = mh.get(a % M, a / M);
                            mEntry[a] += p * ma;
                            for (int b = 0; b < M * K; b++) {
                                double mb = mh.get(b % M, b / M);
                                sEntry.set(a, b,
                                        sEntry.get(a, b) + p * (che.get(a, b) + ma * mb));
                            }
                        }
                    }
                }
            }
            Matrix cEntry = null;
            if (meancov) {
                cEntry = new Matrix(M * K, M * K);
                for (int a = 0; a < M * K; a++) {
                    for (int b = 0; b < M * K; b++) {
                        double v = sEntry.get(a, b) - mEntry[a] * mEntry[b];
                        double vt = sEntry.get(b, a) - mEntry[b] * mEntry[a];
                        cEntry.set(a, b, 0.5 * (v + vt)); // drop the rounding asymmetry
                    }
                }
            }

            // see _kb/06-solver-catalog.md (JAR-only implementation notes: QEntry normalization)
            NetworkStruct snRef = sn[0];
            for (int c = 0; c < snRef.nchains; c++) {
                double njobs_chain = 0;
                double state_chain = 0;
                java.util.List<Integer> chainClasses = new java.util.ArrayList<>();
                for (int k = 0; k < K; k++) {
                    if (snRef.chains.get(c, k) > 0) {
                        chainClasses.add(k);
                        njobs_chain += snRef.njobs.get(0, k);
                    }
                }
                if (Double.isInfinite(njobs_chain)) continue; // open chain
                for (int i = 0; i < M; i++) {
                    for (int k : chainClasses) {
                        state_chain += QEntry[e].get(i, k);
                    }
                }
                if (state_chain > 0 && Math.abs(state_chain - njobs_chain) > 1e-10) {
                    double scale = njobs_chain / state_chain;
                    for (int i = 0; i < M; i++) {
                        for (int k : chainClasses) {
                            QEntry[e].set(i, k, QEntry[e].get(i, k) * scale);
                        }
                    }
                }
            }

            Matrix qInit = QEntry[e];
            if (!(envSolvers[e] instanceof SolverFluid) && !(envModels[e] instanceof LayeredNetwork)) {
                // A discrete stage cannot start from a fractional marginal. It starts from the MEAN-PRESERVING
                // PRIOR over lattice states that dependent rounding builds from it (owner decision 2026-12-06), and
                // analyze() mixes the stage transient over that prior. Rounding to ONE state lost the mean, and its
                // tie-break picked a different fixed point in each codebase. The model is left at the prior's first
                // state (MATLAB solver_env_meanfield_analyzer post_).
                stagePrior[e] = EnvStagePrior.dependentRounding(QEntry[e], sn[0]);
                qInit = stagePrior[e].states.get(0);
            }
            envSolvers[e].reset();
            initFromMarginalOf(envModels[e], qInit);
            if (cEntry != null) {
                // The second half of the handoff. initFromMarginal carries the mean through
                // the MODEL; a covariance has no place on a model object, so it is handed to
                // the stage SOLVER, in the same (station,class) index space, together with the
                // mean it belongs to. init_qlen is not redundant with initFromMarginal: the
                // 'kp' method has its own state layout and deliberately does not read
                // options.init_sol, so without it a 'kp' stage would restart empty every
                // iteration.
                if (envSolvers[e].options.config != null) {
                    envSolvers[e].options.config.init_qlen = new Matrix(qInit);
                    envSolvers[e].options.config.init_qcov = cEntry;
                }
            }
        }

        // Update transition rates between stages if State Dependent
        // Auto-detected or manually specified via options.method='statedep'
        if ("statedep".equalsIgnoreCase(stateDepMethod) || Objects.equals(options.method, "statedep")) {
            line_debug(options.verbose, "ENV post: updating state-dependent transition rates");
            boolean anyRateUpdated = false;
            for (int e = 0; e < E; e++) {
                for (int h = 0; h < E; h++) {
                    if (envObj.env[e][h] != null && envObj.env[e][h] instanceof Markovian) {
                        // If not defined, rates are left unchanged
                        if (resetEnvRates[e][h] != null) {
                            envObj.env[e][h] =
                                    resetEnvRates[e][h].reset(
                                            (Markovian) envObj.env[e][h], QExit[e][h], UExit[e][h], TExit[e][h]);
                            anyRateUpdated = true;
                        }
                    }
                }
            }
            // see _kb/06-solver-catalog.md (JAR-only implementation notes: conditional re-init on resetEnvRates callbacks)
            if (anyRateUpdated) {
                envObj.init();
            }
        }
    }

    /**
     * Trapezoid weights of the survival 1 - F(t) of stage e's holding time on the column of instants t. finish()
     * REPORTS each stage by the time average of its transient over the sojourn, int m(t)(1 - F(t))dt / E[H]
     * (renewal reward), because probEnv, which blends the stages, is the fraction of TIME spent in each. The exit
     * value int m dF that post() hands on equals it only for an exponential holding time: on renv3, whose middle
     * stage holds for an Erlang(2), reporting the exit values put the Delay throughput at 2.715 against the Queue's
     * 2.75 in a closed cycle. Mirrors MATLAB sojournAvgWeights_.
     */
    private Matrix sojournAvgWeights(int e, Matrix t) {
        double[] tv = CdfGrid.vectorValues(t);
        double[] F = envObj.holdTimeCdf(e, tv);
        Matrix w = Matrix.dense(tv.length, 1);
        for (int j = 1; j < tv.length; j++) {
            double h = 0.5 * (tv[j] - tv[j - 1]);
            w.set(j - 1, 0, w.get(j - 1, 0) + h * (1.0 - F[j - 1]));
            w.set(j, 0, w.get(j, 0) + h * (1.0 - F[j]));
        }
        return w;
    }

    /**
     * The sojourn weights [0, F(t_2)-F(t_1), ...]' of semi-Markov stage e on the column of instants t, F its
     * holding-time CDF (Environment.holdTimeCdf).
     */
    private Matrix smpHoldWeights(int e, Matrix t) {
        double[] tv = CdfGrid.vectorValues(t);
        double[] F = envObj.holdTimeCdf(e, tv);
        Matrix w = Matrix.dense(tv.length, 1);
        for (int j = 1; j < tv.length; j++) {
            w.set(j, 0, F[j] - F[j - 1]);
        }
        return w.toSparse();
    }

    /**
     * Whether stage e's exit has to be averaged per destination. Only under 'smp', and only where the exit time
     * depends on the destination: a stage with two or more successors whose transitions are not all competing
     * exponentials. With competing exponentials the race leaves the exit time independent of where the switch goes,
     * and the destination-free average is exact.
     */
    private boolean destResolved(int e) {
        if (!SMPMethod) {
            return false;
        }
        int succ = 0;
        for (int h = 0; h < envObj.probEmb.getNumCols(); h++) {
            if (envObj.probEmb.get(e, h) > 0) {
                succ++;
            }
        }
        if (succ < 2) {
            return false;
        }
        if (envObj.isKernelStage(e)) {
            return true;
        }
        for (Distribution arc : envObj.getStageArcs(e)) {
            if (arc != null && !(arc instanceof Exp)) {
                return true;
            }
        }
        return false;
    }

    /**
     * Exit metrics of stage e for each destination h, averaged over the cumulative incidence CIF_eh of Smp_stage_cif
     * rather than over the holding-time CDF: in a semi-Markov stage a switch to h happens at the times the e-&gt;h
     * transition wins, so the state it hands over is the transient read at those times. The weights of all
     * destinations add up to the holding-time weight, so the probEmb-mixture of these exits is the destination-free
     * average. A destination with no weight keeps the stage's steady state (MATLAB exitByDestination_).
     */
    private void exitByDestination(int e, SolverResult resE, CdfGrid grid, boolean[] isExtStation, Matrix[] steady,
                                   Matrix[] Qx, Matrix[] Ux, Matrix[] Tx) {
        int E = getNumberOfModels();
        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        Distribution[] arcs = envObj.getStageArcs(e);
        double[] probs = envObj.getStageKernelProbs(e);
        double[] tv = CdfGrid.vectorValues(grid.t);
        int nt = tv.length;
        if (nt < 2) {
            return;
        }
        double[][] C = jline.api.mc.Smp_stage_cif.smp_stage_cif(arcs, probs, tv).C;
        for (int h = 0; h < E; h++) {
            if (!(envObj.probEmb.get(e, h) > 0)) {
                continue;
            }
            Matrix w = Matrix.dense(nt, 1);
            double wSum = 0;
            boolean nan = false;
            for (int j = 1; j < nt; j++) {
                double v = C[h][j] - C[h][j - 1];
                nan = nan || Double.isNaN(v);
                w.set(j, 0, v);
                wSum += v;
            }
            Qx[h] = steady[0].copy();
            Ux[h] = steady[1].copy();
            Tx[h] = steady[2].copy();
            if (nan || !(wSum > 0)) {
                continue;
            }
            w = w.toSparse();
            for (int i = 0; i < M; i++) {
                if (isExtStation[i]) continue;
                for (int r = 0; r < K; r++) {
                    Qx[h].set(i, r, grid.on(resE.QNt[i][r]).transpose().mult(w, null).value() / wSum);
                    Ux[h].set(i, r, grid.on(resE.UNt[i][r]).transpose().mult(w, null).value() / wSum);
                    Tx[h].set(i, r, grid.on(resE.TNt[i][r]).transpose().mult(w, null).value() / wSum);
                }
            }
        }
    }

    /**
     * A stage model is shared by every solver built over the Environment, so a mean-field run (ENV over FLD) leaves the
     * fractional entry marginals it handed to initFromMarginal in the stages. A discrete stage solver then starts from a
     * state no integer chain contains and CTMC refuses it ("Initial state not contained in the state space"). The marginal
     * is rounded preserving the closed populations, as every later handoff already does (MATLAB roundStageState_).
     *
     * @param e stage index
     */
    private void roundStageState(int e) {
        Network stage = (Network) envModels[e];
        NetworkStruct snE = stage.getStruct(true);
        int M = snE.nstations;
        int K = snE.nclasses;
        Matrix Q0 = new Matrix(M, K);
        boolean fractional = false;
        for (int i = 0; i < M; i++) {
            int isf = (int) snE.stationToStateful.get(i);
            Matrix st = snE.state.get(snE.stateful.get(isf));
            if (st == null) {
                continue;
            }
            for (int j = 0; j < st.getNumElements(); j++) {
                if (Math.abs(st.get(j) - Math.rint(st.get(j))) > GlobalConstants.FineTol) {
                    fractional = true;
                }
            }
            Matrix nir = jline.lang.state.ToMarginal.toMarginal(snE, (int) snE.stationToNode.get(i), st,
                    null, null, null, null, null).nir;
            for (int k = 0; k < K; k++) {
                Q0.set(i, k, nir.get(0, k));
            }
        }
        if (fractional) {
            roundMarginalForDiscreteSolver(Q0, sn[e]);
            initFromMarginalOf(envModels[e], Q0);
            envSolvers[e].reset();
        }
    }

    /**
     * Round fractional queue lengths to integers using the largest remainder method,
     * preserving closed chain populations exactly. Modifies Q in-place.
     */
    private void roundMarginalForDiscreteSolver(Matrix Q, NetworkStruct snRef) {
        jline.lang.state.State.roundMarginalPreservingChains(Q, snRef);
    }

    /**
     * Whether this run carries a COVARIANCE beside the mean across a switch. One
     * predicate, read by analyze(), post() and finish(), so the three cannot drift.
     *
     * @return true for options.method "meancov" / "env.meancov"
     */
    private boolean isMeanCov() {
        String m = (options == null || options.method == null) ? "" : options.method.trim();
        return "meancov".equalsIgnoreCase(m) || "env.meancov".equalsIgnoreCase(m);
    }

    /**
     * Keep the WITHIN-STAGE covariance stage {@code e} just reported, on the grid it was
     * reported over.
     *
     * <p>Costs nothing beyond a reference: the fluid methods that integrate a covariance
     * produce it in the SAME run that produced the mean, so it is read off the result rather
     * than asked for again. A stage solver carrying a first moment only leaves the slot null
     * and the coupling then keeps the timing variance of the sojourn alone.</p>
     *
     * @param e stage index
     */
    private void cacheStageQCov(int e) {
        int E = getNumberOfModels();
        if (stageQCovSeries == null || stageQCovSeries.length != E) {
            stageQCovSeries = new Matrix[E][];
            stageQCovTimes = new Matrix[E];
        }
        stageQCovSeries[e] = null;
        stageQCovTimes[e] = null;
        if (!isMeanCov() || envSolvers[e] == null || !envSolvers[e].supportsTransientVariance()) {
            return;
        }
        if (!(envSolvers[e].result instanceof FluidResult)) {
            return;
        }
        FluidResult fr = (FluidResult) envSolvers[e].result;
        if (fr.QCovt == null || fr.t == null || fr.QCovt.length != fr.t.length()) {
            return;
        }
        stageQCovSeries[e] = fr.QCovt;
        stageQCovTimes[e] = new Matrix(fr.t);
    }

    /**
     * The covariance of the station-class queue lengths at the instant stage {@code e} is
     * left, by the law of total variance over the random sojourn T:
     *
     * <pre>
     *   Cov[Q(T)] = E_T[Cov(Q(t)|t)] + Cov_T[E(Q(t)|t)]
     *             = sum_n w_n (C(t_n) + m(t_n) m(t_n)')/sum(w) - m_exit m_exit'
     * </pre>
     *
     * <p>with the SAME weights the exit mean uses, so the two are consistent by construction.
     * C(t) is the within-stage covariance the stage solver integrated and is absent -- hence
     * zero -- for a stage solver carrying a first moment only; the timing term survives
     * regardless.</p>
     *
     * @param it iteration whose stage results are read
     * @param e  stage index
     * @param M  number of stations
     * @param K  number of classes
     * @return the (M*K)-by-(M*K) exit covariance, indexed {@code ir = r*M + i}
     */
    private Matrix stageExitCov(int it, int e, int M, int K) {
        int n = M * K;
        Matrix C = new Matrix(n, n);
        SolverResult resE = (it < 1 || it > results.size()) ? null : results.get(it).get(e);
        if (resE == null || resE.t == null || resE.QNt == null) {
            return C;
        }
        // ONE grid for the whole stage: the exit moment multiplies station-class means by one
        // another, so they must be read at the same instants. Same refinement the exit MEAN
        // uses, which is what makes the mean inside this sum equal the one post() reports.
        boolean smpStage = envObj.isSemiMarkovStage(e);
        Matrix D0 = null;
        Matrix D1 = null;
        CdfGrid grid;
        if (smpStage) {
            grid = refineForCdf(resE.t, envObj.holdTimeMean(e));
        } else {
            D0 = envObj.holdTime[e].get(0).copy();
            D1 = envObj.holdTime[e].get(1).copy();
            map_normalize(D0, D1);
            grid = refineForCdf(resE.t, D0, D1);
        }
        int nt = grid.t.getNumRows();
        if (nt < 2) {
            return C;
        }
        Matrix cdfDiff;
        if (smpStage) {
            cdfDiff = Matrix.extractRows(smpHoldWeights(e, grid.t), 1, nt, null);
        } else {
            Matrix tLater = Matrix.extractRows(grid.t, 1, nt, null);
            Matrix tEarlier = Matrix.extractRows(grid.t, 0, nt - 1, null);
            cdfDiff = map_cdf(D0, D1, tLater).sub(1, map_cdf(D0, D1, tEarlier)).transpose();
        }
        double[] w = new double[nt];
        double wSum = 0;
        for (int j = 0; j < nt - 1; j++) {
            double v = cdfDiff.get(j, 0);
            if (Double.isNaN(v)) {
                return C;
            }
            w[j + 1] = v;
            wSum += v;
        }
        if (!(wSum > 0)) {
            return C;
        }

        double[][] mtraj = new double[n][];
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < K; r++) {
                int ir = r * M + i;
                mtraj[ir] = new double[nt];
                if (resE.QNt[i] == null || resE.QNt[i][r] == null) {
                    continue;
                }
                // THE ARRAY FORM, because this consumer only reads the
                // series back point by point: wrapping it in a Matrix first
                // pays the CSC fill, and taking it apart again pays the
                // O(n^2) CSC walk CdfGrid.vectorValues exists to avoid.
                // valuesOn returns null exactly where on() returned the metric
                // unchanged, so the fallback is that same passthrough.
                double[] q = grid.valuesOn(resE.QNt[i][r]);
                if (q == null) {
                    q = CdfGrid.vectorValues(resE.QNt[i][r]);
                }
                if (q.length != nt) {
                    continue;
                }
                mtraj[ir] = q;
            }
        }

        double[] mexit = new double[n];
        for (int a = 0; a < n; a++) {
            double acc = 0;
            for (int k = 0; k < nt; k++) {
                acc += w[k] * mtraj[a][k];
            }
            mexit[a] = acc / wSum;
        }

        double[][] S = new double[n][n];
        for (int a = 0; a < n; a++) {
            for (int b = 0; b < n; b++) {
                double acc = 0;
                for (int k = 0; k < nt; k++) {
                    acc += w[k] * mtraj[a][k] * mtraj[b][k];
                }
                S[a][b] = acc / wSum;
            }
        }

        Matrix[] ctraj = interpCov(e, grid.t, n);
        if (ctraj != null) {
            for (int k = 0; k < nt; k++) {
                if (w[k] == 0 || ctraj[k] == null) {
                    continue;
                }
                for (int a = 0; a < n; a++) {
                    for (int b = 0; b < n; b++) {
                        S[a][b] += w[k] * ctraj[k].get(a, b) / wSum;
                    }
                }
            }
        }

        for (int a = 0; a < n; a++) {
            for (int b = 0; b < n; b++) {
                double v = S[a][b] - mexit[a] * mexit[b];
                double vt = S[b][a] - mexit[b] * mexit[a];
                C.set(a, b, 0.5 * (v + vt)); // drop the rounding asymmetry
            }
        }
        return C;
    }

    /**
     * Stage {@code e}'s cached covariance trajectory read at the instants {@code tq},
     * CLAMPED to its own grid rather than extrapolated: linear extrapolation of a covariance
     * can leave the positive semidefinite cone, while a convex combination of two members
     * stays inside it.
     *
     * @param e  stage index
     * @param tq instants to read at, increasing
     * @param n  expected dimension M*K
     * @return one matrix per instant, or null when the stage carries no covariance
     */
    private Matrix[] interpCov(int e, Matrix tq, int n) {
        if (stageQCovSeries == null || e >= stageQCovSeries.length
                || stageQCovSeries[e] == null || stageQCovTimes[e] == null) {
            return null;
        }
        Matrix[] raw = stageQCovSeries[e];
        Matrix tv = stageQCovTimes[e];
        int nv = tv.length();
        if (nv < 1 || raw.length != nv || raw[0] == null
                || raw[0].getNumRows() != n || raw[0].getNumCols() != n) {
            return null;
        }
        int nq = tq.getNumRows();
        Matrix[] out = new Matrix[nq];
        if (nv == 1) {
            for (int k = 0; k < nq; k++) {
                out[k] = raw[0];
            }
            return out;
        }
        int j = 0;
        for (int k = 0; k < nq; k++) {
            double t = tq.get(k, 0);
            if (t <= tv.get(0)) {
                out[k] = raw[0];
                continue;
            }
            if (t >= tv.get(nv - 1)) {
                out[k] = raw[nv - 1];
                continue;
            }
            while (j < nv - 2 && tv.get(j + 1) < t) {
                j++;
            }
            double x0 = tv.get(j);
            double x1 = tv.get(j + 1);
            double lam = (x1 > x0) ? (t - x0) / (x1 - x0) : 0.0;
            Matrix mix = new Matrix(n, n);
            for (int a = 0; a < n; a++) {
                for (int b = 0; b < n; b++) {
                    mix.set(a, b, (1 - lam) * raw[j].get(a, b) + lam * raw[j + 1].get(a, b));
                }
            }
            out[k] = mix;
        }
        return out;
    }

    /**
     * The Jacobian of a reset policy at the exit mean, so a covariance can cross the switch
     * as {@code R C R'}.
     *
     * <p>A reset policy is an arbitrary map on the (station x class) mean queue lengths, and
     * there is no general way to push a second moment through one. The delta method is the
     * first-order image, which is the order the whole mean-field coupling works to. The two
     * NAMED policies are linear and R is then EXACT: the identity for "keep", zero for
     * "clear". Linear indexing is column-major, {@code ir = r*M + i}, the same index space as
     * the covariance.</p>
     *
     * @param resetFun the reset policy
     * @param qExit    the exit mean it is evaluated at
     * @param M        number of stations
     * @param K        number of classes
     * @return the (M*K)-by-(M*K) Jacobian
     */
    private static double[][] resetJacobian(Environment.ResetQueueLengthsFunction resetFun,
                                            Matrix qExit, int M, int K) {
        int n = M * K;
        double[][] R = new double[n][n];
        Matrix base = resetFun.reset(qExit);
        if (base == null || base.length() != n) {
            return R;
        }
        double scale = 1;
        for (int a = 0; a < n; a++) {
            scale = Math.max(scale, Math.abs(qExit.get(a % M, a / M)));
        }
        double step = 1e-6 * scale;
        for (int j = 0; j < n; j++) {
            Matrix qp = new Matrix(qExit);
            qp.set(j % M, j / M, qp.get(j % M, j / M) + step);
            Matrix pert = resetFun.reset(qp);
            if (pert == null || pert.length() != n) {
                continue;
            }
            for (int a = 0; a < n; a++) {
                R[a][j] = (pert.get(a % M, a / M) - base.get(a % M, a / M)) / step;
            }
        }
        return R;
    }

    /**
     * The congruence {@code R C R'}, the image of a covariance under a linear map.
     *
     * @param R the map, n-by-n
     * @param C the covariance, n-by-n
     * @param n the dimension
     * @return R C R'
     */
    private static Matrix congruence(double[][] R, Matrix C, int n) {
        Matrix out = new Matrix(n, n);
        if (C == null) {
            return out;
        }
        double[][] RC = new double[n][n];
        for (int a = 0; a < n; a++) {
            for (int b = 0; b < n; b++) {
                double acc = 0;
                for (int c = 0; c < n; c++) {
                    acc += R[a][c] * C.get(c, b);
                }
                RC[a][b] = acc;
            }
        }
        for (int a = 0; a < n; a++) {
            for (int b = 0; b < n; b++) {
                double acc = 0;
                for (int c = 0; c < n; c++) {
                    acc += RC[a][c] * R[b][c];
                }
                out.set(a, b, acc);
            }
        }
        return out;
    }

    /**
     * The environment-wide queue-length covariance over the (station,class) pairs, available
     * after a "meancov" run.
     *
     * <p>The environment is a mixture over stages, so the second moment mixes and the mean is
     * subtracted once at the end: {@code QCov = sum_e p_e (C_e + m_e m_e') - m m'}. A convex
     * combination of the per-stage covariances alone would drop the spread of the per-stage
     * means, which is the part the environment contributes.</p>
     *
     * @return the (M*K)-by-(M*K) covariance, indexed {@code ir = r*M + i}
     */
    public Matrix getAvgQLenCov() {
        getEnsembleAvg();
        if (envQCov == null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getAvgQLenCov needs options.method='meancov'; the other "
                    + "ENV couplings carry a first moment only.");
        }
        return envQCov;
    }

    /**
     * The diagonal of {@link #getAvgQLenCov()}, reshaped to (stations x classes).
     *
     * @return the per-station-class queue-length variance
     */
    public Matrix getAvgQLenVar() {
        getAvgQLenCov();
        return envQVar;
    }

    @Override
    protected void finish() {
        line_debug(options.verbose, "ENV finish: computing CDF-weighted steady-state metrics");

        // Use last iteration — matching MATLAB SolverENV.finish()
        // CDF-weight transient trajectories using holdTime{e} (total sojourn time distribution)
        int it = results.size();
        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        int E = getNumberOfModels();

        Matrix[] QExit = new Matrix[E];
        Matrix[] UExit = new Matrix[E];
        Matrix[] TExit = new Matrix[E];

        for (int e = 0; e < E; e++) {
            // Seeded with the stage's own steady state, not with zeros; see
            // stageSteady for why a metric with no trajectory is not a zero.
            Matrix[] steady = stageSteady(e, M, K);
            QExit[e] = steady[0];
            UExit[e] = steady[1];
            TExit[e] = steady[2];

            SolverResult resE = results.get(it).get(e);
            if (resE == null || resE.QNt == null || resE.t == null) {
                continue;
            }

            // Get holdTime MAP for stage e: D0 = holdTime[e].get(0), D1 = holdTime[e].get(1)
            boolean smpStage = envObj.isSemiMarkovStage(e);
            Matrix D0 = null;
            Matrix D1 = null;
            CdfGrid grid;
            if (smpStage) {
                // the semi-Markov holding-time law (Environment.holdTimeCdf), on the same refinement
                grid = refineForCdf(resE.t, envObj.holdTimeMean(e));
            } else {
                D0 = envObj.holdTime[e].get(0);
                D1 = envObj.holdTime[e].get(1);
                map_normalize(D0, D1);
                // Same refinement as post(): the sum runs over the grid the weight
                // can see, not over the one the integrator chose for the horizon.
                grid = refineForCdf(resE.t, D0, D1);
            }

            // THE WEIGHT IS LOOP-INVARIANT, so it is built ONCE per stage: it
            // reads D0, D1 and the grid, and not one of those depends on the
            // station or the class. Built inside the (i, r) loop it evaluated
            // the sojourn CDF M*K times for one answer, and map_cdf writes
            // element by element into a sparse matrix whose insertion is linear
            // in the entries already there. Same hoist as post().
            int tR = grid.t.getNumRows();
            if (tR < 2) {
                continue;
            }

            // Compute CDF weights: w = [0, cdf(t2)-cdf(t1), cdf(t3)-cdf(t2), ...]
            // matching MATLAB: w{e} = [0, map_cdf(holdTime{e}, t(2:end)) - map_cdf(holdTime{e}, t(1:end-1))]'
            Matrix w;
            if (smpStage) {
                w = smpHoldWeights(e, grid.t);
            } else {
            Matrix tLater = Matrix.extractRows(grid.t, 1, tR, null);
            Matrix tEarlier = Matrix.extractRows(grid.t, 0, tR - 1, null);
            Matrix cdfLater = map_cdf(D0, D1, tLater);
            Matrix cdfEarlier = map_cdf(D0, D1, tEarlier);
            Matrix cdfDiff = cdfLater.sub(1, cdfEarlier);
            cdfDiff = cdfDiff.transpose();

            // Prepend 0 for t=0
            w = new Matrix(tR, 1);
            w.set(0, 0, 0.0);
            for (int j = 0; j < tR - 1; j++) {
                w.set(j + 1, 0, cdfDiff.get(j, 0));
            }
            }

            // A degenerate or NaN weight left every (i, r) untouched when the
            // guard stood inside the loop, so skipping the stage outright is the
            // same result: QExit/UExit/TExit keep the zeros allocated above.
            double wSum = w.elementSum();
            if (!(wSum > 0) || w.hasNaN()) {
                continue;
            }
            // The REPORTED stage value is the time average over the sojourn, not
            // the exit value post() hands on; see sojournAvgWeights.
            w = sojournAvgWeights(e, grid.t);
            wSum = w.elementSum();

            for (int i = 0; i < M; i++) {
                for (int r = 0; r < K; r++) {
                    if (resE.QNt[i] == null || resE.QNt[i][r] == null) {
                        continue;
                    }
                    // QExit{e}(i,r) = QNt' * w / sum(w)
                    QExit[e].set(i, r, grid.on(resE.QNt[i][r]).transpose().mult(w, null).value() / wSum);

                    if (resE.UNt != null && resE.UNt[i] != null && resE.UNt[i][r] != null) {
                        UExit[e].set(i, r, grid.on(resE.UNt[i][r]).transpose().mult(w, null).value() / wSum);
                    }
                    if (resE.TNt != null && resE.TNt[i] != null && resE.TNt[i][r] != null) {
                        TExit[e].set(i, r, grid.on(resE.TNt[i][r]).transpose().mult(w, null).value() / wSum);
                    }
                }
            }
        }

        // Aggregate: Qval = sum_e probEnv(e) * QExit{e}
        this.result.QN = new Matrix(M, K);
        this.result.UN = new Matrix(M, K);
        this.result.TN = new Matrix(M, K);

        for (int e = 0; e < E; e++) {
            double p = envObj.probEnv.get(0, e);
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    this.result.QN.set(i, k, this.result.QN.get(i, k) + QExit[e].get(i, k) * p);
                    this.result.UN.set(i, k, this.result.UN.get(i, k) + UExit[e].get(i, k) * p);
                    this.result.TN.set(i, k, this.result.TN.get(i, k) + TExit[e].get(i, k) * p);
                }
            }
        }

        this.result.XN = new Matrix(1, K);
        for (int k = 0; k < K; k++) {
            this.result.XN.set(0, k, this.result.TN.get(ref, k));
        }

        // 'meancov' also REPORTS the second moment, mixed over the stages by the same law
        // of total variance the handoff uses. The term sum_e p_e (m_e - m)(m_e - m)' is what
        // the environment itself contributes: two stages with identical within-stage variance
        // but different means still leave the queue length varying, and averaging the
        // per-stage covariances alone would report none of it.
        if (isMeanCov()) {
            int n = M * K;
            double[] mval = new double[n];
            double[][] Sval = new double[n][n];
            for (int e = 0; e < E; e++) {
                double p = envObj.probEnv.get(0, e);
                if (!(p > 0)) {
                    continue;
                }
                Matrix Ce = stageExitCov(it, e, M, K);
                for (int a = 0; a < n; a++) {
                    double ma = QExit[e].get(a % M, a / M);
                    mval[a] += p * ma;
                    for (int b = 0; b < n; b++) {
                        Sval[a][b] += p * (Ce.get(a, b) + ma * QExit[e].get(b % M, b / M));
                    }
                }
            }
            envQCov = new Matrix(n, n);
            envQVar = new Matrix(M, K);
            for (int a = 0; a < n; a++) {
                for (int b = 0; b < n; b++) {
                    double v = Sval[a][b] - mval[a] * mval[b];
                    double vt = Sval[b][a] - mval[b] * mval[a];
                    envQCov.set(a, b, 0.5 * (v + vt));
                }
                envQVar.set(a % M, a / M, Math.max(envQCov.get(a, a), 0));
            }
        }

        // Cache-hit aggregation across the environment for fluid inner solvers.
        aggregateCacheMeanfield();

        result.runtime = (System.nanoTime() - startTime) / 1000000000.0;
        if (options.verbose != VerboseLevel.SILENT) {
            // THE COMPLETION LINE NAMES THE SOLVER, in the shape every other JAR
            // solver uses (NetworkSolver's banner). The former wording named the
            // coupling ("blending completed in N iterations") and no solver at
            // all, so any reader that pairs a table with the solver its banner
            // names -- the parity comparator among them -- saw an UNLABELLED
            // table and adopted it onto whatever golden key was left over. On
            // renv_basic that was the example's standalone per-stage MVA table,
            // i.e. the coupled answer scored against a single stage's.
            jline.io.LineConsole.deferPrint(
                    "ENV analysis [method: %s; type: approximate, deterministic; lang: java; "
                            + "env: %s] completed in %fs. Iterations: %d.\n",
                    (options.method == null || options.method.isEmpty()) ? "default" : options.method,
                    System.getProperty("java.version"), result.runtime, it);
            System.out.flush();
        }
    }

    /**
     * Cache-hit aggregation for fluid inner solvers. Runs a self-contained
     * mean-field fixed point that carries each cache's mean occupancy across
     * environment switches (the cache analog of the queue-length handoff): each
     * stage is integrated over its sojourn from an entry occupancy that mixes
     * the exit occupancy of its predecessors by probOrig. At convergence the
     * per-class hit throughput is the probEnv-weighted, sojourn-averaged
     * arrival x hit-prob, and the reported hit ratio is hit/(hit+miss), written
     * onto the reference model's Cache nodes. No-op unless every stage uses a
     * fluid inner solver and the reference struct has a Cache node. Mirrors the
     * MATLAB aggregateCacheMeanfield_.
     */
    private void aggregateCacheMeanfield() {
        int E = getNumberOfModels();
        List<Integer> caches = new ArrayList<Integer>();
        for (int i = 0; i < sn[0].nodetype.size(); i++) {
            if (sn[0].nodetype.get(i) == jline.lang.constant.NodeType.Cache) {
                caches.add(i);
            }
        }
        if (caches.isEmpty()) {
            return;
        }
        // Only fluid stages expose the RMF cache transient this fixed point
        // integrates. Any other stage solver still reports its own cache ratios,
        // so blend THOSE rather than reporting nothing: a silent return leaves
        // the caller with no hit ratio and no reason why.
        boolean allFluid = true;
        for (int e = 0; e < E; e++) {
            if (!(envSolvers[e] instanceof SolverFluid)) {
                allFluid = false;
                break;
            }
        }
        if (!allFluid) {
            substituteCacheBlend(E, caches);
            return;
        }
        int ncaches = caches.size();
        int K = sn[0].nclasses;
        int nPoints = 200;

        // Finite integration window per stage (fall back to a few mean holding
        // times when the inner solver left the timespan open).
        double[] time = new double[E];
        for (int e = 0; e < E; e++) {
            double[] ts = envSolvers[e].options.timespan;
            if (ts != null && ts.length >= 2 && Double.isFinite(ts[1]) && ts[1] > 0) {
                time[e] = ts[1];
            } else {
                time[e] = 20.0 * envObj.holdTimeMean(e);
            }
        }

        // Fixed point over per-stage entry occupancy. The sojourn average
        // int x dF(t/Lam) / int dF(t/Lam) of each stage is integrated WITH the
        // drift (RMF per-request time mapped to real time by the cache's
        // request rate Lam), so it does not depend on the nPoints output grid.
        double[][][] entryOcc = new double[E][ncaches][];
        CacheTranResult[] res = new CacheTranResult[E];
        int maxSweep = Math.max(1, options.iter_max);
        double tol = options.iter_tol;
        double[] prevFlat = null;
        for (int sweep = 0; sweep < maxSweep; sweep++) {
            double[][][] exitOcc = new double[E][ncaches][];
            for (int e = 0; e < E; e++) {
                res[e] = FluidCacheTran.tran(sn[e], time[e], nPoints, entryOcc[e],
                        envObj.holdTime[e].get(0), envObj.holdTime[e].get(1));
                for (int c = 0; c < ncaches; c++) {
                    jline.api.cache.CacheSojourn.Result sj = res[e].sojourn[c];
                    exitOcc[e][c] = (sj == null || !(sj.wtot > 0)) ? null : sj.xbar;
                }
            }
            double[][][] newEntry = new double[E][ncaches][];
            for (int e = 0; e < E; e++) {
                for (int c = 0; c < ncaches; c++) {
                    double[] acc = null;
                    for (int hh = 0; hh < E; hh++) {
                        double po = envObj.probOrig.get(hh, e);
                        if (po > 0 && exitOcc[hh][c] != null) {
                            if (acc == null) {
                                acc = new double[exitOcc[hh][c].length];
                            }
                            for (int d = 0; d < acc.length; d++) {
                                acc[d] += po * exitOcc[hh][c][d];
                            }
                        }
                    }
                    newEntry[e][c] = acc;
                }
            }
            List<Double> flatList = new ArrayList<Double>();
            for (int e = 0; e < E; e++) {
                for (int c = 0; c < ncaches; c++) {
                    if (newEntry[e][c] != null) {
                        for (double v : newEntry[e][c]) {
                            flatList.add(v);
                        }
                    }
                }
            }
            double[] flat = new double[flatList.size()];
            for (int i = 0; i < flat.length; i++) {
                flat[i] = flatList.get(i);
            }
            entryOcc = newEntry;
            if (prevFlat != null && prevFlat.length == flat.length) {
                double mx = 0.0;
                for (int i = 0; i < flat.length; i++) {
                    mx = Math.max(mx, Math.abs(flat[i] - prevFlat[i]));
                }
                if (mx < tol) {
                    prevFlat = flat;
                    break;
                }
            }
            prevFlat = flat;
        }

        // Aggregate converged hit/miss throughputs and write onto the reference
        // model's cache nodes.
        Network refModel = (Network) envModels[0];
        for (int c = 0; c < ncaches; c++) {
            double[] hitT = new double[K];
            double[] missT = new double[K];
            double[][] hitLT = null;
            for (int e = 0; e < E; e++) {
                jline.api.cache.CacheSojourn.Result sj = res[e].sojourn[c];
                if (sj == null || !(sj.wtot > 0) || Double.isNaN(sj.wtot) || sj.xbar == null) {
                    continue;
                }
                double pe = envObj.probEnv.get(0, e);
                // Sojourn-averaged per-item, per-list occupancy of this stage,
                // the same average hbar takes, so the list rows sum to it.
                double[] xbar = sj.xbar;
                for (int k = 0; k < K; k++) {
                    double a = res[e].arate[c][k];
                    if (a <= 0) {
                        continue;
                    }
                    // hit/miss are affine in the occupancy, so their sojourn
                    // averages are those of xbar.
                    double hbar = res[e].sojournHit[c][k];
                    double mbar = res[e].sojournMiss[c][k];
                    hitT[k] += pe * a * hbar;
                    missT[k] += pe * a * mbar;
                    double[] hbl = hitByList(xbar,
                            (res[e].lambdaItem == null) ? null : res[e].lambdaItem[c], k);
                    if (hbl == null) {
                        continue;
                    }
                    if (hitLT == null) {
                        hitLT = new double[K][hbl.length];
                    }
                    for (int l = 0; l < hbl.length; l++) {
                        hitLT[k][l] += pe * a * hbl[l];
                    }
                }
            }
            Matrix hitVec = new Matrix(1, K);
            Matrix missVec = new Matrix(1, K);
            Matrix hitListMat = (hitLT == null) ? null : new Matrix(K, hitLT[0].length);
            for (int k = 0; k < K; k++) {
                double tot = hitT[k] + missT[k];
                if (tot > 0) {
                    hitVec.set(0, k, hitT[k] / tot);
                    missVec.set(0, k, missT[k] / tot);
                } else {
                    hitVec.set(0, k, Double.NaN);
                    missVec.set(0, k, Double.NaN);
                }
                if (hitListMat != null) {
                    for (int l = 0; l < hitLT[k].length; l++) {
                        hitListMat.set(k, l, tot > 0 ? hitLT[k][l] / tot : Double.NaN);
                    }
                }
            }
            jline.lang.nodes.Node node = refModel.getNodes().get(caches.get(c));
            if (node instanceof jline.lang.nodes.Cache) {
                ((jline.lang.nodes.Cache) node).setResultHitProb(hitVec);
                ((jline.lang.nodes.Cache) node).setResultMissProb(missVec);
                if (hitListMat != null) {
                    ((jline.lang.nodes.Cache) node).setResultHitProbList(hitListMat);
                }
            }
        }
    }

    /**
     * Hit probability of class k resolved by cache list, from the mean-field
     * occupancy XBAR (flat DDPP state, item-major over lists 0..h) and the
     * isolated per-item request rates LAM. List 0 is outside the cache, so the
     * hit rows are lists 1..h and sum to the class's total hit probability.
     *
     * @return one entry per list, or null when the split is not resolvable
     */
    private static double[] hitByList(double[] xbar, double[][] lam, int k) {
        if (xbar == null || lam == null || k >= lam.length || lam[k] == null) {
            return null;
        }
        int nitems = lam[k].length;
        if (nitems <= 0 || xbar.length % nitems != 0) {
            return null;
        }
        int h = xbar.length / nitems - 1;
        if (h < 1) {
            return null;
        }
        double tot = 0.0;
        for (int i = 0; i < nitems; i++) {
            if (Double.isFinite(lam[k][i])) {
                tot += lam[k][i];
            }
        }
        if (!(tot > 0)) {
            return null;
        }
        double[] hbl = new double[h];
        for (int l = 1; l <= h; l++) {
            double acc = 0.0;
            for (int i = 0; i < nitems; i++) {
                double wi = Double.isFinite(lam[k][i]) ? lam[k][i] / tot : 0.0;
                acc += wi * xbar[i + l * nitems];
            }
            hbl[l - 1] = Math.max(0.0, Math.min(1.0, acc));
        }
        return hbl;
    }

    /**
     * Cache blend for stages the mean-field cache fixed point cannot integrate.
     * <p>
     * Each stage solver has already written its own hit/miss/delayed ratios onto
     * its own cache node, so blend those by the per-stage arrival into the cache,
     * the same rate weighting the 'avg' and 'dec' limits use. The occupancy
     * handoff across environment switches is NOT modelled here: every stage is
     * read at its own steady state, which is the substitution the warning names.
     */
    private void substituteCacheBlend(int E, List<Integer> caches) {
        line_warning("SolverENV", "The mean-field cache fixed point requires fluid stage solvers; "
                + "blending each stage's own cache ratios instead, without the occupancy handoff "
                + "across environment switches.");
        Network refModel = (envModels[0] instanceof Network) ? (Network) envModels[0] : null;
        if (refModel == null) {
            return;
        }
        int K = sn[0].nclasses;
        CacheAccum acc = new CacheAccum(refModel.getNodes().size());
        for (int e = 0; e < E; e++) {
            if (!(envSolvers[e] instanceof NetworkSolver) || !(envModels[e] instanceof Network)) {
                continue;
            }
            // The stage transient left its resolved horizon on options.timespan, which getAvg refuses
            // by name; the reference resolves it into a local copy, so put it aside here as stageSteadyAsk does.
            NetworkSolver stageSolver = (NetworkSolver) envSolvers[e];
            double[] tsSaved = stageSolver.options.timespan;
            stageSolver.options.timespan = new double[]{Inf, Inf};
            SolverResult nodeRes;
            try {
                nodeRes = stageSolver.getAvgNode();
            } finally {
                stageSolver.options.timespan = tsSaved;
            }
            Network stageModel = (Network) envModels[e];
            double p = envObj.probEnv.get(0, e);
            for (int ci = 0; ci < caches.size(); ci++) {
                int c = caches.get(ci);
                acc.add(c, stageModel.getNodes().get(c), cacheArrivalRow(nodeRes.AN, c, K, p));
            }
        }
        acc.finish();
        for (int ci = 0; ci < caches.size(); ci++) {
            int c = caches.get(ci);
            jline.lang.nodes.Node node = refModel.getNodes().get(c);
            if (!(node instanceof jline.lang.nodes.Cache)) {
                continue;
            }
            jline.lang.nodes.Cache cacheNode = (jline.lang.nodes.Cache) node;
            if (acc.hit[c] != null) {
                cacheNode.setResultHitProb(acc.hit[c]);
            }
            if (acc.miss[c] != null) {
                cacheNode.setResultMissProb(acc.miss[c]);
            }
            if (acc.dhit[c] != null) {
                cacheNode.setResultDelayedHitProb(acc.dhit[c]);
            }
            if (acc.hitL[c] != null) {
                cacheNode.setResultHitProbList(acc.hitL[c]);
            }
        }
    }

    public String getName() {
        return "SolverENV";
    }

    /** The (D0,D1) process of the arc e-&gt;h; the generator exists only for Markovian arcs. */
    private MatrixCell arcProcess(int e, int h) {
        Distribution d = envObj.env[e][h];
        if (!(d instanceof Markovian)) {
            throw new LineUnsupportedException(ErrorId.unsupported("NonMarkovian"), String.format(
                    "The environment transition from stage %d to %d is a %s, which has no (D0,D1) process, so the "
                            + "environment has no generator.", e + 1, h + 1, d.getClass().getSimpleName()));
        }
        return ((Markovian) d).getProcess();
    }

    public EnvGeneratorResult getGenerator() {
        int E = getNumberOfModels();
        Matrix[] stageInfGen =  new Matrix[E];
        MatrixCell[] stageEventFilt = new MatrixCell[E];
        @SuppressWarnings("unchecked")
        Map<Integer, Sync>[] stageEvents = (Map<Integer, Sync>[]) new Map[E];

        for (int e = 0; e < E; e++) {
            if (envSolvers[e] instanceof SolverCTMC) {
                stageInfGen[e] = ((SolverCTMC) envSolvers[e]).getGenerator().infGen;
                stageEventFilt[e] = ((SolverCTMC) envSolvers[e]).getGenerator().eventFilt;
                stageEvents[e] = ((SolverCTMC) envSolvers[e]).getGenerator().ev;
            }
            else {
                throw new LineUnsupportedException(ErrorId.unsupported("StageSolver"),
                        "This method requires SolverENV to be instantiated with the CTMC solver.");
            }
        }


        int[] nstates = new int[E];
        for (int e = 0; e < E; e++) {
            nstates[e] = stageInfGen[e].getNumRows();
        }

        Matrix nphases = new Matrix(E, E);
        for (int i = 0; i < E; i++) {
            for (int j = 0; j < E; j++) {
                if (envObj.env[i][j] != null && envObj.env[i][j] instanceof Markovian) {
                    nphases.set(i, j, ((Markovian) envObj.env[i][j]).getNumberOfPhases());
                } else {
                    nphases.set(i, j, 1);
                }
            }
        }
        for (int i = 0; i < E; i++) {
            nphases.set(i, i, nphases.get(i, i) - 1);
        }


        MatrixCell[] renvInfGen = new MatrixCell[E];
        for (int e = 0; e < E; e++) {
            renvInfGen[e] = new MatrixCell(E);
            renvInfGen[e].set(e, stageInfGen[e].copy());
            for (int h = 0; h < E; h++) {
                if (h != e) {
                    Matrix resetMatrixEH = new Matrix(nstates[e], nstates[h]);
                    resetMatrixEH.fill(0.0);
                    int minStates = FastMath.min(nstates[e], nstates[h]);
                    for (int i = 0; i < minStates; i++) {
                        resetMatrixEH.set(i, i, 1.0);
                    }
                    renvInfGen[e].set(h, resetMatrixEH.copy());
                }
            }
        }


        List<RenvEvent> renvEvents = new ArrayList<>();
        for (int e = 0; e < E; e++) {
            for (int h = 0; h < E; h++) {
                if (h != e) {
                    Matrix D0;
                    if (envObj.env[e][h] == null) {
                        D0 = new Matrix(new int[] {0});
                    }
                    else {
                        D0 = arcProcess(e, h).get(0);
                    }
                    renvInfGen[e].set(e, renvInfGen[e].get(e).krons(D0));

                    Matrix pie, D1;
                    if (envObj.env[h][e] == null || map_pie(arcProcess(h, e)).hasNaN()) {
                        pie = new Matrix((int) nphases.get(h, e), 1);
                        pie.fill(1.0);
                    }
                    else {
                        pie = map_pie(arcProcess(h, e));
                    }
                    if (envObj.env[e][h] == null) {
                        D1 = new Matrix(new int[] {0});
                    }
                    else {
                        D1 = arcProcess(e, h).get(1);
                    }
                    Matrix onePhase = Matrix.ones((int) nphases.get(e, h), 1);
                    onePhase.multEq(pie);
                    Matrix kronArg = D1.mult(onePhase, null);
                    renvInfGen[e].set(h, renvInfGen[e].get(h).kron(kronArg));

                    for (int i = 0; i < nodesOf(envModels[e]); i++) {
                        RenvEvent ev = new RenvEvent(i, -1, Double.NaN, new Matrix(0, 0), Double.NaN, Double.NaN, new Pair<>(e, h));
                        renvEvents.add(ev);
                    }

                    for (int f = 0; f < E; f++) {
                        if (f != h && f != e) {
                            Matrix pie_fh;
                            if (envObj.env[f][h] == null || map_pie(arcProcess(f, h)).hasNaN()) {
                                pie_fh = new Matrix((int) nphases.get(f, h), 1);
                                pie_fh.fill(1.0);
                            }
                            else {
                                pie_fh = map_pie(arcProcess(f, h));
                            }
                            Matrix oneVec = new Matrix((int) nphases.get(e, h), 1);
                            oneVec.fill(1.0);
                            renvInfGen[e].set(f, renvInfGen[e].get(f).kron(oneVec.mult(pie_fh, null)));

                        }
                    }
                }
            }
        }

        Matrix[][] renvEventFilt = new Matrix[E][E];
        for (int e = 0; e < E; e++) {
            for (int h = 0; h < E; h++) {
                MatrixCell[] tmpCell = new MatrixCell[E];
                for (int e1 = 0; e1 < E; e1++) {
                    tmpCell[e1] = new MatrixCell(renvInfGen[e1]);
                    tmpCell[e1].set(e1, tmpCell[e1].get(e1).fill(0));
                    for (int h1 = 0; h1 < E; h1++) {
                        if (e != e1 && h != h1) {
                            tmpCell[e1].set(h1, tmpCell[e1].get(h1).fill(0));
                        }
                    }
                }
                Matrix flatTmpCell = flatMatrix(tmpCell);
                renvEventFilt[e][h] = flatTmpCell;
            }
        }

        Matrix newRenvInfGen = flatMatrix(renvInfGen);
        newRenvInfGen = ctmc_makeinfgen(newRenvInfGen);

        return new EnvGeneratorResult(stageInfGen, newRenvInfGen, stageEventFilt, renvEventFilt, stageEvents, renvEvents);
    }

    public void setRef(int i) {
        this.ref = i;
    }

    /**
     * Container class holding the generator matrices and related data structures
     * for both stage-specific and random environment transitions.
     * Used to encapsulate results from environment-aware model generation.
     */
    public static class EnvGeneratorResult {
        public Matrix[] stageInfGen;
        public Matrix renvInfGen;
        public MatrixCell[] stageEventFilt;
        public Matrix[][] renvEventFilt;
        public Map<Integer, Sync>[] stageEvents;
        public List<RenvEvent> renvEvents;

        public EnvGeneratorResult(Matrix[] stageInfGen, Matrix renvInfGen, MatrixCell[] stageEventFilt,
                                  Matrix[][] renvEventFilt, Map<Integer, Sync>[] stageEvents,
                                  List<RenvEvent> renvEvents) {
            this.stageInfGen = stageInfGen;
            this.renvInfGen = renvInfGen;
            this.stageEventFilt = stageEventFilt;
            this.renvEventFilt = renvEventFilt;
            this.stageEvents = stageEvents;
            this.renvEvents = renvEvents;
        }
    }

    /**
     * Result container for sample path analysis, containing metrics for each segment.
     */
    public static class SamplePathResult {
        public List<SamplePathSegment> segments;

        public SamplePathResult() {
            this.segments = new ArrayList<>();
        }

        /**
         * Data for a single segment in the sample path.
         */
        public static class SamplePathSegment {
            public int segmentIndex;
            public int stageIndex;
            public String stageName;
            public double duration;
            public Matrix initialQ, initialU, initialT;
            public Matrix finalQ, finalU, finalT;
            public Matrix[][] QNt, UNt, TNt;
            public Matrix t;
        }
    }


    /**
     * Flattens a row of MatrixCell objects into a single large Matrix.
     * Each MatrixCell represents a mapping from column indices to Matrix blocks.
     * The resulting Matrix is constructed by concatenating the blocks in the correct positions.
     *
     * @param blocks A row (array) of MatrixCell objects.
     * @return The flattened Matrix.
     */
    private Matrix flatMatrix(MatrixCell[] blocks) {
        int blockRows = blocks.length;
        int blockCols = blocks[0].size();

        int[] rowHeights = new int[blockRows];
        int[] colWidths = new int[blockCols];
        int totalRows = 0;
        int totalCols = 0;

        for (int i = 0; i < blockRows; i++) {
            rowHeights[i] = blocks[i].get(0).getNumRows();
            totalRows += rowHeights[i];
        }

        for (int j = 0; j < blockCols; j++) {
            colWidths[j] = blocks[0].get(j).getNumCols();
            totalCols += colWidths[j];
        }

        Matrix result = new Matrix(totalRows, totalCols);

        int rowOffset = 0;
        for (int i = 0; i < blockRows; i++) {
            int colOffset = 0;
            for (int j = 0; j < blockCols; j++) {
                Matrix block = blocks[i].get(j);
                for (int r = 0; r < block.getNumRows(); r++) {
                    for (int c = 0; c < block.getNumCols(); c++) {
                        result.set(rowOffset + r, colOffset + c, block.get(r, c));
                    }
                }
                colOffset += colWidths[j];
            }
            rowOffset += rowHeights[i];
        }

        return result;
    }


    public void getAvg() {
        getEnsembleAvg();
    }

    @Override
    public AvgTable getEnsembleAvg() {
        if (this.result == null || this.result.QN == null || this.result.QN.isEmpty() || this.options.force) {
            // Solver console: ENV reaches its analysis through blending(), not
            // through EnsembleSolver.iterate, so the narrated run is opened
            // here -- the point every accessor of the averages goes through.
            jline.io.LineConsole.beginRun(this, this.options);
            try {
                blending();
                harvestCacheResults();
            } finally {
                jline.io.LineConsole.closeRun(this);
            }
        }

        List<Double> Qval = this.result.QN.toList1D();
        List<Double> Uval = this.result.UN.toList1D();
        List<Double> Tval = this.result.TN.toList1D();
        List<Double> Rval = new ArrayList<>();
        List<Double> Residval = new ArrayList<>();
        List<Double> Aval = new ArrayList<>();
        for (int i = 0; i < Qval.size(); i++) {
            Residval.add(0.0);
            Aval.add(0.0);
            if (Tval.get(i) == 0 && Qval.get(i) == 0) {
                Rval.add(0.0);
            } else if (Tval.get(i) == 0) {
                Rval.add(Inf);
            } else {
                Rval.add(Qval.get(i) / Tval.get(i));
            }
        }

        AvgTable avgTable = new NetworkAvgTable(Qval, Uval, Rval, Residval, Aval, Tval);
        avgTable.setOptions(this.options);
        return avgTable;
    }

    /**
     * Computes transient performance metrics for a sample path through environment states.
     * The method runs transient analysis for each segment and extracts initial and final metric values.
     *
     * @param samplePath List of entries where each entry is an Object[] containing:
     *                   - entry[0]: stage identifier (Integer for 0-based index, or String for stage name)
     *                   - entry[1]: duration (Double, time spent in that stage)
     * @return SamplePathResult containing metrics for each segment
     * @throws IllegalArgumentException if sample path is empty, stage not found, or duration non-positive
     *
     * Example:
     * <pre>
     * List<Object[]> path = new ArrayList<>();
     * path.add(new Object[]{"Fast", 5.0});
     * path.add(new Object[]{"Slow", 10.0});
     * path.add(new Object[]{"Fast", 3.0});
     * SamplePathResult result = solver.getSamplePathTable(path);
     * </pre>
     */
    public SamplePathResult getSamplePathTable(List<Object[]> samplePath) {
        if (samplePath == null || samplePath.isEmpty()) {
            throw new IllegalArgumentException("Sample path cannot be empty.");
        }

        // Initialize if needed
        if (envObj.probEnv == null || envObj.probEnv.isEmpty()) {
            init();
        }

        int E = getNumberOfModels();
        int M = sn[0].nstations;
        int K = sn[0].nclasses;

        SamplePathResult result = new SamplePathResult();

        // Initialize queue lengths (uniform distribution for closed classes)
        Matrix Q_current = new Matrix(M, K);
        for (int k = 0; k < K; k++) {
            double njobs = sn[0].njobs.get(k);
            // Only initialize from njobs for closed classes (finite population)
            if (Double.isFinite(njobs) && njobs > 0) {
                for (int i = 0; i < M; i++) {
                    Q_current.set(i, k, njobs / M);
                }
            }
        }

        int segIdx = 0;
        for (Object[] entry : samplePath) {
            Object stageSpec = entry[0];
            double duration = (Double) entry[1];

            // Resolve stage index
            int e;
            String stageName;
            if (stageSpec instanceof String) {
                e = envObj.findStageByName((String) stageSpec);
                if (e == -1) {
                    throw new IllegalArgumentException("Stage not found: " + stageSpec);
                }
                stageName = (String) stageSpec;
            } else {
                e = (Integer) stageSpec;
                if (e < 0 || e >= E) {
                    throw new IllegalArgumentException("Stage index out of range [0, " + (E - 1) + "]: " + e);
                }
                stageName = envObj.getStageName(e);
            }

            if (duration <= 0) {
                throw new IllegalArgumentException("Duration must be positive.");
            }

            // Initialize from current queue lengths
            initFromMarginalOf(envModels[e], Q_current);

            // Set solver timespan and run transient analysis
            envSolvers[e].options.timespan = new double[]{0, duration};
            envSolvers[e].reset();

            // Build initial state vector from Q_current
            Matrix initial = new Matrix(1, M * K);
            int idx = 0;
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    initial.set(idx++, Q_current.get(i, k));
                }
            }

            // Run the analysis based on solver type
            SolverResult stageResult;
            if (envSolvers[e] instanceof SolverFluid) {
                SolverFluid solverFluid = (SolverFluid) envSolvers[e];
                solverFluid.options.init_sol = initial;
                // Sync sn.state from init_sol so SolverFluid sees the real initial queue lengths
                NetworkStruct sn_fl = solverFluid.model.getStruct(false);
                List<StatefulNode> statefulNodes = sn_fl.stateful;
                int offset = 0;
                for (StatefulNode node : statefulNodes) {
                    int cols = sn_fl.nclasses;
                    Matrix nodeState = Matrix.extract(initial, 0, 1, offset, offset + cols);
                    sn_fl.state.put(node, nodeState);
                    int nodeIdx = node.getNodeIndex();
                    int stationIdx = (int) sn_fl.nodeToStation.get(0, nodeIdx);
                    solverFluid.model.getStations().get(stationIdx).setState(nodeState);
                    offset += cols;
                }
                solverFluid.sn = sn_fl;
                stageResult = solverFluid.runMethodSpecificAnalyzer();
            } else if (envSolvers[e] instanceof SolverLDES) {
                SolverLDES solverLDES = (SolverLDES) envSolvers[e];
                solverLDES.options.init_sol = initial;
                // Sync sn.state from init_sol so SolverLDES sees the real initial queue lengths
                NetworkStruct sn_des = solverLDES.model.getStruct(false);
                List<StatefulNode> statefulNodes = sn_des.stateful;
                int offset = 0;
                for (StatefulNode node : statefulNodes) {
                    int cols = sn_des.nclasses;
                    Matrix nodeState = Matrix.extract(initial, 0, 1, offset, offset + cols);
                    sn_des.state.put(node, nodeState);
                    int nodeIdx = node.getNodeIndex();
                    int stationIdx = (int) sn_des.nodeToStation.get(0, nodeIdx);
                    solverLDES.model.getStations().get(stationIdx).setState(nodeState);
                    offset += cols;
                }
                solverLDES.sn = sn_des;
                stageResult = solverLDES.runMethodSpecificAnalyzer();
            } else if (envSolvers[e] instanceof NetworkSolver) {
                NetworkSolver stageSolver = (NetworkSolver) envSolvers[e];
                if (!stageSolver.supportsTransientAnalysis()) {
                    throw new LineUnsupportedException(ErrorId.unsupported("StageSolver"),
                        "getSamplePathTable requires a transient-capable stage solver, got: " +
                        stageSolver.getClass().getSimpleName());
                }
                Matrix qInit = Q_current.copy();
                roundMarginalForDiscreteSolver(qInit, sn[0]);
                initFromMarginalOf(envModels[e], qInit);
                stageSolver.reset();
                solverTranAvgOf(stageSolver);
                stageResult = stageSolver.result;
            } else {
                throw new LineUnsupportedException(ErrorId.unsupported("StageSolver"),
                    "getSamplePathTable requires a transient-capable NetworkSolver as stage solver, got: " +
                    envSolvers[e].getClass().getSimpleName());
            }

            // Extract metrics
            SamplePathResult.SamplePathSegment seg = new SamplePathResult.SamplePathSegment();
            seg.segmentIndex = segIdx;
            seg.stageIndex = e;
            seg.stageName = stageName;
            seg.duration = duration;
            seg.QNt = stageResult.QNt;
            seg.UNt = stageResult.UNt;
            seg.TNt = stageResult.TNt;
            seg.t = stageResult.t;

            seg.initialQ = new Matrix(M, K);
            seg.initialU = new Matrix(M, K);
            seg.initialT = new Matrix(M, K);
            seg.finalQ = new Matrix(M, K);
            seg.finalU = new Matrix(M, K);
            seg.finalT = new Matrix(M, K);

            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    if (stageResult.QNt != null && stageResult.QNt[i][k] != null && !stageResult.QNt[i][k].isEmpty()) {
                        int nRows = stageResult.QNt[i][k].getNumRows();
                        seg.initialQ.set(i, k, stageResult.QNt[i][k].get(0, 0));
                        seg.finalQ.set(i, k, stageResult.QNt[i][k].get(nRows - 1, 0));
                    }
                    if (stageResult.UNt != null && stageResult.UNt[i][k] != null && !stageResult.UNt[i][k].isEmpty()) {
                        int nRows = stageResult.UNt[i][k].getNumRows();
                        seg.initialU.set(i, k, stageResult.UNt[i][k].get(0, 0));
                        seg.finalU.set(i, k, stageResult.UNt[i][k].get(nRows - 1, 0));
                    }
                    if (stageResult.TNt != null && stageResult.TNt[i][k] != null && !stageResult.TNt[i][k].isEmpty()) {
                        int nRows = stageResult.TNt[i][k].getNumRows();
                        seg.initialT.set(i, k, stageResult.TNt[i][k].get(0, 0));
                        seg.finalT.set(i, k, stageResult.TNt[i][k].get(nRows - 1, 0));
                    }
                }
            }

            result.segments.add(seg);
            Q_current = seg.finalQ.copy();
            segIdx++;
        }

        return result;
    }


    @SuppressWarnings("unchecked")
    private void blending() {
        if (options != null && options.method != null
                && (options.method.equalsIgnoreCase("avg") || options.method.equalsIgnoreCase("dec"))) {
            solveEnvLimit();
            return;
        }
        if (options != null && "occupation".equalsIgnoreCase(options.method)) {
            solveEnvOccupation();
            return;
        }
        // "statevec" selects the state-vector analyzer; "default" (and its
        // spellings "blend"/"blending") resolve to it when the coupling is exact
        // and the mean-field one would only approximate it, see
        // defaultResolvesToStatevec. Otherwise they stay mean-field.
        this.statevecMethod = (options != null && options.method != null
                && options.method.equalsIgnoreCase("statevec")) || defaultResolvesToStatevec();
        if (this.statevecMethod) {
            // The state-vector analyzer needs a single per-stage CTMC generator;
            // an LQN decomposes into multiple layer submodels and exposes no
            // single generator, so it is supported only by the mean-field path.
            for (int e = 0; e < getNumberOfModels(); e++) {
                if (envModels[e] instanceof LayeredNetwork) {
                    throw new LineUnsupportedException(ErrorId.unsupported("LayeredNetwork"), String.format(
                        "The state-vector (statevec) analyzer does not support LayeredNetwork stages (stage %d): "
                        + "an LQN has no single stage generator. Use the default mean-field analyzer.", e));
                }
            }
            blendingStatevec();
            return;
        }
        init();
        // Match MATLAB iterate(): call pre(1) to run initial ODE for each stage,
        // extract steady-state, and initialize models via initFromMarginal().
        // Without this, the iteration loop starts from an arbitrary initial state
        // instead of the ODE steady-state, causing slow/failed convergence.
        pre(1);
        int max_iter = options.iter_max;
        startTime = System.nanoTime();

       int E = getNumberOfModels();
       int M = sn[0].nstations;
       int K = sn[0].nclasses;

        this.results = new HashMap<>();

        for (int it = 1; it <= max_iter; it++) {
            UNtStages = new ArrayList<>();
            tStages = new MatrixCell(E);
            for (int e = 0; e < E; e++) {
                SolverResult results_it_e = analyze(it, e);
                if (results.containsKey(it)) {
                    results.get(it).put(e, results_it_e);
                }
                else {
                    Map<Integer, SolverResult> map = new HashMap<>();
                    map.put(e, results_it_e);
                    results.put(it, map);
                }
            }

            // Call post() to compute CDF-weighted exit metrics, entry states,
            // and re-initialize models for next iteration (matching MATLAB iterate loop)
            post(it);

            // State-dependent updates (resetEnvRates + envObj.init()) are handled inside post(),
            // matching MATLAB's EnsembleSolver iterate loop. No additional Eutil scaling needed here.


            if (converged(it)) {
                break;
            }

            if (it == max_iter) {
                int itLast = (int) round(max_iter * 0.9);
                for (int e = 0; e < E; e++) {
                    Matrix tmpQN = new Matrix(M, K);
                    for (int itTmp = itLast; itTmp <= it; itTmp++) {
                        tmpQN = tmpQN.add(1, results.get(itTmp).get(e).QN);
                    }
                    tmpQN.scaleEq(1.0 / (it - itLast + 1));
                    this.results.get(it).get(e).QN = tmpQN;
                }
            }
        }

        finish();
    }


    /**
     * Closed-form fast/slow random-environment limits (options.method='avg' or
     * 'dec'), which require no inter-stage coupling iteration and therefore no
     * transient analysis from the stage solvers.
     *
     * <p>'avg' is the fast-environment limit: the base model sees the
     * stationary-probability-weighted average of the modulated rates, so a
     * single rate-averaged model is built and solved once. Exact as the
     * stage-switching rate tends to infinity.
     *
     * <p>'dec' is the slow-environment (quasi-stationary) decomposition: each
     * stage is solved independently in steady state and the per-stage metrics
     * are averaged with weights probEnv(e). Exact as the stage-switching rate
     * tends to zero.
     *
     * <p>Mirrors matlab/src/solvers/@SolverENV/SolverENV.m solveEnvLimit().
     */
    private void solveEnvLimit() {
        startTime = System.nanoTime();
        init();
        int E = getNumberOfModels();
        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        Matrix Qval = new Matrix(M, K);
        Matrix Uval = new Matrix(M, K);
        Matrix Tval = new Matrix(M, K);

        // A Cache reports on the NODE, not in Q/U/T, so the two limits have to
        // accumulate the weighted hit/miss ratios themselves and write them onto
        // the stage-1 reference model; summing the tables alone leaves
        // getHitRatio() unset and the caller reads a missing number as a missing
        // class. Mirrors MATLAB solveEnvLimit + SolverENV.accumCacheMetric.
        Network refModel = (envModels[0] instanceof Network) ? (Network) envModels[0] : null;
        int nnodes = (refModel != null) ? refModel.getNodes().size() : 0;
        List<Integer> cacheIdx = new ArrayList<Integer>();
        for (int i = 0; i < nnodes; i++) {
            if (refModel.getNodes().get(i) instanceof jline.lang.nodes.Cache) {
                cacheIdx.add(i);
            }
        }
        CacheAccum acc = new CacheAccum(nnodes);

        if (options.method.equalsIgnoreCase("dec")) {
            for (int e = 0; e < E; e++) {
                double p = envObj.probEnv.get(0, e);
                Solver se = envSolvers[e];
                se.reset();
                SolverResult re = ((NetworkSolver) se).getAvg();
                accumulate(Qval, re.QN, p);
                accumulate(Uval, re.UN, p);
                accumulate(Tval, re.TN, p);
                if (!cacheIdx.isEmpty() && envModels[e] instanceof Network) {
                    // getAvgNode both populates this stage's cache metrics and
                    // reports the per-node arrival rates the blend weights by.
                    SolverResult nodeRes = ((NetworkSolver) se).getAvgNode();
                    Network stageModel = (Network) envModels[e];
                    for (int ci = 0; ci < cacheIdx.size(); ci++) {
                        int c = cacheIdx.get(ci);
                        acc.add(c, stageModel.getNodes().get(c),
                                cacheArrivalRow(nodeRes.AN, c, K, p));
                    }
                }
            }
        } else {
            Network avgModel = buildRateAveragedModel();
            NetworkSolver innerSolver = newStageSolver(envSolvers[0], avgModel);
            SolverResult re = innerSolver.getAvg();
            accumulate(Qval, re.QN, 1.0);
            accumulate(Uval, re.UN, 1.0);
            accumulate(Tval, re.TN, 1.0);
            if (!cacheIdx.isEmpty()) {
                SolverResult nodeRes = innerSolver.getAvgNode();
                for (int ci = 0; ci < cacheIdx.size(); ci++) {
                    int c = cacheIdx.get(ci);
                    acc.add(c, avgModel.getNodes().get(c),
                            cacheArrivalRow(nodeRes.AN, c, K, 1.0));
                }
            }
        }

        acc.finish();
        for (int ci = 0; ci < cacheIdx.size(); ci++) {
            int c = cacheIdx.get(ci);
            jline.lang.nodes.Cache refCache = (jline.lang.nodes.Cache) refModel.getNodes().get(c);
            if (acc.hit[c] != null) {
                refCache.setResultHitProb(acc.hit[c]);
            }
            if (acc.miss[c] != null) {
                refCache.setResultMissProb(acc.miss[c]);
            }
            if (acc.dhit[c] != null) {
                refCache.setResultDelayedHitProb(acc.dhit[c]);
            }
            if (acc.hitL[c] != null) {
                refCache.setResultHitProbList(acc.hitL[c]);
            }
        }

        this.result = new SolverResult();
        this.result.QN = Qval;
        this.result.UN = Uval;
        this.result.TN = Tval;
        this.result.XN = new Matrix(1, K);
        for (int k = 0; k < K; k++) {
            this.result.XN.set(0, k, Tval.get((int) sn[0].refstat.get(k, 0), k));
        }
        this.result.runtime = (System.nanoTime() - startTime) / 1000000000.0;
    }

    /**
     * Stages weighted by their expected occupation (options.method='occupation').
     *
     * <p>Solves each stage in steady state, as 'dec' does, but weights it by the time the environment is expected to
     * spend there from the initial stage law options.config.env_init (default: the first stage), so the environment
     * may be ABSORBING:
     * <ul>
     * <li>timespan [0,T], T finite: occupation int_0^T pi0*exp(A*t) dt and weights occupation/T, the time-averaged
     * stage law over the horizon (A the environment generator, exponential arcs).</li>
     * <li>T = Inf, absorbing stages: occupation pi0_t*(-A_tt)^-1 of the transient stages, and the weights are the
     * absorption probabilities, i.e. the limit of the stage law.</li>
     * <li>T = Inf, no absorbing stage: weights probEnv, as 'dec'.</li>
     * </ul>
     * The T = Inf cases read the embedded chain and mean holding times only, so they hold for a semi-Markov
     * environment too. Stages that share one model object are solved once; LayeredNetwork stages are read over their
     * LQN elements (SolverLN.getEnsembleAvg, nidx x 1), which a zero-capacity stage shares with the others while its
     * layers do not.
     *
     * <p>Mirrors matlab/src/solvers/@SolverENV/SolverENV.m solveEnvOccupation().
     */
    private void solveEnvOccupation() {
        startTime = System.nanoTime();
        refuseOccupation();
        init();
        int E = getNumberOfModels();
        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        if (envModels[0] instanceof LayeredNetwork) {
            // LayeredNetwork stages are read over their LQN elements (SolverLN.getEnsembleAvg), one column
            M = ((LayeredNetwork) envModels[0]).getStruct().nidx;
            K = 1;
        }
        Matrix[] ow = stageOccupation();
        Matrix occ = ow[0];
        Matrix w = ow[1];
        Matrix Qval = new Matrix(M, K);
        Matrix Uval = new Matrix(M, K);
        Matrix Tval = new Matrix(M, K);
        int[] done = new int[E]; // stage whose solve stage e reuses, -1 if none
        Arrays.fill(done, -1);
        Matrix[][] stageAvg = new Matrix[E][];
        for (int e = 0; e < E; e++) {
            if (w.get(0, e) == 0) {
                continue;
            }
            for (int f = 0; f < E; f++) {
                if (done[f] >= 0 && envModels[f] == envModels[e]) {
                    done[e] = f;
                    break;
                }
            }
            if (done[e] >= 0) {
                stageAvg[e] = stageAvg[done[e]];
            } else {
                done[e] = e;
                Solver se = envSolvers[e];
                if (se.result != null) { // Solver.reset dereferences it, and a SolverLN has none before its first solve
                    se.reset();
                }
                if (envModels[e] instanceof LayeredNetwork) {
                    // a LayeredNetwork answers over its own LQN elements, which a zero-capacity stage shares with the
                    // others while its layers do not
                    jline.solvers.LayeredNetworkAvgTable at =
                            (jline.solvers.LayeredNetworkAvgTable) ((SolverLN) se).getEnsembleAvg();
                    stageAvg[e] = new Matrix[]{elementColumn(at.getQLen(), M), elementColumn(at.getUtil(), M),
                            elementColumn(at.getTput(), M)};
                } else {
                    SolverResult re = ((NetworkSolver) se).getAvg();
                    stageAvg[e] = new Matrix[]{re.QN, re.UN, re.TN};
                }
            }
            accumulateFinite(Qval, stageAvg[e][0], w.get(0, e));
            accumulateFinite(Uval, stageAvg[e][1], w.get(0, e));
            accumulateFinite(Tval, stageAvg[e][2], w.get(0, e));
        }
        this.result = new SolverResult();
        this.result.QN = Qval;
        this.result.UN = Uval;
        this.result.TN = Tval;
        if (envModels[0] instanceof Network) {
            this.result.XN = new Matrix(1, K);
            for (int k = 0; k < K; k++) {
                this.result.XN.set(0, k, Tval.get((int) sn[0].refstat.get(k, 0), k));
            }
        }
        this.occupation = occ;
        this.occupationWeight = w;
        this.result.runtime = (System.nanoTime() - startTime) / 1000000000.0;
    }

    /** Stage occupation and weights returned by {@link #getStageOccupation()}. */
    public static class StageOccupation {
        /** occupation(e): expected time spent in stage e over the horizon (Inf for a stage the environment ends in
         *  when T = Inf), 1 x E */
        public final Matrix occupation;
        /** weight(e): the weight of stage e in getAvg, 1 x E */
        public final Matrix weight;

        public StageOccupation(Matrix occupation, Matrix weight) {
            this.occupation = occupation;
            this.weight = weight;
        }
    }

    /**
     * Method 'occupation': the expected time spent in each stage over the horizon and the weight of each stage in
     * getAvg. Runs the analysis if it has not run.
     *
     * @return the stage occupation and weights
     */
    public StageOccupation getStageOccupation() {
        if (options == null || !"occupation".equalsIgnoreCase(options.method)) {
            throw new LineInputException(ErrorId.input("Method"),
                    "getStageOccupation is defined for SolverENV method 'occupation'.");
        }
        if (this.result == null || this.result.QN == null || this.result.QN.isEmpty() || this.occupation == null) {
            getEnsembleAvg();
        }
        return new StageOccupation(this.occupation, this.occupationWeight);
    }

    /** The occupation {OCC, W} of each stage (1 x E each); see solveEnvOccupation. */
    private Matrix[] stageOccupation() {
        int E = getNumberOfModels();
        double[] pi0 = envInitProb();
        double T = envHorizon();
        Matrix occ = new Matrix(1, E);
        Matrix w = new Matrix(1, E);
        if (Double.isFinite(T)) {
            Matrix big = new Matrix(2 * E, 2 * E);
            for (int i = 0; i < E; i++) {
                for (int j = 0; j < E; j++) {
                    big.set(i, j, Eutil.get(i, j) * T);
                }
                big.set(i, E + i, T);
            }
            Matrix Z = big.expm();
            for (int j = 0; j < E; j++) {
                double v = 0;
                for (int i = 0; i < E; i++) {
                    v += pi0[i] * Z.get(i, E + j);
                }
                occ.set(0, j, v);
                w.set(0, j, v / T);
            }
            return new Matrix[]{occ, w};
        }
        double[] lambda = new double[E];
        boolean[] absorb = new boolean[E];
        boolean anyAbsorb = false;
        for (int e = 0; e < E; e++) {
            lambda[e] = 1.0 / envObj.holdMean.get(0, e);
            absorb[e] = lambda[e] == 0;
            anyAbsorb = anyAbsorb || absorb[e];
        }
        if (!anyAbsorb) {
            for (int e = 0; e < E; e++) {
                w.set(0, e, envObj.probEnv.get(e));
                occ.set(0, e, w.get(0, e) == 0 ? 0 : Double.POSITIVE_INFINITY);
            }
            return new Matrix[]{occ, w};
        }
        // mean-equivalent generator A = diag(lambda) * (probEmb - I)
        Matrix A = new Matrix(E, E);
        for (int e = 0; e < E; e++) {
            for (int h = 0; h < E; h++) {
                A.set(e, h, lambda[e] * (envObj.probEmb.get(e, h) - (e == h ? 1.0 : 0.0)));
            }
        }
        List<Integer> tr = new ArrayList<Integer>();
        for (int e = 0; e < E; e++) {
            if (!absorb[e]) {
                tr.add(e);
            }
        }
        int nt = tr.size();
        Matrix N = new Matrix(nt, nt);
        for (int a = 0; a < nt; a++) {
            for (int b = 0; b < nt; b++) {
                N.set(a, b, -A.get(tr.get(a), tr.get(b)));
            }
        }
        Matrix Ninv = null;
        try {
            Ninv = N.inv();
        } catch (RuntimeException ex) {
            Ninv = null;
        }
        if (Ninv == null || rcond1(N, Ninv) < GlobalConstants.FineTol) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), "Method 'occupation' with "
                    + "timespan(2) = Inf needs every non-absorbing stage to reach an absorbing one: some stages form a "
                    + "closed class. Set a finite horizon, timespan [0,T].");
        }
        for (int b = 0; b < nt; b++) {
            double v = 0;
            for (int a = 0; a < nt; a++) {
                v += pi0[tr.get(a)] * Ninv.get(a, b);
            }
            occ.set(0, tr.get(b), v);
        }
        for (int e = 0; e < E; e++) {
            if (!absorb[e]) {
                continue;
            }
            double v = pi0[e];
            for (int a = 0; a < nt; a++) {
                v += occ.get(0, tr.get(a)) * A.get(tr.get(a), e);
            }
            w.set(0, e, v);
            if (v > 0) {
                occ.set(0, e, Double.POSITIVE_INFINITY);
            }
        }
        return new Matrix[]{occ, w};
    }

    /** Reciprocal condition number of N in the 1-norm, given its inverse (cf. MATLAB rcond). */
    private static double rcond1(Matrix N, Matrix Ninv) {
        double nN = 0;
        double nI = 0;
        for (int b = 0; b < N.getNumCols(); b++) {
            double cN = 0;
            double cI = 0;
            for (int a = 0; a < N.getNumRows(); a++) {
                cN += Math.abs(N.get(a, b));
                cI += Math.abs(Ninv.get(a, b));
            }
            nN = Math.max(nN, cN);
            nI = Math.max(nI, cI);
        }
        double rc = 1.0 / (nN * nI);
        return Double.isNaN(rc) ? 0 : rc;
    }

    /** Initial stage law, options.config.env_init (default: the first stage). */
    private double[] envInitProb() {
        int E = getNumberOfModels();
        if (options != null && options.config != null && options.config.env_init != null
                && options.config.env_init.length > 0) {
            return options.config.env_init.clone();
        }
        double[] pi0 = new double[E];
        if (E > 0) {
            pi0[0] = 1;
        }
        return pi0;
    }

    /** Length of options.timespan, Inf when unbounded. */
    private double envHorizon() {
        if (options != null && options.timespan != null && options.timespan.length >= 2) {
            double[] ts = options.timespan;
            if (Double.isFinite(ts[0]) && Double.isFinite(ts[1])) {
                return ts[1] - ts[0];
            }
        }
        return Inf;
    }

    /**
     * Method 'occupation' rules (MATLAB SolverENV.occupationRefusal_). A finite horizon integrates exp(A*t), which
     * only an environment of exponential arcs has; T = Inf reads the embedded chain and mean holding times, which any
     * semi-Markov stage has. The initial stage law must be a distribution over the stages.
     *
     * @return the reason the method refuses this environment, or null
     */
    private String occupationRefusal() {
        int E = getNumberOfModels();
        if (Double.isFinite(envHorizon())) {
            for (int e = 0; e < E; e++) {
                if (envObj.isKernelStage(e)) {
                    return String.format("Stage %d has kernel transitions, but method 'occupation' over a finite "
                            + "timespan needs exponential transitions to integrate the stage law. Use "
                            + "timespan(2) = Inf.", e + 1);
                }
                for (int h = 0; h < E; h++) {
                    Distribution arc = envObj.env[e][h];
                    if (h == e || arc == null || arc instanceof jline.lang.processes.Disabled || arc instanceof Exp) {
                        continue;
                    }
                    return String.format("The environment transition from stage %d to %d is a %s: method "
                            + "'occupation' over a finite timespan needs exponential transitions. Expand it into "
                            + "exponential stages, or use timespan(2) = Inf.", e + 1, h + 1,
                            arc.getClass().getSimpleName());
                }
            }
        }
        double[] pi0 = envInitProb();
        boolean ok = pi0.length == E;
        double sum = 0;
        for (double p : pi0) {
            ok = ok && p >= 0;
            sum += p;
        }
        if (!ok || Math.abs(sum - 1) > GlobalConstants.CoarseTol) {
            return String.format("options.config.env_init must be a probability vector over the %d stages of the "
                    + "environment.", E);
        }
        return null;
    }

    private void refuseOccupation() {
        String why = occupationRefusal();
        if (why != null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), why);
        }
    }

    /**
     * dest += weight * src over their common leading block, a non-finite entry of src counting as zero: a NaN or Inf
     * cell is an ABSENT metric (no such station or class in a stage), not a number, and must not propagate into the
     * occupation-weighted sum. Mirrors MATLAB local_absent_zero.
     */
    /** An LQN per-element column (nidx x 1) from a LayeredNetworkAvgTable column. */
    private static Matrix elementColumn(List<Double> col, int nidx) {
        Matrix m = new Matrix(nidx, 1);
        for (int i = 0; i < Math.min(nidx, col.size()); i++) {
            Double v = col.get(i);
            m.set(i, 0, v == null ? Double.NaN : v);
        }
        return m;
    }

    private static void accumulateFinite(Matrix dest, Matrix src, double weight) {
        if (src == null || src.isEmpty()) {
            return;
        }
        int m = Math.min(dest.getNumRows(), src.getNumRows());
        int k = Math.min(dest.getNumCols(), src.getNumCols());
        for (int i = 0; i < m; i++) {
            for (int r = 0; r < k; r++) {
                double v = src.get(i, r);
                if (Double.isFinite(v)) {
                    dest.set(i, r, dest.get(i, r) + weight * v);
                }
            }
        }
    }

    /**
     * Arrival-weighted cache rate accumulator for the 'avg' and 'dec'
     * environment limits. Mirrors the MATLAB static SolverENV accumulator
     * family (newCacheAccumulator / accumCacheMetric / finalizeCacheAccumulator).
     *
     * <p>Rates, not ratios. A stage's hit ratio is conditional on arriving in
     * that stage, so a probEnv-weighted mean of ratios disagrees with the
     * Sink-row hit throughput, sum_e p_e*lambda_e*h_e, in the SAME node table.
     * Accumulating rates and dividing once keeps the two consistent and is the
     * convention the statevec and mean-field couplings already use.
     */
    private static final class CacheAccum {
        final Matrix[] arv;
        final Matrix[] hit;
        final Matrix[] miss;
        final Matrix[] dhit;
        final Matrix[] hitL;

        CacheAccum(int nnodes) {
            arv = new Matrix[nnodes];
            hit = new Matrix[nnodes];
            miss = new Matrix[nnodes];
            dhit = new Matrix[nnodes];
            hitL = new Matrix[nnodes];
        }

        void add(int c, jline.lang.nodes.Node node, Matrix a) {
            if (!(node instanceof jline.lang.nodes.Cache)) {
                return;
            }
            jline.lang.nodes.Cache cacheNode = (jline.lang.nodes.Cache) node;
            if (arv[c] == null) {
                arv[c] = new Matrix(1, a.getNumCols());
                arv[c].zero();
            }
            for (int k = 0; k < a.getNumCols(); k++) {
                arv[c].set(0, k, arv[c].get(0, k) + a.get(0, k));
            }
            hit[c] = accumRate(hit[c], cacheNode.getHitRatio(), a);
            miss[c] = accumRate(miss[c], cacheNode.getMissRatio(), a);
            dhit[c] = accumRate(dhit[c], cacheNode.getDelayedHitRatio(), a);
            hitL[c] = accumRateByRow(hitL[c], cacheNode.getHitRatioByList(), a);
        }

        /** Divide the accumulated rates by the accumulated arrivals, once. */
        void finish() {
            for (int c = 0; c < arv.length; c++) {
                if (arv[c] == null) {
                    continue;
                }
                hit[c] = divideRate(hit[c], arv[c]);
                miss[c] = divideRate(miss[c], arv[c]);
                dhit[c] = divideRate(dhit[c], arv[c]);
                hitL[c] = divideRateByRow(hitL[c], arv[c]);
            }
        }
    }

    /** Per-class arrival rate into cache node c, scaled by w, as the blend weight. */
    private static Matrix cacheArrivalRow(Matrix AN, int c, int K, double w) {
        Matrix arv = new Matrix(1, K);
        arv.zero();
        if (AN == null || AN.isEmpty() || AN.getNumRows() <= c) {
            return arv;
        }
        int n = Math.min(K, AN.getNumCols());
        for (int k = 0; k < n; k++) {
            double v = AN.get(c, k);
            if (Double.isFinite(v)) {
                arv.set(0, k, w * v);
            }
        }
        return arv;
    }

    /**
     * acc += arv .* ratio. An absent ratio contributes nothing and leaves the
     * accumulator absent, so a metric no stage measured stays empty rather than
     * becoming a fabricated zero.
     */
    private static Matrix accumRate(Matrix acc, Matrix ratio, Matrix arv) {
        if (ratio == null || ratio.isEmpty()) {
            return acc;
        }
        int n = Math.min(ratio.length(), arv.getNumCols());
        if (acc == null) {
            acc = new Matrix(1, ratio.length());
            acc.zero();
        }
        for (int k = 0; k < n; k++) {
            double r = ratio.get(k);
            if (Double.isFinite(r)) {
                acc.set(0, k, acc.get(0, k) + arv.get(0, k) * r);
            }
        }
        return acc;
    }

    /** Row-wise (per read class) version of accumRate for the hit-by-list matrix. */
    private static Matrix accumRateByRow(Matrix acc, Matrix hl, Matrix arv) {
        if (hl == null || hl.isEmpty()) {
            return acc;
        }
        if (acc == null) {
            acc = new Matrix(hl.getNumRows(), hl.getNumCols());
            acc.zero();
        }
        for (int i = 0; i < hl.getNumRows(); i++) {
            double w = (i < arv.getNumCols()) ? arv.get(0, i) : 0.0;
            for (int j = 0; j < hl.getNumCols(); j++) {
                double v = hl.get(i, j);
                if (Double.isFinite(v)) {
                    acc.set(i, j, acc.get(i, j) + w * v);
                }
            }
        }
        return acc;
    }

    /**
     * acc ./ arv. A class with no arrival anywhere divides by zero and STAYS
     * NaN: its ratio is undefined, and 0 would read as "never hits".
     */
    private static Matrix divideRate(Matrix acc, Matrix arv) {
        if (acc == null) {
            return null;
        }
        for (int k = 0; k < acc.getNumCols(); k++) {
            double d = (k < arv.getNumCols()) ? arv.get(0, k) : 0.0;
            acc.set(0, k, d > 0 ? acc.get(0, k) / d : Double.NaN);
        }
        return acc;
    }

    /** Row-wise version of divideRate for the hit-by-list matrix. */
    private static Matrix divideRateByRow(Matrix acc, Matrix arv) {
        if (acc == null) {
            return null;
        }
        for (int i = 0; i < acc.getNumRows(); i++) {
            double d = (i < arv.getNumCols()) ? arv.get(0, i) : 0.0;
            for (int j = 0; j < acc.getNumCols(); j++) {
                acc.set(i, j, d > 0 ? acc.get(i, j) / d : Double.NaN);
            }
        }
        return acc;
    }

    /** dest += weight * src, tolerating a null or mis-shaped source. */
    private void accumulate(Matrix dest, Matrix src, double weight) {
        if (src == null || src.isEmpty()) {
            return;
        }
        for (int i = 0; i < dest.getNumRows(); i++) {
            for (int k = 0; k < dest.getNumCols(); k++) {
                dest.set(i, k, dest.get(i, k) + weight * src.get(i, k));
            }
        }
    }

    /**
     * Fast-environment model: replace every environment-modulated (i.e.
     * stage-varying) station rate by its probEnv-weighted average, represented
     * as an exponential. Non-modulated parameters keep their original
     * distribution, so the base model is preserved exactly outside the
     * modulated rates.
     */
    private Network buildRateAveragedModel() {
        if (!(envModels[0] instanceof Network)) {
            throw new RuntimeException("The rate-averaged (avg) environment limit requires flat Network stages.");
        }
        int E = getNumberOfModels();
        Network avgModel = ((Network) envModels[0]).copy();
        int M = avgModel.getNumberOfStations();
        int K = avgModel.getNumberOfClasses();
        java.util.List<Station> stations = avgModel.getStations();
        java.util.List<JobClass> classes = avgModel.getClasses();
        for (int i = 0; i < M; i++) {
            Station node = stations.get(i);
            // Stateful/absorbing nodes (Cache, Sink) are not Stations in the JAR
            // hierarchy, so they cannot appear here; a station whose rate is NaN
            // in some stage is skipped below.
            for (int k = 0; k < K; k++) {
                double[] r = new double[E];
                boolean usable = true;
                double rmin = Inf;
                double rmax = -Inf;
                for (int e = 0; e < E; e++) {
                    r[e] = sn[e].rates.get(i, k);
                    if (Double.isNaN(r[e]) || r[e] <= 0) {
                        usable = false;
                        break;
                    }
                    rmin = Math.min(rmin, r[e]);
                    rmax = Math.max(rmax, r[e]);
                }
                if (!usable) {
                    continue; // disabled for some stage: leave as configured
                }
                if ((rmax - rmin) <= 1e-12 * Math.max(1.0, rmax)) {
                    continue; // not modulated: keep the original distribution
                }
                double ravg = 0;
                for (int e = 0; e < E; e++) {
                    ravg += envObj.probEnv.get(0, e) * r[e];
                }
                if (node instanceof Source) {
                    ((Source) node).setArrival(classes.get(k), new Exp(ravg));
                } else if (node instanceof ServiceStation) {
                    ((ServiceStation) node).setService(classes.get(k), new Exp(ravg));
                }
            }
        }
        // The copy inherited a cached NetworkStruct from the stage model; force a
        // hard rebuild so the averaged rates take effect.
        avgModel.refreshStruct(true);
        return avgModel;
    }

    /** A stage solver of the same class and options as the template, on another model. */
    private NetworkSolver newStageSolver(Solver template, Network model) {
        try {
            return (NetworkSolver) template.getClass()
                    .getConstructor(Network.class, SolverOptions.class)
                    .newInstance(model, template.options);
        } catch (Exception e) {
            throw new RuntimeException("Cannot instantiate the stage solver " + template.getClass().getSimpleName()
                    + " on the rate-averaged model: " + e.getMessage(), e);
        }
    }

    /**
     * True when method "default" (or "blend"/"blending") should run the exact
     * state-vector coupling instead of the mean-field one. The mean-field coupling
     * rounds each stage's entry marginal to an integer state for a discrete stage
     * solver, which loses mass at every switch; the statevec coupling carries the
     * exit distribution itself and solves each sojourn in closed form, so for an
     * all-CTMC ensemble it is exact. It is chosen only when nothing the mean-field
     * coupling alone honours is in use: a stateDep or SMP method, compression, a
     * semi-Markov or absorbing stage, a non-Network stage, a non-CTMC stage solver,
     * or a queue-length reset other than the identity. Mirrors MATLAB
     * SolverENV.defaultResolvesToStatevec_.
     */
    private boolean defaultResolvesToStatevec() {
        String m = (options == null || options.method == null) ? "default" : options.method.toLowerCase();
        if (!("default".equals(m) || "blend".equals(m) || "blending".equals(m))) {
            return false;
        }
        if ((stateDepMethod != null && !stateDepMethod.isEmpty()) || SMPMethod || compression) {
            return false;
        }
        int E = getNumberOfModels();
        for (int e = 0; e < E; e++) {
            if (!(envModels[e] instanceof Network) || envModels[e] instanceof LayeredNetwork) {
                return false;
            }
            if (!(envSolvers[e] instanceof SolverCTMC)) {
                return false;
            }
            if (envObj.isSemiMarkovStage(e) || envObj.isAbsorbingStage(e)) {
                return false;
            }
        }
        Environment.ResetQueueLengthsFunction keep = Environment.keepResetPolicy();
        for (int e = 0; e < E; e++) {
            for (int h = 0; h < E; h++) {
                Environment.ResetQueueLengthsFunction f = resetFromMarginal[e][h];
                if (f != null && f != keep) {
                    return false;
                }
            }
        }
        return true;
    }

    // =====================================================================
    // State-vector analyzer (options.method='statevec').
    //
    // Carries the full per-stage state distribution across environment
    // switches instead of collapsing it to marginal mean queue lengths.
    // Mirrors matlab/src/solvers/ENV/solver_env_statevec_analyzer.m.
    // =====================================================================
    private void blendingStatevec() {
        init();
        int E = getNumberOfModels();
        svPre();
        int max_iter = options.iter_max;
        startTime = System.nanoTime();
        boolean hasConverged = false;
        for (int it = 1; it <= max_iter; it++) {
            for (int e = 0; e < E; e++) {
                svAnalyze(e);
            }
            svPost();
            if (svConverged()) {
                hasConverged = true;
                break;
            }
        }
        if (!hasConverged) {
            // Exiting on iter_max is a NON-convergence: the last iterate can be
            // far from the fixed point. Returning it silently is what makes a
            // wrong number indistinguishable from a right one.
            line_warning("SolverENV", "The statevec fixed point did not converge in options.iter_max=%d "
                    + "iterations; the returned solution is the last iterate and may be far from the fixed "
                    + "point. Raise options.iter_max, or loosen options.iter_tol only if the residual is "
                    + "already small.", max_iter);
        }
        svFinish();
    }

    // Build the per-stage generator, state space and metric-mapping data once,
    // and initialise the per-stage entry distributions.
    private void svPre() {
        int E = getNumberOfModels();
        svStages = new SvStage[E];
        piEnter = new Matrix[E];
        piExitDest = new Matrix[E][E];
        piTimeAvg = new Matrix[E];
        for (int e = 0; e < E; e++) {
            NetworkSolver solver_e = (NetworkSolver) envSolvers[e];
            SolverOptions opts_e = solver_e.options;
            // The sojourn is solved in closed form on the stage generator crossed with the holding-time
            // MMAP, which a semi-Markov stage does not have and an absorbing one does not leave.
            if (envObj.isSemiMarkovStage(e) || envObj.isAbsorbingStage(e)) {
                throw new LineUnsupportedException(ErrorId.unsupported("SemiMarkov"), String.format(
                        "The statevec analyzer needs a Markovian holding time in every stage, but stage %d is "
                        + "semi-Markov or absorbing. Use the default mean-field analyzer.", e));
            }
            SvStage st = new SvStage();
            if (solver_e instanceof SolverCTMC) {
                ResultCTMC r = Solver_ctmc.solver_ctmc(sn[e], opts_e);
                st.backend = "ctmc";
                st.Q = r.getQ();
                st.SS = r.getStateSpace();
                st.SSaggr = r.getStateSpaceAggr();
                st.arvRates = r.getArvRates();
                st.depRates = r.getDepRates();
                st.snE = r.getSn();
            } else if (solver_e instanceof SolverMAM) {
                Solver_mam_ldqbd_statevec.Ld ld = Solver_mam_ldqbd_statevec.solver_mam_ldqbd_ld(sn[e], opts_e);
                Solver_mam_ldqbd_statevec.Flat f = Solver_mam_ldqbd_statevec.solver_mam_ldqbd_flatten(ld);
                st.backend = "mam";
                st.Q = f.Q;
                st.ld = ld;
                st.levelOf = f.levelOf;
            } else {
                throw new RuntimeException(String.format("The statevec analyzer requires a SolverCTMC or SolverMAM "
                        + "inner solver, but environment stage %d uses %s.", e, solver_e.getClass().getSimpleName()));
            }
            svStages[e] = st;
        }
        svSeedEntryDistributions();
        piEnterPrev = piEnter.clone();
    }

    // Warm start. A stage's OWN stationary distribution is not a usable seed
    // here: a stage that is individually unstable or critical (arrival rate >=
    // its own service rate) has no stationary law at all, and
    // ctmc_solve_reducible then returns the stationary law of the TRUNCATED
    // generator, which piles mass against the truncation wall and whose mean
    // grows linearly with the cutoff (for a critical M/M/1 truncated at N it is
    // uniform, with mean N/2).
    //
    // The fixed point chained in svPost is exact -- it is the stationary
    // equation of the joint (queue,stage) chain,
    // phi_e = (sum_h phi_h q_he) (s_e I - Q_e)^-1 -- and it does contract to
    // the right answer from that seed, but the number of sweeps needed grows
    // with the cutoff. At a finite iter_max the reported result therefore
    // drifts further from the truth as the cutoff is RAISED, i.e. the natural
    // user response to a suspect number makes it worse.
    //
    // Seed instead from the environment-averaged generator sum_e probEnv(e)*Q_e,
    // which is positive recurrent exactly when the model is stable on average --
    // the regime in which the answer exists -- so its stationary law is
    // cutoff-independent. Averaging needs one common state space; when the
    // stages differ in size (resetStateFun is what bridges them) fall back to
    // the per-stage law, which is no worse than before.
    private void svSeedEntryDistributions() {
        int E = getNumberOfModels();
        boolean sameSpace = E > 1;
        for (int e = 1; e < E && sameSpace; e++) {
            sameSpace = svStages[e].Q.getNumRows() == svStages[0].Q.getNumRows();
        }

        Matrix shared = null;
        if (sameSpace) {
            double[] w = new double[E];
            double wsum = 0.0;
            boolean usable = envObj.probEnv != null && envObj.probEnv.getNumCols() >= E;
            for (int e = 0; e < E && usable; e++) {
                double pe = envObj.probEnv.get(0, e);
                if (!Double.isFinite(pe) || pe < 0.0) {
                    usable = false;
                } else {
                    wsum += pe;
                }
            }
            if (usable && wsum > 0.0) {
                for (int e = 0; e < E; e++) {
                    w[e] = envObj.probEnv.get(0, e) / wsum;
                }
            } else {
                // Stage probabilities unavailable or degenerate: weight equally.
                for (int e = 0; e < E; e++) {
                    w[e] = 1.0 / E;
                }
            }
            Matrix Qbar = svStages[0].Q.copy();
            Qbar.zero();
            for (int e = 0; e < E; e++) {
                Qbar = Qbar.add(w[e], svStages[e].Q);
            }
            shared = rowNormalizeNonneg(Ctmc_solve_reducible.ctmc_solve_reducible(Qbar).getLeft());
        }

        for (int e = 0; e < E; e++) {
            if (shared == null) {
                piEnter[e] = rowNormalizeNonneg(
                        Ctmc_solve_reducible.ctmc_solve_reducible(svStages[e].Q).getLeft());
            } else {
                piEnter[e] = shared.copy();
            }
        }
    }

    // Propagate the entry distribution of stage e through its sojourn and store
    // the per-destination exit distributions and the sojourn-end distribution.
    private void svAnalyze(int e) {
        int E = getNumberOfModels();
        SvStage st = svStages[e];
        Matrix Q = st.Q;
        Matrix pi0 = piEnter[e];

        // Deterministic sojourn option (off by default): the stage lasts exactly
        // its mean duration d_e, so the exit equals pi0*exp(Q*d_e) toward every
        // destination, and the blend uses the time average over [0,d_e].
        if (options.sojourn != null && options.sojourn.equalsIgnoreCase("deterministic")) {
            double d_e = Math.max(map_mean(envObj.holdTime[e]), 2.220446049250313e-16);
            Pair<Matrix, Matrix> ta = Ctmc_timeaverage.ctmc_timeaverage(pi0, Q, d_e);
            Matrix piAvg = ta.getLeft();
            Matrix piEx = ta.getRight();
            for (int h = 0; h < E; h++) {
                piExitDest[e][h] = (E0rate.get(e, h) > 0) ? piEx : null;
            }
            piTimeAvg[e] = piAvg;
            return;
        }

        // Exponential environment sojourn (every enabled transition from e is
        // Exp): the exit equals the time average given exactly by the resolvent
        // s*pi*(sI - Q)^{-1}, s = total exit rate, the same toward every dest.
        boolean expSojourn = true;
        for (int h = 0; h < E; h++) {
            if (E0rate.get(e, h) > 0 && !(envObj.env[e][h] instanceof Exp)) {
                expSojourn = false;
                break;
            }
        }
        if (expSojourn) {
            double s_e = 0.0;
            for (int h = 0; h < E; h++) {
                s_e += E0rate.get(e, h);
            }
            int d = Q.getNumRows();
            Matrix A = Matrix.eye(d).scale(s_e).sub(Q);
            Matrix piRes = pi0.mult(A.inv()).scale(s_e);
            for (int h = 0; h < E; h++) {
                piExitDest[e][h] = (E0rate.get(e, h) > 0) ? piRes : null;
            }
            piTimeAvg[e] = piRes;
            return;
        }

        // General Markovian (PH/Erlang) sojourn, in closed form. The stage state
        // and the holding-time MMAP H = {D0h, D1h, D1h_1..D1h_E} (mark h = switch
        // to h) evolve jointly on Q (+) D0h until the sojourn ends, so with
        // alpha = map_pie(D0h, D1h) the expected occupation of that product
        // chain is x = (pi0 (x) alpha) (-(Q (+) D0h))^{-1}. Its row sums over the
        // holding phases are the time average over the sojourn, and the mass
        // absorbed through mark h is X * (D1h_h * 1), the exit law toward h.
        MatrixCell H = envObj.holdTime[e];
        Matrix D0h = H.get(0);
        Matrix D1h = H.get(1);
        int p = D0h.getNumRows();
        int d = Q.getNumRows();
        Matrix alpha = map_pie(D0h, D1h);
        Matrix A = Q.kron(Matrix.eye(p)).add(Matrix.eye(d).kron(D0h)).scale(-1.0);
        Matrix x = pi0.kron(alpha).rightMatrixDivide(A);   // 1 x (d*p), state-major
        Matrix X = new Matrix(d, p);
        for (int i = 0; i < d; i++) {
            for (int j = 0; j < p; j++) {
                X.set(i, j, x.get(0, i * p + j));
            }
        }
        Matrix onesP = new Matrix(p, 1);
        onesP.ones();
        piTimeAvg[e] = rowNormalizeNonneg(X.mult(onesP).transpose());
        for (int h = 0; h < E; h++) {
            if (E0rate.get(e, h) <= 0) {
                piExitDest[e][h] = null;
                continue;
            }
            Matrix exitH = X.mult(H.get(2 + h).mult(onesP)).transpose();
            piExitDest[e][h] = (exitH.elementSum() > 0) ? rowNormalizeNonneg(exitH) : null;
        }
    }

    // Chain the entry distributions: carry each stage's exit distributions into
    // the stages they feed, weighted by the origin probabilities probOrig.
    private void svPost() {
        int E = getNumberOfModels();
        piEnterPrev = new Matrix[E];
        for (int e = 0; e < E; e++) {
            piEnterPrev[e] = (piEnter[e] != null) ? piEnter[e].copy() : null;
        }
        Matrix[] piEnterNew = new Matrix[E];
        for (int e = 0; e < E; e++) {
            int ns = svStages[e].Q.getNumRows();
            Matrix acc = new Matrix(1, ns);
            acc.zero();
            double wsum = 0.0;
            for (int h = 0; h < E; h++) {
                double po = envObj.probOrig.get(h, e);
                if (po > 0 && piExitDest[h][e] != null) {
                    Matrix pex = asRowVec(envObj.resetStateFun[h][e].reset(piExitDest[h][e]));
                    if (pex.length() != ns) {
                        throw new RuntimeException(String.format("resetStateFun[%d][%d] returned a %d-element vector "
                                + "but stage %d has %d states. Supply a resetStateFun[%d][%d] that maps the state "
                                + "space of stage %d onto that of stage %d.", h, e, pex.length(), e, ns, h, e, h, e));
                    }
                    acc = acc.add(po, pex);
                    wsum += po;
                }
            }
            if (wsum > 0) {
                acc.scaleEq(1.0 / wsum);
            } else {
                acc = piEnter[e].copy();
            }
            piEnterNew[e] = rowNormalizeNonneg(acc);
        }
        piEnter = piEnterNew;
    }

    // Converged when the max L1 change across all entry distributions over a
    // full cycle falls below iter_tol.
    private boolean svConverged() {
        int E = getNumberOfModels();
        if (piEnterPrev == null || piEnter == null) {
            return false;
        }
        double l1 = 0.0;
        for (int e = 0; e < E; e++) {
            Matrix a = piEnter[e];
            Matrix b = piEnterPrev[e];
            if (a == null || b == null || a.length() != b.length()) {
                return false;
            }
            double s = 0.0;
            for (int i = 0; i < a.length(); i++) {
                s += Math.abs(a.get(i) - b.get(i));
            }
            l1 = Math.max(l1, s);
        }
        if (Double.isNaN(l1) || Double.isInfinite(l1)) {
            return false;
        }
        return l1 < options.iter_tol;
    }

    // Environment-averaged blend: map each stage's sojourn-end distribution to
    // marginal metrics and weight by the stage probability probEnv.
    private void svFinish() {
        int E = getNumberOfModels();
        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        Matrix Qval = new Matrix(M, K); Qval.zero();
        Matrix Uval = new Matrix(M, K); Uval.zero();
        Matrix Tval = new Matrix(M, K); Tval.zero();
        for (int e = 0; e < E; e++) {
            Matrix piF = piTimeAvg[e];
            if (piF == null) {
                continue;
            }
            SvStage st = svStages[e];
            Matrix QN;
            Matrix UN;
            Matrix TN;
            if ("mam".equals(st.backend)) {
                Solver_mam_ldqbd_statevec.Avg a = Solver_mam_ldqbd_statevec.solver_mam_ldqbd_avg(st.ld, piF, st.levelOf);
                QN = a.QN; UN = a.UN; TN = a.TN;
            } else {
                Ctmc_avg_from_pi.Result r = Ctmc_avg_from_pi.ctmc_avg_from_pi(st.snE, piF, st.SS, st.SSaggr, st.arvRates, st.depRates);
                QN = r.QN; UN = r.UN; TN = r.TN;
            }
            double pe = envObj.probEnv.get(0, e);
            Qval = Qval.add(pe, QN);
            Uval = Uval.add(pe, UN);
            Tval = Tval.add(pe, TN);
        }
        this.result = new SolverResult();
        this.result.QN = Qval;
        this.result.UN = Uval;
        this.result.TN = Tval;
        Matrix RN = new Matrix(M, K); RN.zero();
        for (int i = 0; i < M; i++) {
            for (int k = 0; k < K; k++) {
                double tq = Tval.get(i, k);
                RN.set(i, k, tq > 0 ? Qval.get(i, k) / tq : 0.0);
            }
        }
        this.result.RN = RN;

        // A Cache reports on the NODE, not in Q/U/T; see aggregateCacheBlend.
        aggregateCacheBlend(E, K);
    }

    /**
     * Environment-blended cache hit/miss ratios written onto the stage-1
     * reference model. Mirrors the MATLAB aggregateCacheBlend_ in
     * solver_env_statevec_analyzer.m.
     *
     * <p>A Cache carries its result on the node object rather than in the
     * Q/U/T tables, so without this the caller reads getHitRatio() as unset and
     * the blend silently drops the answer the model is asked for.</p>
     *
     * @param E number of environment stages
     * @param K number of job classes
     */
    private void aggregateCacheBlend(int E, int K) {
        if (svStages == null || svStages.length == 0 || svStages[0] == null) {
            return;
        }
        if ("mam".equals(svStages[0].backend)) {
            return; // MAM backend has no enumerated cache state
        }
        NetworkStruct sn1 = svStages[0].snE;
        if (sn1 == null || sn1.statefulToNode == null || sn1.nodetype == null) {
            return;
        }
        List<Integer> cacheStateful = new ArrayList<Integer>();
        for (int isf = 0; isf < sn1.nstateful; isf++) {
            int ind = (int) sn1.statefulToNode.get(isf);
            if (sn1.nodetype.get(ind) == jline.lang.constant.NodeType.Cache) {
                cacheStateful.add(isf);
            }
        }
        if (cacheStateful.isEmpty()) {
            return;
        }
        Network refModel = (Network) envModels[0];
        for (int c = 0; c < cacheStateful.size(); c++) {
            int isf = cacheStateful.get(c);
            int ind = (int) sn1.statefulToNode.get(isf);
            double[] hitT = new double[K];
            double[] missT = new double[K];
            double[] dhitT = new double[K];
            boolean anyDelayed = false;
            for (int e = 0; e < E; e++) {
                Matrix piF = piTimeAvg[e];
                if (piF == null) {
                    continue;
                }
                SvStage st = svStages[e];
                if (st == null || st.depRates == null || st.snE == null) {
                    continue;
                }
                double[] pv = rowNormalizeNonnegArray(piF);
                Object statefulNode = st.snE.stateful.get(isf);
                Object npo = st.snE.nodeparam.get(statefulNode);
                if (!(npo instanceof CacheNodeParam)) {
                    continue;
                }
                CacheNodeParam cp = (CacheNodeParam) npo;
                if (cp.hitclass == null || cp.missclass == null) {
                    continue;
                }
                // Delayed hits depart in the HIT class, so the hit-class
                // departure rate is (true hits + delayed hits) and the exact
                // transition reward over this stage's generator splits it.
                Matrix dRate = null;
                if (cp.retrievalSystemCapacity > 0 && st.SS != null && st.Q != null) {
                    dRate = SolverCTMC.delayedHitRate(st.snE, ind, isf, st.SS,
                            rowNormalizeNonneg(piF), st.Q);
                }
                double w = envObj.probEnv.get(0, e);
                for (int k = 0; k < K; k++) {
                    if (cp.hitclass.length() <= k || cp.missclass.length() <= k) {
                        continue;
                    }
                    int hc = (int) cp.hitclass.get(k);
                    int mc = (int) cp.missclass.get(k);
                    // hitclass/missclass hold 0-BASED class indices with -1 for
                    // "no class", as elsewhere in the JAR (SnGetArvRFromTput).
                    // The MATLAB original is 1-based with 0 for "no class", so
                    // its `> 0` guard must not be carried over verbatim.
                    if (hc < 0 || hc >= K || mc < 0 || mc >= K) {
                        continue;
                    }
                    double hitRate = weightedDepRate(pv, st.depRates, isf, hc);
                    double dk = 0.0;
                    if (dRate != null && dRate.length() > k) {
                        dk = Math.min(dRate.get(k), hitRate);
                    }
                    if (dk > 0) {
                        anyDelayed = true;
                    }
                    hitT[k] += w * (hitRate - dk);
                    dhitT[k] += w * dk;
                    missT[k] += w * weightedDepRate(pv, st.depRates, isf, mc);
                }
            }
            Matrix hitVec = new Matrix(1, K);
            Matrix missVec = new Matrix(1, K);
            Matrix dhitVec = new Matrix(1, K);
            for (int k = 0; k < K; k++) {
                double tot = hitT[k] + missT[k] + dhitT[k];
                if (tot > 0) {
                    hitVec.set(0, k, hitT[k] / tot);
                    missVec.set(0, k, missT[k] / tot);
                    dhitVec.set(0, k, dhitT[k] / tot);
                } else {
                    hitVec.set(0, k, Double.NaN);
                    missVec.set(0, k, Double.NaN);
                    dhitVec.set(0, k, Double.NaN);
                }
            }
            jline.lang.nodes.Node node = refModel.getNodes().get(ind);
            if (node instanceof jline.lang.nodes.Cache) {
                ((jline.lang.nodes.Cache) node).setResultHitProb(hitVec);
                ((jline.lang.nodes.Cache) node).setResultMissProb(missVec);
                if (anyDelayed) {
                    ((jline.lang.nodes.Cache) node).setResultDelayedHitProb(dhitVec);
                }
            }
        }
    }

    /** pi . depRates[:, isf, k] over the enumerated state space. */
    private static double weightedDepRate(double[] pv, double[][][] depRates, int isf, int k) {
        double acc = 0.0;
        int n = Math.min(pv.length, depRates.length);
        for (int s = 0; s < n; s++) {
            acc += pv[s] * depRates[s][isf][k];
        }
        return acc;
    }

    /** Clamp negatives and renormalise, as a plain array. */
    private static double[] rowNormalizeNonnegArray(Matrix v) {
        Matrix r = rowNormalizeNonneg(v);
        double[] out = new double[r.length()];
        for (int i = 0; i < out.length; i++) {
            out[i] = r.get(i);
        }
        return out;
    }

    // ---- state-vector helpers ----
    private static Matrix rowNormalizeNonneg(Matrix v) {
        Matrix r = asRowVec(v);
        for (int i = 0; i < r.length(); i++) {
            if (r.get(i) < 0) {
                r.set(i, 0.0);
            }
        }
        double s = r.elementSum();
        if (s > 0) {
            r.divideEq(s);
        }
        return r;
    }

    private static Matrix asRowVec(Matrix v) {
        if (v.getNumRows() == 1) {
            return v.copy();
        }
        if (v.getNumCols() == 1) {
            return v.transpose();
        }
        // General: flatten in row-major order into a 1xN row.
        int n = v.length();
        Matrix r = new Matrix(1, n);
        for (int i = 0; i < n; i++) {
            r.set(0, i, v.get(i));
        }
        return r;
    }

    protected SolverResult analyze(int it, int e) {
        // Matching MATLAB SolverENV.analyze(): simply reset solver and get transient averages.
        // Initial state is set by pre() (iteration 1) or post() (subsequent iterations)
        // via initFromMarginal() on the ensemble model. A stage failure propagates, as there:
        // an empty stage result would be blended as if the stage held no jobs.
        this.envSolvers[e].reset();
        // Clear stale init_sol from previous FLD run. In MATLAB, solver_fluid_analyzer
        // receives options by value, so init_sol modifications are local. In JAR, the FCFS
        // convergence loop modifies this.options.init_sol directly. Without clearing,
        // initSol() would be skipped and the updated model state (from initFromMarginal)
        // would not be read.
        this.envSolvers[e].options.init_sol = new Matrix(0, 0);

        // Note: timespan is NOT adjusted here - getTranAvg() uses 30/minrate
        // when timespan is unset, matching MATLAB's getTranAvg.m behavior.
        //
        // ASK FOR THE POINTS THE SOJOURN WEIGHT NEEDS, as MATLAB's analyze_
        // and the native-python twin do. refineForCdf below still resamples
        // whatever grid comes back, but reading the quadrature grid off a
        // LINEAR interpolation of the integrator's steps is a first-order
        // error its own dense output does not have: it left this engine
        // 3.7e-4 from MATLAB on renv_fourstages_repairmen's Queue1 QLen
        // while every other codebase agreed to 1e-4. Set for THIS stage
        // solve and put back, since a stage solver's own getters must not
        // inherit it.
        double[] savedTranpoints = this.envSolvers[e].options.tranpoints;
        this.envSolvers[e].options.tranpoints = stageCdfGrid(e);
        EnvStagePrior prior = (stagePrior != null && e < stagePrior.length) ? stagePrior[e] : null;
        SolverResult mixed = null;
        try {
            if (prior != null && prior.probs.length > 1) {
                // A discrete stage entered from a fractional marginal: its transient is the mixture over the
                // mean-preserving prior, one stage solve per lattice state (MATLAB SolverENV.stagePriorTranAvg_).
                List<SolverResult> parts = new ArrayList<SolverResult>();
                for (Matrix nState : prior.states) {
                    initFromMarginalOf(envModels[e], nState);
                    this.envSolvers[e].reset();
                    this.envSolvers[e].options.init_sol = new Matrix(0, 0);
                    solverTranAvgOf(this.envSolvers[e]);
                    parts.add(this.envSolvers[e].result.deepCopy());
                }
                mixed = EnvStagePrior.mix(parts, prior.probs);
            } else {
                solverTranAvgOf(this.envSolvers[e]);
            }
        } finally {
            this.envSolvers[e].options.tranpoints = savedTranpoints;
        }

        // 'meancov' needs the WITHIN-STAGE covariance on top of the means. The fluid
        // methods that integrate one report it on the SAME grid as the mean, so it is
        // read off the result just produced rather than asked for again. A stage solver
        // that carries a first moment only says so through supportsTransientVariance,
        // and the coupling then keeps the timing variance of the sojourn alone.
        cacheStageQCov(e);

        // see _kb/06-solver-catalog.md (JAR-only implementation notes: per-iteration result deep copy)
        SolverResult stageResult = (mixed != null) ? mixed : this.envSolvers[e].result.deepCopy();

        // Set QN/UN/TN to entry state (first time point) for convergence checking.
        // Matching MATLAB converged(): compares Qik.metric(1) which is the t=0 value.
        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        if (stageResult.QNt != null) {
            stageResult.QN = new Matrix(M, K);
            stageResult.UN = new Matrix(M, K);
            stageResult.TN = new Matrix(M, K);
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    if (stageResult.QNt[i] != null && stageResult.QNt[i][k] != null) {
                        stageResult.QN.set(i, k, stageResult.QNt[i][k].get(0, 0));
                    }
                    if (stageResult.UNt != null && stageResult.UNt[i] != null && stageResult.UNt[i][k] != null) {
                        stageResult.UN.set(i, k, stageResult.UNt[i][k].get(0, 0));
                    }
                    if (stageResult.TNt != null && stageResult.TNt[i] != null && stageResult.TNt[i][k] != null) {
                        stageResult.TN.set(i, k, stageResult.TNt[i][k].get(0, 0));
                    }
                }
            }
        }
        return stageResult;
    }

    private void sanityCheck(SolverResult iterativeResult, int e) {
        int M = iterativeResult.QN.getNumRows();
        int K = iterativeResult.QN.getNumCols();
        double N = sn[0].nclosedjobs;
        for (int k = 0; k < K; k++) {
            boolean invalid = false;
            for (int m = 0; m < M; m++) {
                double u = iterativeResult.UN.get(m, k);
                if (u < 0 || u > ServerNum.get(k).get(m, e)) {
                    invalid = true;
                    break;
                }
            }
            if (invalid) {
                for (int m = 0; m < M; m++ ) {
                    double u = iterativeResult.UN.get(m, k);
                    iterativeResult.UN.set(m, k, max(min(u, 1), 0));
                }
            }

            invalid = false;
            for (int m = 0; m < M; m++) {
                    double l = iterativeResult.QN.get(m, k);
                    if (l < 0) {
                        invalid = true;
                        break;
                    }
            }
            Matrix QSameClass = iterativeResult.QN.getColumn(k);
            if (QSameClass.elementSum() > sn[0].njobs.get(0, k)) {
                invalid = true;
            }
            if (invalid) {
                for (int m = 0; m < M; m++ ) {
                    double l = iterativeResult.QN.get(m, k);
                    double Nk = sn[e].njobs.get(0, k);
                    iterativeResult.QN.set(m, k, max(min(l, Nk), 0));
                }
            }
        }


        for (int k = 0; k < K; k++) {
            double Nk = sn[0].njobs.get(0, k);
            // Only scale for closed classes (finite population)
            if (!Double.isFinite(Nk)) {
                continue;
            }
            double colSum = iterativeResult.QN.getColumn(k).elementSum();
            if (colSum > 0 && colSum != Nk) {
                double scale = Nk / colSum;
                for (int m = 0; m < M; m++) {
                    iterativeResult.QN.set(m, k, iterativeResult.QN.get(m, k) * scale);
                }
            }
        }
    }

    private Matrix getXiMin(Matrix xi, double si) {
        Matrix result = new Matrix(1, xi.getNumCols());
        for (int i = 0; i < xi.getNumCols(); i++) {
            result.set(0,  i, min(xi.get(0, i), si));
        }
        return result;
    }

    public CTMCResult runAnalyzerByCTMC() {
        line_debug(options.verbose, "ENV: running CTMC-based analyzer for random environment");
        init();
        int E = getNumberOfModels();
        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        Matrix[] InfgenMatrices = new Matrix[E];
        MatrixCell stateSpace = new MatrixCell(E);
        for (int e = 0; e < E; e++) {
            Network network = (Network) envModels[e];
            SolverCTMC solverCTMC = new SolverCTMC(network, this.options);
            SolverCTMC.generatorResult generatorResult = solverCTMC.getGenerator();
            CTMCResult ctmcResult = (CTMCResult) solverCTMC.result;
            InfgenMatrices[e] = ctmcResult.infGen;
            stateSpace.set(e, ctmcResult.spaceAggr);
        }
        int states = InfgenMatrices[0].getNumRows();
        Matrix Egen = new Matrix(E0);
        Matrix Q = new Matrix(E*states, E*states);
        for (int e = 0; e < E; e++) {
           for (int h = 0; h < E; h++) {
               if (e == h) {
                   Matrix block = InfgenMatrices[e];
                   Matrix identity = Matrix.eye(states);
                   identity.scaleEq(Egen.get(e, e));
                   block.subEq(identity);
                     for (int i = 0; i < states; i++) {
                          for (int j = 0; j < states; j++) {
                            Q.set(e * states + i, h * states + j, block.get(i, j));
                          }
                     }
               }
               else {
                   // Environment transitions are state-independent: rate Egen[e,h]
                   // applied uniformly to all system states (diagonal block = Egen[e,h] * I)
                   for (int i = 0; i < states; i++) {
                       Q.set(e * states + i, h * states + i, Egen.get(e, h));
                   }
               }

           }
        }

        Matrix combinedInfGen = ctmc_makeinfgen(Q);
        Matrix pi = ctmc_solve(combinedInfGen);
        Matrix QN = new Matrix(M, K);
        Matrix UN = new Matrix(M, K);
        Matrix TN = new Matrix(M, K);

        for (int e = 0; e < E; e++) {
            for (int state = 0; state < states; state++) {
                double p = pi.get(0, e * states + state);
                for (int m = 0; m < M; m++) {
                    // Compute total jobs at station m in this state
                    double nTotal = 0;
                    for (int r = 0; r < K; r++) {
                        nTotal += stateSpace.get(e).get(state, m * K + r);
                    }
                    double c = ServerNum.get(0).get(m, e); // nservers at station m

                    for (int k = 0; k < K; k++) {
                        double prob = stateSpace.get(e).get(state, m * K + k);
                        QN.set(m, k, QN.get(m, k) + p * prob);

                        if (Double.isInfinite(c)) {
                            // Infinite-server (Delay): UN = QN, TN = n_k * mu_k
                            UN.set(m, k, UN.get(m, k) + p * prob);
                            TN.set(m, k, TN.get(m, k) + p * prob * SRates.get(k).get(m, e));
                        } else {
                            // Finite-server (PS): apply capacity sharing factor
                            double scaling = (nTotal > 0) ? min(nTotal, c) / nTotal : 0;
                            TN.set(m, k, TN.get(m, k) + p * prob * SRates.get(k).get(m, e) * scaling);
                            double uContrib = (nTotal > 0) ? prob * min(nTotal, c) / (nTotal * c) : 0;
                            UN.set(m, k, UN.get(m, k) + p * uContrib);
                        }
                    }
                }
            }
        }
        CTMCResult result = new CTMCResult();
        result.QN = QN;
        result.UN = UN;
        result.TN = TN;
        result.infGen = Q;
        return result;
    }

    public final NetworkAvgTable getAvgTable() {
        return getAvgTable(this.options);
    }

    public final NetworkAvgTable getAvgTable(SolverOptions options, boolean keepDisabled) {
        return jline.io.LineResultRecorder.around(this, "avg", () -> getAvgTableImpl(options, keepDisabled));
    }

    /**
     * Body of {@link #getAvgTable(SolverOptions, boolean)}, split out so {@link jline.io.LineResultRecorder}
     * sees what the getter RETURNED. The JAVA cross-codebase parity row is
     * measured from that rather than from what an example printed.
     */
    protected final NetworkAvgTable getAvgTableImpl(SolverOptions options, boolean keepDisabled) {

        AvgTable avgTable = this.getEnsembleAvg();
        Matrix QN = this.result.QN;
        Matrix UN = this.result.UN;
        Matrix TN = this.result.TN;

        int M = QN.getNumRows();
        int K = QN.getNumCols();

        NetworkAvgTable networkAvgTable;

        if (QN.isEmpty()) {
            throw new RuntimeException(
                    "Unable to compute results and therefore unable to print AvgTable.");
        }

        List<Double> Qval = new ArrayList<>();
        List<Double> Uval = new ArrayList<>();
        List<Double> Residval = new ArrayList<>();
        List<Double> ArvR = new ArrayList<>();
        List<Double> Tval = new ArrayList<>();
        List<Double> respTVal = new ArrayList<>();
        List<String> className = new ArrayList<>();
        List<String> stationName = new ArrayList<>();
        if (!keepDisabled) {
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    if (QN.get(i, k) + UN.get(i, k) + TN.get(i, k) > 0) {
                        Qval.add(QN.get(i, k));
                        Uval.add(UN.get(i, k));
                        // ENV computes neither, as MATLAB getEnsembleAvg returns R and A as NaN: a 0 here read as a measured value.
                        Residval.add(Double.NaN);
                        ArvR.add(Double.NaN);
                        Tval.add(TN.get(i, k));
                        if (TN.get(i, k) == 0 && QN.get(i, k) == 0) {
                            respTVal.add(0.0);
                        }
                        else if (TN.get(i, k) == 0) {
                            respTVal.add(Inf);
                        } else {
                            respTVal.add(QN.get(i, k) / TN.get(i, k));
                        }
                        className.add(sn[0].jobclasses.get(k).getName());
                        stationName.add(sn[0].stations.get(i).getName());
                    }
                }
            }
            networkAvgTable = new NetworkAvgTable(Qval, Uval, respTVal, Residval, ArvR, Tval);
        } else {
            networkAvgTable = (NetworkAvgTable) avgTable;
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    className.add(sn[0].jobclasses.get(k).getName());
                    stationName.add(sn[0].stations.get(i).getName());
                }
            }
        }

        // ENV defaults verbose to SILENT to mute the ensemble progress log; that must not
        // also mute an explicitly requested print(), which MATLAB/Python always emit.
        SolverOptions tableOptions = options.copy();
        if (tableOptions.verbose == VerboseLevel.SILENT) {
            tableOptions.verbose = VerboseLevel.STD;
        }
        networkAvgTable.setOptions(tableOptions);
        networkAvgTable.setClassNames(className);
        networkAvgTable.setStationNames(stationName);
        return networkAvgTable;
    }

    public final NetworkAvgTable getAvgTable(SolverOptions options) {
        boolean keepDisabled = false;
        return getAvgTable(options, keepDisabled);
    }

    // Return table of average station metrics
    // TODO: this method should be based on getAvgTable and return an appropriate table class
    /**
     * Prints the average metrics table for all stations and job classes.
     *
     * @param keepDisabled If true, includes disabled/inactive entries (0-valued metrics).
     */
    public void printAvgTable(boolean keepDisabled) {

        NetworkAvgTable networkAvgTable = this.getAvgTable(this.options, keepDisabled);
        Matrix QN = this.result.QN;

        if (QN.isEmpty()) {
            throw new RuntimeException(
                    "Unable to compute results and therefore unable to print AvgTable.");
        }

        List<Double> Qval = networkAvgTable.get(0);
        List<Double> Uval = networkAvgTable.get(1);
        List<Double> Tval = networkAvgTable.get(5);
        List<Double> respTVal = networkAvgTable.get(2);
        List<String> className = networkAvgTable.getClassNames();
        List<String> stationName = networkAvgTable.getStationNames();

            System.out.printf(
                    "\n%-12s\t %-12s\t %-10s\t %-10s\t %-10s\t %-10s",
                    "Station", "JobClass", "QLen", "Util", "RespT", "Tput");
            System.out.println(
                    "\n------------------------------------------------------------------------------");
            NumberFormat nf = NumberFormat.getNumberInstance();
            nf.setMinimumFractionDigits(5);
            for (int i = 0; i < stationName.size(); i++) {
                System.out.format(
                        "%-12s\t %-12s\t %-10s\t %-10s\t %-10s\t %-10s\n",
                        stationName.get(i),
                        className.get(i),
                        nf.format(Qval.get(i)),
                        nf.format(Uval.get(i)),
                        nf.format(respTVal.get(i)),
                        nf.format(Tval.get(i)));
            }
            System.out.println(
                    "------------------------------------------------------------------------------");
    }

    public void printAvgTable() {
        boolean keepDisabled = false;
        this.printAvgTable(keepDisabled);
    }

    @Override
    public void runAnalyzer() {
        // Propagate solver verbose level to global
        if (this.options != null) {
            GlobalConstants.Verbose = options.verbose;
        }
        line_debug(options.verbose, String.format("ENV runAnalyzer: method=%s, iter_max=%d",
            options.method != null ? options.method : "default", options.iter_max));
        if ("occupation".equalsIgnoreCase(options.method)) {
            // iterate() arms its own budget frame; this path bypasses it
            try (jline.util.LineTimeout.Scope tmo = armTimeout()) {
                solveEnvOccupation();
                flagTimeout(tmo);
            }
            return;
        }
        iterate();
        harvestCacheResults();
    }

    /**
     * Publish the cache surface as a RESULT, beside Q/U/T.
     * <p>
     * Every coupling writes its blend onto the stage-1 reference model's Cache
     * nodes, which is the right place for a caller that owns that model. A
     * caller that does NOT (mapEnvApprox builds the ensemble from a throwaway
     * copy) has no way to read it back, so harvest it here, at the single
     * funnel every coupling passes through, keyed by node NAME.
     *
     * @see CacheResultRecord
     */
    private void harvestCacheResults() {
        if (this.result == null) {
            this.result = new SolverResult();
        }
        this.result.cacheResults = null;
        if (envModels == null || envModels.length == 0 || !(envModels[0] instanceof Network)) {
            return;
        }
        Network ref = (Network) envModels[0];
        List<CacheResultRecord> recs = new ArrayList<CacheResultRecord>();
        for (int i = 0; i < ref.getNodes().size(); i++) {
            jline.lang.nodes.Node node = ref.getNodes().get(i);
            if (!(node instanceof jline.lang.nodes.Cache)) {
                continue;
            }
            jline.lang.nodes.Cache cacheNode = (jline.lang.nodes.Cache) node;
            CacheResultRecord rec = new CacheResultRecord(cacheNode.getName(), i);
            rec.hitprob = cacheNode.getHitRatio();
            rec.missprob = cacheNode.getMissRatio();
            rec.delayedhitprob = cacheNode.getDelayedHitRatio();
            rec.hitproblist = cacheNode.getHitRatioByList();
            recs.add(rec);
        }
        if (!recs.isEmpty()) {
            this.result.cacheResults = recs;
        }
    }

    /**
     * The cache surface this environment solve produced, one record per Cache
     * node, or null when it reached none. Runs the analyzer if it has not run.
     *
     * @return the per-cache records, or null
     */
    public List<CacheResultRecord> getAvgCacheResults() {
        if (this.result == null || this.result.QN == null || this.result.QN.isEmpty()) {
            getEnsembleAvg();
        }
        return (this.result == null) ? null : this.result.cacheResults;
    }

    /**
     * Returns the network structures for all stages in the environment.
     * Each element in the returned array corresponds to a stage's network structure.
     *
     * @return Array of NetworkStruct objects, one for each stage
     */
    public NetworkStruct[] getStruct() {
        int E = getNumberOfModels();
        NetworkStruct[] envsn = new NetworkStruct[E];
        for (int e = 0; e < E; e++) {
            envsn[e] = envStructOf(envModels[e]);
        }
        return envsn;
    }

    /**
     * Returns the list of valid solution methods supported by this solver.
     * Currently only supports the "default" method.
     *
     * @return Array of method names
     */
    public String[] listValidMethods() {
        // The names and their order are this solver's row of the method registry
        // (doc/line-methods.json, MethodRegistry).
        return MethodRegistry.methods("ENV").toArray(new String[0]);
    }

    /**
     * MATLAB applyCompression: replace the environment by its Courtois macro-state aggregate when a partition merges
     * stages. Each macro stage is a copy of its first micro network at pmicro-weighted average rates, and macro arcs
     * are exponential at the aggregated rates, as C++ env_compress builds them.
     */
    private void applyCompression() {
        int E = getNumberOfModels();
        Matrix rates = new Matrix(E, E);
        for (int i = 0; i < E; i++) {
            for (int j = 0; j < E; j++) {
                Distribution d = envObj.env[i][j];
                rates.set(i, j, (d instanceof Markovian) ? ((Markovian) d).getRate() : 0.0);
            }
        }
        Matrix Q = ctmc_makeinfgen(rates);
        MatrixCell MS = choosePartition(E, Q);
        if (MS == null || MS.size() >= E) {
            Ecompress = E;
            return; // no merge: keep the exact chain, the Courtois vector of a singleton partition is approximate
        }
        int Ec = MS.size();
        Ecompress = Ec;
        Compression_result cr = ctmc_decompose(Q, MS, options);
        if (cr.eps > cr.epsMax) {
            line_warning("SolverENV", "Environment cannot be effectively compressed (eps > epsMax).");
        }
        double[] pMacro = new double[Ec];
        double[] pmicro = new double[E];
        for (int i = 0; i < Ec; i++) {
            int[] blk = MS.get(i).toIntArray1D();
            for (int s : blk) pMacro[i] += cr.p.get(s);
            for (int s : blk) pmicro[s] = pMacro[i] > 0 ? cr.p.get(s) / pMacro[i] : 0.0;
        }
        double[][] macroRate = new double[Ec][Ec];
        for (int i = 0; i < Ec; i++) {
            for (int j = 0; j < Ec; j++) {
                for (int mi : MS.get(i).toIntArray1D()) {
                    for (int mj : MS.get(j).toIntArray1D()) {
                        macroRate[i][j] += pmicro[mi] * rates.get(mi, mj);
                    }
                }
            }
        }
        Matrix newEmbweight = new Matrix(Ec, Ec);
        for (int e = 0; e < Ec; e++) {
            double sum = 0.0;
            for (int h = 0; h < Ec; h++) {
                if (h != e) sum += pMacro[h] * macroRate[h][e];
            }
            for (int k = 0; k < Ec; k++) {
                if (k != e && sum > 0) newEmbweight.set(k, e, pMacro[k] * macroRate[k][e] / sum);
            }
        }

        int M = sn[0].nstations;
        int K = sn[0].nclasses;
        Environment envC = new Environment(envObj.getName() + "-compressed", Ec);
        Model[] macroModels = new Model[Ec];
        Solver[] macroSolvers = new Solver[Ec];
        for (int i = 0; i < Ec; i++) {
            int[] blk = MS.get(i).toIntArray1D();
            int first = blk[0];
            Network net = ((Network) envModels[first]).copy();
            for (int m = 0; m < M; m++) {
                Station st = net.getStations().get(m);
                if (!(st instanceof jline.lang.nodes.Queue) && !(st instanceof jline.lang.nodes.Delay)) continue;
                for (int k = 0; k < K; k++) {
                    double rateSum = 0.0;
                    for (int s : blk) rateSum += pmicro[s] * sn[s].rates.get(m, k);
                    if (rateSum > 0) ((ServiceStation) st).setService(net.getClasses().get(k), new Exp(rateSum));
                }
            }
            net.refreshStruct(true);
            macroModels[i] = net;
            macroSolvers[i] = stageSolverLike(envSolvers[first], net);
            envC.addStage(i, envObj.getStageName(first) + "+", envObj.getStageType(first), net);
        }
        for (int i = 0; i < Ec; i++) {
            int fi = MS.get(i).toIntArray1D()[0];
            for (int j = 0; j < Ec; j++) {
                if (i != j && macroRate[i][j] > 0) {
                    int fj = MS.get(j).toIntArray1D()[0];
                    Environment.ResetQueueLengthsFunction rq = resetFromMarginal[fi][fj] != null ? resetFromMarginal[fi][fj] : q -> q;
                    envC.addTransition(i, j, new Exp(macroRate[i][j]), rq, resetEnvRates[fi][fj]);
                }
            }
        }
        envC.init();
        envC.probEnv = new Matrix(pMacro).transpose(); // a row, as Environment.init leaves it
        envC.probOrig = newEmbweight;
        cr.pMacro = new Matrix(pMacro).transpose();
        compressionResult = cr;

        uncompressed = new Object[]{envObj, envModels, envSolvers, ensemble, solvers, sn, resetFromMarginal, resetEnvRates};
        envObj = envC;
        envModels = macroModels;
        envSolvers = macroSolvers;
        ensemble = envC.getEnsemble().toArray(new Network[0]);
        solvers = new NetworkSolver[Ec];
        sn = new NetworkStruct[Ec];
        resetFromMarginal = new Environment.ResetQueueLengthsFunction[Ec][Ec];
        resetEnvRates = new Environment.ResetEnvRatesFunction[Ec][Ec];
        for (int e = 0; e < Ec; e++) {
            sn[e] = envStructOf(envModels[e]);
            System.arraycopy(envC.resetQLFun[e], 0, resetFromMarginal[e], 0, Ec);
            System.arraycopy(envC.resetEnvRatesFun[e], 0, resetEnvRates[e], 0, Ec);
        }
    }

    /** A stage solver of the same class and options as proto, for a macro-state network. */
    private static Solver stageSolverLike(Solver proto, Network net) {
        try {
            return proto.getClass().getConstructor(Network.class, SolverOptions.class).newInstance(net, proto.options);
        } catch (ReflectiveOperationException ex) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "SolverENV compression: cannot rebuild a " + proto.getClass().getSimpleName() + " for a macro-state network.");
        }
    }

    /** Partition search of MATLAB applyCompression; null when no merge improves on the singletons. */
    private MatrixCell choosePartition(int E, Matrix E0) {
        MatrixCell MS;
        if (E <= 10) {
            MS = findBestPartition(E0);
        } else {
            int B = 3;
            // Alpha parameter for Courtois decomposition - controls the coupling threshold
            // Smaller values allow weaker coupling between groups (default: 0.01)
            double alpha = (options.config != null && options.config.env_alpha != null) ?
                           options.config.env_alpha : 0.01;
            List<MatrixCell> beam = new ArrayList<>();
            {
                MatrixCell singletons = new MatrixCell(E);
                for (int i = 0; i < E; i++) {
                    singletons.set(i, new Matrix(new int[]{i}));
                }
                beam.add(singletons);
            }
            MatrixCell bestSeen = beam.get(0);
            double bestEps = ctmc_decompose(E0, bestSeen, options).eps;

            for (int depth = 1; depth < E; depth++) {
                List<Pair<MatrixCell, Double>> candidates = new ArrayList<>();
                for (MatrixCell ms : beam) {
                    List<Set<Integer>> blocks = new ArrayList<>();
                    for (int b = 0; b < ms.size(); b++) {
                        double[][] rows = ms.get(b).toArray2D();
                        Set<Integer> s = new HashSet<>();
                        for (double[] row : rows) {
                            s.add((int) row[0]);
                        }
                        blocks.add(s);
                    }
                    for (int i = 0; i < blocks.size(); i++) {
                        for (int j = i + 1; j < blocks.size(); j++) {
                            List<Set<Integer>> trial = new ArrayList<>();
                            for (int k = 0; k < blocks.size(); k++) {
                                if (k == i) {
                                    Set<Integer> merged = new HashSet<>(blocks.get(i));
                                    merged.addAll(blocks.get(j));
                                    trial.add(merged);
                                } else if (k != j) {
                                    trial.add(new HashSet<>(blocks.get(k)));
                                }
                            }
                            MatrixCell child = new MatrixCell(trial.size());
                            for (int k = 0; k < trial.size(); k++) {
                                int[] idx = trial.get(k).stream().mapToInt(x -> x).toArray();
                                child.set(k, new Matrix(idx));
                            }
                            Compression_result cr = ctmc_decompose(E0, child, options);
                            double epsChild = cr.eps;
                            double epsMaxChild = cr.epsMax;

                            double cost = epsChild - epsMaxChild + alpha * depth;
                            if (epsChild == 0) {
                                continue;
                            }
                            candidates.add(new Pair<>(child, cost));
                            if (cost < bestEps) {
                                bestEps  = cost;
                                bestSeen = child;
                            }
                        }
                    }
                }
                candidates.sort(Comparator.comparingDouble(Pair::getRight));
                beam.clear();
                for (int i = 0; i < Math.min(B, candidates.size()); i++) {
                    beam.add(candidates.get(i).getLeft());
                }
            }
            MS = bestSeen;
        }

        return MS;
    }

    /** MATLAB findBestPartition: the single pairwise merge that most lowers the NCD index, or null when none does. */
    private MatrixCell findBestPartition(Matrix E0) {
        int E = getNumberOfModels();
        MatrixCell singletons = new MatrixCell(E);
        for (int i = 0; i < E; i++) {
            singletons.set(i, new Matrix(new int[]{i}));
        }
        double bestEps = ctmc_decompose(E0, singletons, options).eps;
        MatrixCell bestMS = null;
        if (Double.isNaN(bestEps)) {
            return null;
        }
        for (int i = 0; i < E; i++) {
            for (int j = i + 1; j < E; j++) {
                MatrixCell testMS = new MatrixCell(E - 1);
                int idx = 0;
                for (int k = 0; k < E; k++) {
                    if (k == i) {
                        testMS.set(idx++, new Matrix(new int[]{i, j}));
                    } else if (k != j) {
                        testMS.set(idx++, new Matrix(new int[]{k}));
                    }
                }
                double testEps = ctmc_decompose(E0, testMS, options).eps;
                if (!Double.isNaN(testEps) && testEps < bestEps) {
                    bestEps = testEps;
                    bestMS = testMS;
                }
            }
        }
        return bestMS;
    }

    public static Compression_result ctmc_courtois(Matrix Q, MatrixCell MS, double q) {
        Matrix v = new Matrix(Q.getNumRows(), 1);
        // fill v with the ordered macro-states
        int index = 0;
        for (int i = 0; i < MS.size(); i++) {
            Matrix macroState = MS.get(i);
            for (int j = 0; j < macroState.getNumRows(); j++) {
                v.set(index++, macroState.get(j, 0));
            }
        }
        Matrix Qperm = Q.getSubMatrix(v, v);
        Matrix Qdec = new Matrix(Qperm);
        int procRows = 0;
        for (int i = 0; i < MS.size(); i++) {
            int subSize = MS.get(i).getNumRows();
            if (procRows > 0) {
                // fill the left part of the diagonal with zeros
                for (int subrow = procRows; subrow < procRows + subSize; subrow++) {
                    for (int subcol = 0; subcol < procRows; subcol++) {
                        Qdec.set(subrow, subcol, 0.0);
                    }
                }
            }
            // fill the right part of the diagonal with zeros
            for (int subrow = procRows; subrow < procRows + subSize; subrow++) {
                for (int subcol = procRows + subSize; subcol < Q.getNumCols(); subcol++) {
                    Qdec.set(subrow, subcol, 0.0);
                }
            }
            procRows += subSize;
        }
        Qdec = ctmc_makeinfgen(Qdec);

        // Compute NCD Error Index
        Matrix epsC = Qperm.sub(Qdec);
        Matrix C = new Matrix(epsC);
        double eps = 0;

        // apply randomization coefficient
        Matrix P = new Matrix(Qperm.getNumRows(), Qperm.getNumCols());
        Qperm.divide(q, P, true);
        P.addEq(Matrix.eye(Qperm.getNumRows()));

        Matrix A = new Matrix(P);
        procRows = 0;
        for (int i = 0; i < MS.size(); i++) {
            int subSize = MS.get(i).getNumRows();
            if (procRows > 0) {
                for (int subrow = procRows; subrow < procRows + subSize; subrow++) {
                    for (int subcol = 0; subcol < procRows; subcol++) {
                        A.set(subrow, subcol, 0.0);
                    }
                }
            }
            for (int subrow = procRows; subrow < procRows + subSize; subrow++) {
                for (int subcol = procRows + subSize; subcol < Q.getNumCols(); subcol++) {
                    A.set(subrow, subcol, 0.0);
                }
            }
            procRows+= subSize;
        }
        Matrix B = P.sub(A);
        for (int i = 0; i < B.getNumRows(); i++) {
            double eleSum = B.getRow(i).elementSum();
            if (eleSum > eps) {
                eps = eleSum;
            }
        }

        // Compute epsMAX
        // We normalize A by changing the diagonal elements
        procRows = 0;
        for (int i = 0; i < MS.size(); i++) {
            int subSize = MS.get(i).getNumRows();
            for (int subrow = procRows; subrow < procRows + subSize; subrow++) {
                double diagSum = 0.0;
                for (int subcol = procRows; subcol < procRows + subSize; subcol++) {
                    if (subrow != subcol) {
                        diagSum += A.get(subrow, subcol);
                    }
                }
                A.set(subrow, subrow, 1.0 - diagSum);
            }
            procRows += subSize;
        }

        // Compute epsMAX: second-largest eigenvalue per macro-block
        procRows = 0;
        Matrix eigMS = Matrix.zeros(MS.size(), 1);
        for (int i = 0; i < MS.size(); i++) {
            int subSize = MS.get(i).getNumRows();
            int[] idxArr = new int[subSize];
            for (int j = 0; j < subSize; j++) {
                idxArr[j] = procRows + j;
            }
            Matrix idxMat = new Matrix(idxArr);
            Matrix subP = A.getSubMatrix(idxMat, idxMat);
            Ret.Eigs eigenvalue = subP.eigval();
            if (eigenvalue.values.getNumCols() > 1) {
                eigenvalue.values.absEq();
                Matrix sortedValues = eigenvalue.values.sort();
                double secondLargest = sortedValues.get( 0, sortedValues.getNumCols() - 2);
                eigMS.set(i, 0, secondLargest);
            } else {
                eigMS.set(i, 0, 0.0);
            }
            procRows += subSize;
        }
        double epsMax = (1 - eigMS.elementMax()) / 2;

        // Compute Microprobabilities
        Matrix pmicro = Matrix.zeros(Q.getNumRows(), 1);
        procRows = 0;
        for (int i = 0; i < MS.size(); i++) {
            int subSize = MS.get(i).getNumRows();
            int[] idxArr = new int[subSize];
            for (int j = 0; j < subSize; j++) {
                idxArr[j] = procRows + j;
            }
            Matrix idxMat = new Matrix(idxArr);
            Matrix subP = A.getSubMatrix(idxMat, idxMat);
            Matrix subPmicro = dtmc_solve(subP);
            for (int j = 0; j < subPmicro.getNumCols(); j++) {
                pmicro.set(procRows + j, 0, subPmicro.get(0, j));
            }
            procRows += subSize;
        }

        // Compute Macroprobabilities
        Matrix G = Matrix.zeros(MS.size(), MS.size());
        procRows = 0;
        for (int i = 0; i < MS.size(); i++) {
            int procCols = 0;
            int subSize = MS.get(i).getNumRows();
            for (int j = 0; j < MS.size(); j++) {
                if (i != j) {
                    double GammaIJ = G.get(i, j);
                    for (int iState = 0; iState < subSize; iState++) {
                        for (int jState = 0; jState < MS.get(j).getNumRows(); jState++) {
                            GammaIJ += pmicro.get(procRows + iState, 0) * P.get(procRows + iState, procCols + jState);
                        }
                    }
                    G.set(i, j, GammaIJ);
                }
                procCols += MS.get(j).getNumRows();
            }
            procRows += subSize;
        }

        // now deal with diagonal elements
        for (int i = 0; i < MS.size(); i++) {
            double GammaSum = 0.0;
            for (int j = 0; j < MS.size(); j++) {
                if (i != j) {
                    GammaSum += G.get(i, j);
                }
            }
            G.set(i, i, 1.0 - GammaSum);
        }

        // Calculate the approximate steady-state probability vector
        Matrix pMacro = dtmc_solve(G);
        Matrix p = new Matrix(Q.getNumRows(), 1);
        procRows = 0;
        for (int i = 0; i < MS.size(); i++) {
            int subSize = MS.get(i).getNumRows();
            for (int j = 0; j < subSize; j++) {
                p.set(procRows + j, 0, pMacro.get(0, i) * pmicro.get(procRows + j, 0));
            }
            procRows += subSize;
        }

        Matrix pOut = new Matrix(p.getNumRows(), 1);
        for (int i = 0; i < v.getNumRows(); i++) {
            pOut.set((int) v.get(i, 0), 0, p.get(i, 0));
        }
        p = pOut;
        return new Compression_result(p, Qperm, Qdec, eps, epsMax, P, B, C, q, pMacro, G, pmicro);
    }

    public static Compression_result ctmc_courtois(Matrix Q, MatrixCell MS) {
        Matrix v = new Matrix(Q.getNumRows(), 1);
        int index = 0;
        for (int i = 0; i < MS.size(); i++) {
            Matrix macroState = MS.get(i);
            for (int j = 0; j < macroState.getNumRows(); j++) {
                v.set(index++, macroState.get(j, 0));
            }
        }
        Matrix Qperm = Q.getSubMatrix(v, v);
        Matrix AbsQperm = new Matrix(Qperm);
        AbsQperm.absEq();
        double q = 1.05 * AbsQperm.elementMax();
        return ctmc_courtois(Q, MS, q);
    }

    /**
     * Perform CTMC decomposition using the configured method.
     * Uses options.config.da to select the decomposition algorithm:
     *   'courtois'  - Courtois decomposition (default)
     *   'kms'       - Koury-McAllister-Stewart method
     *   'takahashi' - Takahashi's method
     *   'multi'     - Multigrid method
     *
     * @param Q Infinitesimal generator matrix
     * @param MS Macro-state partition
     * @param options Solver options containing config.da and config.da_iter
     * @return Compression_result with decomposition results
     */
    public static Compression_result ctmc_decompose(Matrix Q, MatrixCell MS, SolverOptions options) {
        // Get decomposition method from options
        String method = "courtois";
        int numSteps = 10;
        if (options != null && options.config != null) {
            if (options.config.da != null) {
                method = options.config.da.toLowerCase();
            }
            numSteps = options.config.da_iter;
        }

        // Always start with Courtois to get all required fields
        Compression_result cr = ctmc_courtois(Q, MS);

        if (method.equals("courtois")) {
            return cr;
        }

        // Convert MatrixCell to List<List<Int>> for API functions
        List<List<Integer>> msList = new ArrayList<>();
        for (int i = 0; i < MS.size(); i++) {
            List<Integer> block = new ArrayList<>();
            Matrix mi = MS.get(i);
            for (int j = 0; j < mi.getNumRows(); j++) {
                block.add((int) mi.get(j, 0));
            }
            msList.add(block);
        }

        // Call the appropriate decomposition method to refine p
        switch (method) {
            case "kms": {
                jline.util.Triple<Matrix, Double, Double> result = ctmc_kms(Q, msList, numSteps);
                cr.p = result.getFirst();
                cr.eps = result.getSecond();
                cr.epsMax = result.getThird();
                break;
            }
            case "takahashi": {
                jline.util.Triple<Matrix, Double, Double> result = ctmc_takahashi(Q, msList, numSteps);
                cr.p = result.getFirst();
                cr.eps = result.getSecond();
                cr.epsMax = result.getThird();
                break;
            }
            case "multi": {
                // Multi requires MSS (macro-macro-states), default to singletons
                List<List<Integer>> mss = new ArrayList<>();
                for (int i = 0; i < MS.size(); i++) {
                    List<Integer> singleton = new ArrayList<>();
                    singleton.add(i);
                    mss.add(singleton);
                }
                jline.api.mc.Ctmc_multigrid.CtmcMultigridResult result = ctmc_multigrid(Q, msList, mss);
                cr.p = result.p;
                cr.eps = result.eps;
                cr.epsMax = result.epsMAX;
                break;
            }
            default:
                throw new LineUnsupportedException(ErrorId.unsupported("Method"), "Unknown decomposition method: " + method);
        }

        // Recompute pMacro and pmicro from the refined p (consistent with MATLAB)
        int nMacro = MS.size();
        cr.pMacro = new Matrix(1, nMacro);
        cr.pmicro = new Matrix(cr.p.getNumRows(), 1);

        for (int i = 0; i < nMacro; i++) {
            Matrix msBlock = MS.get(i);
            int blockSize = msBlock.getNumRows();

            // Compute sum of probabilities in this macro-state
            double blockSum = 0.0;
            for (int j = 0; j < blockSize; j++) {
                int idx = (int) msBlock.get(j, 0);
                blockSum += cr.p.get(idx, 0);
            }
            cr.pMacro.set(0, i, blockSum);

            // Compute normalized micro probabilities within block
            for (int j = 0; j < blockSize; j++) {
                int idx = (int) msBlock.get(j, 0);
                if (blockSum > 0) {
                    cr.pmicro.set(idx, 0, cr.p.get(idx, 0) / blockSum);
                } else {
                    cr.pmicro.set(idx, 0, 0.0);
                }
            }
        }

        return cr;
    }

    static class Compression_result {
        Matrix p;
        Matrix Qperm;
        Matrix Qdec;
        double eps;
        double epsMax;
        Matrix P;
        Matrix B;
        Matrix C;
        double q;
        Matrix pMacro;
        Matrix G;
        Matrix pmicro;

        Compression_result(Matrix p, Matrix Qperm, Matrix Qdec, double eps, double epsMax,
                           Matrix P, Matrix B, Matrix C, double q, Matrix pMacro, Matrix G, Matrix pmicro) {
            this.p = p;
            this.Qperm = Qperm;
            this.Qdec = Qdec;
            this.eps = eps;
            this.epsMax = epsMax;
            this.P = P;
            this.B = B;
            this.C = C;
            this.q = q;
            this.pMacro = pMacro;
            this.G = G;
            this.pmicro = pmicro;
        }
    }

    /**
     * The transient grid an exit average may be summed on, refined where the
     * sojourn weight cannot see the solver's own grid.
     *
     * <p>The exit metric is the Stieltjes sum {@code sum_k m(t_k) * [F(t_k) -
     * F(t_{k-1})]} evaluated on the ODE solver's OWN output grid. That grid is
     * chosen for the horizon, not for the sojourn, so a stage integrated over
     * {@code [0,1e3]} and read through an {@code Exp(1)} clock puts almost every
     * point where the weight is zero, and the answer becomes an artifact of step
     * placement rather than of the model.
     *
     * <p>The grid is rebuilt UNCONDITIONALLY -- 90% of the points under
     * {@code 5*E[S]} and the rest across the tail -- rather than only when the
     * solver's own grid looks too coarse. A "50 points inside the support is
     * enough" escape (native python's, before this) stops wherever the
     * integrator's steps happened to fall and does not converge: on
     * renv_node_breakdown the sum runs 0.462260, 0.460580, 0.459704, 0.459272,
     * 0.459138, 0.459122 as the point count goes 500 to 5e4. Rebuilding always
     * is also what makes the four codebases sum the SAME points, which is the
     * property parity needs.
     */
    private static final class CdfGrid {
        static final int NINTERP = 5000;

        final Matrix t;
        private final Matrix src;   // null when the original grid was kept
        private final double[] tv;  // t, read once
        private final double[] sv;  // src, read once; null when src is

        private CdfGrid(Matrix t, Matrix src) {
            this.t = t;
            this.src = src;
            this.tv = vectorValues(t);
            this.sv = vectorValues(src);
        }

        /**
         * A vector's values, read in ONE pass over its storage.
         *
         * <p>NEVER walk a Matrix with {@code get} in a loop here. A Matrix is
         * CSC-backed by default and EJML's {@code nz_index} falls back to a
         * LINEAR scan of the column whenever the row indices are not marked
         * sorted -- which a {@code set} loop never leaves them -- so reading an
         * n-point series element by element is O(n^2). Against a 5000-point
         * grid that was 86% of the whole ENV-over-LQN solve, all of it inside
         * {@code DMatrixSparseCSC.nz_index} and {@code unsafe_set}. The
         * non-zero iterator walks the same storage once, dense or sparse.</p>
         */
        static double[] vectorValues(Matrix v) {
            if (v == null) {
                return null;
            }
            double[] out = new double[v.length()];
            boolean isRow = v.getNumRows() == 1;
            java.util.Iterator<MatrixEntry> it = v.nonZeroIterator();
            while (it.hasNext()) {
                MatrixEntry e = it.next();
                out[isRow ? e.col : e.row] = e.value;
            }
            return out;
        }

        /** A metric sampled on the original grid, re-sampled onto {@link #t}. */
        Matrix on(Matrix metric) {
            double[] y = valuesOn(metric);
            if (y == null) {
                return metric;
            }
            // BUILT DENSE, RETURNED SPARSE: filling a full column through the
            // CSC `set` is the quadratic cost above, while the callers multiply
            // this against a sparse weight and Matrix.mult picks a DIFFERENT
            // kernel the moment either side is dense. Converting once at the
            // end keeps both the storage the callers see and their summation
            // order exactly what they were.
            Matrix out = Matrix.dense(y.length, 1);
            for (int k = 0; k < y.length; k++) {
                out.set(k, 0, y[k]);
            }
            return out.toSparse();
        }

        /**
         * The same re-sampling as {@link #on}, left as an array for a caller
         * that only reads it back element by element.
         *
         * @return the metric on {@link #t}, or null when this grid does not
         *         re-sample (the caller then keeps the metric it passed in)
         */
        double[] valuesOn(Matrix metric) {
            if (sv == null || metric == null || metric.length() != sv.length) {
                return null;
            }
            double[] mv = vectorValues(metric);
            int n = sv.length;
            double[] out = new double[tv.length];
            int j = 0;
            for (int k = 0; k < tv.length; k++) {
                double tk = tv[k];
                while (j < n - 2 && sv[j + 1] < tk) {
                    j++;
                }
                double x0 = sv[j];
                double x1 = sv[j + 1];
                double y0 = mv[j];
                double y1 = mv[j + 1];
                if (tk <= x0) {
                    out[k] = y0;
                } else if (tk >= x1) {
                    out[k] = y1;
                } else {
                    out[k] = y0 + (y1 - y0) * (tk - x0) / (x1 - x0);
                }
            }
            return out;
        }
    }

    /**
     * The instants stage {@code e}'s exit average is summed over, as an array
     * the fluid integrator can be asked for, or null when the horizon is not
     * finite (there is then no grid to ask for).
     *
     * <p>Same construction as {@link #refineForCdf}, built from the stage
     * HORIZON rather than from a trajectory, so it can be requested before the
     * solve.</p>
     *
     * @param e stage index
     * @return increasing output instants, or null
     */
    private double[] stageCdfGrid(int e) {
        double[] ts = this.envSolvers[e].options.timespan;
        if (ts == null || ts.length < 2 || !Double.isFinite(ts[1]) || !(ts[1] > ts[0])) {
            return null;
        }
        Matrix span = new Matrix(2, 1);
        span.set(0, 0, ts[0]);
        span.set(1, 0, ts[1]);
        Matrix fine;
        if (envObj.isSemiMarkovStage(e)) {
            fine = refineForCdf(span, envObj.holdTimeMean(e)).t;
        } else {
            Matrix D0 = envObj.holdTime[e].get(0).copy();
            Matrix D1 = envObj.holdTime[e].get(1).copy();
            map_normalize(D0, D1);
            fine = refineForCdf(span, D0, D1).t;
        }
        if (fine == null || fine.getNumRows() < 2) {
            return null;
        }
        double[] out = new double[fine.getNumRows()];
        for (int k = 0; k < out.length; k++) {
            out[k] = fine.get(k, 0);
        }
        return out;
    }

    /** The grid {@code t} refined for a sojourn distributed as the MAP (D0, D1). */
    private static CdfGrid refineForCdf(Matrix t, Matrix D0, Matrix D1) {
        int n = (t == null) ? 0 : t.getNumRows();
        if (n < 2) {
            return new CdfGrid(t, null);
        }
        return refineForCdf(t, map_mean(D0, D1));
    }

    /** The grid {@code t} refined for a sojourn of mean {@code meanSojourn}, of a MAP or of a semi-Markov stage. */
    private static CdfGrid refineForCdf(Matrix t, double meanSojourn) {
        int n = (t == null) ? 0 : t.getNumRows();
        if (n < 2) {
            return new CdfGrid(t, null);
        }
        double t0 = t.get(0, 0);
        double tEnd = t.get(n - 1, 0);
        if (!(meanSojourn > 0) || Double.isInfinite(meanSojourn) || Double.isNaN(meanSojourn)) {
            meanSojourn = (tEnd - t0) / 10.0;
        }
        double tCdfEnd = Math.min(tEnd, 5.0 * meanSojourn);
        if (tCdfEnd <= t0) {
            tCdfEnd = tEnd;
        }
        int nDense = (int) (0.9 * CdfGrid.NINTERP);
        int nTail = CdfGrid.NINTERP - nDense;
        boolean withTail = tCdfEnd < tEnd && nTail > 1;
        // DENSE WHILE IT IS FILLED, SPARSE ONCE IT IS BUILT, for the reason
        // given on CdfGrid.vectorValues: this column is full and NINTERP long,
        // so filling it through the CSC `set` is quadratic in its own length.
        Matrix fine = Matrix.dense(withTail ? nDense + nTail : nDense, 1);
        for (int k = 0; k < nDense; k++) {
            fine.set(k, 0, t0 + (tCdfEnd - t0) * k / (double) (nDense - 1));
        }
        if (withTail) {
            for (int k = 1; k <= nTail; k++) {
                fine.set(nDense + k - 1, 0, tCdfEnd + (tEnd - tCdfEnd) * k / (double) (nTail + 1 - 1));
            }
        }
        return new CdfGrid(fine.toSparse(), t);
    }
}
