/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

// Copyright (c) 2012-2026, Imperial College London
// All rights reserved.

package jline.solvers;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.lang.Ensemble;
import jline.lang.Network;
import jline.lang.constant.SolverType;
import jline.VerboseLevel;

import java.util.*;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorCompletionService;
import java.util.concurrent.Future;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.TimeUnit;

// Abstract class for solvers applicable to Ensemble models
public abstract class EnsembleSolver extends Solver {

    protected Network[] ensemble;

    protected NetworkSolver[] solvers;

    protected Map<Integer, Map<Integer, SolverResult>> results;
    
    protected ExecutorService threadPool;
    protected int numThreads;

    protected EnsembleSolver(String name) {
        this(null, name, EnsembleSolver.defaultOptions());
    }

    protected EnsembleSolver(Ensemble ensModel, String name, SolverOptions options) {
        super(name);
        this.options = options;
        if (ensModel != null) {
            this.ensemble = ensModel.getEnsemble().toArray(new Network[0]);
            this.solvers = new NetworkSolver[ensemble.length];
        }
        this.results = new HashMap<>();
        
        // Initialize thread pool following SSA solver pattern
        this.numThreads = (int) Math.ceil(Runtime.getRuntime().availableProcessors() / 2.0);
        this.threadPool = Executors.newFixedThreadPool(numThreads);
    }

    protected EnsembleSolver(Ensemble ensModel, String name) {
        this(ensModel, name, EnsembleSolver.defaultOptions());
    }

    // Ensemble Solver options
    public static SolverOptions defaultOptions() {
        return new SolverOptions(SolverType.ENV);
    }

    // Operations within an iteration
    protected abstract SolverResult analyze(int it, int e);

    // Convergence test at iteration it
    protected abstract boolean converged(int it);

    /**
     * Whether iterate() closes with its one-line timing summary. An ensemble
     * that solves its members once rather than to a fixed point overrides this.
     */
    protected boolean reportsIterationSummary() {
        return true;
    }

    // Operations after iterations are completed
    protected abstract void finish();

    protected abstract AvgTable getEnsembleAvg();

    // Concrete ensemble solvers (SolverLN/SolverENV/SolverUQ) expose the
    // aggregate average table; declared here so the getAvgTable shorthand
    // family (avgT/aT/getAvgT) can live on the base, matching NetworkSolver.
    public abstract AvgTable getAvgTable();

    public int getIteration() {
        return results.size();
    }

    public int getNumberOfModels() {
        return ensemble.length;
    }

    /**
     * The per-iteration, per-layer results the analyze/post cycle exchanges.
     *
     * <p>MATLAB keeps this as a public property, which is what lets a caller
     * drive the iteration by hand (init, pre, analyze, post, converged) instead
     * of through runAnalyzer. The outer key is the iteration, the inner one the
     * layer index.</p>
     *
     * @return the result map, live rather than a copy
     */
    public Map<Integer, Map<Integer, SolverResult>> getEnsembleResults() {
        return results;
    }

    /**
     * Hands the solver the results a hand-driven analyze loop has collected, so
     * that {@code post} has something to update the inter-layer metrics from.
     *
     * @param results per-iteration, per-layer results
     */
    public void setEnsembleResults(Map<Integer, Map<Integer, SolverResult>> results) {
        this.results = results;
    }

    /**
     * An ensemble solver is stochastic if any of its submodel solvers is
     * stochastic. Each submodel solver classifies itself, including from the
     * method it resolved at runtime.
     *
     * @return true if any submodel solver returns stochastic estimates
     */
    @Override
    public boolean isStochastic() {
        if (solvers == null) {
            return false;
        }
        for (NetworkSolver solver : solvers) {
            if (solver != null && solver.isStochastic()) {
                return true;
            }
        }
        return false;
    }

    /**
     * Returns the child solver associated with sub-model (stage) {@code e}.
     *
     * @param e the sub-model index (0-based)
     * @return the {@link NetworkSolver} solving sub-model {@code e}
     */
    public NetworkSolver getSolver(int e) {
        return solvers[e];
    }

    /**
     * Registers {@code solver} for sub-model {@code e} (0-based), MATLAB
     * {@code EnsembleSolver.setSolver(solver, e)}.
     *
     * @param solver the solver to assign
     * @param e      the sub-model index (0-based)
     * @return the registered solver
     */
    public NetworkSolver setSolver(NetworkSolver solver, int e) {
        solvers[e] = solver;
        return solver;
    }

    /**
     * Registers {@code solver} for every sub-model, MATLAB
     * {@code EnsembleSolver.setSolver(solver)}.
     *
     * @param solver the solver to assign to all sub-models
     * @return the registered solver
     */
    public NetworkSolver setSolver(NetworkSolver solver) {
        for (int e = 0; e < getNumberOfModels(); e++) {
            setSolver(solver, e);
        }
        return solver;
    }

    /**
     * Registers one solver per sub-model, MATLAB {@code setSolver(solvers)} with a cell array.
     *
     * The array must hold exactly one solver per sub-model: every ensemble method indexes
     * {@code solvers} by sub-model, so a shorter array would fail later, far from this call,
     * and a longer one would carry solvers no sub-model reads.
     *
     * @param all one solver per sub-model
     * @return the registered array
     * @throws LineInputException if {@code all} is null or its length is not the number of sub-models
     */
    public NetworkSolver[] setSolver(NetworkSolver[] all) {
        if (all == null || all.length != getNumberOfModels()) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "setSolver: expected one solver per sub-model (" + getNumberOfModels() + "), got "
                            + (all == null ? "null" : String.valueOf(all.length)));
        }
        this.solvers = all;
        return all;
    }

    /**
     * The average table of every sub-model, MATLAB {@code getEnsembleAvgTables}.
     *
     * @return one {@link NetworkAvgTable} per sub-model, in sub-model order
     */
    public NetworkAvgTable[] getEnsembleAvgTables() {
        int E = getNumberOfModels();
        NetworkAvgTable[] tables = new NetworkAvgTable[E];
        for (int e = 0; e < E; e++) {
            tables[e] = solvers[e].getAvgTable();
        }
        return tables;
    }

    /**
     * Returns the latest per-stage {@link SolverResult} for sub-model {@code e},
     * as held by its child solver (or {@code null} if not yet solved).
     *
     * @param e the sub-model index (0-based)
     * @return the per-stage solver result
     */
    public SolverResult getStageResult(int e) {
        return solvers[e] != null ? solvers[e].result : null;
    }

    public void setNumThreads(int numThreads) {
        this.numThreads = numThreads;
        // Recreate thread pool with new thread count
        if (threadPool != null) {
            threadPool.shutdown();
            try {
                threadPool.awaitTermination(30, TimeUnit.SECONDS);
            } catch (InterruptedException ex) {
                threadPool.shutdownNow();
            }
        }
        this.threadPool = Executors.newFixedThreadPool(numThreads);
    }
    
    public int getNumThreads() {
        return numThreads;
    }

    // Operations before starting to iterate
    protected abstract void init();

    protected void iterate() {

        // Solver console: an ensemble solver does not pass through
        // NetworkSolver.getAvg, so it opens its own run here; the finally in
        // the caller-visible exit below closes it.
        jline.io.LineConsole.beginRun(this, this.options);
        // One budget frame for the whole outer iteration: every inner layer or
        // stage solve arms a nested frame, so it draws on this budget instead
        // of restarting it, and its stop trips this frame when it pops.
        try (jline.util.LineTimeout.Scope tmo = armTimeout()) {
            iterateBody();
            if (tmo.tripped() && this.result == null) {
                this.result = new SolverResult();
            }
            flagTimeout(tmo);
        } finally {
            jline.io.LineConsole.closeRun(this);
        }
    }

    private void iterateBody() {

        long outerStartTime = System.nanoTime();
        int it = 0;
        int E = getNumberOfModels();
        List<Double> solveRuntimes = new ArrayList<>();
        List<Double> synchRuntimes = new ArrayList<>();
        double totalRuntime = 0.0;
        Map<Integer, Map<Integer, SolverResult>> iterateResults = new HashMap<>();

        init();

        while (!converged(it) && it < options.iter_max) {
            // Wall-clock budget checkpoint between outer iterations: keep the
            // last complete iterate and let finish() publish it, flagged.
            if (it > 0 && jline.util.LineTimeout.exceeded()) {
                break;
            }
            it++; // Starts at Iteration 1
            pre(it);
            long solveStartTime = System.nanoTime();
            if (Objects.equals(options.method, "parallel")) {
                iterateResults.put(it, analyzeParallel(it, E));
            } else {
                for (int e = 0; e < E; e++) {
                    SolverResult results_it_e = analyze(it, e);
                    if (iterateResults.containsKey(it)) {
                        iterateResults.get(it).put(e, results_it_e);
                    } else {
                        HashMap<Integer, SolverResult> modelIdxToResultMap = new HashMap<>();
                        modelIdxToResultMap.put(e, results_it_e);
                        iterateResults.put(it, modelIdxToResultMap);
                    }
                }
            }
            this.results = new HashMap<>();
            // Deepcopy iterateResults onto this.results.
            // This code is to emulate matlab behaviour
            for (int i = 1; i <= it; i++) {
                Map<Integer, SolverResult> tempMap = new HashMap<>();
                for (int e = 0; e < E; e++) {
                    tempMap.put(e, iterateResults.get(i).get(e).deepCopy());
                }
                this.results.put(i, tempMap);
            }
            double solveTime = (System.nanoTime() - solveStartTime) / 1000000000.0;
            // The per-iteration progress row is DEBUG, not STD. At STD a solve is
            // documented to emit one banner line before its result table, and a
            // layered model runs tens of fixed-point iterations: printing a row
            // for each scrolled the table the user asked for off the screen. The
            // one-line timing summary below stays at STD.
            if (options.verbose != VerboseLevel.SILENT) {
                solveRuntimes.add(solveTime);
                totalRuntime = (System.nanoTime() - outerStartTime) / 1000000000.0;
                if (options.verbose == VerboseLevel.DEBUG) {
                    System.out.printf("\nIter %2d. ", it);
                }
            }

            long synchStartTime = System.nanoTime();
            post(it);
            double synchTime = (System.nanoTime() - synchStartTime) / 1000000000.0;
            synchRuntimes.add(synchTime);
            if (options.verbose == VerboseLevel.DEBUG) {
                System.out.printf(" Analyze time: %.3fs. Update time: %.3fs. Runtime: %.3fs. ", solveTime, synchTime, totalRuntime);
            }
        }

        finish();

        // Print summary if verbose
        if (options.verbose != VerboseLevel.SILENT && !solveRuntimes.isEmpty() && reportsIterationSummary()) {
            double avgSolve = solveRuntimes.stream().mapToDouble(Double::doubleValue).average().orElse(0.0);
            double avgSynch = synchRuntimes.stream().mapToDouble(Double::doubleValue).average().orElse(0.0);
            // The leading newline terminates the open DEBUG row: without it whatever
            // prints next is glued onto that line. At STD no row is open, and an
            // unconditional newline would leave a blank line above the summary.
            String lead = (options.verbose == VerboseLevel.DEBUG) ? "\n" : "";
            System.out.printf("%sSummary: %d iterations. Analyze avg time: %.3fs. Update avg time: %.3fs. Total runtime: %.3fs.%n",
                       lead, solveRuntimes.size(), avgSolve, avgSynch, totalRuntime);
        }

        // Cleanup thread pool
        if (threadPool != null && !threadPool.isShutdown()) {
            threadPool.shutdown();
            try {
                threadPool.awaitTermination(30, TimeUnit.SECONDS);
            } catch (InterruptedException ex) {
                threadPool.shutdownNow();
            }
        }
    }

    private Map<Integer, SolverResult> analyzeParallel(int iteration, int count) {
        Map<Integer, SolverResult> results = new ConcurrentHashMap<>();
        jline.util.LineTimeout.Deadline deadline = jline.util.LineTimeout.current();
        ExecutorCompletionService<Boolean> completed = new ExecutorCompletionService<>(threadPool);
        try {
            for (int i = 0; i < count; i++) {
                final int member = i;
                completed.submit(() -> {
                    try (jline.util.LineTimeout.Scope scope = jline.util.LineTimeout.arm(deadline)) {
                        results.put(member, analyze(iteration, member));
                        return scope.tripped();
                    }
                });
            }
            for (int i = 0; i < count; i++) {
                double remaining = jline.util.LineTimeout.remaining();
                // Allow cooperative stops the same 30-second grace as native solvers.
                long waitMs = (long) Math.ceil(Math.max(0, remaining + 30) * 1000);
                Future<Boolean> finished = Double.isInfinite(remaining) ? completed.take()
                        : completed.poll(waitMs, TimeUnit.MILLISECONDS);
                if (finished == null) {
                    throw jline.util.LineTimeout.timeoutError("Parallel ensemble iteration " + iteration
                            + " exceeded the wall-clock budget without a complete result.");
                }
                if (finished.get()) {
                    jline.util.LineTimeout.trip();
                }
            }
            return results;
        } catch (ExecutionException e) {
            throw jline.io.LineException.propagate(e.getCause());
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new jline.io.LineExternalException(ErrorId.external("Interrupted"),
                    "Parallel ensemble iteration interrupted", e);
        } finally {
            threadPool.shutdownNow();
            threadPool = Executors.newFixedThreadPool(numThreads);
        }
    }

    // Operations after an iteration
    protected abstract void post(int it);

    // Operations before an iteration
    protected abstract void pre(int it);

    public void printEnsembleAvgTables() {
        int E = getNumberOfModels();
        for (int e = 0; e < E; e++) {
            solvers[e].getAvgTable();
        }
    }

    // printEnsembleAvgTables -> printEnsembleAvgTs alias
    public void printEnsembleAvgTs() {
        printEnsembleAvgTables();
    }

    // NOTE: the following LINE methods have not been migrated to JLINE
    // a) list() - duplicative purpose with getNumberOfModels()
    // b) getSolver() - solvers is public instead of using getter
    
    // ========== Alias Methods ==========
    // Aliases for get* methods following property-style naming conventions
    
    public int numberOfModels() { return getNumberOfModels(); }
    protected AvgTable ensembleAvg() { return getEnsembleAvg(); }
    public int numThreads() { return getNumThreads(); }

    // getAvgTable shorthand family (mirrors NetworkSolver)
    public AvgTable avgT() { return getAvgTable(); }
    public AvgTable aT() { return getAvgTable(); }
    public AvgTable getAvgT() { return getAvgTable(); }
}
