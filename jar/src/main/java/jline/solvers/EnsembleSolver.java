/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

// Copyright (c) 2012-2026, Imperial College London
// All rights reserved.

package jline.solvers;

import static jline.io.InputOutput.line_warning;

import jline.lang.Ensemble;
import jline.lang.Network;
import jline.lang.constant.SolverType;
import jline.VerboseLevel;

import java.util.*;
import java.util.concurrent.ConcurrentHashMap;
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
                // Parallel execution following SSA solver pattern
                Map<Integer, SolverResult> parallelResults = new ConcurrentHashMap<>();
                // Worker threads do not see this thread's deadline stack: hand
                // each task the deadline and collect whether any stopped on it.
                final jline.util.LineTimeout.Deadline deadline = jline.util.LineTimeout.current();
                final java.util.concurrent.atomic.AtomicBoolean workerTripped =
                        new java.util.concurrent.atomic.AtomicBoolean(false);
                
                for (int e = 0; e < E; e++) {
                    final int ensembleIndex = e;
                    final int iteration = it;
                    
                    threadPool.submit(() -> {
                        try (jline.util.LineTimeout.Scope wtmo = jline.util.LineTimeout.arm(deadline)) {
                            SolverResult result = analyze(iteration, ensembleIndex);
                            parallelResults.put(ensembleIndex, result);
                            if (wtmo.tripped()) {
                                workerTripped.set(true);
                            }
                        } catch (Exception ex) {
                            // Log error but don't break the entire parallel execution
                            line_warning("EnsembleSolver.runAnalyzer", "Error analyzing ensemble model %d at iteration %d: %s", ensembleIndex, iteration, ex.getMessage());
                        }
                    });
                }
                
                // Wait for all tasks to complete
                threadPool.shutdown();
                try {
                    // No hard cap without a budget: a layer solve that takes
                    // longer than any fixed bound is still a valid solve. With
                    // a budget the tasks stop cooperatively on the deadline they
                    // were handed; the wait allows them a 30 s grace to return.
                    double remaining = jline.util.LineTimeout.remaining();
                    boolean done;
                    if (Double.isInfinite(remaining)) {
                        done = threadPool.awaitTermination(Long.MAX_VALUE, TimeUnit.NANOSECONDS);
                    } else {
                        long waitMs = (long) Math.ceil(Math.max(0.0, remaining + 30.0) * 1000.0);
                        done = threadPool.awaitTermination(waitMs, TimeUnit.MILLISECONDS);
                    }
                    if (!done) {
                        threadPool.shutdownNow();
                        this.threadPool = Executors.newFixedThreadPool(numThreads);
                        throw jline.util.LineTimeout.timeoutError("EnsembleSolver: the parallel ensemble solves "
                                + "overran the wall-clock time budget (options.timeout) and were cancelled; "
                                + "iteration " + it + " has no complete result.");
                    }
                } catch (InterruptedException ex) {
                    throw new RuntimeException("Parallel execution interrupted", ex);
                }
                if (workerTripped.get()) {
                    jline.util.LineTimeout.trip();
                }
                
                // Recreate thread pool for next iteration
                this.threadPool = Executors.newFixedThreadPool(numThreads);
                
                // Store results
                iterateResults.put(it, new HashMap<>(parallelResults));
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
    // c) setSolver() x 3 - solvers is public so no need for setters
    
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
