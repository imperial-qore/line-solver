package jline.api.fes;

import java.util.Arrays;
import java.util.List;
import java.util.Objects;

import jline.util.matrix.Matrix;

/**
 * Options for Flow-Equivalent Server (FES) aggregation.
 *
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
public final class FESOptions {
    private final String solver;
    private final Matrix cutoffs;
    private final boolean verbose;
    private final Object[] solverOptions;
    private final List<Matrix> throughputTable;

    public FESOptions(String solver, Matrix cutoffs, boolean verbose) {
        this(solver, cutoffs, verbose, null, null);
    }

    /**
     * @param solver          'mva' (default), 'ctmc', 'ssa', 'jmt' or 'ldes': how the
     *                        isolated subsystem is solved for the FES rates
     * @param cutoffs         per-class population cutoffs, or null
     * @param verbose         verbose output
     * @param solverOptions   options for a non-mva subsystem solver: name/value pairs as
     *                        the solver constructors take them, or a single
     *                        SolverOptions; null for the defaults (verbose off)
     * @param throughputTable a MEASURED table, one vector per class of length
     *                        prod(cutoffs+1) indexed by ljd_linearize, used as the
     *                        exit rate as given; null to compute it
     */
    public FESOptions(String solver, Matrix cutoffs, boolean verbose, Object[] solverOptions,
                      List<Matrix> throughputTable) {
        this.solver = solver;
        this.cutoffs = cutoffs;
        this.verbose = verbose;
        this.solverOptions = solverOptions;
        this.throughputTable = throughputTable;
    }

    public FESOptions() {
        this("mva", null, false);
    }

    /** Solver to use for throughput computation ('mva' default). */
    public String getSolver() {
        return solver;
    }

    /** Per-class population cutoffs (default: null, uses total jobs per class). */
    public Matrix getCutoffs() {
        return cutoffs;
    }

    /** Options for a non-mva subsystem solver, or null. */
    public Object[] getSolverOptions() {
        return solverOptions;
    }

    /** The measured throughput table, or null when the table is computed. */
    public List<Matrix> getThroughputTable() {
        return throughputTable;
    }

    /** A measured throughput table, used as given (no escape scaling). */
    public static FESOptions withThroughputTable(List<Matrix> throughputTable) {
        return new FESOptions("mva", null, false, null, throughputTable);
    }

    /** Whether verbose output is enabled. */
    public boolean isVerbose() {
        return verbose;
    }

    /**
     * Create default options.
     */
    public static FESOptions defaults() {
        return new FESOptions();
    }

    /**
     * Create options with specified solver.
     */
    public static FESOptions withSolver(String solver) {
        return new FESOptions(solver, null, false);
    }

    /**
     * Create options with specified cutoffs.
     */
    public static FESOptions withCutoffs(Matrix cutoffs) {
        return new FESOptions("mva", cutoffs, false);
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (!(o instanceof FESOptions)) return false;
        FESOptions that = (FESOptions) o;
        return verbose == that.verbose
                && Objects.equals(solver, that.solver)
                && Objects.equals(cutoffs, that.cutoffs)
                && Arrays.equals(solverOptions, that.solverOptions)
                && Objects.equals(throughputTable, that.throughputTable);
    }

    @Override
    public int hashCode() {
        return Objects.hash(solver, cutoffs, verbose, Arrays.hashCode(solverOptions), throughputTable);
    }

    @Override
    public String toString() {
        return "FESOptions(solver=" + solver + ", cutoffs=" + cutoffs + ", verbose=" + verbose + ")";
    }
}
