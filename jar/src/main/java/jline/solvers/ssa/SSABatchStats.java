package jline.solvers.ssa;

/**
 * Per-batch steady-state estimates of an SSA run, the input of the
 * batch-means confidence intervals (Solver_ssa_analyzer.batchCI).
 *
 * <p>Each engine cuts its post-warmup path into {@link #BATCHES} contiguous
 * batches and applies its OWN point estimator to each one, so every metric
 * gets the interval of the estimator it is reported with. Port of the MATLAB
 * batchStats struct (ssa_batch_ci.m): Q, U, T, R are indexed [batch][station][class].
 */
public final class SSABatchStats {
    /**
     * Number of batches, as in MATLAB ssa_batch_count: 20, inside the 10-30
     * range Schmeiser (Oper. Res. 30(3), 1982) recommends for batch means.
     */
    public static final int BATCHES = 20;

    /** Fewest events (firings or steps) a batch may hold before no interval is formed. */
    public static final int MIN_BATCH_EVENTS = 10;

    public final double[][][] Q;
    public final double[][][] U;
    public final double[][][] T;
    public final double[][][] R;

    public SSABatchStats(int B, int M, int K) {
        this.Q = new double[B][M][K];
        this.U = new double[B][M][K];
        this.T = new double[B][M][K];
        this.R = new double[B][M][K];
    }

    public int numBatches() {
        return Q.length;
    }
}
