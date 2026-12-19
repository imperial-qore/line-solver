/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ldes.analyzers;

import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.CancellationException;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicBoolean;

import org.apache.commons.math3.distribution.TDistribution;

import jline.lang.NetworkStruct;
import jline.solvers.ldes.LDESOptions;
import jline.solvers.ldes.LDESResult;
import jline.solvers.ldes.SolverLDES;
import jline.solvers.ldes.handlers.Solver_ssj;
import jline.util.matrix.Matrix;

import static jline.io.InputOutput.line_warning_always;

/**
 * Parallel replication analyzer for LDES solver.
 *
 * Runs multiple independent simulation replications in parallel and aggregates
 * results using cross-replication statistics for confidence intervals.
 */
public final class Solver_ldes_analyzer_parallel {
    private Solver_ldes_analyzer_parallel() {}

    public static LDESResult solver_ldes_analyzer_parallel(
            NetworkStruct sn,
            LDESOptions options,
            SolverLDES solverLDES) {
        long Tstart = System.nanoTime();
        final int numReplications = options.replications;

        final int M = sn.nstations;
        final int K = sn.nclasses;

        // see _kb/09-ldes-and-cache.md (Ensemble transient section)
        final boolean isTransient = options.timespan != null
                && options.timespan.length >= 2
                && Double.isFinite(options.timespan[1]);
        final ConcurrentHashMap<Integer, LDESResult> tranResults =
                new ConcurrentHashMap<Integer, LDESResult>();

        // Thread-safe storage for per-replication results
        final ConcurrentHashMap<Integer, Matrix> QNs = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> UNs = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> RNs = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> TNs = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> ANs = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> CNs = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> XNs = new ConcurrentHashMap<Integer, Matrix>();

        // Impatience metrics storage
        final ConcurrentHashMap<Integer, Matrix> renegedCounts = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> avgRenegingWaits = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> renegingRates = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> balkedCounts = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> balkingProbs = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> retriedCounts = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> retrialDroppedCounts = new ConcurrentHashMap<Integer, Matrix>();
        final ConcurrentHashMap<Integer, Matrix> avgOrbitSizes = new ConcurrentHashMap<Integer, Matrix>();
        // Fork-Join quorum sibling-drop rate (station-indexed)
        final ConcurrentHashMap<Integer, Matrix> dropRateJoins = new ConcurrentHashMap<Integer, Matrix>();
        // Fork-join section metrics per replication
        final ConcurrentHashMap<Integer, jline.solvers.FJResult> fjResults =
                new ConcurrentHashMap<Integer, jline.solvers.FJResult>();
        // Per-job response time samples per replication, kept apart for FIRQUEST
        final ConcurrentHashMap<Integer, List<Double>[][]> respSamples =
                new ConcurrentHashMap<Integer, List<Double>[][]>();

        // Divide samples across replications
        final int samplesPerReplication = Math.max(1000, (options.samples + numReplications - 1) / numReplications);

        final NetworkStruct snFinal = sn;
        final LDESOptions optionsFinal = options;
        final SolverLDES solverLDESFinal = solverLDES;

        final AtomicBoolean poolExpired = new AtomicBoolean(false);
        // Worker threads do not inherit the per-thread deadline stack: each
        // replication arms the submitter's deadline, and reports back whether it
        // stopped on a wall-clock limit (the budget or an explicit maxTime).
        final jline.util.LineTimeout.Deadline deadline = jline.util.LineTimeout.current();
        final AtomicBoolean anyMaxTime = new AtomicBoolean(false);
        final AtomicBoolean workerTripped = new AtomicBoolean(false);
        final Set<Integer> completed = Collections.newSetFromMap(new ConcurrentHashMap<Integer, Boolean>());
        final List<Future<?>> futures = new ArrayList<Future<?>>();
        for (int repIdx = 0; repIdx < numReplications; repIdx++) {
            final int replicationIndex = repIdx;
            futures.add(solverLDES.threadPool.submit(new Runnable() {
                @Override
                public void run() {
                    try (jline.util.LineTimeout.Scope wtmo = jline.util.LineTimeout.arm(deadline)) {
                        runReplication();
                        if (wtmo.tripped()) {
                            workerTripped.set(true);
                        }
                    }
                }

                private void runReplication() {
                    // Past the pool deadline a replication still queued does not start.
                    if (poolExpired.get()) {
                        return;
                    }
                    // Reproducibility comes from repOptions.seed below, which is
                    // derived from the master seed and the replication index.

                    // Create per-replication options copy
                    LDESOptions repOptions = optionsFinal.copy();
                    repOptions.samples = samplesPerReplication;
                    repOptions.seed = optionsFinal.seed + replicationIndex;

                    // see _kb/09-ldes-and-cache.md (Ensemble transient section)
                    LDESResult repResult;
                    if (isTransient) {
                        repResult = Solver_ssj.solver_ssj_transient(snFinal, repOptions, null);
                        tranResults.put(replicationIndex, repResult);
                    } else {
                        repResult = Solver_ssj.solver_ssj(snFinal, repOptions, null);
                    }
                    if ("max_time".equals(repResult.stoppingReason)) {
                        anyMaxTime.set(true);
                    }

                    QNs.put(replicationIndex, repResult.QN);
                    UNs.put(replicationIndex, repResult.UN);
                    RNs.put(replicationIndex, repResult.RN);
                    TNs.put(replicationIndex, repResult.TN);
                    if (repResult.AN != null) {
                        ANs.put(replicationIndex, repResult.AN);
                    } else {
                        ANs.put(replicationIndex, new Matrix(M, K));
                    }
                    CNs.put(replicationIndex, repResult.CN);
                    XNs.put(replicationIndex, repResult.XN);

                    if (repResult.renegedCustomers != null) {
                        renegedCounts.put(replicationIndex, repResult.renegedCustomers);
                    }
                    if (repResult.avgRenegingWaitTime != null) {
                        avgRenegingWaits.put(replicationIndex, repResult.avgRenegingWaitTime);
                    }
                    if (repResult.renegingRate != null) {
                        renegingRates.put(replicationIndex, repResult.renegingRate);
                    }
                    if (repResult.balkedCustomers != null) {
                        balkedCounts.put(replicationIndex, repResult.balkedCustomers);
                    }
                    if (repResult.balkingProbability != null) {
                        balkingProbs.put(replicationIndex, repResult.balkingProbability);
                    }
                    if (repResult.retriedCustomers != null) {
                        retriedCounts.put(replicationIndex, repResult.retriedCustomers);
                    }
                    if (repResult.retrialDropped != null) {
                        retrialDroppedCounts.put(replicationIndex, repResult.retrialDropped);
                    }
                    if (repResult.avgOrbitSize != null) {
                        avgOrbitSizes.put(replicationIndex, repResult.avgOrbitSize);
                    }
                    if (repResult.DropRateJoin != null) {
                        dropRateJoins.put(replicationIndex, repResult.DropRateJoin);
                    }
                    if (repResult.fj != null) {
                        fjResults.put(replicationIndex, repResult.fj);
                    }
                    if (!isTransient && repResult.respTimeSamples != null) {
                        respSamples.put(replicationIndex, repResult.respTimeSamples);
                    }
                    // Last: marks every put above as visible and complete.
                    completed.add(replicationIndex);
                }
            }));
        }

        // Bound on the whole pool: what is LEFT of the armed wall-clock budget, or
        // an explicit maxTime when tighter; with neither the pool is waited on
        // without a deadline, since no limit was asked for.
        double poolTimeout = jline.util.LineTimeout.remaining();
        if (Double.isFinite(options.maxTime) && options.maxTime > 0) {
            poolTimeout = Math.min(poolTimeout, options.maxTime);
        }
        poolTimeout = Math.max(poolTimeout, 0.0);
        solverLDES.threadPool.shutdown();
        try {
            boolean finished = Double.isInfinite(poolTimeout)
                    ? solverLDES.threadPool.awaitTermination(Long.MAX_VALUE, TimeUnit.NANOSECONDS)
                    : solverLDES.threadPool.awaitTermination(toMillis(poolTimeout), TimeUnit.MILLISECONDS);
            if (!finished) {
                // Queued replications are dropped; running ones stop cooperatively at
                // maxTime and get a grace period to hand back what they simulated.
                poolExpired.set(true);
                double grace = poolGraceSeconds(poolTimeout);
                line_warning_always("solver_ldes_analyzer_parallel",
                        "Parallel LDES reached its %.6gs timeout with %d of %d replications complete; "
                                + "waiting up to %.6gs more for the running ones, queued ones are skipped.",
                        poolTimeout, completed.size(), numReplications, grace);
                if (!solverLDES.threadPool.awaitTermination(toMillis(grace), TimeUnit.MILLISECONDS)) {
                    solverLDES.threadPool.shutdownNow();
                }
            }
        } catch (InterruptedException e) {
            solverLDES.threadPool.shutdownNow();
            Thread.currentThread().interrupt();
            throw new jline.io.LineExternalException(jline.io.ErrorId.external("Interrupted"),
                        "Parallel LDES execution interrupted", e);
        }
        // Snapshot: a replication abandoned after the grace period may still write later.
        final List<Integer> done = new ArrayList<Integer>(completed);
        Collections.sort(done);
        final int nDone = done.size();

        // see _kb/09-ldes-and-cache.md (Ensemble transient section (replication failure surfacing))
        for (Future<?> f : futures) {
            if (!f.isDone()) {
                continue;  // abandoned after the grace period
            }
            try {
                f.get();
            } catch (InterruptedException e) {
                Thread.currentThread().interrupt();
                throw new jline.io.LineExternalException(jline.io.ErrorId.external("Interrupted"),
                        "Parallel LDES execution interrupted", e);
            } catch (CancellationException e) {
                continue;  // interrupted by shutdownNow
            } catch (ExecutionException e) {
                throw jline.io.LineException.propagate(e.getCause());
            }
        }
        if (workerTripped.get()) {
            jline.util.LineTimeout.trip();
        }
        if (nDone == 0) {
            // No replication handed anything back: there is no interim answer to return.
            throw jline.util.LineTimeout.timeoutError("Parallel LDES completed none of " + numReplications
                    + " replications within its " + poolTimeout + "s wall-clock limit and grace period");
        }
        String timeoutWarning = null;
        if (nDone != numReplications) {
            timeoutWarning = String.format("Parallel LDES hit its %.6gs timeout: results average "
                    + "%d of %d replications.", poolTimeout, nDone, numReplications);
            line_warning_always("solver_ldes_analyzer_parallel", "%s", timeoutWarning);
        }

        Matrix QN = averageMatrices(pick(QNs, done), nDone);
        Matrix UN = averageMatrices(pick(UNs, done), nDone);
        Matrix RN = averageMatrices(pick(RNs, done), nDone);
        Matrix TN = averageMatrices(pick(TNs, done), nDone);
        Matrix AN = averageMatrices(pick(ANs, done), nDone);
        Matrix CN = averageMatrices(pick(CNs, done), nDone);
        Matrix XN = averageMatrices(pick(XNs, done), nDone);

        double alpha = 1.0 - options.confint;
        double tCrit;
        if (nDone > 1) {
            TDistribution tDist = new TDistribution((double) (nDone - 1));
            tCrit = tDist.inverseCumulativeProbability(1.0 - alpha / 2.0);
        } else {
            tCrit = 0.0;
        }

        Matrix QNCI = computeCrossReplicationCI(pick(QNs, done), QN, tCrit, nDone);
        Matrix UNCI = computeCrossReplicationCI(pick(UNs, done), UN, tCrit, nDone);
        Matrix RNCI = computeCrossReplicationCI(pick(RNs, done), RN, tCrit, nDone);
        Matrix TNCI = computeCrossReplicationCI(pick(TNs, done), TN, tCrit, nDone);
        Matrix ANCI = computeCrossReplicationCI(pick(ANs, done), AN, tCrit, nDone);
        Matrix WNCI = RNCI.copy();

        Matrix QNRelPrec = computeRelativePrecision(QNCI, QN);
        Matrix UNRelPrec = computeRelativePrecision(UNCI, UN);
        Matrix RNRelPrec = computeRelativePrecision(RNCI, RN);
        Matrix TNRelPrec = computeRelativePrecision(TNCI, TN);

        LDESResult result = new LDESResult();
        result.QN = QN;
        result.UN = UN;
        result.RN = RN;
        result.TN = TN;
        result.AN = AN;
        result.CN = CN;
        result.XN = XN;
        result.sn = sn;
        result.method = "parallel";
        result.runtime = ((double) (System.nanoTime() - Tstart)) / 1_000_000_000.0;

        result.QNCI = QNCI;
        result.UNCI = UNCI;
        result.RNCI = RNCI;
        result.TNCI = TNCI;
        result.ANCI = ANCI;
        result.WNCI = WNCI;
        result.QNRelPrec = QNRelPrec;
        result.UNRelPrec = UNRelPrec;
        result.RNRelPrec = RNRelPrec;
        result.TNRelPrec = TNRelPrec;

        result.converged = checkConvergence(QNRelPrec, UNRelPrec, RNRelPrec, TNRelPrec, options.cnvgtol);
        result.stoppingReason = result.converged ? "convergence" : "max_replications";
        result.convergenceBatches = nDone;
        // A replication cut short on a wall-clock limit is interim, whatever the
        // cross-replication precision says: do not report it as converged.
        if (anyMaxTime.get() && !"max_time".equals(result.stoppingReason)) {
            result.stoppingReason = "max_time";
        }
        if (timeoutWarning != null) {
            result.stoppingReason = "max_time";
            result.warnings.add(timeoutWarning);
        }

        // Transient ensemble: average the per-bucket series across replications.
        if (isTransient) {
            List<LDESResult> ordered = pick(tranResults, done);
            LDESResult avg = Solver_ssj.averageTransientResults(ordered);
            result.t = avg.t;
            result.QNt = avg.QNt;
            result.UNt = avg.UNt;
            result.TNt = avg.TNt;
        }

        if (!pick(renegedCounts, done).isEmpty()) {
            result.renegedCustomers = averageMatrices(pick(renegedCounts, done), nDone);
        }
        if (!pick(avgRenegingWaits, done).isEmpty()) {
            result.avgRenegingWaitTime = averageMatrices(pick(avgRenegingWaits, done), nDone);
        }
        if (!pick(renegingRates, done).isEmpty()) {
            result.renegingRate = averageMatrices(pick(renegingRates, done), nDone);
        }
        if (!pick(balkedCounts, done).isEmpty()) {
            result.balkedCustomers = averageMatrices(pick(balkedCounts, done), nDone);
        }
        if (!pick(balkingProbs, done).isEmpty()) {
            result.balkingProbability = averageMatrices(pick(balkingProbs, done), nDone);
        }
        if (!pick(retriedCounts, done).isEmpty()) {
            result.retriedCustomers = averageMatrices(pick(retriedCounts, done), nDone);
        }
        if (!pick(retrialDroppedCounts, done).isEmpty()) {
            result.retrialDropped = averageMatrices(pick(retrialDroppedCounts, done), nDone);
        }
        if (!pick(avgOrbitSizes, done).isEmpty()) {
            result.avgOrbitSize = averageMatrices(pick(avgOrbitSizes, done), nDone);
        }
        if (!pick(dropRateJoins, done).isEmpty()) {
            result.DropRateJoin = averageMatrices(pick(dropRateJoins, done), nDone);
        }
        List<jline.solvers.FJResult> fjDone = pick(fjResults, done);
        if (!fjDone.isEmpty()) {
            // FJRespT and FJTput are averaged over the replications and FJQLen re-derived by Little's law
            jline.solvers.FJResult fj = fjDone.get(0).deepCopy();
            List<Matrix> tputs = new ArrayList<Matrix>();
            List<Matrix> resps = new ArrayList<Matrix>();
            for (jline.solvers.FJResult f : fjDone) {
                tputs.add(f.Tput);
                resps.add(f.RespT);
            }
            fj.Tput = averageMatrices(tputs, fjDone.size());
            fj.RespT = averageMatrices(resps, fjDone.size());
            fj.QLen = fj.Tput.elementMult(fj.RespT, null);
            result.fj = fj;
        }
        // The per-job response times: kept per replication (FIRQUEST pools statistics
        // across independent paths) and concatenated in replication order for the
        // empirical CDF. Before, a replicated run dropped them, so getCdfRespT failed.
        List<List<Double>[][]> respDone = pick(respSamples, done);
        if (!respDone.isEmpty()) {
            result.respTimeSamplesRep = respDone;
            result.initRespTimeSamples(M, K);
            for (List<Double>[][] rep : respDone) {
                for (int i = 0; i < M && i < rep.length; i++) {
                    for (int k = 0; k < K && k < rep[i].length; k++) {
                        if (rep[i][k] != null) {
                            result.respTimeSamples[i][k].addAll(rep[i][k]);
                        }
                    }
                }
            }
        }

        return result;
    }

    /** Extra wait after the pool timeout: 10% of it, at least 10s and at most 300s. */
    static double poolGraceSeconds(double poolTimeout) {
        return Math.min(300.0, Math.max(10.0, 0.1 * poolTimeout));
    }

    private static long toMillis(double seconds) {
        return (long) Math.ceil(seconds * 1000.0);
    }

    /** The entries of the completed replications, in replication order; absent entries are skipped. */
    private static <V> List<V> pick(Map<Integer, V> byReplication, List<Integer> done) {
        List<V> out = new ArrayList<V>(done.size());
        for (Integer r : done) {
            V v = byReplication.get(r);
            if (v != null) {
                out.add(v);
            }
        }
        return out;
    }

    /**
     * Averages the per-replication matrices. The divisor is the number of matrices
     * actually supplied, not the number of replications requested: dividing by the
     * latter would scale the result by (supplied / requested) whenever a replication
     * failed to store its result, which is a silent error rather than a loud one.
     */
    private static Matrix averageMatrices(Collection<Matrix> matrices, int count) {
        if (matrices.isEmpty()) {
            throw new IllegalArgumentException("Cannot average empty collection");
        }
        Matrix first = matrices.iterator().next();
        Matrix result = new Matrix(first.getNumRows(), first.getNumCols());
        result.zero();
        for (Matrix m : matrices) {
            result.addEq(m);
        }
        return Matrix.scaleMult(result, 1.0 / (double) matrices.size());
    }

    private static Matrix computeCrossReplicationCI(
            List<Matrix> replicationResults,
            Matrix grandMean,
            double tCrit,
            int numReplications) {
        int rows = grandMean.getNumRows();
        int cols = grandMean.getNumCols();
        Matrix ciHalfWidth = new Matrix(rows, cols);

        if (numReplications < 2) {
            ciHalfWidth.fill(0.0);
            return ciHalfWidth;
        }

        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                double mean = grandMean.get(i, j);
                double sumSquaredDiff = 0.0;
                for (Matrix rep : replicationResults) {
                    double diff = rep.get(i, j) - mean;
                    sumSquaredDiff += diff * diff;
                }
                double variance = sumSquaredDiff / (numReplications - 1);
                double stdError = Math.sqrt(variance / numReplications);
                ciHalfWidth.set(i, j, tCrit * stdError);
            }
        }

        return ciHalfWidth;
    }

    private static Matrix computeRelativePrecision(Matrix ciHalfWidth, Matrix mean) {
        Matrix result = new Matrix(mean.getNumRows(), mean.getNumCols());
        for (int i = 0; i < mean.getNumRows(); i++) {
            for (int j = 0; j < mean.getNumCols(); j++) {
                double m = mean.get(i, j);
                double ci = ciHalfWidth.get(i, j);
                if (m > 0) {
                    result.set(i, j, ci / m);
                } else {
                    result.set(i, j, 0.0);
                }
            }
        }
        return result;
    }

    private static boolean checkConvergence(
            Matrix qnRelPrec,
            Matrix unRelPrec,
            Matrix rnRelPrec,
            Matrix tnRelPrec,
            double tolerance) {
        Matrix[] allMatrices = new Matrix[] { qnRelPrec, unRelPrec, rnRelPrec, tnRelPrec };
        for (Matrix m : allMatrices) {
            for (int i = 0; i < m.getNumRows(); i++) {
                for (int j = 0; j < m.getNumCols(); j++) {
                    double value = m.get(i, j);
                    if (value > 0 && !Double.isInfinite(value) && !Double.isNaN(value) && value > tolerance) {
                        return false;
                    }
                }
            }
        }
        return true;
    }
}
