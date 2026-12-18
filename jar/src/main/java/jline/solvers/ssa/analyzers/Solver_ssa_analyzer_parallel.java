/**
 * @file Parallel SSA analyzer
 *
 * @since LINE 3.0
 */
package jline.solvers.ssa.analyzers;

import java.util.ArrayList;
import java.util.Collection;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.Future;

import org.apache.commons.math3.util.FastMath;

import jline.api.mam.*;
import jline.lang.NetworkStruct;
import jline.VerboseLevel;
import jline.lang.nodeparam.CacheNodeParam;
import jline.lang.nodes.Cache;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.StatefulNode;
import jline.lang.state.EventCache;
import jline.solvers.SolverOptions;
import jline.solvers.ssa.SSAResult;
import jline.solvers.ssa.SolverSSA;
import jline.solvers.ssa.handlers.Solver_ssa;
import jline.solvers.ssa.SSAValues;

import jline.util.RandomManager;
import jline.util.matrix.Matrix;

public final class Solver_ssa_analyzer_parallel {
    private Solver_ssa_analyzer_parallel() {}

    private static Matrix averageMatrices(Collection<Matrix> matrices, int numThreads) {
        if (matrices.isEmpty()) {
            throw new IllegalArgumentException("Cannot average empty collection of matrices");
        }
        Matrix first = matrices.iterator().next();
        Matrix result = new Matrix(first.getNumRows(), first.getNumCols());
        result.zero();
        for (Matrix m : matrices) {
            result.addEq(m);
        }
        return Matrix.scaleMult(result, 1.0 / (double) numThreads);
    }

    public static SSAResult solver_ssa_analyzer_parallel(final NetworkStruct sn,
                                                         final Map<StatefulNode, Matrix> init_state,
                                                         final SolverOptions options,
                                                         final SolverSSA solverSSA) {
        final int M = sn.nstations;
        final int K = sn.nclasses;
        final Map<?, ?> PH = sn.proc;
        final Matrix S = sn.nservers;
        final Matrix NK = sn.njobs.transpose();

        final Map<Integer, Matrix> QNs = new ConcurrentHashMap<Integer, Matrix>();
        final Map<Integer, Matrix> UNs = new ConcurrentHashMap<Integer, Matrix>();
        final Map<Integer, Matrix> RNs = new ConcurrentHashMap<Integer, Matrix>();
        final Map<Integer, Matrix> TNs = new ConcurrentHashMap<Integer, Matrix>();
        final Map<Integer, Matrix> CNs = new ConcurrentHashMap<Integer, Matrix>();
        final Map<Integer, Matrix> XNs = new ConcurrentHashMap<Integer, Matrix>();

        final Map<Integer, Matrix> HITs = new ConcurrentHashMap<Integer, Matrix>();
        final Map<Integer, Matrix> MISSs = new ConcurrentHashMap<Integer, Matrix>();
        final Map<Integer, Matrix> DLYs = new ConcurrentHashMap<Integer, Matrix>();
        final Map<Integer, Matrix> LATs = new ConcurrentHashMap<Integer, Matrix>();

        // A FIXED number R of replications, each with ceil(samples/R) events, seed baseSeed+r and its own event cache,
        // so the averages depend on (seed, samples, R) and not on the worker count (solver_ssa_analyzer_parallel.m).
        // Splitting by numThreads and leaving every pool thread on its unseeded thread-local stream made all the
        // replicas one identical run of samples/numThreads events.
        final int R = Math.max(1, options.config.nreplicas);
        final int perRepSamples = (int) FastMath.ceil(options.samples / (double) R);
        final int baseSeed = options.seed;

        // Snapshot the USER capacities before Solver_ssa's preamble rewrites
        // sn.cap/classcap in place (it folds the state-space cutoff into them,
        // making every open class look capacity-constrained). Unbounded capacity
        // is stored as Integer.MAX_VALUE (Station default).
        final Matrix userCap = sn.cap.copy();
        final Matrix userClasscap = sn.classcap.copy();

        List<Future<?>> futures = new ArrayList<Future<?>>();
        // The replicas run on pool threads, which do not see this thread's
        // deadline stack: each arms the same absolute deadline, and a replica
        // that stopped on it trips this thread's frame after the join.
        final jline.util.LineTimeout.Deadline deadline = jline.util.LineTimeout.current();
        final java.util.concurrent.atomic.AtomicBoolean anyTripped = new java.util.concurrent.atomic.AtomicBoolean(false);
        for (int t = 0; t < R; t++) {
            final int threadIndex = t;
            final SolverOptions repOptions = options.copy();
            repOptions.samples = perRepSamples;
            repOptions.seed = baseSeed + t;
            repOptions.verbose = VerboseLevel.SILENT;
            futures.add(solverSSA.threadPool.submit(new Runnable() {
                @Override
                public void run() {
                    try (jline.util.LineTimeout.Scope wtmo = jline.util.LineTimeout.arm(deadline)) {
                        runReplica();
                        if (wtmo.tripped()) {
                            anyTripped.set(true);
                        }
                    }
                }

                private void runReplica() {
                    // Solver_ssa draws from this thread's stream (Maths.rand), so seed it for this replica
                    RandomManager.getThreadRandom().setSeed(repOptions.seed);
                    EventCache repEventCache = new EventCache(true, repOptions.config.eventcache);
                    SSAValues result = Solver_ssa.solver_ssa(sn, repEventCache, init_state, repOptions, solverSSA);
                    Matrix probSysState = result.pi;
                    Matrix SSq = result.SSq;
                    Map<Integer, Matrix> arvRates = result.arvRates;
                    Map<Integer, Matrix> depRates = result.depRates;
                    Map<Integer, Matrix> dlyRates = result.dlyRates;
                    Map<Integer, Matrix> tranSysStateRep = result.tranSysState;

                    Matrix XN = new Matrix(1, K);
                    XN.fill(Double.NaN);
                    Matrix UN = new Matrix(M, K);
                    UN.fill(Double.NaN);
                    Matrix QN = new Matrix(M, K);
                    QN.fill(Double.NaN);
                    Matrix RN = new Matrix(M, K);
                    RN.fill(Double.NaN);
                    Matrix TN = new Matrix(M, K);
                    TN.fill(Double.NaN);
                    Matrix CN = new Matrix(1, K);
                    CN.fill(Double.NaN);

                    for (int k = 0; k < K; k++) {
                        int refsf = (int) sn.stationToStateful.get((int) sn.refstat.get(k));
                        Matrix departure = depRates.get(k);
                        Matrix dep_wset_refsf = Matrix.extractColumn(departure, refsf, null);
                        XN.set(k, probSysState.mult(dep_wset_refsf).toDouble());
                        for (int i = 0; i < M; i++) {
                            int isf = (int) sn.stationToStateful.get(i);

                            Matrix dep_isf = Matrix.extractColumn(departure, isf, null);
                            TN.set(i, k, probSysState.mult(dep_isf).toDouble());

                            Matrix ssq_extracted = Matrix.extractColumn(SSq, i * K + k, null);
                            QN.set(i, k, probSysState.mult(ssq_extracted).toDouble());

                            SchedStrategy sched = (SchedStrategy) ((Map<?, ?>) sn.sched).get(sn.stations.get(i));
                            if (sched == SchedStrategy.INF) {
                                UN.set(i, k, QN.get(i, k));
                            } else {
                                Map<?, ?> phStation = (Map<?, ?>) PH.get(sn.stations.get(i));
                                Object phEntry = phStation == null ? null : phStation.get(sn.jobclasses.get(k));
                                if (phEntry != null && !((jline.util.matrix.MatrixCell) phEntry).isEmpty()) {
                                    jline.util.matrix.MatrixCell ph = (jline.util.matrix.MatrixCell) phEntry;
                                    // A LOAD-DEPENDENT STATION IS NORMALIZED BY ITS PEAK CAPACITY,
                                    // max(c, max(alpha)), not by the server count: the scaling
                                    // multiplies the nominal rate, so dividing by c alone reports the
                                    // work delivered against a capacity the station has already
                                    // exceeded, and gives a utilization ABOVE ONE (measured 1.6529 on
                                    // a closed Delay+Queue, N=4, alpha = [1 1.5 2 2.5], where the
                                    // answer is 0.6612). Same ceff as the serial analyzer and CTMC.
                                    double ceff = S.get(i);
                                    if (sn.lldscaling != null && !sn.lldscaling.isEmpty()
                                            && i < sn.lldscaling.getNumRows()) {
                                        for (int j = 0; j < sn.lldscaling.getNumCols(); j++) {
                                            ceff = Math.max(ceff, sn.lldscaling.get(i, j));
                                        }
                                    }
                                    double map_mean = Map_mean.map_mean(ph.get(0), ph.get(1)) / ceff;
                                    // see _kb/06-solver-catalog.md for rationale
                                    boolean stationCapFinite = !Double.isInfinite(userCap.get(i)) && userCap.get(i) < Integer.MAX_VALUE;
                                    boolean classCapFinite = !Double.isInfinite(userClasscap.get(i, k)) && userClasscap.get(i, k) < Integer.MAX_VALUE;
                                    // a reneging job leaves unserved: Util from departures, as the serial analyzer and CTMC
                                    boolean renegingK = jline.solvers.ctmc.handlers.CtmcSignalLossy.renegingClasses(sn, i)[k];
                                    if ((Double.isInfinite(sn.njobs.get(k)) && (stationCapFinite || classCapFinite)) || renegingK) {
                                        UN.set(i, k, TN.get(i, k) * map_mean);
                                    } else {
                                        Matrix arrival = arvRates.get(k);
                                        // arvRates columns are STATEFUL indices, as depRates (a station index read
                                        // another node's arrivals, e.g. a Cache's, and gave Util 0 behind it)
                                        Matrix arv_ik = Matrix.extractColumn(arrival, isf, null);
                                        UN.set(i, k, probSysState.mult(arv_ik).toDouble() * map_mean);
                                    }
                                }
                            }
                        }
                    }

                    // True BAS (BUG-110): a held job counts at its destination
                    Solver_ssa_analyzer_serial.applyBasHeld(sn, tranSysStateRep, QN, UN);

                    // servers held for a pending REPLY: in QLen and Util, not in RespT
                    Matrix QNheld = Solver_ssa_analyzer_serial.replyHeld(sn, tranSysStateRep);
                    Solver_ssa_analyzer_serial.addReplyHeld(QN, UN, QNheld, S);

                    for (int k = 0; k < K; k++) {
                        for (int i = 0; i < M; i++) {
                            if (TN.get(i, k) > 0) {
                                RN.set(i, k, (QN.get(i, k) - QNheld.get(i, k)) / TN.get(i, k));
                            } else {
                                RN.set(i, k, 0);
                            }
                        }
                        CN.set(k, NK.get(k) / XN.get(k));
                    }
                    QN.apply(Double.NaN, 0.0, "equal");
                    CN.apply(Double.NaN, 0.0, "equal");
                    RN.apply(Double.NaN, 0.0, "equal");
                    UN.apply(Double.NaN, 0.0, "equal");
                    XN.apply(Double.NaN, 0.0, "equal");
                    TN.apply(Double.NaN, 0.0, "equal");

                    // this replica's cache hit/miss ratios, as the serial analyzer (delayed hits carved out of the hits)
                    Matrix hit = new Matrix(sn.nstateful, K);
                    Matrix miss = new Matrix(sn.nstateful, K);
                    Matrix dlyHit = new Matrix(sn.nstateful, K);
                    // this replica's retrieval-system expected latency, the serial
                    // analyzer's estimator; NaN where the class has no retrieval system
                    Matrix lat = new Matrix(sn.nstateful, K);
                    lat.fill(Double.NaN);
                    for (int isf = 0; isf < sn.nstateful; isf++) {
                        if (!(sn.stateful.get(isf) instanceof Cache)) {
                            continue;
                        }
                        CacheNodeParam cacheNp = (CacheNodeParam) sn.nodeparam.get(sn.stateful.get(isf));
                        for (int k = 0; k < K && k < cacheNp.hitclass.getNumCols(); k++) {
                            int h = (int) cacheNp.hitclass.get(k);
                            int m = (int) cacheNp.missclass.get(k);
                            if (h == -1 || m == -1) {
                                continue;
                            }
                            double th = probSysState.mult(depRates.get(h).getColumn(isf)).get(0);
                            double tm = probSysState.mult(depRates.get(m).getColumn(isf)).get(0);
                            double dly = (dlyRates != null && dlyRates.get(k) != null)
                                    ? probSysState.mult(dlyRates.get(k).getColumn(isf)).get(0) : 0.0;
                            hit.set(isf, k, Math.max(th - dly, 0.0) / (th + tm));
                            miss.set(isf, k, tm / (th + tm));
                            dlyHit.set(isf, k, dly / (th + tm));
                            lat.set(isf, k, replicaRetrievalLatency(sn, cacheNp, isf, k, QN, th + tm, tranSysStateRep));
                        }
                    }

                    QNs.put(threadIndex, QN);
                    CNs.put(threadIndex, CN);
                    RNs.put(threadIndex, RN);
                    UNs.put(threadIndex, UN);
                    XNs.put(threadIndex, XN);
                    TNs.put(threadIndex, TN);
                    HITs.put(threadIndex, hit);
                    MISSs.put(threadIndex, miss);
                    DLYs.put(threadIndex, dlyHit);
                    LATs.put(threadIndex, lat);
                }
            }));
        }
        solverSSA.threadPool.shutdown();
        try {
            // a replica that throws fails the analyzer instead of being silently left out of the average
            for (Future<?> f : futures) {
                f.get();
            }
        } catch (InterruptedException e) {
            solverSSA.threadPool.shutdownNow();
            Thread.currentThread().interrupt();
            throw new jline.io.LineExternalException(jline.io.ErrorId.external("Interrupted"),
                    "Parallel SSA execution interrupted", e);
        } catch (ExecutionException e) {
            solverSSA.threadPool.shutdownNow();
            throw jline.io.LineException.propagate(e.getCause());
        }
        if (anyTripped.get()) {
            jline.util.LineTimeout.trip();
        }

        Matrix XN = averageMatrices(XNs.values(), R);
        Matrix UN = averageMatrices(UNs.values(), R);
        Matrix QN = averageMatrices(QNs.values(), R);
        Matrix RN = averageMatrices(RNs.values(), R);
        Matrix TN = averageMatrices(TNs.values(), R);
        Matrix CN = averageMatrices(CNs.values(), R);

        // cache actual hit/miss probabilities, averaged across the replicas like every other estimate
        Matrix hitAvg = averageMatrices(HITs.values(), R);
        Matrix missAvg = averageMatrices(MISSs.values(), R);
        // the delayed-hit share too, which this analyzer never wrote (the serial one and MATLAB's parallel one do)
        Matrix dlyAvg = averageMatrices(DLYs.values(), R);
        // the retrieval-system expected latency: the replica average of the serial estimate
        Matrix latAvg = averageMatrices(LATs.values(), R);
        for (int isf = 0; isf < sn.nstateful; isf++) {
            if (!(sn.stateful.get(isf) instanceof Cache)) {
                continue;
            }
            CacheNodeParam cacheNp = (CacheNodeParam) sn.nodeparam.get(sn.stateful.get(isf));
            cacheNp.actualhitprob = new Matrix(1, K);
            cacheNp.actualhitprob.fill(Double.NaN);
            cacheNp.actualmissprob = new Matrix(1, K);
            cacheNp.actualmissprob.fill(Double.NaN);
            for (int k = 0; k < K && k < cacheNp.hitclass.getNumCols(); k++) {
                if ((int) cacheNp.hitclass.get(k) != -1 && (int) cacheNp.missclass.get(k) != -1) {
                    cacheNp.actualhitprob.set(k, hitAvg.get(isf, k));
                    cacheNp.actualmissprob.set(k, missAvg.get(isf, k));
                    if (dlyAvg.get(isf, k) > 0) {
                        if (cacheNp.actualdelayedhitprob == null) {
                            cacheNp.actualdelayedhitprob = new Matrix(1, K);
                            cacheNp.actualdelayedhitprob.fill(0.0);
                        }
                        cacheNp.actualdelayedhitprob.set(k, dlyAvg.get(isf, k));
                    }
                }
            }
            if (cacheNp.actualresidt == null || cacheNp.actualresidt.length() < K) {
                cacheNp.actualresidt = new Matrix(1, K);
                cacheNp.actualresidt.fill(Double.NaN);
            }
            for (int k = 0; k < K && k < cacheNp.hitclass.getNumCols(); k++) {
                cacheNp.actualresidt.set(k, latAvg.get(isf, k));
            }
        }

        SSAResult res = new SSAResult(QN, UN, RN, TN, CN, XN, null, null, sn);
        res.method = "parallel";
        return res;
    }

    /**
     * Retrieval-system expected latency of read class k at the cache of stateful
     * index isf over one replication, the estimator of Solver_ssa_analyzer_serial
     * (eq. latency tot): (in-flight fetches of class k, the population of its
     * retrieval classes in QN, plus the time average of block B over the
     * replication's path) / (hit-class + miss-class departure rate at the cache).
     *
     * @param readRate hit-class plus miss-class departure rate at the cache
     * @return the latency, NaN when class k has no retrieval system or no read reached the cache
     */
    private static double replicaRetrievalLatency(NetworkStruct sn, CacheNodeParam cacheNp, int isf, int k,
                                                  Matrix QN, double readRate,
                                                  Map<Integer, Matrix> tranSysStateRep) {
        List<Integer> rsqi = (cacheNp.retrievalSystemQueueIndices != null)
                ? cacheNp.retrievalSystemQueueIndices.get(k) : null;
        if (rsqi == null || rsqi.isEmpty() || !(readRate > jline.GlobalConstants.Zero)) {
            return Double.NaN;
        }
        int cacheInd = (int) sn.statefulToNode.get(isf);
        int[] rcOrig = jline.lang.state.State.cacheRetrievalClassMap(sn, cacheInd)[2];
        double dk = Solver_ssa_analyzer_serial.blockBMean(tranSysStateRep, isf, rcOrig, k);
        double inflightk = 0.0;
        Matrix rcm = cacheNp.retrievalClasses;
        if (rcm != null && rcm.getNumCols() > k) {
            for (int i = 0; i < rcm.getNumRows(); i++) {
                int rc = (int) rcm.get(i, k);
                if (rc >= 0 && rc < QN.getNumCols()) {
                    for (int ist = 0; ist < QN.getNumRows(); ist++) {
                        inflightk += QN.get(ist, rc);
                    }
                }
            }
        }
        return (inflightk + dk) / readRate;
    }
}
