package jline.solvers.ssa.analyzers;

import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
import java.util.Map;

import org.ejml.data.DMatrixRMaj;
import org.ejml.data.DMatrixSparseCSC;
import org.ejml.ops.DConvertMatrixStruct;

import jline.api.mam.Map_mean;
import jline.io.InputOutput;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodeparam.CacheNodeParam;
import jline.lang.nodes.Cache;
import jline.lang.nodes.StatefulNode;
import jline.lang.state.EventCache;
import jline.solvers.SolverOptions;
import jline.solvers.ssa.SSABatchStats;
import jline.solvers.ssa.SSAResult;
import jline.solvers.ssa.SSAValues;
import jline.solvers.ssa.SolverSSA;
import jline.solvers.ssa.handlers.Solver_ssa;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixEntry;

public final class Solver_ssa_analyzer_serial {
    private Solver_ssa_analyzer_serial() {}

    public static void accumulateTransient(NetworkStruct sn, Map<StatefulNode, Matrix> initial,
                                           SolverOptions options, SolverSSA solver,
                                           Matrix grid, Matrix[][][] means) {
        options.samples++;
        SSAValues path = Solver_ssa.solver_ssa(sn, new EventCache(false, options.config.eventcache),
                initial, options, solver, true);
        Matrix epochs = path.tranSysState.get(0);
        if (epochs.getNumRows() == 0 || epochs.get(epochs.getNumRows() - 1, 0) <= grid.get(grid.getNumRows() - 1, 0)) {
            throw new jline.io.LineInputException(jline.io.ErrorId.input("Option"),
                    "SSA path did not reach the transient horizon. Increase events or the timeout.");
        }
        int[] rows = new int[grid.getNumRows()];
        int step = 0;
        for (int p = 0; p < rows.length; p++) {
            while (epochs.get(step, 0) <= grid.get(p, 0)) {
                step++;
            }
            rows[p] = step;
        }
        double weight = 1.0 / options.config.nreplicas;
        for (int i = 0; i < sn.nstations; i++) {
            int node = (int) sn.stationToNode.get(i);
            int sf = (int) sn.stationToStateful.get(i);
            if (sf < 0) {
                continue;
            }
            SchedStrategy sched = sn.sched.get(sn.stations.get(i));
            double servers = sn.nservers.get(i);
            Matrix raw = path.tranSysState.get(sf + 1);
            Matrix states = new Matrix(rows.length, raw.getNumCols());
            for (int p = 0; p < rows.length; p++) {
                for (int c = 0; c < raw.getNumCols(); c++) {
                    states.set(p, c, raw.get(rows[p], c));
                }
            }
            jline.lang.state.State.StateMarginalStatistics marginal = sched == SchedStrategy.EXT ? null
                    : jline.lang.state.ToMarginal.toMarginal(sn, node, states, null, null, null, null, null);
            boolean sharing = sched == SchedStrategy.PS || sched == SchedStrategy.PSPRIO
                    || sched == SchedStrategy.DPS || sched == SchedStrategy.DPSPRIO
                    || sched == SchedStrategy.GPS || sched == SchedStrategy.GPSPRIO;
            boolean prioritySharing = sched == SchedStrategy.PSPRIO || sched == SchedStrategy.DPSPRIO
                    || sched == SchedStrategy.GPSPRIO;
            boolean weighted = sharing && sched != SchedStrategy.PS && sched != SchedStrategy.PSPRIO;
            boolean gps = sched == SchedStrategy.GPS || sched == SchedStrategy.GPSPRIO;
            for (int p = 0; p < rows.length; p++) {
                double total = 0;
                double bestPriority = Double.POSITIVE_INFINITY;
                double[] shares = new double[sn.nclasses];
                if (sharing) {
                    for (int k = 0; k < sn.nclasses; k++) {
                        shares[k] = marginal.nir.get(p, k);
                        total += shares[k];
                        if (prioritySharing && shares[k] > 0) {
                            bestPriority = Math.min(bestPriority, sn.classprio.get(k));
                        }
                    }
                    boolean saturated = total > servers;
                    total = 0;
                    for (int k = 0; k < sn.nclasses; k++) {
                        if (prioritySharing && saturated && sn.classprio.get(k) != bestPriority) {
                            shares[k] = 0;
                        }
                        if (gps) {
                            shares[k] = shares[k] > 0 ? 1 : 0;
                        }
                        if (weighted) {
                            shares[k] *= sn.schedparam.get(i, k);
                        }
                        total += shares[k];
                    }
                }
                for (int k = 0; k < sn.nclasses; k++) {
                    double jobs = marginal == null ? 0 : marginal.nir.get(p, k);
                    double busy = marginal == null ? 0 : marginal.sir.get(p, k);
                    if (sched == SchedStrategy.INF) {
                        busy = jobs;
                    } else if (sharing) {
                        double divisor = weighted ? total : Math.max(servers, total);
                        busy = divisor > 0 ? shares[k] / divisor : 0;
                    } else if (Double.isFinite(servers) && servers > 0) {
                        busy /= servers;
                    }
                    double rate = path.depRates.get(k).get(path.tranStateIdx[rows[p]], sf);
                    means[0][i][k].set(p, 0, means[0][i][k].get(p, 0) + weight * jobs);
                    means[1][i][k].set(p, 0, means[1][i][k].get(p, 0) + weight * busy);
                    means[2][i][k].set(p, 0, means[2][i][k].get(p, 0) + weight * rate);
                }
            }
        }
    }

    public static SSAResult solver_ssa_analyzer_serial(NetworkStruct sn, boolean hash,
                                                       Map<StatefulNode, Matrix> init_state,
                                                       SolverOptions options, SolverSSA solverSSA) {
        int M = sn.nstations;
        int K = sn.nclasses;

        Matrix NK = sn.njobs.transpose();
        Map<Integer, Matrix> tranSysState = new HashMap<Integer, Matrix>();
        Matrix tranSync = new Matrix(0, 0);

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

        options.samples++;
        solverSSA.eventCache = new EventCache(false, options.config.eventcache);
        // see _kb/06-solver-catalog.md for rationale
        Matrix userCap = sn.cap.copy();
        Matrix userClasscap = sn.classcap.copy();
        SSAValues result = Solver_ssa.solver_ssa(sn, solverSSA.eventCache, init_state, options, solverSSA);
        Matrix probSysState = result.pi;
        Matrix StateSpaceAggr = result.SSq;
        Map<Integer, Matrix> arvRates = result.arvRates;
        Map<Integer, Matrix> depRates = result.depRates;
        Map<Integer, Matrix> dlyRates = result.dlyRates;
        tranSysState = result.tranSysState;
        tranSync = result.tranSync;

        SerialPoint pt = ssaSerialPoint(sn, probSysState, StateSpaceAggr, arvRates, depRates,
                result.startRates, result.preemptRates, tranSysState, userCap, userClasscap);
        XN = pt.XN; UN = pt.UN; QN = pt.QN; TN = pt.TN;
        // derived START/PREEMPT rates, estimated exactly as TN is
        Matrix StartN = pt.StartN;
        Matrix PreemptN = pt.PreemptN;
        Matrix QNheld = pt.QNheld;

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

        // batch means for the confidence intervals, from the same point estimator
        SSABatchStats batchStats = null;
        if (options.confint > 0) {
            batchStats = ssaSerialBatches(sn, result.tranStateIdx, StateSpaceAggr, arvRates, depRates,
                    result.startRates, result.preemptRates, tranSysState, userCap, userClasscap);
        }

        // update routing probabilities in nodes with state-dependent routing
        Matrix TNcache = new Matrix(sn.nstateful, K);
        Matrix XNcache = new Matrix(sn.nstateful, K);
        Matrix DNcache = new Matrix(sn.nstateful, K);
        for (int k = 0; k < K; k++) {
            for (int isf = 0; isf < sn.nstateful; isf++) {
                // nodetype is node-indexed: map the stateful index to its node
                if (sn.nodetype.get((int) sn.statefulToNode.get(isf)) == NodeType.Cache) {
                    double TNcacheValue = probSysState.mult(Matrix.extractColumn(depRates.get(k), isf, null)).get(0);
                    double XNcacheValue = probSysState.mult(Matrix.extractColumn(arvRates.get(k), isf, null)).get(0);
                    TNcache.set(isf, k, TNcacheValue);
                    XNcache.set(isf, k, XNcacheValue);
                    if (dlyRates != null && dlyRates.get(k) != null) {
                        DNcache.set(isf, k, probSysState.mult(Matrix.extractColumn(dlyRates.get(k), isf, null)).get(0));
                    }
                }
            }
        }

        boolean retrievalLatencyWarned = false;
        for (int k = 0; k < K; k++) {
            for (int isf = 0; isf < sn.nstateful; isf++) {
                // index the struct's own stateful list (on FJ tag-augmented
                // structs it differs from the original model's)
                StatefulNode statefulNode = sn.stateful.get(isf);
                if (statefulNode instanceof Cache) {
                    CacheNodeParam cacheNp = (CacheNodeParam) sn.nodeparam.get(statefulNode);
                    if (cacheNp.hitclass.getNumCols() > k) {
                        int h = (int) cacheNp.hitclass.get(k);
                        int m = (int) cacheNp.missclass.get(k);

                        if (cacheNp.actualhitprob == null) {
                            cacheNp.actualhitprob = new Matrix(1, K);
                            cacheNp.actualhitprob.fill(Double.NaN);
                        }
                        if (cacheNp.actualmissprob == null) {
                            cacheNp.actualmissprob = new Matrix(1, K);
                            cacheNp.actualmissprob.fill(Double.NaN);
                        }

                        double actualmissprobValue = Double.NaN;
                        double actualhitprobValue = Double.NaN;
                        double dly = DNcache.get(isf, k);
                        if (h != -1 && m != -1) {
                            double tot = TNcache.get(isf, h) + TNcache.get(isf, m);
                            // The hit-class departure rate already contains the
                            // released delayed hits: a request merged onto an
                            // in-flight fetch is released in the hit class when that
                            // fetch completes. Carve them out rather than adding a
                            // fourth share.
                            actualhitprobValue = Math.max(TNcache.get(isf, h) - dly, 0.0) / tot;
                            actualmissprobValue = TNcache.get(isf, m) / tot;
                            if (dly > 0) {
                                if (cacheNp.actualdelayedhitprob == null) {
                                    cacheNp.actualdelayedhitprob = new Matrix(1, K);
                                    cacheNp.actualdelayedhitprob.fill(0.0);
                                }
                                cacheNp.actualdelayedhitprob.set(k, dly / tot);
                            }
                        }
                        cacheNp.actualhitprob.set(k, actualhitprobValue);
                        cacheNp.actualmissprob.set(k, actualmissprobValue);

                        // Retrieval-system expected latency (eq. latency tot), by Little's law
                        // over the retrieval sub-system, the sample-path twin of the exact
                        // reward the CTMC reports (MATLAB solver_ssa_analyzer_serial.m):
                        //   Z_k = (inflight_k + d_k) / (hit_k + delayed_k + miss_k)
                        // inflight_k: the network population of read class k's retrieval
                        // classes (QN); d_k: the time average over the recorded path of
                        // block B of the cache local state (the merged secondary requests,
                        // one trailing column per retrieval class in cacheRetrievalClassMap
                        // order); denominator: the hit-class plus miss-class departure rate
                        // at the cache, since delayed hits depart in the hit class.
                        double actualresidt = Double.NaN;
                        List<Integer> retrievalSystemQueueIndices =
                                (cacheNp.retrievalSystemQueueIndices != null)
                                        ? cacheNp.retrievalSystemQueueIndices.get(k) : null;
                        if (retrievalSystemQueueIndices != null && !retrievalSystemQueueIndices.isEmpty()) {
                            int cacheInd = (int) sn.statefulToNode.get(isf);
                            int[] rcOrig = jline.lang.state.State.cacheRetrievalClassMap(sn, cacheInd)[2];
                            double dk = blockBMean(tranSysState, isf, rcOrig, k);
                            double inflightk = 0.0;
                            Matrix rcm = cacheNp.retrievalClasses;
                            if (rcm != null && rcm.getNumCols() > k) {
                                for (int i = 0; i < rcm.getNumRows(); i++) {
                                    int rc = (int) rcm.get(i, k);
                                    if (rc >= 0 && rc < QN.getNumCols()) {
                                        for (int ist = 0; ist < QN.getNumRows(); ist++) {
                                            double q = QN.get(ist, rc);
                                            if (!Double.isNaN(q)) {
                                                inflightk += q;
                                            }
                                        }
                                    }
                                }
                            }
                            double readRate = 0.0;
                            if (h >= 0) {
                                readRate += TNcache.get(isf, h);
                            }
                            if (m >= 0) {
                                readRate += TNcache.get(isf, m);
                            }
                            if (readRate > jline.GlobalConstants.Zero) {
                                actualresidt = (inflightk + dk) / readRate;
                            } else if (!retrievalLatencyWarned) {
                                InputOutput.line_warning("solver_ssa_analyzer_serial",
                                        "Cache receives no read requests; reporting NaN expected latency.");
                                retrievalLatencyWarned = true;
                            }
                        }

                        if (cacheNp.actualresidt == null) {
                            cacheNp.actualresidt = new Matrix(1, K);
                            cacheNp.actualresidt.fill(Double.NaN);
                        }
                        cacheNp.actualresidt.set(k, actualresidt);
                    }
                }
            }
        }

        // matrices QN, CN, RN, UN, XN, TN, where they are Double.isNan set to 0
        QN.apply(Double.NaN, 0.0, "equal");
        CN.apply(Double.NaN, 0.0, "equal");
        RN.apply(Double.NaN, 0.0, "equal");
        UN.apply(Double.NaN, 0.0, "equal");
        XN.apply(Double.NaN, 0.0, "equal");
        TN.apply(Double.NaN, 0.0, "equal");

        SSAResult ssaResult = new SSAResult(QN, UN, RN, TN, CN, XN, tranSysState, tranSync, sn);
        ssaResult.startRate = StartN;
        ssaResult.preemptRate = PreemptN;
        ssaResult.tranTags = result.tranTags;
        ssaResult.batchStats = batchStats;
        return ssaResult;
    }

    /**
     * Time average over the recorded path of block B of a retrieval cache, the
     * secondary requests merged onto in-flight fetches, summed over the retrieval
     * classes whose originating (read) class is k. Block B trails the cache local
     * row, one column per retrieval class in State.cacheRetrievalClassMap order.
     *
     * @param tranSysState recorded trajectory: get(0) cumulative time, get(1+isf) the rows
     * @param isf          stateful index of the cache
     * @param rcOrig       originating class of each retrieval class (cacheRetrievalClassMap)
     * @param k            read class (0-based)
     * @return the mean merged secondary requests of class k, 0 without a trajectory
     */
    static double blockBMean(Map<Integer, Matrix> tranSysState, int isf, int[] rcOrig, int k) {
        int nrc = rcOrig.length;
        if (nrc == 0 || tranSysState == null || tranSysState.get(0) == null || tranSysState.get(1 + isf) == null) {
            return 0.0;
        }
        double[] cumt = vectorValues(tranSysState.get(0));
        int n = cumt.length;
        Matrix X = tranSysState.get(1 + isf);
        if (n == 0 || X.getNumCols() < nrc) {
            return 0.0;
        }
        double[] dt = new double[n];
        double prev = 0.0;
        for (int t = 0; t < n; t++) {
            dt[t] = cumt[t] - prev;
            prev = cumt[t];
        }
        double total = prev;
        if (total <= 0) {
            return 0.0;
        }
        int b0 = X.getNumCols() - nrc;
        double acc = 0.0;
        for (int j = 0; j < nrc; j++) {
            if (rcOrig[j] != k) {
                continue;
            }
            for (int t = 0; t < n; t++) {
                acc += dt[t] * X.get(t, b0 + j);
            }
        }
        return acc / total;
    }

    /** One evaluation of the serial point estimator (see ssaSerialPoint). */
    static final class SerialPoint {
        Matrix XN, UN, QN, TN, StartN, PreemptN, QNheld;
    }

    /**
     * The serial engine's steady-state point estimator: XN, UN, QN, TN and the
     * derived START/PREEMPT rates from a state distribution {@code probSysState}
     * over the unique states of the path, plus the BAS and REPLY corrections read
     * from the trajectory {@code tranSysState}. Applied once to the whole path for
     * the reported values and once per batch for the batch-means intervals, so
     * each interval belongs to the estimator it is reported with. Port of MATLAB
     * ssa_serial_point.
     */
    static SerialPoint ssaSerialPoint(NetworkStruct sn, Matrix probSysState, Matrix StateSpaceAggr,
                                      Map<Integer, Matrix> arvRates, Map<Integer, Matrix> depRates,
                                      Map<Integer, Matrix> startRates, Map<Integer, Matrix> preemptRates,
                                      Map<Integer, Matrix> tranSysState, Matrix userCap, Matrix userClasscap) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix S = sn.nservers;
        Map<jline.lang.nodes.Station, SchedStrategy> schedid = sn.sched;
        Map<jline.lang.nodes.Station, Map<jline.lang.JobClass, jline.util.matrix.MatrixCell>> PH = sn.proc;
        Matrix XN = new Matrix(1, K);
        XN.fill(Double.NaN);
        Matrix UN = new Matrix(M, K);
        UN.fill(Double.NaN);
        Matrix QN = new Matrix(M, K);
        QN.fill(Double.NaN);
        Matrix TN = new Matrix(M, K);
        TN.fill(Double.NaN);
        Matrix StartN = new Matrix(M, K);
        Matrix PreemptN = new Matrix(M, K);
        StartN.zero();
        PreemptN.zero();

        for (int k = 0; k < K; k++) {
            int refsf = (int) sn.stationToStateful.get((int) sn.refstat.get(k));
            Matrix departure = depRates.get(k);
            Matrix dep_wset_refsf = Matrix.extractColumn(departure, refsf, null);
            // toDouble call since 1xn mult nx1
            XN.set(k, probSysState.mult(dep_wset_refsf).toDouble());
        }

        for (int i = 0; i < M; i++) {
            int isf = (int) sn.stationToStateful.get(i);
            for (int k = 0; k < K; k++) {
                Matrix departure = depRates.get(k);
                Matrix dep_wset_isf = Matrix.extractColumn(departure, isf, null);
                TN.set(i, k, probSysState.mult(dep_wset_isf).toDouble());
                // same time average as TN, over the derived tag rates
                if (startRates != null) {
                    Matrix startM = startRates.get(k);
                    Matrix preemptM = preemptRates.get(k);
                    Matrix start_wset = Matrix.extractColumn(startM, isf, null);
                    Matrix preempt_wset = Matrix.extractColumn(preemptM, isf, null);
                    StartN.set(i, k, probSysState.mult(start_wset).toDouble());
                    PreemptN.set(i, k, probSysState.mult(preempt_wset).toDouble());
                }

                Matrix ssaggr_wset_isf =
                        Matrix.extract(StateSpaceAggr, 0, StateSpaceAggr.getNumRows(), i * K + k, i * K + k + 1);
                QN.set(i, k, probSysState.mult(ssaggr_wset_isf).toDouble());
            }
            // see _kb/06-solver-catalog.md for rationale
            boolean stationCapFinite = !Double.isInfinite(userCap.get(i)) && userCap.get(i) < Integer.MAX_VALUE;
            boolean[] canDropClass = new boolean[K];
            for (int r = 0; r < K; r++) {
                boolean classCapFinite = !Double.isInfinite(userClasscap.get(i, r)) && userClasscap.get(i, r) < Integer.MAX_VALUE;
                canDropClass[r] = Double.isInfinite(sn.njobs.get(r)) && (stationCapFinite || classCapFinite);
            }
            // A reneging job leaves unserved, so arrivals overstate the work served: Util comes from the departures
            // instead, as in the CTMC analyzer (lam .8, mu 1, Exp(.5) patience: was 0.8 = ArvR/mu, served work ~0.595)
            boolean[] reneging = jline.solvers.ctmc.handlers.CtmcSignalLossy.renegingClasses(sn, i);
            for (int r = 0; r < K; r++) {
                canDropClass[r] = canDropClass[r] || reneging[r];
            }
            SchedStrategy sched = schedid.get(sn.stations.get(i));
            if (sched == SchedStrategy.INF) {
                int k = 0;
                while (k < K) {
                    UN.set(i, k, QN.get(i, k));
                    // a global dependence re-times the think time too, so its declared peak normalizes the
                    // delay row as well (T*E[S]/peak, as SolverCTMC and LDES)
                    if (sn.gdscaling != null && sn.gdscalingpeak != null && i < sn.gdscalingpeak.getNumRows()) {
                        double pk = sn.gdscalingpeak.get(i, k);
                        double mu = sn.rates.get(i, k);
                        if (pk > 0 && mu > 0 && Double.isFinite(mu)) {
                            UN.set(i, k, TN.get(i, k) / mu / pk);
                        }
                    }
                    k++;
                }
            } else if (sched == SchedStrategy.PS || sched == SchedStrategy.DPS || sched == SchedStrategy.GPS
                    || sched == SchedStrategy.PSPRIO || sched == SchedStrategy.DPSPRIO || sched == SchedStrategy.GPSPRIO) {
                if ((sn.lldscaling == null || sn.lldscaling.isEmpty())
                        && (sn.cdscaling == null || sn.cdscaling.isEmpty())
                        && (sn.jdscaling == null || sn.jdscaling.isEmpty())
                        && sn.gdscaling == null) {
                    int k = 0;
                    while (k < K) {
                        // FJ tag-augmented structs: skip zero-visit classes (see
                        // the FCFS branch below for the rationale)
                        boolean fjVisitZeroPs = false;
                        if (sn.isfjaugmented) {
                            for (int cc = 0; cc < sn.chains.getNumRows(); cc++) {
                                if (sn.chains.get(cc, k) > 0) {
                                    fjVisitZeroPs = (sn.visits.get(cc).get(isf, k) == 0.0);
                                    break;
                                }
                            }
                        }
                        if (!fjVisitZeroPs && !PH.get(sn.stations.get(i)).get(sn.jobclasses.get(k)).isEmpty()) {
                            Matrix arrival = arvRates.get(k);
                            Matrix arv_wset_isf = Matrix.extractColumn(arrival, isf, null);
                            // see _kb/06-solver-catalog.md for rationale
                            if (canDropClass[k] || sn.isfjaugmented) {
                                UN.set(i, k, TN.get(i, k) / sn.rates.get(i, k) / S.get(i));
                            } else {
                                UN.set(i, k, probSysState.mult(arv_wset_isf).toDouble() / sn.rates.get(i, k) / S.get(i));
                            }
                        }
                        k++;
                    }
                } else {
                    // see _kb/06-solver-catalog.md for rationale
                    double ceffLd = S.get(i);
                    if (sn.lldscaling != null && !sn.lldscaling.isEmpty() && i < sn.lldscaling.getNumRows()) {
                        for (int cidx = 0; cidx < sn.lldscaling.getNumCols(); cidx++) {
                            ceffLd = Math.max(ceffLd, sn.lldscaling.get(i, cidx));
                        }
                    }
                    Matrix cdPeakVec = (sn.cdscaling != null && sn.cdscaling.get(sn.stations.get(i)) != null
                            && sn.cdscalingpeak != null) ? sn.cdscalingpeak.get(sn.stations.get(i)) : null;
                    Matrix jdPeakVec = (sn.jdscaling != null && sn.jdscaling.get(sn.stations.get(i)) != null
                            && sn.jdscalingpeak != null) ? sn.jdscalingpeak.get(sn.stations.get(i)) : null;
                    // A global (Whittle) dependence rescales the service rate the
                    // same way, so the peak it declares normalizes Util too.
                    Matrix gdPeakVec = (sn.gdscaling != null && sn.gdscalingpeak != null)
                            ? sn.gdscalingpeak.getRow(i) : null;
                    int col = 0;
                    while (col < K) {
                        if (!PH.get(sn.stations.get(i)).get(sn.jobclasses.get(col)).isEmpty()) {
                            double meanSvcLd = Map_mean.map_mean(
                                    PH.get(sn.stations.get(i)).get(sn.jobclasses.get(col)).get(0),
                                    PH.get(sn.stations.get(i)).get(sn.jobclasses.get(col)).get(1));
                            // effective peak = product of the declared class- and
                            // joint-dependence peaks; fall back to ceffLd only when neither is set.
                            double cdiv;
                            if (cdPeakVec != null || jdPeakVec != null || gdPeakVec != null) {
                                cdiv = 1.0;
                                if (cdPeakVec != null) cdiv *= cdPeakVec.get(0, col);
                                if (jdPeakVec != null) cdiv *= jdPeakVec.get(0, col);
                                if (gdPeakVec != null) cdiv *= gdPeakVec.get(0, col);
                            } else {
                                cdiv = ceffLd;
                            }
                            if (cdiv > 0) {
                                UN.set(i, col, TN.get(i, col) * meanSvcLd / cdiv);
                            } else {
                                UN.set(i, col, 0.0);
                            }
                        }
                        col++;
                    }
                }
            } else {
                if ((sn.lldscaling == null || sn.lldscaling.isEmpty())
                        && (sn.cdscaling == null || sn.cdscaling.isEmpty())
                        && (sn.jdscaling == null || sn.jdscaling.isEmpty())
                        && sn.gdscaling == null) {
                    int k = 0;
                    while (k < K) {
                        // see _kb/06-solver-catalog.md for rationale
                        boolean fjVisitZero = false;
                        if (sn.isfjaugmented) {
                            for (int cc = 0; cc < sn.chains.getNumRows(); cc++) {
                                if (sn.chains.get(cc, k) > 0) {
                                    fjVisitZero = (sn.visits.get(cc).get(isf, k) == 0.0);
                                    break;
                                }
                            }
                        }
                        if (!fjVisitZero && !PH.get(sn.stations.get(i)).get(sn.jobclasses.get(k)).isEmpty()) {
                            Matrix arrival = arvRates.get(k);
                            Matrix arv_wset_isf = Matrix.extractColumn(arrival, isf, null);
                            double map_mean = Map_mean.map_mean(
                                    PH.get(sn.stations.get(i)).get(sn.jobclasses.get(k)).get(0),
                                    PH.get(sn.stations.get(i)).get(sn.jobclasses.get(k)).get(1)) / S.get(i);
                            if (canDropClass[k] || sn.isfjaugmented) {
                                UN.set(i, k, TN.get(i, k) * map_mean);
                            } else {
                                UN.set(i, k, probSysState.mult(arv_wset_isf).toDouble() * map_mean);
                            }
                        }
                        k++;
                    }
                } else {
                    // see _kb/06-solver-catalog.md for rationale
                    double ceffLd = S.get(i);
                    if (sn.lldscaling != null && !sn.lldscaling.isEmpty() && i < sn.lldscaling.getNumRows()) {
                        for (int cidx = 0; cidx < sn.lldscaling.getNumCols(); cidx++) {
                            ceffLd = Math.max(ceffLd, sn.lldscaling.get(i, cidx));
                        }
                    }
                    Matrix cdPeakVec = (sn.cdscaling != null && sn.cdscaling.get(sn.stations.get(i)) != null
                            && sn.cdscalingpeak != null) ? sn.cdscalingpeak.get(sn.stations.get(i)) : null;
                    Matrix jdPeakVec = (sn.jdscaling != null && sn.jdscaling.get(sn.stations.get(i)) != null
                            && sn.jdscalingpeak != null) ? sn.jdscalingpeak.get(sn.stations.get(i)) : null;
                    // A global (Whittle) dependence rescales the service rate the
                    // same way, so the peak it declares normalizes Util too.
                    Matrix gdPeakVec = (sn.gdscaling != null && sn.gdscalingpeak != null)
                            ? sn.gdscalingpeak.getRow(i) : null;
                    int col = 0;
                    while (col < K) {
                        if (!PH.get(sn.stations.get(i)).get(sn.jobclasses.get(col)).isEmpty()) {
                            double meanSvcLd = Map_mean.map_mean(
                                    PH.get(sn.stations.get(i)).get(sn.jobclasses.get(col)).get(0),
                                    PH.get(sn.stations.get(i)).get(sn.jobclasses.get(col)).get(1));
                            // effective peak = product of the declared class- and
                            // joint-dependence peaks; fall back to ceffLd only when neither is set.
                            double cdiv;
                            if (cdPeakVec != null || jdPeakVec != null || gdPeakVec != null) {
                                cdiv = 1.0;
                                if (cdPeakVec != null) cdiv *= cdPeakVec.get(0, col);
                                if (jdPeakVec != null) cdiv *= jdPeakVec.get(0, col);
                                if (gdPeakVec != null) cdiv *= gdPeakVec.get(0, col);
                            } else {
                                cdiv = ceffLd;
                            }
                            if (cdiv > 0) {
                                UN.set(i, col, TN.get(i, col) * meanSvcLd / cdiv);
                            } else {
                                UN.set(i, col, 0.0);
                            }
                        }
                        col++;
                    }
                }
            }
        }

        // True BAS (BUG-110): a held job counts at its destination, as in SolverCTMC.
        applyBasHeld(sn, tranSysState, QN, UN);

        // Synchronous calls (REPLY signals): a blocked caller still HOLDS its server, so
        // the held servers count in QLen and Util but not in RespT, as in SolverCTMC.
        Matrix QNheld = replyHeld(sn, tranSysState);
        addReplyHeld(QN, UN, QNheld, S);

        SerialPoint pt = new SerialPoint();
        pt.XN = XN; pt.UN = UN; pt.QN = QN; pt.TN = TN;
        pt.StartN = StartN; pt.PreemptN = PreemptN; pt.QNheld = QNheld;
        return pt;
    }

    /**
     * Batch means of the serial engine. The kept path (already past its warmup
     * discard, see Solver_ssa) is cut into SSABatchStats.BATCHES contiguous
     * stretches of equal step count; each is re-weighted into its own state
     * distribution through the step-to-state map {@code idx} and passed to
     * ssaSerialPoint with its own slice of the trajectory. RN per batch is the
     * ratio (QN - held)/TN, as for the point value. Null when a stretch would
     * hold fewer than SSABatchStats.MIN_BATCH_EVENTS steps. Port of MATLAB
     * ssa_serial_batches.
     */
    static SSABatchStats ssaSerialBatches(NetworkStruct sn, int[] idx, Matrix StateSpaceAggr,
                                          Map<Integer, Matrix> arvRates, Map<Integer, Matrix> depRates,
                                          Map<Integer, Matrix> startRates, Map<Integer, Matrix> preemptRates,
                                          Map<Integer, Matrix> tranSysState, Matrix userCap, Matrix userClasscap) {
        if (idx == null || tranSysState == null || tranSysState.get(0) == null) {
            return null;
        }
        int M = sn.nstations;
        int K = sn.nclasses;
        int nRows = idx.length;
        int B = SSABatchStats.BATCHES;
        int L = nRows / B;
        if (L < SSABatchStats.MIN_BATCH_EVENTS) {
            return null;
        }
        double[] cumt = vectorValues(tranSysState.get(0));
        double[] dt = new double[nRows];
        double prev = 0.0;
        for (int t = 0; t < nRows; t++) {
            double c = cumt[t];
            dt[t] = c - prev;
            prev = c;
        }
        int nU = StateSpaceAggr.getNumRows();
        SSABatchStats bs = new SSABatchStats(B, M, K);
        for (int b = 0; b < B; b++) {
            int r0 = b * L;
            int r1 = (b < B - 1) ? (b + 1) * L : nRows;
            int nb = r1 - r0;
            DMatrixRMaj wD = new DMatrixRMaj(1, nU);
            double wsum = 0.0;
            for (int t = r0; t < r1; t++) {
                wD.data[idx[t]] += dt[t];
                wsum += dt[t];
            }
            Matrix w = denseToSparse(wD);
            if (wsum <= 0) {
                return null;
            }
            w.scaleEq(1.0 / wsum);
            Map<Integer, Matrix> slice = new HashMap<Integer, Matrix>();
            DMatrixRMaj ctD = new DMatrixRMaj(nb, 1);
            double acc = 0.0;
            for (int t = r0; t < r1; t++) {
                acc += dt[t];
                ctD.data[t - r0] = acc;
            }
            slice.put(0, denseToSparse(ctD));
            for (Map.Entry<Integer, Matrix> e : tranSysState.entrySet()) {
                if (e.getKey() == 0) {
                    continue;
                }
                Matrix X = e.getValue();
                slice.put(e.getKey(), (X == null || X.isEmpty()) ? X
                        : Matrix.extract(X, r0, r1, 0, X.getNumCols()));
            }
            SerialPoint pt = ssaSerialPoint(sn, w, StateSpaceAggr, arvRates, depRates,
                    startRates, preemptRates, slice, userCap, userClasscap);
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    double q = nanToZero(pt.QN.get(i, k));
                    double u = nanToZero(pt.UN.get(i, k));
                    double tp = nanToZero(pt.TN.get(i, k));
                    bs.Q[b][i][k] = q;
                    bs.U[b][i][k] = u;
                    bs.T[b][i][k] = tp;
                    bs.R[b][i][k] = tp > 0 ? (q - pt.QNheld.get(i, k)) / tp : 0.0;
                }
            }
        }
        return bs;
    }

    /**
     * The entries of a row or column vector, read in one pass over its stored
     * entries. A sparse (CSC) vector answers get(t) with a linear scan of its
     * column, so reading a trajectory column entry by entry was quadratic in the
     * sample count (_kb/07-cross-language-parity.md, "superlinear").
     */
    static double[] vectorValues(Matrix v) {
        double[] out = new double[v.getNumElements()];
        boolean isColumn = v.getNumCols() == 1;
        Iterator<MatrixEntry> it = v.nonZeroIterator();
        while (it.hasNext()) {
            MatrixEntry e = it.next();
            out[isColumn ? e.row : e.col] = e.value;
        }
        return out;
    }

    /** Sparse copy of a dense matrix without its zeros, built in one pass. */
    private static Matrix denseToSparse(DMatrixRMaj d) {
        return new Matrix((org.ejml.data.DMatrix) DConvertMatrixStruct.convert(d, (DMatrixSparseCSC) null, 0.0));
    }

    private static double nanToZero(double v) {
        return Double.isNaN(v) ? 0.0 : v;
    }

    /**
     * Time-averaged servers held for a pending REPLY signal, per (station, calling
     * class). The hold lives in the reply block at the tail of the caller's local
     * state (ReplyBlock), which State.toMarginal does not see; SolverCTMC adds the
     * same block mean to QLen and Util. Read from the recorded trajectory:
     * tranSysState.get(0) is the cumulative time and tranSysState.get(1+isf) the
     * state of stateful node isf over each step. Port of MATLAB ssa_reply_held.
     *
     * @param sn           network structure
     * @param tranSysState recorded trajectory of the serial engine
     * @return (nstations x nclasses) mean held servers, all zero without replies
     */
    public static Matrix replyHeld(NetworkStruct sn, Map<Integer, Matrix> tranSysState) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix held = new Matrix(M, K);
        held.zero();
        if (!Solver_ssa_analyzer.hasReply(sn) || tranSysState == null || tranSysState.get(0) == null) {
            return held;
        }
        double[] cumt = vectorValues(tranSysState.get(0));
        int n = cumt.length;
        if (n == 0) {
            return held;
        }
        double[] dt = new double[n];
        double prev = 0.0;
        for (int t = 0; t < n; t++) {
            double c = cumt[t];
            dt[t] = c - prev;
            prev = c;
        }
        double total = prev;
        if (total <= 0) {
            return held;
        }
        for (int ist = 0; ist < M; ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            if (!jline.lang.state.ReplyBlock.holds(sn, ind)) {
                continue;
            }
            jline.lang.state.ReplyBlock.Info rinfo = jline.lang.state.ReplyBlock.info(sn, ind);
            if (rinfo.width == 0) {
                continue;
            }
            int isf = (int) sn.nodeToStateful.get(ind);
            Matrix X = tranSysState.get(1 + isf);
            if (X == null) {
                continue;
            }
            // the block trails the row; the buffer may have grown on the left only
            int c0 = X.getNumCols() - rinfo.width;
            int pos = 0;
            for (int r : rinfo.classes) {
                double[] xc = vectorValues(Matrix.extractColumn(X, c0 + pos, null));
                double acc = 0.0;
                for (int t = 0; t < n; t++) {
                    acc += dt[t] * xc[t];
                }
                held.set(ist, r, acc / total);
                pos++;
            }
        }
        return held;
    }

    /**
     * True BAS (BUG-110) destination-convention QLen attribution on the sampled path, the
     * twin of the shift in Solver_ctmc_analyzer: the trailing held-job block of a blocking
     * station counts, per target code (BasBlock.codes), the completed class-r jobs it holds
     * for station jst, where they will enter as class s. State.toMarginal counts them at the
     * holding station; their time-averaged count moves from (ist, r) to (jst, s) instead, and
     * at an INF station it also leaves Util (a delay's Util is its QLen; a held job does no
     * work). Port of MATLAB ssa_bas_held. QN and UN are updated in place.
     */
    static void applyBasHeld(NetworkStruct sn, Map<Integer, Matrix> tranSysState, Matrix QN, Matrix UN) {
        if (sn.isbasblocking == null || tranSysState == null || tranSysState.get(0) == null) {
            return;
        }
        double[] cumt = vectorValues(tranSysState.get(0));
        int n = cumt.length;
        if (n == 0) {
            return;
        }
        double[] dt = new double[n];
        double prev = 0.0;
        for (int t = 0; t < n; t++) {
            double c = cumt[t];
            dt[t] = c - prev;
            prev = c;
        }
        double total = prev;
        if (total <= 0) {
            return;
        }
        for (int ist = 0; ist < sn.nstations; ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            if (!jline.lang.state.BasBlock.isBlocking(sn, ind)) {
                continue;
            }
            int[] codes = jline.lang.state.BasBlock.codes(sn, ind);
            int nc = jline.lang.state.BasBlock.ncols(codes);
            int isf = (int) sn.nodeToStateful.get(ind);
            Matrix X = tranSysState.get(1 + isf);
            if (codes.length == 0 || X == null || X.getNumCols() < nc) {
                continue;
            }
            // the block trails the row; the buffer may have grown on the left only
            int c0 = X.getNumCols() - nc;
            boolean inf = sn.sched.get(sn.stations.get(ist)) == SchedStrategy.INF;
            for (int kk = 0; kk < codes.length; kk++) {
                double[] xc = vectorValues(Matrix.extractColumn(X, c0 + kk, null));
                double acc = 0.0;
                for (int t = 0; t < n; t++) {
                    acc += dt[t] * xc[t];
                }
                double shift = acc / total;
                if (shift <= 0) {
                    continue;
                }
                int[] rjs = jline.lang.state.BasBlock.decode(sn, codes[kk]);
                QN.set(ist, rjs[0], QN.get(ist, rjs[0]) - shift);
                QN.set(rjs[1], rjs[2], QN.get(rjs[1], rjs[2]) + shift);
                if (inf) {
                    UN.set(ist, rjs[0], UN.get(ist, rjs[0]) - shift);
                }
            }
        }
    }

    /**
     * Adds the held servers to QLen and to Util (one held server is 1/S of the
     * station), in place.
     */
    static void addReplyHeld(Matrix QN, Matrix UN, Matrix held, Matrix S) {
        for (int i = 0; i < held.getNumRows(); i++) {
            for (int k = 0; k < held.getNumCols(); k++) {
                double h = held.get(i, k);
                if (h == 0.0) {
                    continue;
                }
                double q = QN.get(i, k);
                double u = UN.get(i, k);
                QN.set(i, k, (Double.isNaN(q) ? 0.0 : q) + h);
                UN.set(i, k, (Double.isNaN(u) ? 0.0 : u) + h / S.get(i));
            }
        }
    }
}
