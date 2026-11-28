package jline.solvers.ssa.analyzers;

import java.util.HashMap;
import java.util.List;
import java.util.Map;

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
import jline.solvers.ssa.SSAResult;
import jline.solvers.ssa.SSAValues;
import jline.solvers.ssa.SolverSSA;
import jline.solvers.ssa.handlers.Solver_ssa;
import jline.util.matrix.Matrix;

public final class Solver_ssa_analyzer_serial {
    private Solver_ssa_analyzer_serial() {}

    public static SSAResult solver_ssa_analyzer_serial(NetworkStruct sn, boolean hash,
                                                       Map<StatefulNode, Matrix> init_state,
                                                       SolverOptions options, SolverSSA solverSSA) {
        int M = sn.nstations;
        int K = sn.nclasses;

        Matrix S = sn.nservers;
        Matrix NK = sn.njobs.transpose();
        Map<jline.lang.nodes.Station, SchedStrategy> schedid = sn.sched;

        Map<jline.lang.nodes.Station, Map<jline.lang.JobClass, jline.util.matrix.MatrixCell>> PH = sn.proc;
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
        // derived START/PREEMPT rates, estimated exactly as TN is
        Matrix StartN = new Matrix(M, K);
        Matrix PreemptN = new Matrix(M, K);
        StartN.zero();
        PreemptN.zero();
        Map<Integer, Matrix> arvRates = result.arvRates;
        Map<Integer, Matrix> depRates = result.depRates;
        Map<Integer, Matrix> dlyRates = result.dlyRates;
        tranSysState = result.tranSysState;
        tranSync = result.tranSync;

        for (int k = 0; k < K; k++) {
            int refsf = (int) sn.stationToStateful.get((int) sn.refstat.get(k));
            Matrix departure = depRates.get(k);
            Matrix dep_wset_refsf = new Matrix(StateSpaceAggr.getNumRows(), 1);
            for (int i = 0; i < StateSpaceAggr.getNumRows(); i++) {
                dep_wset_refsf.set(i, 0, departure.get(i, refsf));
            }
            // toDouble call since 1xn mult nx1
            XN.set(k, probSysState.mult(dep_wset_refsf).toDouble());
        }

        for (int i = 0; i < M; i++) {
            int isf = (int) sn.stationToStateful.get(i);
            for (int k = 0; k < K; k++) {
                Matrix departure = depRates.get(k);
                Matrix dep_wset_isf = new Matrix(StateSpaceAggr.getNumRows(), 1);
                for (int j = 0; j < StateSpaceAggr.getNumRows(); j++) {
                    dep_wset_isf.set(j, 0, departure.get(j, isf));
                }
                TN.set(i, k, probSysState.mult(dep_wset_isf).toDouble());
                // same time average as TN, over the derived tag rates
                if (result.startRates != null) {
                    Matrix startM = result.startRates.get(k);
                    Matrix preemptM = result.preemptRates.get(k);
                    Matrix start_wset = new Matrix(StateSpaceAggr.getNumRows(), 1);
                    Matrix preempt_wset = new Matrix(StateSpaceAggr.getNumRows(), 1);
                    for (int j = 0; j < StateSpaceAggr.getNumRows(); j++) {
                        start_wset.set(j, 0, startM.get(j, isf));
                        preempt_wset.set(j, 0, preemptM.get(j, isf));
                    }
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
                            Matrix arv_wset_isf = new Matrix(StateSpaceAggr.getNumRows(), 1);
                            int c = 0;
                            while (c < StateSpaceAggr.getNumRows()) {
                                arv_wset_isf.set(c, 0, arrival.get(c, isf));
                                c++;
                            }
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
                            Matrix arv_wset_isf = new Matrix(StateSpaceAggr.getNumRows(), 1);
                            int c = 0;
                            while (c < StateSpaceAggr.getNumRows()) {
                                arv_wset_isf.set(c, 0, arrival.get(c, isf));
                                c++;
                            }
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

        // update routing probabilities in nodes with state-dependent routing
        Matrix TNcache = new Matrix(sn.nstateful, K);
        Matrix XNcache = new Matrix(sn.nstateful, K);
        Matrix DNcache = new Matrix(sn.nstateful, K);
        for (int k = 0; k < K; k++) {
            for (int isf = 0; isf < sn.nstateful; isf++) {
                if (sn.nodetype.get(isf) == NodeType.Cache) {
                    double TNcacheValue = probSysState.mult(depRates.get(k).getColumn(isf)).get(0);
                    double XNcacheValue = probSysState.mult(arvRates.get(k).getColumn(isf)).get(0);
                    TNcache.set(isf, k, TNcacheValue);
                    XNcache.set(isf, k, XNcacheValue);
                    if (dlyRates != null && dlyRates.get(k) != null) {
                        DNcache.set(isf, k, probSysState.mult(dlyRates.get(k).getColumn(isf)).get(0));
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

                        // see _kb/06-solver-catalog.md for rationale
                        double actualresidt = Double.NaN;
                        List<Integer> retrievalSystemQueueIndices =
                                (cacheNp.retrievalSystemQueueIndices != null)
                                        ? cacheNp.retrievalSystemQueueIndices.get(k) : null;
                        if (retrievalSystemQueueIndices != null && !retrievalSystemQueueIndices.isEmpty()) {
                            if (!retrievalLatencyWarned) {
                                InputOutput.line_warning("solver_ssa_analyzer_serial",
                                        "Retrieval-system expected latency is not currently implemented; "
                                        + "reporting NaN.");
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
        return ssaResult;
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
        Matrix cumt = tranSysState.get(0);
        int n = cumt.getNumElements();
        if (n == 0) {
            return held;
        }
        double[] dt = new double[n];
        double prev = 0.0;
        for (int t = 0; t < n; t++) {
            double c = cumt.get(t);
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
                double acc = 0.0;
                for (int t = 0; t < n; t++) {
                    acc += dt[t] * X.get(t, c0 + pos);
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
        Matrix cumt = tranSysState.get(0);
        int n = cumt.getNumElements();
        if (n == 0) {
            return;
        }
        double[] dt = new double[n];
        double prev = 0.0;
        for (int t = 0; t < n; t++) {
            double c = cumt.get(t);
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
                double acc = 0.0;
                for (int t = 0; t < n; t++) {
                    acc += dt[t] * X.get(t, c0 + kk);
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
