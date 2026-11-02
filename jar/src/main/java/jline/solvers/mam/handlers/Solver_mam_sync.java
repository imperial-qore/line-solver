/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.mam.handlers;

import jline.GlobalConstants;
import jline.api.qsys.QsysMgckSyncResult;
import jline.api.qsys.QsysServiceLaw;
import jline.api.qsys.Qsys_mgck_sync;
import jline.io.ErrorId;
import jline.io.InputOutput;
import jline.io.LineUnsupportedException;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.DropStrategy;
import jline.lang.constant.ProcessType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Station;
import jline.solvers.SolverOptions;
import jline.solvers.mam.MAMResult;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * The 'sync.faster' and 'sync.slower' methods of SolverMAM: the synchronous
 * approximation of an M/G/c/K station with dual bounds, {@link Qsys_mgck_sync},
 * on the shape {@link #applicable} accepts. 'sync.faster' returns lower bounds on
 * the mean queue length, response time and loss probability, 'sync.slower' upper
 * ones; options.config.sync_phases selects the phase expansion.
 *
 * <p>Port of MATLAB {@code solver_mam_sync.m} and {@code mam_sync_applicable.m}.
 */
public final class Solver_mam_sync {

    private Solver_mam_sync() {
    }

    /** Outcome of {@link #applicable}: an empty reason when the methods apply, and what qsys_mgck_sync needs. */
    public static final class Applicability {
        /** Empty when the sync methods can answer the model, otherwise what does not fit. */
        public String reason = "";
        public double lambda;
        public int c;
        public int K;
        public QsysServiceLaw svc;
        public int nphases;
        public int srcIdx = -1;
        public int qIdx = -1;

        public boolean ok() {
            return reason.isEmpty();
        }

        private Applicability refuse(String why) {
            reason = why;
            return this;
        }
    }

    /**
     * Can the 'sync.faster' / 'sync.slower' methods answer this model?
     *
     * <p>THE RULE IS A SHAPE: the synchronous approximation is a model of one
     * M/G/c/K station, so the network must be a single open class with one Source
     * (Poisson) and one FCFS Queue with a finite capacity and the drop rule, every
     * completion leaving the network. The service law must be one the embedded
     * chain can take exactly: deterministic, or phase type. The synchronous phase
     * expansion (options.config.sync_phases &gt;= 1) needs it deterministic.
     *
     * <p>ONE PREDICATE, THREE CALLERS: SolverMAM.supportsModelMethod, the analyzer
     * arm and {@link #solver_mam_sync}. It must be given the struct BEFORE
     * SnNonmarkovToPh, which retags the declared law.
     */
    public static Applicability applicable(NetworkStruct sn, SolverOptions options) {
        Applicability par = new Applicability();
        int nph = 0;
        Object cfg = (options == null || options.config == null) ? null : options.config.get("sync_phases");
        if (cfg != null) {
            double v = (cfg instanceof Number) ? ((Number) cfg).doubleValue() : Double.NaN;
            if (!(v >= 0.0) || Math.floor(v) != v || Double.isInfinite(v)) {
                return par.refuse("options.config.sync_phases must be a non-negative integer.");
            }
            nph = (int) v;
        }
        if (sn.nclasses != 1 || Double.isFinite(sn.njobs.get(0))) {
            return par.refuse("The sync methods require a single open class.");
        }
        int nSrc = 0, nQ = 0, srcIdx = -1, qIdx = -1;
        for (int i = 0; i < sn.nstations; i++) {
            if (sn.sched.get(sn.stations.get(i)) == SchedStrategy.EXT) {
                nSrc++;
                srcIdx = i;
            } else {
                nQ++;
                qIdx = i;
            }
        }
        if (sn.nstations != 2 || nSrc != 1 || nQ != 1) {
            return par.refuse("The sync methods require exactly one Source and one Queue station.");
        }
        Station src = sn.stations.get(srcIdx);
        Station queue = sn.stations.get(qIdx);
        JobClass jc = sn.jobclasses.get(0);
        SchedStrategy qsched = sn.sched.get(queue);
        if (qsched != SchedStrategy.FCFS) {
            return par.refuse("The sync methods require an FCFS queue; the station uses "
                    + SchedStrategy.toText(qsched)
                    + ". The synchronous approximation is a model of the M/G/c/K FIFO queue.");
        }
        ProcessType srcPt = sn.procid.get(src).get(jc);
        if (srcPt != ProcessType.EXP || (sn.phases != null && !sn.phases.isEmpty()
                && sn.phases.get(srcIdx, 0) > 1)) {
            return par.refuse("The sync methods require Poisson (exponential) arrivals.");
        }
        // every completion at the queue leaves the network: no feedback to the queue
        int qrow = (int) sn.stationToStateful.get(qIdx) * sn.nclasses;
        if (sn.rt.get(qrow, qrow) > 0) {
            return par.refuse("The sync methods do not support feedback: every completion must leave the network.");
        }
        boolean setup = sn.hassetup != null && !sn.hassetup.isEmpty() && sn.hassetup.get(qIdx, 0) != 0.0;
        boolean ld = false;
        if (sn.lldscaling != null && !sn.lldscaling.isEmpty()) {
            for (int j = 0; j < sn.lldscaling.getNumCols(); j++) {
                if (sn.lldscaling.get(qIdx, j) != 1.0) {
                    ld = true;
                }
            }
        }
        if (setup || ld) {
            return par.refuse("The sync methods do not support setup times or load dependence.");
        }
        double c = sn.nservers.get(qIdx);
        double K = sn.cap.get(qIdx);
        if (Double.isInfinite(c) || c >= (double) GlobalConstants.MaxInt || c < 1) {
            return par.refuse("The sync methods require a finite number of servers.");
        }
        // an uncapped station carries MaxInt rather than Inf in sn.cap
        if (Double.isInfinite(K) || K >= (double) GlobalConstants.MaxInt) {
            return par.refuse("The sync methods require a finite capacity: the synchronous approximation "
                    + "is an M/G/c/K model. Set Queue.setCapacity(K).");
        }
        if (K < c) {
            return par.refuse("The sync methods require a capacity no smaller than the number of servers.");
        }
        DropStrategy drop = (sn.droprule != null && sn.droprule.get(queue) != null)
                ? sn.droprule.get(queue).get(jc) : null;
        if (drop != null && drop != DropStrategy.Drop) {
            return par.refuse("The sync methods require the drop rule at the finite buffer; the station uses "
                    + DropStrategy.toText(drop) + ".");
        }
        ProcessType pid = sn.procid.get(queue).get(jc);
        QsysServiceLaw svc;
        if (pid == ProcessType.DET) {
            svc = QsysServiceLaw.deterministic(1.0 / sn.rates.get(qIdx, 0));
        } else if (pid == ProcessType.EXP || pid == ProcessType.ERLANG || pid == ProcessType.HYPEREXP
                || pid == ProcessType.PH || pid == ProcessType.APH || pid == ProcessType.COXIAN
                || pid == ProcessType.COX2) {
            if (nph > 0) {
                return par.refuse("The synchronous phase expansion (options.config.sync_phases >= 1) requires "
                        + "a deterministic service time.");
            }
            MatrixCell proc = sn.proc.get(queue).get(jc);
            Matrix alpha = sn.pie.get(queue).get(jc);
            svc = QsysServiceLaw.phaseType(alpha, proc.get(0));
        } else {
            return par.refuse("The sync methods take a deterministic or phase-type service time; "
                    + "the station declares " + ProcessType.toText(pid) + ".");
        }
        par.lambda = sn.rates.get(srcIdx, 0);
        par.c = (int) c;
        par.K = (int) K;
        par.svc = svc;
        par.nphases = nph;
        par.srcIdx = srcIdx;
        par.qIdx = qIdx;
        return par;
    }

    /**
     * Solves the model by the synchronous approximation named by options.method.
     *
     * @param sn      the model struct, as declared (before SnNonmarkovToPh)
     * @param options solver options; options.method is "sync.faster" or "sync.slower"
     * @return QN, UN, RN, TN, CN, XN of the M/G/c/K station
     */
    public static MAMResult solver_mam_sync(NetworkStruct sn, SolverOptions options) {
        Applicability par = applicable(sn, options);
        if (!par.ok()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), par.reason);
        }
        String variant = options.method.substring("sync.".length());
        QsysMgckSyncResult r = Qsys_mgck_sync.qsys_mgck_sync(par.lambda, par.c, par.K, par.svc, variant,
                par.nphases);
        InputOutput.line_debug(options.verbose, String.format("Using %s: Q=%.6g, R=%.6g, ploss=%.4g, %d states",
                r.analyzer, r.meanQueueLength, r.meanSojournTime, r.lossProbability, r.stateSpaceSize));

        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix QN = new Matrix(M, K);
        Matrix UN = new Matrix(M, K);
        Matrix RN = new Matrix(M, K);
        Matrix TN = new Matrix(M, K);
        Matrix CN = new Matrix(1, K);
        Matrix XN = new Matrix(1, K);
        TN.set(par.srcIdx, 0, r.throughput);
        QN.set(par.qIdx, 0, r.meanQueueLength);
        UN.set(par.qIdx, 0, r.utilization);
        RN.set(par.qIdx, 0, r.meanSojournTime);
        TN.set(par.qIdx, 0, r.throughput);
        XN.set(0, 0, r.throughput);
        CN.set(0, 0, r.meanSojournTime);

        MAMResult result = new MAMResult();
        result.QN = QN;
        result.UN = UN;
        result.RN = RN;
        result.TN = TN;
        result.CN = CN;
        result.XN = XN;
        result.iter = 1;
        result.method = options.method;
        return result;
    }
}
