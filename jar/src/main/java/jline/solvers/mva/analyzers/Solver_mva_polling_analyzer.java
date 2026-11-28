/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.mva.analyzers;

import jline.GlobalConstants;
import jline.io.LineUnsupportedException;
import jline.io.ErrorId;
import jline.api.polling.Polling_qsys_1limited;
import jline.api.polling.Polling_qsys_decrementing;
import jline.api.polling.Polling_qsys_exhaustive;
import jline.api.polling.Polling_qsys_gated;
import jline.api.polling.Polling_qsys_klimited;
import jline.api.polling.Polling_qsys_table;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.lang.constant.NodeType;
import jline.lang.constant.PollingOrder;
import jline.lang.constant.PollingTimer;
import jline.lang.constant.PollingType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodeparam.QueueNodeParam;
import jline.lang.processes.Distribution;
import jline.solvers.SolverOptions;
import jline.solvers.mva.MVAResult;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.List;

public final class Solver_mva_polling_analyzer {
    private Solver_mva_polling_analyzer() {}

    /** Station indices and polled classes of a Source -> Queue -> Sink polling system. */
    private static final class Layout {
        int sourceIst = -1;
        int queueIst = -1;
        int queueNode = -1;
        QueueNodeParam qnp;
        /** Classes with an enabled service at the queue, in cyclic order. */
        List<Integer> polled = new ArrayList<Integer>();
    }

    private static Layout layout(NetworkStruct sn) {
        Layout L = new Layout();
        for (int i = 0; i < sn.nodetype.size(); i++) {
            if (sn.nodetype.get(i) == NodeType.Source) {
                L.sourceIst = (int) sn.nodeToStation.get(i);
            } else if (sn.nodetype.get(i) == NodeType.Queue) {
                L.queueIst = (int) sn.nodeToStation.get(i);
                L.queueNode = i;
            }
        }
        if (L.queueNode >= 0) {
            NodeParam np = sn.nodeparam == null ? null : sn.nodeparam.get(sn.nodes.get(L.queueNode));
            L.qnp = (np instanceof QueueNodeParam) ? (QueueNodeParam) np : null;
        }
        if (L.queueIst >= 0) {
            // The server visits only the buffers whose class has an enabled
            // service, as in State.Polling.info; a disabled class is dropped from
            // the cyclic order.
            for (int r = 0; r < sn.nclasses; r++) {
                double mu = sn.rates.get(L.queueIst, r);
                if (!Double.isNaN(mu) && mu > 0) {
                    L.polled.add(Integer.valueOf(r));
                }
            }
        }
        return L;
    }

    private static boolean hasPolling(NetworkStruct sn) {
        if (sn.sched == null) {
            return false;
        }
        for (SchedStrategy s : sn.sched.values()) {
            if (s == SchedStrategy.POLLING) {
                return true;
            }
        }
        return false;
    }

    /**
     * Why SolverMVA cannot answer a model holding a POLLING station under
     * {@code method}, or "" when it can (or there is no polling station).
     * <p>
     * A POLLING station is served by this analyzer alone, the station-time
     * analysis of an open multiclass single-station system (Source -> Queue ->
     * Sink); anywhere else the station would reach the AMVA core, which has no
     * polling arm and leaves its wait at zero. The analyzer answers 'default'
     * and 'exact' (exhaustive or gated, Poisson arrivals) for one cyclic server
     * and one polling type. MVARunner and SolverMVA.supportsModelMethod call
     * this same predicate. Mirrors MATLAB {@code SolverMVA.supportsPolling}.
     */
    public static String pollingReason(NetworkStruct sn, String method) {
        if (sn == null || !hasPolling(sn)) {
            return "";
        }
        String base = method == null ? "default" : method.replaceFirst("^amva\\.", "");
        boolean shape = sn.nclosedjobs == 0 && sn.nclasses > 1 && sn.nodetype.size() == 3
                && sn.nodetype.contains(NodeType.Source) && sn.nodetype.contains(NodeType.Queue)
                && sn.nodetype.contains(NodeType.Sink);
        if (!shape) {
            return "SolverMVA serves a POLLING station only as an open multiclass single-station "
                    + "system (Source -> Queue -> Sink); use SolverLDES or SolverJMT for this model.";
        }
        if (!"default".equals(base) && !"exact".equals(base)) {
            return "the polling analyzer answers 'default' and 'exact' only; the '" + base
                    + "' method has no polling arm";
        }
        Layout L = layout(sn);
        if (sn.nservers.get(L.queueIst) != 1) {
            return "the polling analyzer models a single cyclic server; this station has more than one server.";
        }
        // setPollingType writes one discipline for the whole station.
        if (L.polled.isEmpty() || L.qnp == null || L.qnp.pollingType == null) {
            return "the polling analyzer requires one polling type, declared for every class the station serves.";
        }
        PollingType ptype = L.qnp.pollingType;
        if (L.qnp.pollingOrder != null && L.qnp.pollingOrder != PollingOrder.CYCLIC) {
            return "the polling analyzer has no load-dependent polling order (PollingOrder); use SolverCTMC, SolverSSA or SolverLDES.";
        }
        if (L.qnp.pollingTimerScope != null && L.qnp.pollingTimerScope != PollingTimer.NONE) {
            return "the polling analyzer has no time-limited visits (PollingTimer); use SolverCTMC, SolverSSA or SolverLDES.";
        }
        if (L.qnp.pollingTable != null && !L.qnp.pollingTable.isEmpty()) {
            // Exact buffer-occupancy recursion over the table (Eisenberg 1972):
            // exhaustive or gated service with Poisson arrivals.
            boolean poisson = true;
            for (int r : L.polled) {
                if (Math.abs(Math.sqrt(sn.scv.get(L.sourceIst, r)) - 1.0) > 1e-8) {
                    poisson = false;
                }
            }
            if (!(ptype == PollingType.EXHAUSTIVE || ptype == PollingType.GATED) || !poisson) {
                return "the polling-table analyzer requires exhaustive or gated service and Poisson arrivals.";
            }
        }
        if (ptype == PollingType.GLIMITED && L.qnp.pollingPar != null && L.qnp.pollingPar.intValue() != 1) {
            // G-limited with K=1 is 1-limited; for K>1 there is no station-time
            // formula, and the K-limited one does not apply since arrivals during
            // the visit are not eligible.
            return "the polling analyzer has no formula for G-limited polling with K>1 (only K=1, which is 1-limited); use SolverCTMC, SolverSSA or SolverLDES.";
        }
        if ("exact".equals(base) && ptype == PollingType.KLIMITED && L.qnp.pollingPar != null
                && L.qnp.pollingPar.intValue() != 1) {
            // polling_qsys_klimited is Fuhrmann's approximation, not exact
            return "MVA exact method unavailable for K-limited polling with K>1 (only the approximation in method default).";
        }
        if ("exact".equals(base)) {
            boolean poisson = true;
            for (int r : L.polled) {
                if (sn.scv.get(L.sourceIst, r) != 1.0) {
                    poisson = false;
                }
            }
            if (!(poisson && (ptype == PollingType.EXHAUSTIVE || ptype == PollingType.GATED))) {
                return "MVA exact method unavailable for this model.";
            }
        }
        return "";
    }

    /**
     * [mean, variance] of the switchover the server walks after leaving the
     * buffer of {@code jobClass} (Takagi's r_i). Queue refuses the pairwise
     * (from, to) form at a polling queue, so this is the one leg out of the
     * buffer. An undeclared, Immediate or zero-mean leg is charged as the
     * exponential of rate GlobalConstants.Immediate, because the station-time
     * equations divide by the total switchover time and have no R = 0 limit in
     * this form.
     */
    private static double[] switchoverLeg(QueueNodeParam qnp, JobClass jobClass) {
        Distribution d = (qnp == null || qnp.switchoverTime == null) ? null : qnp.switchoverTime.get(jobClass);
        double mean = 0.0;
        double var = 0.0;
        if (d != null && !d.isImmediate()) {
            mean = d.getMean();
            var = d.getVar();
        }
        if (!(mean > 0) || Double.isInfinite(mean)) {
            double imm = 1.0 / GlobalConstants.Immediate;
            return new double[]{imm, imm * imm};
        }
        return new double[]{mean, var};
    }

    /**
     * MVA Polling System analyzer (MATLAB solver_mva_polling_analyzer).
     * <p>
     * The station-time formulas of Takagi (1988) read only the arrival rate, the
     * first two service moments and the switchover mean and variance, so those
     * are passed through the moment form of Polling_qsys_*. Building MAPs
     * instead either fails on a law that has none (a Det switchover) or
     * replaces it with a surrogate of the wrong variance.
     */
    public static MVAResult solver_mva_polling_analyzer(NetworkStruct sn, SolverOptions options) {
        long startTime = System.nanoTime();
        String reason = pollingReason(sn, options.method);
        if (!reason.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), reason);
        }
        int totiter = 1;

        Matrix QN = new Matrix(sn.nstations, sn.nclasses);
        Matrix UN = new Matrix(sn.nstations, sn.nclasses);
        Matrix RN = new Matrix(sn.nstations, sn.nclasses);
        Matrix TN = new Matrix(sn.nstations, sn.nclasses);
        Matrix CN = new Matrix(sn.nstations, sn.nclasses);
        Matrix AN = new Matrix(sn.nstations, sn.nclasses);
        Matrix WN = new Matrix(sn.nstations, sn.nclasses);
        Matrix XN = new Matrix(sn.nstations, sn.nclasses);
        double lG = 0.0;

        Layout L = layout(sn);
        int source_ist = L.sourceIst;
        int queue_ist = L.queueIst;
        int nP = L.polled.size();

        double[] lambda = new double[nP];
        double[] b = new double[nP];
        double[] b2 = new double[nP];
        double[] r1 = new double[nP];
        double[] delta2 = new double[nP];
        for (int jj = 0; jj < nP; jj++) {
            int r = L.polled.get(jj);
            double mu = sn.rates.get(queue_ist, r);
            double lr = sn.rates.get(source_ist, r);
            lambda[jj] = Double.isNaN(lr) ? 0.0 : lr;
            b[jj] = 1.0 / mu;
            b2[jj] = (1.0 + sn.scv.get(queue_ist, r)) / (mu * mu);
            double[] sw = switchoverLeg(L.qnp, sn.jobclasses.get(r));
            r1[jj] = sw[0];
            delta2[jj] = sw[1];
        }

        // The station-time formulas assume Poisson arrivals; with any other
        // arrival law only the rate is used, so warn rather than silently return
        // the Poisson answer. Method 'exact' refuses (pollingReason).
        for (int r : L.polled) {
            if (Math.abs(sn.scv.get(source_ist, r) - 1.0) > 1e-8) {
                jline.io.InputOutput.line_warning("solver_mva_polling_analyzer",
                        "The MVA polling analyzer assumes Poisson arrivals, but some classes have a "
                        + "non-exponential arrival process (SCV ~= 1). The result treats them as Poisson "
                        + "with the same rate; use SolverCTMC, SolverSSA or SolverLDES for an accurate solution.");
                break;
            }
        }

        PollingType pollingType = L.qnp.pollingType;
        double[] waitTimes;
        List<JobClass> tab = L.qnp.pollingTable;
        if (tab != null && !tab.isEmpty()) {
            // Polling table (pollingReason admits it for exhaustive and gated
            // service only): exact buffer-occupancy solution, with the legs read
            // per table position.
            int M = tab.size();
            int[] tabjj = new int[M];
            double[] s1 = new double[M];
            double[] sv = new double[M];
            for (int t = 0; t < M; t++) {
                int r = sn.jobclasses.indexOf(tab.get(t));
                tabjj[t] = L.polled.indexOf(Integer.valueOf(r));
                Distribution d = (L.qnp.pollingTableSw == null || L.qnp.pollingTableSw.size() <= t)
                        ? null : L.qnp.pollingTableSw.get(t);
                double[] sw;
                if (d == null) {
                    sw = switchoverLeg(L.qnp, tab.get(t));
                } else if (d.isImmediate() || !(d.getMean() > 0)) {
                    double imm = 1.0 / GlobalConstants.Immediate;
                    sw = new double[]{imm, imm * imm};
                } else {
                    sw = new double[]{d.getMean(), d.getVar()};
                }
                s1[t] = sw[0];
                sv[t] = sw[1];
            }
            waitTimes = Polling_qsys_table.polling_qsys_table(lambda, b, b2, s1, sv, tabjj, pollingType);
        } else if (pollingType == PollingType.EXHAUSTIVE) {
            waitTimes = Polling_qsys_exhaustive.polling_qsys_exhaustive(lambda, b, b2, r1, delta2);
        } else if (pollingType == PollingType.GATED) {
            waitTimes = Polling_qsys_gated.polling_qsys_gated(lambda, b, b2, r1, delta2);
        } else if (pollingType == PollingType.GLIMITED) {
            // pollingReason admits K=1 only, where G-limited and 1-limited coincide
            waitTimes = Polling_qsys_1limited.polling_qsys_1limited(lambda, b, b2, r1, delta2);
        } else if (pollingType == PollingType.KLIMITED) {
            int K = L.qnp.pollingPar == null ? 1 : L.qnp.pollingPar.intValue();
            if (K == 1) {
                waitTimes = Polling_qsys_1limited.polling_qsys_1limited(lambda, b, b2, r1, delta2);
            } else {
                // Fuhrmann's k-limited bound (Haverkort eq. 9.27); pollingReason
                // refuses K > 1 under method 'exact'
                waitTimes = Polling_qsys_klimited.polling_qsys_klimited(lambda, b, b2, r1, delta2, new int[]{K});
            }
        } else if (pollingType == PollingType.DECREMENTING) {
            waitTimes = Polling_qsys_decrementing.polling_qsys_decrementing(lambda, b, b2, r1, delta2);
        } else {
            throw new LineUnsupportedException(ErrorId.unsupported("SchedStrategy_POLLING"),
                    "Unsupported polling type: " + pollingType);
        }

        for (int jj = 0; jj < nP; jj++) {
            int r = L.polled.get(jj);
            double mu = sn.rates.get(queue_ist, r);
            // In polling systems, each class visits the queue exactly once
            double R = waitTimes[jj] + 1.0 / mu;
            RN.set(queue_ist, r, R);
            CN.set(queue_ist, r, R);
            XN.set(queue_ist, r, lambda[jj]);
            UN.set(queue_ist, r, lambda[jj] / mu);
            TN.set(source_ist, r, lambda[jj]);
            TN.set(queue_ist, r, lambda[jj]);
            QN.set(queue_ist, r, lambda[jj] * R);
        }

        MVAResult res = new MVAResult();
        res.method = "stationtime";
        res.QN = QN;
        res.RN = RN;
        res.XN = XN;
        res.UN = UN;
        res.TN = TN;
        res.CN = CN;
        res.AN = AN;
        res.WN = WN;
        res.runtime = (System.nanoTime() - startTime) / 1000000000.0;
        res.iter = totiter;
        res.logNormConstAggr = lG;

        return res;
    }
}
