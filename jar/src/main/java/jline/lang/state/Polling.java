/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.state;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineUnsupportedException;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.nodes.Station;
import jline.lang.constant.PollingOrder;
import jline.lang.constant.PollingTimer;
import jline.lang.constant.PollingType;
import jline.lang.constant.SchedStrategy;
import jline.lang.NodeParam;
import jline.lang.nodeparam.QueueNodeParam;
import jline.lang.processes.Distribution;
import jline.lang.processes.Markovian;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import static jline.api.mam.Map_pie.map_pie;

/**
 * State-space helpers for polling stations. Port of the MATLAB
 * {@code State.polling*} functions.
 *
 * <p>The polling controller is stored in the trailing local-variable block of
 * the station state, whose width is {@code sn.nvars(ind, 2*R)}. The block holds,
 * in order, the columns {@code [pos, swk, ctr]}; each is materialized only when
 * the discipline actually needs it, so that a polling station never carries
 * state that its dynamics cannot distinguish.</p>
 *
 * <ul>
 * <li>{@code pos} index of the buffer the server is currently at (serving) or
 * heading to (switching). Materialized only when at least one switchover is
 * non-immediate: while a job is in service pos always equals the class of that
 * job, and while the station is empty and every switchover is immediate the
 * server position is unobservable.</li>
 * <li>{@code swk} 0 when the server sits at pos, otherwise the phase of the
 * switchover PH into buffer pos. Materialized only when some switchover is
 * non-immediate.</li>
 * <li>{@code ctr} the visit budget, materialized for every discipline except
 * EXHAUSTIVE. GATED: jobs of class pos admitted at the polling instant that have
 * not completed yet (the job in service counts as one of them), so the visit ends
 * when ctr reaches 0. KLIMITED: services still permitted in this visit, the one
 * in progress included. DECREMENTING: the target class-pos population, i.e. one
 * below the level found at the polling instant (semi-exhaustive).</li>
 * </ul>
 *
 * <p>The three tangible controller configurations are SERVING(p) (swk=0, one
 * class-p job in the service facility), SWITCHING(p) (swk&gt;0, service facility
 * empty) and PARKED (swk=0, facility empty, station empty; reachable only when
 * every switchover is immediate, in which case a server that completes a full lap
 * without finding work would otherwise cycle in zero time forever).</p>
 *
 * <p>Immediate switchovers are NOT represented as states: taking their rate
 * literally would put a ~1e8 rate in the generator (stiff, and a spurious state
 * per buffer). They are instead folded into the enclosing transition by
 * {@link #next}, which walks the cyclic order until a tangible state.</p>
 *
 * <p>Three further columns extend the block, again only when the feature that
 * needs them is set (Queue.setPollingTable/setPollingOrder/setPollingTimer):
 * {@code src} (load-dependent order with distinct timed legs: the buffer whose
 * switchover law the server walks, stored as class index + 1, 0 for none),
 * {@code tht} (visit timer phase, 0 when no timer runs or a non-preemptive
 * timer has expired) and, under a GLOBAL timer, one {@code trt_r} column per
 * polled class (rotation timer phase, 0 once expired). With a polling table
 * pos holds the table POSITION, {@code ring[pos]} being the class served there;
 * in the cyclic order ring is 0..R-1, so position and class coincide. The full
 * controller vector handled by {@link #getFull}, {@link #setFull} and
 * {@link #blocks} is {@code [pos, swk, ctr, src, tht, trt_0..trt_{R-1}]}, of
 * width 5+R, and {@link #project} keeps the materialized columns. Port of
 * MATLAB State.pollingInfo/pollingAdvance/pollingChoose/pollingLandAll.</p>
 */
public class Polling implements Serializable {

    private static final long serialVersionUID = 1L;

    /** Landing mode: start a visit at the resolved buffer. */
    public static final int MODE_VISIT = 1;
    /** Landing mode: enter the switchover into the resolved buffer. */
    public static final int MODE_SWITCH = 2;
    /** Landing mode: park (no work anywhere, every switchover immediate). */
    public static final int MODE_PARK = 0;

    /**
     * Derived description of the polling controller at a station.
     */
    public static class Info implements Serializable {
        private static final long serialVersionUID = 1L;
        /** Polling discipline, identical across the class buffers. */
        public PollingType ptype;
        /** K parameter of KLIMITED polling. */
        public int pk;
        /** Buffers the server visits (a class disabled at the station is dropped). */
        public boolean[] polled;
        /** True when the leg entering buffer q takes a strictly positive time. */
        public boolean[] hasSw;
        /** Number of phases of the switchover entering buffer q. */
        public int[] Ksw;
        /** D0 of the switchover entering buffer q. */
        public Matrix[] swD0;
        /** D1 of the switchover entering buffer q. */
        public Matrix[] swD1;
        /** Entry probability vector of the switchover entering buffer q. */
        public Matrix[] swPie;
        /** True where the switchover INTO the buffer is not phase-type (one placeholder phase). */
        public boolean[] nonPH;
        /** Whether the pos/swk/ctr columns are materialized. */
        public boolean wpos, wswk, wctr;
        /** Whether the src/tht columns are materialized. */
        public boolean wsrc, wtht;
        /** Whether the trt column of each class is materialized (GLOBAL timer, polled class). */
        public boolean[] wtrt;
        /** Total width of the polling block. */
        public int width;

        /** Load-dependent visit order; CYCLIC when none is set. */
        public PollingOrder order = PollingOrder.CYCLIC;
        /** Priority class of the THRESHOLD order (0-based), -1 otherwise. */
        public int thrClass = -1;
        /** Threshold L of the THRESHOLD order. */
        public int thrL = Integer.MAX_VALUE;
        /** Visit-timer scope; NONE when no timer is set. */
        public PollingTimer tmode = PollingTimer.NONE;
        /** Whether a timer expiry preempts the job in service. */
        public boolean tpreempt;
        /** True when a polling table is set. */
        public boolean table;
        /** True under a load-dependent order (legs then indexed by SOURCE class). */
        public boolean ld;
        /** Class served at each position of the walk (0..R-1 in the cyclic order). */
        public int[] ring;
        /** Number of positions of the walk. */
        public int M;
        /** True when the table visits a class more than once. */
        public boolean repeats;
        /** Phases of the visit timer of each class. */
        public int[] tK;
        /** D0 of the visit timer of each class. */
        public Matrix[] tD0;
        /** D1 of the visit timer of each class. */
        public Matrix[] tD1;
        /** Entry probability vector of the visit timer of each class. */
        public Matrix[] tPie;
        /** True where the visit timer is not phase-type (one placeholder phase). */
        public boolean[] tNonPH;
        /** Classes whose SWITCH event drives a controller clock. */
        public boolean[] swclass;
        /** First table position of each polled class. */
        public int[] posOf;
        /** Canonical position of an unobservable park. */
        public int canonPos;
        /** Law (source class, 0-based) of a load-dependent switchover when src is elided, -1 for none. */
        public int srcDefault = -1;
        /** True when a table, a load-dependent order or a visit timer is set. */
        public boolean ext;
    }

    /**
     * Outcomes of a controller decision ({@link #advance}): one full controller
     * vector per outcome with its mode (MODE_VISIT, MODE_SWITCH, MODE_PARK), the
     * class whose job starts service (-1 for none) and its probability.
     */
    public static class Advance implements Serializable {
        private static final long serialVersionUID = 1L;
        public List<int[]> C = new ArrayList<int[]>();
        public List<Integer> mode = new ArrayList<Integer>();
        public List<Integer> q = new ArrayList<Integer>();
        public List<Double> prob = new ArrayList<Double>();

        public int size() {
            return mode.size();
        }

        void add(int[] c, int m, int qq, double p) {
            C.add(c.clone());
            mode.add(Integer.valueOf(m));
            q.add(Integer.valueOf(qq));
            prob.add(Double.valueOf(p));
        }
    }

    /**
     * Refuses a polling station whose switchover legs are not all phase-type.
     * Called by the state-space walkers (AfterEventStation, Solver_ssa_nrm)
     * before they read swD0/swD1: {@link #info} sizes a non-Markovian leg as one
     * placeholder phase and records it in {@code nonPH}, with no matrices to walk.
     */
    public static void requirePH(Info pinfo) {
        if (pinfo == null || pinfo.nonPH == null) {
            return;
        }
        for (boolean b : pinfo.nonPH) {
            if (b) {
                throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("NonExponential"),
                        "Polling switchover distributions must be phase-type or Markovian.");
            }
        }
        if (pinfo.tNonPH != null) {
            for (boolean b : pinfo.tNonPH) {
                if (b) {
                    throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("NonExponential"),
                            "Polling visit timers must be phase-type or Markovian in a state-space solver; "
                                    + "approximate a deterministic timer by an Erlang (e.g. Erlang.fitMeanAndOrder(T, 10)), or use LDES.");
                }
            }
        }
    }

    /**
     * Derived description of the polling controller at the station of node ind,
     * or null when the node is not a polling station. Memoized on the node
     * parameters: this is read once per state per synchronization while the
     * generator is built, and rebuilding it (map_pie and all) per call is orders
     * of magnitude slower than the analysis itself.
     *
     * @param sn network structure
     * @param ind node index
     * @return the controller description, or null
     */
    public static Info info(NetworkStruct sn, int ind) {
        if (sn.isstation.get(ind, 0) == 0) {
            return null;
        }
        int ist = (int) sn.nodeToStation.get(0, ind);
        if (ist < 0) {
            return null;
        }
        Station station = sn.stations.get(ist);
        if (sn.sched.get(station) != SchedStrategy.POLLING) {
            return null;
        }
        NodeParam np = (sn.nodeparam == null) ? null : sn.nodeparam.get(sn.nodes.get(ind));
        QueueNodeParam qnp = (np instanceof QueueNodeParam) ? (QueueNodeParam) np : null;
        if (qnp != null && qnp.pollinfo != null) {
            return qnp.pollinfo;
        }

        int R = sn.nclasses;
        Info pinfo = new Info();
        pinfo.ptype = PollingType.EXHAUSTIVE;
        pinfo.pk = 1;
        pinfo.polled = new boolean[R];
        pinfo.hasSw = new boolean[R];
        pinfo.Ksw = new int[R];
        pinfo.swD0 = new Matrix[R];
        pinfo.swD1 = new Matrix[R];
        pinfo.swPie = new Matrix[R];
        pinfo.nonPH = new boolean[R];

        // Buffers the server actually visits. A class disabled at this station can
        // never hold a job, and State.afterEvent short-circuits every event carrying
        // it (K(class)==0), so it cannot be given a switchover to walk through: such
        // a buffer is dropped from the cyclic order rather than polled forever.
        List<Integer> polledList = new ArrayList<Integer>();
        for (int r = 0; r < R; r++) {
            MatrixCell proc_ir = (sn.proc == null || sn.proc.get(station) == null)
                    ? null : sn.proc.get(station).get(sn.jobclasses.get(r));
            boolean enabled = proc_ir != null && proc_ir.size() > 0 && !proc_ir.get(0).hasNaN();
            pinfo.polled[r] = enabled;
            if (enabled) {
                polledList.add(Integer.valueOf(r));
            }
        }
        if (polledList.isEmpty()) {
            throw new RuntimeException("Polling station " + ist + " has no class with an enabled service.");
        }

        if (qnp != null) {
            if (qnp.pollingType != null) {
                pinfo.ptype = qnp.pollingType;
            }
            if (qnp.pollingPar != null) {
                pinfo.pk = qnp.pollingPar.intValue();
            }
            if (qnp.pollingOrder != null) {
                pinfo.order = qnp.pollingOrder;
                if (pinfo.order == PollingOrder.THRESHOLD) {
                    pinfo.thrClass = classIndex(sn, qnp.pollingOrderClass);
                    pinfo.thrL = qnp.pollingOrderThreshold == null ? Integer.MAX_VALUE : qnp.pollingOrderThreshold.intValue();
                }
            }
            if (qnp.pollingTimerScope != null) {
                pinfo.tmode = qnp.pollingTimerScope;
                pinfo.tpreempt = qnp.pollingTimerPreempt;
            }
        }
        List<JobClass> tabl = (qnp == null) ? null : qnp.pollingTable;
        pinfo.table = tabl != null && !tabl.isEmpty();
        pinfo.ld = pinfo.order != PollingOrder.CYCLIC;
        if (pinfo.table && pinfo.ld) {
            throw LineException.create(ErrorId.input("Model"),
                    "A polling table cannot be combined with a load-dependent polling order.", null);
        }
        if (pinfo.table) {
            pinfo.ring = new int[tabl.size()];
            for (int p = 0; p < tabl.size(); p++) {
                int c = classIndex(sn, tabl.get(p));
                if (c < 0 || !pinfo.polled[c]) {
                    throw LineException.create(ErrorId.input("Model"), String.format(
                            "The polling table of station %d lists a class that is not served there.", ist + 1), null);
                }
                pinfo.ring[p] = c;
            }
            for (int q : polledList) {
                boolean found = false;
                for (int c : pinfo.ring) {
                    if (c == q) { found = true; break; }
                }
                if (!found) {
                    throw LineException.create(ErrorId.input("Model"), String.format(
                            "The polling table of station %d must list every class served there at least once.", ist + 1), null);
                }
            }
        } else {
            pinfo.ring = new int[R];
            for (int r = 0; r < R; r++) {
                pinfo.ring[r] = r;
            }
        }
        pinfo.M = pinfo.ring.length;
        if (pinfo.table) {
            boolean[] seen = new boolean[R];
            for (int c : pinfo.ring) {
                if (seen[c]) { pinfo.repeats = true; }
                seen[c] = true;
            }
        }
        if (pinfo.order == PollingOrder.THRESHOLD && (pinfo.thrClass < 0 || pinfo.thrClass >= R || !pinfo.polled[pinfo.thrClass])) {
            throw LineException.create(ErrorId.input("Model"), String.format(
                    "The THRESHOLD polling order of station %d names a class that is not served there.", ist + 1), null);
        }

        // Switchover legs. In the cyclic order and with a table the legs are indexed
        // by the DESTINATION position (the leg into p is the leg out of its
        // predecessor), which is what lets the SWITCHING(p) state name its law by pos
        // alone. Queue.setSwitchover(class_i, distrib) is the time to switch FROM
        // buffer i to the next one (Takagi's r_i), so in the cyclic order the lookup is
        // shifted onto the previous polled buffer. Under a load-dependent order the
        // destination is chosen at run time, so the legs are indexed by the SOURCE
        // buffer instead and the law in use is src.
        int L = pinfo.ld ? R : pinfo.M;
        pinfo.hasSw = new boolean[L];
        pinfo.Ksw = new int[L];
        pinfo.swD0 = new Matrix[L];
        pinfo.swD1 = new Matrix[L];
        pinfo.swPie = new Matrix[L];
        pinfo.nonPH = new boolean[L];
        for (int l = 0; l < L; l++) {
            Distribution sw;
            if (pinfo.ld) {
                if (!pinfo.polled[l]) {
                    continue;
                }
                sw = classLeg(sn, qnp, l);
            } else if (pinfo.table) {
                int pr = Math.floorMod(l - 1, pinfo.M); // the position the server leaves
                Distribution leg = (qnp.pollingTableSw != null && qnp.pollingTableSw.size() > pr)
                        ? qnp.pollingTableSw.get(pr) : null;
                sw = (leg != null) ? leg : classLeg(sn, qnp, pinfo.ring[pr]);
            } else {
                if (!pinfo.polled[l]) {
                    continue;
                }
                int jj = polledList.indexOf(Integer.valueOf(l));
                int prevq = polledList.get(Math.floorMod(jj - 1, polledList.size())).intValue();
                sw = classLeg(sn, qnp, prevq);
            }
            if (sw == null || sw.isImmediate()) {
                continue; // zero-time switchover: folded, never a state
            }
            if (!(sw instanceof Markovian)) {
                // A Det, Uniform, Gamma, ... leg has no PH the controller could
                // walk. It still occupies the SWITCHING mode, so it is sized as one
                // placeholder phase, which keeps the model buildable for the
                // solvers that read the law itself (MVA's station-time formulas,
                // LDES, JMT). A state-space walker refuses it through requirePH
                // before reading swD0/swD1.
                pinfo.hasSw[l] = true;
                pinfo.Ksw[l] = 1;
                pinfo.swPie[l] = Matrix.ones(1, 1);
                pinfo.nonPH[l] = true;
                continue;
            }
            MatrixCell proc = ((Markovian) sw).getProcess();
            pinfo.hasSw[l] = true;
            pinfo.Ksw[l] = proc.get(0).getNumRows();
            pinfo.swD0[l] = proc.get(0);
            pinfo.swD1[l] = proc.get(1);
            pinfo.swPie[l] = map_pie(proc.get(0), proc.get(1));
        }
        boolean anySw = false;
        for (int l = 0; l < L; l++) {
            if (pinfo.hasSw[l]) { anySw = true; break; }
        }

        // Visit timers, one law per polled class.
        pinfo.tK = new int[R];
        pinfo.tD0 = new Matrix[R];
        pinfo.tD1 = new Matrix[R];
        pinfo.tPie = new Matrix[R];
        pinfo.tNonPH = new boolean[R];
        if (pinfo.tmode != PollingTimer.NONE) {
            for (int r : polledList) {
                Distribution tm = (qnp == null || qnp.pollingTimer == null) ? null : qnp.pollingTimer.get(sn.jobclasses.get(r));
                if (tm == null) {
                    throw LineException.create(ErrorId.input("Model"), String.format(
                            "Polling station %d declares a visit timer without a law for class %d.", ist + 1, r + 1), null);
                }
                if (!(tm instanceof Markovian)) {
                    pinfo.tK[r] = 1;
                    pinfo.tPie[r] = Matrix.ones(1, 1);
                    pinfo.tNonPH[r] = true;
                    continue;
                }
                MatrixCell tproc = ((Markovian) tm).getProcess();
                pinfo.tK[r] = tproc.get(0).getNumRows();
                pinfo.tD0[r] = tproc.get(0);
                pinfo.tD1[r] = tproc.get(1);
                pinfo.tPie[r] = map_pie(tproc.get(0), tproc.get(1));
            }
            if (pinfo.tmode == PollingTimer.GLOBAL) {
                if (pinfo.ld) {
                    throw LineException.create(ErrorId.input("Model"),
                            "A GLOBAL (timed-token) polling timer needs a fixed visit order; it cannot be combined with a load-dependent polling order.", null);
                }
                if (!anySw) {
                    throw LineException.create(ErrorId.input("Model"),
                            "A GLOBAL (timed-token) polling timer needs at least one timed switchover: "
                                    + "with zero walk times the token would rotate in zero time.", null);
                }
            }
        }

        // Class whose SWITCH event drives the controller clocks: the switchover legs
        // into that class, its visit timer and its rotation timer.
        pinfo.swclass = new boolean[R];
        for (int r : polledList) {
            if (pinfo.ld) {
                pinfo.swclass[r] = anySw;
            } else {
                for (int p = 0; p < pinfo.M; p++) {
                    if (pinfo.ring[p] == r && pinfo.hasSw[p]) { pinfo.swclass[r] = true; break; }
                }
            }
            if (pinfo.tmode != PollingTimer.NONE) {
                pinfo.swclass[r] = true;
            }
        }

        // Position held while serving a class when pos is not materialized, and the
        // canonical position of an unobservable park.
        pinfo.posOf = new int[R];
        java.util.Arrays.fill(pinfo.posOf, -1);
        for (int r : polledList) {
            for (int p = 0; p < pinfo.M; p++) {
                if (pinfo.ring[p] == r) { pinfo.posOf[r] = p; break; }
            }
        }
        pinfo.canonPos = pinfo.posOf[polledList.get(0).intValue()];

        // Law of a load-dependent switchover when src is not materialized.
        int distinctLaws = 0;
        if (pinfo.ld && anySw) {
            int first = -1;
            for (int l = 0; l < L; l++) {
                if (pinfo.hasSw[l]) { first = l; break; }
            }
            pinfo.srcDefault = first;
            distinctLaws = 1;
            for (int l = first + 1; l < L; l++) {
                if (!pinfo.hasSw[l]) {
                    continue;
                }
                if (pinfo.nonPH[l] || pinfo.nonPH[first] || !pinfo.swD0[l].isEqualTo(pinfo.swD0[first])
                        || !pinfo.swD1[l].isEqualTo(pinfo.swD1[first])) {
                    distinctLaws = 2;
                    break;
                }
            }
        }
        pinfo.ext = pinfo.table || pinfo.ld || pinfo.tmode != PollingTimer.NONE;

        // Column widths. pos and swk exist only to encode SWITCHING(p); with no
        // non-immediate switchover the server is either serving (pos = class in
        // service) or parked (pos unobservable), so neither column carries
        // information. ctr exists for every discipline that bounds a visit. A table
        // that repeats a class needs pos even then.
        pinfo.wpos = anySw || pinfo.repeats;
        pinfo.wswk = anySw;
        pinfo.wctr = pinfo.ptype != PollingType.EXHAUSTIVE;
        pinfo.wsrc = distinctLaws > 1;
        pinfo.wtht = pinfo.tmode != PollingTimer.NONE;
        pinfo.wtrt = new boolean[R];
        int ntrt = 0;
        for (int r = 0; r < R; r++) {
            pinfo.wtrt[r] = pinfo.tmode == PollingTimer.GLOBAL && pinfo.polled[r];
            if (pinfo.wtrt[r]) ntrt++;
        }
        pinfo.width = (pinfo.wpos ? 1 : 0) + (pinfo.wswk ? 1 : 0) + (pinfo.wctr ? 1 : 0)
                + (pinfo.wsrc ? 1 : 0) + (pinfo.wtht ? 1 : 0) + ntrt;

        if (qnp != null) {
            qnp.pollinfo = pinfo;
        }
        return pinfo;
    }

    /** 0-based index of a class in sn.jobclasses, -1 when absent. */
    private static int classIndex(NetworkStruct sn, JobClass c) {
        if (c == null) {
            return -1;
        }
        int idx = sn.jobclasses.indexOf(c);
        if (idx >= 0) {
            return idx;
        }
        for (int r = 0; r < sn.jobclasses.size(); r++) {
            if (sn.jobclasses.get(r).getName().equals(c.getName())) {
                return r;
            }
        }
        return -1;
    }

    /**
     * Switchover declared with setSwitchover for the buffer of class c, i.e. the
     * leg the server pays when it LEAVES that buffer; null when none is declared.
     */
    private static Distribution classLeg(NetworkStruct sn, QueueNodeParam qnp, int c) {
        if (qnp == null || qnp.switchoverTime == null) {
            return null;
        }
        return qnp.switchoverTime.get(sn.jobclasses.get(c));
    }

    /**
     * Initial value of the ctr column of a visit that starts at a buffer holding
     * nbufq waiting jobs. nbufq is the class-q population at the polling instant:
     * the service facility is empty when a visit starts, so it is the whole
     * class-q population at the station.
     *
     * @param pinfo controller description
     * @param nbufq waiting jobs of the visited class at the polling instant
     * @return the initial visit budget
     */
    public static int budget(Info pinfo, int nbufq) {
        switch (pinfo.ptype) {
            case EXHAUSTIVE:
                return 0; // unused: the visit ends when the buffer drains
            case GATED:
                return nbufq; // serve exactly the jobs found at the polling instant
            case KLIMITED:
                return pinfo.pk; // serve at most K, fewer if the buffer drains first
            case DECREMENTING:
                return nbufq - 1; // serve until the population drops one below the level found
            case GLIMITED:
                return Math.min(pinfo.pk, nbufq); // serve at most K of the jobs found at the polling instant
            default:
                throw new LineUnsupportedException(ErrorId.unsupported("SchedStrategy_POLLING"), "Unsupported polling type: " + pinfo.ptype);
        }
    }

    /**
     * Resolve the tangible controller state a polling server reaches once it stops
     * serving buffer pos. Port of MATLAB State.pollingNext.
     *
     * <p>The walk is what makes an Immediate switchover a zero-time leg rather than
     * a state: the server passes straight through such a buffer when it has no
     * work, and only stops at a buffer that either has work or costs time to reach.
     * This is the classical cyclic-polling discipline, in which the server visits
     * the buffers in strict cyclic order and pays the switchover of every buffer it
     * moves to, whether or not that buffer turns out to have work.</p>
     *
     * @param pinfo   controller description
     * @param pos     buffer the server is leaving, or has arrived at
     * @param nbuf    per-class waiting counts (the service facility is empty)
     * @param R       number of classes
     * @param arrived when true the server has just ARRIVED at pos and pos itself is
     *                examined first, without charging its switchover a second time;
     *                when false the server is LEAVING pos and the walk starts at pos+1
     * @return {q, mode, budget}; mode is MODE_VISIT, MODE_SWITCH or MODE_PARK
     */
    public static int[] next(Info pinfo, int pos, int[] nbuf, int R, boolean arrived) {
        if (arrived && pinfo.polled[pos] && nbuf[pos] > 0) {
            // the switchover into pos has already been paid, so a visit starts here
            return new int[]{pos, MODE_VISIT, budget(pinfo, nbuf[pos])};
        }
        int p = pos;
        for (int step = 1; step <= R; step++) { // a full lap, so the last buffer examined is pos
            p = (p + 1) % R;
            if (!pinfo.polled[p]) {
                continue;
            }
            if (pinfo.hasSw[p]) {
                // moving to p costs a strictly positive switchover: the server dwells
                // in it regardless of whether p has work to offer on arrival
                return new int[]{p, MODE_SWITCH, 0};
            }
            if (nbuf[p] > 0) {
                return new int[]{p, MODE_VISIT, budget(pinfo, nbuf[p])};
            }
        }
        return new int[]{pos, MODE_PARK, 0};
    }

    /**
     * Every controller configuration compatible with a service facility holding a
     * class-srvclass job (-1 when empty) and buffers holding nbuf. Returns one
     * {pos, swk, ctr} triple per configuration, in full regardless of which columns
     * are materialized (project with {@link #project}), and an empty list when the
     * combination is unoccupiable.
     *
     * <p>PARKED is pruned even when no column is materialized: leaving an idle
     * server with a non-empty station in the state space would make the generator
     * reducible.</p>
     *
     * @param pinfo    controller description
     * @param srvclass class in the service facility, -1 when empty
     * @param nbuf     per-class waiting counts
     * @param R        number of classes
     * @return the admissible {pos, swk, ctr} triples
     */
    public static List<int[]> blocks(Info pinfo, int srvclass, int[] nbuf, int R) {
        // With a polling table, a load-dependent order or a visit timer the triples
        // become full controller vectors [pos, swk, ctr, src, tht, trt_0..trt_{R-1}],
        // enumerated by the same rules plus: SERVING(p) at every position p of class
        // srvclass when pos is materialized, tht in 1..T (0 too for a non-preemptive
        // timer, the expired-awaiting-completion state); SWITCHING under a
        // load-dependent order towards any polled buffer, src any buffer whose leg is
        // timed; PARKED under a load-dependent order wherever the server was when the
        // station is empty; trt every phase of each rotation timer, expired included.
        int W = 5 + R;
        List<int[]> trips = new ArrayList<int[]>();

        // rotation-timer configurations (one row of trt_0..trt_{R-1} each)
        List<int[]> T = new ArrayList<int[]>();
        T.add(new int[R]);
        if (pinfo.tmode == PollingTimer.GLOBAL) {
            for (int r = 0; r < R; r++) {
                if (!pinfo.polled[r]) {
                    continue;
                }
                List<int[]> Tn = new ArrayList<int[]>();
                for (int k = 0; k <= pinfo.tK[r]; k++) {
                    for (int[] t : T) {
                        int[] tk = t.clone();
                        tk[r] = k;
                        Tn.add(tk);
                    }
                }
                T = Tn;
            }
        }

        if (srvclass >= 0) {
            if (!pinfo.polled[srvclass]) {
                return trips; // a buffer outside the cyclic order can hold no job
            }
            // SERVING(p): the server stands at the buffer of the job it is serving, so
            // pos is pinned to srvclass. The visit budget is free within the bounds its
            // discipline can have left it in.
            int lo, hi;
            switch (pinfo.ptype) {
                case EXHAUSTIVE:
                    lo = 0; hi = 0;
                    break;
                case GATED:
                    // ctr counts the admitted jobs not yet completed, the one in service
                    // included, so ctr >= 1; the ctr-1 uncompleted others all wait in the buffer
                    lo = 1; hi = nbuf[srvclass] + 1;
                    break;
                case KLIMITED:
                    lo = 1; hi = pinfo.pk;
                    break;
                case GLIMITED:
                    // as GATED, with the admitted count also capped at K
                    lo = 1; hi = Math.min(pinfo.pk, nbuf[srvclass] + 1);
                    break;
                case DECREMENTING:
                    // ctr is the population the visit drives the class down to; it started
                    // one below the level found and the visit is still running
                    lo = 0; hi = nbuf[srvclass];
                    break;
                default:
                    throw new LineUnsupportedException(ErrorId.unsupported("SchedStrategy_POLLING"), "Unsupported polling type: " + pinfo.ptype);
            }
            int thlo, thhi;
            if (pinfo.tmode == PollingTimer.NONE) {
                thlo = 0; thhi = 0;
            } else if (pinfo.tpreempt) {
                thlo = 1; thhi = pinfo.tK[srvclass];
            } else {
                thlo = 0; thhi = pinfo.tK[srvclass];
            }
            List<Integer> posset = new ArrayList<Integer>();
            if (pinfo.wpos) {
                for (int p = 0; p < pinfo.M; p++) {
                    if (pinfo.ring[p] == srvclass) posset.add(Integer.valueOf(p));
                }
            } else {
                posset.add(Integer.valueOf(pinfo.posOf[srvclass]));
            }
            for (int pos : posset) {
                for (int ctr = lo; ctr <= hi; ctr++) {
                    for (int tht = thlo; tht <= thhi; tht++) {
                        for (int[] t : T) {
                            trips.add(vec(W, pos, 0, ctr, 0, tht, t));
                        }
                    }
                }
            }
            return trips;
        }
        int tot = 0;
        for (int r = 0; r < R; r++) {
            tot += nbuf[r];
        }
        boolean anySw = false;
        for (boolean b : pinfo.hasSw) {
            if (b) { anySw = true; break; }
        }
        if (pinfo.ld) {
            List<Integer> srcset = new ArrayList<Integer>();
            for (int i = 0; i < pinfo.hasSw.length; i++) {
                if (pinfo.hasSw[i]) {
                    srcset.add(Integer.valueOf(i));
                    if (!pinfo.wsrc) break;
                }
            }
            for (int i : srcset) {
                for (int j = 0; j < R; j++) {
                    if (!pinfo.polled[j]) continue;
                    if (pinfo.wsrc && j == i) {
                        continue; // a timed leg is never paid to stay put
                    }
                    for (int swk = 1; swk <= pinfo.Ksw[i]; swk++) {
                        for (int[] t : T) {
                            trips.add(vec(W, j, swk, 0, i + 1, 0, t));
                        }
                    }
                }
            }
            if (tot == 0) {
                if (pinfo.wpos) {
                    for (int p = 0; p < R; p++) {
                        if (!pinfo.polled[p]) continue;
                        for (int[] t : T) trips.add(vec(W, p, 0, 0, 0, 0, t));
                    }
                } else {
                    for (int[] t : T) trips.add(vec(W, pinfo.canonPos, 0, 0, 0, 0, t));
                }
            }
            return trips;
        }
        // SWITCHING(q): the facility must be empty and q must cost time to reach.
        // Jobs may wait meanwhile: this is exactly what makes a polling station
        // non-work-conserving.
        for (int q = 0; q < pinfo.M; q++) {
            if (!pinfo.hasSw[q]) {
                continue;
            }
            for (int swk = 1; swk <= pinfo.Ksw[q]; swk++) {
                for (int[] t : T) {
                    trips.add(vec(W, q, swk, 0, 0, 0, t));
                }
            }
        }
        if (!anySw && tot == 0) {
            if (pinfo.wpos) {
                // a table that repeats a class: the park position is observable
                for (int p = 0; p < pinfo.M; p++) {
                    for (int[] t : T) trips.add(vec(W, p, 0, 0, 0, 0, t));
                }
            } else {
                for (int[] t : T) trips.add(vec(W, pinfo.canonPos, 0, 0, 0, 0, t)); // parked, pos canonical
            }
        }
        return trips;
    }

    private static int[] vec(int W, int pos, int swk, int ctr, int src, int tht, int[] trt) {
        int[] c = new int[W];
        c[0] = pos; c[1] = swk; c[2] = ctr; c[3] = src; c[4] = tht;
        System.arraycopy(trt, 0, c, 5, trt.length);
        return c;
    }

    /**
     * Result of a landing: the successor rows and the probability of each.
     */
    public static class Landing implements Serializable {
        private static final long serialVersionUID = 1L;
        /** Successor [buffer, server, local-var] rows. */
        public List<Matrix> rows = new ArrayList<Matrix>();
        /** Probability of each successor row. */
        public List<Double> probs = new ArrayList<Double>();
    }

    /**
     * Materialize the state rows a polling server lands in after {@link #next} has
     * resolved (q, mode, budget). The three space rows describe the station at the
     * instant the decision is taken, i.e. with the completed job (if any) already
     * removed from the service facility.
     *
     * <p>The probabilities split a landing across the entry phases of a phase-type:
     * which phase a service or a switchover starts in is a random choice, so one
     * decision yields one row per entry phase, weighted by the corresponding entry
     * probability. Callers fold them into the transition rate rather than into
     * outprob, since the branching happens at the instant the active event fires.</p>
     *
     * @param pinfo    controller description
     * @param q        resolved buffer
     * @param mode     MODE_VISIT, MODE_SWITCH or MODE_PARK
     * @param budget   visit budget for MODE_VISIT
     * @param spaceBuf single buffer row
     * @param spaceSrv single server row
     * @param spaceVar single local-variable row
     * @param K        per-class phase counts
     * @param Ks       per-class phase offsets
     * @param pieist   per-class entry probability vectors of the station
     * @param R        number of classes
     * @return the successor rows and their probabilities
     */
    public static Landing land(Info pinfo, int q, int mode, int budget,
                               Matrix spaceBuf, Matrix spaceSrv, Matrix spaceVar,
                               Matrix K, Matrix Ks, Map<JobClass, Matrix> pieist,
                               List<JobClass> jobclasses, int R) {
        Landing res = new Landing();
        if (mode == MODE_VISIT) {
            // start or continue a visit at q: pull a waiting class-q job into service
            Matrix buf = spaceBuf.copy();
            buf.set(0, q, buf.get(0, q) - 1);
            Matrix pentry = pieist.get(jobclasses.get(q));
            for (int kentry = 0; kentry < (int) K.get(q); kentry++) {
                double p = pentry.get(kentry);
                if (p <= 0) {
                    continue;
                }
                Matrix srv = spaceSrv.copy();
                int col = (int) Ks.get(q) + kentry;
                srv.set(0, col, srv.get(0, col) + 1);
                Matrix var = set(pinfo, spaceVar, q, 0, budget);
                res.rows.add(catRow(buf, srv, var));
                res.probs.add(Double.valueOf(p));
            }
        } else if (mode == MODE_SWITCH) {
            // enter the switchover into q: the facility stays empty while walking
            Matrix swpie = pinfo.swPie[q];
            for (int kentry = 0; kentry < pinfo.Ksw[q]; kentry++) {
                double p = swpie.get(kentry);
                if (p <= 0) {
                    continue;
                }
                Matrix var = set(pinfo, spaceVar, q, kentry + 1, 0);
                res.rows.add(catRow(spaceBuf, spaceSrv, var));
                res.probs.add(Double.valueOf(p));
            }
        } else {
            // park: held until the next arrival, see next()
            Matrix var = set(pinfo, spaceVar, q, 0, 0);
            res.rows.add(catRow(spaceBuf, spaceSrv, var));
            res.probs.add(Double.valueOf(1.0));
        }
        return res;
    }

    private static Matrix catRow(Matrix buf, Matrix srv, Matrix var) {
        Matrix out = buf;
        if (srv != null && srv.getNumCols() > 0) {
            out = Matrix.concatColumns(out, srv, null);
        }
        if (var != null && var.getNumCols() > 0) {
            out = Matrix.concatColumns(out, var, null);
        }
        return out;
    }

    /**
     * Append the polling controller columns to the rows of space, which must hold
     * the [buffer, server, routing-variable] layout of a polling station. Rows are
     * expanded into one row per controller configuration the discipline can occupy,
     * and rows for which no configuration exists are dropped.
     *
     * <p>Enumerating the controller per row rather than as a blind cartesian
     * product is what keeps the state space tight and the chain irreducible: pos is
     * pinned to the class in service, a switchover excludes a busy service facility,
     * and a park excludes a non-empty station. A cartesian product would instead
     * admit states such as "serving buffer 1 while a class-2 job occupies the
     * server", which no transition can reach or leave consistently with the
     * marginals.</p>
     *
     * @param sn    network structure
     * @param ind   node index
     * @param space the [buffer, server, routing-var] rows
     * @param K     per-class phase counts
     * @return the rows with the controller appended
     */
    public static Matrix space(NetworkStruct sn, int ind, Matrix space, Matrix K) {
        Info pinfo = info(sn, ind);
        // A zero-width controller (EXHAUSTIVE, every switchover immediate) is NOT
        // a reason to return early: blocks() still prunes the rows it cannot
        // occupy, an idle facility with work waiting being one the server would
        // have reached in zero time, exactly as MATLAB State.pollingSpace does.
        // Keeping them left zero-probability states and a reducible generator.
        if (pinfo == null || space == null || space.isEmpty()) {
            return space;
        }
        int R = sn.nclasses;
        int sumK = 0;
        int[] Ks = new int[R];
        for (int r = 0; r < R; r++) {
            Ks[r] = sumK;
            sumK += (int) K.get(r);
        }
        List<Matrix> out = new ArrayList<Matrix>();
        for (int row = 0; row < space.getNumRows(); row++) {
            int[] nbuf = new int[R];
            for (int r = 0; r < R; r++) {
                nbuf[r] = (int) Math.round(space.get(row, r));
            }
            // class occupying the single service facility, -1 when it is empty
            int srvclass = -1;
            for (int r = 0; r < R; r++) {
                double tot = 0;
                for (int k = 0; k < (int) K.get(r); k++) {
                    tot += space.get(row, R + Ks[r] + k);
                }
                if (tot > 0) {
                    srvclass = r;
                    break;
                }
            }
            List<int[]> trips = blocks(pinfo, srvclass, nbuf, R);
            for (int b = 0; b < trips.size(); b++) {
                Matrix rowMat = Matrix.extractRows(space, row, row + 1, null);
                out.add(pinfo.width == 0 ? rowMat : rowMat.concatCols(project(pinfo, trips.get(b))));
            }
        }
        if (out.isEmpty()) {
            return new Matrix(0, space.getNumCols() + pinfo.width);
        }
        Matrix res = out.get(0);
        for (int i = 1; i < out.size(); i++) {
            res = Matrix.concatRows(res, out.get(i), null);
        }
        return res;
    }

    /**
     * Project a controller vector onto the materialized columns. The vector is
     * either a {pos, swk, ctr} triple or a full [pos, swk, ctr, src, tht,
     * trt_0..trt_{R-1}] vector; missing entries read as 0. The elided columns
     * are reconstructible from the rest of the state (see {@link #getFull}), so
     * keeping them would split each state into copies no observation can tell
     * apart.
     *
     * @param pinfo controller description
     * @param trip  the controller vector
     * @return a 1-by-width row, empty when nothing is materialized
     */
    public static Matrix project(Info pinfo, int[] trip) {
        Matrix row = new Matrix(1, pinfo.width);
        int c = 0;
        if (pinfo.wpos) { row.set(0, c, at(trip, 0)); c++; }
        if (pinfo.wswk) { row.set(0, c, at(trip, 1)); c++; }
        if (pinfo.wctr) { row.set(0, c, at(trip, 2)); c++; }
        if (pinfo.wsrc) { row.set(0, c, at(trip, 3)); c++; }
        if (pinfo.wtht) { row.set(0, c, at(trip, 4)); c++; }
        if (pinfo.wtrt != null) {
            for (int r = 0; r < pinfo.wtrt.length; r++) {
                if (pinfo.wtrt[r]) { row.set(0, c, at(trip, 5 + r)); c++; }
            }
        }
        return row;
    }

    private static int at(int[] v, int i) {
        return i < v.length ? v[i] : 0;
    }

    /**
     * Read the polling controller out of the local-variable columns of a single
     * state row. The polling block occupies the trailing width columns of
     * spaceVar, so it is located by counting back from the end.
     *
     * <p>The elided columns are reconstructed here, so callers always see a
     * complete controller. pos: with no materialized column every switchover is
     * immediate, so the server is either serving (and then it stands at the first
     * position of the class in service) or parked (and then its position is
     * unobservable, so the first polled position is canonical). swk: no switchover
     * takes time, so the server is never inside one. ctr: the discipline is
     * EXHAUSTIVE, which bounds a visit by the buffer draining rather than by a
     * budget.</p>
     *
     * @param pinfo    controller description
     * @param spaceVar the local-variable columns of one state row
     * @param srvclass class in the service facility, -1 when empty
     * @return {pos, swk, ctr}
     */
    public static int[] get(Info pinfo, Matrix spaceVar, int srvclass) {
        int[] c = getFull(pinfo, spaceVar, srvclass);
        return new int[]{c[0], c[1], c[2]};
    }

    /**
     * Read the full controller vector [pos, swk, ctr, src, tht, trt_0..trt_{R-1}]
     * out of the local-variable columns of a single state row. Columns that
     * {@link #info} elides are reconstructed as in {@link #get}: src as the one law
     * shared by every timed load-dependent leg, the rest as 0. Port of MATLAB
     * State.pollingGetFull.
     *
     * @param pinfo    controller description
     * @param spaceVar the local-variable columns of one state row
     * @param srvclass class in the service facility, -1 when empty
     * @return the full controller vector, of length 5+R
     */
    public static int[] getFull(Info pinfo, Matrix spaceVar, int srvclass) {
        int R = pinfo.polled.length;
        int[] v = new int[5 + R];
        int base = ((spaceVar == null) ? 0 : spaceVar.getNumCols()) - pinfo.width;
        int c = base;
        if (pinfo.wpos) {
            v[0] = (int) Math.round(spaceVar.get(0, c));
            c++;
        } else if (srvclass >= 0) {
            v[0] = pinfo.posOf[srvclass];
        } else {
            v[0] = pinfo.canonPos;
        }
        if (pinfo.wswk) {
            v[1] = (int) Math.round(spaceVar.get(0, c));
            c++;
        }
        if (pinfo.wctr) {
            v[2] = (int) Math.round(spaceVar.get(0, c));
            c++;
        }
        if (pinfo.wsrc) {
            v[3] = (int) Math.round(spaceVar.get(0, c));
            c++;
        } else if (v[1] > 0 && pinfo.srcDefault >= 0) {
            v[3] = pinfo.srcDefault + 1;
        }
        if (pinfo.wtht) {
            v[4] = (int) Math.round(spaceVar.get(0, c));
            c++;
        }
        for (int r = 0; r < R; r++) {
            if (pinfo.wtrt[r]) {
                v[5 + r] = (int) Math.round(spaceVar.get(0, c));
                c++;
            }
        }
        return v;
    }

    /**
     * Write the polling controller into the local-variable columns of a state row.
     * Columns that are not materialized are dropped: they are reconstructible from
     * the rest of the state (see {@link #get}). The src, tht and trt columns are
     * left unchanged.
     *
     * @param pinfo    controller description
     * @param spaceVar the local-variable columns of one state row (copied)
     * @param pos      server position
     * @param swk      switchover phase, 0 when the server sits at pos
     * @param ctr      visit budget
     * @return the updated local-variable row
     */
    public static Matrix set(Info pinfo, Matrix spaceVar, int pos, int swk, int ctr) {
        Matrix out = spaceVar.copy();
        int base = out.getNumCols() - pinfo.width;
        int c = base;
        if (pinfo.wpos) { out.set(0, c, pos); c++; }
        if (pinfo.wswk) { out.set(0, c, swk); c++; }
        if (pinfo.wctr) { out.set(0, c, ctr); }
        return out;
    }

    /**
     * Write the full controller vector into the local-variable columns of a state
     * row, dropping the columns {@link #info} elides. Port of MATLAB
     * State.pollingSetFull.
     *
     * @param pinfo    controller description
     * @param spaceVar the local-variable columns of one state row (copied)
     * @param v        the full controller vector
     * @return the updated local-variable row
     */
    public static Matrix setFull(Info pinfo, Matrix spaceVar, int[] v) {
        Matrix out = spaceVar.copy();
        Matrix blk = project(pinfo, v);
        int base = out.getNumCols() - pinfo.width;
        for (int c = 0; c < pinfo.width; c++) {
            out.set(0, base + c, blk.get(0, c));
        }
        return out;
    }

    /**
     * Canonical initial value of the polling controller columns for a station
     * whose buffers hold nbuf and whose service facility holds a class-srvclass
     * job (-1 when empty). The row is always one that {@link #blocks} also
     * enumerates. Port of MATLAB State.pollingInit.
     *
     * @param pinfo    controller description
     * @param nbuf     per-class waiting counts
     * @param srvclass class in the service facility, -1 when empty
     * @return a 1-by-width row
     */
    public static Matrix init(Info pinfo, int[] nbuf, int srvclass) {
        int R = pinfo.polled.length;
        int[] c = new int[5 + R];
        if (pinfo.tmode == PollingTimer.GLOBAL) {
            // every rotation timer starts fresh, in its first entry phase
            for (int r = 0; r < R; r++) {
                if (pinfo.polled[r]) {
                    c[5 + r] = firstEntry(pinfo.tPie[r]);
                }
            }
        }
        if (srvclass >= 0) {
            // A visit to srvclass is under way, taken to have started with the whole
            // class present.
            c[0] = pinfo.posOf[srvclass];
            c[2] = budget(pinfo, nbuf[srvclass] + 1);
            if (pinfo.tmode != PollingTimer.NONE) {
                c[4] = firstEntry(pinfo.tPie[srvclass]);
            }
        } else {
            // The facility is empty: let the server walk from a canonical position
            // and settle wherever the discipline puts it.
            c[0] = pinfo.ld ? pinfo.canonPos : 0;
            Advance bi = advance(pinfo, c, nbuf, true);
            c = bi.C.get(0);
        }
        return project(pinfo, c);
    }

    private static int firstEntry(Matrix pie) {
        for (int k = 0; k < pie.length(); k++) {
            if (pie.get(k) > 0) {
                return k + 1;
            }
        }
        return 1;
    }

    /**
     * Resolve every tangible controller state a polling server can reach once it
     * stops serving, generalizing {@link #next} to polling tables, load-dependent
     * orders and visit timers. Port of MATLAB State.pollingAdvance.
     *
     * <p>c is the full controller vector at the decision instant, pos being the
     * position the server LEAVES (arrived false) or has just reached (arrived
     * true). nbuf holds the buffer contents with the service facility empty. A
     * decision may branch over the entry phases of a switchover, of a LOCAL timer
     * or, in GLOBAL mode, of the rotation timer restarted at each token arrival.</p>
     *
     * @param pinfo   controller description
     * @param c0      full controller vector
     * @param nbuf    per-class waiting counts
     * @param arrived whether the server has just arrived at pos
     * @return the outcomes with their probabilities, summing to one
     */
    public static Advance advance(Info pinfo, int[] c0, int[] nbuf, boolean arrived) {
        int R = pinfo.polled.length;
        Advance B = new Advance();
        int[] c = new int[5 + R];
        System.arraycopy(c0, 0, c, 0, Math.min(c0.length, c.length));
        // swk, ctr, src and tht all restart: a switchover or a park carries no
        // visit budget (blocks() enumerates them with ctr = 0, as next() did), and a
        // visit sets its own in addVisit/arriveAt. Keeping the departing visit's
        // ctr produced successor rows absent from the state space under GATED and
        // KLIMITED, whose transitions were then dropped (all-zero CTMC solution).
        c[1] = 0; c[2] = 0; c[3] = 0; c[4] = 0;
        if (pinfo.ld) {
            int i = c[0];
            if (arrived && nbuf[i] > 0) {
                addVisit(pinfo, B, c, i, i, nbuf, 1.0);
                return B;
            }
            int j = choose(pinfo, i, nbuf);
            if (j < 0) {
                B.add(c, MODE_PARK, -1, 1.0); // wait at the buffer just left
            } else if (j == i || !pinfo.hasSw[i]) {
                addVisit(pinfo, B, c, j, j, nbuf, 1.0);
            } else {
                Matrix swpie = pinfo.swPie[i];
                for (int k = 1; k <= pinfo.Ksw[i]; k++) {
                    if (swpie.get(k - 1) > 0) {
                        int[] ck = c.clone();
                        ck[0] = j; ck[1] = k; ck[3] = i + 1;
                        B.add(ck, MODE_SWITCH, -1, swpie.get(k - 1));
                    }
                }
            }
            return B;
        }
        walk(pinfo, B, c, nbuf, c[0], arrived, pinfo.M, 1.0, c[0]);
        return B;
    }

    // Cyclic or table walk from position p. stepsLeft counts the positions still to
    // examine before the lap closes, so that the last one examined is the start
    // position itself, as in next().
    private static void walk(Info pinfo, Advance B, int[] c, int[] nbuf, int p, boolean arrived,
                             int stepsLeft, double prob, int startpos) {
        if (arrived) {
            List<int[]> passC = new ArrayList<int[]>();
            List<Double> passP = new ArrayList<Double>();
            arriveAt(pinfo, B, c, nbuf, p, prob, passC, passP);
            for (int b = 0; b < passC.size(); b++) {
                walk(pinfo, B, passC.get(b), nbuf, p, false, stepsLeft, passP.get(b).doubleValue(), startpos);
            }
            return;
        }
        if (stepsLeft == 0) {
            int[] ck = c.clone();
            ck[0] = startpos;
            B.add(ck, MODE_PARK, -1, prob);
            return;
        }
        int p2 = (p + 1) % pinfo.M;
        if (!pinfo.polled[pinfo.ring[p2]]) {
            walk(pinfo, B, c, nbuf, p2, false, stepsLeft - 1, prob, startpos);
            return;
        }
        if (pinfo.hasSw[p2]) {
            Matrix swpie = pinfo.swPie[p2];
            for (int k = 1; k <= pinfo.Ksw[p2]; k++) {
                if (swpie.get(k - 1) > 0) {
                    int[] ck = c.clone();
                    ck[0] = p2; ck[1] = k;
                    B.add(ck, MODE_SWITCH, -1, prob * swpie.get(k - 1));
                }
            }
            return;
        }
        walk(pinfo, B, c, nbuf, p2, true, stepsLeft - 1, prob, startpos);
    }

    // Token arrival at position p: either a visit (appended to B) or a pass,
    // returned as the controller vectors the walk continues from.
    private static void arriveAt(Info pinfo, Advance B, int[] c, int[] nbuf, int p, double prob,
                                 List<int[]> passC, List<Double> passP) {
        int r = pinfo.ring[p];
        if (pinfo.tmode == PollingTimer.GLOBAL) {
            int trt = c[5 + r];
            Matrix tpie = pinfo.tPie[r];
            for (int k = 1; k <= pinfo.tK[r]; k++) {
                if (tpie.get(k - 1) <= 0) {
                    continue;
                }
                int[] ck = c.clone();
                ck[5 + r] = k; // TRT_r restarts at every token arrival
                if (trt > 0 && nbuf[r] > 0) {
                    ck[0] = p; ck[2] = budget(pinfo, nbuf[r]); ck[4] = trt;
                    B.add(ck, MODE_VISIT, r, prob * tpie.get(k - 1));
                } else {
                    passC.add(ck);
                    passP.add(Double.valueOf(prob * tpie.get(k - 1)));
                }
            }
            return;
        }
        if (nbuf[r] > 0) {
            addVisit(pinfo, B, c, p, r, nbuf, prob);
        } else {
            passC.add(c.clone());
            passP.add(Double.valueOf(prob));
        }
    }

    private static void addVisit(Info pinfo, Advance B, int[] c0, int p, int r, int[] nbuf, double prob) {
        int[] c = c0.clone();
        c[0] = p; c[1] = 0; c[3] = 0;
        c[2] = budget(pinfo, nbuf[r]);
        if (pinfo.tmode == PollingTimer.LOCAL) {
            Matrix tpie = pinfo.tPie[r];
            for (int k = 1; k <= pinfo.tK[r]; k++) {
                if (tpie.get(k - 1) > 0) {
                    int[] ck = c.clone();
                    ck[4] = k;
                    B.add(ck, MODE_VISIT, r, prob * tpie.get(k - 1));
                }
            }
        } else {
            B.add(c, MODE_VISIT, r, prob);
        }
    }

    /**
     * Next buffer of a load-dependent polling order (Haverkort section 16.2.4),
     * decided when the server stops serving buffer i with buffers nbuf (service
     * facility empty). Returns -1 when no polled buffer holds work. SKIPEMPTY: the
     * first non-empty buffer in cyclic order after i, i itself last. LQF: the
     * longest queue, ties to the first in cyclic order after i, i last. THRESHOLD:
     * the priority class when its buffer holds more than L jobs, else SKIPEMPTY.
     * Port of MATLAB State.pollingChoose.
     *
     * @param pinfo controller description
     * @param i     buffer the server leaves (0-based)
     * @param nbuf  per-class waiting counts
     * @return the chosen buffer (0-based), or -1
     */
    public static int choose(Info pinfo, int i, int[] nbuf) {
        int R = pinfo.polled.length;
        switch (pinfo.order) {
            case THRESHOLD:
                if (nbuf[pinfo.thrClass] > pinfo.thrL) {
                    return pinfo.thrClass;
                }
                return skipEmpty(pinfo, i, nbuf, R);
            case SKIPEMPTY:
                return skipEmpty(pinfo, i, nbuf, R);
            case LQF: {
                int best = 0;
                int j = -1;
                int p = i;
                for (int step = 0; step < R; step++) {
                    p = (p + 1) % R;
                    if (pinfo.polled[p] && nbuf[p] > best) {
                        best = nbuf[p];
                        j = p;
                    }
                }
                return j;
            }
            default:
                throw LineException.create(ErrorId.internal("Invariant"),
                        "Polling.choose called for a cyclic polling order.", null);
        }
    }

    private static int skipEmpty(Info pinfo, int i, int[] nbuf, int R) {
        int p = i;
        for (int step = 0; step < R; step++) {
            p = (p + 1) % R;
            if (pinfo.polled[p] && nbuf[p] > 0) {
                return p;
            }
        }
        return -1;
    }

    /**
     * Result of {@link #landAll}: the successor rows, the probability of each and
     * the class that starts service on it (-1 for none).
     */
    public static class LandingAll extends Landing {
        private static final long serialVersionUID = 1L;
        public List<Integer> starts = new ArrayList<Integer>();
    }

    /**
     * Materialize the state rows of the outcomes of {@link #advance}, as
     * {@link #land} does for {@link #next}. A visit pulls a waiting class-q job into
     * service, split across the entry phases of its service; a switchover or a park
     * moves no job. Port of MATLAB State.pollingLandAll.
     */
    public static LandingAll landAll(Info pinfo, Advance B, Matrix spaceBuf, Matrix spaceSrv, Matrix spaceVar,
                                     Matrix K, Matrix Ks, Map<JobClass, Matrix> pieist, List<JobClass> jobclasses) {
        LandingAll res = new LandingAll();
        for (int b = 0; b < B.size(); b++) {
            Matrix var = setFull(pinfo, spaceVar, B.C.get(b));
            if (B.mode.get(b).intValue() == MODE_VISIT) {
                int q = B.q.get(b).intValue();
                Matrix buf = spaceBuf.copy();
                buf.set(0, q, buf.get(0, q) - 1);
                Matrix pentry = pieist.get(jobclasses.get(q));
                for (int kentry = 0; kentry < (int) K.get(q); kentry++) {
                    double pe = pentry.get(kentry);
                    if (pe <= 0) {
                        continue;
                    }
                    Matrix srv = spaceSrv.copy();
                    int col = (int) Ks.get(q) + kentry;
                    srv.set(0, col, srv.get(0, col) + 1);
                    res.rows.add(catRow(buf, srv, var));
                    res.probs.add(Double.valueOf(B.prob.get(b).doubleValue() * pe));
                    res.starts.add(Integer.valueOf(q));
                }
            } else {
                res.rows.add(catRow(spaceBuf, spaceSrv, var));
                res.probs.add(B.prob.get(b));
                res.starts.add(Integer.valueOf(-1));
            }
        }
        return res;
    }
}
