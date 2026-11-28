package jline.lang.state;

import jline.io.Ret;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.EventType;
import jline.lang.nodes.Station;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;

/**
 * Retrial with a finite number of attempts at a CTMC station, port of Python
 * {@code api/state/retrial_attempts.py}.
 *
 * <p>{@code Queue.setRetrial(jobclass, delay, maxAttempts)}: an arriving job
 * that finds every server busy joins the orbit with no attempts made; each
 * retry that finds every server busy counts one more, and a job that has
 * failed {@code maxAttempts} retries is lost ({@code maxAttempts <= 0} means
 * unlimited and needs no block). The orbit stays where the unlimited retrial
 * keeps it (the class tokens of the station's buffer); the station's local
 * state ends with a block of {@code maxAttempts} counters, {@code n[a]} =
 * orbiting jobs that have failed {@code a} retries, which sum to the orbit
 * size. Under the LINEAR policy level {@code a} retries at rate
 * {@code n[a] * retrialMu}. Served for an OPEN class, LINEAR policy, persistent
 * customers and no orbital search (refused otherwise by
 * {@code CtmcStateSupports}).
 *
 * <p>The block is declared per solve on a private copy of the struct, in an
 * extra trailing column of {@code sn.nvars} (index {@code 3R+1}), so it is the
 * last of the local variables; a station is treated here only once that
 * column holds its block width.
 */
public final class RetrialAttempts {

    private RetrialAttempts() {
    }

    private static final ThreadLocal<Boolean> INNER = new ThreadLocal<Boolean>() {
        @Override
        protected Boolean initialValue() {
            return Boolean.FALSE;
        }
    };

    /** Station, retrial class, attempt limit and retrial rate. */
    public static final class Info {
        public final int ist;
        public final int cls;
        public final int M;
        public final double mu;

        Info(int ist, int cls, int M, double mu) {
            this.ist = ist;
            this.cls = cls;
            this.M = M;
            this.mu = mu;
        }
    }

    /** Column of {@code sn.nvars} that holds the block width. */
    public static int nvarsColumn(NetworkStruct sn) {
        return 3 * sn.nclasses + 1;
    }

    /** The finite-attempt retrial of node {@code ind}, prepared or not, or null. */
    public static Info declared(NetworkStruct sn, int ind) {
        if (sn.isstation.get(ind, 0) != 1.0 || sn.retrialProc == null || sn.retrialMaxAttempts == null) {
            return null;
        }
        int ist = (int) sn.nodeToStation.get(ind);
        Station st = sn.stations.get(ist);
        Map<JobClass, MatrixCell> rp = sn.retrialProc.get(st);
        Map<JobClass, Integer> rm = sn.retrialMaxAttempts.get(st);
        if (rp == null || rm == null) {
            return null;
        }
        for (int r = 0; r < sn.nclasses; r++) {
            JobClass jc = sn.jobclasses.get(r);
            MatrixCell c = rp.get(jc);
            Integer m = rm.get(jc);
            if (c != null && c.size() > 0 && m != null && m > 0) {
                double mu = sn.retrialMu.get(st).get(jc).get(0);
                return new Info(ist, r, m, mu);
            }
        }
        return null;
    }

    /** The prepared finite-attempt retrial of node {@code ind}, or null. */
    public static Info info(NetworkStruct sn, int ind) {
        Info info = declared(sn, ind);
        if (info == null) {
            return null;
        }
        int col = nvarsColumn(sn);
        if (sn.nvars == null || sn.nvars.getNumCols() <= col || (int) sn.nvars.get(ind, col) != info.M) {
            return null;
        }
        return info;
    }

    /** Orbit size of the retrial class in a station row. */
    public static int orbitSize(NetworkStruct sn, int ind, Info info, Matrix row) {
        State.StateMarginalStatistics st = ToMarginal.toMarginal(sn, ind, row, null, null, null, null, null);
        return (int) Math.round(st.nir.get(0, info.cls) - st.sir.get(0, info.cls));
    }

    /** Every vector of {@code parts} nonnegative integers summing to {@code total} (Python order). */
    public static List<int[]> compositions(int total, int parts) {
        List<int[]> out = new ArrayList<int[]>();
        comp(total, parts, new int[parts], 0, out);
        return out;
    }

    private static void comp(int left, int parts, int[] cur, int i, List<int[]> out) {
        if (i == parts - 1) {
            int[] c = cur.clone();
            c[i] = left;
            out.add(c);
            return;
        }
        for (int first = left; first >= 0; first--) {
            cur[i] = first;
            comp(left - first, parts, cur, i + 1, out);
        }
    }

    private static Ret.EventResult inner(NetworkStruct sn, int ind, Matrix rows, EventType event, int cls,
                                         EventCache eventCache, AfterEventContext ctx, boolean noPromote) {
        INNER.set(Boolean.TRUE);
        try {
            return State.afterEvent(sn, ind, rows, event, cls, false, eventCache, ctx, noPromote);
        } finally {
            INNER.set(Boolean.FALSE);
        }
    }

    /** ARV and RETRY at a prepared finite-attempt retrial station; null when not handled here. */
    static Ret.EventResult afterEvent(NetworkStruct sn, int ind, Matrix inspace, EventType event, int jobClass,
                                      boolean isSimulation, EventCache eventCache, AfterEventContext ctx,
                                      boolean noPromote) {
        if (INNER.get() || isSimulation || (event != EventType.ARV && event != EventType.RETRY)) {
            return null;
        }
        Info info = info(sn, ind);
        if (info == null) {
            return null;
        }
        int R = sn.nclasses;
        int M = info.M;
        List<double[]> rows = new ArrayList<double[]>();
        List<Double> rates = new ArrayList<Double>();
        List<Double> probs = new ArrayList<Double>();
        List<double[]> starts = new ArrayList<double[]>();
        double[] none = new double[R];
        for (int i = 0; i < inspace.getNumRows(); i++) {
            Matrix rowM = Matrix.extractRows(inspace, i, i + 1, null);
            double[] row = SetupDelayOff.rowOf(rowM, 0);
            int n = row.length;
            if (event == EventType.ARV) {
                Ret.EventResult res = inner(sn, ind, rowM, event, jobClass, eventCache, ctx, noPromote);
                if (res == null || res.outspace == null || res.outspace.isEmpty()) continue;
                int before = jobClass == info.cls ? orbitSize(sn, ind, info, rowM) : 0;
                for (int o = 0; o < res.outspace.getNumRows(); o++) {
                    if (res.outspace.get(o, 0) < 0 && res.outspace.getNumCols() == 1) continue;
                    double[] nw = SetupDelayOff.rowOf(res.outspace, o);
                    if (jobClass == info.cls
                            && orbitSize(sn, ind, info, SetupDelayOff.asRow(nw)) > before) {
                        nw[nw.length - M] += 1; // the arrival found every server busy: level 0
                    }
                    rows.add(nw);
                    rates.add(res.outrate.get(Math.min(o, res.outrate.getNumElements() - 1)));
                    probs.add(res.outprob == null || o >= res.outprob.getNumElements() ? 1.0 : res.outprob.get(o));
                    starts.add(SetupDelayOff.tagRow(res, o, true, R));
                }
                continue;
            }
            // RETRY of the retrial class
            if (jobClass != info.cls) continue;
            double orbit = 0;
            for (int a = 0; a < M; a++) orbit += row[n - M + a];
            if (orbit <= 0) continue;
            Ret.EventResult res = inner(sn, ind, rowM, event, jobClass, eventCache, ctx, noPromote);
            boolean got = res != null && res.outspace != null && !res.outspace.isEmpty();
            if (got && serverFree(sn, ind, info, rowM)) {
                // the ordinary retry fired the whole orbit at orbit * mu; split it over
                // the levels by their share of the orbit
                for (int o = 0; o < res.outspace.getNumRows(); o++) {
                    double rt = res.outrate.get(Math.min(o, res.outrate.getNumElements() - 1));
                    for (int a = 0; a < M; a++) {
                        if (row[n - M + a] <= 0) continue;
                        double[] nw = SetupDelayOff.rowOf(res.outspace, o);
                        nw[nw.length - M + a] -= 1;
                        rows.add(nw);
                        rates.add(rt * row[n - M + a] / orbit);
                        probs.add(1.0);
                        starts.add(SetupDelayOff.tagRow(res, o, true, R));
                    }
                }
                continue;
            }
            // every server busy: each level-a job fails at its own rate
            for (int a = 0; a < M; a++) {
                if (row[n - M + a] <= 0) continue;
                double[] nw = row.clone();
                nw[n - M + a] -= 1;
                if (a + 1 < M) {
                    nw[n - M + a + 1] += 1;
                } else {
                    nw = dropOrbitJob(sn, ind, info, nw);
                }
                rows.add(nw);
                rates.add(row[n - M + a] * info.mu);
                probs.add(1.0);
                starts.add(none);
            }
        }
        int k = rows.size();
        if (k == 0) {
            return new Ret.EventResult(new Matrix(0, 0), new Matrix(0, 1), new Matrix(0, 1));
        }
        int w = rows.get(0).length;
        for (double[] r : rows) w = Math.max(w, r.length);
        Matrix os = new Matrix(k, w);
        Matrix or = new Matrix(k, 1);
        Matrix op = new Matrix(k, 1);
        Matrix sm = new Matrix(k, R);
        for (int i = 0; i < k; i++) {
            double[] r = rows.get(i);
            int shift = w - r.length; // a narrower row is left-padded (empty buffer slots)
            for (int j = 0; j < r.length; j++) os.set(i, shift + j, r[j]);
            or.set(i, 0, rates.get(i));
            op.set(i, 0, probs.get(i));
            for (int c = 0; c < R; c++) sm.set(i, c, starts.get(i)[c]);
        }
        return new Ret.EventResult(os, or, op, sm, new Matrix(k, R));
    }

    private static boolean serverFree(NetworkStruct sn, int ind, Info info, Matrix row) {
        State.StateMarginalStatistics st = ToMarginal.toMarginal(sn, ind, row, null, null, null, null, null);
        return st.sir.elementSum() < sn.nservers.get(info.ist);
    }

    /** Remove one orbiting job of the retrial class from the buffer (it is lost). */
    private static double[] dropOrbitJob(NetworkStruct sn, int ind, Info info, double[] row) {
        int V = (int) Matrix.extractRows(sn.nvars, ind, ind + 1, null).elementSum();
        int sumK = (int) Matrix.extractRows(sn.phasessz, info.ist, info.ist + 1, null).elementSum();
        int nbuf = row.length - sumK - V;
        int slot = -1;
        for (int j = 0; j < nbuf; j++) {
            if ((int) Math.round(row[j]) == info.cls + 1) {
                slot = j;
                break;
            }
        }
        double[] nw = row.clone();
        if (slot < 0) {
            nw[info.cls] -= 1; // per-class count buffer
            return nw;
        }
        for (int j = slot; j >= 1; j--) nw[j] = row[j - 1];
        nw[0] = 0;
        return nw;
    }
}
