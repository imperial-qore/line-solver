/**
 * @file Storage of the exact LDES sample path (events and LINE State rows)
 *
 * Holds the rows of one LDES sample path as the engine emits them and turns
 * them into the matrices of the {@code samplePath} result block. It knows
 * nothing about the engine: {@link Solver_ssj} decides what an event is and
 * encodes the state rows, and this class only stores, pads and exports them.
 *
 * @since LINE 3.0
 */
package jline.solvers.ldes.handlers;

import jline.util.matrix.Matrix;
import org.ejml.data.DMatrixRMaj;

import java.util.ArrayList;
import java.util.List;

/**
 * Row store of an LDES sample path.
 *
 * <p>Row {@code k} follows the SolverSSA convention: {@code t[k]} is the epoch
 * of the events tagged with step {@code k}, and the state rows of step
 * {@code k} are the state OCCUPIED UNTIL {@code t[k]} (the left limit), so
 * {@code sum_k state[k] * (t[k] - t[k-1])}, with {@code t[-1] = 0}, is the
 * time integral of the state over {@code [0, t[last]]}.</p>
 *
 * <p>Detailed rows are variable-width (a FCFS buffer grows and shrinks); they
 * are left-padded with zeros to the widest row of their node on export, which
 * is where SolverSSA pads too and what {@code State.toMarginal} expects of a
 * right-aligned FCFS buffer.</p>
 */
public final class SamplePathRecorder {

    /** Number of rows to record before the run stops. */
    private final int limit;
    /** Node index (0-based) of each stateful node, in stateful order. */
    private final int[] statefulNodes;
    /** Classes. */
    private final int numClasses;
    /** Per stateful node: null when detailed rows are supported there, else why not. */
    private final String[] detailRefusal;

    private final List<Double> t = new ArrayList<>();
    private final List<double[]> events = new ArrayList<>();
    private final List<List<double[]>> stateRows = new ArrayList<>();
    private final List<List<double[]>> aggrRows = new ArrayList<>();
    private int unboundScripts = 0;

    /**
     * @param limit         rows to record (N of {@code --sample-path N})
     * @param statefulNodes node index of each stateful node, in stateful order
     * @param numClasses    number of job classes
     * @param detailRefusal per stateful node, null or the reason detailed rows are refused
     */
    public SamplePathRecorder(int limit, int[] statefulNodes, int numClasses, String[] detailRefusal) {
        this.limit = limit;
        this.statefulNodes = statefulNodes.clone();
        this.numClasses = numClasses;
        this.detailRefusal = detailRefusal.clone();
        for (int i = 0; i < statefulNodes.length; i++) {
            stateRows.add(new ArrayList<double[]>());
            aggrRows.add(new ArrayList<double[]>());
        }
    }

    /** True once {@link #limit} rows have been recorded. */
    public boolean isFull() {
        return t.size() >= limit;
    }

    /** Rows recorded so far. */
    public int size() {
        return t.size();
    }

    /** Index the next row will get. */
    public int nextStep() {
        return t.size();
    }

    /** Number of stateful nodes. */
    public int numStateful() {
        return statefulNodes.length;
    }

    /** Null when node {@code isf} carries detailed rows, else the reason it does not. */
    public String detailRefusal(int isf) {
        return detailRefusal[isf];
    }

    /**
     * Appends one row.
     *
     * @param time  epoch of the row
     * @param state per stateful node, its detailed row (ignored where refused)
     * @param aggr  per stateful node, its per-class job counts
     * @param evs   events of this step, each {@code [type, node, class, jobId, phase]}
     */
    public void addRow(double time, double[][] state, double[][] aggr, List<double[]> evs) {
        int step = t.size();
        t.add(time);
        for (int i = 0; i < statefulNodes.length; i++) {
            stateRows.get(i).add(detailRefusal[i] == null ? state[i] : null);
            aggrRows.get(i).add(aggr[i]);
        }
        for (double[] e : evs) {
            events.add(new double[]{step, time, e[0], e[1], e[2], e[3], e[4]});
        }
    }

    /** Counts a service or interarrival phase script that could not be bound to a job. */
    public void countUnboundScript() {
        unboundScripts++;
    }

    public int unboundScripts() {
        return unboundScripts;
    }

    /** Row epochs as a column vector. */
    public Matrix times() {
        double[][] a = new double[t.size()][1];
        for (int k = 0; k < t.size(); k++) {
            a[k][0] = t.get(k);
        }
        return fill(a, 1);
    }

    /** Events, one per row: {@code [step, t, type, node, class, jobId, phase]}. */
    public Matrix events() {
        return fill(events.toArray(new double[0][]), 7);
    }

    /** Detailed rows of stateful node {@code isf}, left-padded with zeros; null if refused. */
    public Matrix state(int isf) {
        if (detailRefusal[isf] != null) {
            return null;
        }
        List<double[]> rows = stateRows.get(isf);
        int width = 0;
        for (double[] r : rows) {
            width = Math.max(width, r.length);
        }
        double[][] a = new double[rows.size()][width];
        for (int k = 0; k < rows.size(); k++) {
            double[] r = rows.get(k);
            System.arraycopy(r, 0, a[k], width - r.length, r.length);
        }
        return fill(a, width);
    }

    /** Per-class job counts of stateful node {@code isf}, one row per step. */
    public Matrix aggr(int isf) {
        List<double[]> rows = aggrRows.get(isf);
        double[][] a = new double[rows.size()][numClasses];
        for (int k = 0; k < rows.size(); k++) {
            System.arraycopy(rows.get(k), 0, a[k], 0, numClasses);
        }
        return fill(a, numClasses);
    }

    /**
     * Wraps dense rows in a DENSE-backed Matrix. A path is N rows long with N in
     * the hundreds of thousands, and the default sparse CSC store is O(N) per
     * access along a column: filling one with {@code set} shifts the entries of
     * every later column, and {@code get} scans the column, so building or
     * reading a path through it is O(N^2).
     */
    static Matrix fill(double[][] a, int width) {
        return new Matrix(a.length == 0 ? new DMatrixRMaj(0, width) : new DMatrixRMaj(a));
    }

    /** Node index (0-based) of stateful node {@code isf}. */
    public int statefulNode(int isf) {
        return statefulNodes[isf];
    }
}
