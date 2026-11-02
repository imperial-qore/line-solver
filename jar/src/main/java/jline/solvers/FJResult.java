/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers;

import jline.lang.NetworkStruct;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.List;

/**
 * Fork-join section metrics of every Fork/Join pair of a model.
 *
 * <p>One row per pair, i.e. per nonzero (f, j) of {@code sn.fj}, ordered by fork
 * node index and then join node index, and one column per job class:</p>
 * <ul>
 *   <li>{@code RespT(p,r)}: mean time from a class-r job's arrival at the Fork of
 *   pair p to its departure from the matching Join (FJRespT);</li>
 *   <li>{@code Tput(p,r)}: class-r throughput through the pair (FJTput);</li>
 *   <li>{@code QLen(p,r)}: mean number of class-r jobs inside the section (FJQLen).</li>
 * </ul>
 * <p>A class that does not cross a pair reports 0 in all three. {@code forks} and
 * {@code joins} hold the 0-based node index of each pair. Mirrors MATLAB
 * {@code self.result.FJ}; see {@link NetworkSolver#getAvgFJ()}.</p>
 */
public class FJResult {
    /** Fork node index (0-based) of each pair. */
    public int[] forks;
    /** Join node index (0-based) of each pair. */
    public int[] joins;
    /** FJQLen, P x R. */
    public Matrix QLen;
    /** FJRespT, P x R. */
    public Matrix RespT;
    /** FJTput, P x R. */
    public Matrix Tput;
    /**
     * Fork and Join node NAMES of each pair, set only on a block read from an ldes-result document
     * before {@link #bindTo(NetworkStruct)} maps it onto the model's pairs; null otherwise.
     */
    public List<String> forkNames;
    public List<String> joinNames;

    public FJResult() {
        this(new int[0], new int[0], new Matrix(0, 0), new Matrix(0, 0), new Matrix(0, 0));
    }

    public FJResult(int[] forks, int[] joins, Matrix QLen, Matrix RespT, Matrix Tput) {
        this.forks = forks;
        this.joins = joins;
        this.QLen = QLen;
        this.RespT = RespT;
        this.Tput = Tput;
    }

    /** Number of Fork/Join pairs. */
    public int getNumPairs() {
        return forks == null ? 0 : forks.length;
    }

    public boolean isEmpty() {
        return getNumPairs() == 0;
    }

    public Matrix getQLen() {
        return QLen;
    }

    public Matrix getRespT() {
        return RespT;
    }

    public Matrix getTput() {
        return Tput;
    }

    public int[] getForks() {
        return forks;
    }

    public int[] getJoins() {
        return joins;
    }

    /**
     * The Fork/Join pairs of a struct, one {fork, join} row per nonzero of
     * {@code sn.fj}, ordered by fork node and then join node (MATLAB
     * {@code sortrows([forks joins])} over {@code find(sn.fj)}).
     *
     * @param sn the struct of the ORIGINAL model
     * @return the pairs, possibly empty
     */
    public static List<int[]> pairs(NetworkStruct sn) {
        List<int[]> out = new ArrayList<int[]>();
        if (sn == null || sn.fj == null) {
            return out;
        }
        for (int f = 0; f < sn.fj.getNumRows(); f++) {
            for (int j = 0; j < sn.fj.getNumCols(); j++) {
                if (sn.fj.get(f, j) != 0) {
                    out.add(new int[]{f, j});
                }
            }
        }
        return out;
    }

    /**
     * A zero-valued result over the pairs of {@code sn}, or null when it has none.
     *
     * @param sn the struct of the ORIGINAL model
     * @return the empty-valued holder, or null on a model without Fork/Join pairs
     */
    public static FJResult zeros(NetworkStruct sn) {
        List<int[]> p = pairs(sn);
        if (p.isEmpty()) {
            return null;
        }
        int P = p.size();
        int[] forks = new int[P];
        int[] joins = new int[P];
        for (int i = 0; i < P; i++) {
            forks[i] = p.get(i)[0];
            joins[i] = p.get(i)[1];
        }
        return new FJResult(forks, joins, new Matrix(P, sn.nclasses), new Matrix(P, sn.nclasses),
                new Matrix(P, sn.nclasses));
    }

    /**
     * Maps a block read by NAME (see {@link #forkNames}) onto the Fork/Join pairs of {@code sn}, matching rows by
     * (fork name, join name) as the MATLAB ldesParseForkJoin does. Pairs absent from the block, and non-finite
     * values, report 0.
     *
     * @param sn the struct of the ORIGINAL model
     * @return the bound result, or null when sn has no Fork/Join pair
     */
    public FJResult bindTo(NetworkStruct sn) {
        FJResult out = zeros(sn);
        if (out == null || forkNames == null || joinNames == null) {
            return out;
        }
        for (int p = 0; p < out.getNumPairs(); p++) {
            String fn = sn.nodenames.get(out.forks[p]);
            String jn = sn.nodenames.get(out.joins[p]);
            int e = -1;
            for (int i = 0; i < forkNames.size() && i < joinNames.size(); i++) {
                if (fn.equals(forkNames.get(i)) && jn.equals(joinNames.get(i))) {
                    e = i;
                    break;
                }
            }
            if (e < 0) {
                continue;
            }
            for (int r = 0; r < sn.nclasses; r++) {
                out.QLen.set(p, r, finiteAt(QLen, e, r));
                out.RespT.set(p, r, finiteAt(RespT, e, r));
                out.Tput.set(p, r, finiteAt(Tput, e, r));
            }
        }
        return out;
    }

    private static double finiteAt(Matrix m, int i, int j) {
        if (m == null || i >= m.getNumRows() || j >= m.getNumCols()) {
            return 0.0;
        }
        double v = m.get(i, j);
        return Double.isFinite(v) ? v : 0.0;
    }

    /** Deep copy. */
    public FJResult deepCopy() {
        FJResult c = new FJResult(forks == null ? null : forks.clone(), joins == null ? null : joins.clone(),
                QLen == null ? null : QLen.copy(), RespT == null ? null : RespT.copy(),
                Tput == null ? null : Tput.copy());
        c.forkNames = forkNames == null ? null : new ArrayList<String>(forkNames);
        c.joinNames = joinNames == null ? null : new ArrayList<String>(joinNames);
        return c;
    }
}
