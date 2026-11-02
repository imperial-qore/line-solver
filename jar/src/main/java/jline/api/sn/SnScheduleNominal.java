package jline.api.sn;

import java.util.ArrayList;
import java.util.List;

import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.ProcessType;
import jline.lang.nodes.Station;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * Port of MATLAB sn_schedule_nominal.m: width-weighted time-averaged (D0, D1) of a MAPt or
 * PHt slot of sn.proc, together with the schedule itself.
 *
 * <p>The Java slot is flat, [breakpoints, A_1..A_n, B_1..B_n, cyclic] (MATLAB holds
 * {breakpoints, A, B, cyclic, segMark, segBatch}); for a PHt the pairs are (alpha, S) whose
 * equivalent MAP pair is (S, s*alpha). The flat Java layout carries no mark/batch cells, so
 * segMark and segBatch are returned empty.
 */
public final class SnScheduleNominal {
    private SnScheduleNominal() {}

    /** The MATLAB outputs [D0bar, D1bar, breakpoints, segD0, segD1, cyclic, segMark, segBatch]. */
    public static final class SnScheduleNominalResult {
        public final Matrix D0bar;
        public final Matrix D1bar;
        public final Matrix breakpoints;
        public final List<Matrix> segD0;
        public final List<Matrix> segD1;
        public final boolean cyclic;
        public final List<Matrix> segMark;
        public final List<Matrix> segBatch;

        public SnScheduleNominalResult(Matrix D0bar, Matrix D1bar, Matrix breakpoints,
                                       List<Matrix> segD0, List<Matrix> segD1, boolean cyclic,
                                       List<Matrix> segMark, List<Matrix> segBatch) {
            this.D0bar = D0bar;
            this.D1bar = D1bar;
            this.breakpoints = breakpoints;
            this.segD0 = segD0;
            this.segD1 = segD1;
            this.cyclic = cyclic;
            this.segMark = segMark;
            this.segBatch = segBatch;
        }
    }

    /**
     * @param sn  network structure
     * @param ist station index (0-based)
     * @param r   class index (0-based)
     * @return the nominal pair and the schedule segments
     */
    public static SnScheduleNominalResult snScheduleNominal(NetworkStruct sn, int ist, int r) {
        Station station = sn.stations.get(ist);
        JobClass jobClass = sn.jobclasses.get(r);
        MatrixCell slot = sn.proc.get(station).get(jobClass);
        ProcessType pt = sn.procid.get(station).get(jobClass);
        boolean isMAPt = pt != ProcessType.PHT;
        return snScheduleNominal(slot, isMAPt);
    }

    /**
     * The same on a slot taken out of sn.proc.
     *
     * @param slot   flat MAPt/PHt slot, [breakpoints, A_1..A_n, B_1..B_n, cyclic]
     * @param isMAPt true for a MAPt slot (pairs are (D0,D1)), false for a PHt slot (pairs are (alpha,S))
     */
    public static SnScheduleNominalResult snScheduleNominal(MatrixCell slot, boolean isMAPt) {
        if (slot == null || slot.size() < 4) {
            throw new RuntimeException(
                    "sn_schedule_nominal: a MAPt/PHt slot of sn.proc must hold {breakpoints, A, B, cyclic}");
        }
        int n = (slot.size() - 2) / 2;
        Matrix bpRaw = slot.get(0);
        // breakpoints = slot{1}(:).'
        Matrix breakpoints = new Matrix(1, bpRaw.length());
        for (int k = 0; k < bpRaw.length(); k++) {
            breakpoints.set(0, k, bpRaw.get(k));
        }
        boolean cyclic = slot.get(1 + 2 * n).get(0, 0) != 0.0;

        List<Matrix> segMark = new ArrayList<Matrix>();
        List<Matrix> segBatch = new ArrayList<Matrix>();

        List<Matrix> segD0 = new ArrayList<Matrix>(n);
        List<Matrix> segD1 = new ArrayList<Matrix>(n);
        for (int k = 0; k < n; k++) {
            Matrix first = slot.get(1 + k);
            Matrix second = slot.get(1 + n + k);
            if (isMAPt) {
                segD0.add(first);
                segD1.add(second);
            } else {
                Matrix Sm = second;
                int h = Sm.getNumRows();
                Matrix d1 = new Matrix(h, h);
                for (int i = 0; i < h; i++) {
                    double rowsum = 0.0;
                    for (int j = 0; j < h; j++) {
                        rowsum += Sm.get(i, j);
                    }
                    for (int j = 0; j < h; j++) {
                        d1.set(i, j, -rowsum * first.get(j));
                    }
                }
                segD0.add(Sm);
                segD1.add(d1);
            }
        }

        // widths = diff(breakpoints); total = sum(widths)
        double total = 0.0;
        double[] widths = new double[n];
        for (int k = 0; k < n; k++) {
            widths[k] = breakpoints.get(0, k + 1) - breakpoints.get(0, k);
            total += widths[k];
        }
        int h0 = segD0.get(0).getNumRows();
        int w0 = segD0.get(0).getNumCols();
        int h1 = segD1.get(0).getNumRows();
        int w1 = segD1.get(0).getNumCols();
        Matrix D0bar = new Matrix(h0, w0);
        Matrix D1bar = new Matrix(h1, w1);
        for (int k = 0; k < n; k++) {
            double w = widths[k] / total;
            Matrix d0 = segD0.get(k);
            Matrix d1 = segD1.get(k);
            for (int i = 0; i < h0; i++) {
                for (int j = 0; j < w0; j++) {
                    D0bar.set(i, j, D0bar.get(i, j) + w * d0.get(i, j));
                }
            }
            for (int i = 0; i < h1; i++) {
                for (int j = 0; j < w1; j++) {
                    D1bar.set(i, j, D1bar.get(i, j) + w * d1.get(i, j));
                }
            }
        }
        return new SnScheduleNominalResult(D0bar, D1bar, breakpoints, segD0, segD1, cyclic, segMark, segBatch);
    }
}
