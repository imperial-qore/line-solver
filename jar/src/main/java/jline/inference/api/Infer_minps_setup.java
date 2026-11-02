/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.inference.api;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;

import jline.lang.Network;
import jline.lang.nodes.Queue;
import jline.util.matrix.Matrix;

/**
 * Port of MATLAB infer_minps_setup.m: prepares the trace data (queue lengths at
 * arrival, response times, classes) over a sample window and runs the MINPS
 * demand estimator on it.
 */
public final class Infer_minps_setup {
    private Infer_minps_setup() {}

    /**
     * @param data       cell data in the standard format, data[row][class] with MATLAB row
     *                   numbering: data[3][k] = arrival times (ms), data[4][k] = response times (s);
     *                   the last class column is the aggregate and is kept as is
     * @param initSample first sample of the window (1-based, as in MATLAB)
     * @param sampleSize number of samples in the window, 0 for all
     * @param V          number of servers (unused, kept for signature parity)
     * @param model      LINE Network model
     * @param node       PS queue node
     * @return estimated demands (1 x R array)
     */
    public static double[] infer_minps_setup(double[][][] data, int initSample, int sampleSize, int V,
                                             Network model, Queue node) {
        int R = data[0].length - 1;
        int[] sampleNumber = new int[R + 1];
        for (int k = 0; k < R; k++) {
            sampleNumber[k] = (data[3][k] == null) ? 0 : data[3][k].length;
        }
        int newR = 0;
        for (int k = 0; k < R; k++) {
            if (sampleNumber[k] > 0) newR++;
        }
        // Keep only the classes that carry samples (plus the aggregate column)
        int nrows = data.length;
        double[][][] data2 = new double[nrows][newR + 1][];
        sampleNumber[R] = 1;
        int r = 0;
        for (int k = 0; k <= R; k++) {
            if (sampleNumber[k] > 0) {
                for (int j = 0; j < nrows; j++) {
                    data2[j][r] = (data[j] != null && k < data[j].length) ? data[j][k] : null;
                }
                r++;
            }
        }
        data = data2;
        R = newR;

        List<Matrix> qls = Infer_get_qlen_arrival.infer_get_qlen_arrival(data, R);

        List<Double> rtList = new ArrayList<Double>();    // response times
        List<Integer> classList = new ArrayList<Integer>(); // job classes
        List<double[]> qlList = new ArrayList<double[]>();
        List<Double> atList = new ArrayList<Double>();
        for (int k = 0; k < R; k++) {
            double[] rtk = data[4][k];
            double[] atk = data[3][k];
            Matrix qlk = qls.get(k);
            for (int i = 0; i < rtk.length; i++) {
                rtList.add(rtk[i]);
                classList.add(k);
                double[] row = new double[R];
                for (int c = 0; c < R; c++) row[c] = qlk.get(i, c);
                qlList.add(row);
                atList.add(atk[i] / 1000.0);
            }
        }
        int n = rtList.size();

        // allTimes = sortrows([at rt class ql], 1)
        Integer[] order = new Integer[n];
        for (int i = 0; i < n; i++) order[i] = i;
        final List<Double> atRef = atList;
        Arrays.sort(order, new Comparator<Integer>() {
            @Override
            public int compare(Integer a, Integer b) {
                return Double.compare(atRef.get(a), atRef.get(b));
            }
        });
        double[] at = new double[n];
        double[] rt = new double[n];
        int[] classVec = new int[n];
        Matrix ql = new Matrix(n, R);
        for (int i = 0; i < n; i++) {
            int idx = order[i];
            at[i] = atList.get(idx);
            rt[i] = rtList.get(idx);
            classVec[i] = classList.get(idx);
            double[] row = qlList.get(idx);
            for (int c = 0; c < R; c++) ql.set(i, c, row[c]);
        }

        if (sampleSize == 0) {
            sampleSize = n;
        }
        int firstSample = initSample;                 // 1-based as in MATLAB
        int finalSample = initSample + sampleSize - 1;
        int nExp = finalSample - firstSample + 1;
        double[] rtExp = new double[nExp];
        int[] classExp = new int[nExp];
        Matrix qlExp = new Matrix(nExp, R);
        int[] numClassExp = new int[R];
        for (int i = 0; i < nExp; i++) {
            int idx = firstSample - 1 + i;
            rtExp[i] = rt[idx];
            classExp[i] = classVec[idx];
            for (int c = 0; c < R; c++) qlExp.set(i, c, ql.get(idx, c));
            numClassExp[classVec[idx]]++;
        }

        // valid = rtExp > 0
        List<Integer> valid = new ArrayList<Integer>();
        for (int i = 0; i < nExp; i++) {
            if (rtExp[i] > 0) valid.add(i);
        }
        if (valid.size() < nExp) {
            double[] rtV = new double[valid.size()];
            int[] classV = new int[valid.size()];
            Matrix qlV = new Matrix(valid.size(), R);
            for (int i = 0; i < valid.size(); i++) {
                int idx = valid.get(i);
                rtV[i] = rtExp[idx];
                classV[i] = classExp[idx];
                for (int c = 0; c < R; c++) qlV.set(i, c, qlExp.get(idx, c));
            }
            rtExp = rtV;
            classExp = classV;
            qlExp = qlV;
        }

        // Wexp = max(sum(ql,2)); numNotProcExp = (Wexp - mean(sum(ql,1)))/R
        double Wexp = 0.0;
        double totalQl = 0.0;
        for (int i = 0; i < n; i++) {
            double rowSum = 0.0;
            for (int c = 0; c < R; c++) rowSum += ql.get(i, c);
            if (rowSum > Wexp) Wexp = rowSum;
            totalQl += rowSum;
        }
        double numNotProcExp = (n > 0) ? Wexp - totalQl / n : Wexp;
        numNotProcExp = numNotProcExp / R;

        // lambda is computed as in MATLAB but not used by the estimator
        double[] lambda = new double[R];
        double window = at[finalSample - 1] + rt[finalSample - 1] - at[firstSample - 1];
        for (int k = 0; k < R; k++) {
            lambda[k] = Math.min(1E6, (numClassExp[k] / window) / numNotProcExp);
            if (lambda[k] < 0) {
                lambda[k] = 1E6;
            }
        }

        return Infer_minps.infer_minps(model, node, rtExp, classExp, qlExp);
    }
}
