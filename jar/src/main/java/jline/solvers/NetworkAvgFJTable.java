/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers;

import jline.VerboseLevel;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * Table of the fork-join section metrics FJQLen, FJRespT and FJTput, one row per
 * Fork/Join pair and job class crossing it.
 *
 * <p>Reported as a separate table rather than as extra rows or columns of
 * getAvgTable, so that the average table keeps its shape on fork-join models.
 * Port of MATLAB getAvgFJTable.m.</p>
 */
public class NetworkAvgFJTable extends AvgTable {
    List<String> forkNames;
    List<String> joinNames;
    List<String> classNames;

    public NetworkAvgFJTable(List<Double> FJQLen, List<Double> FJRespT, List<Double> FJTput) {
        super(new ArrayList<>(Arrays.asList(FJQLen, FJRespT, FJTput)));
    }

    public List<Double> get(int col) {
        return this.T.getColumn(col).toList1D();
    }

    /** Number of (pair, class) rows. */
    public int getNumRows() {
        return forkNames == null ? 0 : forkNames.size();
    }

    public List<Double> getFJQLen() {
        return getNumRows() == 0 ? new ArrayList<Double>() : get(0);
    }

    public List<Double> getFJRespT() {
        return getNumRows() == 0 ? new ArrayList<Double>() : get(1);
    }

    public List<Double> getFJTput() {
        return getNumRows() == 0 ? new ArrayList<Double>() : get(2);
    }

    public List<String> getForkNames() {
        return forkNames;
    }

    public void setForkNames(List<String> forkNames) {
        this.forkNames = forkNames;
    }

    public List<String> getJoinNames() {
        return joinNames;
    }

    public void setJoinNames(List<String> joinNames) {
        this.joinNames = joinNames;
    }

    public List<String> getClassNames() {
        return classNames;
    }

    public void setClassNames(List<String> classNames) {
        this.classNames = classNames;
    }

    public void setOptions(SolverOptions options) {
        this.options = options;
    }

    @Override
    public void print() {
        this.print(this.options);
    }

    public void print(SolverOptions options) {
        if (options != null && options.verbose == VerboseLevel.SILENT) return;
        if (forkNames == null || forkNames.isEmpty()) return;
        String[] headers = {"Fork", "Join", "JobClass", "FJQLen", "FJRespT", "FJTput"};
        List<String[]> rows = new ArrayList<>();
        List<Double> q = getFJQLen();
        List<Double> r = getFJRespT();
        List<Double> t = getFJTput();
        for (int i = 0; i < forkNames.size(); i++) {
            rows.add(new String[]{
                    forkNames.get(i),
                    joinNames.get(i),
                    classNames.get(i),
                    fmtValue(q.get(i), 5),
                    fmtValue(r.get(i), 5),
                    fmtValue(t.get(i), 5)});
        }
        printFormattedTable(headers, rows);
    }

    public void printTable() {
        this.print();
    }

    public void printTable(SolverOptions options) {
        this.print(options);
    }
}
