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
 * Table of the per-link measures of a loss network solved by SolverNC, one row
 * per link and job class that uses it: Capacity, Demand, Occupancy,
 * LinkBlocking and RouteLoss, labelled by the Link and JobClass columns.
 *
 * <p>Each constraint row of the region admission rule A n &lt;= C is a link,
 * named GlobalMaxJobs, GlobalMaxMemory, ClassMaxJobs:&lt;class&gt; or
 * Constraint&lt;k&gt;. Port of MATLAB getAvgLinkTable.m.</p>
 */
public class NetworkAvgLinkTable extends AvgTable {
    List<String> linkNames;
    List<String> classNames;

    public NetworkAvgLinkTable(List<Double> Capacity, List<Double> Demand, List<Double> Occupancy,
                               List<Double> LinkBlocking, List<Double> RouteLoss) {
        super(new ArrayList<>(Arrays.asList(Capacity, Demand, Occupancy, LinkBlocking, RouteLoss)));
    }

    public List<Double> get(int col) {
        return this.T.getColumn(col).toList1D();
    }

    /** Number of (link, class) rows. */
    public int getNumRows() {
        return linkNames == null ? 0 : linkNames.size();
    }

    public List<Double> getCapacity() {
        return getNumRows() == 0 ? new ArrayList<Double>() : get(0);
    }

    public List<Double> getDemand() {
        return getNumRows() == 0 ? new ArrayList<Double>() : get(1);
    }

    public List<Double> getOccupancy() {
        return getNumRows() == 0 ? new ArrayList<Double>() : get(2);
    }

    public List<Double> getLinkBlocking() {
        return getNumRows() == 0 ? new ArrayList<Double>() : get(3);
    }

    public List<Double> getRouteLoss() {
        return getNumRows() == 0 ? new ArrayList<Double>() : get(4);
    }

    public List<String> getLinkNames() {
        return linkNames;
    }

    public void setLinkNames(List<String> linkNames) {
        this.linkNames = linkNames;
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
        if (linkNames == null || linkNames.isEmpty()) return;
        String[] headers = {"Link", "JobClass", "Capacity", "Demand", "Occupancy", "LinkBlocking", "RouteLoss"};
        List<String[]> rows = new ArrayList<>();
        List<Double> cap = getCapacity();
        List<Double> dem = getDemand();
        List<Double> occ = getOccupancy();
        List<Double> blk = getLinkBlocking();
        List<Double> los = getRouteLoss();
        for (int i = 0; i < linkNames.size(); i++) {
            rows.add(new String[]{
                    linkNames.get(i),
                    classNames.get(i),
                    fmtValue(cap.get(i), 5),
                    fmtValue(dem.get(i), 5),
                    fmtValue(occ.get(i), 5),
                    fmtValue(blk.get(i), 5),
                    fmtValue(los.get(i), 5)});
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
