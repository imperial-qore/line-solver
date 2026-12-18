/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers;

import jline.lang.JobClass;
import jline.GlobalConstants;
import jline.VerboseLevel;
import jline.lang.nodes.Station;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

/**
 * Table for displaying network performance metrics organized by station and job class.
 * <p>
 * Provides a structured way to access and display steady-state performance
 * metrics including queue lengths, utilizations, response times, throughputs, and
 * arrival rates. The table is organized with rows representing station-class pairs
 * and columns representing different performance metrics.
 *
 * @see AvgTable
 * @see SolverResult
 */
public class NetworkAvgTable extends AvgTable {
    public jline.util.matrix.Matrix truncationCutoff;
    public double boundaryMass;
    /**
     * Names of job classes in the network
     */
    List<String> classNames;

    /**
     * Names of stations in the network
     */
    List<String> stationNames;

    /**
     * Number of decimal digits to display
     */
    int nDigits = 5;

    /**
     * Metric this table is a per-metric view of ("QLen", "Util", "RespT" or
     * "Tput"), or null for the full table. A view keeps every column and row of
     * the table it was cut from and only prints Station, JobClass and that metric.
     */
    String metricColumn;

    /**
     * Creates a new NetworkAvgTable with the specified performance metric values.
     *
     * @param Qval     list of queue length values
     * @param Uval     list of utilization values
     * @param Rval     list of response time values
     * @param Residval list of residence time values
     * @param ArvRval  list of arrival rate values
     * @param Tval     list of throughput values
     */
    public NetworkAvgTable(List<Double> Qval, List<Double> Uval, List<Double> Rval, List<Double> Residval, List<Double> ArvRval, List<Double> Tval) {
        super(new ArrayList<>(Arrays.asList(Qval, Uval, Rval, Residval, ArvRval, Tval)));
    }

    /**
     * Creates a new NetworkAvgTable with all performance metric values including tardiness.
     *
     * @param Qval     list of queue length values
     * @param Uval     list of utilization values
     * @param Rval     list of response time values
     * @param Residval list of residence time values
     * @param ArvRval  list of arrival rate values
     * @param Tval     list of throughput values
     * @param Tardval  list of tardiness values
     * @param SysTardval list of system tardiness values
     */
    public NetworkAvgTable(List<Double> Qval, List<Double> Uval, List<Double> Rval, List<Double> Residval, List<Double> ArvRval, List<Double> Tval, List<Double> Tardval, List<Double> SysTardval) {
        super(new ArrayList<>(Arrays.asList(Qval, Uval, Rval, Residval, ArvRval, Tval, Tardval, SysTardval)));
    }

    /**
     * Extracts rows from the table matching the specified name (station or class).
     *
     * @param T       the table to extract from
     * @param anyname name of station or class to match
     * @return filtered table containing matching rows
     */
    public static AvgTable tget(NetworkAvgTable T, String anyname) {
        return T.tget(anyname);
    }

    /**
     * The message for a tget name that matches no station and no class.
     *
     * <p>A name that matches nothing is a typo, not an empty result, and the
     * two have to be told apart: a filter returning no rows would print a
     * bare header and say nothing, so {@code tget("Qeuue")} would look exactly like
     * a station that legitimately had no rows. Listing what IS there turns the
     * mistake into a one-line fix.</p>
     *
     * @param name the name that matched nothing
     * @return the exception message, naming the stations and classes available
     */
    private String unknownName(String name) {
        List<String> stations = new ArrayList<String>();
        List<String> classes = new ArrayList<String>();
        for (int i = 0; i < this.stationNames.size(); i++) {
            if (!stations.contains(this.stationNames.get(i))) {
                stations.add(this.stationNames.get(i));
            }
        }
        for (int i = 0; i < this.classNames.size(); i++) {
            if (!classes.contains(this.classNames.get(i))) {
                classes.add(this.classNames.get(i));
            }
        }
        return "no station or class named '" + name + "' in this table. Stations: "
                + stations + ". Classes: " + classes + ".";
    }

    /**
     * Extracts rows from the table matching both station and class names.
     *
     * @param T           the table to extract from
     * @param stationname name of the station to match
     * @param classname   name of the job class to match
     * @return filtered table containing matching rows
     */
    public static AvgTable tget(NetworkAvgTable T, String stationname, String classname) {
        return T.tget(stationname, classname);
    }

    /**
     * Returns the values from the specified column.
     *
     * @param col column index (0=QLen, 1=Util, 2=RespT, 3=ResidT, 4=ArvR, 5=Tput)
     * @return list of values from the column
     */
    public List<Double> get(int col) {
        return this.T.getColumn(col).toList1D();
    }

    public List<Double> getArvR() {
        return this.get(4);
    }

    /**
     * Returns the list of job class names.
     *
     * @return list of class names
     */
    public java.util.List<String> getClassNames() {
        return classNames;
    }

    /**
     * Sets the list of job class names.
     *
     * @param classNames list of class names to set
     */
    public void setClassNames(java.util.List<String> classNames) {
        this.classNames = classNames;
    }

    /**
     * Returns the queue length values from the table.
     *
     * @return list of queue length values
     */
    public List<Double> getQLen() {
        return this.get(0);
    }

    /**
     * Returns the residence time values from the table.
     *
     * @return list of residence time values
     */
    public List<Double> getResidT() {
        return this.get(3);
    }

    /**
     * Returns the response time values from the table.
     *
     * @return list of response time values
     */
    public List<Double> getRespT() {
        return this.get(2);
    }

    /**
     * Returns the list of station names.
     *
     * @return list of station names
     */
    public java.util.List<String> getStationNames() {
        return stationNames;
    }

    /**
     * Sets the list of station names.
     *
     * @param stationNames list of station names to set
     */
    public void setStationNames(java.util.List<String> stationNames) {
        this.stationNames = stationNames;
    }

    public List<Double> getTput() {
        return this.get(5);
    }

    /**
     * Returns the tardiness values from the table if available.
     *
     * @return list of tardiness values, or empty list if not available
     */
    public List<Double> getTard() {
        if (this.T.getNumCols() > 6) {
            return this.get(6);
        }
        return new ArrayList<>();
    }

    /**
     * Returns the system tardiness values from the table if available.
     *
     * @return list of system tardiness values, or empty list if not available
     */
    public List<Double> getSysTard() {
        if (this.T.getNumCols() > 7) {
            return this.get(7);
        }
        return new ArrayList<>();
    }

    //    List<Double> getArvR() {
//        return this.T.get(5);
//    }

    /**
     * Returns the utilization values from the table.
     *
     * @return list of utilization values
     */
    public List<Double> getUtil() {
        return this.get(1);
    }

    public void print() {
        this.print(this.options);
    }

    /**
     * The per-metric view of this table that getAvgQLenTable, getAvgUtilTable,
     * getAvgRespTTable and getAvgTputTable return: same rows, printed as
     * Station, JobClass and the named metric, as MATLAB's QT/UT/RT/TT tables.
     *
     * @param metric one of "QLen", "Util", "RespT", "Tput"
     * @return a view sharing this table's data
     */
    public NetworkAvgTable metricView(String metric) {
        if (metricIndex(metric) < 0) {
            throw new IllegalArgumentException("Unknown metric '" + metric + "'; expected QLen, Util, RespT or Tput.");
        }
        NetworkAvgTable view = new NetworkAvgTable(this.T);
        view.stationNames = this.stationNames;
        view.classNames = this.classNames;
        view.options = this.options;
        view.nDigits = this.nDigits;
        view.metricColumn = metric;
        return view;
    }

    private NetworkAvgTable(jline.util.matrix.Matrix data) {
        super(data);
    }

    /**
     * The metric this table is a per-metric view of, or null for the full table.
     *
     * @return the metric name or null
     */
    public String getMetric() {
        return metricColumn;
    }

    /**
     * The values of the metric of a per-metric view, one per row.
     *
     * @return the metric column
     * @throws IllegalStateException on a full table, which has no single metric
     */
    public List<Double> getValues() {
        if (metricColumn == null) {
            throw new IllegalStateException("getValues() is defined on a per-metric table only.");
        }
        return this.get(metricIndex(metricColumn));
    }

    private static int metricIndex(String metric) {
        if ("QLen".equals(metric)) return 0;
        if ("Util".equals(metric)) return 1;
        if ("RespT".equals(metric)) return 2;
        if ("Tput".equals(metric)) return 5;
        return -1;
    }

    public void print(SolverOptions options) {
        if (options.verbose != VerboseLevel.SILENT && metricColumn != null) {
            int col = metricIndex(metricColumn);
            List<String[]> rows = new ArrayList<>();
            for (int i = 0; i < stationNames.size(); i++) {
                if (isShownRow(i)) {
                    rows.add(new String[]{stationNames.get(i), classNames.get(i), fmtValue(get(col).get(i), nDigits)});
                }
            }
            printFormattedTable(new String[]{"Station", "JobClass", metricColumn}, rows);
        } else if (options.verbose != VerboseLevel.SILENT) {
            String[] headers = {"Station", "JobClass", "QLen", "Util", "RespT", "ResidT", "ArvR", "Tput"};
            List<String[]> rows = new ArrayList<>();
            for (int i = 0; i < stationNames.size(); i++) {
                if (getQLen().get(i) > GlobalConstants.Zero ||
                        getUtil().get(i) > GlobalConstants.Zero ||
                        getRespT().get(i) > GlobalConstants.Zero ||
                        getResidT().get(i) > GlobalConstants.Zero ||
                        getArvR().get(i) > GlobalConstants.Zero ||
                        getTput().get(i) > GlobalConstants.Zero) {
                    rows.add(new String[]{
                            stationNames.get(i),
                            classNames.get(i),
                            fmtValue(getQLen().get(i), nDigits),
                            fmtValue(getUtil().get(i), nDigits),
                            fmtValue(getRespT().get(i), nDigits),
                            fmtValue(getResidT().get(i), nDigits),
                            fmtValue(getArvR().get(i), nDigits),
                            fmtValue(getTput().get(i), nDigits)});
                }
            }
            printFormattedTable(headers, rows);
        }
    }

    private boolean isShownRow(int i) {
        return getQLen().get(i) > GlobalConstants.Zero || getUtil().get(i) > GlobalConstants.Zero
                || getRespT().get(i) > GlobalConstants.Zero || getResidT().get(i) > GlobalConstants.Zero
                || getArvR().get(i) > GlobalConstants.Zero || getTput().get(i) > GlobalConstants.Zero;
    }

    public void printTable() {
        this.print();
    }

    public void printTable(SolverOptions options) {
        this.print(options);
    }

    /**
     * Sets the number of decimal digits to display in formatted output.
     *
     * @param nd number of decimal digits
     */
    public void setNumberOfDigits(int nd) {
        this.nDigits = nd;
    }

    /**
     * Sets the solver options for this table.
     *
     * @param options solver options to associate with this table
     */
    public void setOptions(SolverOptions options) {
        this.options = options;
    }

    /**
     * The single row for the given station and class objects.
     *
     * @param station  the station whose row is wanted
     * @param jobclass the job class whose row is wanted
     * @return the row for that pair
     * @throws IllegalArgumentException if the table has no row for them
     */
    public NetworkAvgTable tget(Station station, JobClass jobclass) {
        return this.tget(station.getName(), jobclass.getName());
    }

//    public AvgTable tget(String metricname, Station station, JobClass jobclass) {
//        return this.tget(metricname, (String) station.getName(), (String) jobclass.getName());
//    }
//
//    public AvgTable tget(String metricname, String stationname, String classname) {
//        int rowIdx = this.stationNames.indexOf(stationname);
//        int colIdx = this.classNames.indexOf(classname);
//        if (rowIdx < 0 || colIdx < 0) {
//            NetworkAvgTable filteredAvgTable = new NetworkAvgTable(new ArrayList<>(), new ArrayList<>(), new ArrayList<>(), new ArrayList<>(), new ArrayList<>(), new ArrayList<>());
//            filteredAvgTable.setOptions(this.options);
//            filteredAvgTable.setStationNames(new ArrayList<String>());
//            filteredAvgTable.setClassNames(new ArrayList<String>());
//            return filteredAvgTable;
//        }
//        int indexToKeep = rowIdx * this.classNames.size() + colIdx - 1;
//        List<Double> MetricVal;
//        AvgTable filteredAvgTable = null;
//        switch (metricname) {
//            case "QLen":
//                MetricVal = this.getQLen();
//                if (indexToKeep > 0) {
//                    MetricVal.subList(0, indexToKeep).clear();
//                }
//                if (indexToKeep < MetricVal.size()) {
//                    MetricVal.subList(1, MetricVal.size()).clear();
//                }
//                filteredAvgTable = new NetworkAvgQLenTable(MetricVal);
//                filteredAvgTable.setOptions(this.options);
//                ((NetworkAvgQLenTable) filteredAvgTable).setStationNames(Collections.singletonList(this.stationNames.get(rowIdx)));
//                ((NetworkAvgQLenTable) filteredAvgTable).setClassNames(Collections.singletonList(this.classNames.get(colIdx)));
//                break;
//            case "Util":
//                MetricVal = this.getUtil();
//                if (indexToKeep > 0) {
//                    MetricVal.subList(0, indexToKeep).clear();
//                }
//                if (indexToKeep < MetricVal.size()) {
//                    MetricVal.subList(1, MetricVal.size()).clear();
//                }
//                filteredAvgTable = new NetworkAvgUtilTable(MetricVal);
//                filteredAvgTable.setOptions(this.options);
//                ((NetworkAvgUtilTable) filteredAvgTable).setStationNames(Collections.singletonList(this.stationNames.get(rowIdx)));
//                ((NetworkAvgUtilTable) filteredAvgTable).setClassNames(Collections.singletonList(this.classNames.get(colIdx)));
//                break;
//            case "RespT":
//                MetricVal = this.getRespT();
//                if (indexToKeep > 0) {
//                    MetricVal.subList(0, indexToKeep).clear();
//                }
//                if (indexToKeep < MetricVal.size()) {
//                    MetricVal.subList(1, MetricVal.size()).clear();
//                }
//                filteredAvgTable = new NetworkAvgRespTTable(MetricVal);
//                filteredAvgTable.setOptions(this.options);
//                ((NetworkAvgRespTTable) filteredAvgTable).setStationNames(Collections.singletonList(this.stationNames.get(rowIdx)));
//                ((NetworkAvgRespTTable) filteredAvgTable).setClassNames(Collections.singletonList(this.classNames.get(colIdx)));
//                break;
//            case "ResidT":
//                MetricVal = this.getResidT();
//                if (indexToKeep > 0) {
//                    MetricVal.subList(0, indexToKeep).clear();
//                }
//                if (indexToKeep < MetricVal.size()) {
//                    MetricVal.subList(1, MetricVal.size()).clear();
//                }
//                filteredAvgTable = new NetworkAvgResidTTable(MetricVal);
//                filteredAvgTable.setOptions(this.options);
//                ((NetworkAvgResidTTable) filteredAvgTable).setStationNames(Collections.singletonList(this.stationNames.get(rowIdx)));
//                ((NetworkAvgResidTTable) filteredAvgTable).setClassNames(Collections.singletonList(this.classNames.get(colIdx)));
//                break;
//            case "ArvR":
//                MetricVal = this.getArvR();
//                if (indexToKeep > 0) {
//                    MetricVal.subList(0, indexToKeep).clear();
//                }
//                if (indexToKeep < MetricVal.size()) {
//                    MetricVal.subList(1, MetricVal.size()).clear();
//                }
//                filteredAvgTable = new NetworkAvgArvRTable(MetricVal);
//                filteredAvgTable.setOptions(this.options);
//                ((NetworkAvgArvRTable) filteredAvgTable).setStationNames(Collections.singletonList(this.stationNames.get(rowIdx)));
//                ((NetworkAvgArvRTable) filteredAvgTable).setClassNames(Collections.singletonList(this.classNames.get(colIdx)));
//                break;
//            case "Tput":
//                MetricVal = this.getTput();
//                if (indexToKeep > 0) {
//                    MetricVal.subList(0, indexToKeep).clear();
//                }
//                if (indexToKeep < MetricVal.size()) {
//                    MetricVal.subList(1, MetricVal.size()).clear();
//                }
//                filteredAvgTable = new NetworkAvgTputTable(MetricVal);
//                filteredAvgTable.setOptions(this.options);
//                ((NetworkAvgTputTable) filteredAvgTable).setStationNames(Collections.singletonList(this.stationNames.get(rowIdx)));
//                ((NetworkAvgTputTable) filteredAvgTable).setClassNames(Collections.singletonList(this.classNames.get(colIdx)));
//                break;
//        }
//        return filteredAvgTable;
//    }

    /**
     * Every row naming the given station or class.
     *
     * @param anyname a station name or a job-class name
     * @return the rows that mention it
     * @throws IllegalArgumentException if the table has no such station or class
     */
    public NetworkAvgTable tget(String anyname) {
        int rowIdx = this.stationNames.indexOf(anyname);
        int colIdx = this.classNames.indexOf(anyname);
        if (rowIdx < 0 && colIdx < 0) {
            throw new IllegalArgumentException(unknownName(anyname));
        }

        List<Integer> indexToKeep = new ArrayList<>();
        List<String> stationNamesFilt = new ArrayList<>();
        List<String> classNamesFilt = new ArrayList<>();
        for (int i = 0; i < this.stationNames.size(); i++) {
            if (this.stationNames.get(i).compareTo(anyname) == 0 || this.classNames.get(i).compareTo(anyname) == 0) {
                stationNamesFilt.add(this.stationNames.get(i));
                classNamesFilt.add(this.classNames.get(i));
                indexToKeep.add(i);
            }
        }

        List<Double> Qval = this.getQLen();
        List<Double> QvalFilt = new ArrayList<>();
        for (Integer index : indexToKeep) {
            if (index >= 0 && index < Qval.size()) {
                QvalFilt.add(Qval.get(index));
            }
        }
        List<Double> Uval = this.getUtil();
        List<Double> UvalFilt = new ArrayList<>();
        for (Integer index : indexToKeep) {
            if (index >= 0 && index < Uval.size()) {
                UvalFilt.add(Uval.get(index));
            }
        }
        List<Double> Rval = this.getRespT();
        List<Double> RvalFilt = new ArrayList<>();
        for (Integer index : indexToKeep) {
            if (index >= 0 && index < Rval.size()) {
                RvalFilt.add(Rval.get(index));
            }
        }
        List<Double> Wval = this.getResidT();
        List<Double> WvalFilt = new ArrayList<>();
        for (Integer index : indexToKeep) {
            if (index >= 0 && index < Wval.size()) {
                WvalFilt.add(Wval.get(index));
            }
        }
        List<Double> Aval = this.getArvR();
        List<Double> AvalFilt = new ArrayList<>();
        for (Integer index : indexToKeep) {
            if (index >= 0 && index < Aval.size()) {
                AvalFilt.add(Aval.get(index));
            }
        }
        List<Double> Tval = this.getTput();
        List<Double> TvalFilt = new ArrayList<>();
        for (Integer index : indexToKeep) {
            if (index >= 0 && index < Tval.size()) {
                TvalFilt.add(Tval.get(index));
            }
        }
        NetworkAvgTable filteredAvgTable = new NetworkAvgTable(QvalFilt, UvalFilt, RvalFilt, WvalFilt, AvalFilt, TvalFilt);
        filteredAvgTable.setOptions(this.options);
        filteredAvgTable.setStationNames(stationNamesFilt);
        filteredAvgTable.setClassNames(classNamesFilt);
        return filteredAvgTable;
    }

    /**
     * The single row for the given (station, class) pair.
     *
     * @param stationname the station name
     * @param classname   the job-class name
     * @return the row for that pair
     * @throws IllegalArgumentException if either name is not in the table
     */
    public NetworkAvgTable tget(String stationname, String classname) {
        int rowIdx = this.stationNames.indexOf(stationname);
        int colIdx = this.classNames.indexOf(classname);
        if (rowIdx < 0) {
            throw new IllegalArgumentException(unknownName(stationname));
        }
        if (colIdx < 0) {
            throw new IllegalArgumentException(unknownName(classname));
        }
        int indexToKeep = 0;
        for (int i = 0; i < this.stationNames.size(); i++) {
            if (this.stationNames.get(i).compareTo(stationname) == 0 && this.classNames.get(i).compareTo(classname) == 0) {
                indexToKeep = i;
                break;
            }
        }
        List<Double> Qval = this.getQLen();
        if (indexToKeep > 0) {
            Qval.subList(0, indexToKeep).clear();
        }
        if (indexToKeep < Qval.size()) {
            Qval.subList(1, Qval.size()).clear();
        }
        List<Double> Uval = this.getUtil();
        if (indexToKeep > 0) {
            Uval.subList(0, indexToKeep).clear();
        }
        if (indexToKeep < Uval.size()) {
            Uval.subList(1, Uval.size()).clear();
        }
        List<Double> Rval = this.getRespT();
        if (indexToKeep > 0) {
            Rval.subList(0, indexToKeep).clear();
        }
        if (indexToKeep < Rval.size()) {
            Rval.subList(1, Rval.size()).clear();
        }
        List<Double> Residval = this.getResidT();
        if (indexToKeep > 0) {
            Residval.subList(0, indexToKeep).clear();
        }
        if (indexToKeep < Residval.size()) {
            Residval.subList(1, Residval.size()).clear();
        }
        List<Double> ArvRval = this.getArvR();
        if (indexToKeep > 0) {
            ArvRval.subList(0, indexToKeep).clear();
        }
        if (indexToKeep < ArvRval.size()) {
            ArvRval.subList(1, ArvRval.size()).clear();
        }
        List<Double> Tval = this.getTput();
        if (indexToKeep > 0) {
            Tval.subList(0, indexToKeep).clear();
        }
        if (indexToKeep < Tval.size()) {
            Tval.subList(1, Tval.size()).clear();
        }
        NetworkAvgTable filteredAvgTable = new NetworkAvgTable(Qval, Uval, Rval, Residval, ArvRval, Tval);
        filteredAvgTable.setOptions(this.options);
        filteredAvgTable.setStationNames(Collections.singletonList(this.stationNames.get(rowIdx)));
        filteredAvgTable.setClassNames(Collections.singletonList(this.classNames.get(colIdx)));
        return filteredAvgTable;
    }

//    public static AvgTable tget(NetworkAvgTable T, String metricname, String stationname, String classname) {
//        return T.tget(metricname, stationname, classname);
//    }
//
//    public static AvgTable tget(NetworkAvgTable T, String metricname, Station station, JobClass jobclass) {
//        return T.tget(metricname, station, jobclass);
//    }
}
