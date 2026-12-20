/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.Map;

import jline.examples.java.advanced.CDFRespTModel;
import jline.io.Ret.DistributionResult;
import jline.lang.ClosedClass;
import jline.lang.Network;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.processes.Exp;
import jline.lang.constant.SchedStrategy;
import jline.solvers.NetworkAvgTable;
import jline.solvers.SolverOptions;
import jline.solvers.fluid.SolverFluid;
import jline.solvers.ldes.SolverLDES;
import jline.solvers.wrappers.jmt.SolverJMT;
import jline.util.matrix.Matrix;

/**
 * {@code python/examples/advanced/cdfRespT/}: the response-time CDF, not the
 * mean.
 *
 * <p>Every entry reads its law off {@code getCdfRespT}, under the solver the
 * reference uses -- {@link SolverFluid} for the analytical curve and
 * {@link SolverJMT} for the simulated one. The mean and SCV are recomputed from
 * the curve exactly as the reference does,
 * {@code sum_j (F_{j+1} - F_j) t_{j+1}} and the same sum against
 * {@code t^2}, so the codebases summarize the same object the same way.
 *
 * <p>WHAT THE PARSER READS is the labelled nested list, not the readable table
 * beside it: {@code parse_cdf_statistics} keys on
 * {@code Average Response Time from CDF (<solver>):} followed by a nested list,
 * where the label NAMES THE ENGINE -- {@code (LDES)}, {@code (Fluid)} -- and an
 * unlabelled line is read as FLD. {@code (Simulation)} names no engine and
 * survives only in the three examples that still simulate with JMT, which is
 * what the parser resolves it to. EVERY station is PRINTED, a Source included,
 * because the reference loops over {@code getNumberOfStations()} and stores a
 * zero where the law is empty.
 *
 * <p>WHAT IS RECORDED IS NOT INDEXED THE SAME WAY. The scraper that wrote the
 * goldens read that printed matrix and, in {@code _store_matrix}, DROPPED every
 * all-zero row before numbering what was left from 1, skipped any individual
 * zero or NaN cell, and keyed the column by POSITION ({@code Class<j+1>}) rather
 * than by the class's own name. So on an open model the golden's
 * {@code Station1} is the first station that has a law, not the Source, and a
 * twin that records the raw station index files the Source's zeros under
 * {@code Station1} and shifts every real station one place down.
 */
public final class CdfRespTTwins {

    private static final String GROUP = "advanced/cdfRespT";

    private CdfRespTTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        reg.put("tut08_respt_cdf", new ParityExample("gettingstarted", "tut08_respt_cdf",
                new ParityExample.Body() {
                    public void run() throws Exception {
                        tut08ResptCdf();
                    }
                }));
        put(reg, "cdf_respt_closed", new ParityExample.Body() {
            public void run() throws Exception {
                cdfResptClosed();
            }
        });
        put(reg, "cdf_respt_closed_threeclasses", new ParityExample.Body() {
            public void run() throws Exception {
                cdfResptClosedThreeclasses();
            }
        });
        put(reg, "cdf_respt_distrib", new ParityExample.Body() {
            public void run() throws Exception {
                cdfResptDistrib();
            }
        });
        put(reg, "cdf_respt_open_twoclasses", new ParityExample.Body() {
            public void run() throws Exception {
                cdfResptOpenTwoclasses();
            }
        });
        put(reg, "cdf_respt_populations", new ParityExample.Body() {
            public void run() throws Exception {
                cdfResptPopulations();
            }
        });
    }

    private static void put(Map<String, ParityExample> reg, String name, ParityExample.Body body) {
        reg.put(name, new ParityExample(GROUP, name, body));
    }

    // -----------------------------------------------------------------------
    // Reading a curve
    // -----------------------------------------------------------------------

    /**
     * The Riemann-Stieltjes moments the reference reads off a CDF curve, with
     * the mass of an interval charged at its right endpoint.
     *
     * <p>Each {@code cdfData} matrix is (npoints x 2) with column 0 the
     * probability and column 1 the time, the layout {@code LineCLI}'s
     * {@code -a cdf} emitter documents.
     */
    private static double[] cdfStats(Matrix c) {
        return cdfStats(c, false);
    }

    /**
     * The same moments, with the interval's mass charged at its right endpoint
     * or at its midpoint, and the choice belongs to the LAW rather than to
     * taste.
     *
     * <p>A SIMULATED CDF jumps AT its samples, so the right endpoint is not an
     * approximation there at all: it IS the observed sample and the sum is
     * exact. A FLUID CDF is a CONTINUOUS law read off an integrator grid, where
     * the mass of an interval sits somewhere inside it -- the right endpoint is
     * then first-order and carries a bias that moves with whatever grid the
     * integrator chose, while the midpoint is second-order. On
     * cdf_respt_closed, whose exact answers are its own service laws, the
     * midpoint reads SCV 1.00032 and 0.33301 against 1 and 1/3 where the right
     * endpoint reads 1.01715 and 0.33409.
     *
     * <p>The other twins here still read their fluid curves at the right
     * endpoint: their goldens were recorded under it and re-recording them is
     * its own change.
     */
    private static double[] cdfStats(Matrix c, boolean midpoint) {
        if (c == null || c.getNumRows() < 2 || c.getNumCols() < 2) {
            return null;
        }
        double m1 = 0;
        double m2 = 0;
        for (int j = 0; j + 1 < c.getNumRows(); j++) {
            double dF = c.get(j + 1, 0) - c.get(j, 0);
            double t = midpoint ? 0.5 * (c.get(j, 1) + c.get(j + 1, 1)) : c.get(j + 1, 1);
            m1 += dF * t;
            m2 += dF * t * t;
        }
        double scv = m1 > 0 ? (m2 - m1 * m1) / (m1 * m1) : 0.0;
        return new double[]{m1, scv};
    }

    private static Matrix curve(DistributionResult rd, int i, int c) {
        if (rd == null || rd.cdfData == null || i >= rd.cdfData.size()) {
            return null;
        }
        return c < rd.cdfData.get(i).size() ? rd.cdfData.get(i).get(c) : null;
    }

    // -----------------------------------------------------------------------
    // Printing
    // -----------------------------------------------------------------------

    /** The readable per-(station, class) summary the examples print. */
    private static void printCdfStats(Network model, DistributionResult rd, String caption) {
        printCdfStats(model, rd, caption, false);
    }

    /** The same summary, reading the curve under the chosen quadrature. */
    private static void printCdfStats(Network model, DistributionResult rd, String caption,
                                      boolean midpoint) {
        System.out.println(caption);
        System.out.printf("%-16s %-14s %12s %12s %10s%n", "Station", "JobClass", "MeanFromCdf",
                "ScvFromCdf", "Points");
        for (int i = 0; i < model.getNumberOfStations(); i++) {
            // A Source has no response time of its own; the reference skips it.
            if (model.getStations().get(i).getSchedStrategy() == SchedStrategy.EXT) {
                continue;
            }
            for (int c = 0; c < model.getNumberOfClasses(); c++) {
                Matrix cv = curve(rd, i, c);
                double[] s = cdfStats(cv, midpoint);
                System.out.printf("%-16s %-14s %12s %12s %10d%n",
                        model.getStations().get(i).getName(), model.getClasses().get(c).getName(),
                        Print.g(s == null ? 0.0 : s[0], 6), Print.g(s == null ? 0.0 : s[1], 6),
                        cv == null ? 0 : cv.getNumRows());
            }
        }
    }

    /**
     * The labelled matrix the reference prints, and the ONE thing the parity
     * parser reads out of this example.
     */
    private static void printCdfMatrix(String solver, String label, Network model,
                                       DistributionResult rd, boolean scv, boolean midpoint) {
        int nstations = model.getNumberOfStations();
        int nclasses = model.getNumberOfClasses();
        double[][] values = new double[nstations][nclasses];
        for (int i = 0; i < nstations; i++) {
            for (int c = 0; c < nclasses; c++) {
                double[] st = cdfStats(curve(rd, i, c), midpoint);
                values[i][c] = st == null ? 0.0 : (scv ? st[1] : st[0]);
            }
        }

        // THE STATION NUMBER IS POSITIONAL AFTER THE ALL-ZERO ROWS ARE DROPPED,
        // which is what the scraper that wrote the goldens did to the printed
        // matrix: a Source carries no response time of its own, so its row is
        // zeros and the golden's Station1 is the first station that HAS a law.
        // Numbering from the raw station index instead shifts every station by
        // one on any open model and files the Source's zeros under Station1.
        int row = 0;
        for (int i = 0; i < nstations; i++) {
            if (!hasSomeValue(values[i])) {
                continue;
            }
            row++;
            for (int c = 0; c < nclasses; c++) {
                // A zero or NaN cell is a class the station does not serve; the
                // scraper skipped it, so the golden holds no such key.
                if (isBlank(values[i][c])) {
                    continue;
                }
                // The golden files each cell as Station<n>_AvgRespT /
                // Station<n>_SCV against the class's POSITION, not its name; no
                // result table carries these.
                jline.io.LineResultRecorder.scalar(solver,
                        "Station" + row + (scv ? "_SCV" : "_AvgRespT"),
                        "Class" + (c + 1), values[i][c]);
            }
        }

        // The printed matrix keeps EVERY station, the Source included, because
        // that is the object the reference prints and the scraper reads.
        StringBuilder s = new StringBuilder();
        s.append(System.lineSeparator()).append(label).append(":").append(System.lineSeparator());
        s.append("[");
        for (int i = 0; i < nstations; i++) {
            if (i > 0) {
                s.append(", ");
            }
            s.append("[");
            for (int c = 0; c < nclasses; c++) {
                if (c > 0) {
                    s.append(", ");
                }
                s.append(Print.g(values[i][c], 10));
            }
            s.append("]");
        }
        s.append("]").append(System.lineSeparator());
        System.out.println(s.toString());
    }

    /** Whether a cell is one the scraper would have skipped. */
    private static boolean isBlank(double v) {
        return Double.isNaN(v) || Math.abs(v) < 1e-10;
    }

    /** Whether a station's row carries any value at all. */
    private static boolean hasSomeValue(double[] rowValues) {
        for (int c = 0; c < rowValues.length; c++) {
            if (!isBlank(rowValues[c])) {
                return true;
            }
        }
        return false;
    }

    /** Both statistics of one law, under the reference's two labels. */
    private static void printCdfPair(String solver, Network model, DistributionResult rd,
                                     String suffix) {
        printCdfPair(solver, model, rd, suffix, false);
    }

    /** The same pair, reading the curve under the chosen quadrature. */
    private static void printCdfPair(String solver, Network model, DistributionResult rd,
                                     String suffix, boolean midpoint) {
        printCdfMatrix(solver, "Average Response Time from CDF" + suffix, model, rd, false,
                midpoint);
        printCdfMatrix(solver, "Squared Coefficient of Variation from CDF" + suffix, model, rd,
                true, midpoint);
    }

    /** {@code label: [v1, v2, ...]}, the shape the reference prints a vector in. */
    private static void printVector(String label, double[] v) {
        StringBuilder s = new StringBuilder(label);
        s.append(" = [");
        for (int i = 0; i < v.length; i++) {
            if (i > 0) {
                s.append(", ");
            }
            s.append(Print.g(v[i], 6));
        }
        System.out.println(s.append("]").toString());
    }

    /** The per-station mean response time of an AvgTable, class-summed. */
    private static double[] resptColumn(Network model, NetworkAvgTable t) {
        int M = model.getNumberOfStations();
        double[] out = new double[M];
        java.util.List<Double> respt = t.getRespT();
        java.util.List<String> stations = t.getStationNames();
        for (int r = 0; r < respt.size(); r++) {
            for (int i = 0; i < M; i++) {
                if (model.getStations().get(i).getName().equals(stations.get(r))) {
                    out[i] += respt.get(r);
                }
            }
        }
        return out;
    }

    private static SolverOptions jmtOptions(int seed, int samples) {
        SolverOptions o = SolverJMT.defaultOptions();
        o.seed = seed;
        o.samples = samples;
        return o;
    }

    private static SolverOptions ldesOptions(int seed, int samples) {
        SolverOptions o = SolverLDES.defaultOptions();
        o.seed = seed;
        o.samples = samples;
        return o;
    }

    // -----------------------------------------------------------------------
    // The five examples
    // -----------------------------------------------------------------------

    /**
     * {@code tut08_respt_cdf.py}: one closed ring, its response-time CDF two ways.
     *
     * <p>The golden holds the SIMULATED means and SCVs derived from the CDF; the
     * fluid curve beside them is what the reference plots against.
     */
    public static void tut08ResptCdf() throws Exception {
        Network model = new Network("Model");
        Delay delay = new Delay(model, "Delay");
        Queue queue = new Queue(model, "Queue1", SchedStrategy.PS);
        ClosedClass jobclass = new ClosedClass(model, "Class1", 5, delay, 0);
        delay.setService(jobclass, new Exp(1.0));
        queue.setService(jobclass, new Exp(0.5));
        model.link(Network.serialRouting(delay, queue));

        Print.section("FLD");
        DistributionResult fld = new SolverFluid(model).getCdfRespT();
        printCdfStats(model, fld, "Response-time CDF (Fluid):");

        Print.section("LDES");
        DistributionResult sim = new SolverLDES(model, ldesOptions(23000, 10000)).getCdfRespT();
        printCdfStats(model, sim, "Response-time CDF (LDES):");

        printCdfPair("FLD", model, fld, " (Fluid)");
        printCdfPair("LDES", model, sim, " (LDES)");
    }

    public static void cdfResptClosed() throws Exception {
        Print.note("=== CDF Response Time - Closed Network ===");
        Network model = CDFRespTModel.cdf_respt_closed();

        Print.note("Computing CDF with JMT simulation...");
        Print.section("JMT");
        DistributionResult sim = new SolverJMT(model, jmtOptions(23000, 10000)).getCdfRespT();
        printCdfStats(model, sim, "Response-time CDF (Simulation):");

        Print.note("Computing CDF with Fluid solver...");
        Print.section("FLD");
        DistributionResult fld = new SolverFluid(model).getCdfRespT();
        printCdfStats(model, fld, "Response-time CDF (Fluid):", true);

        printCdfPair("JMT", model, sim, " (Simulation)");
        printCdfPair("FLD", model, fld, " (Fluid)", true);

        Print.note("");
        Print.note("Since there is a single job, mean and squared coefficient of variation");
        Print.note("of response times are close, up to fluid approximation precision, to those");
        Print.note("of the service time distribution.");
    }

    public static void cdfResptClosedThreeclasses() throws Exception {
        Print.note("=== CDF Response Time - Closed Network with Three Classes ===");
        Network model = CDFRespTModel.cdf_respt_closed_threeclasses();

        Print.note("Computing with Fluid solver (state-dependent method)...");
        SolverOptions o = SolverFluid.defaultOptions();
        o.method = "statedep";
        o.iter_max = 100;

        Print.section("FLD");
        SolverFluid fluid = new SolverFluid(model, o);
        printVector("Average Response Time", resptColumn(model, fluid.getAvgTable()));
        DistributionResult rd = fluid.getCdfRespT();
        printCdfStats(model, rd, "Response-time CDF (Fluid):");
        // The reference labels neither block here, and an unlabelled one is FLD.
        printCdfPair("FLD", model, rd, "");

        Print.note("");
        Print.note("Note: This example demonstrates class-switching behavior:");
        Print.note("  - Class 1 jobs switch to Class 2 at the queue");
        Print.note("  - Class 2 jobs switch back to Class 1 at the delay");
        Print.note("  - Class 3 jobs follow a simple circular route without switching");
    }

    public static void cdfResptDistrib() throws Exception {
        Print.note("=== CDF Response Time - Different Service Distributions ===");
        Network model = CDFRespTModel.cdf_respt_distrib();

        Print.note("Computing CDF with Fluid solver (steady-state)...");
        Print.section("FLD");
        DistributionResult fld = new SolverFluid(model).getCdfRespT();
        printCdfStats(model, fld, "Response-time CDF (Fluid):");

        Print.section("JMT");
        DistributionResult sim = new SolverJMT(model, jmtOptions(23000, 100000)).getCdfRespT();
        printCdfStats(model, sim, "Response-time CDF (Simulation):");

        printCdfPair("FLD", model, fld, " (Fluid)");
        printCdfPair("JMT", model, sim, " (Simulation)");

        Print.note("");
        Print.note("Note: Class 1 uses Exponential service distributions.");
        Print.note("      Class 2 uses Erlang (delay) and HyperExponential (queue) distributions.");
        Print.note("      This shows how different service distributions affect response time CDFs.");
    }

    public static void cdfResptOpenTwoclasses() throws Exception {
        Print.note("=== CDF Response Time - Open Network with Two Classes ===");
        Network model = CDFRespTModel.cdf_respt_open_twoclasses();

        Print.note("Computing CDF with Fluid solver...");
        SolverOptions o = SolverFluid.defaultOptions();
        o.iter_max = 300;
        Print.section("FLD");
        DistributionResult fld = new SolverFluid(model, o).getCdfRespT();
        printCdfStats(model, fld, "Response-time CDF (Fluid):");

        Print.section("JMT");
        DistributionResult sim = new SolverJMT(model, jmtOptions(23000, 10000)).getCdfRespT();
        printCdfStats(model, sim, "Response-time CDF (Simulation):");

        printCdfPair("FLD", model, fld, " (Fluid)");
        printCdfPair("JMT", model, sim, " (Simulation)");

        Print.note("");
        Print.note("Note: Response time tail distributions are available in the curves above");
        Print.note("      for detailed analysis and plotting.");
    }

    /**
     * {@code cdf_respt_populations.py}: the same ring at three populations.
     *
     * <p>The ONE line the parity parser reads here is
     * {@code FLD getAvgRespT N=<k>: v1 v2 ...} ({@code parser.parse_direct_respt}),
     * the per-station fluid mean response time. The example's own CDF-derived
     * means are a grid-dependent right-endpoint quadrature and are NOT
     * comparable across codebases, which is why only the direct means are
     * goldened.
     */
    public static void cdfResptPopulations() throws Exception {
        Print.note("=== CDF Response Time - Varying Population Sizes ===");
        int[] njobs = new int[]{1, 4, 8};
        for (int k = 0; k < njobs.length; k++) {
            System.out.printf("%n--- Population N = %d jobs ---%n", njobs[k]);
            Network model = njobs[k] == 1 ? CDFRespTModel.cdf_respt_populationsN1()
                    : (njobs[k] == 4 ? CDFRespTModel.cdf_respt_populationsN4()
                                     : CDFRespTModel.cdf_respt_populationsN8());
            SolverOptions o = SolverFluid.defaultOptions();
            o.iter_max = 100;
            Print.section("FLD");
            SolverFluid fluid = new SolverFluid(model, o);
            double[] respt = resptColumn(model, fluid.getAvgTable());
            printVector("Average Response Time", respt);
            StringBuilder line = new StringBuilder();
            line.append("FLD getAvgRespT N=").append(njobs[k]).append(":");
            double all = 0.0;
            for (int i = 0; i < respt.length; i++) {
                line.append(String.format(" %.6f", respt[i]));
                all += respt[i];
                // The golden files these under RespT, one row per station plus the
                // cycle time and the queueing part of it.
                jline.io.LineResultRecorder.scalar("FLD", "Station" + (i + 1),
                        "N" + njobs[k], "RespT", respt[i]);
            }
            jline.io.LineResultRecorder.scalar("FLD", "AllStations", "N" + njobs[k], "RespT", all);
            // Station 1 is the think time; the rest is what the jobs queue for.
            jline.io.LineResultRecorder.scalar("FLD", "Queues", "N" + njobs[k], "RespT",
                    all - (respt.length > 0 ? respt[0] : 0.0));
            System.out.println(line.toString());
            printCdfStats(model, fluid.getCdfRespT(), "Response-time CDF (Fluid):");
        }

        Print.note("");
        Print.note("=== Summary ===");
        Print.note("As population increases, response times increase due to queueing effects.");
        Print.note("The CDF shifts to the right, showing higher probability of longer response times.");
    }
}
