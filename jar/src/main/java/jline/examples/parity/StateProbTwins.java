/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.List;
import java.util.Map;

import jline.examples.java.advanced.StateProbabilitiesModel;
import jline.io.Ret.ProbabilityResult;
import jline.lang.Network;
import jline.lang.nodes.Station;
import jline.solvers.SolverOptions;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.nc.SolverNC;
import jline.solvers.ssa.SolverSSA;
import jline.solvers.wrappers.jmt.SolverJMT;
import jline.util.matrix.Matrix;

/**
 * {@code python/examples/advanced/stateProbabilities/}: the four
 * state-probability queries, {@code getProbAggr}, {@code getProb},
 * {@code getProbSysAggr} and {@code getProbSys}.
 *
 * <p>WHAT A {@code station.setState(n)} MEANS HERE. The reference scripts set a
 * state on the model and then ask a solver for its probability, and the JAR
 * carries that state on the {@code StatefulNode} itself, so the twin does
 * exactly what the reference does: write the per-class counts onto the stations
 * the reference writes them onto, then query. A station the reference leaves at
 * {@code -1} is IGNORED by the query it feeds ({@code getProbAggr} reads one
 * station's row, {@code getProbSysAggr} reads them all) and is left at the
 * model's own default initialization.
 *
 * <p>THE GOLDEN IS THE BARE SCALAR. Each of these examples is goldened on one
 * number, the CTMC probability, which the reference prints on a line of its own
 * after a {@code Pmarg_ctmc =} label; {@code parse_optimization_scalar} keeps
 * the FIRST bare float in (0, 100). Everything else printed here is labelled,
 * so the twin can report the whole comparison without moving that cell.
 */
public final class StateProbTwins {

    private static final String GROUP = "advanced/stateProbabilities";

    private StateProbTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        put(reg, "statepr_aggr", new ParityExample.Body() {
            public void run() throws Exception {
                stateprAggr();
            }
        });
        put(reg, "statepr_aggr_large", new ParityExample.Body() {
            public void run() throws Exception {
                stateprAggrLarge();
            }
        });
        put(reg, "statepr_allprobs_fcfs", new ParityExample.Body() {
            public void run() throws Exception {
                allprobs(StateProbabilitiesModel.statepr_allprobs_fcfs(), 100000);
            }
        });
        put(reg, "statepr_allprobs_ps", new ParityExample.Body() {
            public void run() throws Exception {
                allprobs(StateProbabilitiesModel.statepr_allprobs_ps(), 20000);
            }
        });
        put(reg, "statepr_sys_aggr", new ParityExample.Body() {
            public void run() throws Exception {
                sysAggr(StateProbabilitiesModel.statepr_sys_aggr(), new double[]{1, 0, 3, 0});
            }
        });
        put(reg, "statepr_sys_aggr_large", new ParityExample.Body() {
            public void run() throws Exception {
                sysAggrLarge();
            }
        });
    }

    private static void put(Map<String, ParityExample> reg, String name, ParityExample.Body body) {
        reg.put(name, new ParityExample(GROUP, name, body));
    }

    // -----------------------------------------------------------------------
    // Helpers
    // -----------------------------------------------------------------------

    /** The scalar a {@link ProbabilityResult} carries. */
    private static double scalar(ProbabilityResult pr) {
        return (pr == null || pr.probability == null || pr.probability.isEmpty())
                ? Double.NaN : pr.probability.get(0);
    }

    /** A per-class count row, the argument {@code setState} takes. */
    private static Matrix row(double[] n) {
        Matrix m = new Matrix(1, n.length);
        for (int r = 0; r < n.length; r++) {
            m.set(0, r, n[r]);
        }
        return m;
    }

    /**
     * Place the queried per-class counts on the model, one row per station.
     *
     * <p>THROUGH {@code initFromMarginal}, NOT through {@code Station.setState}.
     * The reference scripts write a bare count vector onto each station, and on
     * a station whose own state space is WIDER than the count vector -- an FCFS
     * queue has a buffer block and a class-switch slot besides the per-class
     * server counts -- that leaves a row the station cannot decode: the JAR's
     * {@code afterEventStation} then splits it into a (0 x 1) buffer against a
     * (1 x 2) server block and throws, and every SSA probability on
     * {@code statepr_allprobs_fcfs} is lost. {@code initFromMarginal} asks each
     * station to encode the counts in ITS OWN space, which is the same route
     * {@code SolverCTMC.getProbSysAggr(Matrix)} takes for the same reason.
     */
    private static void setMarginal(Network model, double[][] n) {
        Matrix m = new Matrix(n.length, n[0].length);
        for (int i = 0; i < n.length; i++) {
            for (int r = 0; r < n[i].length; r++) {
                m.set(i, r, n[i][r]);
            }
        }
        model.initFromMarginal(m);
    }

    /** {@code [a, b, ...]}, the shape the reference prints a queried state in. */
    private static String countsText(double[] n) {
        StringBuilder s = new StringBuilder("[");
        for (int r = 0; r < n.length; r++) {
            if (r > 0) {
                s.append(", ");
            }
            s.append((int) n[r]);
        }
        return s.append("]").toString();
    }

    /** The reference's solver knobs: one seed and one sample count for all of them. */
    private static SolverOptions options(SolverOptions o, int samples) {
        o.seed = 23000;
        o.samples = samples;
        return o;
    }

    private static SolverSSA ssa(Network model, int samples) {
        return new SolverSSA(model, options(SolverSSA.defaultOptions(), samples));
    }

    private static SolverJMT jmt(Network model, int samples) {
        return new SolverJMT(model, options(SolverJMT.defaultOptions(), samples));
    }

    // -----------------------------------------------------------------------
    // The six examples
    // -----------------------------------------------------------------------

    /**
     * {@code statepr_aggr.py}: the marginal aggregate probability of one
     * station, by the exact chain and by the normalizing constants.
     */
    public static void stateprAggr() {
        Network model = StateProbabilitiesModel.statepr_aggr();
        List<Station> stations = model.getStations();
        Station target = stations.get(stations.size() - 1);
        // A MARGINAL query, so only the target station's row is read and the
        // counts need not sum to the population: `initFromMarginal` would
        // reject exactly the row the reference asks about. Written straight
        // onto the station, as the reference writes it, and this station is PS
        // so its own space IS the per-class count vector.
        double[] n = new double[]{0, 0};
        target.setState(row(n));

        Print.kv("Queried station", target.getName());
        Print.kv("Queried state", countsText(n));

        Print.section("CTMC");
        double prCtmc = scalar(new SolverCTMC(model).getProbAggr(target));
        Print.kv("getProbAggr", prCtmc);
        Print.bare(prCtmc);  // the line the reference prints bare; see Print.bare

        Print.section("NC");
        Print.kv("getProbAggr", new SolverNC(model).getProbAggr(target));
    }

    /**
     * {@code statepr_aggr_large.py}: the same query on a four-class model whose
     * class switches all happen at Queue2.
     */
    public static void stateprAggrLarge() {
        Network model = StateProbabilitiesModel.statepr_aggr_large();
        List<Station> stations = model.getStations();
        Station target = stations.get(stations.size() - 1);
        // A marginal query again; see stateprAggr on why this is not routed
        // through initFromMarginal.
        double[] n = new double[]{1, 0, 2, 1};
        target.setState(row(n));

        Print.kv("Queried station", target.getName());
        Print.kv("Queried state", countsText(n));

        Print.section("CTMC");
        double prCtmc = scalar(new SolverCTMC(model).getProbAggr(target));
        Print.kv("getProbAggr", prCtmc);
        Print.bare(prCtmc);  // the line the reference prints bare; see Print.bare

        Print.section("NC");
        Print.kv("getProbAggr", new SolverNC(model).getProbAggr(target));
    }

    /**
     * {@code statepr_allprobs_fcfs.py} / {@code statepr_allprobs_ps.py}: the
     * four queries on the two-class class-switching model, under every solver
     * that carries them.
     */
    public static void allprobs(Network model, int samples) throws Exception {
        List<Station> stations = model.getStations();
        double[][] n = new double[][]{{0, 0}, {1, 0}, {0, 1}};
        setMarginal(model, n);
        Station target = stations.get(stations.size() - 1);
        Print.kv("Queried station", target.getName());
        Print.kv("Queried state", countsText(n[n.length - 1]));

        // ONE SOLVER PER QUERY for CTMC, NC and JMT: a probability getter
        // CACHES its analysis on the solver object, and the four here are four
        // different analyses (a marginal, a detailed marginal, a joint and a
        // detailed joint). SSA is the exception, as in the reference: its four
        // getters read one cached, reseeded sample path, so one instance
        // answers all four exactly as four fresh ones would.
        Print.section("CTMC");
        double prCtmc = scalar(new SolverCTMC(model).getProbAggr(target));
        Print.kv("getProbAggr", prCtmc);
        Print.bare(prCtmc);  // the line the reference prints bare; see Print.bare
        Print.kv("getProb", scalar(new SolverCTMC(model).getProb(target)));
        Print.kv("getProbSysAggr", scalar(new SolverCTMC(model).getProbSysAggr()));
        Print.kv("getProbSys", scalar(new SolverCTMC(model).getProbSys()));

        Print.section("NC");
        Print.kv("getProbAggr", new SolverNC(model).getProbAggr(target));
        Print.kv("getProbSysAggr", scalar(new SolverNC(model).getProbSysAggr()));

        Print.section("SSA");
        SolverSSA ssa = ssa(model, samples);
        Print.kv("getProbAggr", ssa.getProbAggr(target));
        Print.kv("getProb", ssa.getProb(target));
        Print.kv("getProbSysAggr", scalar(ssa.getProbSysAggr()));
        Print.kv("getProbSys", scalar(ssa.getProbSys()));

        Print.section("JMT");
        Print.kv("getProbAggr", jmt(model, samples).getProbAggr(target));
        Print.kv("getProbSysAggr", scalar(jmt(model, samples).getProbSysAggr()));
    }

    /**
     * {@code statepr_sys_aggr.py}: the joint aggregate probability that every
     * job sits at the last station.
     */
    public static void sysAggr(Network model, double[] last) {
        List<Station> stations = model.getStations();
        double[][] n = new double[stations.size()][last.length];
        n[stations.size() - 1] = last;
        setMarginal(model, n);
        Station target = stations.get(stations.size() - 1);
        Print.kv("Queried state", countsText(last) + " at " + target.getName());

        Print.section("CTMC");
        double prCtmc = scalar(new SolverCTMC(model).getProbSysAggr());
        Print.kv("getProbSysAggr", prCtmc);
        Print.bare(prCtmc);  // the line the reference prints bare; see Print.bare

        Print.section("NC (exact)");
        SolverOptions o = SolverNC.defaultOptions();
        o.method = "exact";
        Print.kv("getProbSysAggr", scalar(new SolverNC(model, o).getProbSysAggr()));
    }

    /**
     * {@code statepr_sys_aggr_large.py}: the same joint query on three queues
     * and four unit-population classes. The MATLAB reference reports about
     * 0.000348.
     */
    public static void sysAggrLarge() {
        sysAggr(StateProbabilitiesModel.statepr_sys_aggr_large(), new double[]{1, 1, 1, 1});
        Print.kv("MATLAB reference", 0.000348);
    }
}
