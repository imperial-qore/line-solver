/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.Map;

import jline.lang.ClosedClass;
import jline.lang.Network;
import jline.lang.RoutingMatrix;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.processes.Erlang;
import jline.lang.processes.Exp;
import jline.solvers.NetworkSolver;
import jline.solvers.SolverOptions;
import jline.solvers.SolverResult;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.fluid.SolverFluid;
import jline.util.matrix.Matrix;

/**
 * {@code python/examples/advanced/initState/}: the initial state a transient
 * starts from, and the priors that select it.
 *
 * <p>THE GOLDEN IS THE LAST POINT OF ONE CURVE. The reference prints
 * {@code SteadyStateQLen[<solver>/<prior>]: <v>} for the queue-length
 * trajectory of station 2, class 1, and {@code parse_transient_points} reads
 * exactly that line; everything else the example prints is prose. So the twin's
 * job is to reach the same trajectory under each of the reference's priors --
 * {@code initDefault}, {@code initFromMarginal} and a uniform state prior --
 * and report its last value at the reference's precision.
 *
 * <p>A SOLVER MUST BE RESET BETWEEN PRIORS. Changing the model's state does not
 * invalidate a solver's cached result, so a second {@code getTranAvg} on the
 * same object would report the FIRST prior's curve under the second prior's
 * caption. The reference calls {@code solver.reset()}; a fresh solver per prior
 * is the same thing and cannot be forgotten.
 */
public final class InitStateTwins {

    private static final String GROUP = "advanced/initState";

    private InitStateTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        put(reg, "init_state_fcfs_exp", new ParityExample.Body() {
            public void run() throws Exception {
                initStateFcfsExp();
            }
        });
        put(reg, "init_state_fcfs_nonexp", new ParityExample.Body() {
            public void run() throws Exception {
                initStateFcfsNonexp();
            }
        });
    }

    private static void put(Map<String, ParityExample> reg, String name, ParityExample.Body body) {
        reg.put(name, new ParityExample(GROUP, name, body));
    }

    // -----------------------------------------------------------------------
    // Helpers
    // -----------------------------------------------------------------------

    /**
     * The last value of the (station, class) queue-length trajectory, under the
     * label the parity parser reads.
     */
    private static void reportCurve(NetworkSolver solver, String solverName, String prior,
                                    int station, int cls) {
        solver.getTranAvg();
        SolverResult r = solver.getResults();
        if (r == null || r.QNt == null || station >= r.QNt.length || cls >= r.QNt[station].length) {
            Print.na(solverName, "getTranAvg returned no queue-length trajectory for station "
                    + (station + 1) + ", class " + (cls + 1));
            return;
        }
        Matrix q = r.QNt[station][cls];
        if (q == null || q.isEmpty()) {
            Print.na(solverName, "the queue-length trajectory of station " + (station + 1)
                    + ", class " + (cls + 1) + " is empty");
            return;
        }
        int n = q.getNumElements();
        System.out.printf("%s queue length at t=0: %s%n", solverName, Print.g(q.get(0), 6));
        System.out.printf("SteadyStateQLen[%s/%s]: %.6f%n", solverName, prior, q.get(n - 1));
        // PRINTING IS NOT RECORDING. The golden files this curve's last point
        // under (Station=<prior>, JobClass=QLen), and nothing else in the run
        // produces that cell -- a twin that only prints the line reports
        // "solver <name> missing from the recorded results".
        jline.io.LineResultRecorder.scalar(solverName, prior, "QLen", q.get(n - 1));
    }

    /** The reference's transient options: one horizon, one sample count, stiff. */
    private static SolverOptions tranOptions(SolverOptions o, double horizon) {
        o.samples = 10000;
        o.stiff = true;
        o.timespan = new double[]{0.0, horizon};
        return o;
    }

    // -----------------------------------------------------------------------
    // The two examples
    // -----------------------------------------------------------------------

    /**
     * {@code init_state_fcfs_exp.py}: one closed class of five jobs over a
     * delay and an FCFS queue, under the default prior and a marginal one.
     */
    public static void initStateFcfsExp() throws Exception {
        Print.note("=== Initial State - FCFS Queue with Exponential Service ===");

        Network model = new Network("model");
        Delay delay = new Delay(model, "Delay");
        Queue queue = new Queue(model, "Queue1", SchedStrategy.FCFS);
        ClosedClass jobClass = new ClosedClass(model, "Class1", 5, queue, 0);
        delay.setService(jobClass, new Exp(1));
        queue.setService(jobClass, new Exp(0.7));
        RoutingMatrix P = model.initRoutingMatrix();
        P.set(jobClass, jobClass, delay, queue, 1.0);
        P.set(jobClass, jobClass, queue, delay, 1.0);
        model.link(P);

        Print.note("--- Prior 1: Default initialization ---");
        model.initDefault();
        Print.section("CTMC");
        reportCurve(new SolverCTMC(model, tranOptions(SolverCTMC.defaultOptions(), 40.0)),
                "CTMC", "Prior1", 1, 0);
        Print.section("FLD");
        reportCurve(new SolverFluid(model, tranOptions(SolverFluid.defaultOptions(), 40.0)),
                "FLD", "Prior1", 1, 0);

        Print.note("");
        Print.note("--- Prior 2: Prior on state with 3 jobs in station 2 ---");
        model.initFromMarginal(new Matrix("[2;3]"));
        Print.section("CTMC");
        reportCurve(new SolverCTMC(model, tranOptions(SolverCTMC.defaultOptions(), 40.0)),
                "CTMC", "Prior2", 1, 0);
        Print.section("FLD");
        reportCurve(new SolverFluid(model, tranOptions(SolverFluid.defaultOptions(), 40.0)),
                "FLD", "Prior2", 1, 0);

        Print.note("");
        Print.note("Note: Different initial state priors lead to different transient behaviors.");
        Print.note("      Default initialization starts with all jobs at their reference station.");
    }

    /**
     * {@code init_state_fcfs_nonexp.py}: two classes over a three-server FCFS
     * queue with Erlang service, under three priors -- the default, the first
     * state of a marginal, and the uniform law over that marginal's states.
     */
    public static void initStateFcfsNonexp() throws Exception {
        Print.note("=== Initial State - FCFS Queue with Non-Exponential Service ===");

        Network model = new Network("model");
        Delay delay = new Delay(model, "Delay");
        Queue queue = new Queue(model, "Queue1", SchedStrategy.FCFS);
        queue.setNumberOfServers(3);
        ClosedClass class1 = new ClosedClass(model, "Class1", 3, queue, 0);
        ClosedClass class2 = new ClosedClass(model, "Class2", 2, queue, 0);
        delay.setService(class1, new Exp(1));
        delay.setService(class2, new Exp(1));
        queue.setService(class1, new Exp(1.2));
        queue.setService(class2, Erlang.fitMeanAndSCV(1.0, 0.5));

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(class1, class1, delay, delay, 0.3);
        P.set(class1, class1, delay, queue, 0.1);
        P.set(class1, class1, queue, delay, 0.2);
        P.set(class1, class2, delay, delay, 0.6);
        P.set(class1, class2, queue, delay, 0.8);
        P.set(class2, class2, delay, queue, 1.0);
        P.set(class2, class1, queue, delay, 1.0);
        model.link(P);

        Print.note("--- Prior 1: Default initialization ---");
        model.initDefault();
        Print.section("CTMC");
        reportCurve(new SolverCTMC(model, tranOptions(SolverCTMC.defaultOptions(), 5.0)),
                "CTMC", "Prior1", 1, 0);
        Print.section("FLD");
        reportCurve(new SolverFluid(model, tranOptions(SolverFluid.defaultOptions(), 5.0)),
                "FLD", "Prior1", 1, 0);

        Print.note("");
        Print.note("--- Prior 2: First state with marginal [0,0; 4,1] ---");
        model.initFromMarginal(new Matrix("[0,0; 4,1]"));
        Print.section("CTMC");
        reportCurve(new SolverCTMC(model, tranOptions(SolverCTMC.defaultOptions(), 5.0)),
                "CTMC", "Prior2", 1, 0);
        Print.section("FLD");
        reportCurve(new SolverFluid(model, tranOptions(SolverFluid.defaultOptions(), 5.0)),
                "FLD", "Prior2", 1, 0);

        Print.note("");
        Print.note("--- Prior 3: Uniform prior over states with marginal [0,0; 4,1] ---");
        model.initFromMarginal(new Matrix("[0,0; 4,1]"));
        Matrix prior = queue.getStatePrior();
        if (prior != null && prior.getNumElements() > 0) {
            int n = prior.getNumElements();
            Matrix uniform = new Matrix(prior.getNumRows(), prior.getNumCols());
            for (int i = 0; i < n; i++) {
                uniform.set(i, 1.0 / n);
            }
            queue.setStatePrior(uniform);
            Print.kv("Uniform prior over states", n);
        } else {
            Print.note("State prior not available, using default");
        }
        Print.section("CTMC");
        reportCurve(new SolverCTMC(model, tranOptions(SolverCTMC.defaultOptions(), 5.0)),
                "CTMC", "Prior3", 1, 0);
        Print.section("FLD");
        reportCurve(new SolverFluid(model, tranOptions(SolverFluid.defaultOptions(), 5.0)),
                "FLD", "Prior3", 1, 0);

        Print.note("");
        Print.note("Note: This example shows three types of initial state specification:");
        Print.note("  1. Default: All jobs at reference stations");
        Print.note("  2. Marginal: First state matching the marginal distribution");
        Print.note("  3. Uniform: Uniform distribution over all states with given marginal");
    }
}
