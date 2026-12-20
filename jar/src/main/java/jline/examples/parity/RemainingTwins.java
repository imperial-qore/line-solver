/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;

import jline.VerboseLevel;
import jline.examples.ExampleData;
import jline.lang.ClosedClass;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.RoutingMatrix;
import jline.lang.constant.SchedStrategy;
import jline.lang.layered.Activity;
import jline.lang.layered.ActivityPrecedence;
import jline.lang.layered.Entry;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.Processor;
import jline.lang.layered.Task;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Distribution;
import jline.lang.processes.Erlang;
import jline.lang.processes.Exp;
import jline.lang.processes.MAPt;
import jline.lang.processes.Prior;
import jline.lang.processes.Replayer;
import jline.solvers.NetworkSolver;
import jline.solvers.SolverOptions;
import jline.solvers.ctmc.CTMC;
import jline.solvers.fluid.FLD;
import jline.solvers.ln.LN;
import jline.solvers.ln.SolverFactory;
import jline.solvers.ln.SolverLN;
import jline.solvers.mam.MAM;
import jline.solvers.mva.MVA;
import jline.solvers.nc.NC;
import jline.solvers.uq.UQ;
import jline.solvers.ldes.LDES;
import jline.solvers.wrappers.lqns.LQNS;
import jline.util.matrix.Matrix;

/**
 * The last goldened examples the JAR carried no twin for.
 *
 * <p>Each is transcribed from its reference under {@code python/examples/},
 * including the method, seed and horizon the reference pins: those are part of
 * the answer the golden holds, not settings.
 */
public final class RemainingTwins {

    private RemainingTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        put(reg, "basic/layeredQN", "lqn_moment3", new ParityExample.Body() {
            public void run() {
                LayeredNetwork model = lqnMoment3();
                // The golden holds the DEFAULT layered solve. The reference runs the
                // same NC layers again under `moment3`, and on this model the two
                // differ by 360x on T1, so the two must not be merged.
                new LN(model, ncLayers()).getAvgTable().print();
            }
        });
        put(reg, "gettingstarted", "tut11_lqn_basics", new ParityExample.Body() {
            public void run() {
                LayeredNetwork model = tut11();
                new LN(model, mvaLayers()).getAvgTable().print();
                try {
                    new LQNS(model).getLNAvgTable().print();
                } catch (Exception e) {
                    System.out.println("LQNS failed: " + e.getMessage());
                }
            }
        });
        put(reg, "gettingstarted", "tut13_posterior_analysis", new ParityExample.Body() {
            public void run() {
                // UQ declares its own factory interface, keyed on create() rather
                // than at(); the layer solver is still plain MVA.
                new UQ(tut13(), new jline.solvers.uq.SolverUQ.SolverFactory() {
                    public NetworkSolver create(Network model) {
                        return new MVA(model, "verbose", VerboseLevel.SILENT);
                    }
                }).getAvgTable().print();
            }
        });
        put(reg, "gettingstarted", "tut02_mg1_multiclass_solvers", new ParityExample.Body() {
            public void run() {
                tut02();
            }
        });
        put(reg, "gettingstarted", "tut09_opt_load_balancing", new ParityExample.Body() {
            public void run() {
                tut09();
            }
        });
        put(reg, "gettingstarted", "tut10_dep_process_analysis", new ParityExample.Body() {
            public void run() {
                tut10();
            }
        });
        put(reg, "basic/openQN", "oqn_mapt", new ParityExample.Body() {
            public void run() {
                // The Ko-Pender limits, at the tolerance the reference pins: the
                // integrators disagree by ~0.2% at the default, which the golden
                // would report as an engine defect.
                new FLD(oqnMapt(), "method", "kp", "tol", 1e-9).getAvgTable().print();
            }
        });
        put(reg, "test_gallery", "test_etaqa_vs_ldes_fcfs", new ParityExample.Body() {
            public void run() {
                testEtaqaVsLdesFcfs();
            }
        });
    }

    /**
     * {@code matlab/examples/test_gallery/test_etaqa_vs_ldes_fcfs.m}: the Erl(5)/Erl(2)/1 -&gt;
     * Erl(3)/1 FCFS tandem, MAM {@code dec.mmap} (ETAQA departures) and {@code dec.source}
     * against MVA and an LDES run at the reference's seed and length, side by side per queue.
     */
    static void testEtaqaVsLdesFcfs() {
        Network model = new Network("ETAQA-FCFS-Tandem");
        Source source = new Source(model, "Source");
        Queue queue1 = new Queue(model, "Queue1", SchedStrategy.FCFS);
        Queue queue2 = new Queue(model, "Queue2", SchedStrategy.FCFS);
        Sink sink = new Sink(model, "Sink");
        OpenClass oclass = new OpenClass(model, "Class1");
        source.setArrival(oclass, Erlang.fitMeanAndOrder(2, 5));    // mean=2, SCV=0.2
        queue1.setService(oclass, Erlang.fitMeanAndOrder(0.8, 2));  // rho1=0.4
        queue2.setService(oclass, Erlang.fitMeanAndOrder(1.2, 3));  // rho2=0.6
        model.link(Network.serialRouting(oclass, source, queue1, queue2, sink));

        jline.solvers.NetworkAvgTable tMmap = new MAM(model, "dec.mmap").getAvgTable();
        jline.solvers.NetworkAvgTable tSrc = new MAM(model, "dec.source").getAvgTable();
        jline.solvers.NetworkAvgTable tMva = new MVA(model).getAvgTable();
        jline.solvers.NetworkAvgTable tLdes = new LDES(model, "seed", 23000, "samples", 500000).getAvgTable();

        System.out.println();
        System.out.println("=== ETAQA FCFS: MAM vs LDES ===");
        System.out.println(String.format("%-10s %10s %10s %10s %10s", "Station", "LDES", "MVA", "dec.source", "dec.mmap"));
        String[] heads = {"--- Queue Lengths ---", "--- Response Times ---", "--- Utilizations ---"};
        List<String> names = tMva.getStationNames();
        for (int m = 0; m < heads.length; m++) {
            System.out.println(heads[m]);
            for (int i = 0; i < names.size(); i++) {
                if (!names.get(i).contains("Queue")) {
                    continue;
                }
                System.out.println(String.format("%-10s %10.4f %10.4f %10.4f %10.4f", names.get(i),
                        etaqaColumn(tLdes, m).get(i), etaqaColumn(tMva, m).get(i),
                        etaqaColumn(tSrc, m).get(i), etaqaColumn(tMmap, m).get(i)));
            }
        }
    }

    /** QLen, RespT or Util of an average table, in the order the reference prints them. */
    private static List<Double> etaqaColumn(jline.solvers.NetworkAvgTable t, int m) {
        return m == 0 ? t.getQLen() : (m == 1 ? t.getRespT() : t.getUtil());
    }

    private static void put(Map<String, ParityExample> reg, String group, String name,
                            ParityExample.Body body) {
        if (!reg.containsKey(name)) {
            reg.put(name, new ParityExample(group, name, body));
        }
    }

    /** NC layers with the solver silent, as every layered reference asks for. */
    private static SolverFactory ncLayers() {
        return new SolverFactory() {
            public NetworkSolver at(Network model) {
                return new NC(model, "verbose", VerboseLevel.SILENT);
            }
        };
    }

    /** MVA layers, likewise silent. */
    private static SolverFactory mvaLayers() {
        return new SolverFactory() {
            public NetworkSolver at(Network model) {
                return new MVA(model, "verbose", VerboseLevel.SILENT);
            }
        };
    }

    // ------------------------------------------------------------- layered

    /** Two processors, a reference task calling two entries of an infinite task. */
    private static LayeredNetwork lqnMoment3() {
        LayeredNetwork model = new LayeredNetwork("myLayeredModel");
        Processor p1 = new Processor(model, "P1", 1, SchedStrategy.PS);
        Task t1 = new Task(model, "T1", 100, SchedStrategy.REF).on(p1);
        Entry e1 = new Entry(model, "E1").on(t1);
        Processor p2 = new Processor(model, "P2", 1, SchedStrategy.PS);
        Task t2 = new Task(model, "T2", 1, SchedStrategy.INF).on(p2);
        Entry e2 = new Entry(model, "E2").on(t2);
        Entry e3 = new Entry(model, "E3").on(t2);
        t1.setThinkTime(Erlang.fitMeanAndOrder(10, 1));
        new Activity(model, "A1", new Exp(1)).on(t1).boundTo(e1).synchCall(e2).synchCall(e3, 1);
        Activity a20 = new Activity(model, "A20", new Exp(1)).on(t2).boundTo(e2);
        Activity a21 = new Activity(model, "A21", new Exp(1)).on(t2);
        Activity a22 = new Activity(model, "A22", new Exp(1)).on(t2).repliesTo(e2);
        t2.addPrecedence(ActivityPrecedence.Serial(a20, a21, a22));
        new Activity(model, "A3", new Exp(1)).on(t2).boundTo(e3).repliesTo(e3);
        return model;
    }

    /** A ten-client reference task making 2.5 synchronous calls into a database task. */
    private static LayeredNetwork tut11() {
        LayeredNetwork model = new LayeredNetwork("ClientDBSystem");
        Processor p1 = new Processor(model, "ClientProcessor", 1, SchedStrategy.PS);
        Processor p2 = new Processor(model, "DBProcessor", 1, SchedStrategy.PS);
        Task t1 = new Task(model, "ClientTask", 10, SchedStrategy.REF).on(p1);
        t1.setThinkTime(Exp.fitMean(5.0));
        Task t2 = new Task(model, "DBTask", Integer.MAX_VALUE, SchedStrategy.INF).on(p2);
        Entry e1 = new Entry(model, "ClientEntry").on(t1);
        Entry e2 = new Entry(model, "DBEntry").on(t2);
        new Activity(model, "ClientActivity", Exp.fitMean(1.0)).on(t1).boundTo(e1)
                .synchCall(e2, 2.5);
        new Activity(model, "DBActivity", Exp.fitMean(0.8)).on(t2).boundTo(e2).repliesTo(e2);
        return model;
    }

    // ------------------------------------------------------------- networks

    /** M/M/1 whose service rate is a 30-alternative Gaussian-shaped prior. */
    private static Network tut13() {
        Network model = new Network("UncertainServiceModel");
        Source source = new Source(model, "Source");
        Queue queue = new Queue(model, "Queue", SchedStrategy.FCFS);
        Sink sink = new Sink(model, "Sink");
        OpenClass jobclass = new OpenClass(model, "Jobs");
        source.setArrival(jobclass, new Exp(0.5));

        int n = 30;
        double priorMean = 1.3;
        double priorStd = 0.4;
        List<Distribution> alternatives = new ArrayList<Distribution>();
        double[] probs = new double[n];
        double total = 0.0;
        for (int i = 0; i < n; i++) {
            double rate = 0.7 + (2.5 - 0.7) * i / (n - 1.0);
            alternatives.add(new Exp(rate));
            double z = (rate - priorMean) / priorStd;
            probs[i] = Math.exp(-0.5 * z * z);
            total += probs[i];
        }
        for (int i = 0; i < n; i++) {
            probs[i] /= total;
        }
        queue.setService(jobclass, new Prior(alternatives, probs));
        model.link(Network.serialRouting(source, queue, sink));
        return model;
    }

    /**
     * The M/G/1 of tutorial 2, solved three ways.
     *
     * <p>THE SERVICE LAW OF CLASS 2 CHANGES between the solves, exactly as the
     * reference does it: LDES replays the trace itself, while CTMC and MAM are
     * given the APH fitted to it, and both are run with the automatic
     * non-Markovian conversion turned OFF so the fit is the one being solved.
     */
    private static void tut02() {
        Network model = new Network("M/G/1");
        Source source = new Source(model, "Source");
        Queue queue = new Queue(model, "Queue", SchedStrategy.FCFS);
        Sink sink = new Sink(model, "Sink");
        OpenClass class1 = new OpenClass(model, "Class1");
        OpenClass class2 = new OpenClass(model, "Class2");
        source.setArrival(class1, new Exp(0.5));
        source.setArrival(class2, new Exp(0.5));
        queue.setService(class1, Erlang.fitMeanAndSCV(1.0, 1.0 / 3.0));
        Replayer trace = new Replayer(tracePath());
        queue.setService(class2, trace);
        RoutingMatrix P = model.initRoutingMatrix();
        // serialRouting(JobClass, ...) builds a ONE-CLASS matrix, and P.set then
        // reads it at the network's own class index, so class2 lands out of
        // bounds and the whole example dies before CTMC and MAM ever run.
        P.set(class1, Network.serialRouting(source, queue, sink));
        P.set(class2, Network.serialRouting(source, queue, sink));
        model.link(P);

        new LDES(model, "seed", 23000, "samples", 10000).getAvgTable().print();

        queue.setService(class2, trace.fitAPH());
        new CTMC(model, "cutoff", 2, "config.nonmkv", "none").getAvgTable().print();
        new CTMC(model, "cutoff", 4, "config.nonmkv", "none").getAvgTable().print();
        new MAM(model, "config.nonmkv", "none").getAvgTable().print();
    }

    /**
     * The trace the reference replays, wherever this class was loaded from.
     *
     * <p>The candidate list this used to walk -- {@code example_trace.txt} then
     * {@code ../python/examples/gettingstarted/} then the MATLAB twin -- resolved
     * against the WORKING DIRECTORY, so which file a parity row replayed depended
     * on where the run was started, and its last resort was
     * {@code url.getPath()} on a resource that from {@code jline.jar} is the
     * unopenable {@code file:/...jline.jar!/example_trace.txt}. The three copies
     * are byte-identical to the jar's own resource (verified 2026-09-11), so
     * there is nothing to prefer between them and {@link ExampleData} settles it.
     */
    private static String tracePath() {
        return ExampleData.path("/example_trace.txt");
    }

    /**
     * {@code tut10_dep_process_analysis.py}: the departure process of an M/E/1.
     *
     * <p>The SIMULATED squared coefficient of variation comes off a CTMC SAMPLE
     * PATH -- the inter-departure times between successive {@code DEP} events at
     * the queue -- and the theoretical one from Marshall's formula. Both go out
     * under the reserved {@code DEP} key, and the simulated one is also the bare
     * scalar the reference prints, which the goldens file under {@code OPT}.
     *
     * <p>THE SIMULATED CELL IS AN ESTIMATE OFF THIS CODEBASE'S OWN RNG STREAM.
     * MATLAB reports 0.819332 and python 0.797870 for the same model against a
     * theoretical 0.875, so the three walk three sample paths; the golden's
     * tolerance for the {@code OPT} spelling of it is widened to 5% for exactly
     * that reason, and the {@code DEP} spelling carries no such allowance.
     */
    private static void tut10() {
        Network model = jline.examples.java.models.Gallery.gallery_merl1();
        SolverOptions o = jline.solvers.ctmc.SolverCTMC.defaultOptions();
        o.cutoff = Matrix.singleton(150);
        o.seed = 23000;
        jline.solvers.ctmc.SolverCTMC solver = new jline.solvers.ctmc.SolverCTMC(model, o);

        jline.lang.nodes.Queue queue = (jline.lang.nodes.Queue) model.getNodeByName("myQueue");
        Source source = (Source) model.getNodeByName("mySource");
        jline.lang.JobClass oclass = model.getClasses().get(0);

        jline.io.Ret.SampleResult sa = solver.sampleSysAggr(5000);
        double[] dep = sa.getFilteredEventTimes(
                sa.filterEvents(queue.getNodeIndex(), jline.lang.constant.EventType.DEP));
        System.out.println("Found " + dep.length + " departure events from queue");
        if (dep.length < 2) {
            System.out.println("Error: Insufficient departure events found");
            return;
        }
        // The POPULATION variance of the inter-departure times, as the reference's
        // numpy default takes it.
        double mean = 0.0;
        for (int i = 1; i < dep.length; i++) {
            mean += dep[i] - dep[i - 1];
        }
        mean /= (dep.length - 1);
        double var = 0.0;
        for (int i = 1; i < dep.length; i++) {
            double d = (dep[i] - dep[i - 1]) - mean;
            var += d * d;
        }
        var /= (dep.length - 1);
        double scvEst = var / (mean * mean);

        int station = queue.getStationIdx();
        double rho = solver.getAvgUtil().get(station, 0);
        double wait = solver.getAvgWaitT().get(station, 0);
        double scvA = source.getArrivalDistribution(oclass).getSCV();
        double svcRate = queue.getService(oclass).getRate();
        double scvS = queue.getService(oclass).getSCV();
        // Marshall's formula for the departure process of a GI/G/1 queue.
        double scvD = scvA + 2 * rho * rho * scvS - 2 * rho * (1 - rho) * svcRate * wait;

        jline.io.LineResultRecorder.scalar("DEP", "SCVd", "Simulated", scvEst);
        jline.io.LineResultRecorder.scalar("DEP", "SCVd", "Theoretical", scvD);
        System.out.printf("Simulated SCV of departures:   %.6f%n", scvEst);
        System.out.printf("Theoretical SCV (Marshall):    %.6f%n", scvD);
        Print.bare(scvEst);
    }

    /**
     * {@code tut09_opt_load_balancing.py}: the split that minimises system response time.
     *
     * <p>The golden is the ARGUMENT, not a table: the reference prints the
     * minimiser of a one-dimensional bounded search over the dispatching
     * probability, and it goes out under the reserved {@code OPT} key. Brent's
     * method is what the reference uses (scipy {@code fminbound}) and what MATLAB
     * uses ({@code fminbnd}), so the same algorithm is used here rather than a
     * hand-rolled search that would converge somewhere else.
     */
    private static void tut09() {
        final Network model = new Network("LoadBalCQN");
        Delay delay = new Delay(model, "Think");
        Queue queue1 = new Queue(model, "Queue1", SchedStrategy.PS);
        Queue queue2 = new Queue(model, "Queue2", SchedStrategy.PS);
        final ClosedClass cclass = new ClosedClass(model, "Job1", 16, delay);
        delay.setService(cclass, new Exp(1));
        queue1.setService(cclass, new Exp(0.75));
        queue2.setService(cclass, new Exp(0.50));
        final RoutingMatrix P = model.initRoutingMatrix();
        P.set(cclass, cclass, queue1, delay, 1.0);
        P.set(cclass, cclass, queue2, delay, 1.0);
        model.link(P);

        final Delay think = delay;
        final Queue q1 = queue1;
        final Queue q2 = queue2;
        org.apache.commons.math3.analysis.UnivariateFunction objective =
                new org.apache.commons.math3.analysis.UnivariateFunction() {
                    public double value(double p) {
                        P.set(cclass, cclass, think, q1, p);
                        P.set(cclass, cclass, think, q2, 1.0 - p);
                        model.relink(P);
                        return new MVA(model, "method", "exact", "verbose", VerboseLevel.SILENT)
                                .getAvgSysRespT().get(0, 0);
                    }
                };
        org.apache.commons.math3.optim.univariate.BrentOptimizer optimizer =
                new org.apache.commons.math3.optim.univariate.BrentOptimizer(1e-10, 1e-11);
        double popt = optimizer.optimize(
                new org.apache.commons.math3.optim.MaxEval(500),
                new org.apache.commons.math3.optim.univariate.UnivariateObjectiveFunction(objective),
                org.apache.commons.math3.optim.nonlinear.scalar.GoalType.MINIMIZE,
                new org.apache.commons.math3.optim.univariate.SearchInterval(0.0, 1.0)).getPoint();
        Print.bare(popt);
    }

    /** Source with a two-segment, two-phase time-inhomogeneous MAP into a delay. */
    private static Network oqnMapt() {
        Network model = new Network("model");
        Source source = new Source(model, "Source");
        Delay delay = new Delay(model, "Delay");
        Sink sink = new Sink(model, "Sink");
        OpenClass jobclass = new OpenClass(model, "OpenClass");
        double[] breakpoints = {0.0, 1.0, 2.5};
        List<Matrix> d0 = Arrays.asList(
                matrix(new double[][]{{-5.0, 1.0}, {2.0, -4.0}}),
                matrix(new double[][]{{-12.0, 3.0}, {5.0, -9.0}}));
        List<Matrix> d1 = Arrays.asList(
                matrix(new double[][]{{3.0, 1.0}, {1.0, 1.0}}),
                matrix(new double[][]{{7.0, 2.0}, {2.0, 2.0}}));
        source.setArrival(jobclass, new MAPt(breakpoints, d0, d1, true));
        delay.setService(jobclass, new Exp(2.0));
        model.link(Network.serialRouting(source, delay, sink));
        return model;
    }

    private static Matrix matrix(double[][] rows) {
        Matrix m = new Matrix(rows.length, rows[0].length);
        for (int i = 0; i < rows.length; i++) {
            for (int j = 0; j < rows[i].length; j++) {
                m.set(i, j, rows[i][j]);
            }
        }
        return m;
    }
}
