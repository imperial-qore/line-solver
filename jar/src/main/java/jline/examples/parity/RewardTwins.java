/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.List;
import java.util.Map;

import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.OpenClass;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Node;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Exp;
import jline.lang.reward.Reward;
import jline.lang.reward.RewardFunction;
import jline.solvers.SolverOptions;
import jline.solvers.ctmc.SolverCTMC;
import jline.util.matrix.Matrix;

/**
 * {@code python/examples/advanced/rewardModel/}: {@code setReward} and the
 * SolverCTMC reward surface, {@code getAvgReward} and {@code getTranReward}.
 *
 * <p>WHAT A REWARD SEES. A {@link RewardFunction} is handed the AGGREGATE state
 * row and the {@link NetworkStruct}, so {@code state.at(node, class)} of the
 * reference is the {@link #at} helper below: entry {@code ist*K + r} of the
 * row, with {@code ist} the STATION index and not the node one -- a Source
 * occupies a block of its own, which is why every reward here resolves the
 * station through {@code sn.nodeToStation} rather than counting nodes.
 *
 * <p>THE {@code Reward.*} TEMPLATES ARE USED WHERE THE REFERENCE USES THEM.
 * {@code Reward.queueLength}, {@code Reward.utilization} and
 * {@code Reward.blocking} carry the same semantics as the Python factory
 * methods -- utilization is min(jobs, nservers), blocking the indicator of the
 * station sitting at its capacity -- so an example that names a template gets
 * the template and only the genuinely custom rewards are written out.
 *
 * <p>The example is spelled two ways and both are registered here, as in the
 * C++ twin. MATLAB, which names the corpus, calls it {@code rewardModel_*}; the
 * Python twin's file stem is {@code reward_model_*}. There is NO symlink
 * reconciling them -- an earlier version of this comment said there was. The
 * mapping is data, in {@code pythonScriptAliases} of
 * {@code goldens/corpus.json}, read by the parity suite and by
 * {@code doc/latex/exdoc.py}.
 */
public final class RewardTwins {

    private static final String GROUP = "advanced/rewardModel";

    private RewardTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        put(reg, "reward_model_mm1k", new ParityExample.Body() {
            public void run() {
                rewardModelMm1k();
            }
        });
        put(reg, "reward_model_templates", new ParityExample.Body() {
            public void run() {
                rewardModelTemplates();
            }
        });
        put(reg, "reward_model_aggregation", new ParityExample.Body() {
            public void run() {
                rewardModelAggregation();
            }
        });
        put(reg, "reward_model_multiclass", new ParityExample.Body() {
            public void run() {
                rewardModelMulticlass();
            }
        });
        put(reg, "rewardModel_mm1k", new ParityExample.Body() {
            public void run() {
                rewardModelMm1k();
            }
        });
        put(reg, "rewardModel_templates", new ParityExample.Body() {
            public void run() {
                rewardModelTemplates();
            }
        });
        put(reg, "rewardModel_aggregation", new ParityExample.Body() {
            public void run() {
                rewardModelAggregation();
            }
        });
        put(reg, "rewardModel_multiclass", new ParityExample.Body() {
            public void run() {
                rewardModelMulticlass();
            }
        });
    }

    private static void put(Map<String, ParityExample> reg, String name, ParityExample.Body body) {
        reg.put(name, new ParityExample(GROUP, name, body));
    }

    // -----------------------------------------------------------------------
    // State accessors, the reference's `state.at(...)`
    // -----------------------------------------------------------------------

    /** {@code state.at(node, class)}: one entry of the aggregate row. */
    private static double at(Matrix state, NetworkStruct sn, Node node, int classIdx) {
        int ist = (int) sn.nodeToStation.get(node.getNodeIndex());
        return state.get(0, ist * sn.nclasses + classIdx);
    }

    /** {@code state.at(node).total()}: the station's whole block. */
    private static double total(Matrix state, NetworkStruct sn, Node node) {
        double acc = 0;
        for (int r = 0; r < sn.nclasses; r++) {
            acc += at(state, sn, node, r);
        }
        return acc;
    }

    // -----------------------------------------------------------------------
    // Printing
    // -----------------------------------------------------------------------

    /**
     * The steady-state expectations, one per line as the reference prints them.
     *
     * <p>The banner is part of the shape, not decoration: the shared parity
     * parser recognises a reward block by
     * {@code === Steady-State Expected Rewards ===} and reads the
     * {@code name: value} lines that follow it. Without it the values are
     * printed, parsed by nothing, and the row compares no cell.
     *
     * <p>{@code %.6f}, the reference's own width, and NOT six SIGNIFICANT
     * digits: the golden holds seven significant digits (2.123077) and the
     * parity tolerance on an exact CTMC reward is 1e-6.
     */
    private static void printRewards(List<String> names, Map<String, Double> R) {
        System.out.println("=== Steady-State Expected Rewards ===");
        for (String name : names) {
            // The golden files each reward under CTMC, one row per name, with the
            // reserved class label 'Reward'. No result table carries these.
            jline.io.LineResultRecorder.scalar("CTMC", name, "Reward", R.get(name));
            System.out.printf("%15s: %.6f%n", name, R.get(name));
        }
    }

    /** One {@code LINE = ..., Analytical = ..., Error = ...} comparison row. */
    private static void compare(String name, double lineValue, double analytical) {
        System.out.printf("%-24s LINE = %12.6f  Analytical = %12.6f  Error = %.2e%n", name,
                lineValue, analytical, Math.abs(lineValue - analytical));
    }

    /** The M/M/1/K stationary law pi(n), n = 0..K. */
    private static double[] mm1kPi(double rho, int K) {
        double[] pi = new double[K + 1];
        if (rho == 1.0) {
            for (int n = 0; n <= K; n++) {
                pi[n] = 1.0 / (K + 1);
            }
            return pi;
        }
        for (int n = 0; n <= K; n++) {
            pi[n] = (1.0 - rho) * Math.pow(rho, n) / (1.0 - Math.pow(rho, K + 1));
        }
        return pi;
    }

    // -----------------------------------------------------------------------
    // Model
    // -----------------------------------------------------------------------

    /** Source -> Queue -> Sink, the shape every reward example is built on. */
    private static Network rewardModel(String name, SchedStrategy sched, int nservers, int cap,
                                       Node[] out) {
        Network model = new Network(name);
        Source source = new Source(model, "Source");
        Queue queue = new Queue(model, "Queue", sched);
        Sink sink = new Sink(model, "Sink");
        queue.setNumberOfServers(nservers);
        queue.setCapacity(cap);
        out[0] = source;
        out[1] = queue;
        out[2] = sink;
        return model;
    }

    /** {@code getAvgReward} under the CTMC, printed in declaration order. */
    private static void reportSteadyState(SolverCTMC solver) {
        Print.section("CTMC");
        printRewards(solver.getRewardNames(), solver.getAvgReward());
    }

    // -----------------------------------------------------------------------
    // The four examples
    // -----------------------------------------------------------------------

    /**
     * {@code reward_model_mm1k.py}: the four rewards of an M/M/1/K, in steady
     * state and over a finite horizon, against the analytical law.
     */
    public static void rewardModelMm1k() {
        Node[] n = new Node[3];
        Network model = rewardModel("RewardExample", SchedStrategy.FCFS, 1, 3, n);
        final Queue queue = (Queue) n[1];
        final OpenClass oclass = new OpenClass(model, "Class1", 0);
        ((Source) n[0]).setArrival(oclass, new Exp(2.0));
        queue.setService(oclass, new Exp(3.0));
        model.link(Network.serialRouting(n[0], n[1], n[2]));

        final int c = model.getJobClassIndex(oclass);
        model.setReward("QueueLength", Reward.queueLength(queue, oclass));
        model.setReward("Utilization", Reward.utilization(queue, oclass));
        model.setReward("BlockingProb", Reward.blocking(queue));
        model.setReward("QueueCost", new RewardFunction() {
            private static final long serialVersionUID = 1L;

            public double compute(Matrix state, NetworkStruct sn) {
                double jobs = at(state, sn, queue, c);
                return jobs * jobs;
            }
        });

        SolverCTMC solver = new SolverCTMC(model);
        reportSteadyState(solver);

        Print.section("CTMC transient, timespan [0, 5]");
        SolverOptions topt = SolverCTMC.defaultOptions();
        topt.timespan = new double[]{0.0, 5.0};
        SolverCTMC tran = new SolverCTMC(model, topt);
        Map<String, double[]> Rt = tran.getTranReward();
        int points = 0;
        for (String name : solver.getRewardNames()) {
            points = Math.max(points, Rt.get(name).length);
        }
        Print.kv("Time points", points);
        for (String name : solver.getRewardNames()) {
            double[] series = Rt.get(name);
            System.out.printf("%-24s E[r(X(0))] = %12.6f  E[r(X(T))] = %12.6f%n", name, series[0],
                    series[series.length - 1]);
        }

        // The analytical comparison, at the model's own capacity K = 3.
        Print.section("M/M/1/K analytical");
        double rho = 2.0 / 3.0;
        int kbuf = 3;
        double[] pi = mm1kPi(rho, kbuf);
        double L = 0, cost = 0;
        for (int j = 0; j <= kbuf; j++) {
            L += j * pi[j];
            cost += (double) j * j * pi[j];
        }
        Map<String, Double> R = solver.getAvgReward();
        compare("QueueLength", R.get("QueueLength"), L);
        compare("Utilization", R.get("Utilization"), 1.0 - pi[0]);
        compare("BlockingProb", R.get("BlockingProb"), pi[kbuf]);
        compare("QueueCost", R.get("QueueCost"), cost);
    }

    /** {@code reward_model_templates.py}: the three reward templates on an M/M/1/10. */
    public static void rewardModelTemplates() {
        Node[] n = new Node[3];
        Network model = rewardModel("RewardTemplatesExample", SchedStrategy.FCFS, 1, 10, n);
        Queue queue = (Queue) n[1];
        OpenClass oclass = new OpenClass(model, "Class1", 0);
        ((Source) n[0]).setArrival(oclass, new Exp(1.5));
        queue.setService(oclass, new Exp(2.0));
        model.link(Network.serialRouting(n[0], n[1], n[2]));

        model.setReward("QueueLength", Reward.queueLength(queue));
        model.setReward("QueueLength_Class1", Reward.queueLength(queue, oclass));
        model.setReward("Utilization", Reward.utilization(queue));
        model.setReward("Utilization_Class1", Reward.utilization(queue, oclass));
        model.setReward("BlockingProb", Reward.blocking(queue));

        SolverCTMC solver = new SolverCTMC(model);
        reportSteadyState(solver);

        Print.section("M/M/1/K analytical");
        double rho = 1.5 / 2.0;
        int kbuf = 10;
        double[] pi = mm1kPi(rho, kbuf);
        double L = 0;
        for (int j = 0; j <= kbuf; j++) {
            L += j * pi[j];
        }
        Map<String, Double> R = solver.getAvgReward();
        compare("QueueLength", R.get("QueueLength"), L);
        compare("Utilization", R.get("Utilization"), 1.0 - pi[0]);
        compare("BlockingProb", R.get("BlockingProb"), pi[kbuf]);
    }

    /** {@code reward_model_aggregation.py}: the aggregation operations of a state view. */
    public static void rewardModelAggregation() {
        Node[] n = new Node[3];
        Network model = rewardModel("RewardAggregationExample", SchedStrategy.FCFS, 1, 4, n);
        final Queue queue = (Queue) n[1];
        OpenClass c1 = new OpenClass(model, "HighPriority", 0);
        OpenClass c2 = new OpenClass(model, "LowPriority", 0);
        ((Source) n[0]).setArrival(c1, new Exp(1.0));
        ((Source) n[0]).setArrival(c2, new Exp(0.8));
        queue.setService(c1, new Exp(3.0));
        queue.setService(c2, new Exp(3.0));
        model.link(Network.serialRouting(model.getClasses(), n[0], n[1], n[2]));

        final int i1 = model.getJobClassIndex(c1);
        final int i2 = model.getJobClassIndex(c2);
        model.setReward("TotalJobs", Reward.queueLength(queue));
        model.setReward("MaxClass", new RewardFunction() {
            private static final long serialVersionUID = 1L;

            public double compute(Matrix s, NetworkStruct sn) {
                return Math.max(at(s, sn, queue, i1), at(s, sn, queue, i2));
            }
        });
        model.setReward("ClassCount", new RewardFunction() {
            private static final long serialVersionUID = 1L;

            public double compute(Matrix s, NetworkStruct sn) {
                return (at(s, sn, queue, i1) > 0 ? 1.0 : 0.0)
                        + (at(s, sn, queue, i2) > 0 ? 1.0 : 0.0);
            }
        });
        model.setReward("HP_Jobs", Reward.queueLength(queue, c1));
        model.setReward("LP_Jobs", Reward.queueLength(queue, c2));
        model.setReward("WeightedLoad", new RewardFunction() {
            private static final long serialVersionUID = 1L;

            public double compute(Matrix s, NetworkStruct sn) {
                return 2.0 * at(s, sn, queue, i1) + at(s, sn, queue, i2);
            }
        });

        reportSteadyState(new SolverCTMC(model));
    }

    /** {@code reward_model_multiclass.py}: per-class rewards at a two-server PS station. */
    public static void rewardModelMulticlass() {
        Node[] n = new Node[3];
        Network model = rewardModel("MultiClassRewardExample", SchedStrategy.PS, 2, 6, n);
        final Queue queue = (Queue) n[1];
        OpenClass ci = new OpenClass(model, "Interactive", 0);
        OpenClass cb = new OpenClass(model, "Batch", 0);
        ((Source) n[0]).setArrival(ci, new Exp(2.0));
        ((Source) n[0]).setArrival(cb, new Exp(1.5));
        queue.setService(ci, new Exp(0.5));
        queue.setService(cb, new Exp(1.0));
        model.link(Network.serialRouting(model.getClasses(), n[0], n[1], n[2]));

        final int i1 = model.getJobClassIndex(ci);
        final int i2 = model.getJobClassIndex(cb);
        model.setReward("Interactive_QLen", Reward.queueLength(queue, ci));
        model.setReward("Interactive_Util", Reward.utilization(queue, ci));
        model.setReward("Batch_QLen", Reward.queueLength(queue, cb));
        model.setReward("Batch_Util", Reward.utilization(queue, cb));
        model.setReward("Total_QLen", Reward.queueLength(queue));
        model.setReward("Total_Util", Reward.utilization(queue));
        model.setReward("Interactive_Ratio", new RewardFunction() {
            private static final long serialVersionUID = 1L;

            public double compute(Matrix s, NetworkStruct sn) {
                return at(s, sn, queue, i1) / Math.max(at(s, sn, queue, i2), 0.001);
            }
        });
        model.setReward("Weighted_Cost", new RewardFunction() {
            private static final long serialVersionUID = 1L;

            public double compute(Matrix s, NetworkStruct sn) {
                return 3.0 * at(s, sn, queue, i1) + at(s, sn, queue, i2);
            }
        });
        model.setReward("Fairness", new RewardFunction() {
            private static final long serialVersionUID = 1L;

            public double compute(Matrix s, NetworkStruct sn) {
                return (at(s, sn, queue, i1) > 0 && at(s, sn, queue, i2) > 0) ? 1.0 : 0.0;
            }
        });

        SolverOptions opt = SolverCTMC.defaultOptions();
        opt.cutoff = new Matrix(1, 1);
        opt.cutoff.set(0, 0, 6.0);
        SolverCTMC solver = new SolverCTMC(model, opt);
        reportSteadyState(solver);

        Print.section("Analysis");
        double lambdaInt = 2.0;
        double muInt = 2.0;
        double lambdaBatch = 1.5;
        double muBatch = 1.0;
        double c = 2.0;
        Map<String, Double> R = solver.getAvgReward();
        Print.kv("Servers", c);
        Print.kv("Total utilization", lambdaInt / (c * muInt) + lambdaBatch / (c * muBatch));
        if (R.get("Total_QLen") > 0) {
            Print.kv("Interactive share (%)", 100.0 * R.get("Interactive_QLen") / R.get("Total_QLen"));
            Print.kv("Batch share (%)", 100.0 * R.get("Batch_QLen") / R.get("Total_QLen"));
        }
        Print.kv("Interactive resp. time", R.get("Interactive_QLen") / lambdaInt);
        Print.kv("Batch resp. time", R.get("Batch_QLen") / lambdaBatch);
    }
}
