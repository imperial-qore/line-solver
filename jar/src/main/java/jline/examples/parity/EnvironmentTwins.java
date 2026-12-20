/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.Map;

import jline.VerboseLevel;
import jline.lang.ClosedClass;
import jline.lang.Environment;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.RoutingMatrix;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Exp;
import jline.solvers.SolverOptions;
import jline.solvers.env.ENV;
import jline.solvers.env.SolverENV;
import jline.solvers.fluid.FLD;
import jline.solvers.mva.MVA;

/**
 * Twins for the random-environment examples the JAR did not carry.
 *
 * <p>THE STAGE HORIZON AND THE FIXED-POINT TOLERANCE ARE PART OF THE GOLDEN
 * here. An environment couples TRANSIENT stage solves, so a row given the
 * engine's default horizon integrates a different question: on
 * {@code renv_node_breakdown}, whose reference states a horizon of
 * {@code [0, 1000]} and {@code iter_tol = 0.01}, a row left at the default
 * stopped after 16 iterations against the reference's 60 and answered QLen
 * 0.45886 where the golden holds 0.45924.
 *
 * <p>{@code renv_basic} and {@code tut12_random_env} are the same model under
 * two names, and both are multi-model examples: their golden holds the FIRST
 * table each solver produced, which for MVA is the first environment stage.
 */
public final class EnvironmentTwins {

    private EnvironmentTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        put(reg, "advanced/randomEnv", "renv_basic", new ParityExample.Body() {
            public void run() {
                fastSlowServer();
            }
        });
        put(reg, "gettingstarted", "tut12_random_env", new ParityExample.Body() {
            public void run() {
                fastSlowServer();
            }
        });
        put(reg, "advanced/randomEnv", "renv_node_breakdown", new ParityExample.Body() {
            public void run() {
                nodeBreakdown();
            }
        });
    }

    private static void put(Map<String, ParityExample> reg, String group, String name,
                            ParityExample.Body body) {
        if (!reg.containsKey(name)) {
            reg.put(name, new ParityExample(group, name, body));
        }
    }

    // ------------------------------------------------------- fast/slow server

    /** Five jobs cycling between a think time and a server whose rate the environment sets. */
    private static Network fastSlowBase(double serviceRate) {
        Network model = new Network("BaseModel");
        Delay delay = new Delay(model, "ThinkTime");
        Queue queue = new Queue(model, "Fast/Slow Server", SchedStrategy.FCFS);
        ClosedClass jobclass = new ClosedClass(model, "Jobs", 5, delay);
        delay.setService(jobclass, new Exp(1.0));
        queue.setService(jobclass, new Exp(serviceRate));
        model.link(Network.serialRouting(delay, queue));
        return model;
    }

    /**
     * The environment-averaged fluid solve, then each stage on its own by MVA.
     *
     * <p>The reference builds one base model and copies it per stage; the JAR has
     * no network copy, so each stage is built at its own rate, which is the same
     * network.
     */
    private static void fastSlowServer() {
        Environment env = new Environment("ServerModes", 2);
        env.addStage(0, "Fast", "operational", fastSlowBase(4.0));
        env.addStage(1, "Slow", "degraded", fastSlowBase(1.0));
        env.addTransition(0, 1, new Exp(0.5));
        env.addTransition(1, 0, new Exp(1.0));

        SolverOptions opt = SolverENV.defaultOptions();
        opt.iter_max = 50;
        opt.iter_tol = 0.01;
        opt.verbose = VerboseLevel.SILENT;
        ENV solver = new ENV(env, new jline.solvers.ln.SolverFactory() {
            public jline.solvers.NetworkSolver at(Network model) {
                return new FLD(model, "timespan", new double[]{0, 100},
                        "verbose", VerboseLevel.SILENT);
            }
        }, opt);
        solver.getAvgTable().print();

        // Each stage standalone: the golden holds the FIRST of these.
        for (int e = 0; e < env.getEnsemble().size(); e++) {
            new MVA((Network) env.getEnsemble().get(e)).getAvgTable().print();
        }
    }

    // ------------------------------------------------------- node breakdown

    /** An open M/M/1 whose server the environment breaks down and repairs. */
    private static void nodeBreakdown() {
        Network model = new Network("ServerWithFailures");
        Source source = new Source(model, "Arrivals");
        Queue queue = new Queue(model, "Server", SchedStrategy.FCFS);
        Sink sink = new Sink(model, "Departures");
        OpenClass jobclass = new OpenClass(model, "Jobs");
        source.setArrival(jobclass, new Exp(0.8));
        queue.setService(jobclass, new Exp(2.0));
        queue.setNumberOfServers(1);
        RoutingMatrix P = model.initRoutingMatrix();
        P.set(jobclass, jobclass, source, queue, 1.0);
        P.set(jobclass, jobclass, queue, sink, 1.0);
        model.link(P);

        Environment env = new Environment("ServerEnv", 2);
        env.addNodeFailureRepair(model, "Server", new Exp(0.1), new Exp(1.0), new Exp(0.5));
        env.init();

        SolverOptions opt = SolverENV.defaultOptions();
        opt.iter_max = 100;
        opt.iter_tol = 0.01;
        ENV solver = new ENV(env, new jline.solvers.ln.SolverFactory() {
            public jline.solvers.NetworkSolver at(Network stage) {
                // The fluid solver needs a FINITE horizon for the transient stage
                // solves the environment couples; the reference states this one.
                return new FLD(stage, "timespan", new double[]{0, 1000});
            }
        }, opt);
        solver.getAvgTable().print();
    }
}
