/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.Map;

import jline.gen.Cluster;
import jline.lang.ClosedClass;
import jline.lang.OpenClass;
import jline.lang.Network;
import jline.lang.RoutingMatrix;
import jline.lang.constant.DropStrategy;
import jline.lang.constant.RoutingStrategy;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Router;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Exp;
import jline.solvers.ctmc.CTMC;
import jline.solvers.mva.MVA;
import jline.solvers.nc.NC;
import jline.solvers.ssa.SSA;
import jline.solvers.ldes.LDES;
import jline.solvers.wrappers.jmt.JMT;
import jline.examples.java.advanced.PassAndSwapExample;

/**
 * Twins for the goldened networks the JAR's example gallery did not carry.
 *
 * <p>Each of these was one NAMED SKIP in the JAVA parity row: the golden exists,
 * every other codebase answers it, and the jar had no model of that name to run.
 * The model is transcribed from the reference script under
 * {@code python/examples/}, and the solvers are the ones that script runs, with
 * the method it pins -- a solver name is not an algorithm, and a row solved by a
 * different method is a different answer to the same model.
 */
public final class NetworkTwins {

    private NetworkTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        put(reg, "basic/closedQN", "cqn_bas_blocking", new ParityExample.Body() {
            public void run() {
                // The BAS drop rule is served by the Smith queue decomposition; MVA's
                // default routes there too, but the reference pins it.
                new MVA(cqnBasBlocking(), "method", "sqd").getAvgTable().print();
            }
        });
        put(reg, "basic/closedQN", "cqn_lcfs_multiclass", new ParityExample.Body() {
            public void run() {
                Network model = cqnLcfsMulticlass();
                new MVA(model, "method", "exact").getAvgTable().print();
                model.reset();
                new CTMC(model).getAvgTable().print();
            }
        });
        put(reg, "basic/closedQN", "cqn_multiserver_nc", new ParityExample.Body() {
            public void run() {
                Network model = cqnMultiserverNc();
                new CTMC(model).getAvgTable().print();
                model.reset();
                new MVA(model).getAvgTable().print();
                model.reset();
                new NC(model, "method", "exact").getAvgTable().print();
            }
        });
        put(reg, "advanced/dispatching", "dispatch_closed", new ParityExample.Body() {
            public void run() {
                // The reference builds the cluster TWICE and gives each solver its own
                // model, which is what keeps the simulated row independent of the
                // exact one; the golden holds both.
                Cluster cluster = new Cluster().setNumStations(3).setServiceRate(1.0)
                        .setScheduling(SchedStrategy.PS).setClosed(10, 1.0);
                new MVA(cluster.build()).getAvgTable().print();
                new SSA(cluster.build(), "seed", 23000, "samples", 20000).getAvgTable().print();
            }
        });
        put(reg, "advanced/dispatching", "dispatch_open", new ParityExample.Body() {
            public void run() {
                Cluster cluster = new Cluster().setNumStations(3).setArrivalRate(0.4)
                        .setServiceRate(1.0).setScheduling(SchedStrategy.PS);
                Network model = cluster.build();
                new MVA(model).getAvgTable().print();
                model.reset();
                new SSA(model, "seed", 23000, "samples", 20000).getAvgTable().print();
            }
        });
        // The pass-and-swap models and their CTMC cutoffs already live in
        // PassAndSwapExample, transcribed from these same references.
        put(reg, "advanced/passAndSwap", "pas_mmk", new ParityExample.Body() {
            public void run() {
                PassAndSwapExample.pas_mmk().print();
            }
        });
        put(reg, "advanced/passAndSwap", "pas_selfloop", new ParityExample.Body() {
            public void run() {
                PassAndSwapExample.pas_selfloop().print();
            }
        });
        put(reg, "advanced/passAndSwap", "pas_compatibility_5class", new ParityExample.Body() {
            public void run() {
                PassAndSwapExample.pas_compatibility_5class().print();
            }
        });
        put(reg, "advanced/stateDepRouting", "sdroute_jsq", new ParityExample.Body() {
            public void run() {
                Network model = sdrouteJsq();
                new JMT(model, "seed", 23000).getAvgNodeTable().print();
                model.reset();
                new LDES(model, "seed", 23000).getAvgNodeTable().print();
            }
        });
    }

    private static void put(Map<String, ParityExample> reg, String group, String name,
                            ParityExample.Body body) {
        if (!reg.containsKey(name)) {
            reg.put(name, new ParityExample(group, name, body));
        }
    }

    // ---------------------------------------------------------------- models

    /** Two FCFS queues, the second with a one-job buffer and BAS blocking. */
    private static Network cqnBasBlocking() {
        Network model = new Network("cqn_bas_blocking");
        Queue queue1 = new Queue(model, "Queue1", SchedStrategy.FCFS);
        Queue queue2 = new Queue(model, "Queue2", SchedStrategy.FCFS);
        ClosedClass jobclass = new ClosedClass(model, "Class1", 2, queue1, 0);
        queue1.setService(jobclass, new Exp(1.0));
        queue2.setService(jobclass, new Exp(0.8));
        queue2.setCap(1);
        queue1.setDropRule(jobclass, DropStrategy.BlockingAfterService);
        model.link(Network.serialRouting(queue1, queue2));
        return model;
    }

    /**
     * LCFS then LCFS-PR, three classes of one job each.
     *
     * <p>The rates are the reciprocals of the reference's mean matrix, station by
     * station: 1/1, 1/3, 1/5 at Queue1 and 1/2, 1/4, 1/6 at Queue2.
     */
    private static Network cqnLcfsMulticlass() {
        double[][] mu = {{1.0, 3.0, 5.0}, {2.0, 4.0, 6.0}};
        Network model = new Network("LCFS Multiclass Model");
        Queue queue1 = new Queue(model, "Queue1", SchedStrategy.LCFS);
        Queue queue2 = new Queue(model, "Queue2", SchedStrategy.LCFSPR);
        ClosedClass[] jobclass = new ClosedClass[mu[0].length];
        for (int r = 0; r < jobclass.length; r++) {
            jobclass[r] = new ClosedClass(model, "Class" + (r + 1), 1, queue1, 0);
        }
        for (int r = 0; r < jobclass.length; r++) {
            queue1.setService(jobclass[r], new Exp(1.0 / mu[0][r]));
            queue2.setService(jobclass[r], new Exp(1.0 / mu[1][r]));
        }
        RoutingMatrix P = model.initRoutingMatrix();
        for (int r = 0; r < jobclass.length; r++) {
            P.set(jobclass[r], jobclass[r], queue1, queue2, 1.0);
            P.set(jobclass[r], jobclass[r], queue2, queue1, 1.0);
        }
        model.link(P);
        return model;
    }

    /** Delay plus a three-server FCFS queue, five jobs. */
    private static Network cqnMultiserverNc() {
        Network model = new Network("model");
        Delay delay = new Delay(model, "Delay");
        Queue queue = new Queue(model, "Queue1", SchedStrategy.FCFS);
        queue.setNumberOfServers(3);
        ClosedClass jobclass = new ClosedClass(model, "Class1", 5, delay, 0);
        delay.setService(jobclass, Exp.fitMean(1.0));
        queue.setService(jobclass, Exp.fitMean(0.8));
        model.link(Network.serialRouting(delay, queue));
        return model;
    }

    /** Source, a join-the-shortest-queue router, three FCFS queues and a sink. */
    private static Network sdrouteJsq() {
        int n = 3;
        double rho = 0.7;
        double mu = 1.0;
        Network model = new Network("myModel");
        Source source = new Source(model, "Source");
        Router router = new Router(model, "Router");
        Queue[] queue = new Queue[n];
        for (int i = 0; i < n; i++) {
            queue[i] = new Queue(model, "Queue" + (i + 1), SchedStrategy.FCFS);
        }
        Sink sink = new Sink(model, "Sink");
        OpenClass oclass = new OpenClass(model, "Class1");
        source.setArrival(oclass, new Exp(n * rho * mu));
        for (int i = 0; i < n; i++) {
            queue[i].setService(oclass, new Exp(mu));
        }
        model.addLink(source, router);
        for (int i = 0; i < n; i++) {
            model.addLink(router, queue[i]);
            model.addLink(queue[i], sink);
        }
        router.setRouting(oclass, RoutingStrategy.JSQ);
        return model;
    }
}
