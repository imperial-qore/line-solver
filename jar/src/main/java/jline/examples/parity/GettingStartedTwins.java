/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.Map;

import jline.lang.ClosedClass;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.RoutingMatrix;
import jline.lang.constant.ReplacementStrategy;
import jline.lang.constant.RoutingStrategy;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Cache;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Router;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Erlang;
import jline.lang.processes.Exp;
import jline.lang.processes.Immediate;
import jline.lang.processes.Zipf;
import jline.solvers.ctmc.CTMC;
import jline.solvers.ldes.LDES;
import jline.solvers.nc.NC;
import jline.solvers.ssa.SSA;

/**
 * Twins for the {@code gettingstarted} tutorials the JAR did not carry.
 *
 * <p>Each mirrors its reference notebook block for block, including the seed and
 * run length of every simulated solve: the golden for a stochastic row IS that
 * run, so a row simulated for a different number of samples is a different
 * measurement of the same model rather than a disagreement about it.
 */
public final class GettingStartedTwins {

    private static final String GROUP = "gettingstarted";

    private GettingStartedTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        put(reg, "tut01_mm1_basics", new ParityExample.Body() {
            public void run() {
                new LDES(mm1(), "seed", 23000, "samples", 10000).getAvgTable().print();
            }
        });
        put(reg, "tut03_repairmen", new ParityExample.Body() {
            public void run() {
                new CTMC(repairmen()).getAvgTable().print();
            }
        });
        put(reg, "tut04_lb_routing", new ParityExample.Body() {
            public void run() {
                // The reference solves the SAME model twice, RAND then round robin,
                // and prints both tables under the LDES banner.
                Network model = loadBalancer(RoutingStrategy.RAND);
                new LDES(model, "seed", 23000, "samples", 10000).getAvgTable().print();
                Network rr = loadBalancer(RoutingStrategy.RROBIN);
                new LDES(rr, "seed", 23000, "samples", 10000).getAvgTable().print();
            }
        });
        put(reg, "tut05_completes_flag", new ParityExample.Body() {
            public void run() {
                Network model = completesFlag();
                new NC(model).getAvgTable().print();
                // The system tables the reference prints afterwards carry no metric
                // any golden holds, so they are left to the reference.
            }
        });
        put(reg, "tut06_cache_lru_zipf", new ParityExample.Body() {
            public void run() {
                new SSA(cacheLruZipf(), "samples", 100000, "seed", 23000, "method", "serial")
                        .getAvgTable().print();
            }
        });
    }

    private static void put(Map<String, ParityExample> reg, String name, ParityExample.Body body) {
        if (!reg.containsKey(name)) {
            reg.put(name, new ParityExample(GROUP, name, body));
        }
    }

    // ---------------------------------------------------------------- models

    /** The three-node M/M/1 of tutorial 1. */
    private static Network mm1() {
        Network model = new Network("M/M/1");
        Source source = new Source(model, "Source");
        Queue queue = new Queue(model, "Queue", SchedStrategy.FCFS);
        Sink sink = new Sink(model, "Sink");
        OpenClass jobclass = new OpenClass(model, "Class1");
        source.setArrival(jobclass, new Exp(1.0));
        queue.setService(jobclass, new Exp(2.0));
        model.link(Network.serialRouting(source, queue, sink));
        return model;
    }

    /** Three machines cycling between a delay and a two-server repair queue. */
    private static Network repairmen() {
        Network model = new Network("MRP");
        Delay delay = new Delay(model, "WorkingState");
        Queue queue = new Queue(model, "RepairQueue", SchedStrategy.FCFS);
        queue.setNumberOfServers(2);
        ClosedClass cclass = new ClosedClass(model, "Machines", 3, delay);
        delay.setService(cclass, new Exp(0.5));
        queue.setService(cclass, new Exp(4.0));
        model.link(Network.serialRouting(delay, queue));
        return model;
    }

    /** Source, router, two PS queues, sink, under the given dispatching rule. */
    private static Network loadBalancer(RoutingStrategy dispatching) {
        Network model = new Network("RRLB");
        Source source = new Source(model, "Source");
        Router lb = new Router(model, "LB");
        Queue queue1 = new Queue(model, "Queue1", SchedStrategy.PS);
        Queue queue2 = new Queue(model, "Queue2", SchedStrategy.PS);
        Sink sink = new Sink(model, "Sink");
        OpenClass oclass = new OpenClass(model, "Class1");
        source.setArrival(oclass, new Exp(1.0));
        queue1.setService(oclass, new Exp(2.0));
        queue2.setService(oclass, new Exp(2.0));
        model.addLink(source, lb);
        model.addLink(lb, queue1);
        model.addLink(lb, queue2);
        model.addLink(queue1, sink);
        model.addLink(queue2, sink);
        lb.setRouting(oclass, dispatching);
        return model;
    }

    /** One queue, three classes that switch round the cycle, one job in class 1. */
    private static Network completesFlag() {
        Network model = new Network("RL");
        Queue queue = new Queue(model, "Queue", SchedStrategy.FCFS);
        int k = 3;
        int[] n = {1, 0, 0};
        ClosedClass[] jobclass = new ClosedClass[k];
        for (int i = 0; i < k; i++) {
            jobclass[i] = new ClosedClass(model, "Class" + (i + 1), n[i], queue);
            queue.setService(jobclass[i], Erlang.fitMeanAndOrder(1 + i, 2));
        }
        RoutingMatrix P = model.initRoutingMatrix();
        P.set(jobclass[0], jobclass[1], queue, queue, 1.0);
        P.set(jobclass[1], jobclass[2], queue, queue, 1.0);
        P.set(jobclass[2], jobclass[0], queue, queue, 1.0);
        model.link(P);
        return model;
    }

    /** A 1000-item, 50-slot LRU cache read with a Zipf(1.4) popularity. */
    private static Network cacheLruZipf() {
        Network model = new Network("Model");
        Delay clientDelay = new Delay(model, "Client");
        Cache cacheNode = new Cache(model, "Cache", 1000, 50, ReplacementStrategy.LRU);
        Delay cacheDelay = new Delay(model, "CacheDelay");

        ClosedClass clientClass = new ClosedClass(model, "ClientClass", 1, clientDelay, 0);
        ClosedClass hitClass = new ClosedClass(model, "HitClass", 0, clientDelay, 0);
        ClosedClass missClass = new ClosedClass(model, "MissClass", 0, clientDelay, 0);

        clientDelay.setService(clientClass, new Immediate());
        cacheDelay.setService(hitClass, Exp.fitMean(0.2));
        cacheDelay.setService(missClass, Exp.fitMean(1.0));

        cacheNode.setRead(clientClass, new Zipf(1.4, 1000));
        cacheNode.setHitClass(clientClass, hitClass);
        cacheNode.setMissClass(clientClass, missClass);

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(clientClass, clientClass, clientDelay, cacheNode, 1.0);
        P.set(hitClass, hitClass, cacheNode, cacheDelay, 1.0);
        P.set(missClass, missClass, cacheNode, cacheDelay, 1.0);
        P.set(hitClass, clientClass, cacheDelay, clientDelay, 1.0);
        P.set(missClass, clientClass, cacheDelay, clientDelay, 1.0);
        model.link(P);
        return model;
    }
}
