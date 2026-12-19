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
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Exp;
import jline.solvers.fluid.FLD;
import jline.solvers.mva.MVA;
import jline.solvers.ssa.SSA;

/**
 * The three multi-chain class-switching networks, transcribed for the JAVA row.
 *
 * <p>Each was a NAMED SKIP: the golden exists and every other codebase answers
 * it, but the JAR carried no model of that name. THE TABLE MATTERS AS MUCH AS
 * THE SOLVER here -- two of the three references print
 * {@code getAvgChainTable}, so their goldens hold per-CHAIN rows, and asking for
 * the per-class table instead compares a different key space and checks nothing.
 */
public final class MultichainTwins {

    private static final String GROUP = "basic/multichainQN";

    private MultichainTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        put(reg, "cqn_multichain_cs", new ParityExample.Body() {
            public void run() {
                Network model = cqnMultichainCs();
                new MVA(model).getAvgChainTable().print();
                model.reset();
                new SSA(model, "seed", 23000, "samples", 200000).getAvgChainTable().print();
            }
        });
        put(reg, "oqn_multichain_cs", new ParityExample.Body() {
            public void run() {
                Network model = oqnMultichainCs();
                new MVA(model).getAvgTable().print();
                model.reset();
                new FLD(model).getAvgTable().print();
                model.reset();
                new SSA(model, "seed", 23000).getAvgTable().print();
            }
        });
        put(reg, "mqn_multichain_cs", new ParityExample.Body() {
            public void run() {
                Network model = mqnMultichainCs();
                new MVA(model, "seed", 23000).getAvgChainTable().print();
                model.reset();
                new SSA(model, "cutoff", 5, "seed", 23000).getAvgChainTable().print();
            }
        });
    }

    private static void put(Map<String, ParityExample> reg, String name, ParityExample.Body body) {
        if (!reg.containsKey(name)) {
            reg.put(name, new ParityExample(GROUP, name, body));
        }
    }


    /** Transcribed line for line from {@code python/examples/.../cqn_multichain_cs.py}. */
    private static Network cqnMultichainCs() {
        Network model = new Network("cqn_multichain");
        Delay n0 = new Delay(model, "ThinkingTime");
        Queue n1 = new Queue(model, "WebServer", SchedStrategy.FCFS);
        Queue n2 = new Queue(model, "AppServer", SchedStrategy.PS);
        Queue n3 = new Queue(model, "DataServer", SchedStrategy.FCFS);
        ClosedClass c0 = new ClosedClass(model, "HighPriorityA", 2, n0);
        ClosedClass c1 = new ClosedClass(model, "HighPriorityB", 1, n0);
        ClosedClass c2 = new ClosedClass(model, "RegularA", 3, n0);
        ClosedClass c3 = new ClosedClass(model, "RegularB", 2, n0);
        ClosedClass c4 = new ClosedClass(model, "Background", 2, n0);
        n0.setService(c0, Exp.fitMean(1.5));
        n0.setService(c1, Exp.fitMean(1.6));
        n0.setService(c2, Exp.fitMean(2.0));
        n0.setService(c3, Exp.fitMean(2.1));
        n0.setService(c4, Exp.fitMean(3.0));
        n1.setService(c0, Exp.fitMean(0.4));
        n1.setService(c1, Exp.fitMean(0.42));
        n1.setService(c2, Exp.fitMean(0.5));
        n1.setService(c3, Exp.fitMean(0.52));
        n1.setService(c4, Exp.fitMean(0.8));
        n2.setService(c0, Exp.fitMean(0.7));
        n2.setService(c1, Exp.fitMean(0.75));
        n2.setService(c2, Exp.fitMean(0.9));
        n2.setService(c3, Exp.fitMean(0.95));
        n2.setService(c4, Exp.fitMean(1.2));
        n3.setService(c0, Exp.fitMean(0.5));
        n3.setService(c1, Exp.fitMean(0.52));
        n3.setService(c2, Exp.fitMean(0.6));
        n3.setService(c3, Exp.fitMean(0.62));
        n3.setService(c4, Exp.fitMean(1.0));
        RoutingMatrix P = model.initRoutingMatrix();
        P.set(c0, c0, n0, n1, 1.0);
        P.set(c0, c0, n1, n2, 0.7);
        P.set(c0, c1, n1, n2, 0.3);
        P.set(c0, c0, n2, n3, 1.0);
        P.set(c0, c0, n3, n0, 1.0);
        P.set(c1, c1, n0, n1, 1.0);
        P.set(c1, c1, n1, n2, 0.75);
        P.set(c1, c0, n1, n2, 0.25);
        P.set(c1, c1, n2, n3, 1.0);
        P.set(c1, c1, n3, n0, 1.0);
        P.set(c2, c2, n0, n1, 1.0);
        P.set(c2, c2, n1, n2, 0.65);
        P.set(c2, c3, n1, n2, 0.35);
        P.set(c2, c2, n2, n3, 1.0);
        P.set(c2, c2, n3, n0, 1.0);
        P.set(c3, c3, n0, n1, 1.0);
        P.set(c3, c3, n1, n2, 0.7);
        P.set(c3, c2, n1, n2, 0.3);
        P.set(c3, c3, n2, n3, 1.0);
        P.set(c3, c3, n3, n0, 1.0);
        P.set(c4, c4, n0, n1, 1.0);
        P.set(c4, c4, n1, n2, 1.0);
        P.set(c4, c4, n2, n3, 1.0);
        P.set(c4, c4, n3, n0, 1.0);
        model.link(P);
        return model;
    }

    /** Transcribed line for line from {@code python/examples/.../oqn_multichain_cs.py}. */
    private static Network oqnMultichainCs() {
        Network model = new Network("oqn_multichain");
        Source n0 = new Source(model, "RequestSource");
        Queue n1 = new Queue(model, "Router", SchedStrategy.FCFS);
        Queue n2 = new Queue(model, "WebCache", SchedStrategy.PS);
        Queue n3 = new Queue(model, "AppServer", SchedStrategy.FCFS);
        Queue n4 = new Queue(model, "DataServer", SchedStrategy.PS);
        Sink n5 = new Sink(model, "ResponseSink");
        OpenClass c0 = new OpenClass(model, "InteractiveA", 0);
        OpenClass c1 = new OpenClass(model, "InteractiveB", 0);
        OpenClass c2 = new OpenClass(model, "BatchA", 0);
        OpenClass c3 = new OpenClass(model, "BatchB", 0);
        OpenClass c4 = new OpenClass(model, "RealTime", 0);
        n1.setService(c0, Exp.fitMean(0.15));
        n1.setService(c1, Exp.fitMean(0.18));
        n1.setService(c2, Exp.fitMean(0.2));
        n1.setService(c3, Exp.fitMean(0.22));
        n1.setService(c4, Exp.fitMean(0.1));
        n2.setService(c0, Exp.fitMean(0.3));
        n2.setService(c1, Exp.fitMean(0.35));
        n2.setService(c2, Exp.fitMean(1.0));
        n2.setService(c3, Exp.fitMean(1.2));
        n2.setService(c4, Exp.fitMean(0.2));
        n3.setService(c0, Exp.fitMean(0.5));
        n3.setService(c1, Exp.fitMean(0.6));
        n3.setService(c2, Exp.fitMean(1.5));
        n3.setService(c3, Exp.fitMean(1.8));
        n3.setService(c4, Exp.fitMean(0.3));
        n4.setService(c0, Exp.fitMean(0.4));
        n4.setService(c1, Exp.fitMean(0.45));
        n4.setService(c2, Exp.fitMean(0.8));
        n4.setService(c3, Exp.fitMean(1.0));
        n4.setService(c4, Exp.fitMean(0.25));
        n0.setArrival(c0, new Exp(0.3));
        n0.setArrival(c1, new Exp(0.1));
        n0.setArrival(c2, new Exp(0.15));
        n0.setArrival(c3, new Exp(0.12));
        n0.setArrival(c4, new Exp(0.2));
        RoutingMatrix P = model.initRoutingMatrix();
        P.set(c0, c0, n0, n1, 1);
        P.set(c0, c0, n1, n2, 0.6);
        P.set(c0, c1, n1, n2, 0.4);
        P.set(c0, c0, n2, n3, 1);
        P.set(c0, c0, n3, n4, 1);
        P.set(c0, c0, n4, n5, 1);
        P.set(c1, c1, n0, n1, 1);
        P.set(c1, c1, n1, n2, 0.7);
        P.set(c1, c0, n1, n2, 0.3);
        P.set(c1, c1, n2, n3, 1);
        P.set(c1, c1, n3, n4, 1);
        P.set(c1, c1, n4, n5, 1);
        P.set(c2, c2, n0, n1, 1);
        P.set(c2, c2, n1, n2, 0.5);
        P.set(c2, c3, n1, n2, 0.5);
        P.set(c2, c2, n2, n3, 1);
        P.set(c2, c2, n3, n4, 1);
        P.set(c2, c2, n4, n5, 1);
        P.set(c3, c3, n0, n1, 1);
        P.set(c3, c3, n1, n2, 0.6);
        P.set(c3, c2, n1, n2, 0.4);
        P.set(c3, c3, n2, n3, 1);
        P.set(c3, c3, n3, n4, 1);
        P.set(c3, c3, n4, n5, 1);
        P.set(c4, c4, n0, n1, 1);
        P.set(c4, c4, n1, n2, 1);
        P.set(c4, c4, n2, n3, 1);
        P.set(c4, c4, n3, n4, 1);
        P.set(c4, c4, n4, n5, 1);
        model.link(P);
        return model;
    }

    /** Transcribed line for line from {@code python/examples/.../mqn_multichain_cs.py}. */
    private static Network mqnMultichainCs() {
        Network model = new Network("mqn_multichain");
        Delay n0 = new Delay(model, "ThinkingTime");
        Queue n1 = new Queue(model, "WebServer", SchedStrategy.FCFS);
        Queue n2 = new Queue(model, "AppServer", SchedStrategy.PS);
        Queue n3 = new Queue(model, "DataServer", SchedStrategy.FCFS);
        Source n4 = new Source(model, "Source");
        Sink n5 = new Sink(model, "Sink");
        ClosedClass c0 = new ClosedClass(model, "InteractiveA", 3, n0);
        ClosedClass c1 = new ClosedClass(model, "InteractiveB", 2, n0);
        OpenClass c2 = new OpenClass(model, "BatchA", 0);
        OpenClass c3 = new OpenClass(model, "BatchB", 0);
        OpenClass c4 = new OpenClass(model, "ExternalLoad", 0);
        n0.setService(c0, Exp.fitMean(1.5));
        n0.setService(c1, Exp.fitMean(2.0));
        n1.setService(c0, Exp.fitMean(0.4));
        n1.setService(c1, Exp.fitMean(0.5));
        n1.setService(c2, Exp.fitMean(0.3));
        n1.setService(c3, Exp.fitMean(0.35));
        n1.setService(c4, Exp.fitMean(0.2));
        n2.setService(c0, Exp.fitMean(0.8));
        n2.setService(c1, Exp.fitMean(1.0));
        n2.setService(c2, Exp.fitMean(0.6));
        n2.setService(c3, Exp.fitMean(0.7));
        n2.setService(c4, Exp.fitMean(0.5));
        n3.setService(c0, Exp.fitMean(0.5));
        n3.setService(c1, Exp.fitMean(0.6));
        n3.setService(c2, Exp.fitMean(1.2));
        n3.setService(c3, Exp.fitMean(1.5));
        n3.setService(c4, Exp.fitMean(0.8));
        n4.setArrival(c2, new Exp(0.1));
        n4.setArrival(c3, new Exp(0.05));
        n4.setArrival(c4, new Exp(0.05));
        RoutingMatrix P = model.initRoutingMatrix();
        P.set(c0, c0, n0, n1, 1.0);
        P.set(c0, c0, n1, n2, 0.7);
        P.set(c0, c1, n1, n2, 0.3);
        P.set(c0, c0, n2, n3, 1.0);
        P.set(c0, c0, n3, n0, 1.0);
        P.set(c1, c1, n0, n1, 1.0);
        P.set(c1, c1, n1, n2, 0.8);
        P.set(c1, c0, n1, n2, 0.2);
        P.set(c1, c1, n2, n3, 1.0);
        P.set(c1, c1, n3, n0, 1.0);
        P.set(c2, c2, n4, n1, 1.0);
        P.set(c2, c2, n1, n2, 0.6);
        P.set(c2, c3, n1, n2, 0.4);
        P.set(c2, c2, n2, n3, 1.0);
        P.set(c2, c2, n3, n5, 1.0);
        P.set(c3, c3, n4, n1, 1.0);
        P.set(c3, c3, n1, n2, 0.7);
        P.set(c3, c2, n1, n2, 0.3);
        P.set(c3, c3, n2, n3, 1.0);
        P.set(c3, c3, n3, n5, 1.0);
        P.set(c4, c4, n4, n1, 1.0);
        P.set(c4, c4, n1, n2, 1.0);
        P.set(c4, c4, n2, n3, 1.0);
        P.set(c4, c4, n3, n5, 1.0);
        model.link(P);
        return model;
    }

}
