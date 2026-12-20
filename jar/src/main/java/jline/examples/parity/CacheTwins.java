/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.Map;

import jline.examples.java.basic.CacheModel;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.RoutingMatrix;
import jline.lang.constant.ReplacementStrategy;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Cache;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.DiscreteSampler;
import jline.lang.processes.Exp;
import jline.lang.processes.Zipf;
import jline.solvers.NetworkSolver;
import jline.solvers.SolverOptions;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.ldes.SolverLDES;
import jline.solvers.mva.SolverMVA;
import jline.solvers.nc.SolverNC;
import jline.solvers.ssa.SolverSSA;
import jline.util.matrix.Matrix;

/**
 * {@code python/examples/basic/cacheModel/}: the replacement-policy comparison,
 * the refined mean-field cache, and the five retrieval systems (delayed hits).
 *
 * <p>THE RETRIEVAL MODELS ARE BUILT HERE rather than taken from
 * {@link jline.examples.java.basic.CacheRetrievalSystemModel}. Those builders
 * are parameterized over service-rate and routing MATRICES and therefore always
 * write a per-item override; four of the five reference scripts write NONE and
 * let {@code setRetrievalSystem} inherit the read class's service and topology,
 * which is a different model. A twin that is compared cell for cell against the
 * reference has to be the reference's model, so the scripts are transcribed.
 *
 * <p>WHAT THE PARSER READS differs per family: the replacement comparison is
 * one {@code policy: v1, v2, v3} line per policy ({@code parse_cache_comparison}),
 * the RMF example is its labelled hit/miss rates ({@code parse_cache_rmf}), and
 * the retrieval examples are the {@code getAvgCacheTable} the JAR prints under
 * each {@code SOLVER:} banner.
 */
public final class CacheTwins {

    private static final String GROUP = "basic/cacheModel";

    private CacheTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        put(reg, "cache_compare_replc", new ParityExample.Body() {
            public void run() throws Exception {
                cacheCompareReplc();
            }
        });
        put(reg, "cache_rmf_transient", new ParityExample.Body() {
            public void run() {
                CacheModel.cache_rmf_transient();
            }
        });
        put(reg, "retrieval_simple", new ParityExample.Body() {
            public void run() throws Exception {
                report(retrievalSimple());
            }
        });
        put(reg, "retrieval_default", new ParityExample.Body() {
            public void run() throws Exception {
                report(retrievalDefault());
            }
        });
        put(reg, "retrieval_chain", new ParityExample.Body() {
            public void run() throws Exception {
                report(retrievalChain());
            }
        });
        put(reg, "retrieval_ps", new ParityExample.Body() {
            public void run() throws Exception {
                report(retrievalPs());
            }
        });
        put(reg, "retrieval_routing", new ParityExample.Body() {
            public void run() throws Exception {
                // Keep 1e5: the SSA estimator's ~2.4% rel sd here is absorbed by a
                // widened gate on the golden cell, because 1e6 costs MATLAB ~4h a row.
                report(retrievalRouting());
            }
        });
    }

    private static void put(Map<String, ParityExample> reg, String name, ParityExample.Body body) {
        reg.put(name, new ParityExample(GROUP, name, body));
    }

    // -----------------------------------------------------------------------
    // cache_compare_replc
    // -----------------------------------------------------------------------

    /** The five-item two-level Zipf cache, at one replacement policy. */
    private static Network compareModel(ReplacementStrategy repl) {
        Network model = new Network("model");
        int n = 5;
        Matrix m = new Matrix("[2,1]");
        double alpha = 1.0;

        Source source = new Source(model, "Source");
        Cache cacheNode = new Cache(model, "Cache", n, m, repl);
        Sink sink = new Sink(model, "Sink");

        OpenClass jobClass = new OpenClass(model, "InitClass", 0);
        OpenClass hitClass = new OpenClass(model, "HitClass", 0);
        OpenClass missClass = new OpenClass(model, "MissClass", 0);

        source.setArrival(jobClass, new Exp(2));
        cacheNode.setRead(jobClass, new Zipf(alpha, n));
        cacheNode.setHitClass(jobClass, hitClass);
        cacheNode.setMissClass(jobClass, missClass);

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(jobClass, jobClass, source, cacheNode, 1.0);
        P.set(hitClass, hitClass, cacheNode, sink, 1.0);
        P.set(missClass, missClass, cacheNode, sink, 1.0);
        model.link(P);
        return model;
    }

    /** The cache node of a model built by {@link #compareModel}. */
    private static Cache cacheOf(Network model) {
        for (int i = 0; i < model.getNodes().size(); i++) {
            if (model.getNodes().get(i) instanceof Cache) {
                return (Cache) model.getNodes().get(i);
            }
        }
        throw new IllegalStateException("the model carries no Cache node");
    }

    /**
     * The hit ratio the solver left on the cache node, or NaN when it refused.
     *
     * <p>The reference guards each solve and records NaN on a refusal, and the
     * comparison line it prints is what the parity parser reads, so a solver
     * that cannot answer must leave a NaN in its column rather than remove the
     * column: {@code parse_cache_comparison} keys the values BY POSITION.
     */
    private static double hitRatioAfter(NetworkSolver solver, Cache cacheNode) {
        try {
            solver.getAvgNodeTable();
        } catch (RuntimeException e) {
            return Double.NaN;
        }
        Matrix hr = cacheNode.getHitRatio();
        return (hr == null || hr.isEmpty()) ? Double.NaN : hr.get(0);
    }

    /**
     * {@code cache_compare_replc.py}: the hit ratio of RR, FIFO and LRU under
     * the exact chain, MVA and the normalizing constants.
     */
    public static void cacheCompareReplc() throws Exception {
        ReplacementStrategy[] policies = new ReplacementStrategy[]{
                ReplacementStrategy.RR, ReplacementStrategy.FIFO, ReplacementStrategy.LRU};
        for (int s = 0; s < policies.length; s++) {
            Network model = compareModel(policies[s]);
            Cache cacheNode = cacheOf(model);

            SolverOptions copt = SolverCTMC.defaultOptions();
            copt.keep = false;
            copt.cutoff = new Matrix(1, 1);
            copt.cutoff.set(0, 0, 1.0);
            copt.verbose = jline.VerboseLevel.SILENT;
            double ctmc = hitRatioAfter(new SolverCTMC(model, copt), cacheNode);

            model.reset();
            SolverOptions mopt = SolverMVA.defaultOptions();
            mopt.verbose = jline.VerboseLevel.SILENT;
            double mva = hitRatioAfter(new SolverMVA(model, mopt), cacheNode);

            model.reset();
            SolverOptions nopt = SolverNC.defaultOptions();
            nopt.verbose = jline.VerboseLevel.SILENT;
            double nc = hitRatioAfter(new SolverNC(model, nopt), cacheNode);

            String policy = policies[s].toString().toLowerCase();
            // The golden files this line as three items under the policy's name:
            // item0 is the CTMC hit ratio, item1 MVA's, item2 NC's.
            jline.io.LineResultRecorder.scalar("CACHE", policy, "item0", ctmc);
            jline.io.LineResultRecorder.scalar("CACHE", policy, "item1", mva);
            jline.io.LineResultRecorder.scalar("CACHE", policy, "item2", nc);
            System.out.printf("%s: %.8f, %.8f, %.8f%n", policy, ctmc, mva, nc);
        }
    }

    // -----------------------------------------------------------------------
    // The retrieval systems
    // -----------------------------------------------------------------------

    /** The three classes every retrieval example declares, in the same order. */
    private static OpenClass[] retrievalClasses(Network model) {
        return new OpenClass[]{
                new OpenClass(model, "InitClass", 0),
                new OpenClass(model, "HitClass", 0),
                new OpenClass(model, "MissClass", 0)};
    }

    private static DiscreteSampler sampler(double[] p) {
        return new DiscreteSampler(new Matrix(p));
    }

    /** {@code retrieval_simple.py}: one INF retrieval station, nothing overridden. */
    public static Network retrievalSimple() {
        double[] accessProb = new double[]{0.6, 0.3, 0.1};
        Network model = new Network("Simple Model");
        Source source = new Source(model, "Source");
        Cache cacheNode = new Cache(model, "Cache", accessProb.length, new Matrix("[1]"),
                ReplacementStrategy.FIFO);
        Queue queue = new Queue(model, "Queue", SchedStrategy.INF);
        Sink sink = new Sink(model, "Sink");

        OpenClass[] c = retrievalClasses(model);
        source.setArrival(c[0], new Exp(1));
        queue.setService(c[0], new Exp(2.0));
        cacheNode.setRead(c[0], sampler(accessProb));
        cacheNode.setHitClass(c[0], c[1]);
        cacheNode.setMissClass(c[0], c[2]);
        // No service rates and no routing matrices: both inherited from the read class.
        cacheNode.setRetrievalSystem(c[0], c[2], new Queue[]{queue});

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(c[0], c[0], source, cacheNode, 1.0);
        P.set(c[0], c[0], cacheNode, queue, 1.0);
        P.set(c[0], c[0], queue, cacheNode, 1.0);
        P.set(c[1], c[1], cacheNode, sink, 1.0);
        P.set(c[2], c[2], cacheNode, sink, 1.0);
        model.link(P);
        return model;
    }

    /**
     * {@code retrieval_default.py}: two PS retrieval stations in series, with
     * item 0 given a faster fetch and a short circuit past the second queue.
     */
    public static Network retrievalDefault() {
        double[] accessProb = new double[]{0.6, 0.3, 0.1};
        Network model = new Network("DelayedHits");
        Source source = new Source(model, "Source");
        Cache cacheNode = new Cache(model, "Cache", accessProb.length, new Matrix("[1]"),
                ReplacementStrategy.FIFO);
        Queue queue1 = new Queue(model, "Queue_1", SchedStrategy.PS);
        Queue queue2 = new Queue(model, "Queue_2", SchedStrategy.PS);
        Sink sink = new Sink(model, "Sink");

        OpenClass[] c = retrievalClasses(model);
        source.setArrival(c[0], new Exp(1));
        queue1.setService(c[0], new Exp(2.0));
        queue2.setService(c[0], new Exp(3.0));
        cacheNode.setRead(c[0], sampler(accessProb));
        cacheNode.setHitClass(c[0], c[1]);
        cacheNode.setMissClass(c[0], c[2]);
        cacheNode.setRetrievalSystem(c[0], c[2], new Queue[]{queue1, queue2});

        // Item-level overrides for item 0: skip Queue_2 and fetch faster at Queue_1.
        cacheNode.setItemRoutingProb(c[0], 0, queue1, queue2, 0.0);
        cacheNode.setItemRoutingProb(c[0], 0, queue1, cacheNode, 1.0);
        queue1.setItemServiceRate(cacheNode, c[0], 0, 5.0);

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(c[0], c[0], source, cacheNode, 1.0);
        P.set(c[0], c[0], cacheNode, queue1, 1.0);
        P.set(c[0], c[0], queue1, queue2, 1.0);
        P.set(c[0], c[0], queue2, cacheNode, 1.0);
        P.set(c[1], c[1], cacheNode, sink, 1.0);
        P.set(c[2], c[2], cacheNode, sink, 1.0);
        model.link(P);
        return model;
    }

    /** {@code retrieval_chain.py}: two FCFS retrieval stations in series. */
    public static Network retrievalChain() {
        double[] accessProb = new double[]{0.6, 0.3, 0.1};
        Network model = new Network("Chain Model");
        Source source = new Source(model, "Source");
        Cache cacheNode = new Cache(model, "Cache", accessProb.length, new Matrix("[1]"),
                ReplacementStrategy.FIFO);
        Queue queue1 = new Queue(model, "Queue_1", SchedStrategy.FCFS);
        Queue queue2 = new Queue(model, "Queue_2", SchedStrategy.FCFS);
        Sink sink = new Sink(model, "Sink");

        OpenClass[] c = retrievalClasses(model);
        source.setArrival(c[0], new Exp(1));
        queue1.setService(c[0], new Exp(2.0));
        queue2.setService(c[0], new Exp(3.0));
        cacheNode.setRead(c[0], sampler(accessProb));
        cacheNode.setHitClass(c[0], c[1]);
        cacheNode.setMissClass(c[0], c[2]);
        cacheNode.setRetrievalSystem(c[0], c[2], new Queue[]{queue1, queue2});

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(c[0], c[0], source, cacheNode, 1.0);
        P.set(c[0], c[0], cacheNode, queue1, 1.0);
        P.set(c[0], c[0], queue1, queue2, 1.0);
        P.set(c[0], c[0], queue2, cacheNode, 1.0);
        P.set(c[1], c[1], cacheNode, sink, 1.0);
        P.set(c[2], c[2], cacheNode, sink, 1.0);
        model.link(P);
        return model;
    }

    /** {@code retrieval_ps.py}: a seven-item RR cache behind one PS station. */
    public static Network retrievalPs() {
        double[] weights = new double[]{49, 49, 49, 49, 7, 1, 1};
        double[] accessProb = new double[weights.length];
        for (int i = 0; i < weights.length; i++) {
            accessProb[i] = weights[i] / 205.0;
        }
        Network model = new Network("PS Model");
        Source source = new Source(model, "Source");
        Cache cacheNode = new Cache(model, "Cache", accessProb.length, new Matrix("[6]"),
                ReplacementStrategy.RR);
        Queue queue = new Queue(model, "Queue", SchedStrategy.PS);
        Sink sink = new Sink(model, "Sink");

        OpenClass[] c = retrievalClasses(model);
        source.setArrival(c[0], new Exp(1));
        queue.setService(c[0], new Exp(1.0));
        cacheNode.setRead(c[0], sampler(accessProb));
        cacheNode.setHitClass(c[0], c[1]);
        cacheNode.setMissClass(c[0], c[2]);
        cacheNode.setRetrievalSystem(c[0], c[2], new Queue[]{queue});

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(c[0], c[0], source, cacheNode, 1.0);
        P.set(c[0], c[0], cacheNode, queue, 1.0);
        P.set(c[0], c[0], queue, cacheNode, 1.0);
        P.set(c[1], c[1], cacheNode, sink, 1.0);
        P.set(c[2], c[2], cacheNode, sink, 1.0);
        model.link(P);
        return model;
    }

    /**
     * {@code retrieval_routing.py}: three retrieval stations with a per-item
     * routing law over [IS, Queue 1, Queue 2, Cache], the cache last.
     */
    public static Network retrievalRouting() {
        double[] accessProb = new double[]{0.6, 0.3, 0.1};
        Network model = new Network("Probabilistic Routing");
        Source source = new Source(model, "Source");
        Cache cacheNode = new Cache(model, "Cache", accessProb.length, new Matrix("[2]"),
                ReplacementStrategy.FIFO);
        Queue isQueue = new Queue(model, "IS Queue", SchedStrategy.INF);
        Queue queue1 = new Queue(model, "Queue 1", SchedStrategy.FCFS);
        Queue queue2 = new Queue(model, "Queue 2", SchedStrategy.FCFS);
        Queue[] queues = new Queue[]{isQueue, queue1, queue2};
        Sink sink = new Sink(model, "Sink");

        OpenClass[] c = retrievalClasses(model);
        source.setArrival(c[0], new Exp(1));
        isQueue.setService(c[0], new Exp(2.0));
        queue1.setService(c[0], new Exp(3.0));
        queue2.setService(c[0], new Exp(3.0));
        cacheNode.setRead(c[0], sampler(accessProb));
        cacheNode.setHitClass(c[0], c[1]);
        cacheNode.setMissClass(c[0], c[2]);
        cacheNode.setRetrievalSystem(c[0], c[2], queues);

        // Row = from, column = to, over [IS(0), Queue 1(1), Queue 2(2), Cache(3)].
        double[][][] R = new double[][][]{
                {{0.00, 0.50, 0.00, 0.50},
                 {0.00, 0.00, 0.70, 0.30},
                 {0.00, 0.00, 0.00, 1.00},
                 {0.70, 0.30, 0.00, 0.00}},
                {{0.00, 0.30, 0.00, 0.70},
                 {0.00, 0.00, 0.50, 0.50},
                 {0.00, 0.00, 0.00, 1.00},
                 {0.20, 0.80, 0.00, 0.00}},
                {{0.00, 0.60, 0.00, 0.40},
                 {0.00, 0.00, 0.40, 0.60},
                 {0.00, 0.00, 0.00, 1.00},
                 {0.50, 0.50, 0.00, 0.00}}};
        int nq = queues.length;
        for (int item = 0; item < accessProb.length; item++) {
            for (int a = 0; a < nq; a++) {
                cacheNode.setItemRoutingProb(c[0], item, cacheNode, queues[a], R[item][nq][a]);
                cacheNode.setItemRoutingProb(c[0], item, queues[a], cacheNode, R[item][a][nq]);
                for (int b = 0; b < nq; b++) {
                    cacheNode.setItemRoutingProb(c[0], item, queues[a], queues[b], R[item][a][b]);
                }
            }
        }

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(c[0], c[0], source, cacheNode, 1.0);
        P.set(c[1], c[1], cacheNode, sink, 1.0);
        P.set(c[2], c[2], cacheNode, sink, 1.0);
        model.link(P);
        return model;
    }

    /**
     * The four solvers every retrieval script runs, in its own order, each
     * reporting the cache table the golden holds.
     */
    private static void report(Network model) throws Exception {
        SolverOptions sopt = SolverSSA.defaultOptions();
        sopt.samples = 100000;
        sopt.method = "serial";
        sopt.seed = 1;
        System.out.println("SOLVER: SSA");
        new SolverSSA(model, sopt).getAvgCacheTable().print();

        model.reset();
        SolverOptions lopt = SolverLDES.defaultOptions();
        lopt.samples = 1000000;
        lopt.seed = 1;
        System.out.println("SOLVER: LDES");
        new SolverLDES(model, lopt).getAvgCacheTable().print();

        model.reset();
        System.out.println("SOLVER: MVA");
        SolverMVA mva = new SolverMVA(model);
        mva.getAvgCacheTable().print();

        model.reset();
        System.out.println("SOLVER: NC");
        SolverNC nc = new SolverNC(model);
        nc.getAvgCacheTable().print();

        // Item-level cache occupancy, as the reference prints it last.
        model.reset();
        new SolverMVA(model).getAvgItemTable().print();
        model.reset();
        new SolverNC(model).getAvgItemTable().print();
    }
}
