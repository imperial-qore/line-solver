/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.java;

import de.xypron.jcobyla.Calcfc;
import de.xypron.jcobyla.Cobyla;
import jline.VerboseLevel;
import jline.examples.ExampleData;
import jline.examples.java.advanced.RandomEnvExamples;
import jline.examples.java.basic.OpenExamples;
import jline.examples.java.basic.OpenModel;
import jline.gen.Cluster;
import jline.lang.*;
import jline.solvers.uq.UQ;
import jline.solvers.uq.SolverUQ;
import jline.lang.constant.ReplacementStrategy;
import jline.lang.constant.RoutingStrategy;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.TimingStrategy;
import jline.api.pfqn.mva.Pfqn_scb;
import jline.solvers.ba.SolverBA;
import jline.lang.layered.*;
import jline.lang.nodes.*;
import jline.lang.processes.*;
import jline.io.Ret.DistributionResult;
import jline.solvers.NetworkAvgTable;
import jline.solvers.NetworkSolver;
import jline.solvers.SolverOptions;
import jline.solvers.ctmc.CTMC;
import jline.solvers.fluid.FLD;
import jline.solvers.ldes.LDES;
import jline.solvers.mam.MAM;
import jline.solvers.mva.MVA;
import jline.solvers.nc.NC;
import jline.solvers.ssa.SSA;
import jline.solvers.env.ENV;
import jline.lang.constant.SolverType;
import jline.util.matrix.Matrix;

import javax.xml.parsers.ParserConfigurationException;
import java.util.function.Function;
import java.util.List;

/**
 * Getting started examples
 */
public class GettingStarted {

    /**
     * Getting started example 1: Basic M/M/1 queue.
     * <p>
     * Features:
     * - Simple M/M/1 queueing system
     * - Exponential arrivals (rate 1.0) and service (rate 2.0)
     * - FCFS scheduling with single server
     * - LDES solver demonstration with result printing
     * - Shows basic network construction and solution
     *
     * @return configured M/M/1 network model
     */
    public static Network tut01_mm1_basics() {
        Network model = new Network("M/M/1");
        // Block 1: nodes
        Source source = new Source(model, "Source");
        Queue queue = new Queue(model, "Queue", SchedStrategy.FCFS);
        Sink sink = new Sink(model, "Sink");
        // Block 2: classes
        OpenClass jobclass = new OpenClass(model, "Class1", 0);
        source.setArrival(jobclass, new Exp(1.0)); // (source, jobclass)
        queue.setService(jobclass, new Exp(2.0)); // (queue, jobclass)
        // Block 3: topology
        model.link(Network.serialRouting(source, queue, sink));
        // Block 4: solution
        NetworkAvgTable avgTable = new LDES(model, "seed", 23000, "samples", 10000).getAvgTable();
        avgTable.print();
        //model.jsimgView();
        avgTable.tget(queue, jobclass).print();
        avgTable.tget("Queue", "Class1").print();

        return model;
    }


    /**
     * Getting started example 2: M/G/1 queue with two classes.
     * <p>
     * Features:
     * - Two open classes with different service distributions
     * - Class1: Erlang service distribution (SCV = 1/3)
     * - Class2: Trace-driven service using APH fitting
     * - Demonstrates empirical data integration via Replayer
     * - Manual routing matrix construction
     *
     * @return configured M/G/1 multi-class network model
     */
    public static Network tut02_mg1_multiclass_solvers() {
        Network model = new Network("M/G/1");
        Source source = new Source(model, "Source");
        Queue queue = new Queue(model, "Queue", SchedStrategy.FCFS);
        Sink sink = new Sink(model, "Sink");
        OpenClass jobclass1 = new OpenClass(model, "Class1");
        OpenClass jobclass2 = new OpenClass(model, "Class2");
        source.setArrival(jobclass1, new Exp(0.5));
        source.setArrival(jobclass2, new Exp(0.5));
        queue.setService(jobclass1, Erlang.fitMeanAndSCV(1, (double) 1 / 3));
        queue.setService(jobclass2, new Replayer(ExampleData.path("/example_trace.txt")).fitAPH());
        RoutingMatrix P = model.initRoutingMatrix();
        P.set(jobclass1, Network.serialRouting(source, queue, sink));
        P.set(jobclass2, Network.serialRouting(source, queue, sink));
        model.link(P);
        NetworkAvgTable avgTable = new LDES(model, "seed", 23000, "samples", 10000).getAvgTable();
        avgTable.print();

        return model;
    }

    /**
     * Getting started example 3: Machine Repair Problem (MRP).
     * <p>
     * Features:
     * - Closed network with 3 machines
     * - Working state (delay) and repair queue with 2 servers
     * - CTMC solver for exact state space analysis
     * - Steady state probability computation
     * - Demonstrates closed system modeling
     *
     * @return configured machine repair model
     */
    public static Network tut03_repairmen() {
        Network model = new Network("MRP");
        Delay delay = new Delay(model, "WorkingState");
        Queue queue = new Queue(model, "RepairQueue", SchedStrategy.FCFS);
        queue.setNumberOfServers(2);
        ClosedClass closedClass = new ClosedClass(model, "Machines", 3, delay);
        delay.setService(closedClass, new Exp(0.5));
        queue.setService(closedClass, new Exp(4.0));
        model.link(Network.serialRouting(delay, queue));
        CTMC solver = new CTMC(model);
        NetworkAvgTable ctmcAvgTable = solver.getAvgTable();
        ctmcAvgTable.print();
        Matrix stateSpace = solver.getStateSpace().stateSpace;
        stateSpace.print();

        Matrix infGen = solver.getGenerator().infGen;
        infGen.print();
        CTMC.printInfGen(infGen, stateSpace);
        return model;
    }

    /**
     * Getting started example 4: Load balancing with routing strategies.
     * <p>
     * Features:
     * - Load balancer (router) distributing jobs to two PS queues
     * - Demonstrates RAND (random) and RROBIN (round-robin) routing
     * - Identical service rates for fair comparison
     * - Shows how to change routing strategies dynamically
     * - Model reset and re-solve for strategy comparison
     *
     * @return configured load balancing network model
     */
    public static Network tut04_lb_routing() {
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

        lb.setRouting(oclass, RoutingStrategy.RAND);
        new LDES(model, "seed", 23000, "samples", 10000).getAvgTable().print();

        lb.setRouting(oclass, RoutingStrategy.RROBIN);
        model.reset();
        new LDES(model, "seed", 23000, "samples", 10000).getAvgTable().print();

        return model;
    }

    /**
     * Getting started example 5: Class switching in single-node network.
     * <p>
     * Features:
     * - Three closed classes cycling through Class1→Class2→Class3→Class1
     * - Single FCFS queue with different Erlang service for each class
     * - Demonstrates class switching routing matrix
     * - Shows impact of setCompletes(false) on performance metrics
     * - NC solver for exact normalizing constant computation
     *
     * @return configured class switching model
     */
    public static Network tut05_completes_flag() {
        Network model = new Network("RL");
        Queue queue = new Queue(model, "Queue", SchedStrategy.FCFS);
        ClosedClass jobClass1 = new ClosedClass(model, "Class1", 1, queue);
        ClosedClass jobClass2 = new ClosedClass(model, "Class2", 0, queue);
        ClosedClass jobClass3 = new ClosedClass(model, "Class3", 0, queue);
        queue.setService(jobClass1, Erlang.fitMeanAndOrder(1, 2));
        queue.setService(jobClass2, Erlang.fitMeanAndOrder(2, 2));
        queue.setService(jobClass3, Erlang.fitMeanAndOrder(3, 2));
        RoutingMatrix P = model.initRoutingMatrix();
        P.set(jobClass1, jobClass2, queue, queue, 1.0);
        P.set(jobClass2, jobClass3, queue, queue, 1.0);
        P.set(jobClass3, jobClass1, queue, queue, 1.0);
        model.link(P);
        new NC(model).getAvgTable().print();
        new NC(model).getAvgSysTable().print();
        jobClass1.setCompletes(false);
        jobClass2.setCompletes(false);
        new NC(model).getAvgSysTable().print();
        return model;
    }

    /**
     * Getting started example 6: Cache modeling with Zipf access pattern.
     * <p>
     * Features:
     * - LRU cache with 1000 items and capacity 50
     * - Zipf distribution (α=1.4) for realistic access patterns
     * - Three classes: ClientClass, HitClass, MissClass
     * - Different service times for cache hits vs misses
     * - Demonstrates cache performance analysis
     *
     * @return configured cache network model
     */
    public static Network tut06_cache_lru_zipf() {
        Network model = new Network("Model");

        // Block 1: nodes
        Delay clientDelay = new Delay(model, "Client");
        Cache cacheNode = new Cache(model, "Cache", 10, 5, ReplacementStrategy.LRU);
        Delay cacheDelay = new Delay(model, "CacheDelay");

        // Block 2: classes
        ClosedClass clientClass = new ClosedClass(model, "ClientClass", 1, clientDelay, 0);
        ClosedClass hitClass = new ClosedClass(model, "HitClass", 0, clientDelay, 0);
        ClosedClass missClass = new ClosedClass(model, "MissClass", 0, clientDelay, 0);

        clientDelay.setService(clientClass, Immediate.getInstance()); // (Client,ClientClass)
        cacheDelay.setService(hitClass, Exp.fitMean(0.200)); // (CacheDelay,HitClass)
        cacheDelay.setService(missClass, Exp.fitMean(1.00)); // (CacheDelay,MissClass)

        cacheNode.setRead(clientClass, new Zipf(1.4, 10));
        cacheNode.setHitClass(clientClass, hitClass);
        cacheNode.setMissClass(clientClass, missClass);

        // Block 3: topology
        RoutingMatrix P = model.initRoutingMatrix();

        P.set(clientClass, clientClass, clientDelay, cacheNode, 1.00); // (Client,ClientClass) -> (Cache,ClientClass)

        P.set(hitClass, hitClass, cacheNode, cacheDelay, 1.00); // (Client,HitClass) -> (Cache,HitClass)
        P.set(missClass, missClass, cacheNode, cacheDelay, 1.00); // (Cache,MissClass) -> (CacheDelay,MissClass)

        P.set(hitClass, clientClass, cacheDelay, clientDelay, 1.00); // (Cache,HitClass) -> (CacheDelay,HitClass)
        P.set(missClass, clientClass, cacheDelay, clientDelay, 1.00); // (Client,MissClass) -> (Cache,MissClass)

        model.link(P);
        //new SSA(model,"samples",20000,"seed",1,"verbose", VerboseLevel.STD).getAvgTable().print();
        return model;
    }

    /**
     * Getting started example 7: delayed-hit cache with a processor-sharing retrieval queue.
     * <p>
     * Features:
     * - Open model: a RR cache of capacity 6 over 7 items, read under a skewed popularity
     * - On a miss the request is fetched by a PS retrieval queue and returns to the cache,
     *   so requests for an item already being fetched become delayed hits
     * - NC and MVA delayed-hit analyzers; the hit/miss ratios and the retrieval latency are
     *   read back from the Cache node, entry 0 being the read class
     *
     * @return configured delayed-hit cache model
     */
    public static Network tut07_delayed_hit_cache() {
        double[] accessProb = new double[]{49, 49, 49, 49, 7, 1, 1};
        for (int i = 0; i < accessProb.length; i++) {
            accessProb[i] /= 205.0;
        }
        Network model = new Network("Retrieval");
        Source source = new Source(model, "Source");
        Cache cacheNode = new Cache(model, "Cache", accessProb.length, 6, ReplacementStrategy.RR);
        Queue queue = new Queue(model, "Queue", SchedStrategy.PS);
        Sink sink = new Sink(model, "Sink");

        OpenClass request = new OpenClass(model, "InitClass", 0);
        OpenClass hit = new OpenClass(model, "HitClass", 0);
        OpenClass miss = new OpenClass(model, "MissClass", 0);
        source.setArrival(request, new Exp(1));
        cacheNode.setRead(request, new DiscreteSampler(new Matrix(accessProb)));
        cacheNode.setHitClass(request, hit);
        cacheNode.setMissClass(request, miss);
        queue.setService(request, new Exp(1));
        cacheNode.setRetrievalSystem(request, miss, queue);

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(request, request, source, cacheNode, 1.0);
        P.set(request, request, cacheNode, queue, 1.0);
        P.set(request, request, queue, cacheNode, 1.0);
        P.set(hit, hit, cacheNode, sink, 1.0);
        P.set(miss, miss, cacheNode, sink, 1.0);
        model.link(P);

        new NC(model).getAvgTable();
        // The cache getters return one entry per class; entry 0 is the read class
        Matrix hitNC = cacheNode.getHitRatio();
        Matrix missNC = cacheNode.getMissRatio();
        System.out.printf("NC cache results: hit %.6f, miss %.6f\n", hitNC.get(0), missNC.get(0));

        new MVA(model).getAvgTable();
        Matrix hitMVA = cacheNode.getHitRatio();
        Matrix missMVA = cacheNode.getMissRatio();
        Matrix residtMVA = cacheNode.getResidT();
        System.out.printf("MVA cache results: hit %.6f, miss %.6f, retrieval latency %.6f\n",
                hitMVA.get(0), missMVA.get(0), residtMVA.get(0));
        return model;
    }

    /**
     * Getting started example 8: Simple closed network for optimization.
     * <p>
     * Features:
     * - Basic closed network with delay and PS queue
     * - Single closed class with 5 jobs
     * - Demonstrates foundation for optimization studies
     * - Shows basic structure for parameter analysis
     *
     * @return configured simple closed network model
     */
    public static Network tut08_respt_cdf() {
        Network model = new Network("Model");

        // Block 1: nodes
        Delay node1 = new Delay(model, "Delay");
        Queue node2 = new Queue(model, "Queue1", SchedStrategy.PS);

        // Block 2: classes
        ClosedClass jobclass1 = new ClosedClass(model, "Class1", 5, node1, 0);

        node1.setService(jobclass1, Exp.fitMean(1.00)); // (Delay,Class1)
        node2.setService(jobclass1, Exp.fitMean(2.00)); // (Queue1,Class1)

        // Block 3: topology
        model.link(Network.serialRouting(node1, node2));

        // Block 4: Response time distribution analysis
        // Demonstrate fluid and simulation-based CDF computation
        try {
            FLD fluidSolver = new FLD(model);
            DistributionResult RDfluid = fluidSolver.getCdfRespT();
            
            // Store fluid CDF results if available
            if (RDfluid != null) {
                System.out.println("Fluid CDF analysis completed successfully");
            }
        } catch (Exception e) {
            // CDF analysis is optional for this tutorial
            System.out.println("Note: Fluid CDF analysis skipped - " + e.getMessage());
        }
        
        try {
            SolverOptions ldesOptions = new SolverOptions();
            ldesOptions.seed(23000);
            ldesOptions.samples(10000); // Use 1e4 samples
            LDES ldesSolver = new LDES(model, ldesOptions);
            DistributionResult RDsim = ldesSolver.getCdfRespT();
            
            // Store simulation CDF results if available
            if (RDsim != null) {
                System.out.println("LDES CDF analysis completed successfully");
            }
        } catch (Exception e) {
            // CDF analysis is optional for this tutorial
            System.out.println("Note: LDES CDF analysis skipped - " + e.getMessage());
        }

        return model;
    }

    /**
     * Getting started example 9: Optimization with COBYLA algorithm.
     * <p>
     * Features:
     * - Closed load balancing network with optimization
     * - Two PS queues with different service rates
     * - COBYLA optimizer to find optimal routing probability
     * - Minimizes average system response time
     * - Demonstrates integration of queueing models with optimization
     *
     * @return optimized load balancing network model
     */
    public static Network tut09_opt_load_balancing() {
        Network model = new Network("LoadBalCQN");

        // Block 1: nodes
        Delay delay = new Delay(model, "Think");
        Queue queue1 = new Queue(model, "Queue1", SchedStrategy.PS);
        Queue queue2 = new Queue(model, "Queue2", SchedStrategy.PS);

        // Block 2: classes
        ClosedClass cclass = new ClosedClass(model, "Job1", 16, delay);
        delay.setService(cclass, new Exp(1));
        queue1.setService(cclass, new Exp(0.75));
        queue2.setService(cclass, new Exp(0.50));

        // Block 3: topology
        RoutingMatrix P = model.initRoutingMatrix();
        P.set(cclass, queue1, delay, 1.0);
        P.set(cclass, queue2, delay, 1.0);
        model.link(P);

        Function<Double, Double> routingModel = (p) -> {
            P.set(cclass, delay, queue1, p);
            P.set(cclass, delay, queue2, 1 - p);
            model.relink(P);
            // Block 4: solution
            MVA solver = new MVA(model, "exact");
            return (Double) solver.getAvgSysRespT().get(0);
        };

        Calcfc objFun = new Calcfc() {
            @Override
            public double compute(int n, int m, double[] x, double[] con) {
                return routingModel.apply(x[0]);
            }
        };

        double[] p = {0.5};
        Cobyla.findMinimum(objFun, 1, 0, p, 0.5, 1.0e-8, 0, 10000);

        System.out.println("Optimal p: " + p[0]);
        return model;
    }

    /**
     * Helper method to create M/E/1 model (equivalent to gallery_merl1).
     * <p>
     * Features:
     * - M/E/1 queueing system with exponential arrivals and Erlang service
     * - Arrival rate: 1.0, Service: Erlang with mean 0.5 and order 2
     * - Basic serial routing topology
     * 
     * @return array containing [model, source, queue, sink, oclass]
     */
    public static Object[] gallery_merl1() {
        Network model = new Network("M/E/1");
        
        // Block 1: nodes
        Source source = new Source(model, "mySource");
        Queue queue = new Queue(model, "myQueue", SchedStrategy.FCFS);
        Sink sink = new Sink(model, "mySink");
        
        // Block 2: classes
        OpenClass oclass = new OpenClass(model, "myClass");
        source.setArrival(oclass, new Exp(1.0));
        queue.setService(oclass, Erlang.fitMeanAndOrder(0.5, 2));
        
        // Block 3: topology
        model.link(Network.serialRouting(source, queue, sink));
        
        return new Object[]{model, source, queue, sink, oclass};
    }

    /**
     * Getting started example 10: Studying a departure process.
     * <p>
     * Features:
     * - Analysis of departure process from M/E/1 queue
     * - CTMC solver with system sampling (sampleSysAggr)
     * - Departure event filtering and inter-departure time analysis
     * - Comparison of empirical vs theoretical SCV (Marshall's formula)
     * - Demonstrates advanced sampling and stochastic analysis
     * 
     * The Java implementation fully supports departure process analysis including:
     * - Filtering departure events from sampled trajectories  
     * - Computing inter-departure times and empirical SCV
     * - Calculating theoretical SCV using Marshall's formula
     * - Comparing empirical vs theoretical results
     */
    public static void tut10_dep_process_analysis() {
        // Create M/E/1 model using gallery_merl1 equivalent
        Object[] modelComponents = gallery_merl1();
        Network model = (Network) modelComponents[0];
        Source source = (Source) modelComponents[1];
        Queue queue = (Queue) modelComponents[2];
        Sink sink = (Sink) modelComponents[3];
        OpenClass oclass = (OpenClass) modelComponents[4];
        
        // Block 4: solution
        CTMC solver = new CTMC(model, "cutoff", 150, "seed", 23000);
        
        // Note: Using sampleSys instead of sampleSysAggr as the latter is not fully implemented
        // In MATLAB: sa = solver.sampleSysAggr(1e5);
        jline.io.Ret.SampleResult sa = solver.sampleSys((int) 5e3);
        
        int queueIndex = model.getNodeIndex(queue);
        
        System.out.println("M/E/1 departure process analysis:");
        System.out.println("Queue index: " + queueIndex);
        System.out.println("Number of samples: " + sa.numEvents);
        System.out.println("Sampling completed using: " + sa.handle);
        
        // Get basic performance metrics for context
        NetworkAvgTable avgTable = solver.getAvgTable();
        avgTable.print();
        
        // Calculate utilization and other metrics for Marshall's formula
        Matrix util = solver.getAvgUtil();
        double queueUtil = util.get(queueIndex, 0);
        System.out.println("Queue utilization: " + queueUtil);
        
        // Get service parameters for theoretical SCV calculation
        double svcRate = queue.getServiceProcess(oclass).getRate();
        double svcSCV = queue.getServiceProcess(oclass).getSCV();
        double arrSCV = source.getArrivalProcess(oclass).getSCV();
        
        System.out.println("Service rate: " + svcRate);
        System.out.println("Service SCV: " + svcSCV);
        System.out.println("Arrival SCV: " + arrSCV);
        
        // Departure event filtering and analysis
        System.out.println("\n=== Departure Process Analysis ===");
        
        
        // 1. Filter departure events from the sample result
        Matrix departureEvents = filterDepartureEvents(sa, queueIndex);
        System.out.println("Number of departure events: " + departureEvents.getNumRows());
        
        if (departureEvents.getNumRows() > 1) {
            // 2. Calculate inter-departure times
            double[] interDepartureTimes = calculateInterDepartureTimes(departureEvents);
            
            // 3. Compute empirical SCV of departures
            double empiricalSCV = calculateEmpiricalSCV(interDepartureTimes);
            System.out.println("Empirical departure SCV: " + empiricalSCV);
            
            // 4. Compare with Marshall's theoretical formula
            double theoreticalSCV = calculateMarshallSCV(queueUtil, svcSCV, arrSCV, solver, queue, oclass);
            System.out.println("Theoretical departure SCV (Marshall): " + theoreticalSCV);
            System.out.println("SCV difference (empirical - theoretical): " + (empiricalSCV - theoreticalSCV));
            
            // Statistical summary
            double meanInterDepartureTime = calculateMean(interDepartureTimes);
            System.out.println("Mean inter-departure time: " + meanInterDepartureTime);
            System.out.println("Expected inter-departure time (1/throughput): " + (1.0 / svcRate * (1 - queueUtil)));
        } else {
            System.out.println("Insufficient departure events for analysis");
        }
    }

    /**
     * Filters departure events from a sample result for a specific node.
     * 
     * @param sampleResult the sample result containing event data
     * @param nodeIndex the index of the node to filter departure events for
     * @return matrix containing [time, nodeIndex] pairs for departure events
     */
    private static Matrix filterDepartureEvents(jline.io.Ret.SampleResult sampleResult, int nodeIndex) {
        Matrix events = sampleResult.event;
        Matrix times = sampleResult.t;
        
        if (events == null || times == null || events.isEmpty() || times.isEmpty()) {
            return new Matrix(0, 2);
        }
        
        // Find departure events for the specified node
        // Event matrix format: [eventType, nodeIndex, classIndex, ...]
        java.util.List<Double> depTimes = new java.util.ArrayList<>();
        java.util.List<Integer> depNodeIndices = new java.util.ArrayList<>();
        
        // Debug: Check event type enum values
        // EventType enum: INIT=0, LOCAL=1, ARV=2, DEP=3, PHASE=4, etc.
        int depEventType = jline.lang.constant.EventType.DEP.ordinal();
        
        for (int i = 0; i < events.getNumRows(); i++) {
            // Event matrix format: [eventType, nodeIndex, classIndex, ...]
            int eventType = (int) events.get(i, 0);
            int eventNodeIndex = (int) events.get(i, 1);
            
            if (eventType == depEventType && eventNodeIndex == nodeIndex) { // DEP event for our queue
                depTimes.add(times.get(i, 0));
                depNodeIndices.add(nodeIndex);
            }
        }
        
        // Convert to matrix
        Matrix departureEvents = new Matrix(depTimes.size(), 2);
        for (int i = 0; i < depTimes.size(); i++) {
            departureEvents.set(i, 0, depTimes.get(i));
            departureEvents.set(i, 1, depNodeIndices.get(i));
        }
        
        return departureEvents;
    }
    
    /**
     * Calculates inter-departure times from a matrix of departure events.
     * 
     * @param departureEvents matrix with departure times in first column
     * @return array of inter-departure times
     */
    private static double[] calculateInterDepartureTimes(Matrix departureEvents) {
        if (departureEvents.getNumRows() <= 1) {
            return new double[0];
        }
        
        double[] interTimes = new double[departureEvents.getNumRows() - 1];
        for (int i = 1; i < departureEvents.getNumRows(); i++) {
            interTimes[i - 1] = departureEvents.get(i, 0) - departureEvents.get(i - 1, 0);
        }
        
        return interTimes;
    }
    
    /**
     * Calculates the empirical squared coefficient of variation (SCV) from a sample.
     * 
     * @param samples array of sample values
     * @return empirical SCV (variance / mean^2)
     */
    private static double calculateEmpiricalSCV(double[] samples) {
        if (samples.length <= 1) {
            return 0.0;
        }
        
        double mean = calculateMean(samples);
        double variance = calculateVariance(samples, mean);
        
        return variance / (mean * mean);
    }
    
    /**
     * Calculates the mean of a sample array.
     * 
     * @param samples array of sample values
     * @return sample mean
     */
    private static double calculateMean(double[] samples) {
        if (samples.length == 0) {
            return 0.0;
        }
        
        double sum = 0.0;
        for (double sample : samples) {
            sum += sample;
        }
        
        return sum / samples.length;
    }
    
    /**
     * Calculates the variance of a sample array.
     * 
     * @param samples array of sample values
     * @param mean the sample mean
     * @return sample variance
     */
    private static double calculateVariance(double[] samples, double mean) {
        if (samples.length <= 1) {
            return 0.0;
        }
        
        double sumSquaredDiffs = 0.0;
        for (double sample : samples) {
            double diff = sample - mean;
            sumSquaredDiffs += diff * diff;
        }
        
        return sumSquaredDiffs / (samples.length - 1);
    }
    
    /**
     * Calculates the theoretical departure SCV using Marshall's formula.
     * Marshall's formula: SCVd = SCVa + 2*ρ²*SCVs - 2*ρ*(1-ρ)*μ*W
     * 
     * @param utilization queue utilization (ρ)
     * @param serviceSCV service process SCV
     * @param arrivalSCV arrival process SCV  
     * @param solver the CTMC solver for getting wait times
     * @param queue the queue node
     * @return theoretical departure SCV
     */
    private static double calculateMarshallSCV(double utilization, double serviceSCV, double arrivalSCV,
                                             CTMC solver, Queue queue, OpenClass jobClass) {
        try {
            // Get average wait time from solver using tget method
            NetworkAvgTable avgTable = solver.getAvgTable();
            NetworkAvgTable queueTable = avgTable.tget(queue, jobClass);
            
            // Get wait time from response time and service time
            List<Double> respTimes = queueTable.getRespT();
            double avgRespTime = respTimes.get(0);
            double avgServiceTime = 1.0 / queue.getServiceProcess(jobClass).getRate();
            double avgWaitTime = avgRespTime - avgServiceTime;
            
            // Get service rate
            double serviceRate = queue.getServiceProcess(jobClass).getRate();
            
            // Marshall's formula
            double rho = utilization;
            double scvDeparture = arrivalSCV + 2 * rho * rho * serviceSCV - 2 * rho * (1 - rho) * serviceRate * avgWaitTime;
            
            return scvDeparture;
        } catch (Exception e) {
            System.out.println("Warning: Could not calculate Marshall's formula: " + e.getMessage());
            // Fallback approximation when wait time is unavailable
            double rho = utilization;
            return arrivalSCV + 2 * rho * rho * serviceSCV;
        }
    }

    /**
     * Getting started example 11: Basic layered queueing network.
     * <p>
     * Features:
     * - Layered queueing network (LQN) modeling
     * - Two-tier client-server application
     * - Client processor and database processor
     * - Reference task with think time
     * - Synchronous calls between tasks
     * - Multiple database calls per client request
     * - Demonstrates hierarchical performance analysis
     *
     * @return configured layered network model
     */
    public static LayeredNetwork tut11_lqn_basics() {
        // Create the layered network model
        LayeredNetwork model = new LayeredNetwork("ClientDBSystem");

        // Create processors
        Processor P1 = new Processor(model, "ClientProcessor", 1, SchedStrategy.PS);
        Processor P2 = new Processor(model, "DBProcessor", 1, SchedStrategy.PS);

        // Create tasks
        Task T1 = new Task(model, "ClientTask", 10, SchedStrategy.REF).on(P1);
        T1.setThinkTime(Exp.fitMean(5.0)); // 5-second think time
        Task T2 = new Task(model, "DBTask", Integer.MAX_VALUE, SchedStrategy.INF).on(P2);

        // Create entries that represent service interfaces
        Entry E1 = new Entry(model, "ClientEntry").on(T1);
        Entry E2 = new Entry(model, "DBEntry").on(T2);

        // Define activities that specify the work performed and synchronous calls
        // Client activity: processes request and calls DB
        Activity A1 = new Activity(model, "ClientActivity", Exp.fitMean(1.0)).on(T1);
        A1.boundTo(E1).synchCall(E2, 2.5); // 2.5 DB calls on average

        // DB activity: processes database request
        Activity A2 = new Activity(model, "DBActivity", Exp.fitMean(0.8)).on(T2);
        A2.boundTo(E2).repliesTo(E2);

        return model;
    }

    /**
     * Getting started example 12: Random environments and SolverENV.
     * <p>
     * This tutorial has been moved to RandomEnvExamples.renv_basic().
     * Delegates to that implementation for backward compatibility.
     * <p>
     * This tutorial illustrates how to model a queueing system operating in
     * a random environment, where system parameters (e.g., service rates)
     * change according to an underlying environmental process.
     * <p>
     * Scenario: A server that alternates between "Fast" and "Slow" modes.
     * In Fast mode, service rate is 4.0. In Slow mode, service rate is 1.0.
     * The environment switches from Fast->Slow at rate 0.5 and Slow->Fast at rate 1.0.
     * <p>
     * Features:
     * - Random environment with two operational stages
     * - Stage-dependent service rates
     * - Exponential transitions between environment stages
     * - ENV solver with Fluid (FLD) sub-solver
     * - Environment-averaged performance metrics
     *
     * @return configured environment model
     * @throws Exception if solver encounters an error
     * @see jline.examples.java.advanced.RandomEnvExamples#renv_basic()
     */
    public static Environment tut12_random_env() throws Exception {
        return RandomEnvExamples.renv_basic();
    }

    /**
     * Getting started example 13: UQ analysis with uncertain parameters.
     * <p>
     * Models an M/M/1 queue with arrival rate &lambda; = 0.5 and an uncertain
     * service rate represented by a {@link jline.lang.processes.Prior} with 30
     * Gaussian-weighted alternatives over [0.7, 2.5] centred at &mu; = 1.3.
     * The {@link UQ} solver wraps an inner solver (here MVA), runs it
     * once per alternative, and aggregates the per-alternative results into
     * prior-weighted means and per-alternative empirical posterior CDFs.
     *
     * @return the M/M/1 network with the Prior service distribution
     */
    public static Network tut13_posterior_analysis() {
        // Block 1: build the model with an uncertain service rate
        Network model = new Network("UncertainServiceModel");
        Source source = new Source(model, "Source");
        Queue queue   = new Queue(model, "Queue", SchedStrategy.FCFS);
        Sink sink     = new Sink(model, "Sink");
        OpenClass jobClass = new OpenClass(model, "Jobs", 0);
        source.setArrival(jobClass, new Exp(0.5));

        int numAlternatives = 30;
        double priorMean = 1.3, priorStd = 0.4;
        java.util.List<jline.lang.processes.Distribution> alternatives = new java.util.ArrayList<>();
        double[] priorProbs = new double[numAlternatives];
        double sum = 0.0;
        for (int i = 0; i < numAlternatives; i++) {
            double rate = 0.7 + (2.5 - 0.7) * i / (double) (numAlternatives - 1);
            alternatives.add(new Exp(rate));
            double z = (rate - priorMean) / priorStd;
            priorProbs[i] = Math.exp(-0.5 * z * z);
            sum += priorProbs[i];
        }
        for (int i = 0; i < numAlternatives; i++) {
            priorProbs[i] /= sum;
        }
        queue.setService(jobClass, new jline.lang.processes.Prior(alternatives, priorProbs));

        model.link(Network.serialRouting(source, queue, sink));

        // Block 2: solve via UQ wrapping MVA
        UQ post = new UQ(model, m -> new MVA(m));
        post.runAnalyzer();

        // Block 3: prior-weighted average and per-alternative summary
        post.getAvgTable().print();
        post.getPosteriorTable().print();

        // Block 4: extract posterior distribution of response time at the queue
        SolverUQ.EmpiricalCDF respDist = post.getPosteriorDist("R", queue, jobClass);
        System.out.printf("E[R] at Queue = %.4f%n", respDist.getMean());

        return model;
    }

    /**
     * Getting started example 14: Open cluster.
     * <p>
     * Source -> Dispatcher (Router) -> Server[1..M] -> Sink, with a single
     * open class. The example contrasts two equivalent ways to build the
     * model: the one-liner {@link Network#clusterPs(Matrix, Matrix)}
     * factory, and the chainable {@link Cluster} builder, which also
     * exposes helpers to compare dispatching policies on the same cluster.
     *
     * @return the open cluster Network built via the one-liner factory
     */
    public static Network tut14_cluster() {
        // Block 1: one-liner factory
        Matrix lambda = new Matrix("[0.4]");
        Matrix D = new Matrix("[1.0; 1.0; 1.0]");
        Network model = Network.clusterPs(lambda, D, RoutingStrategy.RAND);
        new MVA(model).getAvgTable().print();

        // Block 2: Cluster builder with non-uniform multi-server queues
        Cluster cluster = new Cluster().setNumStations(3).setArrivalRate(0.4).setServiceRate(1.0)
                .setScheduling(SchedStrategy.FCFS)
                .setStationServers(new int[] {2, 1, 1});
        new MVA(cluster.build()).getAvgTable().print();

        // Block 3: cross-check the same FCFS multi-server model under two simulators
        // (LDES is the SSJ-backed subprocess simulator; SSA is LINE's native
        // next-reaction-method stochastic simulator).
        System.out.println("\n=== LDES ===");
        new LDES(cluster.build(), "seed", 23000, "samples", 20000).getAvgTable().print();
        System.out.println("=== SSA ===");
        new SSA(cluster.build(), "seed", 23000, "samples", 20000).getAvgTable().print();

        // Block 4: compare dispatching policies via simulation
        Cluster cluster2 = new Cluster().setNumStations(3).setArrivalRate(0.4).setServiceRate(1.0)
                .setScheduling(SchedStrategy.PS);
        Function<Network, NetworkAvgTable> solverFcn =
                m -> new LDES(m, "seed", 23000, "samples", 5000).getAvgTable();
        cluster2.compareDispatching(solverFcn,
                RoutingStrategy.RAND, RoutingStrategy.RROBIN)
             .forEach((policy, table) -> {
                 System.out.println("\n=== Dispatching: " + policy + " ===");
                 table.print();
             });

        return model;
    }

    /** First entry of a bound field, which is null when the family does not compute that side. */
    private static double first(Matrix m) {
        return m == null || m.isEmpty() ? Double.NaN : m.get(0);
    }

    /**
     * Getting started example 15: bound analysis with SolverBA.
     * <p>
     * A bounding solver answers a different question from SolverMVA. Instead of a
     * single point estimate it returns one guaranteed side of an interval, and the
     * .lower/.upper pair of a family brackets the exact solution. Bounds need only
     * the service demands and the population, never the service distributions, so
     * they are cheap enough to sit inside an optimization loop where a full solve
     * would be too slow.
     *
     * @return the closed BoundsDemo model
     */
    public static Network tut15_bound_analysis() {
        // Block 1: model. A think Delay and two Queues of unequal speed, so that the
        // bottleneck is well defined.
        int N = 5;                                   // number of jobs in the closed chain
        Network model = new Network("BoundsDemo");
        Delay delay = new Delay(model, "Think");
        Queue q1 = new Queue(model, "Q1", SchedStrategy.PS);
        Queue q2 = new Queue(model, "Q2", SchedStrategy.PS);
        ClosedClass jobs = new ClosedClass(model, "C", N, delay);
        delay.setService(jobs, new Exp(1.0 / 2));     // think time  Z = 2
        q1.setService(jobs, new Exp(1.0 / 1.0));      // demand D1 = 1.0
        q2.setService(jobs, new Exp(1.0 / 1.5));      // demand D2 = 1.5  (bottleneck)
        model.link(Network.serialRouting(delay, q1, q2));

        // Block 2: the exact reference. The throughput at the reference station is the
        // system throughput of the closed chain, and is what every bound brackets.
        double Xexact = new MVA(model, "method", "exact").getAvgTable().getTput().get(0);

        // Block 3: the bounds table. getBoundsTable is the counterpart of getAvgTable:
        // it reports the bracket per station and class, with columns Qlower/Qupper and
        // Tlower/Tupper. A single call evaluates both sides of the family of the
        // selected method.
        new SolverBA(model, "method", "gb.upper").getBoundsTable().print();

        // Block 4: comparing families. getBounds is the programmatic accessor, returning
        // the raw bracket rather than a formatted table. aba uses only the bottleneck
        // demand and the total demand and is the crudest; bjb and gb exploit more
        // structure. Which family is sharpest is model dependent.
        System.out.printf("\n%-6s %12s %12s %12s\n", "family", "Tlower", "Texact", "Tupper");
        for (String family : new String[]{"aba", "bjb", "gb"}) {
            SolverBA.Bounds b = new SolverBA(model, "method", family + ".upper").getBounds();
            System.out.printf("%-6s %12.6f %12.6f %12.6f\n", family, first(b.Tlower), Xexact, first(b.Tupper));
        }

        // Block 5: a bound hierarchy tightening with the level option. Hierarchical
        // families are parameterized by the level option: raising it spends more work
        // and returns a tighter pair. The Eager-Sevcik hierarchy pbh becomes exact once
        // the level reaches the population, so the bracket width falls to zero at level N.
        System.out.printf("\n%-6s %12s %12s %12s\n", "level", "Tlower", "Tupper", "width");
        for (int level = 1; level <= N; level++) {
            SolverBA.Bounds b = new SolverBA(model, "method", "pbh.upper", "level", level).getBounds();
            double lo = first(b.Tlower), hi = first(b.Tupper);
            System.out.printf("%-6d %12.6f %12.6f %12.6f\n", level, lo, hi, hi - lo);
        }

        // Block 6: one-sided families. Not every family is two-sided. cub is upper-only
        // and mbjb and ldbcmp are lower-only, so the missing side is reported as NaN
        // rather than as zero, which keeps "no bound" distinguishable from "the bound is
        // zero".
        new SolverBA(model, "method", "cub.upper").getBoundsTable().print();

        // listValidMethods reports every method name the solver accepts. Some carry
        // structural restrictions beyond the feature set: sb and sib are delay-free, and
        // lr additionally requires a single-server single-class closed model, so on the
        // model above they raise an error rather than return a wrong answer.
        System.out.printf("SolverBA advertises %d methods.\n", new SolverBA(model).listValidMethods().length);

        // Block 7: scb, which brackets a DIFFERENT object. Every family above brackets
        // the exact solution of the model it is given. scb (Dowdy et al. 1992) does not:
        // it brackets the MULTICLASS system that a single-class model aggregates. The
        // single-class demands an analyst measures are the class demands weighted by the
        // unknown relative class throughputs, so the multiclass system behind them
        // performs at least as well as the aggregate -- its customers segregate and
        // contend less. scb.lower is therefore the EXACT single-class throughput, and
        // scb.upper adds the aggregation gap, which depends only on the population and
        // the device count and never on the demands. Because it brackets a different
        // object, scb is deliberately not an auto.* candidate, and it needs a delay-free
        // single-server model.
        Network scbModel = new Network("ScbDemo");
        Queue s1 = new Queue(scbModel, "S1", SchedStrategy.PS);
        Queue s2 = new Queue(scbModel, "S2", SchedStrategy.PS);
        Queue s3 = new Queue(scbModel, "S3", SchedStrategy.PS);
        ClosedClass scbJobs = new ClosedClass(scbModel, "C", 4, s1);
        s1.setService(scbJobs, new Exp(1 / 0.114));    // the paper's Section 2 example
        s2.setService(scbJobs, new Exp(1 / 0.040));
        s3.setService(scbJobs, new Exp(1 / 0.062));
        scbModel.link(Network.serialRouting(s1, s2, s3));
        SolverBA.Bounds b = new SolverBA(scbModel, "method", "scb.upper").getBounds();
        System.out.printf("\nscb: single-class X = %.4f, any multiclass system behind it runs at most %.4f\n",
                first(b.Tlower), first(b.Tupper));
        System.out.printf("     (the paper's multiclass counterpart of this example runs at 8.7615)\n");

        // The three companion bounds are demand-free and need no model at all.
        // pfqn_scbgap is the aggregation error budget: it can be attached to any result
        // computed on merged classes, since LINE merges classes into chains routinely.
        // pfqn_usumbound and pfqn_minclasses run the argument backwards, turning a
        // measured sum of utilizations into a lower bound on how many classes the
        // workload must have.
        // The undominated form needs r <= K, which is where Theorem 5 defines it.
        System.out.printf("\nmerging r of N=8 classes over K=5 devices costs at most:\n");
        for (int r : new int[]{2, 3, 4, 5}) {
            System.out.printf("  r=%d: %5.1f%% in general, %5.1f%% with no dominating class\n",
                    r, 100 * Pfqn_scb.pfqn_scbgap(8, 5, r, false), 100 * Pfqn_scb.pfqn_scbgap(8, 5, r, true));
        }
        System.out.printf("  r=8 (full aggregation): %5.1f%%\n", 100 * Pfqn_scb.pfqn_scbgap(8, 5));
        System.out.printf("K=2 devices, N=3 jobs: one class admits sum_k U_k <= %.2f\n",
                Pfqn_scb.pfqn_usumbound(1, 2, 3));
        System.out.printf("  a measured 1.6 therefore needs at least %d classes\n",
                Pfqn_scb.pfqn_minclasses(1.6, 2, 3));
        return model;
    }

    /**
     * Getting started example 15 (second tutorial under this number in MATLAB and Python):
     * two-class finite-capacity loss network.
     * <p>
     * Features:
     * - Two open classes visiting an infinite-server Delay
     * - A finite capacity region over the Delay: at most 5 jobs in total and 3 per class
     * - Jobs arriving to a full region are dropped (loss network)
     * - NC (Erlang fixed point, lossn), NC Monte Carlo integration (mci) and LDES simulation
     *
     * @return configured loss network model
     */
    public static Network tut15_loss_network() {
        Network model = new Network("LossNetwork");
        Source source = new Source(model, "Source");
        Delay delay = new Delay(model, "Delay");
        Sink sink = new Sink(model, "Sink");

        OpenClass class1 = new OpenClass(model, "Class1");
        OpenClass class2 = new OpenClass(model, "Class2");
        source.setArrival(class1, new Exp(0.3));
        source.setArrival(class2, new Exp(0.2));
        delay.setService(class1, new Exp(1.0));
        delay.setService(class2, new Exp(0.8));

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(class1, class1, source, delay, 1.0);
        P.set(class1, class1, delay, sink, 1.0);
        P.set(class2, class2, source, delay, 1.0);
        P.set(class2, class2, delay, sink, 1.0);
        model.link(P);

        Region region = model.addRegion(java.util.Collections.<Node>singletonList(delay));
        region.setGlobalMaxJobs(5);
        region.setClassMaxJobs(class1, 3);
        region.setClassMaxJobs(class2, 3);
        region.setDropRule(class1, true);
        region.setDropRule(class2, true);

        new NC(model).getAvgTable().print();
        new NC(model, "method", "mci", "samples", 100000, "seed", 23000).getAvgTable().print();
        new LDES(model, "seed", 23000, "samples", 100000).getAvgTable().print();
        return model;
    }

    /**
     * Getting started example 16: closed queueing Petri net.
     * <p>
     * Features:
     * - Two queueing places: CPU (single-server FCFS) and Think (infinite server)
     * - Two immediate transitions moving one token per firing between them
     * - LDES simulation of the net, cross-checked against the equivalent
     *   Delay + FCFS queue closed network solved exactly by MVA
     *
     * @return configured queueing Petri net
     */
    public static Network tut16_queueing_petri_net() {
        int population = 4;
        Network model = new Network("QueueingPetriNet");
        Place cpu = new Place(model, "CPU", SchedStrategy.FCFS);
        Place think = new Place(model, "Think", SchedStrategy.INF);
        ClosedClass jobs = new ClosedClass(model, "Jobs", population, think, 0);
        cpu.setService(jobs, new Exp(1.5));
        think.setService(jobs, new Exp(0.5));

        Transition toCPU = new Transition(model, "toCPU");
        Mode mode1 = toCPU.addMode("m1");
        toCPU.setTimingStrategy(mode1, TimingStrategy.IMMEDIATE);
        toCPU.setEnablingConditions(mode1, jobs, think, 1);
        toCPU.setFiringOutcome(mode1, jobs, cpu, 1);

        Transition toThink = new Transition(model, "toThink");
        Mode mode2 = toThink.addMode("m2");
        toThink.setTimingStrategy(mode2, TimingStrategy.IMMEDIATE);
        toThink.setEnablingConditions(mode2, jobs, cpu, 1);
        toThink.setFiringOutcome(mode2, jobs, think, 1);

        RoutingMatrix P = model.initRoutingMatrix();
        P.set(jobs, jobs, think, toCPU, 1.0);
        P.set(jobs, jobs, toCPU, cpu, 1.0);
        P.set(jobs, jobs, cpu, toThink, 1.0);
        P.set(jobs, jobs, toThink, think, 1.0);
        model.link(P);
        think.setState(Matrix.singleton(population));
        cpu.setState(Matrix.singleton(0));

        new LDES(model, "seed", 23000, "samples", 200000).getAvgTable().print();

        // Product-form reference: the same closed network without the transitions
        Network reference = new Network("Reference");
        Delay refDelay = new Delay(reference, "Think");
        Queue refQueue = new Queue(reference, "CPU", SchedStrategy.FCFS);
        ClosedClass refJobs = new ClosedClass(reference, "Jobs", population, refDelay, 0);
        refDelay.setService(refJobs, new Exp(0.5));
        refQueue.setService(refJobs, new Exp(1.5));
        reference.link(Network.serialRouting(refDelay, refQueue));
        new MVA(reference).getAvgTable().print();
        return model;
    }

    /**
     * Getting started example 17: colored generalized stochastic Petri net.
     * <p>
     * Features:
     * - Two token colors (Gold, Silver), two tokens each, starting in the Buffer place
     * - Immediate admission with inhibitor arcs on both colors, so only one token is in
     *   service, and firing weights choosing gold twice as often as silver
     * - Timed service with one exponential mode per color
     * - Exact CTMC solution cross-checked by SSA simulation
     *
     * @return configured colored GSPN
     */
    public static Network tut17_colored_gspn() {
        Network model = new Network("ColoredGSPN");
        Place buffer = new Place(model, "Buffer");
        Place server = new Place(model, "Server");
        Transition admit = new Transition(model, "admit");
        Transition serve = new Transition(model, "serve");
        ClosedClass gold = new ClosedClass(model, "Gold", 2, buffer, 0);
        ClosedClass silver = new ClosedClass(model, "Silver", 2, buffer, 0);

        // Immediate admission: gold is chosen twice as often as silver, and only one token is in service
        ClosedClass[] tokenClasses = new ClosedClass[]{gold, silver};
        String[] names = new String[]{"gold", "silver"};
        double[] weights = new double[]{2.0, 1.0};
        double[] rates = new double[]{3.0, 1.5};
        for (int k = 0; k < 2; k++) {
            Mode mode = admit.addMode(names[k]);
            admit.setTimingStrategy(mode, TimingStrategy.IMMEDIATE);
            admit.setEnablingConditions(mode, tokenClasses[k], buffer, 1);
            admit.setInhibitingConditions(mode, gold, server, 1);
            admit.setInhibitingConditions(mode, silver, server, 1);
            admit.setFiringOutcome(mode, tokenClasses[k], server, 1);
            admit.setFiringWeights(mode, weights[k]);
        }

        // Timed service, one exponential mode per color
        for (int k = 0; k < 2; k++) {
            Mode mode = serve.addMode(names[k]);
            serve.setDistribution(mode, new Exp(rates[k]));
            serve.setEnablingConditions(mode, tokenClasses[k], server, 1);
            serve.setFiringOutcome(mode, tokenClasses[k], buffer, 1);
        }

        RoutingMatrix P = model.initRoutingMatrix();
        for (int k = 0; k < 2; k++) {
            P.set(tokenClasses[k], tokenClasses[k], buffer, admit, 1.0);
            P.set(tokenClasses[k], tokenClasses[k], admit, server, 1.0);
            P.set(tokenClasses[k], tokenClasses[k], server, serve, 1.0);
            P.set(tokenClasses[k], tokenClasses[k], serve, buffer, 1.0);
        }
        model.link(P);
        Matrix bufferMarking = new Matrix(1, 2);
        bufferMarking.set(0, 0, 2);
        bufferMarking.set(0, 1, 2);
        buffer.setState(bufferMarking);
        server.setState(new Matrix(1, 2));

        new CTMC(model, "cutoff", 4).getAvgTable().print();
        new SSA(model, "seed", 23000, "samples", 200000).getAvgTable().print();
        return model;
    }

    /**
     * Main method for testing and demonstrating getting started examples.
     *
     * <p>Only builds the model of tut04_lb_routing(); call the individual tutNN_* methods to run the
     * other tutorials. The method names follow the MATLAB and Python numbering, including its two
     * tutorials numbered 15 (tut15_bound_analysis and tut15_loss_network).
     *
     * @param args command line arguments (not used)
     * @throws IllegalAccessException       if access restrictions prevent execution
     * @throws ParserConfigurationException if XML parsing configuration fails
     */
    public static void main(String[] args) throws IllegalAccessException, ParserConfigurationException {
        Network model = GettingStarted.tut04_lb_routing();
    }
}
