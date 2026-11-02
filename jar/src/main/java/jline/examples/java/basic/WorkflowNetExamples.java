/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.java.basic;

import java.io.File;
import java.io.IOException;

import jline.api.wfn.CaseMetrics;
import jline.api.wfn.CycleTimeAnalysis;
import jline.api.wfn.ResourceLoads;
import jline.api.wfn.SoundnessReport;
import jline.api.wfn.WFNPlace;
import jline.api.wfn.WFNTransition;
import jline.api.wfn.WorkflowNet;
import jline.io.LineException;
import jline.lang.Network;
import jline.lang.processes.Erlang;
import jline.lang.processes.Exp;
import jline.lang.processes.Immediate;
import jline.lang.workflow.Workflow;
import jline.solvers.mva.SolverMVA;
import jline.solvers.ssa.SolverSSA;

/**
 * Workflow net examples, twins of matlab/examples/basic/wfnet/wfnet_*.m.
 * <p>
 * The examples cover:
 * - k-soundness checking with witnesses, and the three classic defects
 * - the exact phase-type cycle time of one case, series-parallel or not
 * - block structure, toWorkflow and the two toNetwork targets
 * - shared resources, open and closed streams of cases
 * - the PNML round trip
 */
public class WorkflowNetExamples {

    private static void check(boolean cond, String what) {
        if (!cond) {
            throw new IllegalStateException("Example check failed: " + what);
        }
    }

    private static void printRow(String title, String[] names, double[] values) {
        System.out.println(title);
        for (int j = 0; j < names.length; j++) {
            System.out.printf("  %-12s %.6f%n", names[j], values[j]);
        }
    }

    /**
     * Serial workflow net (wfnet_serial.m): i -> Task1 -> p1 -> Task2 -> p2 -> Task3 -> o.
     * <p>
     * One case without contention takes Task1 + Task2 + Task3, so its cycle time
     * is hypoexponential with mean 1/1 + 1/0.5 + 1/(2/3) = 4.5. getCycleTime
     * returns that law exactly, and toWorkflow gives a Workflow with the same one.
     */
    public static void wfnet_serial() {
        WorkflowNet wfn = new WorkflowNet("serial");
        WFNPlace i = wfn.addPlace("i");
        WFNPlace p1 = wfn.addPlace("p1");
        WFNPlace p2 = wfn.addPlace("p2");
        WFNPlace o = wfn.addPlace("o");
        WFNTransition t1 = wfn.addTransition("Task1", new Exp(1.0));
        WFNTransition t2 = wfn.addTransition("Task2", new Exp(0.5));
        WFNTransition t3 = wfn.addTransition("Task3", Erlang.fitMeanAndOrder(1.5, 3));
        wfn.addArc(i, t1); wfn.addArc(t1, p1);
        wfn.addArc(p1, t2); wfn.addArc(t2, p2);
        wfn.addArc(p2, t3); wfn.addArc(t3, o);

        SoundnessReport report = wfn.checkSoundness();
        System.out.printf("Soundness: %s%n", WorkflowNet.formatReport(report));
        check(report.isSound(), "serial net is sound");

        CycleTimeAnalysis an = wfn.getCycleTimeAnalysis();
        System.out.printf("Cycle time: mean %.4f, SCV %.4f, median %.4f, 95th percentile %.4f%n",
                an.mean, an.scv, an.percentile(0.5), an.percentile(0.95));
        check(Math.abs(an.mean - 4.5) < 1e-10, "mean 4.5");
        check(Math.abs(an.variance - (1 + 4 + 1.5 * 1.5 / 3)) < 1e-10, "variance");
        printRow("Expected token-time per place:", an.places, an.expectedTokenTime);

        Workflow wf = wfn.toWorkflow();
        check(Math.abs(wf.toPH().getMean() - an.mean) < 1e-8, "toWorkflow mean");
    }

    /**
     * AND and XOR blocks (wfnet_and_xor.m).
     * <p>
     * split (AND) runs ReviewA ~ Exp(1) and ReviewB ~ Exp(2) in parallel; join
     * (AND) waits for both. A choice (XOR) then runs FastTrack ~ Exp(4) with
     * probability 3/4 or SlowTrack ~ Exp(0.5) with probability 1/4, set by the
     * weights of the immediate transitions toFast and toSlow. Mean cycle time:
     * E[max(A,B)] + 3/4 * 1/4 + 1/4 * 2, with E[max(A,B)] = 1 + 1/2 - 1/3.
     */
    public static void wfnet_and_xor() {
        WorkflowNet wfn = new WorkflowNet("and_xor");
        WFNPlace i = wfn.addPlace("i");
        WFNPlace a = wfn.addPlace("a");
        WFNPlace b = wfn.addPlace("b");
        WFNPlace a2 = wfn.addPlace("a2");
        WFNPlace b2 = wfn.addPlace("b2");
        WFNPlace c = wfn.addPlace("c");
        WFNPlace f = wfn.addPlace("f");
        WFNPlace s = wfn.addPlace("s");
        WFNPlace o = wfn.addPlace("o");
        WFNTransition split = wfn.addTransition("split", new Immediate());
        WFNTransition reviewA = wfn.addTransition("ReviewA", new Exp(1));
        WFNTransition reviewB = wfn.addTransition("ReviewB", new Exp(2));
        WFNTransition join = wfn.addTransition("join", new Immediate());
        WFNTransition toFast = wfn.addTransition("toFast", new Immediate(), null, null, 1, 3.0);
        WFNTransition toSlow = wfn.addTransition("toSlow", new Immediate(), null, null, 1, 1.0);
        WFNTransition fast = wfn.addTransition("FastTrack", new Exp(4));
        WFNTransition slow = wfn.addTransition("SlowTrack", new Exp(0.5));
        wfn.addArc(i, split); wfn.addArc(split, a); wfn.addArc(split, b);
        wfn.addArc(a, reviewA); wfn.addArc(reviewA, a2);
        wfn.addArc(b, reviewB); wfn.addArc(reviewB, b2);
        wfn.addArc(a2, join); wfn.addArc(b2, join); wfn.addArc(join, c);
        wfn.addArc(c, toFast); wfn.addArc(c, toSlow);
        wfn.addArc(toFast, f); wfn.addArc(toSlow, s);
        wfn.addArc(f, fast); wfn.addArc(s, slow);
        wfn.addArc(fast, o); wfn.addArc(slow, o);

        double exact = (1 + 1.0 / 2 - 1.0 / 3) + 3.0 / 4 * 1.0 / 4 + 1.0 / 4 * 2;
        CycleTimeAnalysis an = wfn.getCycleTimeAnalysis();
        System.out.printf("Exact single-case cycle time: %.6f (closed form %.6f)%n", an.mean, exact);
        check(Math.abs(an.mean - exact) < 1e-10, "and_xor mean");
        printRow("Expected firings per transition:", an.transitions, an.expectedFirings);

        check(wfn.isBlockStructured(), "and_xor is block-structured");
        Workflow wf = wfn.toWorkflow();
        System.out.printf("Workflow.toPH mean: %.6f%n", wf.toPH().getMean());

        // Every task is an infinite server, so the mean cycle time does not depend on the arrival rate
        wfn.setArrivalProcess("poisson", 0.2);
        Network model = wfn.toNetwork("forkjoin");
        CaseMetrics metrics = wfn.getCaseMetrics(new SolverMVA(model, "verbose", false));
        System.out.printf("Fork-join network, MVA: cycle time %.6f, WIP %.6f%n", metrics.cycleTime, metrics.wip);
        printRow("Response time per task:", metrics.tasks, metrics.taskValues);
    }

    /**
     * A sound net that is not block-structured (wfnet_nonsp_sound.m).
     * <p>
     * split starts A and B in parallel. A enables both C and D; B enables only D,
     * so D waits for A and B while C waits only for A. join waits for C and D.
     * This "N" dependency is not a nesting of series, AND, XOR and loop blocks,
     * so toWorkflow and toNetwork("forkjoin") refuse it, but the net is sound:
     * getCycleTime analyses it exactly and toNetwork("spn") simulates it.
     */
    public static void wfnet_nonsp_sound() {
        WorkflowNet wfn = new WorkflowNet("nonsp");
        WFNPlace i = wfn.addPlace("i");
        WFNPlace pa = wfn.addPlace("pa");
        WFNPlace pb = wfn.addPlace("pb");
        WFNPlace ac = wfn.addPlace("ac");
        WFNPlace ad = wfn.addPlace("ad");
        WFNPlace bd = wfn.addPlace("bd");
        WFNPlace pc = wfn.addPlace("pc");
        WFNPlace pd = wfn.addPlace("pd");
        WFNPlace o = wfn.addPlace("o");
        WFNTransition split = wfn.addTransition("split", new Immediate());
        WFNTransition tA = wfn.addTransition("A", new Exp(1));
        WFNTransition tB = wfn.addTransition("B", new Exp(1));
        WFNTransition tC = wfn.addTransition("C", new Exp(1));
        WFNTransition tD = wfn.addTransition("D", new Exp(1));
        WFNTransition join = wfn.addTransition("join", new Immediate());
        wfn.addArc(i, split); wfn.addArc(split, pa); wfn.addArc(split, pb);
        wfn.addArc(pa, tA); wfn.addArc(tA, ac); wfn.addArc(tA, ad);
        wfn.addArc(pb, tB); wfn.addArc(tB, bd);
        wfn.addArc(ac, tC); wfn.addArc(tC, pc);
        wfn.addArc(ad, tD); wfn.addArc(bd, tD); wfn.addArc(tD, pd);
        wfn.addArc(pc, join); wfn.addArc(pd, join); wfn.addArc(join, o);

        check(wfn.checkSoundness().isSound(), "nonsp is sound");
        check(!wfn.isBlockStructured(), "nonsp is not block-structured");
        try {
            wfn.toWorkflow();
            throw new IllegalStateException("toWorkflow should refuse a net that is not block-structured");
        } catch (LineException err) {
            check(err.getIdentifier().equals("LINE:unsupported:Structure"), "toWorkflow refusal id");
            System.out.printf("toWorkflow refused: %s%n", err.getMessage());
        }

        CycleTimeAnalysis an = wfn.getCycleTimeAnalysis();
        // E[max(A + C, max(A,B) + D)] = 23/8 for four independent Exp(1)
        System.out.printf("Exact cycle time: %.6f (%d tangible states)%n", an.mean, an.numStates);
        check(Math.abs(an.mean - 23.0 / 8) < 1e-10, "nonsp mean 23/8");

        // One case at a time through the SPN, simulated: k/X by Little's law
        wfn.setClosedCases(1);
        Network model = wfn.toNetwork("spn");
        CaseMetrics metrics = wfn.getCaseMetrics(
                new SolverSSA(model, "seed", 23000, "samples", 200000, "verbose", false));
        System.out.printf("SPN, SSA: cycle time %.4f%n", metrics.cycleTime);
    }

    /**
     * Unsound workflow nets (wfnet_unsound.m).
     * <p>
     * checkSoundness explores the reachability graph from one token in i and
     * reports why a net is not sound, with a witness marking for each defect.
     */
    public static void wfnet_unsound() {
        // 1. AND-split followed by an XOR-join: the second branch puts a second token in o
        WorkflowNet wfn = new WorkflowNet("and_then_xor");
        WFNPlace i = wfn.addPlace("i");
        WFNPlace a = wfn.addPlace("a");
        WFNPlace b = wfn.addPlace("b");
        WFNPlace o = wfn.addPlace("o");
        WFNTransition s = wfn.addTransition("split", new Exp(1));
        WFNTransition x = wfn.addTransition("X", new Exp(1));
        WFNTransition y = wfn.addTransition("Y", new Exp(2));
        wfn.addArc(i, s); wfn.addArc(s, a); wfn.addArc(s, b);
        wfn.addArc(a, x); wfn.addArc(b, y); wfn.addArc(x, o); wfn.addArc(y, o);
        SoundnessReport report = wfn.checkSoundness();
        System.out.printf("%s: %s%n", wfn.getName(), WorkflowNet.formatReport(report));
        check(!report.isSound() && !report.improperCompletion.isEmpty(), "improper completion");
        try {
            wfn.getCycleTime();
            throw new IllegalStateException("getCycleTime should refuse an unsound net");
        } catch (LineException err) {
            check(err.getIdentifier().equals("LINE:unsupported:Structure"), "getCycleTime refusal id");
        }

        // 2. XOR-split followed by an AND-join: only one branch runs, so the join never fires
        wfn = new WorkflowNet("xor_then_and");
        i = wfn.addPlace("i");
        a = wfn.addPlace("a");
        b = wfn.addPlace("b");
        o = wfn.addPlace("o");
        x = wfn.addTransition("X", new Exp(1));
        y = wfn.addTransition("Y", new Exp(2));
        WFNTransition j = wfn.addTransition("join", new Exp(1));
        wfn.addArc(i, x); wfn.addArc(i, y); wfn.addArc(x, a); wfn.addArc(y, b);
        wfn.addArc(a, j); wfn.addArc(b, j); wfn.addArc(j, o);
        report = wfn.checkSoundness();
        System.out.printf("%s: %s%n", wfn.getName(), WorkflowNet.formatReport(report));
        check(!report.isSound() && report.deadlocks.size() == 2, "two deadlocks");
        check(report.deadTransitions.size() == 1 && report.deadTransitions.get(0).equals("join"), "dead join");

        // 3. A task that puts a token back in its own input and one more downstream makes the net unbounded
        wfn = new WorkflowNet("unbounded");
        i = wfn.addPlace("i");
        WFNPlace p = wfn.addPlace("p");
        WFNPlace q = wfn.addPlace("q");
        o = wfn.addPlace("o");
        WFNTransition t0 = wfn.addTransition("start", new Exp(1));
        WFNTransition t1 = wfn.addTransition("spawn", new Exp(1));
        WFNTransition t2 = wfn.addTransition("finish", new Exp(1));
        WFNTransition t3 = wfn.addTransition("collect", new Exp(1));
        wfn.addArc(i, t0); wfn.addArc(t0, p);
        wfn.addArc(p, t1); wfn.addArc(t1, p); wfn.addArc(t1, q);
        wfn.addArc(p, t2); wfn.addArc(t2, o);
        wfn.addArc(q, t3); wfn.addArc(t3, o);
        report = wfn.checkSoundness();
        System.out.printf("%s: %s%n", wfn.getName(), WorkflowNet.formatReport(report));
        check(!report.isSound() && report.unbounded, "unbounded");
    }

    /**
     * Tasks sharing a resource (wfnet_resource.m).
     * <p>
     * Intake ~ Exp(4) and Approval ~ Exp(4) run in sequence and are both served by
     * one clerk. Cases arrive as a Poisson stream of rate 1, so the clerk is an
     * M/M/1 queue with two job classes and load 1*(1/4 + 1/4) = 0.5: each visit
     * takes 0.25/(1 - 0.5) = 0.5 on average and the mean cycle time is 1.
     */
    public static void wfnet_resource() {
        WorkflowNet wfn = new WorkflowNet("clerk");
        WFNPlace i = wfn.addPlace("i");
        WFNPlace p = wfn.addPlace("p");
        WFNPlace o = wfn.addPlace("o");
        WFNTransition intake = wfn.addTransition("Intake", new Exp(4));
        WFNTransition approval = wfn.addTransition("Approval", new Exp(4));
        wfn.addArc(i, intake); wfn.addArc(intake, p);
        wfn.addArc(p, approval); wfn.addArc(approval, o);
        wfn.setResource(intake, "Clerk", 1);
        wfn.setResource(approval, "Clerk");
        wfn.setArrivalProcess("poisson", 1);

        ResourceLoads loads = wfn.getResourceLoads();
        printRow("Load per resource:", loads.resource, loads.load);
        check(Math.abs(loads.load[0] - 0.5) < 1e-12, "clerk load 0.5");

        // Fork-join target: the clerk is a Queue, the two tasks are two classes
        Network model = wfn.toNetwork("forkjoin");
        CaseMetrics metrics = wfn.getCaseMetrics(new SolverMVA(model, "verbose", false));
        System.out.printf("Fork-join network, MVA: cycle time %.6f%n", metrics.cycleTime);
        printRow("Utilisation per resource:", metrics.resources, metrics.resourceUtilization);
        check(Math.abs(metrics.cycleTime - 1) < 1e-8, "M/M/1 cycle time 1");

        // SPN target: the clerk is a place holding one token. A waiting Intake and a waiting Approval take the
        // free clerk with equal probability rather than first come first served, so the cycle time differs.
        model = wfn.toNetwork("spn");
        metrics = wfn.getCaseMetrics(new SolverSSA(model, "seed", 23000, "samples", 300000, "verbose", false));
        System.out.printf("SPN, SSA: cycle time %.4f, clerk utilisation %.4f%n",
                metrics.cycleTime, metrics.resourceUtilization[0]);
    }

    /**
     * A fixed number of concurrent cases (wfnet_closed.m).
     * <p>
     * Three cases circulate through a serial net whose two tasks share one
     * clerk: as soon as a case completes, a new one starts. That is a closed
     * cyclic network with population 3, which exact MVA solves.
     */
    public static void wfnet_closed() {
        WorkflowNet wfn = new WorkflowNet("closed");
        WFNPlace i = wfn.addPlace("i");
        WFNPlace p = wfn.addPlace("p");
        WFNPlace o = wfn.addPlace("o");
        WFNTransition intake = wfn.addTransition("Intake", new Exp(2));
        WFNTransition approval = wfn.addTransition("Approval", new Exp(1));
        wfn.addArc(i, intake); wfn.addArc(intake, p);
        wfn.addArc(p, approval); wfn.addArc(approval, o);
        wfn.setResource(intake, "Clerk", 1);
        wfn.setResource(approval, "Clerk");
        wfn.setClosedCases(3);

        SoundnessReport report = wfn.checkSoundness(3);
        System.out.printf("Soundness: %s%n", WorkflowNet.formatReport(report));
        check(report.isSound(), "3-sound");

        Network model = wfn.toNetwork("forkjoin");
        CaseMetrics metrics = wfn.getCaseMetrics(new SolverMVA(model, "verbose", false));
        System.out.printf("Fork-join network, MVA: throughput %.6f, cycle time %.6f%n",
                metrics.throughput, metrics.cycleTime);
        // A single FCFS server with total demand 1.5 is always busy with 3 cases
        check(Math.abs(metrics.throughput - 1 / 1.5) < 1e-8, "throughput 1/1.5");
        check(Math.abs(metrics.cycleTime - 3 * 1.5) < 1e-8, "cycle time 4.5");

        model = wfn.toNetwork("spn");
        metrics = wfn.getCaseMetrics(new SolverSSA(model, "seed", 23000, "samples", 200000, "verbose", false));
        System.out.printf("SPN, SSA: throughput %.4f, cycle time %.4f%n", metrics.throughput, metrics.cycleTime);
    }

    /**
     * PNML round trip (wfnet_pnml.m).
     * <p>
     * savePNML writes the net as a PNML document with its timing; fromPNML reads
     * it back into a WorkflowNet, finding the source and sink from the arcs.
     */
    public static void wfnet_pnml() throws IOException {
        WorkflowNet wfn = new WorkflowNet("pnml_demo");
        WFNPlace i = wfn.addPlace("i");
        WFNPlace a = wfn.addPlace("a");
        WFNPlace b = wfn.addPlace("b");
        WFNPlace a2 = wfn.addPlace("a2");
        WFNPlace b2 = wfn.addPlace("b2");
        WFNPlace o = wfn.addPlace("o");
        WFNTransition split = wfn.addTransition("split", new Exp(10));
        WFNTransition x = wfn.addTransition("X", new Exp(1));
        WFNTransition y = wfn.addTransition("Y", new Exp(2));
        WFNTransition join = wfn.addTransition("join", new Exp(10));
        wfn.addArc(i, split); wfn.addArc(split, a); wfn.addArc(split, b);
        wfn.addArc(a, x); wfn.addArc(x, a2); wfn.addArc(b, y); wfn.addArc(y, b2);
        wfn.addArc(a2, join); wfn.addArc(b2, join); wfn.addArc(join, o);

        File f = File.createTempFile("wfnet_pnml", ".pnml");
        WorkflowNet wfn2;
        try {
            wfn.savePNML(f.getAbsolutePath());
            wfn2 = WorkflowNet.fromPNML(f.getAbsolutePath());
        } finally {
            f.delete();
        }
        System.out.printf("Places: %d -> %d, transitions: %d -> %d, source %s, sink %s%n",
                wfn.getPlaces().size(), wfn2.getPlaces().size(),
                wfn.getTransitions().size(), wfn2.getTransitions().size(),
                wfn2.getSourcePlace().getName(), wfn2.getSinkPlace().getName());
        check(wfn2.getSourcePlace().getName().equals("i") && wfn2.getSinkPlace().getName().equals("o"), "source/sink");
        // 0.1 + E[max(Exp(1), Exp(2))] + 0.1
        check(Math.abs(wfn.getCycleTime().getMean() - (0.2 + 1 + 1.0 / 2 - 1.0 / 3)) < 1e-10, "pnml mean");
        check(Math.abs(wfn2.getCycleTime().getMean() - wfn.getCycleTime().getMean()) < 1e-10, "round-trip mean");
    }

    public static void main(String[] args) throws Exception {
        System.out.println("=== wfnet_serial ===");
        wfnet_serial();
        System.out.println("\n=== wfnet_and_xor ===");
        wfnet_and_xor();
        System.out.println("\n=== wfnet_nonsp_sound ===");
        wfnet_nonsp_sound();
        System.out.println("\n=== wfnet_unsound ===");
        wfnet_unsound();
        System.out.println("\n=== wfnet_resource ===");
        wfnet_resource();
        System.out.println("\n=== wfnet_closed ===");
        wfnet_closed();
        System.out.println("\n=== wfnet_pnml ===");
        wfnet_pnml();
    }
}
