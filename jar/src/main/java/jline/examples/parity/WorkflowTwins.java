/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.Arrays;
import java.util.List;
import java.util.Map;

import jline.lang.processes.APH;
import jline.lang.processes.Erlang;
import jline.lang.processes.Exp;
import jline.lang.processes.Markovian;
import jline.lang.workflow.Workflow;
import jline.lang.workflow.WorkflowActivity;

/**
 * The {@code wf_*} twins: a workflow reduced to one phase-type law.
 *
 * <p>WHAT THESE GOLDENS HOLD is not a queue at all. Each reference script builds
 * an activity graph, calls {@code toPH()} to collapse it into a single
 * phase-type distribution, and prints that law's mean, its squared coefficient
 * of variation and its number of phases. No result table carries any of those,
 * so the twin records them itself under the key the goldens use --
 * {@code WF / PH / {mean, SCV, phases}}.
 *
 * <p>Every script prints the mean and the phase count; only three print the SCV.
 * All three are recorded regardless, because the comparator iterates the GOLDEN
 * and an extra recorded cell costs nothing, while a missing one cannot be
 * recovered later.
 */
public final class WorkflowTwins {

    /** The reference directory these scripts live in. */
    private static final String GROUP = "basic/workflowModels";

    private WorkflowTwins() {
    }

    static void register(Map<String, ParityExample> reg) {
        put(reg, "wf_serial", new ParityExample.Body() {
            public void run() {
                report(serial());
            }
        });
        put(reg, "wf_branch", new ParityExample.Body() {
            public void run() {
                report(branch());
            }
        });
        put(reg, "wf_parallel", new ParityExample.Body() {
            public void run() {
                report(parallel());
            }
        });
        put(reg, "wf_loop", new ParityExample.Body() {
            public void run() {
                report(loop());
            }
        });
        put(reg, "wf_complex", new ParityExample.Body() {
            public void run() {
                report(complex());
            }
        });
        put(reg, "wf_aph", new ParityExample.Body() {
            public void run() {
                report(aph());
            }
        });
        put(reg, "wf_erlang", new ParityExample.Body() {
            public void run() {
                report(erlang());
            }
        });
    }

    private static void put(Map<String, ParityExample> reg, String name, ParityExample.Body body) {
        reg.put(name, new ParityExample(GROUP, name, body));
    }

    // ------------------------------------------------------------- the graphs

    /** {@code A -> B -> C}, all exponential. */
    private static Workflow serial() {
        Workflow wf = new Workflow("SerialWorkflow");
        WorkflowActivity a = wf.addActivity("A", Exp.fitMean(1.0));
        WorkflowActivity b = wf.addActivity("B", Exp.fitMean(2.0));
        WorkflowActivity c = wf.addActivity("C", Exp.fitMean(1.5));
        wf.addPrecedence(Workflow.Serial(a, b));
        wf.addPrecedence(Workflow.Serial(b, c));
        return wf;
    }

    /** {@code A -> [B 60% | C 40%] -> D}. */
    private static Workflow branch() {
        Workflow wf = new Workflow("BranchingWorkflow");
        WorkflowActivity a = wf.addActivity("A", Exp.fitMean(1.0));
        WorkflowActivity b = wf.addActivity("B", Exp.fitMean(2.0));
        WorkflowActivity c = wf.addActivity("C", Exp.fitMean(5.0));
        WorkflowActivity d = wf.addActivity("D", Exp.fitMean(0.5));
        wf.addPrecedence(Workflow.OrFork(a, two(b, c), new double[]{0.6, 0.4}));
        wf.addPrecedence(Workflow.OrJoin(two(b, c), d));
        return wf;
    }

    /** {@code A -> [B || C] -> D}. */
    private static Workflow parallel() {
        Workflow wf = new Workflow("ParallelWorkflow");
        WorkflowActivity a = wf.addActivity("A", Exp.fitMean(1.0));
        WorkflowActivity b = wf.addActivity("B", Exp.fitMean(2.0));
        WorkflowActivity c = wf.addActivity("C", Exp.fitMean(3.0));
        WorkflowActivity d = wf.addActivity("D", Exp.fitMean(0.5));
        wf.addPrecedence(Workflow.AndFork(a, two(b, c)));
        wf.addPrecedence(Workflow.AndJoin(two(b, c), d));
        return wf;
    }

    /**
     * {@code A -> [B x 3] -> C}.
     *
     * <p>The body and the exit activity go in one post list, which is the
     * POST_LOOP convention this codebase and MATLAB share.
     */
    private static Workflow loop() {
        Workflow wf = new Workflow("LoopWorkflow");
        WorkflowActivity a = wf.addActivity("A", Exp.fitMean(1.0));
        WorkflowActivity b = wf.addActivity("B", Exp.fitMean(2.0));
        WorkflowActivity c = wf.addActivity("C", Exp.fitMean(0.5));
        wf.addPrecedence(Workflow.Loop(a, two(b, c), 3.0));
        return wf;
    }

    /** {@code A -> B -> [C || D] -> F -> G}. */
    private static Workflow complex() {
        Workflow wf = new Workflow("ComplexWorkflow");
        WorkflowActivity a = wf.addActivity("A", Exp.fitMean(0.5));
        WorkflowActivity b = wf.addActivity("B", Exp.fitMean(1.0));
        WorkflowActivity c = wf.addActivity("C", Exp.fitMean(2.0));
        WorkflowActivity d = wf.addActivity("D", Exp.fitMean(1.5));
        WorkflowActivity f = wf.addActivity("F", Exp.fitMean(1.0));
        WorkflowActivity g = wf.addActivity("G", Exp.fitMean(0.5));
        wf.addPrecedence(Workflow.Serial(a, b));
        wf.addPrecedence(Workflow.AndFork(b, two(c, d)));
        wf.addPrecedence(Workflow.AndJoin(two(c, d), f));
        wf.addPrecedence(Workflow.Serial(f, g));
        return wf;
    }

    /** {@code A -> B -> C} with three different SCVs, each fitted to an APH. */
    private static Workflow aph() {
        Workflow wf = new Workflow("APHWorkflow");
        WorkflowActivity a = wf.addActivity("A", APH.fitMeanAndSCV(1.0, 0.5));
        WorkflowActivity b = wf.addActivity("B", APH.fitMeanAndSCV(2.0, 2.0));
        WorkflowActivity c = wf.addActivity("C", APH.fitMeanAndSCV(1.5, 1.0));
        wf.addPrecedence(Workflow.Serial(a, b));
        wf.addPrecedence(Workflow.Serial(b, c));
        return wf;
    }

    /** {@code A -> B -> C}, two Erlangs then an exponential. */
    private static Workflow erlang() {
        Workflow wf = new Workflow("ErlangWorkflow");
        WorkflowActivity a = wf.addActivity("A", Erlang.fitMeanAndOrder(2.0, 4));
        WorkflowActivity b = wf.addActivity("B", Erlang.fitMeanAndOrder(3.0, 2));
        WorkflowActivity c = wf.addActivity("C", Exp.fitMean(1.0));
        wf.addPrecedence(Workflow.Serial(a, b));
        wf.addPrecedence(Workflow.Serial(b, c));
        return wf;
    }

    private static List<WorkflowActivity> two(WorkflowActivity a, WorkflowActivity b) {
        return Arrays.asList(a, b);
    }

    // ------------------------------------------------------------ the report

    /**
     * Collapse the graph and print -- and record -- the law it reduces to.
     *
     * <p>{@code Workflow.Serial} returns an ARRAY of precedences, so the caller
     * above passes it straight to the array overload of {@code addPrecedence}.
     */
    private static void report(Workflow wf) {
        Markovian ph = wf.toPH();
        double mean = ph.getMean();
        double scv = ph.getSCV();
        double phases = ph.getNumberOfPhases();
        jline.io.LineResultRecorder.scalar("WF", "PH", "mean", mean);
        jline.io.LineResultRecorder.scalar("WF", "PH", "SCV", scv);
        jline.io.LineResultRecorder.scalar("WF", "PH", "phases", phases);
        System.out.printf("Computed PH mean: %.4f%n", mean);
        System.out.printf("Computed PH SCV: %.4f%n", scv);
        System.out.printf("Number of phases: %d%n", (long) phases);
    }
}
