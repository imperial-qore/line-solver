/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.wfn;

/**
 * Case-level metrics of a compiled Workflow Net, returned by
 * {@link WorkflowNet#getCaseMetrics(jline.solvers.NetworkSolver)}.
 *
 * <p>MATLAB twin: the struct returned by {@code WorkflowNet.getCaseMetrics},
 * whose tables are the name/value arrays here.</p>
 */
public class CaseMetrics {

    /** "forkjoin" or "spn" */
    public String target;

    /** "open" or "closed" */
    public String mode;

    /** Cases completed per unit time */
    public double throughput;

    /** Mean number of cases in the system */
    public double wip;

    /** Mean case cycle time (Little's law) */
    public double cycleTime;

    /** Resource names (resources, then tasks with finite servers of their own) */
    public String[] resources = new String[0];

    /** Servers of each resource */
    public int[] resourceServers = new int[0];

    /** Utilisation of each resource */
    public double[] resourceUtilization = new double[0];

    /** Task names */
    public String[] tasks = new String[0];

    /**
     * Per task: mean response time at its station (forkjoin), or mean number of
     * tokens in service (spn, tasks holding a resource only)
     */
    public double[] taskValues = new double[0];

    /** Place names (spn only) */
    public String[] places = new String[0];

    /** Mean tokens per place (spn only) */
    public double[] placeQLen = new double[0];
}
