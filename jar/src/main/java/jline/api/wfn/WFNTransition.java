/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.wfn;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.lang.constant.TimingStrategy;
import jline.lang.nodes.Transition;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.lang.processes.Immediate;
import jline.lang.workflow.WorkflowActivity;

/**
 * A transition (task) of a Workflow Net.
 *
 * <p>A timed transition fires after a delay drawn from its distribution; an
 * immediate transition fires in zero time, and among the enabled immediate
 * transitions only those of the highest priority fire, chosen with probability
 * proportional to their weights. {@link #INFINITE_SERVERS} (the default of
 * {@link WorkflowNet#addTransition}) means the transition imposes no
 * concurrency limit of its own.</p>
 *
 * <p>MATLAB twin: {@code matlab/src/api/wfn/WFNTransition.m}.</p>
 */
public class WFNTransition extends WFNNode {

    /** Server count meaning "no concurrency limit" (MATLAB Inf) */
    public static final int INFINITE_SERVERS = Integer.MAX_VALUE;

    /** Firing-time distribution */
    private Distribution distribution = new Exp(1.0);

    /** Timing strategy (TIMED or IMMEDIATE) */
    private TimingStrategy timing = TimingStrategy.TIMED;

    /** Number of concurrent firings */
    private int servers = 1;

    /** Firing priority of an immediate transition */
    private int priority = 1;

    /** Firing weight of an immediate transition */
    private double weight = 1.0;

    /** Assigned shared resource, or null */
    private WFNResource resource;

    /** Activity of the last Workflow built by toWorkflow, if any */
    private WorkflowActivity workflowActivity;

    /** Transition of the Network the net was read from (fromNetwork), if any */
    private Transition networkTransition;

    /**
     * Create a new WFNTransition.
     *
     * @param workflowNet  parent WorkflowNet
     * @param name         transition name
     * @param distribution firing-time distribution
     * @param timing       timing strategy
     * @param servers      number of servers ({@link #INFINITE_SERVERS} for no limit)
     * @param priority     firing priority
     * @param weight       firing weight
     */
    public WFNTransition(WorkflowNet workflowNet, String name, Distribution distribution,
                         TimingStrategy timing, int servers, int priority, double weight) {
        super(workflowNet, name);
        if (distribution != null) {
            this.distribution = distribution;
        }
        if (timing != null) {
            this.timing = timing;
        }
        this.servers = servers;
        this.priority = priority;
        this.weight = weight;
    }

    public Distribution getDistribution() {
        return distribution;
    }

    public void setDistribution(Distribution distribution) {
        if (distribution == null) {
            throw LineException.create(ErrorId.input("Argument"), "Distribution must be a LINE Distribution object.", null);
        }
        this.distribution = distribution;
    }

    public TimingStrategy getTiming() {
        return timing;
    }

    public void setTiming(TimingStrategy timing) {
        if (timing != TimingStrategy.TIMED && timing != TimingStrategy.IMMEDIATE) {
            throw LineException.create(ErrorId.input("Argument"),
                    "Timing must be TimingStrategy.TIMED or TimingStrategy.IMMEDIATE.", null);
        }
        this.timing = timing;
        if (timing == TimingStrategy.IMMEDIATE) {
            this.distribution = Immediate.getInstance();
        }
    }

    public int getServers() {
        return servers;
    }

    /** @return true unless the server count is {@link #INFINITE_SERVERS} */
    public boolean hasFiniteServers() {
        return servers != INFINITE_SERVERS;
    }

    public void setServers(int servers) {
        if (servers < 1) {
            throw LineException.create(ErrorId.input("Argument"), "Number of servers must be at least 1.", null);
        }
        this.servers = servers;
    }

    public int getPriority() {
        return priority;
    }

    public void setPriority(int priority) {
        if (priority <= 0) {
            throw LineException.create(ErrorId.input("Argument"), "Priority must be positive.", null);
        }
        this.priority = priority;
    }

    public double getWeight() {
        return weight;
    }

    public void setWeight(double weight) {
        if (!(weight > 0)) {
            throw LineException.create(ErrorId.input("Argument"), "Weight must be positive.", null);
        }
        this.weight = weight;
    }

    public WFNResource getResource() {
        return resource;
    }

    void setResource(WFNResource resource) {
        this.resource = resource;
    }

    public WorkflowActivity getWorkflowActivity() {
        return workflowActivity;
    }

    void setWorkflowActivity(WorkflowActivity workflowActivity) {
        this.workflowActivity = workflowActivity;
    }

    public Transition getNetworkTransition() {
        return networkTransition;
    }

    void setNetworkTransition(Transition networkTransition) {
        this.networkTransition = networkTransition;
    }

    public boolean isTimed() {
        return timing == TimingStrategy.TIMED;
    }

    public boolean isImmediate() {
        return timing == TimingStrategy.IMMEDIATE;
    }

    @Override
    public String toString() {
        return "WFNTransition(name='" + getName() + "', timing=" + (isTimed() ? "TIMED" : "IMMEDIATE")
                + ", servers=" + (hasFiniteServers() ? String.valueOf(servers) : "Inf")
                + ", priority=" + priority + ", weight=" + weight + ", index=" + getIndex() + ")";
    }
}
