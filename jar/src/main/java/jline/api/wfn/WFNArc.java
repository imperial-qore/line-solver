/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.wfn;

import jline.io.ErrorId;
import jline.io.LineException;

/**
 * An arc of a Workflow Net, from a place to a transition or from a transition
 * to a place, with a positive integer weight (multiplicity).
 *
 * <p>Arcs are created by {@link WorkflowNet#addArc(WFNNode, WFNNode, int)},
 * which checks the endpoints.</p>
 *
 * <p>MATLAB twin: {@code matlab/src/api/wfn/WFNArc.m}.</p>
 */
public class WFNArc {

    /** Source node (WFNPlace or WFNTransition) */
    private final WFNNode source;

    /** Target node (WFNPlace or WFNTransition) */
    private final WFNNode target;

    /** Arc weight */
    private int weight;

    /** Parent WorkflowNet */
    private final WorkflowNet workflowNet;

    /**
     * Create a new WFNArc.
     *
     * @param workflowNet parent WorkflowNet
     * @param source      source node
     * @param target      target node
     * @param weight      arc weight
     */
    public WFNArc(WorkflowNet workflowNet, WFNNode source, WFNNode target, int weight) {
        if (workflowNet == null || source == null || target == null) {
            throw LineException.create(ErrorId.input("Argument"), "WorkflowNet, source, and target are required.", null);
        }
        this.workflowNet = workflowNet;
        this.source = source;
        this.target = target;
        setWeight(weight);
    }

    public WFNNode getSource() {
        return source;
    }

    public WFNNode getTarget() {
        return target;
    }

    public int getWeight() {
        return weight;
    }

    public void setWeight(int weight) {
        if (weight <= 0) {
            throw LineException.create(ErrorId.input("Argument"), "Arc weight must be positive.", null);
        }
        this.weight = weight;
    }

    public WorkflowNet getWorkflowNet() {
        return workflowNet;
    }

    @Override
    public String toString() {
        return "WFNArc(" + source.getName() + " -> " + target.getName() + ", weight=" + weight + ")";
    }
}
