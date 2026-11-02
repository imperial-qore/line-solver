/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.wfn;

import jline.io.ErrorId;
import jline.io.LineException;

/**
 * Common base of the places and transitions of a {@link WorkflowNet}.
 *
 * <p>MATLAB keeps {@code WFNPlace} and {@code WFNTransition} unrelated and tells
 * them apart with {@code isa}; the base class gives Java a single argument type
 * for {@link WorkflowNet#addArc(WFNNode, WFNNode)}.</p>
 */
public abstract class WFNNode {

    /** Parent WorkflowNet */
    private final WorkflowNet workflowNet;

    /** Node name */
    private final String name;

    /** Position in the place list or in the transition list of the parent net (0-based) */
    private int index = -1;

    /**
     * Create a new node.
     *
     * @param workflowNet parent WorkflowNet
     * @param name        node name
     */
    protected WFNNode(WorkflowNet workflowNet, String name) {
        if (workflowNet == null || name == null) {
            throw LineException.create(ErrorId.input("Argument"), "WorkflowNet and name are required.", null);
        }
        this.workflowNet = workflowNet;
        this.name = name;
    }

    public WorkflowNet getWorkflowNet() {
        return workflowNet;
    }

    public String getName() {
        return name;
    }

    public int getIndex() {
        return index;
    }

    void setIndex(int index) {
        this.index = index;
    }

    @Override
    public String toString() {
        return getClass().getSimpleName() + "(name='" + name + "', index=" + index + ")";
    }
}
