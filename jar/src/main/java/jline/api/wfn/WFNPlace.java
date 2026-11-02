/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.wfn;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.lang.nodes.Place;

/**
 * A place in a Workflow Net.
 *
 * <p>A place holds the tokens that enable transitions. Its initial marking is
 * informational: the analyses of {@link WorkflowNet} always start from k tokens
 * in the source place, as WF-net soundness does.</p>
 *
 * <p>MATLAB twin: {@code matlab/src/api/wfn/WFNPlace.m}.</p>
 */
public class WFNPlace extends WFNNode {

    /** Initial token count */
    private int initialMarking;

    /** Corresponding Place of the Network the net was read from (fromNetwork), if any */
    private Place networkPlace;

    /**
     * Create a new WFNPlace.
     *
     * @param workflowNet    parent WorkflowNet
     * @param name           place name
     * @param initialMarking initial token count
     */
    public WFNPlace(WorkflowNet workflowNet, String name, int initialMarking) {
        super(workflowNet, name);
        setInitialMarking(initialMarking);
    }

    /**
     * Create a new WFNPlace without tokens.
     *
     * @param workflowNet parent WorkflowNet
     * @param name        place name
     */
    public WFNPlace(WorkflowNet workflowNet, String name) {
        this(workflowNet, name, 0);
    }

    public int getInitialMarking() {
        return initialMarking;
    }

    public void setInitialMarking(int marking) {
        if (marking < 0) {
            throw LineException.create(ErrorId.input("Argument"), "Initial marking cannot be negative.", null);
        }
        this.initialMarking = marking;
    }

    public Place getNetworkPlace() {
        return networkPlace;
    }

    void setNetworkPlace(Place networkPlace) {
        this.networkPlace = networkPlace;
    }
}
