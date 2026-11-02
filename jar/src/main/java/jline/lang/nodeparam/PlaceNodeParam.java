/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.nodeparam;

import jline.lang.NodeParam;

/**
 * Parameters of a Petri-net Place. A FLUID place (FSPN) holds one real level in [0, fluidcap]
 * starting at fluidinit and carries no tokens; an ordinary place leaves {@code fluid} false.
 */
public class PlaceNodeParam extends NodeParam {
    private static final long serialVersionUID = 1L;

    /** True for a fluid place. */
    public boolean fluid = false;

    /** Fluid capacity B, infinite when unbounded. */
    public double fluidcap = Double.POSITIVE_INFINITY;

    /** Initial fluid level. */
    public double fluidinit = 0.0;

    public PlaceNodeParam() {
        super();
    }

    /** Copies the routing fields of an ordinary NodeParam, leaving the place non-fluid. */
    public PlaceNodeParam(NodeParam other) {
        super();
        if (other != null) {
            this.weights = other.weights;
            this.outlinks = other.outlinks;
            this.weightedOutlinks = other.weightedOutlinks;
            this.d = other.d;
            this.patience = other.patience;
            this.sdr = other.sdr;
        }
    }

    @Override
    public boolean isEmpty() {
        return super.isEmpty() && !fluid;
    }
}
