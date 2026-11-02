/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang;

import jline.util.SerializableFunction;
import jline.util.matrix.Matrix;

import java.io.Serializable;

/**
 * A marking-dependent multiplier of a fluid flow of a Petri-net transition mode (FSPN): the flow of the
 * mode into or out of the fluid place with node index {@code node} (0-based) becomes
 * {@code k * rate * fun(M)}, with k the running servers. M is the (nnodes x nclasses) marking matrix with
 * only the rows in {@code read} filled; an empty {@code read} on the node stands for the mode's input
 * places and is resolved when the network struct is refreshed.
 */
public class FluidFlowDependence implements Serializable {
    private static final long serialVersionUID = 1L;

    /** 0-based node index of the fluid place whose flow is scaled. */
    public final int node;

    /** Non-negative multiplier phi(M) of the marking matrix. */
    public final SerializableFunction<Matrix, Double> fun;

    /** 0-based node indices of the token places phi reads, ascending; empty for the mode's input places. */
    public final int[] read;

    public FluidFlowDependence(int node, SerializableFunction<Matrix, Double> fun, int[] read) {
        this.node = node;
        this.fun = fun;
        this.read = read == null ? new int[0] : read;
    }
}
