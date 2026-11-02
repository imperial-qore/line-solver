/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang;

import jline.util.SerializableFunction;

import java.io.Serializable;

/**
 * A fluid-dependent firing-rate multiplier of a Petri-net transition mode (FSPN): the mode's
 * exponential firing rate is multiplied by {@code fun(level)}, where level is the fluid level of the
 * place with node index {@code node} (0-based).
 */
public class FluidRateDependence implements Serializable {
    private static final long serialVersionUID = 1L;

    /** 0-based node index of the fluid place read. */
    public final int node;

    /** Non-negative multiplier h(level). */
    public final SerializableFunction<Double, Double> fun;

    public FluidRateDependence(int node, SerializableFunction<Double, Double> fun) {
        this.node = node;
        this.fun = fun;
    }
}
