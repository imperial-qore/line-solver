/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

/**
 * One runnable twin: the reference directory it came from, its name, its body.
 *
 * <p>The name is the reference script's own -- {@code statepr_aggr} is
 * {@code statepr_aggr.py} -- because that is the key parity-static uses to pair
 * a row with its golden.
 */
public class ParityExample {

    /** A body that may fail the way a solver fails, i.e. with a checked exception. */
    public interface Body {
        void run() throws Exception;
    }

    public final String group;
    public final String name;
    public final Body body;

    public ParityExample(String group, String name, Body body) {
        this.group = group;
        this.name = name;
        this.body = body;
    }
}
