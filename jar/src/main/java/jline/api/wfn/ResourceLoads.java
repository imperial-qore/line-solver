/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.wfn;

/**
 * Per-resource load of an open stream of cases, returned by
 * {@link WorkflowNet#getResourceLoads(double)}.
 *
 * <p>Row i describes one resource, or one task with a finite server count of
 * its own (resources first, in declaration order). MATLAB twin: the table with
 * columns Resource, Servers, DemandPerCase, Load, Stable.</p>
 */
public class ResourceLoads {

    /** Resource or task name */
    public String[] resource;

    /** Number of servers */
    public int[] servers;

    /** Expected busy time per case: sum over its tasks of E[firings] * E[time] */
    public double[] demandPerCase;

    /** Offered load per server: lambda * demandPerCase / servers */
    public double[] load;

    /** True where the load is below 1 */
    public boolean[] stable;

    /** @return number of rows */
    public int size() {
        return resource.length;
    }
}
