/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.wfn;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.lang.constant.SchedStrategy;

/**
 * A shared resource of a Workflow Net.
 *
 * <p>A resource is shared by every task that names it and by every case: a task
 * holding the resource can fire only while one of its servers is free. Assign
 * it with {@link WorkflowNet#setResource(WFNTransition, String, Integer, SchedStrategy)}.</p>
 *
 * <p>MATLAB twin: {@code matlab/src/api/wfn/WFNResource.m}.</p>
 */
public class WFNResource {

    /** Resource name */
    private String name;

    /** Number of servers */
    private int servers = 1;

    /** Scheduling strategy of the resource queue in the fork-join target */
    private SchedStrategy scheduling = SchedStrategy.FCFS;

    /**
     * Create a new resource with one FCFS server.
     *
     * @param name resource name
     */
    public WFNResource(String name) {
        if (name == null) {
            throw LineException.create(ErrorId.input("Argument"), "Name is required.", null);
        }
        this.name = name;
    }

    /**
     * Create a new resource.
     *
     * @param name       resource name
     * @param servers    number of servers
     * @param scheduling scheduling strategy
     */
    public WFNResource(String name, int servers, SchedStrategy scheduling) {
        this(name);
        setServers(servers);
        setScheduling(scheduling);
    }

    public String getName() {
        return name;
    }

    public void setName(String name) {
        this.name = name;
    }

    public int getServers() {
        return servers;
    }

    public void setServers(int servers) {
        if (servers < 1) {
            throw LineException.create(ErrorId.input("Argument"), "Number of servers must be at least 1.", null);
        }
        this.servers = servers;
    }

    public SchedStrategy getScheduling() {
        return scheduling;
    }

    public void setScheduling(SchedStrategy scheduling) {
        this.scheduling = scheduling;
    }

    @Override
    public String toString() {
        return "WFNResource(name='" + name + "', servers=" + servers + ", scheduling=" + scheduling + ")";
    }
}
