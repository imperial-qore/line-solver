/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang;

import jline.lang.constant.DropStrategy;
import jline.lang.nodes.Node;
import jline.util.matrix.Matrix;

import java.io.Serializable;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Collection of stations with constraints on the number of admitted jobs
 */
public class Region implements Serializable {

    private static final long serialVersionUID = 1L;

    public static final int UNBOUNDED = -1;

    private String name;
    public List<Node> nodes;
    public List<JobClass> classes;
    public Map<JobClass, Integer> classMaxJobs;
    public Map<JobClass, Integer> classMaxMemory;
    public Map<JobClass, DropStrategy> dropRule;
    public Map<JobClass, Double> classSize;  // per-class memory footprint; double so fractional sizes survive the MATLAB->Java transfer
    public Map<JobClass, Double> classWeight;
    private int globalMaxJobs;
    private double globalMaxMemory;  // double so fractional budgets pair with fractional classSize footprints
    private Matrix constraintA;  // Linear constraint matrix A (C x K), null if not set
    private Matrix constraintB;  // Linear constraint vector b (C x 1), null if not set
    private transient Network model;  // owning network, so a mutation can invalidate its cached struct

    public Region(List<Node> nodes, List<JobClass> classes) {
        this.nodes = nodes;
        this.classes = classes;
        this.globalMaxJobs = UNBOUNDED;
        this.globalMaxMemory = UNBOUNDED;

        // Initialize Maps for per-class properties
        this.classMaxJobs = new HashMap<>();
        this.classMaxMemory = new HashMap<>();
        this.dropRule = new HashMap<>();
        this.classSize = new HashMap<>();
        this.classWeight = new HashMap<>();

        // Initialize default values for each class
        for (JobClass jobClass : classes) {
            this.classMaxJobs.put(jobClass, UNBOUNDED);
            this.classMaxMemory.put(jobClass, UNBOUNDED);
            this.dropRule.put(jobClass, DropStrategy.WaitingQueue);
            this.classSize.put(jobClass, 1.0);
            this.classWeight.put(jobClass, 1.0);  // Default weight = 1.0
        }
    }

    /**
     * Records the owning network so that changing this region invalidates the
     * network's cached NetworkStruct. Set by Network.addRegion.
     *
     * @param model the network this region belongs to
     */
    public void setModel(Network model) {
        this.model = model;
    }

    /** Invalidates the owning network's cached struct after a change to this region. */
    private void invalidate() {
        if (this.model != null) {
            this.model.resetStruct();
        }
    }

    // Global methods
    public int getGlobalMaxJobs() {
        return globalMaxJobs;
    }

    public void setGlobalMaxJobs(int njobs) {
        this.globalMaxJobs = njobs;
        invalidate();
    }

    public double getGlobalMaxMemory() {
        return globalMaxMemory;
    }

    public void setGlobalMaxMemory(int memlim) {
        this.globalMaxMemory = memlim;
        invalidate();
    }

    public void setGlobalMaxMemory(double memlim) {
        this.globalMaxMemory = memlim;
        invalidate();
    }

    // Per-class methods
    public void setClassMaxJobs(JobClass jobClass, int njobs) {
        classMaxJobs.put(jobClass, njobs);
        invalidate();
    }

    public int getClassMaxJobs(JobClass jobClass) {
        return classMaxJobs.getOrDefault(jobClass, UNBOUNDED);
    }

    public void setClassMaxMemory(JobClass jobClass, int memlim) {
        classMaxMemory.put(jobClass, memlim);
        invalidate();
    }

    public int getClassMaxMemory(JobClass jobClass) {
        return classMaxMemory.getOrDefault(jobClass, UNBOUNDED);
    }

    /**
     * Sets the drop strategy for a specific job class.
     *
     * @param jobClass the job class to configure
     * @param strategy the drop strategy to apply (DROP, WaitingQueue, BlockingAfterService, etc.)
     */
    public void setDropRule(JobClass jobClass, DropStrategy strategy) {
        dropRule.put(jobClass, strategy);
        invalidate();
    }

    /**
     * Sets the drop rule using a boolean for backwards compatibility.
     *
     * @param jobClass the job class to configure
     * @param isDropEnabled true for DROP strategy, false for WaitingQueue
     */
    public void setDropRule(JobClass jobClass, boolean isDropEnabled) {
        if (isDropEnabled) {
            dropRule.put(jobClass, DropStrategy.Drop);
        } else {
            dropRule.put(jobClass, DropStrategy.WaitingQueue);
        }
        invalidate();
    }

    /**
     * Gets the drop strategy for a specific job class.
     *
     * @param jobClass the job class to query
     * @return the drop strategy for the job class
     */
    public DropStrategy getDropStrategy(JobClass jobClass) {
        return dropRule.getOrDefault(jobClass, DropStrategy.WaitingQueue);
    }

    /**
     * Gets the drop rule as a boolean for backwards compatibility.
     * Returns true if the strategy is DROP, false otherwise.
     *
     * @param jobClass the job class to query
     * @return true if drop is enabled, false otherwise
     */
    public boolean getDropRule(JobClass jobClass) {
        DropStrategy strategy = dropRule.getOrDefault(jobClass, DropStrategy.WaitingQueue);
        return strategy == DropStrategy.Drop;
    }

    public void setClassSize(JobClass jobClass, int size) {
        classSize.put(jobClass, (double) size);
        invalidate();
    }

    public void setClassSize(JobClass jobClass, double size) {
        classSize.put(jobClass, size);
        invalidate();
    }

    public double getClassSize(JobClass jobClass) {
        return classSize.getOrDefault(jobClass, 1.0);
    }

    public void setClassWeight(JobClass jobClass, double weight) {
        classWeight.put(jobClass, weight);
        invalidate();
    }

    public double getClassWeight(JobClass jobClass) {
        return classWeight.getOrDefault(jobClass, 1.0);
    }

    public List<Node> getNodes() {
        return nodes;
    }

    public String getName() {
        return name;
    }

    public void setName(String name) {
        this.name = name;
    }

    /**
     * Sets general linear admission constraints An &lt;= b.
     *
     * @param A constraint matrix (C x K) where C is the number of constraints
     *          and K is the number of classes
     * @param b capacity vector (C x 1)
     */
    public void setLinearConstraints(Matrix A, Matrix b) {
        this.constraintA = A;
        this.constraintB = b;
        invalidate();
    }

    /**
     * Alias of {@link #setLinearConstraints(Matrix, Matrix)}, matching the
     * MATLAB and Python {@code setConstraint}/{@code set_constraint}.
     *
     * @param A constraint matrix (C x K)
     * @param b capacity vector (C x 1)
     */
    public void setConstraint(Matrix A, Matrix b) {
        setLinearConstraints(A, b);
    }

    /**
     * Gets the linear admission constraints as the pair (A, b).
     *
     * @return a two-element array {A, b} holding the constraint matrix A
     *         (C x K) and the capacity vector b (C x 1); each entry is null
     *         if the corresponding constraint has not been set
     */
    public Matrix[] getLinearConstraints() {
        return new Matrix[]{constraintA, constraintB};
    }

    /**
     * Checks whether linear constraints have been set.
     *
     * @return true if linear constraints are defined
     */
    public boolean hasLinearConstraints() {
        return constraintA != null && constraintB != null;
    }
}

