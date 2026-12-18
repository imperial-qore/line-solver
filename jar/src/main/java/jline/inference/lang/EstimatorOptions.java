/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.inference.lang;

import java.util.function.Function;

import jline.lang.Network;
import jline.solvers.NetworkSolver;

/**
 * Options for ParamEstimator.
 */
public class EstimatorOptions {
    public int verbose = 1;
    public String method = "ubr";
    public String variant = "default";
    public int iterMax = 1000;
    public double tol = 1e-3;
    public Function<Network, NetworkSolver> solverFactory = null;
    public int openPopulation = 100;
    public double[] x0 = null;
    /**
     * Seed of the random stream drawn by the sampling estimators ("gibbs").
     * Null keeps the former behaviour, an unseeded stream that differs on every
     * run; set it to make an estimate reproducible. The C++ twin is
     * EstimatorOptions::random_seed, MATLAB and Python spell it options.seed.
     */
    public Long seed = null;

    /**
     * Prior density of a demand for the 'mcmc' estimator, theta -> density
     * (unnormalised, shared by every estimated station and class); null keeps
     * the uniform prior on the grid. It must be finite and nonnegative on the
     * demand grid and positive somewhere on it (LINE:input:Option otherwise).
     */
    public java.util.function.DoubleUnaryOperator prior = null;

    /** Options of the variational estimator ("vi"). */
    public jline.inference.api.VariationalOptions variational =
            new jline.inference.api.VariationalOptions();
    /** Probability that a queue-length reading is faulty ("vi"). */
    public double epsilon = 0.05;
    /** Shape of the Gamma prior placed on each estimated rate ("vi"). */
    public double priorShape = 1.0;
    /** Posterior Gamma shapes left behind by the variational estimator. */
    public double[] posteriorAlpha = null;
    /** Posterior Gamma rates left behind by the variational estimator. */
    public double[] posteriorBeta = null;
    /** Evidence lower bound per iteration, left behind by the variational estimator. */
    public double[] bound = null;

    public EstimatorOptions() {}

    public static EstimatorOptions defaultOptions() {
        return new EstimatorOptions();
    }
}
