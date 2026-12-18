/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.processes;

import jline.io.Ret;
import jline.util.matrix.Matrix;
import jline.util.RandomManager;
import jline.util.Triple;
import jline.api.mc.Ctmc_multigrid;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

import static jline.api.mc.Ctmc_courtois.ctmc_courtois;
import static jline.api.mc.Ctmc_foxglynn.ctmc_foxglynn;
import static jline.api.mc.Ctmc_isfeasible.ctmc_isfeasible;
import static jline.api.mc.Ctmc_kms.ctmc_kms;
import static jline.api.mc.Ctmc_multigrid.ctmc_multigrid;
import static jline.api.mc.Ctmc_relsolve.ctmc_relsolve;
import static jline.api.mc.Ctmc_takahashi.ctmc_takahashi;
import static jline.api.mc.Ctmc_makeinfgen.ctmc_makeinfgen;
import static jline.api.mc.Ctmc_rand.ctmc_rand;
import static jline.api.mc.Ctmc_sens.ctmc_sens;
import static jline.api.mc.Ctmc_solve.ctmc_solve;
import static jline.api.mc.Ctmc_stochcomp.ctmc_stochcomp;
import static jline.api.mc.Ctmc_timeaverage.ctmc_timeaverage;
import static jline.api.mc.Ctmc_timereverse.ctmc_timereverse;
import static jline.api.mc.Ctmc_uniformization.ctmc_uniformization;
import static jline.api.mc.Dtmc_makestochastic.dtmc_makestochastic;

/**
 * A class for a continuous time Markov chain
 */
public class MarkovProcess extends Process {
    protected Matrix infGen;
    protected Matrix stateSpace;
    protected boolean isfinite;

    /**
     * Creates a CTMC with the specified infinitesimal generator
     * @param infGen the infinitesimal generator matrix
     */
    public MarkovProcess(Matrix infGen) {
        this(infGen, true, null);
    }

    /**
     * Creates a CTMC with the specified infinitesimal generator and finite flag
     * @param infGen the infinitesimal generator matrix
     * @param isFinite whether the CTMC is finite
     */
    public MarkovProcess(Matrix infGen, boolean isFinite) {
        this(infGen, isFinite, null);
    }

    /**
     * Creates a CTMC with the specified infinitesimal generator, finite flag, and state space
     * @param infGen the infinitesimal generator matrix
     * @param isFinite whether the CTMC is finite
     * @param stateSpace the state space representation
     */
    public MarkovProcess(Matrix infGen, boolean isFinite, Matrix stateSpace) {
        super("CTMC", 1);
        this.infGen = ctmc_makeinfgen(infGen);
        this.isfinite = isFinite;
        this.stateSpace = stateSpace;
    }

    /**
     * Convert to DTMC using uniformization
     * @return the equivalent DTMC
     */
    public MarkovChain toDTMC() {
        double q = infGen.elementMax() + RandomManager.nextDouble();
        return toDTMC(q);
    }

    public MarkovChain toDTMC(double q) {
        Matrix P = infGen.scale(1.0/q).add(Matrix.eye(infGen.getNumRows()));
        MarkovChain dtmc = new MarkovChain(P);
        if (stateSpace != null) {
            dtmc.setStateSpace(stateSpace);
        }
        return dtmc;
    }

    /**
     * Get time-reversed CTMC
     * @return time-reversed CTMC
     */
    public MarkovProcess toTimeReversed() {
        return new MarkovProcess(ctmc_timereverse(infGen));
    }

    /**
     * Set the state space
     * @param stateSpace the state space matrix
     */
    public void setStateSpace(Matrix stateSpace) {
        this.stateSpace = stateSpace;
    }

    /**
     * Get the infinitesimal generator matrix
     * @return the generator matrix
     */
    public Matrix getGenerator() {
        return infGen;
    }

    /**
     * Get probability of a specific state using steady-state analysis
     * @param state the state index (0-based)
     * @return the probability of the specified state
     */
    public double getProbState(int state) {
        Matrix steadyState = solve();
        if (state < 0 || state >= steadyState.getNumRows()) {
            throw new IndexOutOfBoundsException("State index " + state + " is out of bounds");
        }
        return steadyState.get(state, 0);
    }

    /**
     * Get probability of a specific state using Cramer's rule
     * @param state the state vector (if state space is defined) or single state index
     * @return the probability matrix containing the state probability
     */
    public Matrix getProbState(Matrix state) {
        if (stateSpace != null && state.getNumRows() == stateSpace.getNumCols()) {
            // Find matching state in state space
            for (int i = 0; i < stateSpace.getNumRows(); i++) {
                boolean match = true;
                for (int j = 0; j < stateSpace.getNumCols(); j++) {
                    if (Math.abs(stateSpace.get(i, j) - state.get(j, 0)) > 1e-10) {
                        match = false;
                        break;
                    }
                }
                if (match) {
                    Matrix result = new Matrix(1, 1);
                    result.set(0, 0, getProbState(i));
                    return result;
                }
            }
            // State not found in state space
            Matrix result = new Matrix(1, 1);
            result.set(0, 0, 0.0);
            return result;
        } else {
            // Assume state is a single index
            int stateIndex = (int) state.get(0, 0);
            Matrix result = new Matrix(1, 1);
            result.set(0, 0, getProbState(stateIndex));
            return result;
        }
    }

    /**
     * Solve the CTMC for steady-state probabilities
     * @return the steady-state probability vector
     */
    public Matrix solve() {
        return ctmc_solve(infGen);
    }

    /**
     * Distribution at time 1 from the uniform distribution, by Jensen uniformization.
     *
     * @return the distribution at time 1
     */
    public Matrix transientProb() {
        return transientProb(null, 1.0, "unif");
    }

    /**
     * Distribution at time 1 from pi0, by Jensen uniformization.
     *
     * @param pi0 initial distribution, uniform when null
     * @return the distribution at time 1
     */
    public Matrix transientProb(Matrix pi0) {
        return transientProb(pi0, 1.0, "unif");
    }

    /**
     * Distribution at time t from pi0, by Jensen uniformization.
     *
     * @param pi0 initial distribution, uniform when null
     * @param t   time point
     * @return the distribution at time t
     */
    public Matrix transientProb(Matrix pi0, double t) {
        return transientProb(pi0, t, "unif");
    }

    /**
     * Distribution at time t from pi0.
     *
     * @param pi0    initial distribution, uniform when null
     * @param t      time point
     * @param method "unif" for Jensen uniformization, "foxglynn" for the
     *               Fox-Glynn weights, which avoid evaluating the Poisson
     *               terms directly
     * @return the distribution at time t
     */
    public Matrix transientProb(Matrix pi0, double t, String method) {
        if (method != null && method.equalsIgnoreCase("foxglynn")) {
            return ctmc_foxglynn(uniformOrGiven(pi0), infGen, t);
        }
        return ctmc_uniformization(uniformOrGiven(pi0), infGen, t);
    }

    /**
     * Equilibrium distribution relative to a reference state, i.e. with
     * p(refstate) = 1. Unnormalized by construction, so it is defined even
     * where the normalizing constant is not.
     *
     * @param refstate 0-based index of the reference state
     * @return the relative equilibrium distribution
     */
    public Matrix solveRelative(int refstate) {
        return (Matrix) ctmc_relsolve(infGen, refstate)[0];
    }

    /**
     * Aggregation-disaggregation over a macrostate partition.
     *
     * @param MS     macrostates, each a list of 0-based state indices
     * @param method "courtois" (param is the randomization rate q), "kms" or
     *               "takahashi" (param is the iteration count, default 10), or
     *               "multi" (param is the second-level partition, a
     *               List&lt;List&lt;Integer&gt;&gt;)
     * @param param  the per-method parameter described above, may be null
     * @return the approximate stationary vector, the nearly-complete-
     *         decomposability index of the partition, and the largest index for
     *         which the approximation is meant to hold
     */
    @SuppressWarnings("unchecked")
    public Triple<Matrix, Double, Double> aggregate(List<List<Integer>> MS, String method, Object param) {
        String m = (method == null) ? "courtois" : method.toLowerCase();
        if (m.equals("courtois")) {
            return (param == null) ? ctmc_courtois(infGen, MS)
                    : ctmc_courtois(infGen, MS, ((Number) param).doubleValue());
        } else if (m.equals("kms")) {
            return ctmc_kms(infGen, MS, (param == null) ? 10 : ((Number) param).intValue());
        } else if (m.equals("takahashi")) {
            return ctmc_takahashi(infGen, MS, (param == null) ? 10 : ((Number) param).intValue());
        } else if (m.equals("multi")) {
            if (param == null) {
                throw new RuntimeException("The 'multi' method requires the second-level partition MSS.");
            }
            Ctmc_multigrid.CtmcMultigridResult res = ctmc_multigrid(infGen, MS, (List<List<Integer>>) param);
            return new Triple<Matrix, Double, Double>(res.p, res.eps, res.epsMAX);
        }
        throw new RuntimeException("Unknown aggregation method '" + method + "'.");
    }

    /**
     * Time-averaged distribution over [0,t].
     *
     * @param pi0 initial distribution, uniform when null
     * @param t   horizon
     * @return the time-averaged distribution over [0,t]
     */
    public Matrix timeAverage(Matrix pi0, double t) {
        return ctmc_timeaverage(uniformOrGiven(pi0), infGen, t).getLeft();
    }

    /**
     * Sensitivity of the stationary distribution to a scalar parameter.
     *
     * @param dQ derivative of the generator with respect to the parameter
     * @return the derivative of the stationary distribution
     */
    public Matrix sens(Matrix dQ) {
        return ctmc_sens(infGen, dQ, solve());
    }

    /**
     * Stochastic complement of a subset of states. Use stochCompFull to also
     * obtain the partitioned blocks.
     *
     * @param I 0-based indices of the states to retain
     * @return the generator of the complement on those states
     */
    public Matrix stochComp(List<Double> I) {
        return ctmc_stochcomp(infGen, I).S;
    }

    /**
     * Stochastic complement of a subset of states together with the blocks of
     * the generator partitioned by I and its complement, and the return-path
     * term T = Q12*inv(-Q22)*Q21, so that S = Q11 + T. Twin of the MATLAB
     * [S,Q11,Q12,Q21,Q22,T] = ctmc.stochCompFull(I) and of the Python
     * stochCompFull, which return the same six matrices.
     *
     * @param I 0-based indices of the states to retain
     * @return the complement and the blocks it was built from
     */
    public jline.solvers.ctmc.SolverCTMC.StochCompResult stochCompFull(List<Double> I) {
        return ctmc_stochcomp(infGen, I);
    }

    /**
     * Stochastic complement with the retained states given as ints, the same
     * call shape MarkovChain.stochComp(int...) accepts.
     *
     * @param I 0-based indices of the states to retain
     * @return the generator of the complement on those states
     */
    public Matrix stochComp(int... I) {
        return stochCompFull(I).S;
    }

    /**
     * stochCompFull with the retained states given as ints.
     *
     * @param I 0-based indices of the states to retain
     * @return the complement and the blocks it was built from
     */
    public jline.solvers.ctmc.SolverCTMC.StochCompResult stochCompFull(int... I) {
        List<Double> L = new ArrayList<Double>(I.length);
        for (int i : I) {
            L.add((double) i);
        }
        return ctmc_stochcomp(infGen, L);
    }

    /**
     * @return true when the generator is a valid one
     */
    public boolean isFeasible() {
        return ctmc_isfeasible(infGen);
    }

    /**
     * Embedded jump chain, i.e. the DTMC of the states visited at transition
     * epochs. Unlike toDTMC (uniformization) it does not preserve the
     * stationary distribution, since it drops the holding times; an absorbing
     * state stays absorbing.
     *
     * @return the embedded DTMC
     */
    public MarkovChain toEmbedded() {
        int n = infGen.getNumRows();
        Matrix P = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            double exitRate = -infGen.get(i, i);
            if (exitRate > 0) {
                for (int j = 0; j < n; j++) {
                    if (i != j) {
                        P.set(i, j, infGen.get(i, j) / exitRate);
                    }
                }
            } else {
                P.set(i, i, 1.0);
            }
        }
        MarkovChain dtmc = new MarkovChain(P);
        if (stateSpace != null) {
            dtmc.setStateSpace(stateSpace);
        }
        return dtmc;
    }

    /** The given initial distribution as a row vector, or the uniform one. */
    private Matrix uniformOrGiven(Matrix pi0) {
        int n = infGen.getNumRows();
        Matrix out = new Matrix(1, n);
        for (int i = 0; i < n; i++) {
            out.set(0, i, (pi0 == null || pi0.length() != n) ? 1.0 / n : pi0.get(i));
        }
        return out;
    }

    /**
     * Sample from the CTMC
     * @return sampled value
     */
    @Override
    public Matrix sample() {
        return sample(1);
    }

    /**
     * Sample n state transitions from the CTMC starting from steady-state
     * @param n number of state transitions to sample
     * @return matrix containing sampled states (column vector)
     */
    public Matrix sample(int n) {
        Matrix pi0 = solve(); // Start from steady-state
        return sample(n, pi0, RandomManager.getThreadRandomAsRandom());
    }

    /**
     * Sample n state transitions from the CTMC
     * @param n number of state transitions to sample
     * @param pi0 initial state distribution (if null, uses steady-state)
     * @param random random number generator
     * @return matrix containing sampled states (column vector)
     */
    public Matrix sample(int n, Matrix pi0, Random random) {
        int numStates = infGen.getNumRows();
        
        // Set initial distribution if not provided
        if (pi0 == null) {
            pi0 = solve(); // Use steady-state distribution
        }
        
        // Sample initial state from pi0
        double r = random.nextDouble();
        double cumulative = 0.0;
        int currentState = 0;
        for (int i = 0; i < numStates; i++) {
            cumulative += pi0.get(i, 0);
            if (r < cumulative) {
                currentState = i;
                break;
            }
        }
        
        // Precompute cumulative transition probabilities for each state
        Matrix F = new Matrix(numStates, numStates);
        for (int i = 0; i < numStates; i++) {
            double rowSum = 0.0;
            // Calculate sum of off-diagonal elements (transition rates)
            for (int j = 0; j < numStates; j++) {
                if (i != j) {
                    rowSum += infGen.get(i, j);
                }
            }
            
            if (rowSum > 0) {
                double cumulativeProb = 0.0;
                for (int j = 0; j < numStates; j++) {
                    if (i != j) {
                        cumulativeProb += infGen.get(i, j) / rowSum;
                    }
                    F.set(i, j, cumulativeProb);
                }
            }
        }
        
        Matrix result = new Matrix(n, 1);
        
        // Sample n state transitions
        for (int step = 0; step < n; step++) {
            result.set(step, 0, currentState);
            
            // Sample next state based on current state's transition rates
            if (step < n - 1) { // Don't sample next state for the last step
                r = random.nextDouble();
                for (int j = 0; j < numStates; j++) {
                    if (r < F.get(currentState, j)) {
                        currentState = j;
                        break;
                    }
                }
            }
        }
        
        return result;
    }

    /**
     * Get the state space
     * @return the state space matrix
     */
    public Matrix getStateSpace() {
        return stateSpace;
    }

    /**
     * Check if the CTMC is finite
     * @return true if finite
     */
    public boolean isFinite() {
        return isfinite;
    }

    /**
     * Create a random CTMC
     * @param nStates number of states
     * @return random CTMC
     */
    public static MarkovProcess rand(int nStates) {
        return new MarkovProcess(ctmc_rand(nStates));
    }

    /**
     * Create CTMC from sample system aggregation
     * @param samples matrix where each row is a sample trajectory, each column is a time step
     * @param sojournTimes matrix of sojourn times corresponding to each state in samples
     * @return CTMC constructed from samples by estimating transition rates
     */
    public static MarkovProcess fromSampleSysAggr(Matrix samples, Matrix sojournTimes) {
        return fromSampleSysAggr(samples, sojournTimes, -1);
    }

    /**
     * Create CTMC from sample system aggregation
     * @param samples matrix where each row is a sample trajectory, each column is a time step
     * @param sojournTimes matrix of sojourn times corresponding to each state in samples
     * @param numStates number of states (if -1, infer from data)
     * @return CTMC constructed from samples by estimating transition rates
     */
    public static MarkovProcess fromSampleSysAggr(Matrix samples, Matrix sojournTimes, int numStates) {
        if (samples == null || samples.getNumRows() == 0 || samples.getNumCols() < 2) {
            throw new IllegalArgumentException("Invalid sample data: need at least 1 trajectory with 2+ time steps");
        }
        if (sojournTimes == null || sojournTimes.getNumRows() != samples.getNumRows() || 
            sojournTimes.getNumCols() != samples.getNumCols()) {
            throw new IllegalArgumentException("Sojourn times matrix must have same dimensions as samples matrix");
        }

        // Determine number of states if not provided
        if (numStates <= 0) {
            double maxState = samples.elementMax();
            double minState = samples.elementMin();
            numStates = (int) (maxState - minState) + 1;
        }

        // Count transitions and accumulate sojourn times
        Matrix transitionCounts = new Matrix(numStates, numStates);
        Matrix totalSojournTimes = new Matrix(numStates, 1);
        
        for (int trajectory = 0; trajectory < samples.getNumRows(); trajectory++) {
            for (int t = 0; t < samples.getNumCols() - 1; t++) {
                int fromState = (int) samples.get(trajectory, t);
                int toState = (int) samples.get(trajectory, t + 1);
                double sojournTime = sojournTimes.get(trajectory, t);
                
                // Validate state indices and positive sojourn time
                if (fromState >= 0 && fromState < numStates && toState >= 0 && toState < numStates && sojournTime > 0) {
                    // Count transition
                    if (fromState != toState) { // Only count actual state changes
                        transitionCounts.set(fromState, toState, 
                            transitionCounts.get(fromState, toState) + 1.0);
                    }
                    
                    // Accumulate sojourn time in from state
                    totalSojournTimes.set(fromState, 0, 
                        totalSojournTimes.get(fromState, 0) + sojournTime);
                }
            }
        }

        // Convert counts and times to rates
        Matrix infGen = new Matrix(numStates, numStates);
        for (int i = 0; i < numStates; i++) {
            double totalTime = totalSojournTimes.get(i, 0);
            
            if (totalTime > 0) {
                // Calculate transition rates
                double totalRate = 0.0;
                for (int j = 0; j < numStates; j++) {
                    if (i != j) {
                        double rate = transitionCounts.get(i, j) / totalTime;
                        infGen.set(i, j, rate);
                        totalRate += rate;
                    }
                }
                
                // Set diagonal element (negative sum of off-diagonal rates)
                infGen.set(i, i, -totalRate);
            }
            // If no sojourn time observed, leave rates as zero (absorbing state)
        }

        return new MarkovProcess(infGen);
    }

    /**
     * Create CTMC from sample system aggregation (assuming unit sojourn times)
     * @param samples matrix where each row is a sample trajectory, each column is a time step
     * @return CTMC constructed from samples with unit time steps
     */
    public static MarkovProcess fromSampleSysAggr(Matrix samples) {
        // Create unit sojourn times matrix
        Matrix unitTimes = new Matrix(samples.getNumRows(), samples.getNumCols());
        for (int i = 0; i < samples.getNumRows(); i++) {
            for (int j = 0; j < samples.getNumCols(); j++) {
                unitTimes.set(i, j, 1.0);
            }
        }
        return fromSampleSysAggr(samples, unitTimes);
    }

    /**
     * Create CTMC from a SampleResult containing multi-node state trajectories.
     * Matches MATLAB MarkovProcess.fromSampleSysAggr(sa) where sa has .state{} and .t fields.
     *
     * @param sa the SampleResult from sampleSysAggr()
     * @return CTMC constructed from sampled state trajectories
     */
    @SuppressWarnings("unchecked")
    public static MarkovProcess fromSampleSysAggr(Ret.SampleResult sa) {
        // Build combined state matrix via Cartesian product of per-node states
        // MATLAB: sampleState = sa.state{1}; for r=2:length(sa.state), sampleState = State.cartesian(sampleState, sa.state{r}); end
        Matrix sampleState;
        if (sa.state instanceof List) {
            List<Matrix> stateList = (List<Matrix>) sa.state;
            if (stateList.isEmpty()) {
                throw new IllegalArgumentException("SampleResult state list is empty");
            }
            sampleState = stateList.get(0).copy();
            for (int r = 1; r < stateList.size(); r++) {
                sampleState = Matrix.cartesian(sampleState, stateList.get(r));
            }
        } else if (sa.state instanceof Matrix) {
            sampleState = ((Matrix) sa.state).copy();
        } else {
            throw new IllegalArgumentException("SampleResult state must be Matrix or List<Matrix>");
        }

        // Extract unique states and build hash: MATLAB [stateSpace,~,stateHash] = unique(sampleState,'rows')
        int nTimePoints = sampleState.getNumRows();
        int nDims = sampleState.getNumCols();
        Map<String, Integer> rowToIndex = new HashMap<>();
        List<double[]> uniqueRows = new ArrayList<>();
        int[] stateHash = new int[nTimePoints]; // 0-based indices

        for (int i = 0; i < nTimePoints; i++) {
            StringBuilder key = new StringBuilder();
            for (int d = 0; d < nDims; d++) {
                if (d > 0) key.append(",");
                key.append(sampleState.get(i, d));
            }
            String keyStr = key.toString();
            Integer idx = rowToIndex.get(keyStr);
            if (idx == null) {
                idx = uniqueRows.size();
                rowToIndex.put(keyStr, idx);
                double[] row = new double[nDims];
                for (int d = 0; d < nDims; d++) {
                    row[d] = sampleState.get(i, d);
                }
                uniqueRows.add(row);
            }
            stateHash[i] = idx;
        }

        int nStates = uniqueRows.size();

        // Build transition count matrix and hold times
        // MATLAB: dtmc(stateHash(i-1),stateHash(i)) += 1; holdTime(stateHash(i-1)) += sa.t(i) - sa.t(i-1)
        Matrix dtmc = new Matrix(nStates, nStates);
        double[] holdTime = new double[nStates];

        for (int i = 1; i < nTimePoints; i++) {
            int from = stateHash[i - 1];
            int to = stateHash[i];
            dtmc.set(from, to, dtmc.get(from, to) + 1.0);
            holdTime[from] += sa.t.get(i, 0) - sa.t.get(i - 1, 0);
        }

        // Normalize hold time by transition count: MATLAB holdTime = holdTime ./ sum(dtmc,2)
        for (int i = 0; i < nStates; i++) {
            double rowSum = 0;
            for (int j = 0; j < nStates; j++) {
                rowSum += dtmc.get(i, j);
            }
            if (rowSum > 0) {
                holdTime[i] = holdTime[i] / rowSum;
            }
        }

        // Make stochastic and divide by hold times, then make infgen
        // MATLAB: infGen = ctmc_makeinfgen(dtmc_makestochastic(dtmc)./(holdTime*ones(1,length(stateSpace))))
        Matrix stochDtmc = dtmc_makestochastic(dtmc);
        for (int i = 0; i < nStates; i++) {
            if (holdTime[i] > 0) {
                for (int j = 0; j < nStates; j++) {
                    stochDtmc.set(i, j, stochDtmc.get(i, j) / holdTime[i]);
                }
            }
        }
        Matrix infGen = ctmc_makeinfgen(stochDtmc);

        // Build state space matrix
        Matrix stateSpace = new Matrix(nStates, nDims);
        for (int i = 0; i < nStates; i++) {
            double[] row = uniqueRows.get(i);
            for (int d = 0; d < nDims; d++) {
                stateSpace.set(i, d, row[d]);
            }
        }

        return new MarkovProcess(infGen, true, stateSpace);
    }

    /**
     * Create CTMC from sample system aggregation (dispatches based on input type).
     * @param sa the sample aggregation object (Matrix or SampleResult)
     * @return CTMC constructed from samples
     */
    public static MarkovProcess fromSampleSysAggr(Object sa) {
        if (sa instanceof Matrix) {
            return fromSampleSysAggr((Matrix) sa);
        } else if (sa instanceof Ret.SampleResult) {
            return fromSampleSysAggr((Ret.SampleResult) sa);
        } else {
            throw new UnsupportedOperationException(
                "fromSampleSysAggr supports Matrix and Ret.SampleResult inputs, got: " +
                (sa == null ? "null" : sa.getClass().getName()));
        }
    }
}