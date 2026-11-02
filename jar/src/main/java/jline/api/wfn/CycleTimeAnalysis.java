/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.wfn;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.lang.processes.PH;
import jline.util.matrix.Matrix;

/**
 * Exact single-case analysis of a sound Workflow Net, returned by
 * {@link WorkflowNet#getCycleTimeAnalysis()}.
 *
 * <p>The case duration of one case without contention is phase-type with
 * initial vector {@code alpha} and subgenerator {@code Q} over the tangible
 * transient states; {@code 1 - sum(alpha)} is the probability that the case
 * completes in zero time. MATLAB twin: the struct returned by
 * {@code WorkflowNet.getCycleTimeAnalysis}, whose {@code firings} and
 * {@code placeTime} tables are the name/value arrays here.</p>
 */
public class CycleTimeAnalysis {

    /** PH law of the case duration */
    public PH ph;

    /** Mean case duration */
    public double mean;

    /** First three raw moments */
    public double[] moments;

    /** Variance of the case duration */
    public double variance;

    /** Squared coefficient of variation */
    public double scv;

    /** Probability that a case completes in zero time */
    public double zeroTimeProb;

    /** Transition names, in transition order */
    public String[] transitions;

    /** Expected firings of each transition in one case */
    public double[] expectedFirings;

    /** Place names, in place order */
    public String[] places;

    /** Expected token-time spent in each place by one case */
    public double[] expectedTokenTime;

    /** Number of tangible transient states */
    public int numStates;

    private final Matrix alpha;
    private final Matrix Q;

    CycleTimeAnalysis(Matrix alpha, Matrix Q) {
        this.alpha = alpha;
        this.Q = Q;
    }

    /**
     * Cumulative distribution function of the case duration.
     *
     * @param t time
     * @return P(duration &lt;= t)
     */
    public double cdf(double t) {
        return WorkflowNet.phCdf(alpha, Q, t);
    }

    /**
     * Quantile of the case duration, by bisection on the CDF.
     *
     * @param q level in (0,1)
     * @return the q-quantile
     */
    public double percentile(double q) {
        return WorkflowNet.phQuantile(alpha, Q, q, mean);
    }

    /**
     * Expected firings of a transition in one case.
     *
     * @param transition transition name
     * @return expected number of firings
     */
    public double getExpectedFirings(String transition) {
        return expectedFirings[find(transitions, transition)];
    }

    /**
     * Expected token-time of a place in one case.
     *
     * @param place place name
     * @return expected token-time
     */
    public double getExpectedTokenTime(String place) {
        return expectedTokenTime[find(places, place)];
    }

    private static int find(String[] names, String name) {
        for (int i = 0; i < names.length; i++) {
            if (names[i].equals(name)) {
                return i;
            }
        }
        throw LineException.create(ErrorId.input("Argument"), "No element named \"" + name + "\".", null);
    }
}
