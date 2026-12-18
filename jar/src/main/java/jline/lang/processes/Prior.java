/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.processes;

import jline.GlobalConstants;
import jline.util.Pair;
import jline.util.SerializableFunction;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * Prior distribution representing parameter uncertainty over alternative distributions.
 *
 * Prior represents parameter uncertainty by specifying a discrete set of
 * alternative distributions with associated probabilities. When used with
 * setService or setArrival, it causes the UQ solver to expand the
 * model into a family of networks, one for each alternative.
 *
 * This is NOT a mixture distribution - each alternative represents a
 * separate model realization with its associated prior probability.
 *
 * A Prior also has a CONTINUOUS form, {@code new Prior(paramDist, distFactory)}: a
 * density over a scalar parameter theta plus a factory theta -&gt; Distribution.
 * It has no alternatives until {@link #discretize} reduces it, which UQ does.
 *
 * Example usage:
 * <pre>
 * List&lt;Distribution&gt; dists = Arrays.asList(new Exp(1.0), new Exp(2.0), new Erlang(1.5, 2));
 * double[] probs = {0.4, 0.35, 0.25};
 * Prior prior = new Prior(dists, probs);
 * queue.setService(jobclass, prior);
 * </pre>
 */
public class Prior extends Distribution implements Serializable {

    /** Cell array of alternative distributions */
    protected List<Distribution> distributions;

    /** Vector of prior probabilities (must sum to 1) */
    protected double[] probabilities;

    /** Distribution over the scalar parameter (continuous form), else null */
    protected Distribution paramDist;

    /** Factory theta -&gt; Distribution (continuous form), else null */
    protected SerializableFunction<Double, Distribution> distFactory;

    /** Quadrature nodes used when a moment or transform of a continuous prior is asked for */
    private static final int MOMENT_NODES = 11;

    /**
     * Creates a Prior distribution with specified alternatives and probabilities.
     *
     * @param distributions list of alternative Distribution objects
     * @param probabilities array of probabilities (must sum to 1 and be non-negative)
     * @throws RuntimeException if validation fails
     */
    public Prior(List<Distribution> distributions, double[] probabilities) {
        super("Prior", 2, new Pair<Double, Double>(0.0, Double.POSITIVE_INFINITY));

        // Validate distributions
        if (distributions == null || distributions.isEmpty()) {
            line_error(mfilename(new Object(){}), "distributions cannot be null or empty");
        }

        // Validate probabilities
        if (probabilities == null || probabilities.length != distributions.size()) {
            line_error(mfilename(new Object(){}),
                "Number of distributions must match number of probabilities");
        }

        double sum = 0.0;
        for (double p : probabilities) {
            if (p < 0) {
                line_error(mfilename(new Object(){}), "Probabilities must be non-negative");
            }
            sum += p;
        }

        if (Math.abs(sum - 1.0) > GlobalConstants.CoarseTol) {
            line_error(mfilename(new Object(){}),
                String.format("Probabilities must sum to 1 (current sum: %f)", sum));
        }

        this.distributions = new ArrayList<Distribution>(distributions);
        this.probabilities = probabilities.clone();

        this.setParam(1, "distributions", this.distributions);
        this.setParam(2, "probabilities", this.probabilities);
    }

    /**
     * Creates a Prior in its continuous form: a parameter density and the factory it feeds.
     *
     * @param paramDist  distribution of the scalar parameter theta
     * @param distFactory function mapping theta to the Distribution it parameterizes;
     *                    it must be serializable because UQ copies the model
     */
    public Prior(Distribution paramDist, SerializableFunction<Double, Distribution> distFactory) {
        super("Prior", 2, new Pair<Double, Double>(0.0, Double.POSITIVE_INFINITY));
        if (paramDist == null) {
            line_error(mfilename(new Object(){}), "paramDist cannot be null");
        }
        if (distFactory == null) {
            line_error(mfilename(new Object(){}), "distFactory cannot be null");
        }
        this.paramDist = paramDist;
        this.distFactory = distFactory;
        this.distributions = new ArrayList<Distribution>();
        this.probabilities = new double[0];
        this.setParam(1, "paramDist", this.paramDist);
        this.setParam(2, "distFactory", this.distFactory);
    }

    /**
     * Continuous prior for a rate estimated from lifetime data, with an Exp factory.
     *
     * @param k number of observations (positive integer)
     * @param s sum of the observed lifetimes (positive)
     * @return the continuous prior
     */
    public static Prior fromSample(int k, double s) {
        return fromSample(k, s, new SerializableFunction<Double, Distribution>() {
            @Override
            public Distribution apply(Double lambda) {
                return new Exp(lambda);
            }
        });
    }

    /**
     * Continuous prior for a rate estimated from lifetime data.
     *
     * Given k i.i.d. observations of an exponential random variable summing to s,
     * the Jeffreys improper prior f(lambda) = s/lambda yields the posterior density
     * f(lambda|s) = lambda^(k-1) s^k exp(-lambda s) / (k-1)!, an Erlang density with k
     * phases and phase rate s (Trivedi and Bobbio, 2017, Eq. 3.71).
     *
     * @param k          number of observations (positive integer)
     * @param s          sum of the observed lifetimes (positive)
     * @param distFactory factory theta -&gt; Distribution
     * @return the continuous prior
     */
    public static Prior fromSample(int k, double s, SerializableFunction<Double, Distribution> distFactory) {
        if (k < 1) {
            line_error(mfilename(new Object(){}), "k must be a positive integer number of observations");
        }
        if (!(s > 0)) {
            line_error(mfilename(new Object(){}), "s must be a positive sum of observed lifetimes");
        }
        return new Prior(new Erlang(s, k), distFactory);
    }

    /**
     * Numerical inverse CDF by bisection, using only evalCDF.
     *
     * @param dist distribution
     * @param p    probability level in (0,1)
     * @return x with F(x) = p
     */
    public static double quantile(Distribution dist, double p) {
        if (p <= 0 || p >= 1) {
            line_error(mfilename(new Object(){}), "p must lie strictly between 0 and 1");
        }
        double lo = 0;
        double hi = Math.max(dist.getMean(), GlobalConstants.FineTol);
        int maxExpand = 200;
        for (int i = 1; i <= maxExpand; i++) {
            if (dist.evalCDF(hi) >= p) {
                break;
            }
            hi = hi * 2;
            if (i == maxExpand) {
                line_error(mfilename(new Object(){}), "Failed to bracket the requested quantile");
            }
        }
        for (int i = 0; i < 200; i++) {
            double mid = (lo + hi) / 2;
            if (dist.evalCDF(mid) < p) {
                lo = mid;
            } else {
                hi = mid;
            }
            if ((hi - lo) <= GlobalConstants.FineTol * Math.max(1, hi)) {
                break;
            }
        }
        return (lo + hi) / 2;
    }

    /**
     * Returns true if the prior is specified by a parameter density. Note that the
     * base class isContinuous() refers to the support of the distribution itself.
     *
     * @return true for the continuous form
     */
    public boolean isContinuousPrior() {
        return paramDist != null;
    }

    /** @return the parameter law of a continuous prior, null for a discrete one */
    public Distribution getParamDist() {
        return paramDist;
    }

    /** @return the factory of a continuous prior, null for a discrete one */
    public SerializableFunction<Double, Distribution> getDistFactory() {
        return distFactory;
    }

    private void assertDiscrete(String caller) {
        if (isContinuousPrior()) {
            line_error(mfilename(new Object(){}), caller + " applies to a discrete prior only. "
                    + "A continuous prior has no alternatives until discretize() is called.");
        }
    }

    /** The weighted alternatives a moment or transform is taken over: exact for a discrete prior. */
    private Design weighted() {
        if (isContinuousPrior()) {
            return discretize(MOMENT_NODES, "quad", null);
        }
        return new Design(distributions, probabilities);
    }

    /**
     * Convenience constructor for array-based input.
     *
     * @param distributions array of alternative Distribution objects
     * @param probabilities array of probabilities
     */
    public Prior(Distribution[] distributions, double[] probabilities) {
        this(arrayToList(distributions), probabilities);
    }

    private static List<Distribution> arrayToList(Distribution[] arr) {
        List<Distribution> list = new ArrayList<Distribution>();
        for (Distribution d : arr) {
            list.add(d);
        }
        return list;
    }

    /**
     * Returns the number of alternative distributions.
     *
     * @return number of alternatives
     */
    public int getNumAlternatives() {
        assertDiscrete("getNumAlternatives");
        return distributions.size();
    }

    /**
     * Returns the distribution at the specified index.
     *
     * @param idx 0-based index
     * @return the distribution at index idx
     * @throws IndexOutOfBoundsException if idx is out of bounds
     */
    public Distribution getAlternative(int idx) {
        assertDiscrete("getAlternative");
        if (idx < 0 || idx >= distributions.size()) {
            line_error(mfilename(new Object(){}), "Index out of bounds");
        }
        return distributions.get(idx);
    }

    /**
     * Returns the probability of the alternative at the specified index.
     *
     * @param idx 0-based index
     * @return the probability at index idx
     * @throws IndexOutOfBoundsException if idx is out of bounds
     */
    public double getProbability(int idx) {
        assertDiscrete("getProbability");
        if (idx < 0 || idx >= probabilities.length) {
            line_error(mfilename(new Object(){}), "Index out of bounds");
        }
        return probabilities[idx];
    }

    /**
     * Returns the array of all probabilities.
     *
     * @return copy of probability array
     */
    public double[] getProbabilities() {
        assertDiscrete("getProbabilities");
        return probabilities.clone();
    }

    /**
     * Returns the list of all distributions.
     *
     * @return list of distributions (unmodifiable view recommended)
     */
    public List<Distribution> getDistributions() {
        assertDiscrete("getDistributions");
        return new ArrayList<Distribution>(distributions);
    }

    /**
     * Gets the prior-weighted mean (expected mean over alternatives).
     * E[X] = sum_i p_i * E[X_i]
     *
     * @return the weighted mean
     */
    @Override
    public double getMean() {
        Design w = weighted();
        double mean = 0.0;
        for (int i = 0; i < w.dists.size(); i++) {
            mean += w.weights[i] * w.dists.get(i).getMean();
        }
        return mean;
    }

    /**
     * Gets the prior-weighted SCV using law of total variance.
     * Var(X) = E[Var(X|D)] + Var(E[X|D])
     * SCV = Var(X) / E[X]^2
     *
     * @return the weighted SCV
     */
    @Override
    public double getSCV() {
        double E_mean = 0.0;      // E[E[X|D]]
        double E_var = 0.0;       // E[Var(X|D)]
        double E_mean_sq = 0.0;   // E[E[X|D]^2]

        Design w = weighted();
        for (int i = 0; i < w.dists.size(); i++) {
            double m = w.dists.get(i).getMean();
            double v = w.dists.get(i).getSCV() * m * m;  // Var(X|D=i)
            E_mean += w.weights[i] * m;
            E_var += w.weights[i] * v;
            E_mean_sq += w.weights[i] * m * m;
        }

        // Total variance = E[Var(X|D)] + Var(E[X|D])
        // Var(E[X|D]) = E[E[X|D]^2] - E[E[X|D]]^2
        double total_var = E_var + (E_mean_sq - E_mean * E_mean);
        return total_var / (E_mean * E_mean);
    }

    /**
     * Gets the prior-weighted skewness.
     * Uses mixture formula with moment calculations.
     *
     * @return the weighted skewness
     */
    @Override
    public double getSkewness() {
        double mu = getMean();
        double sigma2 = getVar();
        double sigma = Math.sqrt(sigma2);

        if (sigma < GlobalConstants.FineTol) {
            return 0.0;
        }

        // E[(X - mu)^3] via mixture
        double third_central = 0.0;
        Design w = weighted();
        for (int i = 0; i < w.dists.size(); i++) {
            double mi = w.dists.get(i).getMean();
            double vi = w.dists.get(i).getVar();
            double si = Math.sqrt(vi);
            double skewi = w.dists.get(i).getSkewness();

            double delta = mi - mu;
            // Third central moment of Xi around its own mean
            double m3i = skewi * si * si * si;
            // Third central moment of Xi around global mu
            double m3_shifted = m3i + 3 * vi * delta + delta * delta * delta;

            third_central += w.weights[i] * m3_shifted;
        }

        return third_central / (sigma * sigma * sigma);
    }

    /**
     * Generates random samples from the Prior (mixture sampling).
     * Each sample is drawn from one of the alternatives selected
     * according to the prior probabilities.
     *
     * @param n number of samples
     * @param random the random number generator
     * @return array of samples
     */
    @Override
    public double[] sample(int n, Random random) {
        double[] samples = new double[n];

        // A continuous prior is sampled exactly, by drawing the parameter and then
        // the variate: discretizing first would return the law of a quadrature
        // approximation rather than of the prior itself.
        if (isContinuousPrior()) {
            for (int i = 0; i < n; i++) {
                double theta = paramDist.sample(1, random)[0];
                samples[i] = distFactory.apply(theta).sample(1, random)[0];
            }
            return samples;
        }

        // Build cumulative probability array
        double[] cumprob = new double[probabilities.length];
        cumprob[0] = probabilities[0];
        for (int i = 1; i < probabilities.length; i++) {
            cumprob[i] = cumprob[i-1] + probabilities[i];
        }

        for (int i = 0; i < n; i++) {
            // Select alternative based on probabilities
            double r = random.nextDouble();
            int idx = 0;
            for (int j = 0; j < cumprob.length; j++) {
                if (r <= cumprob[j]) {
                    idx = j;
                    break;
                }
            }
            samples[i] = distributions.get(idx).sample(1, random)[0];
        }
        return samples;
    }

    /**
     * Evaluates the mixture CDF at t.
     * F(t) = sum_i p_i * F_i(t)
     *
     * @param t the point at which to evaluate
     * @return the CDF value
     */
    @Override
    public double evalCDF(double t) {
        double cdf = 0.0;
        Design w = weighted();
        for (int i = 0; i < w.dists.size(); i++) {
            cdf += w.weights[i] * w.dists.get(i).evalCDF(t);
        }
        return cdf;
    }

    /**
     * Evaluates the mixture Laplace-Stieltjes transform.
     * L(s) = sum_i p_i * L_i(s)
     *
     * @param s the transform variable
     * @return the LST value
     */
    @Override
    public double evalLST(double s) {
        double lst = 0.0;
        Design w = weighted();
        for (int i = 0; i < w.dists.size(); i++) {
            lst += w.weights[i] * w.dists.get(i).evalLST(s);
        }
        return lst;
    }

    /** A prior reduced to weighted alternatives, i.e. one UQ design. */
    public static final class Design {
        /** The concrete distribution of each design point. */
        public final List<Distribution> dists;
        /** The weight of each design point; sums to 1. */
        public final double[] weights;

        public Design(List<Distribution> dists, double[] weights) {
            this.dists = dists;
            this.weights = weights;
        }
    }

    /**
     * Reduce the prior to n weighted alternatives.
     *
     * <p>The method is honoured, which is what makes SolverUQ's own
     * 'quad'/'mc' methods mean anything:
     *
     * <ul>
     * <li>{@code quad} -- for a discrete prior the alternatives and their
     * probabilities unchanged, and n is ignored: a discrete set is already exact.
     * For a continuous prior, the stratified quantile midpoints of the parameter
     * law, weights 1/n; each node is the conditional median of an equal-mass
     * stratum, so only evalCDF is needed.</li>
     * <li>{@code mc} -- n i.i.d. draws, weights 1/n: of the ALTERNATIVE INDEX
     * against its probabilities for a discrete prior (returning the alternatives
     * unweighted here would silently drop the prior), of the parameter for a
     * continuous one.</li>
     * </ul>
     *
     * <p>Mirrors {@code Prior.discretize} in MATLAB, both branches.
     *
     * @param n      number of alternatives (ignored by 'quad')
     * @param method 'quad' or 'mc'
     * @param random the stream the draws are taken from
     * @return the design points and their weights
     */
    public Design discretize(int n, String method, Random random) {
        if (!"quad".equals(method) && !"mc".equals(method)) {
            throw new RuntimeException("Unknown discretization method: " + method);
        }
        int draws = n > 0 ? n : 11;
        if (isContinuousPrior()) {
            double[] theta = new double[draws];
            for (int i = 0; i < draws; i++) {
                if ("quad".equals(method)) {
                    theta[i] = quantile(paramDist, ((i + 1) - 0.5) / draws);
                } else {
                    theta[i] = paramDist.sample(1, random)[0];
                }
            }
            List<Distribution> cdists = new ArrayList<Distribution>();
            double[] cw = new double[draws];
            for (int i = 0; i < draws; i++) {
                Distribution d = distFactory.apply(theta[i]);
                if (d == null) {
                    line_error(mfilename(new Object(){}), "distFactory must return a Distribution object");
                }
                cdists.add(d);
                cw[i] = 1.0 / draws;
            }
            return new Design(cdists, cw);
        }
        if ("quad".equals(method)) {
            return new Design(new ArrayList<Distribution>(getDistributions()),
                    getProbabilities().clone());
        }
        double[] probs = getProbabilities();
        double[] cumprob = new double[probs.length];
        double acc = 0;
        for (int i = 0; i < probs.length; i++) {
            acc += probs[i];
            cumprob[i] = acc;
        }
        List<Distribution> dists = new ArrayList<Distribution>();
        for (int i = 0; i < draws; i++) {
            double u = random.nextDouble();
            int idx = 0;
            while (idx < cumprob.length - 1 && u > cumprob[idx]) {
                idx++;
            }
            dists.add(getAlternative(idx));
        }
        double[] weights = new double[draws];
        for (int i = 0; i < draws; i++) {
            weights[i] = 1.0 / draws;
        }
        return new Design(dists, weights);
    }

    /**
     * Returns true indicating this is a Prior distribution.
     * Used for detection by UQ solver.
     *
     * @return true
     */
    public boolean isPrior() {
        return true;
    }

    /**
     * Static method to check if a distribution is a Prior.
     *
     * @param dist the distribution to check
     * @return true if dist is a Prior
     */
    public static boolean isPriorDistribution(Distribution dist) {
        return dist instanceof Prior;
    }
}
