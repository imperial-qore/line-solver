/**
 * @file COSIMLA estimate of a stationary expectation of a discrete-time Markov chain
 *
 * @since LINE 3.0
 */
package jline.api.mc;

public final class Dtmc_cosimla {
    private Dtmc_cosimla() {}

    /**
     * Stationary expectation of a discrete-time Markov chain with a large or
     * infinite state space by COSIMLA (COmbined SIMulation and Linear Algebra)
     * with a general finite regeneration set (Glynn and Zheng, WSC 2023).
     * Linear algebra is applied on the finite center set A, and simulated
     * excursions from the boundary of A back to the regeneration set K
     * account for the states outside A. DTMC: the paper's estimator (1) is applied directly.
     * Twin of the MATLAB dtmc_cosimla and of the Python api.mc.dtmc_cosimla;
     * with the same seed the sample paths, and so the results, coincide.
     *
     * @param A       center set, one state per row
     * @param K       0-based row indices of A forming the regeneration set
     * @param trans   one-step transition function returning successors and
     *                their transition probabilities (summing to 1); it must accept any reachable state
     * @param reward  reward function returning one or more rewards per state
     * @param options nsamples, seed, maxsteps, conflevel (null for defaults)
     * @return estimate, confidence interval and diagnostics
     */
    public static Cosimla.Result dtmc_cosimla(double[][] A, int[] K, Cosimla.Transition trans,
                                              Cosimla.Reward reward, Cosimla.Options options) {
        return Cosimla.run(A, K, trans, reward, options, false, "dtmc_cosimla");
    }

    /**
     * {@link #dtmc_cosimla(double[][], int[], Cosimla.Transition, Cosimla.Reward, Cosimla.Options)}
     * with the default options.
     */
    public static Cosimla.Result dtmc_cosimla(double[][] A, int[] K, Cosimla.Transition trans,
                                              Cosimla.Reward reward) {
        return dtmc_cosimla(A, K, trans, reward, null);
    }
}
