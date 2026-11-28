/**
 * Stochastically stable distribution of a perturbed Markov matrix (Wicks 2009)
 *
 * Off-diagonal transition probabilities P_eps(i,j) ~ C(i,j) eps^R(i,j), rows are sources,
 * a zero entry is R = Inf; the result is lim_{eps->0+} of the stationary vector of P_eps,
 * which must be irreducible for eps > 0. Self-loops do not enter the stationary vector, so
 * the diagonals of C and R are ignored. This is {@link Ctmc_ssd} on P_eps - I.
 * Twin of MATLAB dtmc_ssd.m.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import jline.util.matrix.Matrix;

public final class Dtmc_ssd {
    private Dtmc_ssd() {}

    public static Matrix dtmc_ssd(Matrix C, Matrix R) {
        return Ctmc_ssd.ctmc_ssd(C, R);
    }
}
