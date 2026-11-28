/**
 * DTMC stationary distribution by Grassmann-Taksar-Heyman elimination
 *
 * {@link Ctmc_gth} applied to P - I: the stationary vectors of P and of the generator
 * P - I coincide, and only the off-diagonal entries of P are read. Periodic chains are
 * fine, since GTH never iterates P. Twin of MATLAB dtmc_gth.m.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import jline.util.matrix.Matrix;

public final class Dtmc_gth {
    private Dtmc_gth() {}

    /** Stationary vector; throws when the chain has several closed classes. */
    public static Matrix dtmc_gth(Matrix P) {
        return Ctmc_gth.ctmc_gth(P);
    }

    /** Stationary vector and flag (0 success, 1 several closed classes). */
    public static Ctmc_gth.Result dtmc_gth_flag(Matrix P) {
        return Ctmc_gth.ctmc_gth_flag(P);
    }
}
