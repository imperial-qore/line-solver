/**
 * Cesaro limit matrix J = lim (1/N) sum_{k<N} P^k of any finite DTMC
 *
 * Exists for every finite chain, periodic or reducible, and equals lim P^n whenever that
 * exists. Computed as {@link Ctmc_cesaro} of P - I: the Cesaro limit of P equals the limit
 * of the uniformised process expm((P - I) t), both being the projector onto the null space
 * of I - P along its range (Agaev and Chebotarev 2000, Sec. 8). Twin of MATLAB dtmc_cesaro.m.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import jline.util.matrix.Matrix;

public final class Dtmc_cesaro {
    private Dtmc_cesaro() {}

    public static Matrix dtmc_cesaro(Matrix P) {
        return Ctmc_cesaro.ctmc_cesaro(P);
    }
}
