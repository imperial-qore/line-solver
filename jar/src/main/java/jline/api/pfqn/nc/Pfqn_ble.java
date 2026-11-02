/**
 * @file Logistic expansion with the eps->0 bias correction (BLE)
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.nc;

import org.apache.commons.math3.special.Gamma;
import org.apache.commons.math3.util.FastMath;

import jline.GlobalConstants;
import jline.io.Ret;
import jline.util.matrix.Matrix;

public final class Pfqn_ble {
    private Pfqn_ble() {}

    /** The eps->0 bias in nats per Laplaced direction. */
    public static final double BLE_CORRECTION = 1.0 - FastMath.log(2 * FastMath.PI) / 2;

    /**
     * Logistic expansion with the eps->0 bias correction (LE+), following pfqn_ble.m:
     * Z=0 adds M*kappa - r(M) and Z>0 adds M*kappa, kappa = 1-log(2*pi)/2 and r the
     * Stirling remainder.
     *
     * Cas17 Theorem 4.1 holds for eps >= eps_N > 0; the K(1+eps*N) self-looping
     * populations are what make the integrand concentrate. Evaluated at eps->0, as
     * pfqn_le does, the curvature at the saddle tends to 1 rather than growing with
     * N, so Laplace's method has no asymptotic regime there and carries an O(1)
     * relative bias of e/sqrt(2*pi) PER LAPLACED DIRECTION. The count is the exponent
     * on sqrt(2*pi) in the branch taken: M-1 with Z=0, where the radial integral is
     * exact as Gamma(N+M), and M with Z>0, where the radius is Laplaced too. Measured
     * over the 1562 models of the Cas17 dataset (Zenodo 546873, sec5.3.1, sigma=100),
     * the Z>0 deficit is M to within 0.01 units. The published expansion is NOT in
     * error and the correction is empirical; see _kb/03-api-layer.md.
     */
    public static Ret.pfqnNc pfqn_ble(Matrix L, Matrix N, Matrix Z) {
        Ret.pfqnNc base = Pfqn_le.pfqn_le(L, N, Z);
        if (L.isEmpty() || N.isEmpty() || N.elementSum() == 0.0
                || L.elementSum() < 1e-4) {
            // Degenerate branch: the delay term is exact, there is no Laplace step to correct.
            return base;
        }
        boolean noDelay = Z.isEmpty() || Z.elementSum() < GlobalConstants.Zero;
        int M = L.getNumRows();
        double lGn;
        if (noDelay) {
            // Z=0 (pfqn_ble.m): M*kappa - r(M), the exact deficit on the balanced model,
            // the M-1 simplex directions plus the Jacobian; the radial integral is exact.
            lGn = base.lG + M * BLE_CORRECTION - stirlingrem(M);
        } else {
            // Z>0: M Laplaced directions, the radial one contributes exactly +r(M).
            lGn = base.lG + M * BLE_CORRECTION;
        }
        return new Ret.pfqnNc(Double.valueOf(FastMath.exp(lGn)), Double.valueOf(lGn));
    }

    /**
     * Stirling remainder r(a)=log(Gamma(a))-((a-1/2)*log(a)-a+log(2*pi)/2), the amount
     * by which Laplace's method underestimates log(Gamma(a)). r(1)=1-log(2*pi)/2.
     */
    private static double stirlingrem(double a) {
        return Gamma.logGamma(a) - ((a - 0.5) * FastMath.log(a) - a + 0.5 * FastMath.log(2 * FastMath.PI));
    }

    public static Ret.pfqnNc pfqn_ble(Matrix L, Matrix N) {
        return pfqn_ble(L, N, new Matrix(1, L.getNumCols()));
    }
}
