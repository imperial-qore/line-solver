/**
 * @file McKenna-Mitra (MMINT2) two-station integral via Simpson's rule
 *
 * Implements numerical integration for computing normalizing constants in multi-class
 * repairman models using Simpson's rule integration.
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.nc;

import jline.io.Ret;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.analysis.integration.BaseAbstractUnivariateIntegrator;
import org.apache.commons.math3.analysis.integration.SimpsonIntegrator;
import org.apache.commons.math3.util.FastMath;

public final class Pfqn_mmint2 {
    private Pfqn_mmint2() {}

    public static Ret.pfqnNc pfqn_mmint2(final Matrix L, final Matrix N, final Matrix Z) {
        int nnzCount = 0;
        for (int j = 0; j < N.length(); j++) {
            if (N.get(j) > 0) nnzCount++;
        }
        final double[] Lr = new double[nnzCount];
        final double[] Nr = new double[nnzCount];
        final double[] Zr = new double[nnzCount];
        int k = 0;
        for (int j = 0; j < N.length(); j++) {
            if (N.get(j) > 0) {
                Lr[k] = L.get(j);
                Nr[k] = N.get(j);
                Zr[k] = Z.get(j);
                k++;
            }
        }
        int order = 12;

        // Integrate over [0, inf). The integrand exp(g(u)), with
        // g(u) = -u + sum_r N_r log(Z_r + L_r u), is log-concave, so it is
        // unimodal and its mass sits around the mode u*, which grows with
        // sum(N). A fixed cutoff (the old 1-1e-12 quantile of the unit
        // exponential, u = 27.6) drops that mass at large populations. The
        // cutoff is placed where g has fallen K below its peak: by concavity
        // the dropped tail is then at most exp(-K)/(1-exp(-K)) of the
        // integral, and K = order*log(10)+log(2) keeps it below 10^-order.
        // The integrand is scaled by exp(-g(u*)) to avoid overflow.
        double Ntot = 0.0;
        for (double v : Nr) Ntot += v;
        double ustar;
        if (nnzCount == 0 || mmDg(Lr, Nr, Zr, 0.0) <= 0) {
            ustar = 0.0;
        } else {
            double a = 0.0, b = Ntot;
            for (int it = 0; it < 200; it++) {
                double c = 0.5 * (a + b);
                if (mmDg(Lr, Nr, Zr, c) > 0) a = c; else b = c;
                if (b - a <= 1e-14 * FastMath.max(1.0, b)) break;
            }
            ustar = 0.5 * (a + b);
        }
        final double gstar = mmG(Lr, Nr, Zr, ustar);
        double K = order * FastMath.log(10.0) + FastMath.log(2.0);
        double width = FastMath.max(ustar, 1.0);
        while (mmG(Lr, Nr, Zr, ustar + width) > gstar - K) {
            width *= 2.0;
        }
        double a = ustar, b = ustar + width;
        for (int it = 0; it < 200; it++) {
            double c = 0.5 * (a + b);
            if (mmG(Lr, Nr, Zr, c) > gstar - K) a = c; else b = c;
            if (b - a <= 1e-12 * FastMath.max(1.0, b)) break;
        }
        double uhi = b;

        UnivariateFunction func = new UnivariateFunction() {
            @Override
            public double value(double u) {
                return FastMath.exp(mmG(Lr, Nr, Zr, u) - gstar);
            }
        };

        BaseAbstractUnivariateIntegrator integrator = new SimpsonIntegrator(1e-12, FastMath.pow(10.0, -(double) order), 3, 64);

        double integralValue;
        try {
            integralValue = integrator.integrate(Integer.MAX_VALUE, func, 0.0, uhi);
        } catch (Exception e) {
            throw new RuntimeException("Integration failed", e);
        }

        Matrix Nmat = new Matrix(N);
        double lG = gstar + FastMath.log(integralValue) - Nmat.factln().elementSum();
        double G = FastMath.exp(lG);

        return new Ret.pfqnNc(G, lG);
    }

    /** g(u) = -u + sum_r N_r log(Z_r + L_r u), the log of the scaled integrand. */
    private static double mmG(double[] Lr, double[] Nr, double[] Zr, double u) {
        double g = -u;
        for (int r = 0; r < Nr.length; r++) {
            g += Nr[r] * FastMath.log(Zr[r] + Lr[r] * u);
        }
        return g;
    }

    /** g'(u), decreasing in u. */
    private static double mmDg(double[] Lr, double[] Nr, double[] Zr, double u) {
        double d = -1.0;
        for (int r = 0; r < Nr.length; r++) {
            d += Nr[r] * Lr[r] / (Zr[r] + Lr[r] * u);
        }
        return d;
    }
}
