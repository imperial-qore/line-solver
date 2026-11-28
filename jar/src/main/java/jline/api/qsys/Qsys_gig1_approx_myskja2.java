package jline.api.qsys;

import java.util.HashMap;

import jline.io.Ret;

public final class Qsys_gig1_approx_myskja2 {
    private Qsys_gig1_approx_myskja2() {}

    /**
     * G/G/1 queue approximation using Myskja's enhanced third-moment method,
     * returning the mean response time (time in system). For ca=1 the
     * interpolation parameter theta is a 0/0 form, so the exact M/G/1 result
     * is returned instead (also the interpolation anchor of the method).
     *
     * @param lambda arrival rate
     * @param mu service rate
     * @param ca coefficient of variation of inter-arrival time
     * @param cs coefficient of variation of service time
     * @param q0 lowest value of the relative third moment for a given mean and SCV
     * @param qa third relative moment E[X^3]/6/E[X]^3, X=inter-arrival time r.v.
     * @return HashMap containing W (mean response time) and rhohat
     */
    public static HashMap<String, Object> qsys_gig1_approx_myskja2(double lambda, double mu,
                                                                   double ca, double cs,
                                                                   double q0, double qa) {
        HashMap<String, Object> result = new HashMap<String, Object>();

        if (Math.abs(ca * ca - 1.0) < 1e-8) {
            // M/G/1 case: exact (also the interpolation anchor of the method)
            Qsys_mg1.qsys_mg1(lambda, mu, cs);
            double W = Ret.qsys.W;
            result.put("W", W);
            result.put("rhohat", Ret.qsys.rho);
            return result;
        }

        double ra = (1.0 + ca * ca) / 2.0;
        double rs = (1.0 + cs * cs) / 2.0;
        double rho = lambda / mu;
        if (rho >= 1.0) { // saturated: no steady state, the mean response time is unbounded
            result.put("W", Double.POSITIVE_INFINITY);
            result.put("rhohat", 1.0);
            return result;
        }

        double theta = (rho * (qa - ra) - (qa - ra * ra)) / (2.0 * rho * (ra - 1.0));
        double d = (1.0 + 1.0 / ra) * (1.0 - rs) * (1.0 - Math.pow(q0 / qa, 3.0)) * (1.0 - Math.pow(rho, 3.0));
        double D = Math.pow(rs - theta, 2.0) + (2.0 * rs - 1.0 + d) * (ra - 1.0);
        D = Math.max(D, 0.0); // guard small negative values due to round-off

        double Wq = (rho / (1.0 - rho)) / mu * (rs + (1.0 / rho) * (Math.sqrt(D) - (rs - theta)));
        double W = Wq + 1.0 / mu;
        double rhohat = W * lambda / (1.0 + W * lambda);

        result.put("W", W);
        result.put("rhohat", rhohat);

        return result;
    }
}
