/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.infer;

import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.lang.processes.Gamma;
import jline.lang.processes.Lognormal;
import jline.lang.processes.Weibull;
import org.apache.commons.math3.special.Erf;

/**
 * The parametric families {@link InferSmp} fits, in one place so that the estimator, the hazard conversions and the
 * Environment builder read one parameterization. Every family is fitted in UNCONSTRAINED coordinates theta:
 * <ul>
 * <li>"exp": theta = log(rate), Exp(rate)</li>
 * <li>"weibull": theta = [log(shape), log(scale)], Weibull(shape, scale)</li>
 * <li>"gamma": theta = [log(shape), log(scale)], Gamma(shape, scale)</li>
 * <li>"lognormal": theta = [mu, log(sigma)], Lognormal(mu, sigma)</li>
 * </ul>
 * Port of MATLAB infer_smp_family.m.
 */
public final class InferSmpFamily {

    private InferSmpFamily() {
    }

    /** Number of parameters of the family; refuses an unknown name. */
    public static int npar(String family) {
        switch (family) {
            case "exp":
                return 1;
            case "weibull":
            case "gamma":
            case "lognormal":
                return 2;
            default:
                throw new IllegalArgumentException(String.format(
                        "Unknown family '%s': use 'exp', 'weibull', 'gamma' or 'lognormal'.", family));
        }
    }

    /**
     * Log density (row 0) and log survival (row 1) at the instants t under the proportional-hazards factor exp(eta)
     * (eta null for the baseline, else one per instant): H(t) = H0(t) exp(eta), log h = log h0 + eta,
     * log f = log h - H. The survival of "gamma" and "lognormal" is floored at 1e-300 before the log, so a censored
     * time far in the tail costs a large finite penalty.
     */
    public static double[][] logfs(String family, double[] th, double[] t, double[] eta) {
        int n = t.length;
        double[] logf = new double[n];
        double[] logS = new double[n];
        for (int k = 0; k < n; k++) {
            double logh0;
            double H0;
            switch (family) {
                case "exp": {
                    double lam = Math.exp(th[0]);
                    logh0 = Math.log(lam);
                    H0 = lam * t[k];
                    break;
                }
                case "weibull": {
                    double a = Math.exp(th[0]);
                    double s = Math.exp(th[1]);
                    H0 = Math.pow(t[k] / s, a);
                    logh0 = Math.log(a) - Math.log(s) + (a - 1) * (Math.log(t[k]) - Math.log(s));
                    break;
                }
                case "gamma": {
                    double a = Math.exp(th[0]);
                    double b = Math.exp(th[1]);
                    double lf0 = (a - 1) * Math.log(t[k]) - t[k] / b - org.apache.commons.math3.special.Gamma.logGamma(a)
                            - a * Math.log(b);
                    double lS0 = Math.log(Math.max(org.apache.commons.math3.special.Gamma.regularizedGammaQ(a, t[k] / b),
                            1e-300));
                    H0 = -lS0;
                    logh0 = lf0 - lS0;
                    break;
                }
                case "lognormal": {
                    double mu = th[0];
                    double sg = Math.exp(th[1]);
                    double z = (Math.log(t[k]) - mu) / sg;
                    double lf0 = -Math.log(t[k]) - Math.log(sg) - 0.5 * Math.log(2 * Math.PI) - z * z / 2;
                    double lS0 = Math.log(Math.max(0.5 * Erf.erfc(z / Math.sqrt(2)), 1e-300));
                    H0 = -lS0;
                    logh0 = lf0 - lS0;
                    break;
                }
                default:
                    throw new IllegalArgumentException("Unknown family '" + family + "'.");
            }
            double ek = (eta == null) ? 0 : eta[k];
            double H = H0 * Math.exp(ek);
            logS[k] = -H;
            logf[k] = logh0 + ek - H;
        }
        return new double[][]{logf, logS};
    }

    /** Natural parameters: rate | shape, scale | mu, sigma. */
    public static double[] natural(String family, double[] th) {
        switch (family) {
            case "exp":
                return new double[]{Math.exp(th[0])};
            case "weibull":
            case "gamma":
                return new double[]{Math.exp(th[0]), Math.exp(th[1])};
            case "lognormal":
                return new double[]{th[0], Math.exp(th[1])};
            default:
                throw new IllegalArgumentException("Unknown family '" + family + "'.");
        }
    }

    /** Starting point from the event times tev and the total exposure texp. */
    public static double[] theta0(String family, double[] tev, double texp) {
        int d = tev.length;
        switch (family) {
            case "exp":
                return new double[]{Math.log(d / texp)};
            case "weibull":
            case "gamma":
                return new double[]{0, Math.log(texp / d)};
            case "lognormal": {
                double m = 0;
                for (double v : tev) {
                    m += Math.log(v);
                }
                m /= d;
                double sg = 1;
                if (d >= 2) {
                    double ss = 0;
                    for (double v : tev) {
                        ss += (Math.log(v) - m) * (Math.log(v) - m);
                    }
                    double sd = Math.sqrt(ss / (d - 1));
                    if (sd > 0) {
                        sg = sd;
                    }
                }
                return new double[]{m, Math.log(sg)};
            }
            default:
                throw new IllegalArgumentException("Unknown family '" + family + "'.");
        }
    }

    /**
     * The LINE distribution of the law with hazard h0(t) exp(eta). Only "exp" and "weibull" are closed under a
     * proportional-hazards factor; the other two are refused for eta != 0.
     */
    public static Distribution dist(String family, double[] th, double eta) {
        double[] p = natural(family, th);
        switch (family) {
            case "exp":
                return new Exp(p[0] * Math.exp(eta));
            case "weibull":
                return new Weibull(p[0], p[1] * Math.exp(-eta / p[0]));
            default:
                if (eta != 0) {
                    throw new IllegalArgumentException(String.format("A '%s' law scaled by a proportional-hazards "
                            + "factor is not a '%s' law, so it has no LINE distribution: build the environment at the "
                            + "baseline (z = 0), or fit 'exp' or 'weibull'.", family, family));
                }
                if ("gamma".equals(family)) {
                    return new Gamma(p[0], p[1]);
                }
                return new Lognormal(p[0], p[1]);
        }
    }
}
