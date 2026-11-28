/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.TreeSet;

/**
 * Per-class mean response time of an M/G/1 queue under FB ("fb"), PSJF
 * ("psjf") or SRPT ("srpt") for general job sizes. Port of MATLAB
 * {@code private/qsys_mg1_sizequad.m}; the C++ twin is {@code qsys_sizequad.h}
 * and the native Python one {@code scheduling._sizequad}.
 *
 * <p>Each class size law is the two-moment fit used by qsys_mg1_srpt
 * (exponential, balanced-means H2, Tijms Erlang mixture) plus a point mass for
 * cs = 0. With that law fixed the result is exact: the inner truncated moments
 * are closed forms in the regularized incomplete gamma function, and the outer
 * integral against each class density is a composite 20-point Gauss-Legendre
 * rule on panels no wider than the smallest standard deviation of the
 * components active there.
 *
 * <pre>
 *   FB:   E[T(x)] = lambda E[min(S,x)^2]/(2(1-rho_x)^2) + x/(1-rho_x)
 *   PSJF: E[T(x)] = x/(1-rho-(x)) + lambda E[S^2;S&lt;=x]/(2(1-rho-(x))(1-rho+(x)))
 *   SRPT: E[T(x)] = lambda E[min(S,x)^2]/(2(1-rho-(x))(1-rho+(x))) + int_0^x dt/(1-rho-(t))
 *   SJF:  Wq(x)   = lambda E[S^2]/(2(1-rho-(x))(1-rho+(x)))   ("sjf"; "sjfx" gives x Wq(x))
 * </pre>
 *
 * <p>For SJF an atom of the size law is a non-preemptive priority class served
 * FCFS (Cobham); elsewhere it is Phipps' (1-rho(x))^2 form.
 *
 * <p>The SRPT residence integral is a 20-point Gauss-Legendre rule on panels
 * with breakpoints at every atom and Erlang window edge, no wider than the
 * smallest active standard deviation ({@link ResGrid}).
 */
final class QsysSizeQuad {

    private QsysSizeQuad() {}

    private static final double[] GLX = {0.07652652113349734, 0.22778585114164507, 0.37370608871541955,
            0.5108670019508271, 0.636053680726515, 0.7463319064601508,
            0.8391169718222188, 0.912234428251326, 0.9639719272779138, 0.993128599185095};
    private static final double[] GLW = {0.15275338713072628, 0.14917298647260424, 0.1420961093183824,
            0.1316886384491769, 0.1181945319615186, 0.1019301198172407,
            0.08327674157670471, 0.06267204833410879, 0.040601429800386446, 0.017614007139150893};

    /** rows {w, n, a}: Erlang(n, rate a) with weight w, or n = 0 for a point mass at a. */
    static List<double[]> sizefit(double mu, double cs) {
        List<double[]> F = new ArrayList<double[]>();
        double c2 = cs * cs;
        double m = 1.0 / mu;
        if (cs == 0.0) {
            F.add(new double[]{1.0, 0.0, m});
        } else if (Math.abs(c2 - 1.0) < 1e-9) {
            F.add(new double[]{1.0, 1.0, mu});
        } else if (c2 > 1.0) {
            double p = 0.5 * (1.0 + Math.sqrt((c2 - 1.0) / (c2 + 1.0)));
            F.add(new double[]{p, 1.0, 2.0 * p * mu});
            F.add(new double[]{1.0 - p, 1.0, 2.0 * (1.0 - p) * mu});
        } else {
            int k = (int) Math.ceil(1.0 / c2);
            double p = (1.0 / (1.0 + c2)) * (k * c2 - Math.sqrt(k * (1.0 + c2) - (double) k * k * c2));
            double a = (k - p) / m;
            if (p > 0) {
                F.add(new double[]{p, k - 1, a});
                F.add(new double[]{1.0 - p, k, a});
            } else {
                F.add(new double[]{1.0, k, a});
            }
        }
        return F;
    }

    private static final int FB = 0, PSJF = 1, SRPT = 2, SJF = 3, SJFX = 4;

    private static double response(int mode, List<double[]> comps, double x, ResGrid grid) {
        double I0 = 0, I1 = 0, M1m = 0, M1p = 0, M2p = 0, Tl = 0;
        double W0 = 0; // lambda E[S^2]/2, the mean residual work (SJF)
        for (double[] c : comps) {
            double lw = c[0], n = c[1], a = c[2];
            if (n == 0.0) {
                double t = Math.min(x, a);
                I0 += lw * t;
                I1 += lw * t * t / 2.0;
                if (a < x) M1m += lw * a;
                if (a <= x) {
                    M1p += lw * a;
                    M2p += lw * a * a;
                }
                if (a > x) Tl += lw;
                W0 += lw * a * a / 2.0;
            } else {
                double z = a * x;
                double Q = QsysNumerics.gammaincUpper(z, n);
                double p1 = QsysNumerics.gammaincLower(z, n + 1);
                double p2 = QsysNumerics.gammaincLower(z, n + 2);
                I0 += lw * (x * Q + n / a * p1);
                I1 += lw * (x * x / 2.0 * Q + n * (n + 1) / (2.0 * a * a) * p2);
                M1m += lw * n / a * p1;
                M1p += lw * n / a * p1;
                M2p += lw * n * (n + 1) / (a * a) * p2;
                Tl += lw * Q;
                W0 += lw * n * (n + 1) / (2.0 * a * a);
            }
        }
        if (mode == FB) {
            return I1 / ((1.0 - I0) * (1.0 - I0)) + x / (1.0 - I0);
        }
        if (mode == SJF) {
            return W0 / ((1.0 - M1m) * (1.0 - M1p));
        }
        if (mode == SJFX) {
            return x * W0 / ((1.0 - M1m) * (1.0 - M1p));
        }
        if (mode == SRPT) {
            return (M2p + x * x * Tl) / (2.0 * (1.0 - M1m) * (1.0 - M1p)) + grid.residence(comps, x);
        }
        return x / (1.0 - M1m) + M2p / (2.0 * (1.0 - M1m) * (1.0 - M1p));
    }

    /** {lo, hi, sd} */
    private static double[] window(double n, double a) {
        double sd = Math.sqrt(n) / a;
        double mn = n / a;
        return new double[]{Math.max(0.0, mn - 15.0 * sd), mn + 15.0 * sd + 40.0 / a, sd};
    }

    /** rho-(t) = lambda E[S; S &lt; t] for the lambda-weighted components. */
    private static double rhoMinus(List<double[]> comps, double t) {
        double r = 0.0;
        for (double[] c : comps) {
            double lw = c[0], n = c[1], a = c[2];
            if (n == 0.0) {
                if (a < t) r += lw * a;
            } else {
                r += lw * n / a * QsysNumerics.gammaincLower(a * t, n + 1);
            }
        }
        return r;
    }

    /** int_u^v dt/(1-rho-(t)), 20-point Gauss-Legendre. */
    private static double glSum(List<double[]> comps, double u, double v) {
        double hw = (v - u) / 2.0, ctr = (u + v) / 2.0, I = 0.0;
        for (int g = 0; g < GLX.length; g++) {
            I += GLW[g] * hw / (1.0 - rhoMinus(comps, ctr - hw * GLX[g]));
            I += GLW[g] * hw / (1.0 - rhoMinus(comps, ctr + hw * GLX[g]));
        }
        return I;
    }

    /**
     * Panel edges P and R(P) = int_0^P dt/(1-rho-(t)) for the SRPT residence
     * integral: breakpoints at every atom and Erlang window edge, panels no
     * wider than the smallest standard deviation of the Erlang components
     * active there (one panel where none is, rho- being constant between atoms).
     */
    private static final class ResGrid {
        final double[] P;
        final double[] C;

        ResGrid(List<double[]> comps) {
            TreeSet<Double> bpSet = new TreeSet<Double>();
            bpSet.add(0.0);
            List<double[]> erl = new ArrayList<double[]>();
            for (double[] c : comps) {
                if (c[1] == 0.0) {
                    bpSet.add(c[2]);
                } else {
                    double[] w = window(c[1], c[2]);
                    erl.add(w);
                    bpSet.add(w[0]);
                    bpSet.add(w[1]);
                }
            }
            Double[] bp = bpSet.toArray(new Double[0]);
            List<Double> edges = new ArrayList<Double>();
            edges.add(bp[0]);
            for (int s = 0; s + 1 < bp.length; s++) {
                double u = bp[s], v = bp[s + 1];
                double sc = Double.POSITIVE_INFINITY;
                for (double[] e : erl) {
                    if (e[0] < v && e[1] > u) sc = Math.min(sc, e[2]);
                }
                int npan = Double.isInfinite(sc) ? 1 : Math.max(1, (int) Math.ceil((v - u) / sc));
                for (int p = 1; p <= npan; p++) {
                    edges.add(u + (v - u) * p / npan);
                }
            }
            P = new double[edges.size()];
            for (int i = 0; i < P.length; i++) P[i] = edges.get(i);
            C = new double[P.length];
            for (int i = 1; i < P.length; i++) C[i] = C[i - 1] + glSum(comps, P[i - 1], P[i]);
        }

        /** R(x): cumulative value at the start of the panel holding x plus a rule up to x. */
        double residence(List<double[]> comps, double x) {
            if (!(x > 0.0)) return 0.0;
            int i = 0;
            while (i + 2 < P.length && P[i + 1] < x) i++;
            return C[i] + glSum(comps, P[i], x);
        }
    }

    private static double outer(int mode, List<double[]> comps, double n, double a, ResGrid grid) {
        double[] win = window(n, a);
        double lo = win[0], hi = win[1];
        TreeSet<Double> bpSet = new TreeSet<Double>();
        bpSet.add(lo);
        bpSet.add(hi);
        List<double[]> erl = new ArrayList<double[]>();
        for (double[] c : comps) {
            double nc = c[1], ac = c[2];
            if (nc == 0.0) {
                if (ac > lo && ac < hi) bpSet.add(ac);
            } else {
                double[] w = window(nc, ac);
                erl.add(w);
                if (w[0] > lo && w[0] < hi) bpSet.add(w[0]);
                if (w[1] > lo && w[1] < hi) bpSet.add(w[1]);
            }
        }
        Double[] bp = bpSet.toArray(new Double[0]);
        double lg = QsysNumerics.gammaln(n);
        double W = 0.0;
        for (int s = 0; s + 1 < bp.length; s++) {
            double u = bp[s], v = bp[s + 1];
            double sc = Double.POSITIVE_INFINITY;
            for (double[] e : erl) {
                if (e[0] < v && e[1] > u) sc = Math.min(sc, e[2]);
            }
            int npan = Math.max(1, (int) Math.ceil((v - u) / sc));
            double h = (v - u) / npan;
            double hw = h / 2.0;
            for (int p = 0; p < npan; p++) {
                double ctr = u + (p + 0.5) * h;
                for (int g = 0; g < GLX.length; g++) {
                    for (int sgn = -1; sgn <= 1; sgn += 2) {
                        double xs = ctr + sgn * hw * GLX[g];
                        double f = a * Math.exp((n - 1) * Math.log(a * xs) - a * xs - lg);
                        W += GLW[g] * hw * response(mode, comps, xs, grid) * f;
                    }
                }
            }
        }
        return W;
    }

    /**
     * @param mode "fb", "psjf", "srpt", "sjf" (waiting time) or "sjfx" (x times it)
     */
    static double[] solve(double[] lambda, double[] mu, double[] cs, String mode) {
        int m;
        if ("fb".equals(mode)) m = FB;
        else if ("psjf".equals(mode)) m = PSJF;
        else if ("srpt".equals(mode)) m = SRPT;
        else if ("sjf".equals(mode)) m = SJF;
        else if ("sjfx".equals(mode)) m = SJFX;
        else throw new IllegalArgumentException("unknown sizequad mode " + mode);
        int K = lambda.length;
        List<List<double[]>> fits = new ArrayList<List<double[]>>();
        List<double[]> comps = new ArrayList<double[]>();
        for (int i = 0; i < K; i++) {
            List<double[]> Fi = sizefit(mu[i], cs[i]);
            fits.add(Fi);
            for (double[] r : Fi) {
                comps.add(new double[]{lambda[i] * r[0], r[1], r[2]});
            }
        }
        ResGrid grid = (m == SRPT) ? new ResGrid(comps) : null;
        double[] W = new double[K];
        Arrays.fill(W, 0.0);
        for (int i = 0; i < K; i++) {
            for (double[] r : fits.get(i)) {
                double Wc = (r[1] == 0.0) ? response(m, comps, r[2], grid) : outer(m, comps, r[1], r[2], grid);
                W[i] += r[0] * Wc;
            }
        }
        return W;
    }
}
