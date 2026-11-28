/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;
import java.util.function.UnaryOperator;

import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.special.Gamma;

import jline.api.lti.Laplace_invert;
import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;

/**
 * Exact stationary expected tardiness E[(T_i - d_i)^+] and tardiness
 * probability P(T_i &gt; d_i) of each class of a multiclass M/M/c queue with a
 * common exponential service rate, FCFS within a class and static priorities
 * (class 1 highest), under head-of-line ("np") or preemptive-resume ("pr")
 * priority (Hafizoglu, Gel and Keskinocak, INFORMS J. Comput. 25(2), 2013).
 *
 * <p>A class-i order that finds all servers busy waits q+1 busy periods of an
 * M/M/1 queue with the higher-priority rate and service rate c mu (Theorem 2);
 * under preemption the in-service states solve the tridiagonal system of
 * Theorem 4. Mixing over the stationary state seen on arrival gives the
 * response-time transform f(s); tardiness and its probability are the inverses
 * at d of (s E[T] - 1 + f(s))/s^2 and (1 - f(s))/s. Classes with no
 * higher-priority traffic use a closed form.
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mmc_prio_tardiness.m}.
 */
public final class Qsys_mmc_prio_tardiness {

    private Qsys_mmc_prio_tardiness() {}

    /** Per-class results, in the order of the input rates. */
    public static final class Result {
        /** Expected tardiness E[(T_i - d_i)^+]. */
        public final double[] Tard;
        /** Tardiness probability P(T_i &gt; d_i). */
        public final double[] Ptard;
        /** The MATLAB res struct: meanSojournTime, tardiness, probTardy, dueDate, type, method, analyzer. */
        public final Map<String, Object> res;

        public Result(double[] Tard, double[] Ptard, Map<String, Object> res) {
            this.Tard = Tard;
            this.Ptard = Ptard;
            this.res = res;
        }
    }

    public static Result qsys_mmc_prio_tardiness(double[] lambda, double mu, int c, double[] d) {
        return qsys_mmc_prio_tardiness(lambda, mu, c, d, "np", "euler");
    }

    public static Result qsys_mmc_prio_tardiness(double[] lambda, double mu, int c, double d, String type,
                                                 String method) {
        return qsys_mmc_prio_tardiness(lambda, mu, c, new double[]{d}, type, method);
    }

    /**
     * @param lambda per-class arrival rates in priority order (class 1 highest)
     * @param mu     common service rate
     * @param c      number of servers
     * @param d      one due date, or one per class; infinity means none
     * @param type   "np" head-of-line or "pr" preemptive resume
     * @param method Laplace inversion method of {@link Laplace_invert#laplace_invert}
     */
    public static Result qsys_mmc_prio_tardiness(double[] lambda, final double mu, final int c, double[] d,
                                                 String type, String method) {
        final int R = lambda == null ? 0 : lambda.length;
        boolean bad = R == 0 || !(mu > 0);
        for (int i = 0; i < R; i++) {
            if (!(lambda[i] > 0)) {
                bad = true;
            }
        }
        if (bad) {
            throw new LineInputException(ErrorId.input("Argument"), "lambda must be positive and mu a positive scalar");
        }
        if (c < 1) {
            throw new LineInputException(ErrorId.input("Argument"), "c must be a positive integer");
        }
        double[] dv = new double[R];
        if (d == null || (d.length != 1 && d.length != R)) {
            throw new LineInputException(ErrorId.input("Argument"), "d must be a scalar or one due date per class");
        }
        for (int i = 0; i < R; i++) {
            dv[i] = d.length == 1 ? d[0] : d[i];
            if (Double.isNaN(dv[i])) {
                throw new LineInputException(ErrorId.input("Argument"), "d must be a scalar or one due date per class");
            }
        }
        boolean preemptive = isPreemptive(type);
        if (method == null) {
            method = "euler";
        }
        double[] Lam = new double[R];
        double acc = 0;
        for (int i = 0; i < R; i++) {
            acc += lambda[i];
            Lam[i] = acc;
        }
        double A = Lam[R - 1] / mu;
        if (A >= c) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: lambda/(c mu) = %g >= 1", A / c));
        }
        final double PcAll = erlangC(c, A);
        double[] Tard = new double[R], Ptard = new double[R], S = new double[R];
        for (int i = 0; i < R; i++) {
            final double lb = i == 0 ? 0.0 : Lam[i] - lambda[i];
            final double Li = Lam[i];
            UnaryOperator<Complex> F;
            if (preemptive) {
                double a = Li / mu;
                final double rho = Li / (c * mu);
                final double[] pv = new double[c + 1];
                pv[0] = 1;
                for (int v = 1; v <= c; v++) {
                    pv[v] = pv[v - 1] * a / v;
                }
                double Z = pv[c] / (1 - rho);
                for (int v = 0; v < c; v++) {
                    Z += pv[v];
                }
                for (int v = 0; v <= c; v++) {
                    pv[v] /= Z;
                }
                if (lb == 0) {
                    double[] o = expMixTard(mu, c * mu - Li, pv[c] / (1 - rho), dv[i]);
                    S[i] = o[0];
                    Tard[i] = o[1];
                    Ptard[i] = o[2];
                    continue;
                }
                double[] Sv = prMeans(lb, mu, c);
                double s0 = 0;
                for (int v = 0; v < c; v++) {
                    s0 += pv[v] * Sv[v];
                }
                S[i] = s0 + pv[c] / (1 - rho) * Sv[c - 1] + pv[c] / ((c * mu - lb) * (1 - rho) * (1 - rho));
                F = new UnaryOperator<Complex>() {
                    @Override
                    public Complex apply(Complex s) {
                        Complex[] f = prStateLst(s, lb, mu, c);
                        Complex g = busyLst(s, lb, c * mu);
                        Complex out = Complex.ZERO;
                        for (int v = 0; v < c; v++) {
                            out = out.add(f[v].multiply(pv[v]));
                        }
                        return out.add(g.multiply(f[c - 1]).multiply(pv[c])
                                .divide(Complex.ONE.subtract(g.multiply(rho))));
                    }
                };
            } else {
                final double sig = Li / (c * mu);
                if (lb == 0) {
                    double[] o = expMixTard(mu, c * mu - Li, PcAll, dv[i]);
                    S[i] = o[0];
                    Tard[i] = o[1];
                    Ptard[i] = o[2];
                    continue;
                }
                S[i] = 1 / mu + PcAll / ((1 - sig) * (c * mu - lb));
                F = new UnaryOperator<Complex>() {
                    @Override
                    public Complex apply(Complex s) {
                        Complex g = busyLst(s, lb, c * mu);
                        Complex w = g.multiply(PcAll * (1 - sig)).divide(Complex.ONE.subtract(g.multiply(sig)));
                        return w.add(1 - PcAll).multiply(mu).divide(s.add(mu));
                    }
                };
            }
            double[] o = invertTard(F, S[i], dv[i], method);
            Tard[i] = o[0];
            Ptard[i] = o[1];
        }
        String tstr = preemptive ? "pr" : "np";
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanSojournTime", new Matrix(S));
        res.put("tardiness", new Matrix(Tard));
        res.put("probTardy", new Matrix(Ptard));
        res.put("dueDate", new Matrix(dv));
        res.put("type", tstr);
        res.put("method", method);
        res.put("analyzer", String.format("exact:M/M/%d-prio-%s-tardiness", c, tstr));
        return new Result(Tard, Ptard, res);
    }

    static boolean isPreemptive(String type) {
        String t = type == null ? "np" : type.toLowerCase();
        if ("np".equals(t) || "hol".equals(t) || "nonpreemptive".equals(t) || "non-preemptive".equals(t)) {
            return false;
        }
        if ("pr".equals(t) || "prpr".equals(t) || "preemptive".equals(t) || "fcfsprprio".equals(t)) {
            return true;
        }
        throw new LineInputException(ErrorId.input("Argument"),
                "unknown priority type '" + type + "', use 'np' or 'pr'");
    }

    static double erlangC(int c, double A) {
        double B = 1;
        for (int k = 1; k <= c; k++) {
            B = A * B / (k + A * B);
        }
        return c * B / (c - A * (1 - B));
    }

    /** LST of the M/M/1 busy period with rates lb and cmu, conjugate form. */
    static Complex busyLst(Complex s, double lb, double cmu) {
        double a = lb + cmu;
        double b = 2 * Math.sqrt(lb * cmu);
        Complex root = s.add(a - b).sqrt().multiply(s.add(a + b).sqrt());
        return new Complex(2 * cmu).divide(s.add(a).add(root));
    }

    /** z^k for a nonnegative integer k by repeated squaring. */
    static Complex ipow(Complex z, int k) {
        Complex out = Complex.ONE;
        Complex b = z;
        int e = k;
        while (e > 0) {
            if ((e & 1) == 1) {
                out = out.multiply(b);
            }
            b = b.multiply(b);
            e >>= 1;
        }
        return out;
    }

    /** Theorem 4 transforms f_0..f_{c-1}, by the tridiagonal (Thomas) solve. */
    static Complex[] prStateLst(Complex s, double lb, double mu, int c) {
        Complex[] diag = new Complex[c];
        double[] sup = new double[c];
        double[] sub = new double[c];
        for (int v = 0; v < c; v++) {
            diag[v] = s.add(lb + (v + 1) * mu);
            sup[v] = v < c - 1 ? -lb : 0;
            sub[v] = v > 0 ? -v * mu : 0;
        }
        diag[c - 1] = s.add(lb + c * mu).subtract(busyLst(s, lb, c * mu).multiply(lb));
        Complex[] cp = new Complex[c];
        Complex[] dp = new Complex[c];
        cp[0] = new Complex(sup[0]).divide(diag[0]);
        dp[0] = new Complex(mu).divide(diag[0]);
        for (int v = 1; v < c; v++) {
            Complex den = diag[v].subtract(cp[v - 1].multiply(sub[v]));
            cp[v] = new Complex(sup[v]).divide(den);
            dp[v] = new Complex(mu).subtract(dp[v - 1].multiply(sub[v])).divide(den);
        }
        Complex[] f = new Complex[c];
        f[c - 1] = dp[c - 1];
        for (int v = c - 2; v >= 0; v--) {
            f[v] = dp[v].subtract(cp[v].multiply(f[v + 1]));
        }
        return f;
    }

    /** Mean response times S_0..S_{c-1} of the Theorem 4 states. */
    static double[] prMeans(double lb, double mu, int c) {
        double[] diag = new double[c], sup = new double[c], sub = new double[c], rhs = new double[c];
        for (int v = 0; v < c; v++) {
            diag[v] = lb + (v + 1) * mu;
            sup[v] = v < c - 1 ? -lb : 0;
            sub[v] = v > 0 ? -v * mu : 0;
            rhs[v] = 1;
        }
        diag[c - 1] = c * mu;
        rhs[c - 1] = 1 + lb / (c * mu - lb);
        double[] cp = new double[c], dp = new double[c];
        cp[0] = sup[0] / diag[0];
        dp[0] = rhs[0] / diag[0];
        for (int v = 1; v < c; v++) {
            double den = diag[v] - cp[v - 1] * sub[v];
            cp[v] = sup[v] / den;
            dp[v] = (rhs[v] - dp[v - 1] * sub[v]) / den;
        }
        double[] x = new double[c];
        x[c - 1] = dp[c - 1];
        for (int v = c - 2; v >= 0; v--) {
            x[v] = dp[v] - cp[v] * x[v + 1];
        }
        return x;
    }

    /** {S, Tard, P} of T = X + B Y, X ~ Exp(mu), Y ~ Exp(theta), B ~ Bernoulli(Pc). */
    static double[] expMixTard(double mu, double theta, double Pc, double d) {
        double S = 1 / mu + Pc / theta;
        if (d <= 0) {
            return new double[]{S, S - d, 1};
        }
        if (Double.isInfinite(d)) {
            return new double[]{S, 0, 0};
        }
        double delta = theta - mu;
        double E1 = delta == 0 ? d : -Math.expm1(-delta * d) / delta;
        double emd = Math.exp(-mu * d);
        double T = (1 - Pc) * emd / mu + Pc * (emd / mu + emd * (1 + mu * E1) / theta);
        double P = (1 - Pc) * emd + Pc * emd * (1 + mu * E1);
        return new double[]{S, T, P};
    }

    /** {Tard, P} by inverting (s S - 1 + F)/s^2 and (1 - F)/s at d. */
    static double[] invertTard(final UnaryOperator<Complex> F, final double S, double d, String method) {
        if (d <= 0) {
            return new double[]{S - d, 1};
        }
        if (Double.isInfinite(d)) {
            return new double[]{0, 0};
        }
        UnaryOperator<Complex> Ft = new UnaryOperator<Complex>() {
            @Override
            public Complex apply(Complex s) {
                return s.multiply(S).subtract(1).add(F.apply(s)).divide(s.multiply(s));
            }
        };
        UnaryOperator<Complex> Fp = new UnaryOperator<Complex>() {
            @Override
            public Complex apply(Complex s) {
                return Complex.ONE.subtract(F.apply(s)).divide(s);
            }
        };
        double T = Laplace_invert.laplace_invert(Ft, d, method, 0);
        double P = Laplace_invert.laplace_invert(Fp, d, method, 0);
        return new double[]{Math.min(Math.max(T, 0), S), Math.min(Math.max(P, 0), 1)};
    }

    /** {Tard, P} of T = Exp(mu) + Erlang(K, theta) by nonnegative Poisson series. */
    static double[] hypoTard(int K, double mu, double theta, double d, double S) {
        if (d <= 0) {
            return new double[]{S - d, 1};
        }
        if (Double.isInfinite(d)) {
            return new double[]{0, 0};
        }
        double w = 1 - mu / theta;
        int M = w <= 0 ? 0 : (int) Math.ceil(Math.log(1e-18) / Math.log(w));
        double y = theta * d;
        int J = K + M + 2;
        double[] p = new double[J];
        double[] Qc = new double[J + 1];
        for (int j = 0; j < J; j++) {
            p[j] = Math.exp(-y + j * Math.log(y) - Gamma.logGamma(j + 1.0));
            Qc[j + 1] = Qc[j] + p[j];
        }
        double P = Qc[K];
        double T = 0;
        for (int j = 0; j < K; j++) {
            T += (K - j) * p[j];
        }
        double wm = 1;
        for (int m = 0; m <= M; m++) {
            P += wm * p[K + m];
            T += wm * Qc[K + m + 1];
            wm *= w;
        }
        T /= theta;
        return new double[]{Math.min(Math.max(T, 0), S), Math.min(Math.max(P, 0), 1)};
    }
}
