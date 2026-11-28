/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;
import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.analysis.solvers.BrentSolver;
import org.apache.commons.math3.util.FastMath;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineInputException;
import jline.io.LineNumericalException;
import jline.lang.processes.Distribution;

import static jline.api.qsys.QsysNumerics.*;

/**
 * Exact analysis of the GI/M/c queue (Takacs 1962; Sztrik 2021, Table 21):
 * renewal arrivals with interarrival LST A*(s), c exponential servers of rate
 * mu, FCFS. omega in (0,1) is the root of omega = A*(c mu (1 - omega)); the
 * number found by an arrival is geometric from c-1 on and given by
 * alternating sums of boundary constants below; the waiting time is a
 * mixture of an atom at zero and Exp(c mu (1 - omega)).
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_gimc.m}.
 */
public final class Qsys_gimc {

    private Qsys_gimc() {}

    /** Interarrival law given as a Distribution (arrival rate 1/E[A]). */
    public static Map<String, Object> qsys_gimc(Distribution LA, double mu, int c) {
        return qsys_gimc(LA, mu, c, null, null, null, null);
    }

    /**
     * Interarrival law given as a Distribution.
     *
     * @param lambda      arrival rate, or null for 1/LA.getMean()
     * @param tPoints     time points of the waiting/sojourn cdfs, or null
     * @param percentiles percentiles in (0, 100) of W and T, or null
     * @param nmax        length of queueLengthDist and arrivalDist, or null
     */
    public static Map<String, Object> qsys_gimc(Distribution LA, double mu, int c, Double lambda,
                                                double[] tPoints, double[] percentiles, Integer nmax) {
        if (LA == null) {
            throw new LineException("the interarrival law must be a Distribution or an LST function handle");
        }
        double lam = lambda != null ? lambda : 1 / LA.getMean();
        return solve(LA::evalLST, mu, c, lam, tPoints, percentiles, nmax);
    }

    /**
     * Interarrival law given by its LST A*(s) = E[exp(-s A)]; the arrival
     * rate lambda = 1/E[A] is then required.
     */
    public static Map<String, Object> qsys_gimc(DoubleUnaryOperator lst, double mu, int c, Double lambda,
                                                double[] tPoints, double[] percentiles, Integer nmax) {
        if (lst == null) {
            throw new LineException("the interarrival law must be a Distribution or an LST function handle");
        }
        if (lambda == null) {
            throw new LineException("with an LST handle the arrival rate must be given with 'lambda'");
        }
        return solve(lst, mu, c, lambda, tPoints, percentiles, nmax);
    }

    private static Map<String, Object> solve(final DoubleUnaryOperator lst, final double mu, final int c,
                                             double lambda, double[] tPoints, double[] percentiles,
                                             Integer nmaxOpt) {
        double[] pct = checkPercentiles(percentiles);
        if (!(mu > 0)) {
            throw new LineException("mu must be a positive scalar");
        }
        if (c < 1) {
            throw new LineException("c must be a positive integer");
        }
        double A = lambda / mu;
        if (A >= c) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: lambda/(c mu) = %g >= 1", A / c));
        }
        final DoubleUnaryOperator g = w -> lst.applyAsDouble(c * mu * (1 - w)) - w;
        double d = 1e-3;
        while (g.applyAsDouble(1 - d) >= 0 && d > 1e-15) {
            d = d / 10;
        }
        if (g.applyAsDouble(1 - d) >= 0) {
            throw new LineNumericalException(ErrorId.numerical("Root"),
                    "could not bracket the root omega in (0,1)");
        }
        double omega = new BrentSolver(1e-16, 1e-16).solve(Integer.MAX_VALUE, g::applyAsDouble, 0, 1 - d);

        // Boundary constants
        double[] gj = new double[c];
        double[] Cj = new double[c];
        double[] terms = new double[c];
        double sumTerms = 0;
        for (int j = 1; j <= c; j++) {
            gj[j - 1] = lst.applyAsDouble(j * mu);
            Cj[j - 1] = (j == 1 ? 1 : Cj[j - 2]) * gj[j - 1] / (1 - gj[j - 1]);
        }
        for (int j = 1; j <= c; j++) {
            terms[j - 1] = nchoosekR(c, j) * ratio(lst, mu, c, j, omega, gj[j - 1])
                    / (Cj[j - 1] * (1 - gj[j - 1]));
            sumTerms += terms[j - 1];
        }
        double D = 1 / (1 / (1 - omega) + sumTerms);
        double[] Un = new double[c];
        for (int nn = 0; nn <= c - 1; nn++) {
            double Cn = nn == 0 ? 1 : Cj[nn - 1];
            double s = 0;
            for (int j = nn; j < c; j++) {
                s += terms[j];
            }
            Un[nn] = D * Cn * s;
        }
        int nmax;
        if (nmaxOpt == null) {
            nmax = c + (int) FastMath.max(1, FastMath.ceil(FastMath.log(1e-14 * (1 - omega))
                    / FastMath.log(FastMath.max(omega, Double.MIN_NORMAL))));
        } else {
            nmax = nmaxOpt;
        }
        nmax = FastMath.max(nmax, c);
        double[] Pi = new double[nmax + 1];
        for (int nn = 0; nn <= nmax; nn++) {
            if (nn >= c - 1) {
                Pi[nn] = D * FastMath.pow(omega, nn - c);
            } else {
                double s = 0;
                for (int ii = nn; ii <= c - 1; ii++) {
                    s += (((ii - nn) % 2 == 0) ? 1 : -1) * nchoosekR(ii, nn) * Un[ii];
                }
                Pi[nn] = s;
            }
        }
        double PiTot = D / omega / (1 - omega);
        for (int nn = 0; nn < c - 1; nn++) {
            PiTot += Pi[nn];
        }
        boolean neg = false;
        for (int nn = 0; nn < FastMath.max(c - 1, 1); nn++) {
            if (Pi[nn] < -1e-10) {
                neg = true;
            }
        }
        if (!(FastMath.abs(PiTot - 1) <= 1e-8) || neg) { // NaN fails too
            throw new LineNumericalException(ErrorId.numerical("Cancellation"), String.format(
                    "the arrival distribution does not normalize (sum = %.12g): the alternating sums "
                            + "lost accuracy at c = %d", PiTot, c));
        }
        for (int nn = 0; nn <= nmax; nn++) {
            Pi[nn] = FastMath.max(Pi[nn], 0);
        }

        // Time-stationary distribution
        double[] Pn = new double[nmax + 1];
        for (int nn = 1; nn <= nmax; nn++) {
            Pn[nn] = A * Pi[nn - 1] / FastMath.min(nn, c);
        }
        double s0 = 0;
        for (int j = 1; j <= c - 1; j++) {
            s0 += Pi[j - 1] * (1.0 / j - 1.0 / c);
        }
        Pn[0] = 1 - A / c - A * s0;

        // Waiting time
        final double PW = D / (1 - omega);
        final double theta = c * mu * (1 - omega);
        double EW = PW / theta;
        double EW2 = 2 * PW / (theta * theta);
        double VW = EW2 - EW * EW;
        // Queue length: P_n = (A/c) D omega^(n-1-c) for n > c
        double tailc = (A / c) * D;
        double EQ = tailc / FastMath.pow(1 - omega, 2);
        double EQ2 = tailc * (1 + omega) / FastMath.pow(1 - omega, 3);
        double m = c + 1;
        double EN2 = 0;
        for (int n = 0; n <= c; n++) {
            EN2 += (double) n * n * Pn[n];
        }
        EN2 += tailc * (m * m / (1 - omega) + 2 * m * omega / FastMath.pow(1 - omega, 2)
                + omega * (1 + omega) / FastMath.pow(1 - omega, 3));
        double EN = EQ + A;

        Map<String, Object> result = new LinkedHashMap<String, Object>();
        result.put("meanQueueLength", EN);
        result.put("varQueueLength", EN2 - EN * EN);
        result.put("meanQueueLengthQ", EQ);
        result.put("varQueueLengthQ", EQ2 - EQ * EQ);
        result.put("meanWaitingTime", EW);
        result.put("varWaitingTime", VW);
        result.put("meanSojournTime", EW + 1 / mu);
        result.put("varSojournTime", VW + 1 / (mu * mu));
        result.put("probWait", PW);
        result.put("condMeanWaitingTime", 1 / theta);
        result.put("throughput", lambda);
        result.put("utilization", A / c);
        result.put("omega", omega);
        result.put("queueLengthDist", row(Pn));
        result.put("arrivalDist", row(Pi));
        DoubleUnaryOperator Tccdf = t -> sojournCcdf(t, PW, theta, mu);
        if (given(tPoints)) {
            double[] wc = new double[tPoints.length];
            double[] tc = new double[tPoints.length];
            for (int i = 0; i < tPoints.length; i++) {
                double t = tPoints[i];
                wc[i] = 1 - (t < 0 ? 1.0 : PW * FastMath.exp(-theta * t));
                tc[i] = 1 - Tccdf.applyAsDouble(t);
            }
            result.put("tPoints", row(tPoints));
            result.put("waitingTimeCdf", row(wc));
            result.put("sojournTimeCdf", row(tc));
        }
        if (given(pct)) {
            double hi = 50 / FastMath.min(mu, theta);
            double[] wp = new double[pct.length];
            double[] tp = new double[pct.length];
            for (int i = 0; i < pct.length; i++) {
                wp[i] = FastMath.max(0, FastMath.log(PW / (1 - pct[i] / 100)) / theta);
                tp[i] = ccdfInverse(Tccdf, 1 - pct[i] / 100, hi);
            }
            result.put("percentiles", row(pct));
            result.put("waitingTimePercentile", row(wp));
            result.put("sojournTimePercentile", row(tp));
        }
        result.put("analyzer", String.format("exact:GI/M/%d", c));
        return result;
    }

    /** P(W + S > t), W = 0 w.p. 1-PW, else Exp(theta); S ~ Exp(mu). */
    /**
     * R_j = (c(1-g_j) - j)/(c(1-omega) - j) of the Takacs boundary constants.
     * With eps = c(1-omega) - j the numerator is eps + c(omega - g_j), and
     * omega = LST(mu(j+eps)), g_j = LST(mu j), so R_j = 1 + c(LST(mu(j+eps)) - LST(mu j))/eps.
     * When c(1-omega) is an integer j both factors vanish together (g_j = omega) and
     * the quotient is 0/0; the singularity is removable, with limit 1 + c mu LST'(mu j).
     * Near it both factors are rounding noise, so for |eps| &lt; 1e-5 the second-order
     * expansion 1 + c mu L' + c mu^2 eps L''/2 is used, with L' from a five-point and
     * L'' from a three-point central difference at step 1e-3 mu j.
     */
    private static double ratio(DoubleUnaryOperator lst, double mu, int c, int j, double omega, double gjj) {
        double eps = c * (1 - omega) - j;
        if (FastMath.abs(eps) >= 1e-5) {
            return (c * (1 - gjj) - j) / eps;
        }
        double s0 = j * mu;
        double h = 1e-3 * s0;
        double l1 = (lst.applyAsDouble(s0 - 2 * h) - 8 * lst.applyAsDouble(s0 - h)
                + 8 * lst.applyAsDouble(s0 + h) - lst.applyAsDouble(s0 + 2 * h)) / (12 * h);
        double l2 = (lst.applyAsDouble(s0 - h) - 2 * gjj + lst.applyAsDouble(s0 + h)) / (h * h);
        return 1 + c * mu * l1 + c * mu * mu * eps * l2 / 2;
    }

    private static double sojournCcdf(double t, double PW, double theta, double mu) {
        if (t < 0) {
            return 1.0;
        }
        if (FastMath.abs(theta - mu) > 1e-12 * mu) {
            double G = PW * mu / (mu - theta);
            return (1 - G) * FastMath.exp(-mu * t) + G * FastMath.exp(-theta * t);
        }
        return (1 + PW * mu * t) * FastMath.exp(-mu * t);
    }
}
