/**
 * @file M/M/k queueing system analysis
 *
 * Implements exact analytical solutions for M/M/k queues using the Erlang-C formula.
 *
 * @since LINE 3.0
 */
package jline.api.qsys;

import jline.io.Ret;
import java.util.LinkedHashMap;
import java.util.Map;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineInputException;
import java.util.function.DoubleUnaryOperator;

import static jline.api.qsys.QsysNumerics.*;
import org.apache.commons.math3.util.FastMath;

public final class Qsys_mmk {
    private Qsys_mmk() {}

    /**
     * Analyzes an M/M/k queueing system.
     *
     * @param lambda Arrival rate.
     * @param mu     Service rate.
     * @param k      Number of servers.
     * @return qsysReturn containing average waiting time (W) and utilization (rho).
     */
    public static Ret.qsys qsys_mmk(double lambda, double mu, int k) {
        double rho = lambda / mu / k;
        if (rho >= 1.0) { // saturated: no steady state, the mean response time is unbounded
            return new Ret.qsys(Double.POSITIVE_INFINITY, rho);
        }
        double Q = rho / (1 - rho) * ErlangC(rho, k) + k * rho;
        double W = Q / lambda;
        return new Ret.qsys(W, rho);
    }

    /**
     * Full M/M/k measures (the MATLAB third output res of qsys_mmk).
     *
     * @param tPoints     time points of the waiting/sojourn cdfs, or null
     * @param percentiles percentiles of the waiting/sojourn time, or null
     * @param nmax        last level of queueLengthDist, or null (tail below 1e-14)
     * @return the res struct, with the MATLAB field names
     */
    public static Map<String, Object> qsys_mmk(double lambda, final double mu, int k, double[] tPoints,
                                               double[] percentiles, Integer nmax) {
        double rho = lambda / mu / k;
        if (rho >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", rho));
        }
        double A = lambda / mu, a = rho;
        double B = 1;
        for (int j = 1; j <= k; j++) {
            B = A * B / (j + A * B);
        }
        final double C = k * B / (k - A * (1 - B));
        final double theta = k * mu * (1 - a);
        double EQ = C * a / (1 - a);
        double VQ = a * C * (1 + a - a * C) / FastMath.pow(1 - a, 2);
        double EW = C / theta;
        double VW = C * (2 - C) / (theta * theta);
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanQueueLength", EQ + A);
        res.put("varQueueLength", VQ + A * (1 + C));
        res.put("meanQueueLengthQ", EQ);
        res.put("varQueueLengthQ", VQ);
        res.put("meanWaitingTime", EW);
        res.put("varWaitingTime", VW);
        res.put("meanSojournTime", EW + 1 / mu);
        res.put("varSojournTime", VW + 1 / (mu * mu));
        res.put("probWait", C);
        res.put("condMeanWaitingTime", 1 / theta);
        res.put("throughput", lambda);
        res.put("utilization", a);
        int nm = nmax != null ? nmax
                : k + (int) FastMath.max(1, FastMath.ceil(FastMath.log(1e-14 * (1 - a)) / FastMath.log(a)));
        double[] logp = new double[nm + 1];
        for (int n = 0; n <= nm; n++) {
            logp[n] = n * FastMath.log(A) - gammaln(FastMath.min(n, k) + 1) - FastMath.max(n - k, 0) * FastMath.log(k);
        }
        double[] lognorm = new double[k + 1];
        double mx = Double.NEGATIVE_INFINITY;
        for (int n = 0; n <= k; n++) {
            lognorm[n] = n < k ? logp[n] : k * FastMath.log(A) - gammaln(k + 1) - FastMath.log(1 - a);
            mx = FastMath.max(mx, lognorm[n]);
        }
        double se = 0;
        for (double v : lognorm) {
            se += FastMath.exp(v - mx);
        }
        double lz = mx + FastMath.log(se);
        double[] p = new double[nm + 1];
        for (int n = 0; n <= nm; n++) {
            p[n] = FastMath.exp(logp[n] - lz);
        }
        res.put("queueLengthDist", row(p));
        DoubleUnaryOperator Tccdf = t -> {
            if (t < 0) {
                return 1.0;
            } else if (FastMath.abs(theta - mu) > 1e-12 * mu) {
                double G = C * mu / (mu - theta);
                return (1 - G) * FastMath.exp(-mu * t) + G * FastMath.exp(-theta * t);
            }
            return (1 + C * mu * t) * FastMath.exp(-mu * t);
        };
        if (given(tPoints)) {
            int nt = tPoints.length;
            double[] wc = new double[nt], tc = new double[nt];
            for (int i = 0; i < nt; i++) {
                double t = FastMath.max(tPoints[i], 0);
                wc[i] = (tPoints[i] >= 0 ? 1 : 0) * (1 - C * FastMath.exp(-theta * t));
                tc[i] = 1 - Tccdf.applyAsDouble(tPoints[i]);
            }
            res.put("tPoints", row(tPoints));
            res.put("waitingTimeCdf", row(wc));
            res.put("sojournTimeCdf", row(tc));
        }
        if (given(percentiles)) {
            int np = percentiles.length;
            double[] wp = new double[np], tp = new double[np];
            for (int i = 0; i < np; i++) {
                wp[i] = FastMath.max(0, FastMath.log(100 * C / (100 - percentiles[i])) / theta);
                tp[i] = ccdfInverse(Tccdf, 1 - percentiles[i] / 100, 50 / FastMath.min(mu, theta));
            }
            res.put("percentiles", row(percentiles));
            res.put("waitingTimePercentile", row(wp));
            res.put("sojournTimePercentile", row(tp));
        }
        res.put("analyzer", String.format("exact:M/M/%d", k));
        return res;
    }

    /**
     * Calculates the probability that an arriving customer is forced to join the queue
     * (i.e., all servers are occupied) in an M/M/k system.
     *
     * @param nu Utilization.
     * @param C  The number of servers.
     * @return Probability that an arriving customer is forced to join the queue.
     */
    public static double ErlangC(double nu, int C) {
        // The textbook sum of (C nu)^j/j! is not usable: with j! in an int, 13!
        // wrapped NEGATIVE (an M/M/18 at rho = 8/9 reported Q = 23.8323 for
        // 20.2494), and even as doubles (C nu)^C and C! overflow to Inf/Inf = NaN
        // from about C = 150. The Erlang B recursion B_j = A B_{j-1}/(j + A B_{j-1}),
        // A = C nu, never forms either, and C = B/(1 - nu(1-B)).
        double A = C * nu;
        double B = 1.0;
        for (int j = 1; j <= C; j++) {
            B = A * B / (j + A * B);
        }
        return B / (1 - nu * (1 - B));
    }
}
