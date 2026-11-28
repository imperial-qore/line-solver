package jline.api.qsys;

import jline.io.Ret;
import java.util.LinkedHashMap;
import java.util.Map;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineInputException;
import org.apache.commons.math3.util.FastMath;

import static jline.api.qsys.QsysNumerics.*;

/**
 * M/M/1 queueing system analysis.
 *
 * <p>Implements exact analytical solutions for the M/M/1 queue (Poisson arrivals, exponential
 * service times, single server). This fundamental queueing model provides closed-form
 * expressions for key performance metrics used in capacity planning and system design.
 *
 * @since LINE 3.0
 */
public final class Qsys_mm1 {
    private Qsys_mm1() {}

    /**
     * Analyzes an M/M/1 queueing system.
     *
     * @param lambda Arrival rate.
     * @param mu     Service rate.
     * @return qsysReturn containing average waiting time (W) and utilization (rho).
     */
    public static Ret.qsys qsys_mm1(double lambda, double mu) {
        double rho = lambda / mu;
        if (rho >= 1.0) { // saturated: no steady state, the mean response time is unbounded
            return new Ret.qsys(Double.POSITIVE_INFINITY, rho);
        }
        double W = rho / (1 - rho) / lambda;
        return new Ret.qsys(W, rho);
    }

    /**
     * Full M/M/1 measures (the MATLAB third output res of qsys_mm1).
     *
     * @param tPoints     time points of the waiting/sojourn cdfs and busy-period pdf, or null
     * @param percentiles percentiles of the waiting/sojourn time, or null
     * @param nmax        last level of queueLengthDist, or null (tail below 1e-14)
     * @return the res struct, with the MATLAB field names
     */
    public static Map<String, Object> qsys_mm1(double lambda, double mu, double[] tPoints,
                                               double[] percentiles, Integer nmax) {
        double rho = lambda / mu;
        if (rho >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", rho));
        }
        double ET = 1 / (mu * (1 - rho));
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanQueueLength", rho / (1 - rho));
        res.put("varQueueLength", rho / FastMath.pow(1 - rho, 2));
        res.put("meanQueueLengthQ", rho * rho / (1 - rho));
        res.put("varQueueLengthQ", rho * rho * (1 + rho - rho * rho) / FastMath.pow(1 - rho, 2));
        res.put("meanWaitingTime", rho * ET);
        res.put("varWaitingTime", rho * (2 - rho) / (mu * mu * FastMath.pow(1 - rho, 2)));
        res.put("meanSojournTime", ET);
        res.put("varSojournTime", ET * ET);
        res.put("probWait", rho);
        res.put("condMeanWaitingTime", ET);
        res.put("throughput", lambda);
        res.put("utilization", rho);
        int nm = nmax != null ? nmax
                : (int) FastMath.max(1, FastMath.ceil(FastMath.log(1e-14) / FastMath.log(rho)));
        double[] p = new double[nm + 1];
        for (int n = 0; n <= nm; n++) {
            p[n] = (1 - rho) * FastMath.pow(rho, n);
        }
        res.put("queueLengthDist", row(p));
        res.put("meanBusyPeriod", (1 / mu) / (1 - rho));
        res.put("varBusyPeriod", (1 + rho) / (mu * mu * FastMath.pow(1 - rho, 3)));
        res.put("meanIdlePeriod", 1 / lambda);
        if (given(tPoints)) {
            int nt = tPoints.length;
            double[] wc = new double[nt], tc = new double[nt], f = new double[nt];
            for (int i = 0; i < nt; i++) {
                double t = FastMath.max(tPoints[i], 0);
                double on = tPoints[i] >= 0 ? 1 : 0;
                wc[i] = on * (1 - rho * FastMath.exp(-t / ET));
                tc[i] = on * (1 - FastMath.exp(-t / ET));
                double x = 2 * t * FastMath.sqrt(lambda * mu);
                f[i] = FastMath.sqrt(mu / lambda) / t * besseli1Scaled(x) * FastMath.exp(x - (lambda + mu) * t);
                if (t == 0) {
                    f[i] = mu;   // lim_{t->0} f(t) = mu
                }
                if (tPoints[i] < 0) {
                    f[i] = 0;
                }
            }
            res.put("tPoints", row(tPoints));
            res.put("waitingTimeCdf", row(wc));
            res.put("sojournTimeCdf", row(tc));
            res.put("busyPeriodPdf", row(f));
        }
        if (given(percentiles)) {
            int np = percentiles.length;
            double[] tp = new double[np], wp = new double[np];
            for (int i = 0; i < np; i++) {
                tp[i] = ET * FastMath.log(100 / (100 - percentiles[i]));
                wp[i] = FastMath.max(0, ET * FastMath.log(100 * rho / (100 - percentiles[i])));
            }
            res.put("percentiles", row(percentiles));
            res.put("sojournTimePercentile", row(tp));
            res.put("waitingTimePercentile", row(wp));
        }
        res.put("analyzer", "exact:M/M/1");
        return res;
    }
}
