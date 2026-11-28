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
 * G/M/1 Queueing System Analysis.
 *
 * <p>Implements analysis for G/M/1 queues with general arrival processes and exponential
 * service times. Uses the embedded Markov chain approach to derive exact performance
 * measures for systems with complex arrival patterns but simple service.
 *
 * @since LINE 3.0
 */
public final class Qsys_gm1 {
    private Qsys_gm1() {}

    /**
     * Analyzes a G/M/1 queueing system.
     *
     * @param sigma Traffic intensity.
     * @param mu    Service rate.
     * @return qsysReturn containing average waiting time (W) and utilization (rhohat).
     */
    public static Ret.qsys qsys_gm1(double sigma, double mu) {
        double W = 1 / (1 - sigma) / mu;
        double rhohat = 0.0;
        return new Ret.qsys(W, rhohat);
    }

    /**
     * Full G/M/1 measures (the MATLAB second output res of qsys_gm1).
     *
     * @param lambda      arrival rate, or null (then the time-stationary queue-length
     *                    measures are omitted)
     * @param tPoints     time points of the waiting/sojourn cdfs, or null
     * @param percentiles percentiles of the waiting/sojourn time, or null
     * @return the res struct, with the MATLAB field names
     */
    public static Map<String, Object> qsys_gm1(double sigma, double mu, Double lambda, double[] tPoints,
                                               double[] percentiles) {
        double W = 1 / (1 - sigma) / mu;
        if (sigma <= 0 || sigma >= 1) {
            throw new LineException("sigma must lie in (0, 1)");
        }
        double theta = mu * (1 - sigma);
        int nmax = (int) FastMath.max(1, FastMath.ceil(FastMath.log(1e-14) / FastMath.log(sigma)));
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanWaitingTime", sigma / theta);
        res.put("varWaitingTime", sigma * (2 - sigma) / (theta * theta));
        res.put("meanSojournTime", W);
        res.put("varSojournTime", 1 / (theta * theta));
        res.put("probWait", sigma);
        res.put("condMeanWaitingTime", 1 / theta);
        double[] arr = new double[nmax + 1];
        for (int n = 0; n <= nmax; n++) {
            arr[n] = (1 - sigma) * FastMath.pow(sigma, n);
        }
        res.put("arrivalDist", row(arr));
        if (lambda != null) {
            double rho = lambda / mu;
            res.put("meanQueueLength", rho / (1 - sigma));
            res.put("varQueueLength", rho * (1 + sigma - rho) / FastMath.pow(1 - sigma, 2));
            res.put("meanQueueLengthQ", rho * sigma / (1 - sigma));
            res.put("varQueueLengthQ", rho * sigma * (1 + sigma - rho * sigma) / FastMath.pow(1 - sigma, 2));
            res.put("throughput", lambda);
            res.put("utilization", rho);
            double[] q = new double[nmax + 1];
            q[0] = 1 - rho;
            for (int n = 0; n < nmax; n++) {
                q[n + 1] = rho * (1 - sigma) * FastMath.pow(sigma, n);
            }
            res.put("queueLengthDist", row(q));
        }
        if (given(tPoints)) {
            int nt = tPoints.length;
            double[] wc = new double[nt], tc = new double[nt];
            for (int i = 0; i < nt; i++) {
                double t = FastMath.max(tPoints[i], 0);
                double on = tPoints[i] >= 0 ? 1 : 0;
                wc[i] = on * (1 - sigma * FastMath.exp(-theta * t));
                tc[i] = on * (1 - FastMath.exp(-theta * t));
            }
            res.put("tPoints", row(tPoints));
            res.put("waitingTimeCdf", row(wc));
            res.put("sojournTimeCdf", row(tc));
        }
        if (given(percentiles)) {
            int np = percentiles.length;
            double[] wp = new double[np], tp = new double[np];
            for (int i = 0; i < np; i++) {
                wp[i] = FastMath.max(0, FastMath.log(100 * sigma / (100 - percentiles[i])) / theta);
                tp[i] = FastMath.log(100 / (100 - percentiles[i])) / theta;
            }
            res.put("percentiles", row(percentiles));
            res.put("waitingTimePercentile", row(wp));
            res.put("sojournTimePercentile", row(tp));
        }
        res.put("analyzer", "exact:GI/M/1");
        return res;
    }
}
