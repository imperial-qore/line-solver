/**
 * @file M/G/1 queueing system analysis
 *
 * Implements the Pollaczek-Khinchine formula for M/G/1 queues with Poisson arrivals
 * and general service time distributions. Uses the first two moments of service time
 * to compute exact performance measures via transform methods.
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

public final class Qsys_mg1 {
    private Qsys_mg1() {}

    /**
     * Analyzes an M/G/1 queueing system.
     *
     * @param lambda Arrival rate.
     * @param mu     Service rate.
     * @param cs     Coefficient of variation of the service time.
     * @return qsysReturn containing average waiting time (W) and modified utilization (rhohat).
     */
    public static Ret.qsys qsys_mg1(double lambda, double mu, double cs) {
        double rho = lambda / mu;
        if (rho >= 1.0) { // saturated: no steady state, the mean response time is unbounded
            return new Ret.qsys(Double.POSITIVE_INFINITY, 1.0);
        }
        double Q = rho + rho * rho / (2 * (1 - rho)) + lambda * lambda * cs * cs / (mu * mu) / (2 * (1 - rho));
        double W = Q / lambda;
        double rhohat = Q / (1 + Q);
        return new Ret.qsys(W, rhohat);
    }

    /**
     * Full M/G/1 measures (the MATLAB third output res of qsys_mg1). With the
     * third moment ES3 of the service time the variances follow from the
     * Takacs recurrence.
     *
     * @param ES3 third moment of the service time, or null
     * @return the res struct, with the MATLAB field names
     */
    public static Map<String, Object> qsys_mg1(double lambda, double mu, double cs, Double ES3) {
        double rho = lambda / mu;
        if (rho >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", rho));
        }
        double ES = 1 / mu;
        double ES2 = (1 + cs * cs) / (mu * mu);
        double EW = lambda * ES2 / (2 * (1 - rho));
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanQueueLength", lambda * EW + rho);
        res.put("meanQueueLengthQ", lambda * EW);
        res.put("meanWaitingTime", EW);
        res.put("meanSojournTime", EW + ES);
        res.put("probWait", rho);
        res.put("condMeanWaitingTime", EW / rho);
        res.put("throughput", lambda);
        res.put("utilization", rho);
        if (ES3 != null) {
            double t3 = lambda * ES3 / (3 * (1 - rho));
            double VW = t3 + lambda * lambda * ES2 * ES2 / (4 * (1 - rho) * (1 - rho));
            double h = lambda * lambda * ES2 / (2 * (1 - rho));
            res.put("varWaitingTime", VW);
            res.put("varSojournTime", VW + ES2 - ES * ES);
            res.put("varQueueLengthQ", lambda * lambda * t3 + h * h + h);
            res.put("varQueueLength", lambda * lambda * t3 + h * h
                    + lambda * lambda * (3 - 2 * rho) * ES2 / (2 * (1 - rho)) + rho * (1 - rho));
        }
        res.put("analyzer", "exact:M/G/1");
        return res;
    }
}
