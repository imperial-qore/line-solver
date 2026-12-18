package jline.opt.sensitivity;

import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Station;
import jline.opt.results.SensitivityData;
import jline.util.matrix.Matrix;

import java.util.Map;

/**
 * Analytic d(metric)/d(rate) for open product-form networks (single-server and
 * multiserver queueing stations and infinite-server delay stations, which
 * decouple). Mirrors native-Python {@code _open_sensitivities}. Returns
 * {@code null} for closed or mixed networks (finite-difference fallback).
 *
 * <p>A c-server station (c &gt; 1) is the M/M/c queue: with offered loads
 * a_r = lambda_r*D_r, a = sum_r a_r and the Erlang-C waiting probability
 * C(c,a), RespT_r = D_r*(1 + C(c,a)/(c-a)), QLen_r = a_r*(1 + C(c,a)/(c-a)) and
 * the per-server utilization is a/c. At c = 1, C(1,a) = a and these reduce to
 * the M/M/1 formulas.</p>
 *
 * <p>References: Z. Liu and P. Nain, INRIA RR-1144 (1989), Thm 3.2 for open
 * BCMP networks.</p>
 */
final class OpenSensitivity {

    private OpenSensitivity() {
    }

    static SensitivityData compute(Network model) {
        NetworkStruct sn = model.getStruct();
        int R = sn.nclasses;
        Matrix njobs = sn.njobs;
        if (njobs == null || njobs.length() == 0) {
            return null;
        }
        for (int r = 0; r < R; r++) {
            if (!Double.isInfinite(njobs.get(r))) {
                return null;   // open only: every class must be infinite-population
            }
        }

        int nstations = sn.nstations;
        Matrix rates = sn.rates;
        Matrix nservers = sn.nservers;

        // visits per (station, class): sum over chains
        double[][] visits = new double[nstations][R];
        boolean anyVisit = false;
        if (sn.visits != null && !sn.visits.isEmpty()) {
            for (Map.Entry<Integer, Matrix> e : sn.visits.entrySet()) {
                Matrix vm = e.getValue();
                for (int i = 0; i < nstations; i++) {
                    for (int r = 0; r < R; r++) {
                        visits[i][r] += vm.get(i, r);
                    }
                }
            }
            anyVisit = true;
        }
        if (!anyVisit) {
            for (int i = 0; i < nstations; i++) {
                for (int r = 0; r < R; r++) {
                    visits[i][r] = 1.0;
                }
            }
        }

        // arrival rate per class from EXT (Source) stations
        double[] lam = new double[R];
        for (int i = 0; i < nstations; i++) {
            if (schedOf(sn, i) == SchedStrategy.EXT) {
                for (int r = 0; r < R; r++) {
                    double rate = rates.get(i, r);
                    if (!Double.isNaN(rate) && !Double.isInfinite(rate)) {
                        lam[r] += rate;
                    }
                }
            }
        }

        SensitivityData sens = new SensitivityData();

        for (int i = 0; i < nstations; i++) {
            SchedStrategy sc = schedOf(sn, i);
            if (sc == SchedStrategy.EXT) {
                continue;
            }
            boolean isDelay = (sc == SchedStrategy.INF);
            String stName = stationNodeName(sn, i);

            double[] D = new double[R];
            double[] rho = new double[R];
            for (int r = 0; r < R; r++) {
                double mu = rates.get(i, r);
                if (!Double.isNaN(mu) && !Double.isInfinite(mu) && mu > 0 && visits[i][r] > 0) {
                    D[r] = visits[i][r] / mu;
                    rho[r] = lam[r] * D[r];
                }
            }
            if (!isDelay && nservers.get(i) > 1) {
                // ---- multiserver M/M/c station: Erlang-C closed form ----
                int c = (int) nservers.get(i);
                double a = 0.0;
                for (int r = 0; r < R; r++) {
                    a += rho[r];
                }
                if (a >= c) {
                    return null;   // unstable: sensitivity diverges
                }
                double[] erl = erlangC(c, a);
                double f = erl[0] / (c - a);                              // waiting factor
                double df = (erl[1] * (c - a) + erl[0]) / ((c - a) * (c - a)); // df/da
                for (int s = 0; s < R; s++) {
                    double muS = rates.get(i, s);
                    if (!Double.isNaN(muS) && !Double.isInfinite(muS) && muS > 0 && visits[i][s] > 0) {
                        sens.add("Util", stName, SensitivityData.paramKey(stName, className(sn, s)),
                                -rho[s] / (c * muS));
                    }
                }
                for (int r = 0; r < R; r++) {
                    double mu = rates.get(i, r);
                    if (visits[i][r] <= 0 || Double.isNaN(mu) || Double.isInfinite(mu) || mu <= 0) {
                        continue;
                    }
                    String cl = className(sn, r);
                    String mkey = SensitivityData.metricKey(stName, cl);
                    for (int s = 0; s < R; s++) {
                        double muS = rates.get(i, s);
                        if (Double.isNaN(muS) || Double.isInfinite(muS) || muS <= 0 || visits[i][s] <= 0) {
                            continue;
                        }
                        String pkey = SensitivityData.paramKey(stName, className(sn, s));
                        double da = -rho[s] / muS;                           // d a / d mu_s
                        double dDr = (s == r) ? (-D[r] / muS) : 0.0;
                        double dRhoR = (s == r) ? (-rho[r] / muS) : 0.0;
                        sens.add("RespT", mkey, pkey, dDr * (1 + f) + D[r] * df * da);
                        sens.add("QLen", mkey, pkey, dRhoR * (1 + f) + rho[r] * df * da);
                    }
                    sens.add("Tput", mkey, SensitivityData.paramKey(stName, cl), 0.0);
                }
                continue;
            }
            double U = 0.0;
            if (!isDelay) {
                for (int r = 0; r < R; r++) {
                    U += rho[r];
                }
            }
            double denom = 1.0 - U;
            if (!isDelay && denom <= 0) {
                return null;   // unstable: sensitivity diverges
            }

            // Util_i = sum_s rho_s ; d U_i / d mu_s = -rho_s / mu_s
            for (int s = 0; s < R; s++) {
                double muS = rates.get(i, s);
                if (!Double.isNaN(muS) && !Double.isInfinite(muS) && muS > 0 && visits[i][s] > 0) {
                    sens.add("Util", stName, SensitivityData.paramKey(stName, className(sn, s)),
                            -rho[s] / muS);
                }
            }

            for (int r = 0; r < R; r++) {
                double mu = rates.get(i, r);
                if (visits[i][r] <= 0 || Double.isNaN(mu) || Double.isInfinite(mu) || mu <= 0) {
                    continue;
                }
                String cl = className(sn, r);
                String mkey = SensitivityData.metricKey(stName, cl);
                for (int s = 0; s < R; s++) {
                    double muS = rates.get(i, s);
                    if (Double.isNaN(muS) || Double.isInfinite(muS) || muS <= 0 || visits[i][s] <= 0) {
                        continue;
                    }
                    String pkey = SensitivityData.paramKey(stName, className(sn, s));
                    double dU = isDelay ? 0.0 : (-rho[s] / muS);          // d U_i / d mu_s
                    double dDr = (s == r) ? (-D[r] / muS) : 0.0;          // d D_r / d mu_s
                    double dRhoR = (s == r) ? (-rho[r] / muS) : 0.0;      // d rho_r / d mu_s
                    double dResp;
                    double dQ;
                    if (isDelay) {
                        dResp = dDr;
                        dQ = dRhoR;
                    } else {
                        dResp = (dDr * denom + D[r] * dU) / (denom * denom);
                        dQ = (dRhoR * denom + rho[r] * dU) / (denom * denom);
                    }
                    sens.add("RespT", mkey, pkey, dResp);
                    sens.add("QLen", mkey, pkey, dQ);
                }
                // Tput sensitivity to its own rate is 0 for open networks
                sens.add("Tput", mkey, SensitivityData.paramKey(stName, cl), 0.0);
            }
        }
        return sens;
    }

    /**
     * Erlang-C waiting probability C(c,a) of an M/M/c queue with offered load a,
     * and its derivative dC/da. Erlang B is built by the stable recursion
     * B_k = a*B_{k-1}/(k + a*B_{k-1}), differentiated alongside, and then
     * C = c*B/(c - a*(1 - B)). Mirrors MATLAB openSensitivities/i_erlangc.
     *
     * @param c the number of servers
     * @param a the offered load, below c
     * @return {C(c,a), dC/da}
     */
    static double[] erlangC(int c, double a) {
        double B = 1.0;
        double dB = 0.0;
        for (int k = 1; k <= c; k++) {
            double g = a * B;
            double dg = B + a * dB;
            B = g / (k + g);
            dB = dg * k / ((k + g) * (k + g));
        }
        double den = c - a + a * B;
        double dden = -1.0 + B + a * dB;
        return new double[]{c * B / den, c * (dB * den - B * dden) / (den * den)};
    }

    private static SchedStrategy schedOf(NetworkStruct sn, int stationIndex) {
        if (sn.stations == null || stationIndex >= sn.stations.size()) {
            return null;
        }
        Station st = sn.stations.get(stationIndex);
        return sn.sched != null ? sn.sched.get(st) : null;
    }

    private static String stationNodeName(NetworkStruct sn, int stationIndex) {
        try {
            int nodeIdx = (int) sn.stationToNode.get(stationIndex);
            if (nodeIdx >= 0 && nodeIdx < sn.nodenames.size()) {
                return sn.nodenames.get(nodeIdx);
            }
        } catch (RuntimeException e) {
            // fall through
        }
        return Integer.toString(stationIndex);
    }

    private static String className(NetworkStruct sn, int r) {
        if (sn.classnames != null && r < sn.classnames.size()) {
            return sn.classnames.get(r);
        }
        return Integer.toString(r);
    }
}
