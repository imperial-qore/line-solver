/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

package jline.solvers.fluid;

import jline.lang.NetworkStruct;
import jline.util.matrix.Matrix;

/**
 * System response time of every class, as the fluid analyzers report it. Twin of
 * matlab/src/solvers/FLD/fluid_sys_resptime.m.
 *
 * <p>A CLOSED class keeps the cycle time N(k)/X(k), with X(k) its throughput at
 * its reference station.</p>
 *
 * <p>An OPEN class reports the SUM OF ITS RESIDENCE TIMES over the stations, as
 * the other solvers report the system response time of an open class (dividing
 * the infinite population by the throughput, as every fluid analyzer did before
 * 2026-12-05, reported +Infinity whatever the model). The residence time is the
 * one {@code SnGetResidTFromRespT} defines and the solver reports as WN: the
 * per-visit response time weighted by the station's visits and normalized by the
 * visits of the class's CHAIN at its reference station,</p>
 *
 * <pre>
 *     CN(k) = sum_{i != refstat(k)} RN(i,k) * V(i,k) / sum_s V(refstat(k), s)
 * </pre>
 *
 * <p>with s the chain's reference class when it names one, else every class of
 * the chain. Summed over the classes of an open chain this is the chain system
 * response time getAvgSys returns. A class with no reference station reports 0.</p>
 */
public final class FluidSysRespT {

    private FluidSysRespT() {
    }

    /**
     * @param sn the network structure the means were computed on
     * @param RN station x class per-visit response times
     * @param XN 1 x K class throughputs at the reference stations
     * @return 1 x K system response times
     */
    public static Matrix compute(NetworkStruct sn, Matrix RN, Matrix XN) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix CN = new Matrix(1, K);
        Matrix V = null;
        for (int k = 0; k < K; k++) {
            int ist0 = (int) sn.refstat.get(k, 0);
            if (ist0 < 0) {
                continue;
            }
            double njobs = sn.njobs.get(k);
            if (!Double.isInfinite(njobs)) {
                CN.set(0, k, njobs / XN.get(0, k));
                continue;
            }
            if (V == null) {
                V = stationVisits(sn);
            }
            int c = -1;
            for (int chain = 0; chain < sn.chains.getNumRows(); chain++) {
                if (sn.chains.get(chain, k) > 0) {
                    c = chain;
                    break;
                }
            }
            double vref = 0.0;
            int refClass = (int) sn.refclass.get(0, c);
            if (refClass >= 0) {
                vref = V.get(ist0, refClass);
            } else {
                Matrix inchainC = sn.inchain.get(c);
                for (int col = 0; col < inchainC.getNumCols(); col++) {
                    vref += V.get(ist0, (int) inchainC.get(0, col));
                }
            }
            if (vref <= 0) {
                // a chain with no arrivals at its reference station has no
                // residence time per arrival to report
                continue;
            }
            double cn = 0.0;
            for (int ist = 0; ist < M; ist++) {
                if (ist != ist0 && V.get(ist, k) > 0) {
                    cn += RN.get(ist, k) * V.get(ist, k) / vref;
                }
            }
            CN.set(0, k, cn);
        }
        return CN;
    }

    /** Station-indexed visits, aggregated over the chains as SnGetResidTFromRespT does. */
    private static Matrix stationVisits(NetworkStruct sn) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix V = new Matrix(M, K);
        for (int chainIdx = 0; chainIdx < sn.visits.size(); chainIdx++) {
            Matrix visits = sn.visits.get(chainIdx);
            if (visits == null) {
                continue;
            }
            for (int sf = 0; sf < sn.nstateful && sf < visits.getNumRows(); sf++) {
                double raw = sn.statefulToStation.get(0, sf);
                if (Double.isNaN(raw)) {
                    continue;
                }
                int ist = (int) raw;
                if (ist < 0 || ist >= M) {
                    continue;
                }
                for (int r = 0; r < K && r < visits.getNumCols(); r++) {
                    V.set(ist, r, V.get(ist, r) + visits.get(sf, r));
                }
            }
        }
        return V;
    }
}
