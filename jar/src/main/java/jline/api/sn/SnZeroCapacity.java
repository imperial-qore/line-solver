/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.sn;

import jline.lang.NetworkStruct;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.List;
import java.util.TreeSet;

/**
 * Finds the closed chains trapped at a zero-capacity station.
 *
 * <p>A station with zero servers never completes a job, nor does one that serves a class at rate zero (an infinite
 * mean service time, which is how a layer above a zero-capacity LQN element sees it). A closed chain that visits one
 * therefore ends, in steady state, with its whole population parked there: zero throughput everywhere, an infinite
 * response time at that station, and no load on any other. The remaining chains are unaffected, since a trapped job
 * holds no other resource, so a model with such chains is solved as the model without them. A rate-zero class at a
 * finite-server station shared with a live chain would hold servers forever, so that case is refused.
 *
 * <p>Mirrors matlab/src/api/sn/sn_zero_capacity.m.
 */
public final class SnZeroCapacity {
    private SnZeroCapacity() {
    }

    /** Result of {@link #snZeroCapacity(NetworkStruct)}. */
    public static final class Result {
        /** deadstat[c]: the (0-based) zero-capacity station trapping chain c, -1 if none */
        public final int[] deadstat;
        /**
         * Non-null when the model has no steady state of this form: an open class reaches a zero-capacity station,
         * a chain visits two of them, or a rate-zero finite-server station is shared with a live chain
         */
        public final String reason;

        Result(int[] deadstat, String reason) {
            this.deadstat = deadstat;
            this.reason = reason;
        }

        /** True if some chain is trapped. */
        public boolean anyTrapped() {
            for (int d : deadstat) {
                if (d >= 0) {
                    return true;
                }
            }
            return false;
        }
    }

    /**
     * @param sn network structure
     * @return the station trapping each chain (-1 if none) and, if the model is refused, the reason
     */
    public static Result snZeroCapacity(NetworkStruct sn) {
        int C = sn.nchains;
        int M = sn.nstations;
        int K = sn.nclasses;
        int[] deadstat = new int[C];
        java.util.Arrays.fill(deadstat, -1);
        boolean[][] stalled = new boolean[M][K];
        boolean anyStalled = false;
        for (int i = 0; i < M; i++) {
            boolean noServers = sn.nservers != null && sn.nservers.get(i, 0) == 0;
            for (int r = 0; r < K; r++) {
                stalled[i][r] = noServers || (sn.rates != null && sn.rates.get(i, r) == 0);
                anyStalled = anyStalled || stalled[i][r];
            }
        }
        if (!anyStalled) {
            return new Result(deadstat, null);
        }
        for (int c = 0; c < C; c++) {
            List<Integer> inchain = inchain(sn, c);
            Matrix V = sn.visits.get(c);
            List<Integer> hit = new ArrayList<Integer>();
            for (int i = 0; i < M; i++) {
                int isf = (int) sn.stationToStateful.get(i);
                for (int r : inchain) {
                    if (V.get(isf, r) > 0 && stalled[i][r]) {
                        hit.add(i);
                        break;
                    }
                }
            }
            if (hit.isEmpty()) {
                continue;
            }
            for (int r : inchain) {
                if (Double.isInfinite(sn.njobs.get(r))) {
                    return new Result(deadstat, String.format("Station %s has zero capacity and is visited by an "
                            + "open class, which accumulates there without bound: the model has no steady state.",
                            nodeName(sn, hit.get(0))));
                }
            }
            if (hit.size() > 1) {
                List<String> names = new ArrayList<String>();
                for (int i : hit) {
                    names.add(nodeName(sn, i));
                }
                return new Result(deadstat, String.format("Chain %d visits %d stations with zero capacity (%s): its "
                        + "jobs are trapped at all of them and how they divide depends on the initial state.",
                        c + 1, hit.size(), String.join(", ", names)));
            }
            deadstat[c] = hit.get(0);
        }
        TreeSet<Integer> dead = new TreeSet<Integer>();
        for (int d : deadstat) {
            if (d >= 0) {
                dead.add(d);
            }
        }
        for (int i : dead) {
            double ns = sn.nservers.get(i, 0);
            if (ns == 0 || Double.isInfinite(ns)) {
                continue;
            }
            int isf = (int) sn.stationToStateful.get(i);
            for (int c = 0; c < C; c++) {
                if (deadstat[c] == i) {
                    continue;
                }
                Matrix V = sn.visits.get(c);
                for (int r : inchain(sn, c)) {
                    if (V.get(isf, r) > 0) {
                        return new Result(deadstat, String.format("Station %s serves a class at rate zero and is "
                                + "shared with a chain that is not trapped there: the stalled jobs would hold its "
                                + "servers forever.", nodeName(sn, i)));
                    }
                }
            }
        }
        return new Result(deadstat, null);
    }

    private static List<Integer> inchain(NetworkStruct sn, int c) {
        List<Integer> out = new ArrayList<Integer>();
        for (int r = 0; r < sn.nclasses; r++) {
            if (sn.chains.get(c, r) > 0) {
                out.add(r);
            }
        }
        return out;
    }

    private static String nodeName(NetworkStruct sn, int ist) {
        return sn.nodenames.get((int) sn.stationToNode.get(ist));
    }
}
