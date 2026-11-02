/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.sn;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.GlobalConstants;
import jline.api.mc.Dtmc_solve;
import jline.api.mc.Dtmc_solve_reducible;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.util.Pair;
import jline.util.matrix.Matrix;

/**
 * Stochastic Network Visit Ratio Calculator.
 */
public final class SnRefreshVisits {
    private SnRefreshVisits() {}

    public static NetworkStruct snRefreshVisits(NetworkStruct sn, Matrix chains, Matrix rt, Matrix rtnodes) {
        int I = sn.nnodes;
        int M = sn.nstateful;
        int K = sn.nclasses;
        Matrix refstat = sn.refstat.copy();
        int nchains = sn.nchains;

        Map<Integer, Matrix> inchain = sn.inchain;
        for (int c = 0; c < nchains; c++) {
            Matrix inchain_c = inchain.get(c);
            double refstatValue = refstat.get((int) inchain_c.get(0, 0), 0);
            for (int col = 1; col < inchain_c.getNumCols(); col++) {
                int row = (int) inchain_c.get(0, col);
                if (refstatValue != refstat.get(row, 0)) refstat.set(row, 0, refstatValue);
            }
        }

        Map<Integer, List<Integer>> new_inchain = new HashMap<Integer, List<Integer>>();
        for (int c = 0; c < nchains; c++) {
            Matrix inchain_c = inchain.get(c);
            List<Integer> list = new ArrayList<Integer>();
            for (int i = 0; i < inchain_c.getNumCols(); i++) list.add((int) inchain_c.get(i));
            new_inchain.put(c, list);
        }

        boolean hasFork = false;
        for (int n = 0; n < sn.nodetype.size(); n++) {
            if (sn.nodetype.get(n) == NodeType.Fork) { hasFork = true; break; }
        }

        Map<Integer, Matrix> visits = new HashMap<Integer, Matrix>();
        for (int c = 0; c < nchains; c++) {
            List<Integer> inchain_c = new_inchain.get(c);
            List<Integer> cols = new ArrayList<Integer>();
            for (int ist = 0; ist < M; ist++) {
                for (int ik = 0; ik < inchain_c.size(); ik++) {
                    cols.add(ist * K + inchain_c.get(ik));
                }
            }

            // sparse storage: new Matrix(r,c) is CSC-backed and set(_,_,0) inserts nothing
            Matrix Pchain = new Matrix(cols.size(), cols.size());
            for (int row = 0; row < cols.size(); row++) {
                for (int col = 0; col < cols.size(); col++) {
                    Pchain.set(row, col, rt.get(cols.get(row), cols.get(col)));
                }
            }

            replaceNaNWithEqualProb(Pchain);

            // the routing matrix carries a JMT-oriented uniform fill on DISABLED (node,class) pairs;
            // a class with no service at a station cannot be there -- see _kb/06-solver-catalog.md
            for (int ist = 0; ist < M; ist++) {
                int sti = (int) sn.statefulToStation.get(ist);
                if (sti < 0 || sti >= sn.nstations) continue;
                // a Place, and a station declaring server types, carry NaN station rates by
                // construction, so the test below cannot speak for them
                NodeType sType = sn.nodetype.get((int) sn.stationToNode.get(sti));
                if (sType == NodeType.Place || sType == NodeType.Transition) continue;
                jline.lang.nodeparam.ServiceNodeParam svcParam =
                        sn.getServiceParam(sn.stations.get(sti));
                if (svcParam != null && svcParam.nservertypes > 0) continue;
                for (int ik = 0; ik < inchain_c.size(); ik++) {
                    if (!Double.isNaN(sn.rates.get(sti, inchain_c.get(ik)))) continue;
                    int idx = ist * inchain_c.size() + ik;
                    for (int col = 0; col < Pchain.getNumCols(); col++) {
                        Pchain.set(idx, col, 0);
                        Pchain.set(col, idx, 0);
                    }
                }
            }

            double[] rowSums = new double[Pchain.getNumRows()];
            for (int i = 0; i < rowSums.length; i++) rowSums[i] = 1.0;
            if (hasFork) {
                for (int row = 0; row < Pchain.getNumRows(); row++) {
                    double rs = Pchain.sumRows(row);
                    rowSums[row] = rs;
                    if (rs > 1e-8) {
                        for (int col = 0; col < Pchain.getNumCols(); col++) {
                            Pchain.set(row, col, Pchain.get(row, col) / rs);
                        }
                    }
                }
            }

            Matrix visited = new Matrix(Pchain.getNumRows(), 1);
            int countTrue = 0;
            // keep only states a chain job can reach: an unreachable pass-through row whose successor is dropped
            // turns absorbing and steals mass from the real chain (cache hit/miss classes at the delay)
            int refst = (int) refstat.get(inchain_c.get(0));
            boolean[] reach = chainReachable(Pchain, chainSeeds(sn, inchain_c, refst, (int) sn.stationToStateful.get(refst)),
                    cacheRetrievalEdges(sn, inchain_c, true));
            for (int row = 0; row < Pchain.getNumRows(); row++) {
                if (Pchain.sumRows(row) > 0 && reach[row]) {
                    countTrue++;
                    visited.set(row, 0, 1.0);
                }
            }

            Matrix input = new Matrix(countTrue, countTrue);
            int row_input = 0;
            for (int row = 0; row < visited.getNumRows(); row++) {
                if (visited.get(row, 0) > 0) {
                    int col_input = 0;
                    for (int col = 0; col < visited.getNumRows(); col++) {
                        if (visited.get(col, 0) > 0) {
                            input.set(row_input, col_input, Pchain.get(row, col));
                            col_input++;
                        }
                    }
                    row_input++;
                }
            }

            Matrix alpha_visited;
            try {
                alpha_visited = Dtmc_solve.dtmc_solve(input);
                if (alpha_visited.elementMax() == 0.0 || alpha_visited.hasNaN()) {
                    alpha_visited = Dtmc_solve_reducible.dtmc_solve_reducible(input).getLeft();
                }
            } catch (Exception e) {
                alpha_visited = Dtmc_solve_reducible.dtmc_solve_reducible(input).getLeft();
            }

            Matrix alpha = new Matrix(1, M * K);
            int idx = 0;
            for (int row = 0; row < visited.getNumRows(); row++) {
                if (visited.get(row, 0) > 0) alpha.set(0, row, alpha_visited.get(0, idx++));
            }

            if (hasFork) {
                boolean anyOver = false;
                for (double rs : rowSums) {
                    if (rs > 1.0 + 1e-8) { anyOver = true; break; }
                }
                if (anyOver) {
                    for (int col = 0; col < alpha.getNumCols(); col++) {
                        if (alpha.get(0, col) > 1e-8) alpha.set(0, col, 1.0);
                    }
                }
            }

            Matrix visits_c = new Matrix(M, K);
            for (int ist = 0; ist < M; ist++) {
                for (int k = 0; k < inchain_c.size(); k++) {
                    visits_c.set(ist, inchain_c.get(k), alpha.get(0, ist * inchain_c.size() + k));
                }
            }

            double sum = 0.0;
            int row = (int) sn.stationToStateful.get((int) refstat.get(inchain_c.get(0)));
            for (int i = 0; i < inchain_c.size(); i++) {
                sum += visits_c.get(row, inchain_c.get(i));
            }
            // see _kb/03-api-layer.md for rationale
            if (sum < GlobalConstants.Zero && countTrue == 0) {
                // see _kb/03-api-layer.md for rationale
                for (int i = 0; i < inchain_c.size(); i++) {
                    visits_c.set(row, inchain_c.get(i), 1.0);
                }
                sum = 1.0;
            }
            Matrix visits_c_divide;
            if (sum > GlobalConstants.FineTol) {
                visits_c_divide = new Matrix(0, 0);
                visits_c.divide(sum, visits_c_divide, true);
            } else {
                // Reducible/absorbing chain: leave visits unnormalized, matching
                // MATLAB's "if normSum > FineTol, visits = visits / normSum" guard.
                visits_c_divide = visits_c;
            }
            visits_c_divide.absEq();
            // see _kb/03-api-layer.md for rationale
            for (int i = 0; i < visits_c_divide.getNumRows(); i++) {
                for (int j = 0; j < visits_c_divide.getNumCols(); j++) {
                    if (visits_c_divide.get(i, j) < GlobalConstants.Zero) {
                        visits_c_divide.set(i, j, 0.0);
                    }
                }
            }
            visits.put(c, visits_c_divide);
        }

        // Node visits
        Map<Integer, Matrix> nodeVisits = new HashMap<Integer, Matrix>();
        for (int c = 0; c < nchains; c++) {
            List<Integer> inchain_c = new_inchain.get(c);
            List<Integer> nodes_cols = new ArrayList<Integer>();
            for (int ind = 0; ind < I; ind++) {
                for (int ik = 0; ik < inchain_c.size(); ik++) {
                    nodes_cols.add(ind * K + inchain_c.get(ik));
                }
            }

            // sparse storage, as for the station-level Pchain above
            Matrix nodes_Pchain = new Matrix(nodes_cols.size(), nodes_cols.size());
            for (int row = 0; row < nodes_cols.size(); row++) {
                for (int col = 0; col < nodes_cols.size(); col++) {
                    nodes_Pchain.set(row, col, rtnodes.get(nodes_cols.get(row), nodes_cols.get(col)));
                }
            }

            replaceNaNWithEqualProb(nodes_Pchain);

            // THE SAME DISABLED-PAIR MASK THE STATION BLOCK APPLIES ABOVE, and it
            // matters more here: at station level a (station,class) the class cannot
            // be served at is a dead end, while the node kernel keeps the class-switch
            // nodes between the stations, so the disabled states close into a whole
            // spurious CYCLE. A materialised LQN replica is exactly that -- replica 2's
            // stations still carry replica 1's classes in rtnodes -- and the reducible
            // solve then splits the mass between the real chain and the phantom one.
            // Even where the phantom states stay transient, the limiting matrix leaves
            // a residue on them (measured 1e-8 on a transient-class model), which is
            // enough to make checkServiceReachable accuse an innocent station.
            for (int ind = 0; ind < I; ind++) {
                int sti = (int) sn.nodeToStation.get(ind);
                if (sti < 0 || sti >= sn.nstations) continue;
                // a Place, and a station declaring server types, carry NaN station rates by
                // construction, so the test below cannot speak for them
                NodeType ndType = sn.nodetype.get(ind);
                if (ndType == NodeType.Place || ndType == NodeType.Transition) continue;
                jline.lang.nodeparam.ServiceNodeParam ndSvcParam =
                        sn.getServiceParam(sn.stations.get(sti));
                if (ndSvcParam != null && ndSvcParam.nservertypes > 0) continue;
                for (int ik = 0; ik < inchain_c.size(); ik++) {
                    if (!Double.isNaN(sn.rates.get(sti, inchain_c.get(ik)))) continue;
                    int idx = ind * inchain_c.size() + ik;
                    for (int col = 0; col < nodes_Pchain.getNumCols(); col++) {
                        nodes_Pchain.set(idx, col, 0);
                        nodes_Pchain.set(col, idx, 0);
                    }
                }
            }

            double[] nodesRowSums = new double[nodes_Pchain.getNumRows()];
            for (int i = 0; i < nodesRowSums.length; i++) nodesRowSums[i] = 1.0;
            if (hasFork) {
                for (int row = 0; row < nodes_Pchain.getNumRows(); row++) {
                    double rs = nodes_Pchain.sumRows(row);
                    nodesRowSums[row] = rs;
                    if (rs > 1e-8) {
                        for (int col = 0; col < nodes_Pchain.getNumCols(); col++) {
                            nodes_Pchain.set(row, col, nodes_Pchain.get(row, col) / rs);
                        }
                    }
                }
            }

            Matrix nodes_visited = new Matrix(nodes_Pchain.getNumRows(), 1);
            int countTrue = 0;
            int nodeRefst = (int) refstat.get(inchain_c.get(0));
            boolean[] nodesReach = chainReachable(nodes_Pchain,
                    chainSeeds(sn, inchain_c, nodeRefst, (int) sn.stationToNode.get(nodeRefst)),
                    cacheRetrievalEdges(sn, inchain_c, false));
            for (int row = 0; row < nodes_Pchain.getNumRows(); row++) {
                if (nodes_Pchain.sumRows(row) > 0 && nodesReach[row]) {
                    countTrue++;
                    nodes_visited.set(row, 0, 1.0);
                }
            }

            Matrix input = new Matrix(countTrue, countTrue);
            int row_input = 0;
            for (int row = 0; row < nodes_visited.getNumRows(); row++) {
                if (nodes_visited.get(row, 0) > 0) {
                    int col_input = 0;
                    for (int col = 0; col < nodes_visited.getNumRows(); col++) {
                        if (nodes_visited.get(col, 0) > 0) {
                            input.set(row_input, col_input, nodes_Pchain.get(row, col));
                            col_input++;
                        }
                    }
                    row_input++;
                }
            }

            Matrix nodes_alpha_visited;
            try {
                nodes_alpha_visited = Dtmc_solve.dtmc_solve(input);
                if (nodes_alpha_visited.elementMax() == 0.0 || nodes_alpha_visited.hasNaN()) {
                    nodes_alpha_visited = Dtmc_solve_reducible.dtmc_solve_reducible(input).getLeft();
                }
            } catch (Exception e) {
                nodes_alpha_visited = Dtmc_solve_reducible.dtmc_solve_reducible(input).getLeft();
            }

            Matrix nodes_alpha = new Matrix(1, I * K);
            int idx = 0;
            for (int row = 0; row < nodes_visited.getNumRows(); row++) {
                if (nodes_visited.get(row, 0) > 0) nodes_alpha.set(0, row, nodes_alpha_visited.get(0, idx++));
            }

            boolean anyOver = false;
            for (double rs : nodesRowSums) {
                if (rs > 1.0 + 1e-8) { anyOver = true; break; }
            }
            if (hasFork && anyOver) {
                int nIC = inchain_c.size();
                for (int col = 0; col < nodes_alpha.getNumCols(); col++) {
                    if (nodes_alpha.get(0, col) > 1e-8) {
                        int nd = col / nIC;
                        if (nd < I && sn.nodetype.get(nd) == NodeType.Join) {
                            int r = inchain_c.get(col % nIC);
                            int rtCol = nd * K + r;
                            int nSources = 0;
                            for (int row = 0; row < rtnodes.getNumRows(); row++) {
                                if (rtnodes.get(row, rtCol) > 1e-8) nSources++;
                            }
                            nodes_alpha.set(0, col, (double) nSources);
                        } else {
                            nodes_alpha.set(0, col, 1.0);
                        }
                    }
                }
            }

            Matrix node_visits_c = new Matrix(I, K);
            for (int ind = 0; ind < I; ind++) {
                for (int k = 0; k < inchain_c.size(); k++) {
                    node_visits_c.set(ind, inchain_c.get(k), nodes_alpha.get(0, ind * inchain_c.size() + k));
                }
            }

            int ref = (int) refstat.get(inchain_c.get(0));
            double sum = 0.0;
            for (int k = 0; k < inchain_c.size(); k++) {
                sum += node_visits_c.get((int) sn.stationToNode.get(ref), inchain_c.get(k));
            }
            if (sum < GlobalConstants.Zero && countTrue == 0) {
                // see _kb/03-api-layer.md for rationale
                int refNode = (int) sn.stationToNode.get(ref);
                for (int k = 0; k < inchain_c.size(); k++) {
                    node_visits_c.set(refNode, inchain_c.get(k), 1.0);
                }
                sum = 1.0;
            }
            Matrix node_visits_c_divide;
            if (sum > GlobalConstants.FineTol) {
                node_visits_c_divide = new Matrix(0, 0);
                node_visits_c.divide(sum, node_visits_c_divide, true);
            } else {
                // THE SAME GUARD THE STATION BLOCK ABOVE ALREADY HAD, and the one
                // every twin carries: sn_refresh_visits.m line 282, transforms.py's
                // `if nodeNormSum > FINE_TOL`, network_struct.h's `if
                // to_double(norm) > FineTol`. A chain whose reference NODE is not
                // on its own routing -- which a fork-join model transformed by
                // ModelAdapter.ht produces, the auxiliary classes referencing an
                // auxiliary delay another fork's token never reaches -- sums to
                // zero here, and dividing by it made every node visit Inf. That
                // reaches the solver as a visit ratio rather than as a refusal.
                node_visits_c_divide = node_visits_c;
            }

            for (int i = 0; i < node_visits_c_divide.getNumRows(); i++) {
                for (int j = 0; j < node_visits_c_divide.getNumCols(); j++) {
                    if (node_visits_c_divide.get(i, j) < 0) node_visits_c_divide.set(i, j, 0.0);
                }
            }
            for (int i = 0; i < node_visits_c_divide.getNumRows(); i++) {
                for (int j = 0; j < node_visits_c_divide.getNumCols(); j++) {
                    if (Double.isNaN(node_visits_c_divide.get(i, j))) node_visits_c_divide.set(i, j, 0.0);
                }
            }
            nodeVisits.put(c, node_visits_c_divide);
        }

        sn.visits = visits;
        sn.nodevisits = nodeVisits;
        sn.refstat = refstat;
        return sn;
    }

    /**
     * Chain-local positions refpos*nIC+k of the chain classes holding jobs at the reference station:
     * a populated closed class, or an open class with a finite positive arrival rate at its source.
     */
    private static List<Integer> chainSeeds(NetworkStruct sn, List<Integer> inchain, int refst, int refpos) {
        List<Integer> seeds = new ArrayList<Integer>();
        for (int k = 0; k < inchain.size(); k++) {
            int r = inchain.get(k);
            double nj = sn.njobs.get(r);
            boolean held;
            if (Double.isInfinite(nj)) {
                double rate = sn.rates.get(refst, r);
                held = !Double.isNaN(rate) && !Double.isInfinite(rate) && rate > 0;
            } else {
                held = nj > 0;
            }
            if (held) seeds.add(refpos * inchain.size() + k);
        }
        return seeds;
    }

    /**
     * Edges from a retrieval cache's read class to the retrieval classes it switches a miss into. rt carries the
     * cache's hit/miss rewrite but not this one, which the cache analysis owns, so without it the walk never
     * enters the retrieval system and the chain loses its retrieval classes.
     *
     * @param stateful positions are statefulIdx*nIC+k when true, nodeIdx*nIC+k otherwise
     */
    private static Map<Integer, List<Integer>> cacheRetrievalEdges(NetworkStruct sn, List<Integer> inchain,
                                                                   boolean stateful) {
        Map<Integer, List<Integer>> edges = new HashMap<Integer, List<Integer>>();
        int nIC = inchain.size();
        for (int ind = 0; ind < sn.nnodes; ind++) {
            if (sn.nodetype.get(ind) != NodeType.Cache) continue;
            // read from the node: the visits are refreshed before nodeparam is built
            Matrix rc = null;
            if (sn.nodes != null && sn.nodes.get(ind) instanceof jline.lang.nodes.Cache) {
                rc = ((jline.lang.nodes.Cache) sn.nodes.get(ind)).getRetrievalClasses();
            } else if (sn.nodeparam != null
                    && sn.nodeparam.get(sn.nodes.get(ind)) instanceof jline.lang.nodeparam.CacheNodeParam) {
                rc = ((jline.lang.nodeparam.CacheNodeParam) sn.nodeparam.get(sn.nodes.get(ind))).retrievalClasses;
            }
            int pos = stateful ? (int) sn.nodeToStateful.get(ind) : ind;
            if (rc == null || pos < 0) continue;
            for (int k = 0; k < nIC; k++) {
                int r = inchain.get(k);
                if (r >= rc.getNumCols()) continue;
                for (int item = 0; item < rc.getNumRows(); item++) {
                    int kk = inchain.indexOf((int) rc.get(item, r));
                    if (rc.get(item, r) < 0 || kk < 0) continue;
                    List<Integer> to = edges.get(pos * nIC + k);
                    if (to == null) {
                        to = new ArrayList<Integer>();
                        edges.put(pos * nIC + k, to);
                    }
                    to.add(pos * nIC + kk);
                }
            }
        }
        return edges;
    }

    /**
     * States reachable from the seeds along nonzero routing entries and the extra edges; all states when there
     * is no seed.
     */
    private static boolean[] chainReachable(Matrix P, List<Integer> seeds, Map<Integer, List<Integer>> extra) {
        int n = P.getNumRows();
        boolean[] reach = new boolean[n];
        if (seeds.isEmpty()) {
            java.util.Arrays.fill(reach, true);
            return reach;
        }
        java.util.ArrayDeque<Integer> queue = new java.util.ArrayDeque<Integer>();
        for (int sd : seeds) {
            if (!reach[sd]) {
                reach[sd] = true;
                queue.add(sd);
            }
        }
        while (!queue.isEmpty()) {
            int i = queue.poll();
            List<Integer> more = extra.get(i);
            for (int j = 0; j < n; j++) {
                if (!reach[j] && (P.get(i, j) != 0 || (more != null && more.contains(j)))) {
                    reach[j] = true;
                    queue.add(j);
                }
            }
        }
        return reach;
    }

    /**
     * Replace NaN routing entries with equal probabilities, in place.
     *
     * A Cache leaves its hit/miss routing unknown (NaN) until the cache itself is
     * solved, but the visit ratios are needed first. Ports MATLAB
     * sn_refresh_visits.m: spread the probability mass the row is missing equally
     * over its NaN entries. Without this the NaN row sums to NaN, `sum > 0` is
     * false, the row is dropped from `visited`, and dropping it strips the only
     * outgoing edge of another state -- leaving an absorbing row that makes the
     * chain degenerate and its stationary distribution meaningless.
     */
    private static void replaceNaNWithEqualProb(Matrix Pchain) {
        for (int row = 0; row < Pchain.getNumRows(); row++) {
            int nNaN = 0;
            double nonNaNSum = 0.0;
            for (int col = 0; col < Pchain.getNumCols(); col++) {
                double v = Pchain.get(row, col);
                if (Double.isNaN(v)) {
                    nNaN++;
                } else {
                    nonNaNSum += v;
                }
            }
            if (nNaN == 0) continue;
            double remaining = Math.max(0.0, 1.0 - nonNaNSum);
            double share = (remaining > 0) ? remaining / nNaN : 0.0;
            for (int col = 0; col < Pchain.getNumCols(); col++) {
                if (Double.isNaN(Pchain.get(row, col))) Pchain.set(row, col, share);
            }
        }
    }

}
