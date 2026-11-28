/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.api.sn;

import jline.lang.NetworkStruct;
import jline.util.graph.DirectedGraph;
import jline.util.matrix.Matrix;

/**
 * Refusal of a closed chain whose (station,class) routing is reducible.
 *
 * <p>Twin of MATLAB {@code sn_reducible_chain_refusal.m}. A chain is a set of CLASSES (a
 * connected component of class switching), but a job moves over (stateful node, class)
 * PAIRS. Class switching can join two classes into one chain while splitting their pairs
 * into disjoint closed sets; jobs then never cross between the sets, so each set holds a
 * population fixed by the initial state, whereas the product-form solvers normalize the
 * whole chain population over every set at once and return a stationary mixture that no
 * initial state produces (test_CQN_Reduc_1: X = 0.48327 in every cell against the exact
 * 0.282609 and 0.695652). The exact answer is the product form with one chain per closed
 * set, which the class-based chain cannot express, so SolverMVA and SolverNC refuse the
 * model instead.</p>
 */
public final class SnReducibleChain {

    private SnReducibleChain() {
    }

    /**
     * The by-name refusal of the first closed chain whose (station,class) routing has more
     * than one closed communicating class reachable from the reference stations, or the
     * empty string when there is none. The pairs searched are those reachable from
     * (refstat(r), r) over the classes r of the chain that hold jobs; a closed set counts
     * only if it carries routing. A chain holding a single job is never refused
     * (absorption-weighted mixture, exact). Chains are numbered from 1 in the message, as in MATLAB.
     *
     * @param sn the network struct
     * @return the refusal sentence, or "" when every closed chain is irreducible
     */
    public static String refusal(NetworkStruct sn) {
        if (sn == null || sn.rt == null || sn.rt.isEmpty() || sn.chains == null || sn.chains.isEmpty()) {
            return "";
        }
        int K = sn.nclasses;
        int nnodes = sn.rt.getNumRows();
        for (int c = 0; c < sn.nchains; c++) {
            boolean closed = true;
            boolean any = false;
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) != 0) {
                    any = true;
                    if (!Double.isFinite(sn.njobs.get(r))) {
                        closed = false;
                    }
                }
            }
            if (!any || !closed) {
                continue; // open or mixed chain: populations are not conserved
            }
            // One job has no population to split: its time average is the mixture of the closed
            // sets weighted by its absorption probabilities from the reference pair, which the
            // visit ratios already hold (cs_transient_class: 0.375/0.625, exact).
            double pop = 0.0;
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) != 0) {
                    pop += sn.njobs.get(r);
                }
            }
            if (pop <= 1.0) {
                continue;
            }
            boolean[] reach = new boolean[nnodes];
            int[] frontier = new int[nnodes];
            int nfront = 0;
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) != 0 && sn.njobs.get(r) > 0) {
                    int isf = (int) sn.stationToStateful.get((int) sn.refstat.get(r));
                    int v = isf * K + r;
                    if (!reach[v]) {
                        reach[v] = true;
                        frontier[nfront++] = v;
                    }
                }
            }
            if (nfront == 0) {
                continue;
            }
            while (nfront > 0) {
                int[] next = new int[nnodes];
                int nnext = 0;
                for (int f = 0; f < nfront; f++) {
                    int u = frontier[f];
                    for (int w = 0; w < nnodes; w++) {
                        if (!reach[w] && sn.rt.get(u, w) != 0) {
                            reach[w] = true;
                            next[nnext++] = w;
                        }
                    }
                }
                frontier = next;
                nfront = nnext;
            }
            int n = 0;
            int[] idx = new int[nnodes];
            for (int v = 0; v < nnodes; v++) {
                if (reach[v]) {
                    idx[n++] = v;
                }
            }
            Matrix sub = new Matrix(n, n);
            boolean[] routed = new boolean[n];
            for (int a = 0; a < n; a++) {
                for (int w = 0; w < nnodes; w++) {
                    if (sn.rt.get(idx[a], w) != 0) {
                        routed[a] = true;
                        break;
                    }
                }
                for (int b = 0; b < n; b++) {
                    if (sn.rt.get(idx[a], idx[b]) != 0) {
                        sub.set(a, b, 1.0);
                    }
                }
            }
            DirectedGraph.SCCResult scc = new DirectedGraph(sub).stronglyconncomp();
            int nclosed = 0;
            for (int s = 0; s < scc.recurrent.length; s++) {
                if (!scc.recurrent[s]) {
                    continue;
                }
                for (int a = 0; a < n; a++) {
                    if (scc.I[a] == s + 1 && routed[a]) {
                        nclosed++;
                        break;
                    }
                }
            }
            if (nclosed > 1) {
                return String.format("Chain %d splits into %d closed sets of (station,class) pairs that jobs "
                        + "cannot move between, so each set holds a population fixed by the initial state, "
                        + "while a chain is a set of classes whose population is normalized over all of them. "
                        + "A reducible class-switching chain is not supported by the solver; use SolverCTMC, "
                        + "SolverSSA or SolverJMT.", c + 1, nclosed);
            }
        }
        return "";
    }
}
