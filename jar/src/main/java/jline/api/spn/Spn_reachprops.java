package jline.api.spn;

import java.util.ArrayList;
import java.util.List;

import jline.lang.NetworkStruct;

/**
 * Behavioural properties of a generalised stochastic Petri net, read off its
 * reachability graph ({@link Spn_reachgraph}, which honours inhibitor arcs,
 * priorities and immediate precedence).
 *
 * <p>Verdicts are tri-state: 1 holds, 0 fails, -1 undetermined (graph not
 * complete). bounded with the per-level bound (infinite where proven
 * unbounded, NaN where undetermined); deadlockfree with the dead markings;
 * live, per event, L4 liveness (the event labels an edge in every bottom
 * strongly connected component); dead, per event, never fires; reversible,
 * a single bottom component holding m0. A truncated graph still settles some
 * verdicts: a dead marking makes deadlockfree and every live entry 0, and
 * reversible 0 unless it is m0; an event seen firing is not dead.
 *
 * <p>Reference: T. Murata, Proc. IEEE 77(4) (1989), Secs. IV and V-A.
 */
public class Spn_reachprops {

    private Spn_reachprops() {}

    /** The behavioural verdicts. */
    public static class SpnReachProps {
        public String status;
        public int nstates;
        public int bounded;
        public double[] bound;
        public int deadlockfree;
        /** Indices (0-based) into graph.M of the dead markings found. */
        public int[] deadlocks;
        public long[][] deadmarkings;
        public int[] live;
        public int[] dead;
        public int reversible;
        /** Number of bottom strongly connected components, -1 when incomplete. */
        public int nbscc;
        public Spn_reachgraph.SpnReachGraph graph;
    }

    public static SpnReachProps spn_reachprops(NetworkStruct sn) {
        return spn_reachprops(sn, null, Spn_reachgraph.DEFAULT_MAXSTATES);
    }

    public static SpnReachProps spn_reachprops(NetworkStruct sn, double[] init) {
        return spn_reachprops(sn, init, Spn_reachgraph.DEFAULT_MAXSTATES);
    }

    /**
     * Behavioural properties of a net.
     *
     * @param sn a NetworkStruct of a closed model holding Places and Transitions
     * @param init initial tokens per place level, as in {@link Spn_siphons}
     * @param maxstates maximum number of stored markings
     * @return the verdicts
     */
    public static SpnReachProps spn_reachprops(NetworkStruct sn, double[] init, int maxstates) {
        Spn_reachgraph.SpnReachGraph g = Spn_reachgraph.spn_reachgraph(sn, init, maxstates);
        SpnNet net = SpnNet.build(sn, "spn_reachprops");
        int ns = g.M.length;
        int E = net.E;
        int n = net.n;
        List<Integer> dl = new ArrayList<Integer>();
        for (int s = 0; s < ns; s++) {
            boolean[] f = net.fireable(g.M[s]);
            boolean any = false;
            for (int e = 0; e < E; e++) {
                any = any || f[e];
            }
            if (!any) {
                dl.add(Integer.valueOf(s));
            }
        }
        boolean[] fired = new boolean[E];
        for (int r = 0; r < g.E.length; r++) {
            fired[g.E[r][2]] = true;
        }
        SpnReachProps rp = new SpnReachProps();
        rp.graph = g;
        rp.status = g.status;
        rp.nstates = ns;
        rp.deadlocks = new int[dl.size()];
        rp.deadmarkings = new long[dl.size()][];
        for (int i = 0; i < dl.size(); i++) {
            rp.deadlocks[i] = dl.get(i).intValue();
            rp.deadmarkings[i] = g.M[rp.deadlocks[i]].clone();
        }
        rp.bound = new double[n];
        rp.live = new int[E];
        rp.dead = new int[E];
        if (g.status.equals("complete")) {
            rp.bounded = 1;
            for (int l = 0; l < n; l++) {
                double b = 0;
                for (int s = 0; s < ns; s++) {
                    b = Math.max(b, (double) g.M[s][l]);
                }
                rp.bound[l] = b;
            }
            rp.deadlockfree = dl.isEmpty() ? 1 : 0;
            int[] comp = scc(ns, g.E);
            int nc = 0;
            for (int s = 0; s < ns; s++) {
                nc = Math.max(nc, comp[s] + 1);
            }
            boolean[] bottom = new boolean[nc];
            java.util.Arrays.fill(bottom, true);
            for (int r = 0; r < g.E.length; r++) {
                if (comp[g.E[r][0]] != comp[g.E[r][1]]) {
                    bottom[comp[g.E[r][0]]] = false;
                }
            }
            int nb = 0;
            java.util.Arrays.fill(rp.live, 1);
            for (int c = 0; c < nc; c++) {
                if (!bottom[c]) {
                    continue;
                }
                nb++;
                boolean[] lab = new boolean[E];
                for (int r = 0; r < g.E.length; r++) {
                    if (comp[g.E[r][0]] == c) {
                        lab[g.E[r][2]] = true;
                    }
                }
                for (int e = 0; e < E; e++) {
                    if (!lab[e]) {
                        rp.live[e] = 0;
                    }
                }
            }
            for (int e = 0; e < E; e++) {
                rp.dead[e] = fired[e] ? 0 : 1;
            }
            rp.reversible = (nb == 1 && bottom[comp[0]]) ? 1 : 0;
            rp.nbscc = nb;
        } else {
            rp.bounded = g.status.equals("unbounded") ? 0 : -1;
            for (int l = 0; l < n; l++) {
                rp.bound[l] = g.unboundedlevels[l] ? Double.POSITIVE_INFINITY : Double.NaN;
            }
            if (dl.isEmpty()) {
                rp.deadlockfree = -1;
                java.util.Arrays.fill(rp.live, -1);
                rp.reversible = -1;
            } else {
                rp.deadlockfree = 0;
                java.util.Arrays.fill(rp.live, 0);
                boolean other = false;
                for (int i = 0; i < rp.deadlocks.length; i++) {
                    other = other || rp.deadlocks[i] != 0;
                }
                rp.reversible = other ? 0 : -1;
            }
            for (int e = 0; e < E; e++) {
                rp.dead[e] = fired[e] ? 0 : -1;
            }
            rp.nbscc = -1;
        }
        return rp;
    }

    /** Strongly connected component label per state (iterative Tarjan). */
    static int[] scc(int ns, int[][] Ed) {
        int[] deg = new int[ns + 1];
        for (int r = 0; r < Ed.length; r++) {
            deg[Ed[r][0] + 1]++;
        }
        for (int s = 0; s < ns; s++) {
            deg[s + 1] += deg[s];
        }
        int[] adj = new int[Ed.length];
        int[] fill = deg.clone();
        for (int r = 0; r < Ed.length; r++) {
            adj[fill[Ed[r][0]]++] = Ed[r][1];
        }
        int[] index = new int[ns];
        int[] low = new int[ns];
        int[] comp = new int[ns];
        boolean[] onStack = new boolean[ns];
        java.util.Arrays.fill(index, -1);
        int[] stack = new int[ns];
        int sp = 0;
        int[] callV = new int[ns];
        int[] callI = new int[ns];
        int idx = 0;
        int nc = 0;
        for (int root = 0; root < ns; root++) {
            if (index[root] >= 0) {
                continue;
            }
            int top = 0;
            callV[0] = root;
            callI[0] = deg[root];
            index[root] = low[root] = idx++;
            stack[sp++] = root;
            onStack[root] = true;
            while (top >= 0) {
                int v = callV[top];
                if (callI[top] < deg[v + 1]) {
                    int w = adj[callI[top]++];
                    if (index[w] < 0) {
                        index[w] = low[w] = idx++;
                        stack[sp++] = w;
                        onStack[w] = true;
                        top++;
                        callV[top] = w;
                        callI[top] = deg[w];
                    } else if (onStack[w]) {
                        low[v] = Math.min(low[v], index[w]);
                    }
                } else {
                    if (low[v] == index[v]) {
                        int w;
                        do {
                            w = stack[--sp];
                            onStack[w] = false;
                            comp[w] = nc;
                        } while (w != v);
                        nc++;
                    }
                    top--;
                    if (top >= 0) {
                        int u = callV[top];
                        low[u] = Math.min(low[u], low[v]);
                    }
                }
            }
        }
        return comp;
    }
}
