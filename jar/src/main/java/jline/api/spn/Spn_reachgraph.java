package jline.api.spn;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;

/**
 * Untimed reachability graph of a generalised stochastic Petri net, over the
 * markings of the place levels.
 *
 * <p>Built breadth-first from m0 under the GSPN firing rules of LINE's
 * simulator: an event is enabled when every input level holds its pre
 * multiplicity and no inhibitor threshold is reached; when an IMMEDIATE event
 * is enabled only the enabled immediate events of the highest firing priority
 * may fire (the marking is vanishing), otherwise every enabled timed event
 * may. Markings are numbered in discovery order, successors in event order,
 * so the numbering matches the other codebases.
 *
 * <p>status is "complete"; "unbounded" when a new marking strictly covers a
 * BFS ancestor in a MONOTONE net (no inhibitor arc, immediate precedence or
 * priority), which proves the levels where it grows (unboundedlevels)
 * unbounded and stops the search; or "cap" when maxstates markings were
 * stored and another was found. A queueing place is refused.
 *
 * <p>References: T. Murata, Proc. IEEE 77(4) (1989), Sec. V-A; B.R. Haverkort,
 * Performance of Computer Communication Systems, Wiley, 1998, Ch. 14.
 */
public class Spn_reachgraph {

    private Spn_reachgraph() {}

    /** Default cap on the stored markings. */
    public static final int DEFAULT_MAXSTATES = 100000;

    /** The reachability graph. */
    public static class SpnReachGraph {
        public int[] places;
        public int[] transitions;
        public int[] modes;
        /** M[s][l]: tokens on level l in marking s (discovery order, 0 is m0). */
        public long[][] M;
        /** E[r] = {from, to, event}, all 0-based. */
        public int[][] E;
        /** True where no immediate event may fire. */
        public boolean[] tangible;
        /** "complete", "unbounded" or "cap". */
        public String status;
        /** Levels proven unbounded (status "unbounded" only). */
        public boolean[] unboundedlevels;
        public long[] m0;
    }

    public static SpnReachGraph spn_reachgraph(NetworkStruct sn) {
        return spn_reachgraph(sn, null, DEFAULT_MAXSTATES);
    }

    public static SpnReachGraph spn_reachgraph(NetworkStruct sn, double[] init) {
        return spn_reachgraph(sn, init, DEFAULT_MAXSTATES);
    }

    /**
     * The reachability graph.
     *
     * @param sn a NetworkStruct of a closed model holding Places and Transitions
     * @param init initial tokens per place level, as in {@link Spn_siphons}
     * @param maxstates maximum number of stored markings
     * @return the graph
     */
    public static SpnReachGraph spn_reachgraph(NetworkStruct sn, double[] init, int maxstates) {
        SpnNet net = SpnNet.build(sn, "spn_reachgraph");
        for (int pp = 0; pp < net.places.length; pp++) {
            int ist = (int) sn.nodeToStation.get(net.places[pp]);
            if (ist >= 0 && sn.stations != null && ist < sn.stations.size()) {
                SchedStrategy sc = sn.sched.get(sn.stations.get(ist));
                if (sc != null && sc != SchedStrategy.INF) {
                    throw new LineUnsupportedException(ErrorId.unsupported("QueueingPlace"),
                            "spn_reachgraph: place " + sn.nodenames.get(net.places[pp])
                            + " is a QUEUEING place (scheduling " + sc + "): its embedded "
                            + "service is state that the marking does not carry");
                }
            }
        }
        long[] m0 = SpnNet.initMarking(sn, net, init, "spn_reachgraph");
        return explore(net, m0, maxstates);
    }

    static SpnReachGraph explore(SpnNet net, long[] m0, int maxstates) {
        int n = net.n;
        boolean monotone = net.monotone();
        List<long[]> M = new ArrayList<long[]>();
        List<Integer> parent = new ArrayList<Integer>();
        List<int[]> Ed = new ArrayList<int[]>();
        Map<String, Integer> key = new HashMap<String, Integer>();
        M.add(m0.clone());
        parent.add(Integer.valueOf(-1));
        key.put(keyOf(m0), Integer.valueOf(0));
        String status = "complete";
        boolean[] unb = new boolean[n];
        int head = 0;
        while (head < M.size() && status.equals("complete")) {
            long[] m = M.get(head);
            boolean[] f = net.fireable(m);
            for (int e = 0; e < net.E && status.equals("complete"); e++) {
                if (!f[e]) {
                    continue;
                }
                long[] mp = new long[n];
                for (int l = 0; l < n; l++) {
                    mp[l] = m[l] - net.pre[l][e] + net.post[l][e];
                }
                String k = keyOf(mp);
                Integer seen = key.get(k);
                if (seen != null) {
                    Ed.add(new int[]{head, seen.intValue(), e});
                    continue;
                }
                if (M.size() >= maxstates) {
                    status = "cap";
                    break;
                }
                int ns = M.size();
                M.add(mp);
                parent.add(Integer.valueOf(head));
                key.put(k, Integer.valueOf(ns));
                Ed.add(new int[]{head, ns, e});
                if (monotone) {
                    int a = head;
                    while (a >= 0) {
                        long[] ma = M.get(a);
                        boolean le = true;
                        boolean lt = false;
                        for (int l = 0; l < n; l++) {
                            le = le && ma[l] <= mp[l];
                            lt = lt || ma[l] < mp[l];
                        }
                        if (le && lt) {
                            for (int l = 0; l < n; l++) {
                                unb[l] = mp[l] > ma[l];
                            }
                            status = "unbounded";
                            break;
                        }
                        a = parent.get(a).intValue();
                    }
                }
            }
            head++;
        }
        SpnReachGraph g = new SpnReachGraph();
        g.places = net.places.clone();
        g.transitions = net.transitions.clone();
        g.modes = net.modes.clone();
        g.M = M.toArray(new long[M.size()][]);
        g.E = Ed.toArray(new int[Ed.size()][]);
        g.tangible = new boolean[g.M.length];
        for (int s = 0; s < g.M.length; s++) {
            boolean[] f = net.fireable(g.M[s]);
            boolean t = true;
            for (int e = 0; e < net.E; e++) {
                if (f[e] && net.immediate[e]) {
                    t = false;
                }
            }
            g.tangible[s] = t;
        }
        g.status = status;
        g.unboundedlevels = unb;
        g.m0 = m0.clone();
        return g;
    }

    private static String keyOf(long[] m) {
        StringBuilder sb = new StringBuilder();
        for (int l = 0; l < m.length; l++) {
            sb.append(m[l]).append(',');
        }
        return sb.toString();
    }
}
