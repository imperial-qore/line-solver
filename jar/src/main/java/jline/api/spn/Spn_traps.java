package jline.api.spn;

import jline.lang.NetworkStruct;

/**
 * All minimal traps of a stochastic Petri net, and which of them m0 marks.
 *
 * <p>A trap is a non-empty set Q of place levels with Q* contained in *Q: a
 * marked trap stays marked. The minimal traps are the minimal siphons of the
 * reversed net, enumerated by the branch and bound of {@link Spn_siphons}
 * with the same exponential worst case. Inhibitor arcs, priorities and
 * immediate precedence are ignored.
 *
 * <p>Reference: T. Murata, Proc. IEEE 77(4) (1989), Sec. VI-B.
 */
public class Spn_traps {

    private Spn_traps() {}

    /** The minimal traps, in level coordinates. */
    public static class SpnTraps {
        /** Node indices (0-based) of the places, in level order. */
        public int[] places;
        /** Q[i][l]: 1 when level l is in minimal trap i (size, then lexicographic order). */
        public int[][] Q;
        /** True where m0 puts a token in the trap. */
        public boolean[] marked;
        /** The initial marking. */
        public long[] m0;
    }

    public static SpnTraps spn_traps(NetworkStruct sn) {
        return spn_traps(sn, null);
    }

    /**
     * Minimal traps.
     *
     * @param sn a NetworkStruct of a closed model holding Places and Transitions
     * @param init initial tokens per place level, as in {@link Spn_siphons}
     * @return the traps
     */
    public static SpnTraps spn_traps(NetworkStruct sn, double[] init) {
        SpnNet net = SpnNet.build(sn, "spn_traps");
        long[] m0 = SpnNet.initMarking(sn, net, init, "spn_traps");
        boolean[][] L = SpnNet.minSiphons(net.post, net.pre, net.n);
        SpnTraps out = new SpnTraps();
        out.places = net.places.clone();
        out.m0 = m0;
        out.Q = new int[L.length][net.n];
        out.marked = new boolean[L.length];
        for (int i = 0; i < L.length; i++) {
            for (int l = 0; l < net.n; l++) {
                out.Q[i][l] = L[i][l] ? 1 : 0;
                out.marked[i] = out.marked[i] || (L[i][l] && m0[l] > 0);
            }
        }
        return out;
    }
}
