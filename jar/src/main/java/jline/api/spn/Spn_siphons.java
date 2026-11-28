package jline.api.spn;

import jline.lang.NetworkStruct;

/**
 * All minimal siphons of a stochastic Petri net, and Commoner's check that
 * each one contains an initially marked trap.
 *
 * <p>A siphon is a non-empty set S of place levels with *S contained in S*:
 * once empty it stays empty. A trap Q has Q* contained in *Q: once marked it
 * stays marked. Commoner's property (every minimal siphon contains a marked
 * trap) is decided per siphon by marking the largest trap inside it; for the
 * underlying ordinary net it implies deadlock freedom, for an asymmetric-choice
 * net liveness, and for an extended-free-choice net it is equivalent to
 * liveness. Structural: inhibitor arcs, priorities and immediate precedence
 * are ignored.
 *
 * <p>The enumeration is a complete, duplicate-free branch and bound over the
 * levels forced in or out, bounded by the largest siphon inside the allowed
 * levels. Each search node costs O(n^3 E), but the number of minimal siphons
 * can be exponential in n and deciding whether a minimal siphon contains a
 * given place is NP-complete, so the worst case is exponential.
 *
 * <p>References: T. Murata, Proc. IEEE 77(4) (1989), Sec. VI-B; R. Cordone, L.
 * Ferrarini, L. Piroddi, IEEE Trans. SMC-A 35(6) (2005) 844-854.
 */
public class Spn_siphons {

    private Spn_siphons() {}

    /** The minimal siphons, in level coordinates. */
    public static class SpnSiphons {
        /** Node indices (0-based) of the places, in level order. */
        public int[] places;
        /** S[i][l]: 1 when level l is in minimal siphon i (size, then lexicographic order). */
        public int[][] S;
        /** True where the siphon contains a trap marked in m0. */
        public boolean[] trapped;
        /** Every minimal siphon contains a marked trap. */
        public boolean commoner;
        /** The initial marking. */
        public long[] m0;
    }

    public static SpnSiphons spn_siphons(NetworkStruct sn) {
        return spn_siphons(sn, null);
    }

    /**
     * Minimal siphons and Commoner's property.
     *
     * @param sn a NetworkStruct of a closed model holding Places and Transitions
     * @param init initial tokens per place level, place-major; null reads the
     *        marking declared on the Places, and failing that the reference
     *        station populations
     * @return the siphons
     */
    public static SpnSiphons spn_siphons(NetworkStruct sn, double[] init) {
        SpnNet net = SpnNet.build(sn, "spn_siphons");
        long[] m0 = SpnNet.initMarking(sn, net, init, "spn_siphons");
        boolean[][] L = SpnNet.minSiphons(net.pre, net.post, net.n);
        SpnSiphons out = new SpnSiphons();
        out.places = net.places.clone();
        out.m0 = m0;
        out.S = new int[L.length][net.n];
        out.trapped = new boolean[L.length];
        out.commoner = true;
        for (int i = 0; i < L.length; i++) {
            boolean[] Q = SpnNet.maxSiphon(net.post, net.pre, L[i]);
            for (int l = 0; l < net.n; l++) {
                out.S[i][l] = L[i][l] ? 1 : 0;
                out.trapped[i] = out.trapped[i] || (Q[l] && m0[l] > 0);
            }
            out.commoner = out.commoner && out.trapped[i];
        }
        return out;
    }
}
