package jline.api.spn;

import jline.lang.NetworkStruct;

/**
 * Minimal-support semi-positive T-invariants of a stochastic Petri net.
 *
 * <p>A T-invariant is a non-negative integer right null vector of the incidence
 * matrix, C x = 0: a firing sequence whose event counts are x returns the net
 * to the marking it started from, whenever it can be fired. They are computed
 * with the Farkas algorithm of {@link Spn_sinvariants} on C' (one row per
 * event). Events are the (transition, mode) pairs in node order. The
 * invariants are STRUCTURAL: inhibitor arcs, firing priorities and immediate
 * precedence are ignored.
 *
 * <p>References: J. Martinez, M. Silva, "A simple and fast algorithm to obtain
 * all invariants of a generalised Petri net", 1982; T. Murata, "Petri nets:
 * properties, analysis and applications", Proc. IEEE 77(4) (1989), Sec. VII.
 */
public class Spn_tinvariants {

    private Spn_tinvariants() {}

    /** The T-invariant basis of a net, in event coordinates. */
    public static class SpnTInvariants {
        /** Node index (0-based) of the transition of each event. */
        public int[] transitions;
        /** Mode index (0-based) of each event. */
        public int[] modes;
        /** X[i][e]: firing count of event e in minimal-support invariant i. */
        public long[][] X;
    }

    /**
     * Minimal-support T-invariants.
     *
     * @param sn a NetworkStruct of a closed model holding Places and Transitions
     * @return the invariant basis
     */
    public static SpnTInvariants spn_tinvariants(NetworkStruct sn) {
        SpnNet net = SpnNet.build(sn, "spn_tinvariants");
        SpnTInvariants out = new SpnTInvariants();
        out.transitions = net.transitions.clone();
        out.modes = net.modes.clone();
        out.X = SpnNet.farkas(SpnNet.transpose(net.C, net.n, net.E));
        return out;
    }
}
