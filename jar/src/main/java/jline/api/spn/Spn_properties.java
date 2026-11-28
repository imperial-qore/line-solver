package jline.api.spn;

import java.util.List;

import jline.lang.NetworkStruct;

/**
 * Structural and behavioural property analysis of a stochastic Petri net in
 * one call: invariants, siphons and traps, the LP structural checks and net
 * classes, the reachability-graph verdicts, and the liveness conclusions that
 * the net class and Commoner's property license.
 *
 * <p>With STP = every minimal siphon contains a marked trap
 * ({@link Spn_siphons.SpnSiphons#commoner}), the classical results for
 * ORDINARY nets give structdeadlockfree = 1 if the net is ordinary and STP
 * holds; structlive = 1 if the net is asymmetric choice and STP holds, 0 if it
 * is extended free choice and STP fails; -1 (undetermined) otherwise. They are
 * reported only when ignored is empty (no inhibitor arcs, no immediate
 * precedence, no priorities); otherwise both are -1 and the reachability
 * verdicts in reach are the ones to read.
 *
 * <p>References: T. Murata, Proc. IEEE 77(4) (1989) 541-580, Secs. VI and VII;
 * B.R. Haverkort, Performance of Computer Communication Systems, Wiley, 1998,
 * Sec. 14.2.
 */
public class Spn_properties {

    private Spn_properties() {}

    /** All the properties. */
    public static class SpnProperties {
        public long[] m0;
        public List<String> ignored;
        public Spn_sinvariants.SpnInvariants sinv;
        public Spn_tinvariants.SpnTInvariants tinv;
        public Spn_siphons.SpnSiphons siphons;
        public Spn_traps.SpnTraps traps;
        public Spn_structprops.SpnStructProps struct;
        public Spn_reachprops.SpnReachProps reach;
        public boolean commoner;
        public int structdeadlockfree;
        public int structlive;
    }

    public static SpnProperties spn_properties(NetworkStruct sn) {
        return spn_properties(sn, null, Spn_reachgraph.DEFAULT_MAXSTATES);
    }

    public static SpnProperties spn_properties(NetworkStruct sn, double[] init) {
        return spn_properties(sn, init, Spn_reachgraph.DEFAULT_MAXSTATES);
    }

    /**
     * All the properties of a net.
     *
     * @param sn a NetworkStruct of a closed model holding Places and Transitions
     * @param init initial tokens per place level, as in {@link Spn_siphons}
     * @param maxstates maximum number of stored markings
     * @return the properties
     */
    public static SpnProperties spn_properties(NetworkStruct sn, double[] init, int maxstates) {
        SpnNet net = SpnNet.build(sn, "spn_properties");
        long[] m0 = SpnNet.initMarking(sn, net, init, "spn_properties");
        double[] m0d = SpnNet.toDouble(m0);
        SpnProperties pr = new SpnProperties();
        pr.m0 = m0;
        pr.ignored = net.ignored;
        pr.sinv = Spn_sinvariants.spn_sinvariants(sn, m0d);
        pr.tinv = Spn_tinvariants.spn_tinvariants(sn);
        pr.siphons = Spn_siphons.spn_siphons(sn, m0d);
        pr.traps = Spn_traps.spn_traps(sn, m0d);
        pr.struct = Spn_structprops.spn_structprops(sn);
        pr.reach = Spn_reachprops.spn_reachprops(sn, m0d, maxstates);
        pr.commoner = pr.siphons.commoner;
        pr.structdeadlockfree = -1;
        pr.structlive = -1;
        if (net.ignored.isEmpty()) {
            if (pr.struct.ordinary && pr.commoner) {
                pr.structdeadlockfree = 1;
            }
            if (pr.struct.asymmetric && pr.commoner) {
                pr.structlive = 1;
            } else if (pr.struct.efc && !pr.commoner) {
                pr.structlive = 0;
            }
        }
        return pr;
    }
}
