package jline.api.sn;

import jline.lang.NetworkStruct;
import jline.util.matrix.Matrix;

import java.util.Map;

public final class SnGetRefstatChain {
    private SnGetRefstatChain() {}

    /**
     * Returns the visit-normalization anchor station of each chain.
     *
     * <p>Classes within a chain may each declare their own reference station: the
     * station at which that class's throughput X(k) and cycle time C(k) are
     * observed. Chain-level quantities, by contrast, need a single station to
     * gauge the chain visit ratios against, because Vchain is defined only up to
     * a scale factor. This function fixes that gauge, so that every consumer of
     * Vchain, Lchain and Xchain agrees on where the chain is being measured.
     *
     * <p>The anchor is the reference class's station when the chain declares a
     * reference class ({@code sn.refclass(c) >= 0}), and otherwise the station of
     * the chain's first class. Per-station metrics (Q, U, R, T) are invariant to
     * this choice; the chain system throughput Xchain and cycle time Cchain are
     * reported at it. Twin of MATLAB {@code sn_get_refstat_chain}.
     *
     * @param sn network structure
     * @return (nchains x 1) matrix of 0-based anchor station indices, -1 for an empty chain
     */
    public static Matrix snGetRefstatChain(NetworkStruct sn) {
        return snGetRefstatChain(sn, sn.inchain);
    }

    /**
     * Returns the visit-normalization anchor station of each chain, for the given
     * chain membership.
     *
     * @param sn      network structure
     * @param inchain 0-based class indices of each chain (row matrices); defaults to sn.inchain when null
     * @return (nchains x 1) matrix of 0-based anchor station indices, -1 for an empty chain
     * @see #snGetRefstatChain(NetworkStruct)
     */
    public static Matrix snGetRefstatChain(NetworkStruct sn, Map<Integer, Matrix> inchain) {
        if (inchain == null) {
            inchain = sn.inchain;
        }
        int C = inchain.size();
        Matrix refstatchain = new Matrix(C, 1);
        for (int c = 0; c < C; c++) {
            Matrix inchain_c = inchain.get(c);
            if (inchain_c == null || inchain_c.isEmpty()) {
                refstatchain.set(c, 0, -1);
                continue;
            }
            if (sn.refclass != null && sn.refclass.length() > c && sn.refclass.get(c) >= 0) {
                refstatchain.set(c, 0, sn.refstat.get((int) sn.refclass.get(c), 0));
            } else {
                refstatchain.set(c, 0, sn.refstat.get((int) inchain_c.get(0), 0));
            }
        }
        return refstatchain;
    }
}
