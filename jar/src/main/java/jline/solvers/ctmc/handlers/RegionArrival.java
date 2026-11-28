package jline.solvers.ctmc.handlers;

import jline.lang.constant.EventType;

/**
 * An arrival record of an arc that the LAL collect ({@link LalCollect}) labels
 * with the events that actually happened on it (Python {@code RegionArrival}).
 *
 * <p>The finite capacity region generator ({@link Solver_ctmc_fcr_waitq})
 * settles each sync action into one of several outcomes: the action's passive
 * arrival is admitted into the region, or the job is {@link #parked} in the
 * region's waiting queue (WAITQ) or destroyed (DROP) and arrives nowhere; and a
 * transition that frees capacity {@link #released} the head-of-line jobs it let
 * in, each an arrival at its destination. A BMAP batch arc
 * ({@link Solver_ctmc_bmap}) uses the same records: a batch member that its
 * destination refuses is parked (lost, arriving nowhere). The fields mirror the
 * passive part of a sync record, so the embedding reads it the same way.
 */
public final class RegionArrival {
    /** Destination node of the arrival. */
    public final int node;
    /** Class the job arrives in. */
    public final int jobClass;
    /** Routing probability of the sync it stands for, or NaN when it has none (a release). */
    public final double prob;
    /** The job was refused (parked or destroyed) and arrived nowhere. */
    public final boolean parked;
    /** A head-of-line job let into the region by the arc. */
    public final boolean released;

    public RegionArrival(int node, int jobClass, boolean parked, boolean released, double prob) {
        this.node = node;
        this.jobClass = jobClass;
        this.parked = parked;
        this.released = released;
        this.prob = prob;
    }

    /** Always {@link EventType#ARV}. */
    public EventType getEvent() {
        return EventType.ARV;
    }
}
