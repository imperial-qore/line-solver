package jline.solvers.ctmc.handlers;

import jline.lang.NetworkStruct;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.List;

/**
 * Internal sink through which {@link Solver_ctmc} hands the per-event arcs of
 * its sync-action generator to the LAL embedding of a Network
 * ({@code jline.lang.lal.EmbeddedNetwork}), the Java twin of the Python
 * {@code collect} dict of {@code _build_generator_sync}. It is NOT a solver
 * option and has no {@code options.config} key: SolverCTMC carries it only
 * when the embedding sets it, and nothing else changes when it is absent.
 *
 * <p>A network with a finite capacity region is built by
 * {@link Solver_ctmc_fcr_waitq}, whose arcs are reported one event per (action,
 * outcome) instead, labelled with the arrivals that happened on them.
 *
 * <p>The sink is filled after the vanishing-row purge, so the arcs reproduce
 * exactly the generator SolverCTMC complements: one {@link EventArcs} per
 * ordinary synchronization (its {@code Dfilt}), the true-BAS become-blocked
 * arcs (no event of their own), one per Petri-net global synchronization
 * ({@code sn.gsync}, every firing, not only the completions) and one per fork
 * firing ({@code sn.fjsync}), one per BMAP batch outcome (its Source DEP once
 * per job, one passive record per job; {@link Solver_ctmc_bmap}), each with its
 * immediate flag; plus the vanishing
 * rows, the state space and the index of the initial state. When
 * {@link #stop} is set the solve ends with a {@link LalCollectedException}.
 */
public final class LalCollect {

    /** Arcs of one event, with the LINE records of its participants. */
    public static final class EventArcs {
        /** Rate matrix over the enumerated states. */
        public final Matrix matrix;
        /** Active records: {@code jline.lang.Event}, {@code jline.lang.ModeEvent} or {@code jline.lang.FJSync}. */
        public final List<Object> actives;
        /**
         * Passive records: {@code jline.lang.Event}, {@code jline.lang.ModeEvent} or a
         * {@link RegionArrival} (a parked or released job of a finite capacity region,
         * or a lost member of a BMAP batch).
         */
        public final List<Object> passives;
        public final boolean immediate;

        public EventArcs(Matrix matrix, List<Object> actives, List<Object> passives, boolean immediate) {
            this.matrix = matrix;
            this.actives = actives;
            this.passives = passives;
            this.immediate = immediate;
        }
    }

    /** End the solve once the sink is filled. */
    public boolean stop = true;
    /** True once the generator builder filled the sink. */
    public boolean filled;
    public final List<EventArcs> events = new ArrayList<EventArcs>();
    /** Vanishing rows SolverCTMC eliminates by stochastic complementation (gap rows included). */
    public final List<Integer> vanishing = new ArrayList<Integer>();
    /** The private struct the builder read, with its per-node state spaces. */
    public NetworkStruct sn;
    public Matrix stateSpace;
    public Matrix stateSpaceHashed;
    /** Index of the initial state in the enumerated space, or -1 when it is not found. */
    public int initialIndex = -1;
}
