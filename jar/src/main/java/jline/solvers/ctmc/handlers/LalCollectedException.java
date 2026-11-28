package jline.solvers.ctmc.handlers;

/**
 * Thrown by {@link Solver_ctmc} once it has filled a {@link LalCollect} sink
 * with {@code stop} set: the LAL embedding needs the generator's arcs, not a
 * solution (Python {@code CollectedForLAL}).
 */
public final class LalCollectedException extends RuntimeException {
    private static final long serialVersionUID = 1L;

    public LalCollectedException() {
        super("LAL collected the CTMC generator arcs");
    }
}
