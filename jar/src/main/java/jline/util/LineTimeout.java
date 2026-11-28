package jline.util;

import jline.io.ErrorId;
import jline.io.LineNumericalException;

/**
 * Cooperative wall-clock budget for one solve (port of MATLAB lineTimeoutArm /
 * lineTimeoutExceeded / lineTimeoutTripped / lineTimeoutTrip).
 *
 * <p>The budget lives on a PER-THREAD deadline stack, so two solvers running
 * concurrently on different threads never see each other's deadline, and a
 * nested or composite solve draws on its caller's budget instead of
 * restarting it:
 * <ul>
 *   <li>{@link #arm(double)} pushes a frame whose deadline is the EARLIER of
 *       the own budget and the enclosing frame's deadline (an inner solve can
 *       tighten the budget but never extend it), and returns a {@link Scope}
 *       that pops it on {@code close()} (use try-with-resources);</li>
 *   <li>an infinite own budget with no enclosing frame pushes nothing;</li>
 *   <li>{@link #exceeded()} is the checkpoint: true when the top frame's
 *       deadline has passed, and it marks that frame TRIPPED;</li>
 *   <li>a tripped frame passes the mark to its parent when it pops, so an
 *       enclosing composite (AUTO, LN, ENV) sees that an inner solve stopped
 *       early.</li>
 * </ul>
 * The result flag ({@code SolverResult.timedOut}) is taken from the tripped
 * latch, never from "elapsed &gt; budget": a run that completed its loop and
 * then overran while post-processing is a complete result.
 *
 * <p>Deep utilities with no options argument (multichoose, the state-space
 * generators) call {@link #checkpoint(String)}, which throws
 * {@code LINE:numerical:Timeout}, since a partially enumerated state space
 * would silently yield wrong results.
 *
 * <p>Worker threads do not inherit the stack: a pool captures
 * {@link #current()} on the submitting thread and each task arms it with
 * {@link #arm(Deadline)}; the submitter calls {@link #trip()} when a task
 * reports it stopped on the budget.
 *
 * <p>Clock comparisons use {@code now - deadline > 0}, which is correct
 * across a {@link System#nanoTime()} wrap-around.
 */
public final class LineTimeout {

    /** An absolute deadline, transferable to worker threads. */
    public static final class Deadline {
        private final long deadlineNanos;

        private Deadline(long deadlineNanos) {
            this.deadlineNanos = deadlineNanos;
        }

        /** Seconds left before this deadline (negative once it has passed). */
        public double remaining() {
            return (deadlineNanos - System.nanoTime()) / 1e9;
        }
    }

    private static final class Frame {
        final long deadlineNanos;
        final Frame parent;
        boolean tripped;

        Frame(long deadlineNanos, Frame parent) {
            this.deadlineNanos = deadlineNanos;
            this.parent = parent;
        }
    }

    /** The frame a {@link #arm} call pushed; closing it pops the frame. */
    public static final class Scope implements AutoCloseable {
        private final Frame frame; // null: nothing was pushed
        private final double budget;
        private boolean closed;
        private boolean trippedAtClose;

        private Scope(Frame frame, double budget) {
            this.frame = frame;
            this.budget = budget;
        }

        /** True when a frame was pushed, i.e. a finite budget is in force. */
        public boolean isArmed() {
            return frame != null;
        }

        /** The own budget passed to {@link #arm(double)}, in seconds. */
        public double budget() {
            return budget;
        }

        /** True when a checkpoint of this frame (or of a frame nested in it) fired. */
        public boolean tripped() {
            if (frame == null) {
                return false;
            }
            return closed ? trippedAtClose : frame.tripped;
        }

        @Override
        public void close() {
            if (closed) {
                return;
            }
            closed = true;
            if (frame == null) {
                return;
            }
            Frame top = TOP.get();
            // Unwind every frame down to and including ours, ORing their marks
            // (an inner scope that was never closed still reports its stop).
            boolean anyTripped = false;
            Frame f = top;
            while (f != null && f != frame) {
                anyTripped |= f.tripped;
                f = f.parent;
            }
            if (f == null) {
                // our frame is no longer on this thread's stack: already unwound
                trippedAtClose = frame.tripped;
                return;
            }
            anyTripped |= frame.tripped;
            frame.tripped = anyTripped;
            trippedAtClose = anyTripped;
            if (frame.parent != null) {
                if (anyTripped) {
                    frame.parent.tripped = true;
                }
                TOP.set(frame.parent);
            } else {
                TOP.remove();
            }
        }
    }

    private static final ThreadLocal<Frame> TOP = new ThreadLocal<Frame>();
    private static final ThreadLocal<int[]> TOCHK = new ThreadLocal<int[]>() {
        @Override
        protected int[] initialValue() {
            return new int[1];
        }
    };

    /** Largest budget represented exactly; longer budgets are clamped (~146 years). */
    private static final long MAX_BUDGET_NANOS = Long.MAX_VALUE / 2;

    private LineTimeout() {
    }

    /**
     * Arm a budget of {@code budgetSeconds} for the calling solve. The frame
     * holds the earlier of this budget and the enclosing frame's deadline. A
     * non-finite or non-positive budget pushes a frame only when an enclosing
     * frame exists (sharing its deadline, with its own tripped latch).
     */
    public static Scope arm(double budgetSeconds) {
        Frame parent = TOP.get();
        boolean own = !(Double.isInfinite(budgetSeconds) || Double.isNaN(budgetSeconds) || budgetSeconds <= 0);
        if (!own && parent == null) {
            return new Scope(null, budgetSeconds);
        }
        long now = System.nanoTime();
        long deadline;
        if (own) {
            double nanos = budgetSeconds * 1e9;
            long b = nanos >= MAX_BUDGET_NANOS ? MAX_BUDGET_NANOS : (long) nanos;
            deadline = now + b;
            if (parent != null && deadline - parent.deadlineNanos > 0) {
                deadline = parent.deadlineNanos;
            }
        } else {
            deadline = parent.deadlineNanos;
        }
        Frame f = new Frame(deadline, parent);
        TOP.set(f);
        return new Scope(f, budgetSeconds);
    }

    /**
     * Arm a deadline captured on another thread (see {@link #current()}).
     * A null deadline behaves as an infinite budget.
     */
    public static Scope arm(Deadline d) {
        if (d == null) {
            return arm(Double.POSITIVE_INFINITY);
        }
        Frame parent = TOP.get();
        long deadline = d.deadlineNanos;
        if (parent != null && deadline - parent.deadlineNanos > 0) {
            deadline = parent.deadlineNanos;
        }
        Frame f = new Frame(deadline, parent);
        TOP.set(f);
        return new Scope(f, d.remaining());
    }

    /** The armed deadline of this thread, or null when no budget is armed. */
    public static Deadline current() {
        Frame f = TOP.get();
        return f == null ? null : new Deadline(f.deadlineNanos);
    }

    /** True when a budget is armed on this thread. */
    public static boolean isArmed() {
        return TOP.get() != null;
    }

    /** Seconds left in the armed budget; +Inf when none is armed (may be negative). */
    public static double remaining() {
        Frame f = TOP.get();
        if (f == null) {
            return Double.POSITIVE_INFINITY;
        }
        return (f.deadlineNanos - System.nanoTime()) / 1e9;
    }

    /**
     * Checkpoint: true when the armed deadline has passed, in which case the
     * top frame is marked tripped. False when no budget is armed.
     */
    public static boolean exceeded() {
        Frame f = TOP.get();
        if (f == null) {
            return false;
        }
        if (System.nanoTime() - f.deadlineNanos > 0) {
            f.tripped = true;
            return true;
        }
        return false;
    }

    /**
     * Amortised checkpoint for tight loops: reads the clock once every
     * {@code stride} calls on this thread.
     */
    public static boolean exceeded(int stride) {
        if (TOP.get() == null) {
            return false;
        }
        int[] c = TOCHK.get();
        if (++c[0] >= stride) {
            c[0] = 0;
            return exceeded();
        }
        return false;
    }

    /** True when the top frame was tripped by a checkpoint or by {@link #trip()}. */
    public static boolean tripped() {
        Frame f = TOP.get();
        return f != null && f.tripped;
    }

    /**
     * Mark the top frame tripped without reading the clock: used when an
     * engine handed the remaining budget (a subprocess, a worker thread)
     * reports that it stopped on it. No-op when no budget is armed.
     */
    public static void trip() {
        Frame f = TOP.get();
        if (f != null) {
            f.tripped = true;
        }
    }

    /** The {@code LINE:numerical:Timeout} exception, with the given message. */
    public static LineNumericalException timeoutError(String message) {
        return new LineNumericalException(ErrorId.numerical("Timeout"), message);
    }

    /** The error id this class raises: {@code LINE:numerical:Timeout}. */
    public static final String TIMEOUT_ID = "LINE:numerical:Timeout";

    /**
     * True when {@code t}, or any throwable in its cause chain, is a
     * {@code LINE:numerical:Timeout}. A timeout is final: a caller with a
     * fallback (another engine, another AUTO candidate) must not retry.
     */
    public static boolean isTimeout(Throwable t) {
        int depth = 0;
        while (t != null && depth++ < 64) {
            if (t instanceof jline.io.LineException
                    && TIMEOUT_ID.equals(((jline.io.LineException) t).getIdentifier())) {
                return true;
            }
            if (t.getCause() == t) {
                break;
            }
            t = t.getCause();
        }
        return false;
    }

    /**
     * Non-amortised checkpoint for computations that have no valid partial
     * result: throws {@code LINE:numerical:Timeout} when the budget has run out.
     */
    public static void check(String context) {
        if (exceeded()) {
            throw timeoutError(context + " exceeded the wall-clock time budget (options.timeout).");
        }
    }

    /**
     * Amortised checkpoint for hot loops with no valid partial result: polls
     * the clock once every 256 calls and throws {@code LINE:numerical:Timeout}
     * when the armed deadline has passed. The stride is low because callers
     * do heavy matrix work between calls (multichoose concatenations), so a
     * large stride overshoots the budget by minutes.
     */
    public static void checkpoint(String context) {
        if (exceeded(256)) {
            throw timeoutError(context + " exceeded the wall-clock time budget (options.timeout).");
        }
    }

    /**
     * The JSIM {@code -maxtime} / CLI seconds for the remaining budget,
     * rounded up and at least 1; -1 when no budget is armed.
     */
    public static long remainingCeilSeconds() {
        double r = remaining();
        if (Double.isInfinite(r)) {
            return -1L;
        }
        return Math.max(1L, (long) Math.ceil(r));
    }
}
