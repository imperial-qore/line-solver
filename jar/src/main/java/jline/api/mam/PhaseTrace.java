/**
 * @file Phase walk recorder for Markovian samplers
 *
 * Records the sojourns of the underlying CTMC visited while a Markovian sampler
 * (MAP, PH-type renewal, MMAP, BMAP) draws one inter-event time. It lets a
 * simulator report the phase of a process at any instant inside an interval
 * that was drawn in one shot, without consuming any extra random draw: the
 * samplers fill it from the walk they already perform.
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import java.util.Arrays;

/**
 * Ordered list of (phase, holding time) sojourns, 0-based phases.
 *
 * <p>The sojourns of one draw sum to the drawn total (up to floating-point
 * summation order: the samplers accumulate the same holding times into the
 * total in the same order, so {@link #total()} equals the returned sample
 * exactly). {@link #exitPhase()} is the phase the process enters at the
 * absorbing (D1) transition, i.e. the phase the NEXT draw of a stateful sampler
 * starts from; it is -1 when the draw did not record one.</p>
 */
public final class PhaseTrace {
    private int[] phase = new int[8];
    private double[] dt = new double[8];
    private int n = 0;
    private int exitPhase = -1;

    /** Empties the trace, keeping its storage. */
    public void clear() {
        n = 0;
        exitPhase = -1;
    }

    /** Appends one sojourn of length {@code holding} in 0-based {@code ph}. */
    public void add(int ph, double holding) {
        if (n == phase.length) {
            phase = Arrays.copyOf(phase, 2 * n);
            dt = Arrays.copyOf(dt, 2 * n);
        }
        phase[n] = ph;
        dt[n] = holding;
        n++;
    }

    /** Sets the phase entered by the absorbing transition. */
    public void setExitPhase(int ph) {
        this.exitPhase = ph;
    }

    public int exitPhase() {
        return exitPhase;
    }

    public int size() {
        return n;
    }

    public int phase(int i) {
        return phase[i];
    }

    public double holding(int i) {
        return dt[i];
    }

    /** Sum of the recorded holding times, accumulated in recording order. */
    public double total() {
        double s = 0.0;
        for (int i = 0; i < n; i++) {
            s += dt[i];
        }
        return s;
    }

    /** Deep copy, so a sampler can reuse its scratch trace. */
    public PhaseTrace copy() {
        PhaseTrace c = new PhaseTrace();
        c.phase = Arrays.copyOf(phase, Math.max(n, 1));
        c.dt = Arrays.copyOf(dt, Math.max(n, 1));
        c.n = n;
        c.exitPhase = exitPhase;
        return c;
    }
}
