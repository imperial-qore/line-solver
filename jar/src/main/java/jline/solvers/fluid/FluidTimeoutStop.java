/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.fluid;

import jline.util.LineTimeout;
import odesolver.StepStopCondition;
import org.apache.commons.math3.ode.FirstOrderIntegrator;
import org.apache.commons.math3.ode.events.EventHandler;

/**
 * Halts a fluid ODE integration on the wall-clock time budget
 * ({@code options.timeout}, armed by the solver's runAnalyzer through
 * {@link LineTimeout}). It is the JAR counterpart of MATLAB's
 * {@code lineTimeoutOutputFcn}: the integration stops at the first accepted
 * step past the deadline and keeps the path integrated so far, exactly as it
 * stops at the horizon, so the caller's post-processing sees a shorter
 * trajectory rather than an exception.
 *
 * <p>Two hooks, because the two integrator families take different ones. A
 * Commons Math integrator honours an {@link EventHandler} returning
 * {@code Action.STOP}; {@code LSODA} discards event and step handlers (they are
 * empty stubs there) and is stopped through its {@link StepStopCondition}
 * instead. Both are installed only while a finite budget is armed, so an
 * unbudgeted solve integrates exactly as before.</p>
 */
public final class FluidTimeoutStop {

    private FluidTimeoutStop() {
    }

    /** True while a finite wall-clock budget is armed on this thread. */
    public static boolean armed() {
        return Double.isFinite(LineTimeout.remaining());
    }

    /**
     * The stop condition to hand LSODA: {@code other} (which may be null) OR the
     * budget. Returns {@code other} unchanged when no budget is armed.
     */
    public static StepStopCondition chain(final StepStopCondition other) {
        if (!armed()) {
            return other;
        }
        return new StepStopCondition() {
            @Override
            public boolean stop(double t, double[] y) {
                return (other != null && other.stop(t, y)) || LineTimeout.exceeded();
            }
        };
    }

    /**
     * Adds the budget halt to a Commons Math integrator over the window
     * {@code [t0, t1]}. The caller is responsible for clearing any handler a
     * shared integrator instance still carries from a previous window. No-op when
     * no budget is armed.
     */
    public static void attach(FirstOrderIntegrator integrator, double t0, double t1) {
        if (!armed()) {
            return;
        }
        double span = Math.abs(t1 - t0);
        double convergence = Math.max(span * 1e-9, Double.MIN_NORMAL);
        integrator.addEventHandler(new BudgetEvent(), Double.POSITIVE_INFINITY, convergence, 100);
    }

    /**
     * g is +1 while the budget holds and -1 once it is spent. The budget latch
     * makes g stay negative after the first crossing, so the event is located
     * once and the integration ends there.
     */
    private static final class BudgetEvent implements EventHandler {
        @Override
        public void init(double t0, double[] y0, double t) {
        }

        @Override
        public double g(double t, double[] y) {
            return LineTimeout.exceeded() ? -1.0 : 1.0;
        }

        @Override
        public Action eventOccurred(double t, double[] y, boolean increasing) {
            return Action.STOP;
        }

        @Override
        public void resetState(double t, double[] y) {
        }
    }
}
