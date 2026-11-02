/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.io;

/**
 * A refusal: the solver, method or analysis does not cover the model or request,
 * and nothing was computed. SolverAUTO may move on to another candidate.
 * Carries {@code LINE:unsupported:<kind>} (see {@link ErrorId}).
 */
public class LineUnsupportedException extends LineException {

    private static final long serialVersionUID = 1L;

    /** Built with kind {@code Unspecified}: categorised, not yet specific. */
    public LineUnsupportedException(String message) {
        this(ErrorId.unsupported("Unspecified"), message, null);
    }

    public LineUnsupportedException(ErrorId errorId, String message) {
        this(errorId, message, null);
    }

    public LineUnsupportedException(ErrorId errorId, String message, Throwable cause) {
        super(errorId, message, cause);
    }
}
