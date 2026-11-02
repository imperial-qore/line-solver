/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.io;

/**
 * The computation ran and cannot produce a trustworthy answer (no convergence,
 * a singular system, an unstable fixed point, ...).
 * Carries {@code LINE:numerical:<kind>} (see {@link ErrorId}).
 */
public class LineNumericalException extends LineException {

    private static final long serialVersionUID = 1L;

    /** Built with kind {@code Unspecified}: categorised, not yet specific. */
    public LineNumericalException(String message) {
        this(ErrorId.numerical("Unspecified"), message, null);
    }

    public LineNumericalException(ErrorId errorId, String message) {
        this(errorId, message, null);
    }

    public LineNumericalException(ErrorId errorId, String message, Throwable cause) {
        super(errorId, message, cause);
    }
}
