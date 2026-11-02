/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.io;

/**
 * An invariant LINE itself should guarantee was violated: a bug.
 * Carries {@code LINE:internal:<kind>} (see {@link ErrorId}).
 */
public class LineInternalException extends LineException {

    private static final long serialVersionUID = 1L;

    /** Built with kind {@code Unspecified}: categorised, not yet specific. */
    public LineInternalException(String message) {
        this(ErrorId.internal("Unspecified"), message, null);
    }

    public LineInternalException(ErrorId errorId, String message) {
        this(errorId, message, null);
    }

    public LineInternalException(ErrorId errorId, String message, Throwable cause) {
        super(errorId, message, cause);
    }
}
