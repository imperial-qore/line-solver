/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.io;

/**
 * A tool, binary, service or bridge LINE depends on is missing or failed
 * (JMT, LQNS, Sage, the LDES binary, ...).
 * Carries {@code LINE:external:<kind>} (see {@link ErrorId}).
 */
public class LineExternalException extends LineException {

    private static final long serialVersionUID = 1L;

    /** Built with kind {@code Unspecified}: categorised, not yet specific. */
    public LineExternalException(String message) {
        this(ErrorId.external("Unspecified"), message, null);
    }

    public LineExternalException(ErrorId errorId, String message) {
        this(errorId, message, null);
    }

    public LineExternalException(ErrorId errorId, String message, Throwable cause) {
        super(errorId, message, cause);
    }
}
