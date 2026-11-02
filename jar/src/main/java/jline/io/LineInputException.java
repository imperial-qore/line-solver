/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.io;

/**
 * The model, argument, option or file is malformed or inconsistent; another
 * solver will not help.
 * Carries {@code LINE:input:<kind>} (see {@link ErrorId}).
 */
public class LineInputException extends LineException {

    private static final long serialVersionUID = 1L;

    /** Built with kind {@code Unspecified}: categorised, not yet specific. */
    public LineInputException(String message) {
        this(ErrorId.input("Unspecified"), message, null);
    }

    public LineInputException(ErrorId errorId, String message) {
        this(errorId, message, null);
    }

    public LineInputException(ErrorId errorId, String message, Throwable cause) {
        super(errorId, message, cause);
    }
}
