/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.lqn;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;

/**
 * A model feature the algebraic NLP form of {@link Lqn_export_nlp} cannot express.
 *
 * <p>Carries {@code LINE:unsupported:NlpExport}, the kind python's
 * {@code LqnNlpExportError} raises. Thrown with every offending element named:
 * the alternative is a program that runs, reports numbers and is quietly wrong
 * about the feature it dropped.</p>
 */
public class LqnNlpExportException extends LineUnsupportedException {

    private static final long serialVersionUID = 1L;

    public LqnNlpExportException(String message) {
        super(ErrorId.unsupported("NlpExport"), message);
    }

    public LqnNlpExportException(String message, Throwable cause) {
        super(ErrorId.unsupported("NlpExport"), message, cause);
    }
}
