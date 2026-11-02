/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.io;

import java.io.Serializable;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * An identifier of the cross-codebase error vocabulary, {@code LINE:<category>:<kind>}.
 *
 * <p>The same string is a MATLAB error identifier, the {@code identifier} of a
 * Python {@code LineError} and the {@code id()} of a C++ {@code line::Error}, so a
 * test, SolverAUTO and the parity harness can ask why a solver failed instead of
 * matching message text. The categories and their meaning are listed in
 * {@code _kb/17-error-vocabulary.md}.</p>
 *
 * <p>{@link #UNCLASSIFIED} ({@code LINE:Error}) is the legacy id of a diagnostic
 * that has not been classified yet; it is not a category.</p>
 */
public final class ErrorId implements Serializable {

    private static final long serialVersionUID = 1L;

    /** A solver, method or analysis refuses the model or request. */
    public static final String UNSUPPORTED = "unsupported";
    /** The computation ran and cannot produce a trustworthy answer. */
    public static final String NUMERICAL = "numerical";
    /** The model, argument, option or file is malformed or inconsistent. */
    public static final String INPUT = "input";
    /** A tool, binary, service or bridge LINE depends on is missing or failed. */
    public static final String EXTERNAL = "external";
    /** An invariant LINE itself should guarantee was violated. */
    public static final String INTERNAL = "internal";

    /** The legacy id of a diagnostic not yet classified. */
    public static final ErrorId UNCLASSIFIED = new ErrorId(null, null);

    private static final Pattern KIND = Pattern.compile("[A-Za-z][A-Za-z0-9_]*");
    private static final Pattern FULL =
            Pattern.compile("LINE:(unsupported|numerical|input|external|internal):([A-Za-z][A-Za-z0-9_]*)");

    private final String category;
    private final String kind;

    private ErrorId(String category, String kind) {
        this.category = category;
        this.kind = kind;
    }

    /**
     * Builds an id, or {@code LINE:internal:BadErrorId} when the category is not
     * one of the five or the kind does not match {@code [A-Za-z][A-Za-z0-9_]*}.
     */
    public static ErrorId of(String category, String kind) {
        boolean okCategory = UNSUPPORTED.equals(category) || NUMERICAL.equals(category)
                || INPUT.equals(category) || EXTERNAL.equals(category) || INTERNAL.equals(category);
        if (!okCategory || kind == null || !KIND.matcher(kind).matches()) {
            return new ErrorId(INTERNAL, "BadErrorId");
        }
        return new ErrorId(category, kind);
    }

    public static ErrorId unsupported(String kind) {
        return of(UNSUPPORTED, kind);
    }

    public static ErrorId numerical(String kind) {
        return of(NUMERICAL, kind);
    }

    public static ErrorId input(String kind) {
        return of(INPUT, kind);
    }

    public static ErrorId external(String kind) {
        return of(EXTERNAL, kind);
    }

    public static ErrorId internal(String kind) {
        return of(INTERNAL, kind);
    }

    /**
     * Parses a full identifier. {@code LINE:Error} gives {@link #UNCLASSIFIED};
     * anything else outside the grammar gives {@code LINE:internal:BadErrorId}.
     */
    public static ErrorId parse(String id) {
        if ("LINE:Error".equals(id)) {
            return UNCLASSIFIED;
        }
        Matcher m = id == null ? null : FULL.matcher(id);
        if (m == null || !m.matches()) {
            return new ErrorId(INTERNAL, "BadErrorId");
        }
        return new ErrorId(m.group(1), m.group(2));
    }

    /** The category, or null for {@link #UNCLASSIFIED}. */
    public String getCategory() {
        return category;
    }

    /** The kind, or null for {@link #UNCLASSIFIED}. */
    public String getKind() {
        return kind;
    }

    /** True when this id is in the given category. */
    public boolean is(String category) {
        return this.category != null && this.category.equals(category);
    }

    @Override
    public String toString() {
        return category == null ? "LINE:Error" : "LINE:" + category + ":" + kind;
    }

    @Override
    public boolean equals(Object o) {
        return o instanceof ErrorId && toString().equals(o.toString());
    }

    @Override
    public int hashCode() {
        return toString().hashCode();
    }
}
