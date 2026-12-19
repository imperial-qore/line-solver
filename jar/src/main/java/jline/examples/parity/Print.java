/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

/**
 * The printing contract a parity twin keeps, the Java counterpart of
 * {@code cpp/examples/examples_common.h}.
 *
 * <p>WHAT A TWIN PRINTS IS READ BY A PARSER, not by a person. parity-static
 * scrapes a row's stdout with the shared comparator
 * ({@code parity-static/_compare_vendor.py}), so a banner, a bare scalar and a
 * table header are part of the result and not decoration: a twin that computes
 * the right number and prints it in a shape the parser does not recognise
 * compares no cell and reports as green while asserting nothing.
 *
 * <p>WHERE THE JAR HAS NO SOLVER the twin says so BY NAME through
 * {@link #na(String, String)} and moves on. A refusal is information; answering
 * a {@code SolverJMT} block with the MVA number is a silent solver
 * substitution, which is the defect the harness's ported-solver list exists to
 * prevent.
 */
public final class Print {

    private Print() {
    }

    /** The banner a reference script prints before each solver block. */
    public static void section(String title) {
        System.out.printf("%nSOLVER: %s%n", title);
    }

    /** A line of prose, printed as the reference prints it. */
    public static void note(String text) {
        System.out.println(text);
    }

    /**
     * The solver this twin does not carry, refused by name.
     *
     * <p>{@code why} names what the reference example asked for, so a reader
     * can tell a missing engine from a model the JAR cannot express. The
     * harness reads the {@code SOLVER:}/{@code N/A:} pair and EXCUSES that
     * solver's golden table rather than reporting it missing.
     */
    public static void na(String solver, String why) {
        jline.io.LineResultRecorder.note(solver, why);
        System.out.printf("%nSOLVER: %s%nN/A: %s%n", solver, why);
    }

    /** One labelled scalar, the shape a reference script prints a system metric in. */
    public static void kv(String key, double value) {
        System.out.printf("%-28s %s%n", key + ":", g(value, 6));
    }

    public static void kv(String key, String value) {
        System.out.printf("%-28s %s%n", key + ":", value);
    }

    /**
     * The scalar ON A LINE OF ITS OWN, beside the labelled one.
     *
     * <p>A reference script with no table to print puts its result bare --
     * {@code print(pr_ctmc)} in the Python twin -- and
     * {@code parse_optimization_scalar} scrapes exactly that: the FIRST bare
     * float in (0, 100). A labelled {@code key: value} line is neither a table
     * nor a bare scalar and is read by nothing, so without this the twin
     * computes the right number and the row still compares no cell. Call it
     * once per example, for the quantity the reference prints bare.
     *
     * <p>Printed at 17 significant digits, the round-trip width of a double:
     * the golden holds the reference's full precision (0.0003484356916108198)
     * and the six-digit {@link #kv} form would compare a rounded number.
     */
    public static void bare(double value) {
        jline.io.LineResultRecorder.bareScalar(value);
        System.out.println(g(value, 17));
    }

    /**
     * C's {@code %.<sig>g}: {@code sig} significant digits with the trailing
     * zeros stripped, which Java's own {@code %g} does not do.
     *
     * <p>It matters beyond looks. The avg-table columns below are parsed as
     * floats, and the reference tables this twin is compared against are
     * printed by C and by Python, both of which strip; a column of
     * {@code 0.340000} against a golden of {@code 0.34} parses identically but
     * a DIFF of the two transcripts does not, and that diff is how a twin is
     * checked by hand.
     */
    public static String g(double v, int sig) {
        if (Double.isNaN(v)) {
            return "NaN";
        }
        if (Double.isInfinite(v)) {
            return v > 0 ? "Inf" : "-Inf";
        }
        String s = String.format("%." + sig + "g", v);
        int e = s.indexOf('e');
        if (e < 0) {
            e = s.indexOf('E');
        }
        String mantissa = e < 0 ? s : s.substring(0, e);
        String exponent = e < 0 ? "" : s.substring(e);
        if (mantissa.indexOf('.') >= 0) {
            mantissa = mantissa.replaceAll("0+$", "");
            if (mantissa.endsWith(".")) {
                mantissa = mantissa.substring(0, mantissa.length() - 1);
            }
        }
        return mantissa + exponent;
    }

    /** The AvgTable header, the eight columns {@code getAvgTable} carries. */
    public static void avgHeader() {
        System.out.printf("%-16s %-14s %12s %12s %12s %12s %12s %12s%n", "Station", "JobClass",
                "QLen", "Util", "RespT", "ResidT", "ArvR", "Tput");
    }

    /** One AvgTable row, at the column widths {@link #avgHeader} declares. */
    public static void avgRow(String station, String jobClass, double qlen, double util,
                              double respt, double residt, double arvr, double tput) {
        System.out.printf("%-16s %-14s %12s %12s %12s %12s %12s %12s%n", station, jobClass,
                g(qlen, 6), g(util, 6), g(respt, 6), g(residt, 6), g(arvr, 6), g(tput, 6));
    }
}
