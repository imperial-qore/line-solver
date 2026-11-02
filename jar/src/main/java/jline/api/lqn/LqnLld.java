/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.lqn;

import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.ArrayList;
import java.util.List;

/**
 * A queue-dependent rate multiplier of the NLP program: an expression in the
 * number of jobs present, {@code n}, evaluated over complex numbers.
 *
 * <p>Python's {@code export_nlp} takes such a multiplier as python source and
 * {@code eval}s it. The other codebases cannot, so they share this SMALL GRAMMAR,
 * identical in MATLAB, the JAR and C++:</p>
 *
 * <pre>
 *   expr  := term (('+'|'-') term)*
 *   term  := unary (('*'|'/') unary)*
 *   unary := ('+'|'-') unary | power
 *   power := atom ('**' unary)?
 *   atom  := NUMBER | 'n' | FUNC '(' expr ')' | '(' expr ')'
 *   FUNC  := exp | log | sqrt | sin | cos | tanh, optionally prefixed 'np.' or 'math.'
 * </pre>
 *
 * <p>{@code abs} and {@code np.abs} evaluate to the REAL modulus, which is not
 * analytic, so {@link #check} reports it as python does. {@code min} and
 * {@code max} (any prefix) take the smaller or larger of their real arguments and
 * refuse a complex one, as python's builtins raise a TypeError on it. Any other
 * identifier fails at evaluation with python's NameError, and a malformed
 * expression is refused as not a python expression.</p>
 *
 * <p>The expression MUST BE ANALYTIC: the program's Jacobian differentiates it by
 * complex step, and an operation that silently drops the imaginary part (abs, a
 * comparison, an interpolation) would leave the Newton step wrong rather than slow.
 * {@link #check} is a verbatim port of python's {@code _check_lld}, which compares
 * the complex step against a central difference to catch exactly that.</p>
 */
public final class LqnLld {

    /** A failure inside a user expression, named as python names it. */
    public static final class PyError extends RuntimeException {
        private static final long serialVersionUID = 1L;
        public final String type;
        public final String detail;

        PyError(String type, String detail) {
            super(type + ": " + detail);
            this.type = type;
            this.detail = detail;
        }
    }

    /** A malformed expression, what python's {@code compile} refuses with a SyntaxError. */
    public static final class SyntaxErr extends RuntimeException {
        private static final long serialVersionUID = 1L;

        SyntaxErr(String msg) {
            super(msg);
        }
    }

    private interface Node {
        LqnNlpComplex eval(LqnNlpComplex n);
    }

    private final String src;
    private final Node root;

    private LqnLld(String src, Node root) {
        this.src = src;
        this.root = root;
    }

    /**
     * Parse an expression.
     *
     * @param src the expression in {@code n}
     * @return the compiled expression
     * @throws SyntaxErr when the text is not an expression of the grammar
     */
    public static LqnLld compile(String src) {
        Parser p = new Parser(tokenize(src));
        Node root = p.expr();
        if (p.pos != p.toks.size()) {
            throw new SyntaxErr("invalid syntax");
        }
        return new LqnLld(src, root);
    }

    /** The source text this expression was compiled from. */
    public String source() {
        return src;
    }

    /**
     * Evaluate at a (possibly complex) population.
     *
     * @throws PyError what python would raise evaluating the same source
     */
    public LqnNlpComplex eval(LqnNlpComplex n) {
        try {
            return root.eval(n);
        } catch (ArithmeticException e) {
            throw asPyError(e);
        }
    }

    /** Evaluate at a real population; the real part of the value. */
    public double evalReal(double n) {
        return eval(LqnNlpComplex.real(n)).re;
    }

    private static PyError asPyError(ArithmeticException e) {
        String m = e.getMessage() == null ? "division by zero" : e.getMessage();
        int k = m.indexOf(": ");
        if (k > 0) {
            return new PyError(m.substring(0, k), m.substring(k + 2));
        }
        return new PyError("ZeroDivisionError", m);
    }

    /**
     * What the program needs of a rate multiplier, checked here: python's
     * {@code _check_lld}, verbatim.
     *
     * <p>Positive and real on the range of populations a station can hold, and
     * ANALYTIC, since the Jacobian differentiates it by complex step. Comparing the
     * complex step against a central difference catches abs, min, max, a comparison
     * or an interpolation, which all evaluate perfectly well and all silently return
     * a complex step of zero or nonsense.</p>
     *
     * @param src the expression
     * @return the empty string when usable, else the reason it is not
     */
    public static String check(String src) {
        LqnLld f;
        try {
            f = compile(src);
        } catch (SyntaxErr e) {
            return "not a Python expression (" + e.getMessage() + ")";
        }
        double[] probes = {1.0, 2.5, 10.0};
        for (double n : probes) {
            LqnNlpComplex v;
            try {
                v = f.eval(LqnNlpComplex.real(n));
            } catch (PyError e) {
                return "fails at n=" + pyG(n) + " (" + e.type + ": " + e.detail + ")";
            }
            if (v.im != 0 || !isFinite(v.re) || v.re <= 0) {
                return "must be real and positive, is " + v + " at n=" + pyG(n);
            }
        }
        double n0 = 2.5;
        double step = 1e-6;
        double dcs;
        try {
            dcs = f.eval(LqnNlpComplex.of(n0, 1e-20)).im / 1e-20;
        } catch (PyError e) {
            return "rejects a complex argument, so it cannot be differentiated by complex step ("
                    + e.type + ": " + e.detail + ")";
        }
        double dfd;
        try {
            dfd = (f.eval(LqnNlpComplex.real(n0 + step)).re - f.eval(LqnNlpComplex.real(n0 - step)).re) / (2 * step);
        } catch (PyError e) {
            return "fails at n=" + pyG(n0) + " (" + e.type + ": " + e.detail + ")";
        }
        if (Math.abs(dcs - dfd) > 1e-4 * (1.0 + Math.abs(dfd))) {
            return "is not analytic at n=" + pyG(n0) + ": its complex step gives " + pyG(dcs)
                    + " where a finite difference gives " + pyG(dfd)
                    + ". abs, min, max, a comparison or an interpolation will do this.";
        }
        return "";
    }

    private static boolean isFinite(double x) {
        return !Double.isNaN(x) && !Double.isInfinite(x);
    }

    // ------------------------------------------------------------------
    // tokenizer and parser
    // ------------------------------------------------------------------

    private static final int NUM = 0;
    private static final int NAME = 1;
    private static final int OP = 2;

    private static final class Tok {
        final int kind;
        final String text;
        final double value;

        Tok(int kind, String text, double value) {
            this.kind = kind;
            this.text = text;
            this.value = value;
        }
    }

    private static List<Tok> tokenize(String s) {
        List<Tok> out = new ArrayList<Tok>();
        int i = 0;
        int len = s.length();
        while (i < len) {
            char c = s.charAt(i);
            if (c == ' ' || c == '\t' || c == '\n' || c == '\r') {
                i++;
                continue;
            }
            if (Character.isDigit(c) || (c == '.' && i + 1 < len && Character.isDigit(s.charAt(i + 1)))) {
                int j = i;
                while (j < len && Character.isDigit(s.charAt(j))) {
                    j++;
                }
                if (j < len && s.charAt(j) == '.') {
                    j++;
                    while (j < len && Character.isDigit(s.charAt(j))) {
                        j++;
                    }
                }
                if (j < len && (s.charAt(j) == 'e' || s.charAt(j) == 'E')) {
                    int k = j + 1;
                    if (k < len && (s.charAt(k) == '+' || s.charAt(k) == '-')) {
                        k++;
                    }
                    if (k < len && Character.isDigit(s.charAt(k))) {
                        while (k < len && Character.isDigit(s.charAt(k))) {
                            k++;
                        }
                        j = k;
                    } else {
                        throw new SyntaxErr("invalid decimal literal");
                    }
                }
                if (j < len && (Character.isLetter(s.charAt(j)) || s.charAt(j) == '_')) {
                    throw new SyntaxErr("invalid decimal literal");
                }
                String t = s.substring(i, j);
                out.add(new Tok(NUM, t, Double.parseDouble(t)));
                i = j;
                continue;
            }
            if (Character.isLetter(c) || c == '_') {
                int j = i;
                while (j < len && (Character.isLetterOrDigit(s.charAt(j)) || s.charAt(j) == '_')) {
                    j++;
                }
                out.add(new Tok(NAME, s.substring(i, j), 0));
                i = j;
                continue;
            }
            if (c == '*' && i + 1 < len && s.charAt(i + 1) == '*') {
                out.add(new Tok(OP, "**", 0));
                i += 2;
                continue;
            }
            if ("+-*/(),.".indexOf(c) >= 0) {
                out.add(new Tok(OP, String.valueOf(c), 0));
                i++;
                continue;
            }
            throw new SyntaxErr("invalid syntax");
        }
        return out;
    }

    private static final class Parser {
        final List<Tok> toks;
        int pos = 0;

        Parser(List<Tok> toks) {
            this.toks = toks;
        }

        boolean isOp(String op) {
            return pos < toks.size() && toks.get(pos).kind == OP && toks.get(pos).text.equals(op);
        }

        void expect(String op) {
            if (!isOp(op)) {
                throw new SyntaxErr(pos >= toks.size() ? "unexpected EOF while parsing" : "invalid syntax");
            }
            pos++;
        }

        Node expr() {
            Node left = term();
            while (isOp("+") || isOp("-")) {
                final boolean plus = toks.get(pos).text.equals("+");
                pos++;
                final Node a = left;
                final Node b = term();
                left = new Node() {
                    public LqnNlpComplex eval(LqnNlpComplex n) {
                        LqnNlpComplex x = a.eval(n);
                        LqnNlpComplex y = b.eval(n);
                        return plus ? x.add(y) : x.sub(y);
                    }
                };
            }
            return left;
        }

        Node term() {
            Node left = unary();
            while (isOp("*") || isOp("/")) {
                final boolean times = toks.get(pos).text.equals("*");
                pos++;
                final Node a = left;
                final Node b = unary();
                left = new Node() {
                    public LqnNlpComplex eval(LqnNlpComplex n) {
                        LqnNlpComplex x = a.eval(n);
                        LqnNlpComplex y = b.eval(n);
                        return times ? x.mul(y) : x.div(y);
                    }
                };
            }
            return left;
        }

        Node unary() {
            if (isOp("+")) {
                pos++;
                return unary();
            }
            if (isOp("-")) {
                pos++;
                final Node a = unary();
                return new Node() {
                    public LqnNlpComplex eval(LqnNlpComplex n) {
                        return a.eval(n).neg();
                    }
                };
            }
            return power();
        }

        Node power() {
            final Node base = atom();
            if (isOp("**")) {
                pos++;
                final Node ex = unary();
                return new Node() {
                    public LqnNlpComplex eval(LqnNlpComplex n) {
                        LqnNlpComplex x = base.eval(n);
                        LqnNlpComplex y = ex.eval(n);
                        return x.pow(y);
                    }
                };
            }
            return base;
        }

        Node atom() {
            if (pos >= toks.size()) {
                throw new SyntaxErr("unexpected EOF while parsing");
            }
            Tok t = toks.get(pos);
            if (t.kind == NUM) {
                pos++;
                final LqnNlpComplex v = LqnNlpComplex.real(t.value);
                return new Node() {
                    public LqnNlpComplex eval(LqnNlpComplex n) {
                        return v;
                    }
                };
            }
            if (t.kind == OP && t.text.equals("(")) {
                pos++;
                Node e = expr();
                expect(")");
                return e;
            }
            if (t.kind != NAME) {
                throw new SyntaxErr("invalid syntax");
            }
            // a dotted name: n, np.exp, math.log, ...
            List<String> parts = new ArrayList<String>();
            parts.add(t.text);
            pos++;
            while (isOp(".")) {
                pos++;
                if (pos >= toks.size() || toks.get(pos).kind != NAME) {
                    throw new SyntaxErr("invalid syntax");
                }
                parts.add(toks.get(pos).text);
                pos++;
            }
            if (isOp("(")) {
                pos++;
                List<Node> args = new ArrayList<Node>();
                if (!isOp(")")) {
                    args.add(expr());
                    while (isOp(",")) {
                        pos++;
                        if (isOp(")")) {
                            break;
                        }
                        args.add(expr());
                    }
                }
                expect(")");
                return call(parts, args);
            }
            return name(parts);
        }
    }

    private static final String[] FUNCS = {"exp", "log", "sqrt", "sin", "cos", "tanh"};

    private static boolean isFunc(String s) {
        for (String f : FUNCS) {
            if (f.equals(s)) {
                return true;
            }
        }
        return false;
    }

    /** A bare or dotted name used as a value: only {@code n} is one. */
    private static Node name(final List<String> parts) {
        if (parts.size() == 1 && parts.get(0).equals("n")) {
            return new Node() {
                public LqnNlpComplex eval(LqnNlpComplex n) {
                    return n;
                }
            };
        }
        final String full = join(parts);
        return new Node() {
            public LqnNlpComplex eval(LqnNlpComplex n) {
                if (resolvesToFunction(parts)) {
                    throw new PyError("TypeError", "the function " + full + " is not a number; call it on an argument");
                }
                throw nameError(parts);
            }
        };
    }

    private static boolean resolvesToFunction(List<String> parts) {
        String fn = parts.get(parts.size() - 1);
        if (parts.size() == 1) {
            return isFunc(fn) || fn.equals("abs") || fn.equals("min") || fn.equals("max");
        }
        if (parts.size() == 2 && (parts.get(0).equals("np") || parts.get(0).equals("math"))) {
            return isFunc(fn) || fn.equals("abs") || fn.equals("min") || fn.equals("max");
        }
        return false;
    }

    private static PyError nameError(List<String> parts) {
        String head = parts.get(0);
        if (parts.size() == 1 || !(head.equals("np") || head.equals("math"))) {
            return new PyError("NameError", "name '" + head + "' is not defined");
        }
        return new PyError("AttributeError", "module '" + (head.equals("np") ? "numpy" : head)
                + "' has no attribute '" + parts.get(1) + "'");
    }

    private static String join(List<String> parts) {
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < parts.size(); i++) {
            if (i > 0) {
                sb.append('.');
            }
            sb.append(parts.get(i));
        }
        return sb.toString();
    }

    private static Node call(final List<String> parts, final List<Node> args) {
        if (!resolvesToFunction(parts)) {
            if (parts.size() == 1 && parts.get(0).equals("n")) {
                return new Node() {
                    public LqnNlpComplex eval(LqnNlpComplex n) {
                        throw new PyError("TypeError", "'" + (n.isComplex() ? "complex" : "float")
                                + "' object is not callable");
                    }
                };
            }
            return new Node() {
                public LqnNlpComplex eval(LqnNlpComplex n) {
                    throw nameError(parts);
                }
            };
        }
        final String fn = parts.get(parts.size() - 1);
        final boolean isMath = parts.size() == 2 && parts.get(0).equals("math");
        final String full = join(parts);
        return new Node() {
            public LqnNlpComplex eval(LqnNlpComplex n) {
                LqnNlpComplex[] v = new LqnNlpComplex[args.size()];
                for (int i = 0; i < v.length; i++) {
                    v[i] = args.get(i).eval(n);
                }
                if (fn.equals("min") || fn.equals("max")) {
                    if (v.length == 0) {
                        throw new PyError("TypeError", fn + " expected at least 1 argument, got 0");
                    }
                    for (LqnNlpComplex a : v) {
                        if (a.isComplex()) {
                            throw new PyError("TypeError", "'" + (fn.equals("max") ? ">" : "<")
                                    + "' not supported between instances of 'complex' and 'float'");
                        }
                    }
                    double best = v[0].re;
                    for (int i = 1; i < v.length; i++) {
                        best = fn.equals("max") ? Math.max(best, v[i].re) : Math.min(best, v[i].re);
                    }
                    return LqnNlpComplex.real(best);
                }
                if (v.length != 1) {
                    throw new PyError("TypeError", full + "() takes exactly one argument (" + v.length + " given)");
                }
                LqnNlpComplex x = v[0];
                if (fn.equals("abs")) {
                    return x.abs();
                }
                if (isMath) {
                    if (x.isComplex()) {
                        throw new PyError("TypeError", "must be real number, not complex");
                    }
                    if ((fn.equals("log") && x.re <= 0) || (fn.equals("sqrt") && x.re < 0)) {
                        throw new PyError("ValueError", "math domain error");
                    }
                }
                if (fn.equals("exp")) {
                    return x.exp();
                } else if (fn.equals("log")) {
                    return x.log();
                } else if (fn.equals("sqrt")) {
                    return x.sqrt();
                } else if (fn.equals("sin")) {
                    return x.sin();
                } else if (fn.equals("cos")) {
                    return x.cos();
                }
                return x.tanh();
            }
        };
    }

    // ------------------------------------------------------------------
    // python number formatting, for messages that read as python's do
    // ------------------------------------------------------------------

    /**
     * Python's {@code repr} of a float: the shortest round-tripping digits, fixed
     * notation between 1e-4 and 1e16 and scientific with a two-digit exponent
     * outside it.
     */
    public static String pyRepr(double x) {
        if (Double.isNaN(x)) {
            return "nan";
        }
        if (Double.isInfinite(x)) {
            return x > 0 ? "inf" : "-inf";
        }
        if (x == 0.0) {
            return (1.0 / x < 0) ? "-0.0" : "0.0";
        }
        BigDecimal bd = new BigDecimal(Double.toString(x)).stripTrailingZeros();
        String digits = bd.unscaledValue().abs().toString();
        int nd = digits.length();
        int exp10 = nd - 1 - bd.scale();
        String sign = x < 0 ? "-" : "";
        if (exp10 >= -4 && exp10 < 16) {
            if (exp10 >= 0) {
                StringBuilder ip = new StringBuilder();
                String frac;
                if (nd <= exp10 + 1) {
                    ip.append(digits);
                    for (int i = nd; i < exp10 + 1; i++) {
                        ip.append('0');
                    }
                    frac = "0";
                } else {
                    ip.append(digits, 0, exp10 + 1);
                    frac = digits.substring(exp10 + 1);
                }
                return sign + ip + "." + frac;
            }
            StringBuilder sb = new StringBuilder(sign + "0.");
            for (int i = 0; i < -exp10 - 1; i++) {
                sb.append('0');
            }
            return sb.append(digits).toString();
        }
        String mant = digits.substring(0, 1) + (nd > 1 ? "." + digits.substring(1) : "");
        return sign + mant + "e" + (exp10 < 0 ? "-" : "+") + (Math.abs(exp10) < 10 ? "0" : "") + Math.abs(exp10);
    }

    /** Python's {@code '%g' % x}: six significant digits, trailing zeros dropped. */
    public static String pyG(double x) {
        if (Double.isNaN(x)) {
            return "nan";
        }
        if (Double.isInfinite(x)) {
            return x > 0 ? "inf" : "-inf";
        }
        if (x == 0.0) {
            return (1.0 / x < 0) ? "-0" : "0";
        }
        BigDecimal bd = new BigDecimal(x).round(new MathContext(6, RoundingMode.HALF_EVEN));
        int exp10 = bd.precision() - bd.scale() - 1;
        if (exp10 >= -4 && exp10 < 6) {
            return stripZeros(bd.setScale(5 - exp10, RoundingMode.HALF_EVEN).toPlainString());
        }
        String mant = stripZeros(bd.movePointLeft(exp10).setScale(5, RoundingMode.HALF_EVEN).toPlainString());
        return mant + "e" + (exp10 < 0 ? "-" : "+") + (Math.abs(exp10) < 10 ? "0" : "") + Math.abs(exp10);
    }

    private static String stripZeros(String s) {
        if (s.indexOf('.') < 0) {
            return s;
        }
        int end = s.length();
        while (end > 0 && s.charAt(end - 1) == '0') {
            end--;
        }
        if (end > 0 && s.charAt(end - 1) == '.') {
            end--;
        }
        return s.substring(0, end);
    }
}
