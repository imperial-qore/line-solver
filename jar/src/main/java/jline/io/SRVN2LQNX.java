package jline.io;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * SRVN input format (the LQNS {@code .in} / {@code .lqn} text grammar) for LayeredNetwork.
 * <p>
 * The reader translates an SRVN document into the LQN XML interchange and hands that to
 * {@code LayeredNetwork.parseXML}, so loading {@code model.in} builds exactly the model that loading the
 * {@code .lqnx} written by {@code lqn2xml -Oxml model.in} builds. The translation is deterministic and is
 * reproduced byte for byte by the MATLAB ({@code srvn2lqnx.m}), Python ({@code line_solver.io.srvn_io}) and
 * C++ ({@code line::lqn::srvn2lqnx}) twins, which is what their parity tests compare.
 * <p>
 * Grammar covered (LQNS 6): the {@code G}, {@code P}, {@code U}, {@code T}, {@code E}, {@code A} and {@code R}
 * sections; processor, task, group, entry and activity declarations with every option LQNS accepts;
 * fan-in/fan-out ({@code I}/{@code O}); semaphore and rwlock entries; activity precedence (sequence, AND/OR fork
 * and join, quorum join, loop, reply lists); {@code #pragma} lines; and SPEX scalar parameters
 * ({@code $x = expr}), which are substituted. A SPEX sweep ({@code $x = [ ... ]}) used by the model is refused,
 * since one LayeredNetwork carries one value per parameter. SPEX observations ({@code %u $U}), histogram
 * requests ({@code H}) and the {@code R} result list are requests for output, not model content, and are
 * skipped.
 * <p>
 * Errors: a syntax or reference error raises {@link LineInputException} with id {@code LINE:input:Format}; a
 * used SPEX sweep raises {@link LineUnsupportedException} with id {@code LINE:unsupported:Format}.
 */
public final class SRVN2LQNX {

    private SRVN2LQNX() {
    }

    private static final Pattern NUM_AT = Pattern.compile("[-+]?(?:[0-9]+\\.?[0-9]*|\\.[0-9]+)(?:[eE][-+]?[0-9]+)?");
    private static final Pattern PRAGMA = Pattern.compile("#\\s*pragma\\s+(.*)$",
            Pattern.UNIX_LINES | Pattern.UNICODE_CHARACTER_CLASS);

    private static final Map<String, String> PROC_SCHED = new HashMap<String, String>();
    private static final Map<String, String> TASK_SCHED = new HashMap<String, String>();
    private static final Map<String, String> RWLOCK = new HashMap<String, String>();

    static {
        String[] p = {"f", "fcfs", "h", "hol", "p", "pri", "r", "rand", "i", "inf", "c", "cfs", "s", "ps"};
        for (int i = 0; i < p.length; i += 2) PROC_SCHED.put(p[i], p[i + 1]);
        String[] t = {"r", "ref", "n", "fcfs", "f", "fcfs", "h", "hol", "p", "pri", "i", "inf", "P", "poll",
                "b", "burst", "u", "uniform", "S", "semaphore", "W", "rwlock"};
        for (int i = 0; i < t.length; i += 2) TASK_SCHED.put(t[i], t[i + 1]);
        String[] w = {"R", "r-lock", "U", "r-unlock", "W", "w-lock", "X", "w-unlock"};
        for (int i = 0; i < w.length; i += 2) RWLOCK.put(w[i], w[i + 1]);
    }

    // ---------------------------------------------------------------- errors

    private static LineInputException err(String msg, Integer line) {
        String where = line == null ? "" : " (line " + line + ")";
        return new LineInputException(ErrorId.input("Format"), "SRVN" + where + ": " + msg);
    }

    private static LineUnsupportedException unsupported(String msg) {
        return new LineUnsupportedException(ErrorId.unsupported("Format"), msg);
    }

    /** Python-style {@code repr} of a string, so error messages read as the Python reference's do. */
    static String repr(String s) {
        char q = (s.indexOf('\'') >= 0 && s.indexOf('"') < 0) ? '"' : '\'';
        StringBuilder b = new StringBuilder();
        b.append(q);
        for (int i = 0; i < s.length(); i++) {
            char c = s.charAt(i);
            if (c == '\\') b.append("\\\\");
            else if (c == q) b.append('\\').append(c);
            else if (c == '\n') b.append("\\n");
            else if (c == '\r') b.append("\\r");
            else if (c == '\t') b.append("\\t");
            else if (c < 0x20 || c == 0x7f) b.append(String.format("\\x%02x", (int) c));
            else b.append(c);
        }
        b.append(q);
        return b.toString();
    }

    // ------------------------------------------------------- char classes

    private static boolean isSpace(char c) {
        return Character.isWhitespace(c) || Character.isSpaceChar(c) || c == '\u0085';
    }

    private static boolean isIdentCh(char c) {
        return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9')
                || c == '_' || c == '.' || c == '$' || c == '@';
    }

    private static String strip(String s) {
        int a = 0, b = s.length();
        while (a < b && isSpace(s.charAt(a))) a++;
        while (b > a && isSpace(s.charAt(b - 1))) b--;
        return s.substring(a, b);
    }

    private static List<String> split(String s) {
        List<String> out = new ArrayList<String>();
        int i = 0, n = s.length();
        while (i < n) {
            while (i < n && isSpace(s.charAt(i))) i++;
            int j = i;
            while (j < n && !isSpace(s.charAt(j))) j++;
            if (j > i) out.add(s.substring(i, j));
            i = j;
        }
        return out;
    }

    private static String lstripPlus(String s) {
        int i = 0;
        while (i < s.length() && s.charAt(i) == '+') i++;
        return s.substring(i);
    }

    // ------------------------------------------------------- numbers

    /**
     * Shortest C {@code %g} spelling that round-trips {@code x}; the four codebases share this rule.
     * Integers below 1e15 in magnitude print as {@code %d}.
     *
     * @param x the value
     * @return its spelling
     */
    public static String formatNumber(double x) {
        if (Double.isNaN(x) || Double.isInfinite(x)) {
            throw new ArithmeticException("cannot format the non-finite value " + x);
        }
        if (x == Math.rint(x) && Math.abs(x) < 1e15) {
            return Long.toString((long) x);
        }
        for (int p = 1; p < 18; p++) {
            String s = formatG(x, p);
            if (Double.parseDouble(s) == x) return s;
        }
        return formatG(x, 17);
    }

    /** C's {@code %.{p}g} of a finite {@code x}: round half-even on the exact binary value, trailing zeros dropped. */
    static String formatG(double x, int p) {
        if (p == 0) p = 1;
        if (x == 0) return (1 / x < 0) ? "-0" : "0";
        BigDecimal r = new BigDecimal(x).round(new MathContext(p, RoundingMode.HALF_EVEN));
        int exp = r.precision() - r.scale() - 1;
        if (exp < -4 || exp >= p) {
            String digits = r.unscaledValue().abs().toString();
            int e = digits.length();
            while (e > 1 && digits.charAt(e - 1) == '0') e--;
            digits = digits.substring(0, e);
            StringBuilder b = new StringBuilder();
            if (r.signum() < 0) b.append('-');
            b.append(digits.charAt(0));
            if (digits.length() > 1) b.append('.').append(digits, 1, digits.length());
            b.append('e').append(exp < 0 ? '-' : '+');
            int ae = Math.abs(exp);
            if (ae < 10) b.append('0');
            b.append(ae);
            return b.toString();
        }
        return r.stripTrailingZeros().toPlainString();
    }

    private static double parseNum(String text) {
        return Double.parseDouble(text);
    }

    /** Python's math.pow overflow, which makes the whole parameter non-finite. */
    private static final class PowOverflow extends RuntimeException {
        private static final long serialVersionUID = 1L;

        PowOverflow() {
            super(null, null, false, false);
        }
    }

    /** Python's {@code math.pow}: a domain error reads as NaN, an overflow aborts the parameter as infinite. */
    private static double pyPow(double b, double e) {
        double r = Math.pow(b, e);
        boolean finiteIn = !Double.isNaN(b) && !Double.isNaN(e) && !Double.isInfinite(b) && !Double.isInfinite(e);
        if (finiteIn && Double.isInfinite(r)) {
            if (b == 0) return Double.NaN;   // 0 ^ negative is a domain error in Python
            throw new PowOverflow();
        }
        return r;
    }

    // ------------------------------------------------------- tokens

    private static final class Tok {
        final String kind;
        final String text;
        final int line;

        Tok(String kind, String text, int line) {
            this.kind = kind;
            this.text = text;
            this.line = line;
        }
    }

    /** A number as written: its source spelling and its value. */
    private static final class Value {
        final String text;
        final double value;

        Value(String text, double value) {
            this.text = text;
            this.value = value;
        }
    }

    private static int countNewlines(String s, int a, int b) {
        int c = 0;
        for (int i = a; i < b; i++) if (s.charAt(i) == '\n') c++;
        return c;
    }

    private static void tokenize(String src, List<Tok> toks, List<String[]> pragmas) {
        int i = 0, n = src.length(), line = 1;
        while (i < n) {
            char c = src.charAt(i);
            if (c == '\n') {
                line++;
                i++;
            } else if (isSpace(c)) {
                i++;
            } else if (c == '#') {
                int j = src.indexOf('\n', i);
                j = j < 0 ? n : j;
                Matcher m = PRAGMA.matcher(strip(src.substring(i, j)));
                if (m.lookingAt()) {
                    String body = strip(m.group(1));
                    for (String item : split(body)) {
                        int eq = item.indexOf('=');
                        if (eq < 0) pragmas.add(new String[]{item, ""});
                        else pragmas.add(new String[]{item.substring(0, eq), item.substring(eq + 1)});
                    }
                }
                i = j;
            } else if (c == '"') {
                int j = src.indexOf('"', i + 1);
                if (j < 0) throw err("unterminated string", line);
                toks.add(new Tok("str", src.substring(i + 1, j), line));
                line += countNewlines(src, i, j);
                i = j + 1;
            } else if (src.startsWith("->", i)) {
                toks.add(new Tok("p", "->", line));
                i += 2;
            } else if (c == '%') {
                int j = i + 1;
                while (j < n && (Character.isLetterOrDigit(src.charAt(j)) || src.charAt(j) == '_')) j++;
                toks.add(new Tok("obs", src.substring(i, j), line));
                i = j;
            } else if (Character.isDigit(c) || (c == '.' && i + 1 < n && Character.isDigit(src.charAt(i + 1)))
                    || ((c == '-' || c == '+') && i + 1 < n
                    && (Character.isDigit(src.charAt(i + 1))
                    || (src.charAt(i + 1) == '.' && i + 2 < n && Character.isDigit(src.charAt(i + 2)))))) {
                Matcher mt = NUM_AT.matcher(src);
                mt.region(i, n);
                if (!mt.lookingAt()) throw err("malformed number at " + repr(String.valueOf(c)), line);
                int j = mt.end();
                if (j < n && isIdentCh(src.charAt(j)) && c != '-' && c != '+') {
                    while (j < n && isIdentCh(src.charAt(j))) j++;
                    toks.add(new Tok("id", src.substring(i, j), line));
                } else {
                    toks.add(new Tok("num", src.substring(i, j), line));
                }
                i = j;
            } else if ("&;:()[],*=/^{}+-".indexOf(c) >= 0) {
                toks.add(new Tok("p", String.valueOf(c), line));
                i++;
            } else if (isIdentCh(c)) {
                int j = i;
                while (j < n && isIdentCh(src.charAt(j))) j++;
                String text = src.substring(i, j);
                toks.add(new Tok(text.startsWith("$") ? "var" : "id", text, line));
                i = j;
            } else {
                throw err("unexpected character " + repr(String.valueOf(c)), line);
            }
        }
    }

    // ------------------------------------------------------- model

    private static final class Call {
        final String kind;
        final String dst;
        final Value v;

        Call(String kind, String dst, Value v) {
            this.kind = kind;
            this.dst = dst;
            this.v = v;
        }
    }

    /** An entry phase or an activity: the s/c/f/Z/M values and the calls. */
    private static final class Act {
        final String name;
        Value s, c, f, Z, M;
        final List<Call> calls = new ArrayList<Call>();

        Act(String name) {
            this.name = name;
        }

        void set(String k, Value v) {
            if (k.equals("s")) s = v;
            else if (k.equals("c")) c = v;
            else if (k.equals("f")) f = v;
            else if (k.equals("Z")) Z = v;
            else M = v;
        }
    }

    private static final class Proc {
        String name, sched;
        Value quantum, mult, repl, speed;
        final List<Group> groups = new ArrayList<Group>();
        final List<Task> tasks = new ArrayList<Task>();
    }

    private static final class Group {
        String name;
        Value share;
        boolean cap;
        final List<Task> tasks = new ArrayList<Task>();
    }

    private static final class Fan {
        final String other;
        final Value v;

        Fan(String other, Value v) {
            this.other = other;
            this.v = v;
        }
    }

    private static final class Task {
        String name, sched, proc, group;
        final List<String> entries = new ArrayList<String>();
        Value prio, think, mult, repl, qlen;
        final List<Fan> fanin = new ArrayList<Fan>();
        final List<Fan> fanout = new ArrayList<Fan>();
    }

    private static final class Fwd {
        final String dst;
        final Value p;

        Fwd(String dst, Value p) {
            this.dst = dst;
            this.p = p;
        }
    }

    private static final class Entry {
        String name, task, start, sem, rw;
        final TreeMap<Integer, Act> phases = new TreeMap<Integer, Act>();
        Value arrival, prio;
        final List<Fwd> fwd = new ArrayList<Fwd>();
    }

    private static final class Conn {
        String preKind;
        final List<String> pre = new ArrayList<String>();
        Value quorum;
        String postKind;               // null when the connection has no "->"
        final List<String> postNames = new ArrayList<String>();
        final List<Value> postVals = new ArrayList<Value>();
        String end;
    }

    private static final class ActSection {
        final List<Act> defs = new ArrayList<Act>();
        final Map<String, Act> by = new HashMap<String, Act>();
        final List<List<String>> prec = new ArrayList<List<String>>();
        final List<String[]> replies = new ArrayList<String[]>();   // (entry, activity)
        final List<Conn> conns = new ArrayList<Conn>();
    }

    private static final class Model {
        String comment = "";
        final List<String> solverNames = new ArrayList<String>();
        final List<Value> solverVals = new ArrayList<Value>();
        final List<Proc> procs = new ArrayList<Proc>();
        final Map<String, Proc> procBy = new HashMap<String, Proc>();
        final List<Group> groups = new ArrayList<Group>();
        final List<Task> tasks = new ArrayList<Task>();
        final Map<String, Task> taskBy = new HashMap<String, Task>();
        final Map<String, Entry> entries = new HashMap<String, Entry>();
        final List<String> entryOrder = new ArrayList<String>();
        final Map<String, ActSection> acts = new HashMap<String, ActSection>();
    }

    // ------------------------------------------------------- parser

    private static final class Parser {
        final List<Tok> toks = new ArrayList<Tok>();
        final List<String[]> pragmas = new ArrayList<String[]>();
        int pos = 0;
        final Map<String, Value> params = new HashMap<String, Value>();
        final Map<String, Integer> sweeps = new HashMap<String, Integer>();
        final List<String> usedSweeps = new ArrayList<String>();

        Parser(String src) {
            tokenize(src, toks, pragmas);
        }

        // -- token stream
        void skipObs() {
            while (pos < toks.size() && toks.get(pos).kind.equals("obs")) {
                pos++;
                if (pos < toks.size() && toks.get(pos).kind.equals("var")) pos++;
            }
        }

        Tok peek() {
            return peek(0);
        }

        Tok peek(int k) {
            skipObs();
            int p = pos;
            while (k > 0) {
                p++;
                while (p < toks.size() && toks.get(p).kind.equals("obs")) {
                    p++;
                    if (p < toks.size() && toks.get(p).kind.equals("var")) p++;
                }
                k--;
            }
            return p < toks.size() ? toks.get(p) : null;
        }

        Tok next() {
            Tok t = peek();
            if (t == null) throw err("unexpected end of input", null);
            pos++;
            return t;
        }

        int line() {
            Tok t = peek();
            return t != null ? t.line : (toks.isEmpty() ? 1 : toks.get(toks.size() - 1).line);
        }

        boolean at(String text) {
            Tok t = peek();
            return t != null && t.text.equals(text);
        }

        boolean atEndList() {
            Tok t = peek();
            return t != null && t.kind.equals("num") && t.text.equals("-1");
        }

        Tok expect(String text) {
            Tok t = next();
            if (!t.text.equals(text)) throw err("expected " + repr(text) + ", found " + repr(t.text), t.line);
            return t;
        }

        void expectEndList() {
            Tok t = next();
            if (!(t.kind.equals("num") && t.text.equals("-1"))) {
                throw err("expected end of list \"-1\", found " + repr(t.text), t.line);
            }
        }

        String ident(String what) {
            Tok t = next();
            if (!t.kind.equals("id") && !t.kind.equals("num")) {
                throw err("expected " + what + " name, found " + repr(t.text), t.line);
            }
            return t.text;
        }

        // -- values
        Value value(String what) {
            Tok t = next();
            if (t.kind.equals("num")) return new Value(lstripPlus(t.text), parseNum(t.text));
            if (t.kind.equals("var")) return lookup(t);
            throw err("expected a number for " + what + ", found " + repr(t.text), t.line);
        }

        boolean isValue() {
            return isValue(0);
        }

        boolean isValue(int k) {
            Tok t = peek(k);
            return t != null && (t.kind.equals("num") || t.kind.equals("var"))
                    && !(t.kind.equals("num") && t.text.equals("-1"));
        }

        Value lookup(Tok t) {
            String name = t.text;
            if (sweeps.containsKey(name)) {
                if (!usedSweeps.contains(name)) usedSweeps.add(name);
                return new Value("0", 0.0);
            }
            if (!params.containsKey(name)) throw err("parameter " + name + " is used but not defined", t.line);
            return params.get(name);
        }

        List<Value> valueList(String what) {
            List<Value> vals = new ArrayList<Value>();
            while (!atEndList()) vals.add(value(what));
            expectEndList();
            return vals;
        }

        // -- SPEX parameters
        void parameters() {
            while (peek() != null && peek().kind.equals("var") && peek(1) != null && peek(1).text.equals("=")) {
                Tok vt = next();
                next();
                if (at("[")) {
                    sweeps.put(vt.text, vt.line);
                    int depth = 0;
                    while (true) {
                        Tok t = next();
                        if (t.text.equals("[")) {
                            depth++;
                        } else if (t.text.equals("]")) {
                            depth--;
                            if (depth == 0) break;
                        }
                    }
                    continue;
                }
                int start = pos;
                double v;
                try {
                    v = expr();
                } catch (PowOverflow e) {
                    v = Double.POSITIVE_INFINITY;
                }
                if (Double.isNaN(v) || Double.isInfinite(v)) {
                    throw err("parameter " + vt.text + " evaluates to a non-finite value", vt.line);
                }
                boolean single = pos - start == 1 && toks.get(start).kind.equals("num");
                params.put(vt.text, new Value(single ? lstripPlus(toks.get(start).text) : formatNumber(v), v));
            }
        }

        double expr() {
            double v = term();
            while (true) {
                Tok t = peek();
                if (t != null && t.kind.equals("p") && (t.text.equals("+") || t.text.equals("-"))) {
                    String op = next().text;
                    double r = term();
                    v = op.equals("+") ? v + r : v - r;
                } else if (t != null && t.kind.equals("num") && (t.text.charAt(0) == '+' || t.text.charAt(0) == '-')) {
                    // "$y -1" tokenizes the operator into the number; parameter definitions are followed by
                    // another "$x =" or by "G", never by a number, so a signed number here is a subtraction
                    next();
                    v = v + parseNum(t.text);
                } else {
                    return v;
                }
            }
        }

        double term() {
            double v = factor();
            while (at("*") || at("/")) {
                Tok ot = next();
                String op = ot.text;
                double r = factor();
                if (op.equals("/") && r == 0) throw err("division by zero in a parameter expression", ot.line);
                v = op.equals("*") ? v * r : v / r;
            }
            return v;
        }

        double factor() {
            double b = unary();
            if (at("^")) {
                next();
                return pyPow(b, factor());
            }
            return b;
        }

        double unary() {
            if (at("-")) {
                next();
                return -unary();
            }
            if (at("+")) {
                next();
                return unary();
            }
            if (at("(")) {
                next();
                double v = expr();
                expect(")");
                return v;
            }
            Tok t = next();
            if (t.kind.equals("num")) return parseNum(t.text);
            if (t.kind.equals("var")) {
                if (sweeps.containsKey(t.text)) {
                    throw unsupported("SRVN (line " + t.line + "): a parameter expression uses the SPEX sweep "
                            + t.text + "; LINE reads one value per parameter, so give it a scalar value");
                }
                return lookup(t).value;
            }
            throw err("malformed parameter expression at " + repr(t.text), t.line);
        }

        // -- document
        Model parse() {
            Model m = new Model();
            parameters();
            expect("G");
            general(m);
            if (!at("P")) throw err("expected the processor section \"P\"", line());
            next();
            next(); // declared count, informational
            processors(m);
            if (at("U")) {
                next();
                next();
                groups(m);
            }
            expect("T");
            next();
            tasks(m);
            expect("E");
            next();
            entries(m);
            while (at("A")) {
                next();
                activities(m);
            }
            if (at("R")) {
                next();
                int depth = 0;
                while (true) {
                    Tok t = next();
                    if (t.text.equals("[") || t.text.equals("(")) {
                        depth++;
                    } else if (t.text.equals("]") || t.text.equals(")")) {
                        depth--;
                    } else if (depth == 0 && t.kind.equals("num") && t.text.equals("-1")) {
                        break;
                    }
                }
            }
            // observation pairs may trail the document
            peek();
            if (pos < toks.size()) {
                Tok t = toks.get(pos);
                throw err("unexpected " + repr(t.text) + " after the last section", t.line);
            }
            if (!usedSweeps.isEmpty()) {
                throw unsupported("SRVN: the model uses the SPEX sweep parameter(s) " + String.join(", ", usedSweeps)
                        + "; LINE reads one value per parameter, so give each a scalar value (e.g. \""
                        + usedSweeps.get(0) + " = 1\")");
            }
            return m;
        }

        void general(Model m) {
            if (peek() != null && peek().kind.equals("str")) m.comment = next().text;
            String[] names = {"conv_val", "it_limit", "print_int", "underrelax_coeff"};
            int k = 0;
            while (!atEndList()) {
                if (k >= names.length) throw err("too many values in the general section", line());
                m.solverNames.add(names[k]);
                m.solverVals.add(value(names[k]));
                k++;
            }
            expectEndList();
        }

        void processors(Model m) {
            while (!atEndList()) {
                int ln = line();
                expect("p");
                String name = ident("processor");
                if (m.procBy.containsKey(name)) throw err("processor \"" + name + "\" is declared twice", ln);
                Tok t = next();
                if (!PROC_SCHED.containsKey(t.text)) {
                    throw err("unknown processor scheduling flag " + repr(t.text) + " for \"" + name + "\"", t.line);
                }
                Proc p = new Proc();
                p.name = name;
                p.sched = PROC_SCHED.get(t.text);
                if (t.text.equals("c") || t.text.equals("s")) p.quantum = value("quantum");
                while (true) {
                    if (at("m")) {
                        next();
                        p.mult = value("multiplicity");
                    } else if (at("i")) {
                        next();
                        p.sched = "inf";
                    } else if (at("r")) {
                        next();
                        p.repl = value("replication");
                    } else if (at("R")) {
                        next();
                        p.speed = value("speed factor");
                    } else {
                        break;
                    }
                }
                m.procs.add(p);
                m.procBy.put(name, p);
            }
            expectEndList();
        }

        void groups(Model m) {
            while (!atEndList()) {
                int ln = line();
                expect("g");
                String name = ident("group");
                Value share = value("share");
                boolean cap = false;
                if (at("c")) {
                    next();
                    cap = true;
                }
                String proc = ident("processor");
                if (!m.procBy.containsKey(proc)) {
                    throw err("group \"" + name + "\" names the undeclared processor \"" + proc + "\"", ln);
                }
                Group g = new Group();
                g.name = name;
                g.share = share;
                g.cap = cap;
                m.groups.add(g);
                m.procBy.get(proc).groups.add(g);
            }
            expectEndList();
        }

        void tasks(Model m) {
            List<Object[]> fans = new ArrayList<Object[]>();   // (kind, src, dst, Value, line)
            while (!atEndList()) {
                int ln = line();
                Tok t = next();
                if (t.text.equals("I") || t.text.equals("O")) {
                    String src = ident("task");
                    String dst = ident("task");
                    fans.add(new Object[]{t.text, src, dst, value("fan value"), t.line});
                    continue;
                }
                if (!t.text.equals("t")) throw err("expected a task declaration \"t\", found " + repr(t.text), t.line);
                String name = ident("task");
                if (m.taskBy.containsKey(name)) throw err("task \"" + name + "\" is declared twice", ln);
                Tok st = next();
                if (!TASK_SCHED.containsKey(st.text)) {
                    throw err("unknown task scheduling flag " + repr(st.text) + " for \"" + name + "\"", st.line);
                }
                Task task = new Task();
                task.name = name;
                task.sched = TASK_SCHED.get(st.text);
                while (!atEndList()) task.entries.add(ident("entry"));
                expectEndList();
                task.proc = ident("processor");
                if (!m.procBy.containsKey(task.proc)) {
                    throw err("task \"" + name + "\" runs on the undeclared processor \"" + task.proc + "\"", ln);
                }
                while (true) {
                    if (isValue()) {
                        task.prio = value("priority");
                    } else if (at("z")) {
                        next();
                        task.think = value("think time");
                    } else if (at("m")) {
                        next();
                        task.mult = value("multiplicity");
                    } else if (at("i")) {
                        next();
                        task.sched = "inf";
                    } else if (at("r")) {
                        next();
                        task.repl = value("replication");
                    } else if (at("g")) {
                        next();
                        task.group = ident("group");
                    } else if (at("q")) {
                        next();
                        task.qlen = value("queue length");
                    } else {
                        break;
                    }
                }
                for (String e : task.entries) {
                    if (m.entries.containsKey(e)) throw err("entry \"" + e + "\" is declared twice", ln);
                    Entry en = new Entry();
                    en.name = e;
                    en.task = name;
                    m.entries.put(e, en);
                    m.entryOrder.add(e);
                }
                m.tasks.add(task);
                m.taskBy.put(name, task);
                Proc proc = m.procBy.get(task.proc);
                if (task.group != null) {
                    Group g = null;
                    for (Group x : proc.groups) {
                        if (x.name.equals(task.group)) {
                            g = x;
                            break;
                        }
                    }
                    if (g == null) {
                        throw err("task \"" + name + "\" names group \"" + task.group
                                + "\", which processor \"" + proc.name + "\" does not declare", ln);
                    }
                    g.tasks.add(task);
                } else {
                    proc.tasks.add(task);
                }
            }
            expectEndList();
            for (Object[] f : fans) {
                String kind = (String) f[0];
                String src = (String) f[1];
                String dst = (String) f[2];
                Value val = (Value) f[3];
                int ln = (Integer) f[4];
                for (String nm : new String[]{src, dst}) {
                    if (!m.taskBy.containsKey(nm)) {
                        throw err("fan-" + (kind.equals("I") ? "in" : "out") + " names the undeclared task \"" + nm + "\"", ln);
                    }
                }
                if (kind.equals("O")) m.taskBy.get(src).fanout.add(new Fan(dst, val));
                else m.taskBy.get(dst).fanin.add(new Fan(src, val));
            }
        }

        Entry entry(Model m, String name, int ln) {
            if (!m.entries.containsKey(name)) throw err("entry \"" + name + "\" is not declared by any task", ln);
            return m.entries.get(name);
        }

        static Act phase(Entry e, int k) {
            Act a = e.phases.get(k);
            if (a == null) {
                a = new Act(null);
                e.phases.put(k, a);
            }
            return a;
        }

        void entries(Model m) {
            while (!atEndList()) {
                Tok t = next();
                int ln = t.line;
                String k = t.text;
                if (k.equals("s") || k.equals("c") || k.equals("f") || k.equals("Z") || k.equals("M")) {
                    Entry e = entry(m, ident("entry"), ln);
                    List<Value> vals = valueList("phase value");
                    for (int ph = 1; ph <= vals.size(); ph++) phase(e, ph).set(k, vals.get(ph - 1));
                } else if (k.equals("y") || k.equals("z")) {
                    Entry e = entry(m, ident("entry"), ln);
                    String dst = ident("entry");
                    entry(m, dst, ln);
                    List<Value> vals = valueList("call count");
                    for (int ph = 1; ph <= vals.size(); ph++) {
                        phase(e, ph).calls.add(new Call(k.equals("y") ? "synch-call" : "asynch-call", dst, vals.get(ph - 1)));
                    }
                } else if (k.equals("F")) {
                    Entry e = entry(m, ident("entry"), ln);
                    String dst = ident("entry");
                    entry(m, dst, ln);
                    e.fwd.add(new Fwd(dst, value("forwarding probability")));
                    if (atEndList()) next();
                } else if (k.equals("a")) {
                    Entry e = entry(m, ident("entry"), ln);
                    e.arrival = value("arrival rate");
                } else if (k.equals("A")) {
                    Entry e = entry(m, ident("entry"), ln);
                    e.start = ident("activity");
                } else if (k.equals("p")) {
                    Entry e = entry(m, ident("entry"), ln);
                    e.prio = value("priority");
                } else if (k.equals("P") || k.equals("V")) {
                    Entry e = entry(m, ident("entry"), ln);
                    e.sem = k.equals("P") ? "signal" : "wait";
                } else if (RWLOCK.containsKey(k)) {
                    Entry e = entry(m, ident("entry"), ln);
                    e.rw = RWLOCK.get(k);
                } else if (k.equals("H")) {
                    entry(m, ident("entry"), ln);
                    value("phase");
                    histogram();
                } else {
                    throw err("unknown entry declaration " + repr(k), ln);
                }
            }
            expectEndList();
        }

        /** {@code min : max nbins [type]}; a request for output, so it is read and dropped. */
        void histogram() {
            value("histogram minimum");
            expect(":");
            value("histogram maximum");
            value("histogram bins");
            if (at("log") || at("sqrt") || at("linear")) next();
        }

        void activities(Model m) {
            int ln = line();
            String tname = ident("task");
            if (!m.taskBy.containsKey(tname)) throw err("activity section for the undeclared task \"" + tname + "\"", ln);
            if (m.acts.containsKey(tname)) throw err("task \"" + tname + "\" has two activity sections", ln);
            ActSection A = new ActSection();
            m.acts.put(tname, A);
            while (!(atEndList() || at(":"))) {
                Tok t = next();
                String k = t.text;
                if (!(k.equals("s") || k.equals("c") || k.equals("f") || k.equals("Z") || k.equals("M")
                        || k.equals("y") || k.equals("z") || k.equals("H"))) {
                    throw err("unknown activity declaration " + repr(k) + " in task \"" + tname + "\"", t.line);
                }
                Act a = act(A, ident("activity"));
                if (k.equals("y") || k.equals("z")) {
                    String dst = ident("entry");
                    entry(m, dst, t.line);
                    a.calls.add(new Call(k.equals("y") ? "synch-call" : "asynch-call", dst, value("call count")));
                } else if (k.equals("H")) {
                    histogram();
                } else {
                    a.set(k, value("activity value"));
                }
            }
            if (at(":")) {
                next();
                while (true) {
                    connection(A, m, tname);
                    if (at(";")) {
                        next();
                        continue;
                    }
                    break;
                }
            }
            expectEndList();
            for (List<String> names : A.prec) {
                for (String nm : names) {
                    if (!A.by.containsKey(nm)) {
                        throw err("activity \"" + nm + "\" of task \"" + tname
                                + "\" is used in the precedence graph but not defined", ln);
                    }
                }
            }
        }

        static Act act(ActSection A, String name) {
            Act a = A.by.get(name);
            if (a == null) {
                a = new Act(name);
                A.by.put(name, a);
                A.defs.add(a);
            }
            return a;
        }

        String actref(ActSection A, Model m) {
            String name = ident("activity");
            if (at("[")) {
                next();
                while (true) {
                    String e = ident("entry");
                    entry(m, e, line());
                    A.replies.add(new String[]{e, name});
                    if (at(",")) {
                        next();
                        continue;
                    }
                    break;
                }
                expect("]");
            }
            return name;
        }

        void connection(ActSection A, Model m, String tname) {
            Conn rec = new Conn();
            rec.pre.add(actref(A, m));
            rec.preKind = "pre";
            if (at("&")) {
                rec.preKind = "pre-AND";
                while (at("&")) {
                    next();
                    rec.pre.add(actref(A, m));
                }
                if (at("(")) {
                    next();
                    rec.quorum = value("quorum");
                    expect(")");
                }
            } else if (at("+")) {
                rec.preKind = "pre-OR";
                while (at("+")) {
                    next();
                    rec.pre.add(actref(A, m));
                }
            }
            A.prec.add(rec.pre);
            if (at("->")) {
                next();
                if (at("(")) {
                    while (true) {
                        expect("(");
                        Value p = value("branch probability");
                        expect(")");
                        rec.postNames.add(actref(A, m));
                        rec.postVals.add(p);
                        if (at("+")) {
                            next();
                            continue;
                        }
                        break;
                    }
                    rec.postKind = "post-OR";
                } else if (isValue() && peek(1) != null && peek(1).text.equals("*")) {
                    Value count = value("loop count");
                    expect("*");
                    String body = actref(A, m);
                    String end = null;
                    if (at(",")) {
                        next();
                        end = actref(A, m);
                    }
                    rec.postKind = "post-LOOP";
                    rec.postNames.add(body);
                    rec.postVals.add(count);
                    rec.end = end;
                } else {
                    rec.postNames.add(actref(A, m));
                    String kind = "post";
                    if (at("&")) {
                        kind = "post-AND";
                        while (at("&")) {
                            next();
                            rec.postNames.add(actref(A, m));
                        }
                    } else if (at("+")) {
                        throw err("an OR fork in task \"" + tname + "\" needs a probability on each branch, \"(p) act\"",
                                line());
                    }
                    for (int i = 0; i < rec.postNames.size(); i++) rec.postVals.add(null);
                    rec.postKind = kind;
                }
                List<String> names = new ArrayList<String>(rec.postNames);
                if (rec.end != null && !rec.end.isEmpty()) names.add(rec.end);
                A.prec.add(names);
            }
            A.conns.add(rec);
        }
    }

    // ------------------------------------------------------- emission

    private static String esc(String s) {
        return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace("\"", "&quot;");
    }

    private static String attr(String name, Value v) {
        return " " + name + "=\"" + esc(v.text) + "\"";
    }

    private static boolean nz(Value v) {
        return v != null && v.value != 0;
    }

    private static void emitActivity(List<String> out, String ind, String head, Act a) {
        // lqn-core.xsd requires host-demand-mean, and parseXML reads an absent one as NaN, not 0, so it is always written
        StringBuilder s = new StringBuilder(" host-demand-mean=\"" + esc(a.s != null ? a.s.text : "0") + "\"");
        if (a.c != null && nz(a.s)) s.append(attr("host-demand-cvsq", a.c));
        if (nz(a.Z)) s.append(attr("think-time", a.Z));
        if (nz(a.M)) s.append(attr("max-service-time", a.M));
        List<Call> calls = new ArrayList<Call>();
        for (Call c : a.calls) if (c.v.value != 0) calls.add(c);
        if (nz(a.f) && !calls.isEmpty()) s.append(" call-order=\"DETERMINISTIC\"");
        if (calls.isEmpty()) {
            out.add(ind + "<activity" + head + s + "/>");
            return;
        }
        out.add(ind + "<activity" + head + s + ">");
        for (Call c : calls) {
            out.add(ind + "  <" + c.kind + " dest=\"" + esc(c.dst) + "\" calls-mean=\"" + esc(c.v.text) + "\"/>");
        }
        out.add(ind + "</activity>");
    }

    private static void emitTask(List<String> out, String ind, Task t, Model m) {
        StringBuilder s = new StringBuilder(ind + "<task name=\"" + esc(t.name) + "\" scheduling=\"" + t.sched + "\"");
        if (t.mult != null && !t.sched.equals("inf") && t.mult.value != 1) s.append(attr("multiplicity", t.mult));
        if (t.repl != null && t.repl.value != 1) s.append(attr("replication", t.repl));
        if (nz(t.think)) s.append(attr("think-time", t.think));
        if (t.prio != null) s.append(attr("priority", t.prio));
        if (t.qlen != null) s.append(attr("queue-length", t.qlen));
        out.add(s + ">");
        String i2 = ind + "  ";
        for (Fan f : t.fanin) out.add(i2 + "<fan-in source=\"" + esc(f.other) + "\" value=\"" + esc(f.v.text) + "\"/>");
        for (Fan f : t.fanout) out.add(i2 + "<fan-out dest=\"" + esc(f.other) + "\" value=\"" + esc(f.v.text) + "\"/>");
        for (String en : t.entries) {
            Entry e = m.entries.get(en);
            if (e.start != null && !e.phases.isEmpty()) {
                throw err("entry \"" + en + "\" declares both a start activity and phase parameters", null);
            }
            StringBuilder es = new StringBuilder(i2 + "<entry name=\"" + esc(en) + "\" type=\""
                    + (e.start != null ? "NONE" : "PH1PH2") + "\"");
            if (nz(e.arrival)) es.append(attr("open-arrival-rate", e.arrival));
            if (e.prio != null) es.append(attr("priority", e.prio));
            if (e.sem != null) es.append(" semaphore=\"").append(e.sem).append("\"");
            if (e.rw != null) es.append(" rwlock=\"").append(e.rw).append("\"");
            List<String> body = new ArrayList<String>();
            String i3 = i2 + "  ";
            for (Fwd f : e.fwd) body.add(i3 + "<forwarding dest=\"" + esc(f.dst) + "\" prob=\"" + esc(f.p.text) + "\"/>");
            if (e.start == null) {
                List<Integer> keep = new ArrayList<Integer>();
                for (Map.Entry<Integer, Act> kv : e.phases.entrySet()) {
                    Act ph = kv.getValue();
                    boolean anyCall = false;
                    for (Call c : ph.calls) if (c.v.value != 0) anyCall = true;
                    if (nz(ph.s) || nz(ph.Z) || anyCall) keep.add(kv.getKey());
                }
                if (!keep.isEmpty()) {
                    body.add(i3 + "<entry-phase-activities>");
                    for (int k : keep) {
                        String head = " name=\"" + esc(en + "_" + k) + "\" phase=\"" + k + "\"";
                        emitActivity(body, i3 + "  ", head, e.phases.get(k));
                    }
                    body.add(i3 + "</entry-phase-activities>");
                }
            }
            if (!body.isEmpty()) {
                out.add(es + ">");
                out.addAll(body);
                out.add(i2 + "</entry>");
            } else {
                out.add(es + "/>");
            }
        }
        ActSection A = m.acts.get(t.name);
        if (A != null) {
            Map<String, String> bound = new HashMap<String, String>();
            for (String en : t.entries) {
                String st = m.entries.get(en).start;
                if (st != null && !bound.containsKey(st)) bound.put(st, en);
            }
            out.add(i2 + "<task-activities>");
            String i3 = i2 + "  ";
            for (Act a : A.defs) {
                String head = " name=\"" + esc(a.name) + "\"";
                if (bound.containsKey(a.name)) head += " bound-to-entry=\"" + esc(bound.get(a.name)) + "\"";
                emitActivity(out, i3, head, a);
            }
            String i4 = i3 + "  ", i5 = i3 + "    ";
            for (Conn rec : A.conns) {
                out.add(i3 + "<precedence>");
                String q = "";
                if (rec.quorum != null && rec.quorum.value != rec.pre.size()) q = attr("quorum", rec.quorum);
                out.add(i4 + "<" + rec.preKind + q + ">");
                for (String nm : rec.pre) out.add(i5 + "<activity name=\"" + esc(nm) + "\"/>");
                out.add(i4 + "</" + rec.preKind + ">");
                if (rec.postKind != null) {
                    String e = rec.end == null ? "" : " end=\"" + esc(rec.end) + "\"";
                    out.add(i4 + "<" + rec.postKind + e + ">");
                    for (int i = 0; i < rec.postNames.size(); i++) {
                        String nm = rec.postNames.get(i);
                        if (rec.postKind.equals("post-OR")) {
                            out.add(i5 + "<activity name=\"" + esc(nm) + "\"" + attr("prob", rec.postVals.get(i)) + "/>");
                        } else if (rec.postKind.equals("post-LOOP")) {
                            out.add(i5 + "<activity name=\"" + esc(nm) + "\"" + attr("count", rec.postVals.get(i)) + "/>");
                        } else {
                            out.add(i5 + "<activity name=\"" + esc(nm) + "\"/>");
                        }
                    }
                    out.add(i4 + "</" + rec.postKind + ">");
                }
                out.add(i3 + "</precedence>");
            }
            List<String> order = new ArrayList<String>();
            for (String[] r : A.replies) if (!order.contains(r[0])) order.add(r[0]);
            for (String en : order) {
                String owner = m.entries.get(en).task;
                if (!owner.equals(t.name)) {
                    throw err("activity of task \"" + t.name + "\" replies to entry \"" + en + "\" of task \"" + owner + "\"", null);
                }
                out.add(i3 + "<reply-entry name=\"" + esc(en) + "\">");
                List<String> seen = new ArrayList<String>();
                for (String[] r : A.replies) {
                    if (r[0].equals(en) && !seen.contains(r[1])) {
                        seen.add(r[1]);
                        out.add(i4 + "<reply-activity name=\"" + esc(r[1]) + "\"/>");
                    }
                }
                out.add(i3 + "</reply-entry>");
            }
            out.add(i2 + "</task-activities>");
        } else {
            for (String en : t.entries) {
                Entry e = m.entries.get(en);
                if (e.start != null) {
                    throw err("entry \"" + en + "\" starts at activity \"" + e.start + "\", but task \"" + t.name
                            + "\" has no activity section", null);
                }
            }
        }
        out.add(ind + "</task>");
    }

    // ------------------------------------------------------- public API

    /**
     * Translates SRVN text into an LQN XML document.
     *
     * @param src  the SRVN document text
     * @param name the model name written to {@code <lqn-model name=...>}
     * @return the LQN XML document, newline-terminated
     * @throws LineInputException       ({@code LINE:input:Format}) on a syntax or reference error
     * @throws LineUnsupportedException ({@code LINE:unsupported:Format}) when the model uses a SPEX sweep
     */
    public static String translate(String src, String name) {
        Parser p = new Parser(src);
        Model m = p.parse();
        List<String> out = new ArrayList<String>();
        out.add("<?xml version=\"1.0\"?>");
        out.add("<lqn-model name=\"" + esc(name) + "\" description=\"srvn2lqnx\">");
        StringBuilder s = new StringBuilder("  <solver-params comment=\"" + esc(m.comment) + "\"");
        for (int i = 0; i < m.solverNames.size(); i++) s.append(attr(m.solverNames.get(i), m.solverVals.get(i)));
        if (!p.pragmas.isEmpty()) {
            out.add(s + ">");
            for (String[] kv : p.pragmas) {
                out.add("    <pragma param=\"" + esc(kv[0]) + "\" value=\"" + esc(kv[1]) + "\"/>");
            }
            out.add("  </solver-params>");
        } else {
            out.add(s + "/>");
        }
        for (Proc proc : m.procs) {
            StringBuilder ps = new StringBuilder("  <processor name=\"" + esc(proc.name) + "\" scheduling=\"" + proc.sched + "\"");
            if (proc.quantum != null) ps.append(attr("quantum", proc.quantum));
            if (proc.mult != null && !proc.sched.equals("inf") && proc.mult.value != 1) ps.append(attr("multiplicity", proc.mult));
            if (proc.repl != null && proc.repl.value != 1) ps.append(attr("replication", proc.repl));
            if (proc.speed != null && proc.speed.value != 1) ps.append(attr("speed-factor", proc.speed));
            out.add(ps + ">");
            for (Group g : proc.groups) {
                out.add("    <group name=\"" + esc(g.name) + "\"" + attr("share", g.share) + (g.cap ? " cap=\"true\"" : "") + ">");
                for (Task t : g.tasks) emitTask(out, "      ", t, m);
                out.add("    </group>");
            }
            for (Task t : proc.tasks) emitTask(out, "    ", t, m);
            out.add("  </processor>");
        }
        out.add("</lqn-model>");
        return String.join("\n", out) + "\n";
    }

    /**
     * Reads a file as text the way Python's text mode does: UTF-8 with malformed bytes replaced, and
     * {@code \r\n} / {@code \r} line ends read as {@code \n}.
     *
     * @param path the file path
     * @return the file text
     * @throws IOException if the file cannot be read
     */
    public static String readText(String path) throws IOException {
        String s = new String(Files.readAllBytes(Paths.get(path)), StandardCharsets.UTF_8);
        return s.replace("\r\n", "\n").replace('\r', '\n');
    }

    /**
     * The model name of a file: its basename without the extension.
     *
     * @param path the file path
     * @return the name
     */
    public static String modelName(String path) {
        String base = new File(path).getName();
        int first = 0;
        while (first < base.length() && base.charAt(first) == '.') first++;
        int dot = base.lastIndexOf('.');
        return dot > first ? base.substring(0, dot) : base;
    }

    /**
     * Translates an SRVN file into an LQN XML document, naming the model after the file's basename without
     * its extension.
     *
     * @param path the SRVN file
     * @return the LQN XML document
     * @throws IOException if the file cannot be read
     */
    public static String translateFile(String path) throws IOException {
        return translate(readText(path), modelName(path));
    }

    /**
     * True when the file holds SRVN text rather than XML: its first non-blank character is not {@code '<'}.
     *
     * @param path the file path
     * @return whether the file is SRVN text
     */
    public static boolean isSrvnFile(String path) {
        byte[] buf = new byte[4096];
        int n = 0;
        try (InputStream in = new FileInputStream(path)) {
            int r;
            while (n < buf.length && (r = in.read(buf, n, buf.length - n)) > 0) n += r;
        } catch (IOException e) {
            throw new LineInputException(ErrorId.input("File"), "File cannot be read: " + path, e);
        }
        String head = new String(buf, 0, n, StandardCharsets.UTF_8);
        int i = 0;
        while (i < head.length() && isSpace(head.charAt(i))) i++;
        return i >= head.length() || head.charAt(i) != '<';
    }
}
