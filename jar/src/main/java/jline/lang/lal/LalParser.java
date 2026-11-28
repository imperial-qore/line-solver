package jline.lang.lal;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Recursive-descent parser for {@code .lal} sources (Python {@code core.Parser}).
 * Agents declare states, an initial state or an initial distribution
 * ({@code initial [p0, ...]}), and active, passive or immediate transitions
 * ({@code (a, immediate[, weight = w][, priority = p])}).
 */
final class LalParser {
    private static final Pattern TOKEN = Pattern.compile(
            "\\s+|#[^\\n]*|->|-?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?|[A-Za-z_][A-Za-z_0-9]*|[{}\\[\\]():;,=.<>]");
    private static final Pattern PRIORITY = Pattern.compile("-?\\d+");
    private static final Pattern NUMERIC = Pattern.compile(
            "[+-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?");

    private final List<String> tokens = new ArrayList<String>();
    private final List<Integer> lines = new ArrayList<Integer>();
    private int i = 0;
    private final Map<String, Double> params = new HashMap<String, Double>();

    LalParser(String source) {
        int pos = 0;
        int line = 1;
        Matcher m = TOKEN.matcher(source);
        while (pos < source.length()) {
            m.region(pos, source.length());
            if (!m.lookingAt() || m.end() == pos) {
                throw new IllegalArgumentException("Unexpected character at line " + line + ": "
                        + pyRepr(String.valueOf(source.charAt(pos))));
            }
            String s = m.group();
            if (!s.trim().isEmpty() && !s.startsWith("#")) {
                tokens.add(s);
                lines.add(line);
            }
            for (int k = 0; k < s.length(); k++) if (s.charAt(k) == '\n') line++;
            pos = m.end();
        }
    }

    static String pyRepr(String s) {
        if (s.indexOf('\'') >= 0 && s.indexOf('"') < 0) return "\"" + s + "\"";
        return "'" + s.replace("\\", "\\\\").replace("'", "\\'") + "'";
    }

    /** Python {@code float(str)} for the token forms the lexer produces. */
    static Double pyFloat(String token) {
        if (NUMERIC.matcher(token).matches()) return Double.parseDouble(token);
        String t = token.toLowerCase();
        if (t.equals("inf") || t.equals("infinity")) return Double.POSITIVE_INFINITY;
        if (t.equals("nan")) return Double.NaN;
        return null;
    }

    private String peek() { return i < tokens.size() ? tokens.get(i) : null; }

    private String take() { return take(null); }

    private String take(String expected) {
        if (i == tokens.size()) {
            throw new IllegalArgumentException("Unexpected end of input; expected " + (expected == null ? "token" : expected));
        }
        String tok = tokens.get(i);
        if (expected != null && !tok.equals(expected)) {
            throw new IllegalArgumentException("Line " + lines.get(i) + ": expected " + pyRepr(expected) + ", got " + pyRepr(tok));
        }
        i++;
        return tok;
    }

    private String name() {
        String value = take();
        if (!Agent.IDENT.matcher(value).matches()) throw new IllegalArgumentException("Expected identifier, got " + pyRepr(value));
        return value;
    }

    private double number() {
        String value = take();
        Double n = pyFloat(value);
        if (n == null) {
            if (!params.containsKey(value)) throw new IllegalArgumentException("Unknown parameter " + pyRepr(value));
            n = params.get(value);
        }
        if (Double.isNaN(n) || Double.isInfinite(n) || n <= 0) {
            throw new IllegalArgumentException("Rates and weights must be finite and positive");
        }
        return n;
    }

    private Endpoint endpoint() {
        String a = name();
        take(".");
        return new Endpoint(a, name());
    }

    LalModel parse() {
        LinkedHashMap<String, AgentRecord> agents = new LinkedHashMap<String, AgentRecord>();
        List<Sync> syncs = new ArrayList<Sync>();
        List<MinSync> minSyncs = new ArrayList<MinSync>();
        while (peek() != null) {
            String kind = take();
            if (kind.equals("param")) {
                String nm = name();
                take("=");
                double value = number();
                take(";");
                if (params.containsKey(nm)) throw new IllegalArgumentException("Duplicate parameter " + nm);
                params.put(nm, value);
            } else if (kind.equals("agent")) {
                String nm = name();
                take("{");
                take("state");
                List<String> states = new ArrayList<String>();
                states.add(name());
                while (",".equals(peek())) { take(","); states.add(name()); }
                take(";");
                take("initial");
                double[] distribution = null;
                String initial;
                if ("[".equals(peek())) {
                    // initial [p_0, ..., p_n]: a distribution over the declared states, in order
                    take("[");
                    List<Double> v = new ArrayList<Double>();
                    while (true) {
                        String tok = take();
                        Double x = pyFloat(tok);
                        if (x == null) throw new IllegalArgumentException("could not convert string to float: " + pyRepr(tok));
                        v.add(x);
                        if (!",".equals(peek())) break;
                        take(",");
                    }
                    take("]");
                    if (v.size() != states.size()) {
                        throw new IllegalArgumentException("initial distribution of " + nm + " needs one probability per state");
                    }
                    distribution = new double[v.size()];
                    int first = -1;
                    for (int k = 0; k < distribution.length; k++) {
                        distribution[k] = v.get(k);
                        if (first < 0 && distribution[k] > 0) first = k;
                    }
                    initial = states.get(first < 0 ? 0 : first);
                } else {
                    initial = name();
                }
                take(";");
                List<Transition> transitions = new ArrayList<Transition>();
                while (!"}".equals(peek())) {
                    String source = name();
                    take(":");
                    take("(");
                    String action = name();
                    take(",");
                    String role = take();
                    double value;
                    int priority = 0;
                    if (role.equals("rate")) {
                        take("=");
                        value = number();
                        role = Transition.ACTIVE;
                    } else if (role.equals("passive")) {
                        value = 1.0;
                        if (",".equals(peek())) { take(","); take("weight"); take("="); value = number(); }
                    } else if (role.equals("immediate")) {
                        // s: (a, immediate[, weight = w][, priority = p]) -> t;
                        value = 1.0;
                        while (",".equals(peek())) {
                            take(",");
                            String key = take();
                            take("=");
                            if (key.equals("weight")) {
                                value = number();
                            } else if (key.equals("priority")) {
                                String raw = take();
                                if (!PRIORITY.matcher(raw).matches()) throw new IllegalArgumentException("priority must be an integer");
                                priority = Integer.parseInt(raw);
                            } else {
                                throw new IllegalArgumentException("Unknown immediate attribute " + pyRepr(key));
                            }
                        }
                    } else {
                        throw new IllegalArgumentException("Unknown action role " + pyRepr(role));
                    }
                    take(")");
                    take("->");
                    String target = name();
                    take(";");
                    transitions.add(new Transition(source, action, role, value, null, target, priority, null));
                }
                take("}");
                if (agents.containsKey(nm)) throw new IllegalArgumentException("Duplicate agent " + nm);
                if (new HashSet<String>(states).size() != states.size() || !states.contains(initial)) {
                    throw new IllegalArgumentException("Invalid states or initial state in " + nm);
                }
                for (Transition t : transitions) {
                    if (!states.contains(t.getSource()) || !states.contains(t.getTarget())) {
                        throw new IllegalArgumentException("Unknown state in " + nm);
                    }
                }
                agents.put(nm, new AgentRecord(nm, states, initial, transitions, distribution, false, null, null));
            } else if (kind.equals("system")) {
                take("{");
                while (!"}".equals(peek())) {
                    String k = take();
                    if (k.equals("synchronize_min")) {
                        List<Endpoint> active = new ArrayList<Endpoint>();
                        active.add(endpoint());
                        while (",".equals(peek())) { take(","); active.add(endpoint()); }
                        List<Endpoint> partners = new ArrayList<Endpoint>();
                        if ("->".equals(peek())) {
                            take("->");
                            partners.add(endpoint());
                            while (",".equals(peek())) { take(","); partners.add(endpoint()); }
                        }
                        take(";");
                        minSyncs.add(new MinSync(active, partners));
                        continue;
                    }
                    if (!k.equals("synchronize")) throw new IllegalArgumentException("Unknown synchronization " + pyRepr(k));
                    Endpoint a = endpoint();
                    take("->");
                    List<Endpoint> partners = new ArrayList<Endpoint>();
                    partners.add(endpoint());
                    while (",".equals(peek())) { take(","); partners.add(endpoint()); }
                    take(";");
                    syncs.add(new Sync(a, partners));
                }
                take("}");
            } else {
                throw new IllegalArgumentException("Unknown declaration " + pyRepr(kind));
            }
        }
        LalModel model = new LalModel(agents, syncs, minSyncs);
        LalCore.validateModel(model, true);
        return model;
    }
}
