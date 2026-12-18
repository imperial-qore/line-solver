package jline.io;

import org.xml.sax.Attributes;
import org.xml.sax.InputSource;
import org.xml.sax.SAXException;
import org.xml.sax.SAXParseException;
import org.xml.sax.helpers.DefaultHandler;

import javax.xml.parsers.ParserConfigurationException;
import javax.xml.parsers.SAXParser;
import javax.xml.parsers.SAXParserFactory;
import java.io.IOException;
import java.io.StringReader;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Deque;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/**
 * SRVN output: translates an LQN XML document into SRVN text (the LQNS {@code .in} grammar).
 * <p>
 * The writer is the inverse of {@link SRVN2LQNX}: an LQN XML document goes to SRVN text, so
 * {@code LayeredNetwork.writeSRVN} is {@code writeXML} followed by {@link #translate}, and the mapping of a model
 * onto the LQN schema stays in one place. The output is deterministic and byte-identical across the four codebases
 * (the {@code srvn/expected_srvn} golden; Python {@code line_solver.io.srvn_io.lqnx2srvn} is the reference). What
 * SRVN cannot say is refused by name ({@code LINE:unsupported:Format}) rather than dropped: an LQX program, SPEX
 * parameters, a semaphore's initial state, the LINE dialect elements (cache, setup, call groups), and names that
 * are not LQNS identifiers. Requests for output (results, histograms, mva-info) are skipped, as the reader skips
 * them. Entry phases carry no activity names in SRVN, so a phase activity reads back as {@code <entry>_<phase>}.
 */
public final class LQNX2SRVN {

    private LQNX2SRVN() {
    }

    private static final Map<String, String> PROC_LETTER = new HashMap<String, String>();
    private static final Map<String, String> TASK_LETTER = new HashMap<String, String>();
    private static final Map<String, String> RWLOCK_LETTER = new HashMap<String, String>();
    private static final Map<String, String> SEM_LETTER = new HashMap<String, String>();
    private static final Pattern SRVN_NAME = Pattern.compile("[A-Za-z_][A-Za-z0-9_]+\n?");
    // output requests: read and dropped, as the reader drops H, R and observations
    private static final Set<String> OUTPUT_TAGS = new HashSet<String>(Arrays.asList(
            "service-time-distribution", "mva-info", "convergence-collection"));
    private static final String[] ACT_ATTRS = {"name", "phase", "host-demand-mean", "host-demand-cvsq", "call-order",
            "think-time", "max-service-time", "bound-to-entry"};
    private static final String[] PHASE_ACT_ATTRS = Arrays.copyOf(ACT_ATTRS, ACT_ATTRS.length - 1);
    private static final Pattern PY_FLOAT = Pattern.compile(
            "[+-]?(?:(?:[0-9](?:_?[0-9])*(?:\\.(?:[0-9](?:_?[0-9])*)?)?|\\.[0-9](?:_?[0-9])*)"
                    + "(?:[eE][+-]?[0-9](?:_?[0-9])*)?|(?i:inf|infinity|nan))");

    static {
        String[] p = {"fcfs", "f", "hol", "h", "pri", "p", "pp", "p", "rand", "r", "siro", "r", "inf", "i",
                "cfs", "c", "gps", "c", "ps", "s"};
        for (int i = 0; i < p.length; i += 2) PROC_LETTER.put(p[i], p[i + 1]);
        String[] t = {"ref", "r", "fcfs", "n", "hol", "h", "pri", "p", "pp", "p", "inf", "i", "poll", "P",
                "burst", "b", "uniform", "u", "semaphore", "S", "rwlock", "W"};
        for (int i = 0; i < t.length; i += 2) TASK_LETTER.put(t[i], t[i + 1]);
        String[] w = {"r-lock", "R", "r-unlock", "U", "w-lock", "W", "w-unlock", "X"};
        for (int i = 0; i < w.length; i += 2) RWLOCK_LETTER.put(w[i], w[i + 1]);
        SEM_LETTER.put("signal", "P");
        SEM_LETTER.put("wait", "V");
    }

    // ------------------------------------------------------- errors

    private static LineUnsupportedException unsup(String msg) {
        return new LineUnsupportedException(ErrorId.unsupported("Format"), "SRVN output: " + msg);
    }

    private static LineInputException xerr(String msg) {
        return new LineInputException(ErrorId.input("Format"), "SRVN output: " + msg);
    }

    /** Python's {@code '%s' % x} of a possibly absent string. */
    private static String str(String s) {
        return s == null ? "None" : s;
    }

    // ------------------------------------------------------- element tree

    /** A minimal ElementTree: tag, attributes in document order, element children. */
    private static final class El implements Iterable<El> {
        final String tag;
        final LinkedHashMap<String, String> attrib = new LinkedHashMap<String, String>();
        final List<El> children = new ArrayList<El>();

        El(String tag) {
            this.tag = tag;
        }

        String get(String a) {
            return attrib.get(a);
        }

        String get(String a, String dflt) {
            String v = attrib.get(a);
            return v == null ? dflt : v;
        }

        El find(String t) {
            for (El k : children) if (k.tag.equals(t)) return k;
            return null;
        }

        List<El> findall(String t) {
            List<El> out = new ArrayList<El>();
            for (El k : children) if (k.tag.equals(t)) out.add(k);
            return out;
        }

        @Override
        public java.util.Iterator<El> iterator() {
            return children.iterator();
        }
    }

    private static String qualified(String uri, String local, String qName) {
        String l = (local == null || local.isEmpty()) ? qName : local;
        return (uri == null || uri.isEmpty()) ? l : "{" + uri + "}" + l;
    }

    private static El parse(String xml) {
        final Deque<El> stack = new ArrayDeque<El>();
        final El[] root = new El[1];
        DefaultHandler h = new DefaultHandler() {
            @Override
            public void startElement(String uri, String local, String qName, Attributes atts) {
                El e = new El(qualified(uri, local, qName));
                for (int i = 0; i < atts.getLength(); i++) {
                    e.attrib.put(qualified(atts.getURI(i), atts.getLocalName(i), atts.getQName(i)), atts.getValue(i));
                }
                if (stack.isEmpty()) root[0] = e;
                else stack.peek().children.add(e);
                stack.push(e);
            }

            @Override
            public void endElement(String uri, String local, String qName) {
                stack.pop();
            }

            @Override
            public void fatalError(SAXParseException e) throws SAXException {
                throw e;
            }
        };
        try {
            SAXParserFactory f = SAXParserFactory.newInstance();
            f.setNamespaceAware(true);
            // expat, which the Python reference uses, never fetches an external DTD
            f.setFeature("http://apache.org/xml/features/nonvalidating/load-external-dtd", false);
            SAXParser sp = f.newSAXParser();
            sp.parse(new InputSource(new StringReader(xml)), h);
        } catch (SAXParseException e) {
            throw xerr("the LQN XML is malformed: " + e.getMessage() + ": line " + e.getLineNumber()
                    + ", column " + e.getColumnNumber());
        } catch (SAXException e) {
            throw xerr("the LQN XML is malformed: " + e.getMessage());
        } catch (ParserConfigurationException e) {
            throw xerr("the LQN XML is malformed: " + e.getMessage());
        } catch (IOException e) {
            throw xerr("the LQN XML is malformed: " + e.getMessage());
        }
        return root[0];
    }

    /** Model children of {@code el}: results and output requests are skipped. */
    private static List<El> kids(El el) {
        List<El> out = new ArrayList<El>();
        for (El k : el) if (!k.tag.startsWith("result-") && !OUTPUT_TAGS.contains(k.tag)) out.add(k);
        return out;
    }

    private static String where(El el) {
        String nm = el.get("name");
        return (nm != null && !nm.isEmpty()) ? " name=\"" + nm + "\"" : "";
    }

    private static void check(El el, String[] allowed, String... kidTags) {
        List<String> al = Arrays.asList(allowed);
        for (String a : el.attrib.keySet()) {
            if (!al.contains(a)) throw unsup("attribute \"" + a + "\" of <" + el.tag + where(el) + "> has no SRVN spelling");
        }
        List<String> kl = Arrays.asList(kidTags);
        for (El k : kids(el)) {
            if (!kl.contains(k.tag)) throw unsup("<" + k.tag + "> inside <" + el.tag + where(el) + "> has no SRVN spelling");
        }
    }

    private static final String[] NONE = new String[0];

    private static String[] attrs(String... a) {
        return a;
    }

    /** Python's {@code float(text)}, or null when Python would raise ValueError. */
    private static Double pyFloat(String text) {
        int a = 0, b = text.length();
        while (a < b && isSpace(text.charAt(a))) a++;
        while (b > a && isSpace(text.charAt(b - 1))) b--;
        String s = text.substring(a, b);
        if (!PY_FLOAT.matcher(s).matches()) return null;
        String low = s.toLowerCase(Locale.ROOT);
        String body = low.startsWith("+") || low.startsWith("-") ? low.substring(1) : low;
        boolean neg = low.startsWith("-");
        if (body.equals("inf") || body.equals("infinity")) return neg ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
        if (body.equals("nan")) return Double.NaN;
        return Double.parseDouble(s.replace("_", ""));
    }

    private static boolean isSpace(char c) {
        return Character.isWhitespace(c) || Character.isSpaceChar(c) || c == '\u0085';
    }

    private static String num(El el, String attr) {
        return num(el, attr, null);
    }

    private static String num(El el, String attr, String dflt) {
        String text = el.get(attr);
        if (text == null) return dflt;
        Double x = pyFloat(text);
        if (x == null) {
            throw unsup(attr + "=\"" + text + "\" of <" + el.tag
                    + "> is not a number (SPEX and LQX expressions have no SRVN spelling here)");
        }
        if (Double.isNaN(x) || Double.isInfinite(x)) throw unsup(attr + "=\"" + text + "\" of <" + el.tag + "> is not finite");
        return SRVN2LQNX.formatNumber(x);
    }

    /**
     * The calls-mean of a synch-call or asynch-call. lqn-core.xsd requires it
     * and no default is sound for it, so an absent or empty value is
     * {@code LINE:input:Format}, as in the LQN readers.
     */
    private static String callsMean(El c, String actName) {
        String text = c.get("calls-mean");
        if (text == null || text.trim().isEmpty()) {
            throw xerr("activity \"" + actName + "\" has a <" + c.tag + "> to entry \"" + str(c.get("dest"))
                    + "\" with no calls-mean attribute; lqn-core.xsd requires it");
        }
        return num(c, "calls-mean");
    }

    private static String name(El el) {
        return name(el, "name");
    }

    private static String name(El el, String attr) {
        String nm = el.get(attr);
        if (nm == null) throw xerr("<" + el.tag + "> has no " + attr);
        if (!SRVN_NAME.matcher(nm).matches()) {
            throw unsup("the name \"" + nm + "\" is not an LQNS identifier (a letter or \"_\", then at least one letter, "
                    + "digit or \"_\"); write the model with use_abstract_names=True");
        }
        return nm;
    }

    private static String join(String sep, List<String> xs) {
        StringBuilder b = new StringBuilder();
        for (int i = 0; i < xs.size(); i++) {
            if (i > 0) b.append(sep);
            b.append(xs.get(i));
        }
        return b.toString();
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

    private static final class CallRow {
        final String kind, dst;
        final String[] vals;

        CallRow(String kind, String dst, int K) {
            this.kind = kind;
            this.dst = dst;
            this.vals = new String[K];
            Arrays.fill(vals, "0");
        }
    }

    /** {@code acts} maps phase to activity; appends the E-section lines of one entry's phases. */
    private static void phaseLists(Map<Integer, El> acts, String en, List<String> out) {
        int K = 0;
        for (int k : acts.keySet()) K = Math.max(K, k);
        String[][] fields = {{"s", "host-demand-mean", "0"}, {"c", "host-demand-cvsq", "1"}, {"Z", "think-time", "0"},
                {"M", "max-service-time", "0"}};
        for (String[] fd : fields) {
            List<String> vals = new ArrayList<String>();
            boolean any = false;
            for (int k = 1; k <= K; k++) {
                String v = acts.containsKey(k) ? num(acts.get(k), fd[1]) : null;
                if (v != null) any = true;
                vals.add(v);
            }
            if (fd[0].equals("s") || any) {
                List<String> filled = new ArrayList<String>();
                for (String v : vals) filled.add(v == null ? fd[2] : v);
                out.add("  " + fd[0] + " " + en + " " + join(" ", filled) + " -1");
            }
            if (fd[0].equals("c")) {
                List<String> det = new ArrayList<String>();
                boolean anyDet = false;
                for (int k = 1; k <= K; k++) {
                    boolean d = acts.containsKey(k)
                            && acts.get(k).get("call-order", "STOCHASTIC").toUpperCase(Locale.ROOT).equals("DETERMINISTIC");
                    anyDet |= d;
                    det.add(d ? "1" : "0");
                }
                if (anyDet) out.add("  f " + en + " " + join(" ", det) + " -1");
            }
        }
        List<CallRow> calls = new ArrayList<CallRow>();
        for (int k = 1; k <= K; k++) {
            if (!acts.containsKey(k)) continue;
            Set<String> seen = new HashSet<String>();
            for (El c : kids(acts.get(k))) {
                if (!c.tag.equals("synch-call") && !c.tag.equals("asynch-call")) continue;
                String kind = c.tag.equals("synch-call") ? "y" : "z";
                String dst = name(c, "dest");
                String key = kind + "\u0000" + dst;
                if (seen.contains(key)) {
                    throw unsup("phase " + k + " of entry \"" + str(acts.get(k).get("name")) + "\" calls \"" + dst
                            + "\" twice; SRVN carries one count per phase");
                }
                seen.add(key);
                CallRow row = null;
                for (CallRow r : calls) if (r.kind.equals(kind) && r.dst.equals(dst)) row = r;
                if (row == null) {
                    row = new CallRow(kind, dst, K);
                    calls.add(row);
                }
                row.vals[k - 1] = callsMean(c, str(acts.get(k).get("name")));
            }
        }
        for (CallRow r : calls) out.add("  " + r.kind + " " + en + " " + r.dst + " " + join(" ", Arrays.asList(r.vals)) + " -1");
    }

    private static final class TaskRef {
        final El t, p, g;

        TaskRef(El t, El p, El g) {
            this.t = t;
            this.p = p;
            this.g = g;
        }
    }

    /**
     * Translates an LQN XML document into SRVN text, naming the model after {@code <lqn-model name>}.
     *
     * @param xml the LQN XML document
     * @return the SRVN text, newline-terminated
     * @throws LineInputException       ({@code LINE:input:Format}) when the XML is malformed
     * @throws LineUnsupportedException ({@code LINE:unsupported:Format}) for content SRVN cannot express
     */
    public static String translate(String xml) {
        return translate(xml, null);
    }

    /**
     * Translates an LQN XML document into SRVN text.
     *
     * @param xml  the LQN XML document
     * @param name the model name for the header comment; null for {@code <lqn-model name>}
     * @return the SRVN text, newline-terminated
     * @throws LineInputException       ({@code LINE:input:Format}) when the XML is malformed
     * @throws LineUnsupportedException ({@code LINE:unsupported:Format}) for content SRVN cannot express
     */
    public static String translate(String xml, String name) {
        El root = parse(xml);
        if (!root.tag.equals("lqn-model")) throw xerr("the root element is <" + root.tag + ">, not <lqn-model>");
        if (name == null) name = root.get("name", "model");
        for (El k : kids(root)) {
            if (!k.tag.equals("solver-params") && !k.tag.equals("processor")) throw unsup("<" + k.tag + "> has no SRVN spelling");
        }
        List<String> out = new ArrayList<String>();
        out.add("# SRVN model " + name + ", written by LINE");
        El sp = root.find("solver-params");
        String comment = "";
        List<String> solver = new ArrayList<String>(Arrays.asList("1e-05", "50"));
        if (sp != null) {
            check(sp, attrs("comment", "conv_val", "it_limit", "print_int", "underrelax_coeff"), "pragma");
            for (El pr : sp.findall("pragma")) {
                check(pr, attrs("param", "value"));
                out.add("#pragma " + pr.get("param", "") + "=" + pr.get("value", ""));
            }
            comment = sp.get("comment", "");
            solver = new ArrayList<String>(Arrays.asList(num(sp, "conv_val", "1e-05"), num(sp, "it_limit", "50")));
            String pi = num(sp, "print_int"), ur = num(sp, "underrelax_coeff");
            if (pi != null || ur != null) solver.add(pi == null ? "0" : pi);
            if (ur != null) solver.add(ur);
        }
        if (comment.indexOf('"') >= 0) {
            throw unsup("the solver-params comment contains a double quote, which an SRVN string cannot hold");
        }
        out.add("G \"" + join(" ", split(comment)) + "\" " + join(" ", solver) + " -1");

        List<El> procs = new ArrayList<El>();
        List<El[]> groups = new ArrayList<El[]>();   // (group, processor)
        List<TaskRef> tasks = new ArrayList<TaskRef>();
        for (El p : root.findall("processor")) {
            check(p, attrs("name", "scheduling", "quantum", "multiplicity", "replication", "speed-factor"), "task", "group");
            procs.add(p);
            for (El k : kids(p)) {
                if (k.tag.equals("group")) {
                    check(k, attrs("name", "share", "cap"), "task");
                    groups.add(new El[]{k, p});
                    for (El t : k.findall("task")) tasks.add(new TaskRef(t, p, k));
                } else {
                    tasks.add(new TaskRef(k, p, null));
                }
            }
        }

        out.add("");
        out.add("P " + procs.size());
        for (El p : procs) {
            String sched = p.get("scheduling", "fcfs").toLowerCase(Locale.ROOT);
            if (!PROC_LETTER.containsKey(sched)) {
                throw unsup("processor \"" + str(p.get("name")) + "\" uses scheduling \"" + sched + "\", which SRVN cannot express");
            }
            String letter = PROC_LETTER.get(sched);
            StringBuilder s = new StringBuilder("  p " + name(p) + " " + letter);
            if (letter.equals("c") || letter.equals("s")) {
                s.append(' ').append(num(p, "quantum", "0"));
            } else if (p.get("quantum") != null && Double.parseDouble(num(p, "quantum")) != 0) {
                throw unsup("processor \"" + str(p.get("name")) + "\" has a quantum, which SRVN gives to \"ps\" and \"cfs\" only");
            }
            String mult = num(p, "multiplicity");
            if (!sched.equals("inf") && mult != null && !mult.equals("1")) s.append(" m ").append(mult);
            String repl = num(p, "replication");
            if (repl != null && !repl.equals("1")) s.append(" r ").append(repl);
            String speed = num(p, "speed-factor");
            if (speed != null && !speed.equals("1")) s.append(" R ").append(speed);
            out.add(s.toString());
        }
        out.add("-1");

        if (!groups.isEmpty()) {
            out.add("");
            out.add("U " + groups.size());
            for (El[] gp : groups) {
                El g = gp[0];
                String cap = g.get("cap", "false").toLowerCase(Locale.ROOT);
                String gname = name(g);
                String share = num(g, "share", "0");
                out.add("  g " + gname + " " + share + (cap.equals("true") ? " c" : "") + " " + str(gp[1].get("name")));
            }
            out.add("-1");
        }

        List<El[]> entries = new ArrayList<El[]>();   // (entry, task)
        List<String> fans = new ArrayList<String>();
        out.add("");
        out.add("T " + tasks.size());
        for (TaskRef tr : tasks) {
            El t = tr.t;
            check(t, attrs("name", "scheduling", "multiplicity", "replication", "think-time", "priority", "queue-length"),
                    "entry", "task-activities", "fan-in", "fan-out");
            String sched = t.get("scheduling", "fcfs").toLowerCase(Locale.ROOT);
            if (!TASK_LETTER.containsKey(sched)) {
                throw unsup("task \"" + str(t.get("name")) + "\" uses scheduling \"" + sched + "\", which SRVN cannot express");
            }
            List<El> ents = t.findall("entry");
            if (ents.isEmpty()) throw xerr("task \"" + str(t.get("name")) + "\" has no entries");
            String tname = name(t);
            List<String> enames = new ArrayList<String>();
            for (El e : ents) enames.add(name(e));
            StringBuilder s = new StringBuilder("  t " + tname + " " + TASK_LETTER.get(sched) + " " + join(" ", enames)
                    + " -1 " + str(tr.p.get("name")));
            String prio = num(t, "priority");
            if (prio != null) s.append(' ').append(prio);
            String think = num(t, "think-time");
            if (think != null && !think.equals("0")) s.append(" z ").append(think);
            String mult = num(t, "multiplicity");
            if (!sched.equals("inf") && mult != null && !mult.equals("1")) s.append(" m ").append(mult);
            String repl = num(t, "replication");
            if (repl != null && !repl.equals("1")) s.append(" r ").append(repl);
            if (tr.g != null) s.append(" g ").append(str(tr.g.get("name")));
            String qlen = num(t, "queue-length");
            if (qlen != null) s.append(" q ").append(qlen);
            out.add(s.toString());
            for (El f : t.findall("fan-in")) {
                check(f, attrs("source", "value"));
                String src = name(f, "source");
                fans.add("  I " + src + " " + str(t.get("name")) + " " + num(f, "value", "1"));
            }
            for (El f : t.findall("fan-out")) {
                check(f, attrs("dest", "value"));
                String dst = name(f, "dest");
                fans.add("  O " + str(t.get("name")) + " " + dst + " " + num(f, "value", "1"));
            }
            for (El e : ents) entries.add(new El[]{e, t});
        }
        out.addAll(fans);
        out.add("-1");

        Map<String, String> bound = new HashMap<String, String>();
        for (TaskRef tr : tasks) {
            El ta = tr.t.find("task-activities");
            if (ta != null) {
                for (El a : ta.findall("activity")) {
                    String be = a.get("bound-to-entry");
                    if (be != null && !bound.containsKey(be)) bound.put(be, a.get("name"));
                }
            }
        }
        out.add("");
        out.add("E " + entries.size());
        for (El[] et : entries) {
            El e = et[0];
            check(e, attrs("name", "type", "open-arrival-rate", "priority", "semaphore", "rwlock"),
                    "forwarding", "entry-phase-activities");
            String en = e.get("name");
            String rate = num(e, "open-arrival-rate");
            if (rate != null && !rate.equals("0")) out.add("  a " + en + " " + rate);
            String prio = num(e, "priority");
            if (prio != null) out.add("  p " + en + " " + prio);
            if (e.get("semaphore") != null) {
                if (!SEM_LETTER.containsKey(e.get("semaphore"))) {
                    throw unsup("entry \"" + en + "\" has semaphore=\"" + e.get("semaphore") + "\"");
                }
                out.add("  " + SEM_LETTER.get(e.get("semaphore")) + " " + en);
            }
            if (e.get("rwlock") != null) {
                if (!RWLOCK_LETTER.containsKey(e.get("rwlock"))) {
                    throw unsup("entry \"" + en + "\" has rwlock=\"" + e.get("rwlock") + "\"");
                }
                out.add("  " + RWLOCK_LETTER.get(e.get("rwlock")) + " " + en);
            }
            El epa = e.find("entry-phase-activities");
            Map<Integer, El> acts = new HashMap<Integer, El>();
            if (epa != null) {
                check(epa, NONE, "activity");
                for (El a : epa.findall("activity")) {
                    check(a, PHASE_ACT_ATTRS, "synch-call", "asynch-call");
                    int k = (int) Double.parseDouble(num(a, "phase", "1"));
                    if (k < 1 || acts.containsKey(k)) throw xerr("entry \"" + en + "\" has two activities for phase " + k);
                    acts.put(k, a);
                }
            }
            if (bound.containsKey(en)) {
                if (!acts.isEmpty()) {
                    throw unsup("entry \"" + en + "\" has both phases and a start activity, which SRVN cannot express");
                }
                out.add("  A " + en + " " + str(bound.get(en)));
            }
            if (!acts.isEmpty()) phaseLists(acts, en, out);
            for (El f : e.findall("forwarding")) {
                check(f, attrs("dest", "prob"));
                String dst = name(f, "dest");
                out.add("  F " + en + " " + dst + " " + num(f, "prob", "0") + " -1");
            }
        }
        out.add("-1");

        for (TaskRef tr : tasks) {
            El t = tr.t;
            El ta = t.find("task-activities");
            if (ta == null) continue;
            check(ta, NONE, "activity", "precedence", "reply-entry");
            out.add("");
            out.add("A " + str(t.get("name")));
            for (El a : ta.findall("activity")) {
                check(a, ACT_ATTRS, "synch-call", "asynch-call");
                String an = name(a);
                out.add("  s " + an + " " + num(a, "host-demand-mean", "0"));
                if (a.get("host-demand-cvsq") != null) out.add("  c " + an + " " + num(a, "host-demand-cvsq"));
                if (a.get("call-order", "STOCHASTIC").toUpperCase(Locale.ROOT).equals("DETERMINISTIC")) out.add("  f " + an + " 1");
                String[][] zm = {{"Z", "think-time"}, {"M", "max-service-time"}};
                for (String[] km : zm) {
                    String v = num(a, km[1]);
                    if (v != null && !v.equals("0")) out.add("  " + km[0] + " " + an + " " + v);
                }
                for (El c : kids(a)) {
                    check(c, attrs("dest", "calls-mean"));
                    String dst = name(c, "dest");
                    out.add("  " + (c.tag.equals("synch-call") ? "y" : "z") + " " + an + " " + dst + " "
                            + callsMean(c, an));
                }
            }
            // (activity, [entries]) in first-appearance order
            final LinkedHashMap<String, List<String>> replies = new LinkedHashMap<String, List<String>>();
            for (El re : ta.findall("reply-entry")) {
                check(re, attrs("name"), "reply-activity");
                for (El ra : re.findall("reply-activity")) {
                    check(ra, attrs("name"));
                    List<String> row = replies.get(ra.get("name"));
                    if (row == null) {
                        row = new ArrayList<String>();
                        replies.put(ra.get("name"), row);
                    }
                    if (!row.contains(re.get("name"))) row.add(re.get("name"));
                }
            }
            final LinkedHashMap<String, List<String>> pending = new LinkedHashMap<String, List<String>>(replies);

            List<String> conns = new ArrayList<String>();
            for (El pr : ta.findall("precedence")) {
                List<El> parts = kids(pr);
                List<El> pres = new ArrayList<El>(), posts = new ArrayList<El>();
                for (El k : parts) {
                    if (k.tag.equals("pre") || k.tag.equals("pre-AND") || k.tag.equals("pre-OR")) pres.add(k);
                    if (k.tag.startsWith("post")) posts.add(k);
                }
                if (pres.size() != 1 || posts.size() > 1 || pres.size() + posts.size() != parts.size()) {
                    throw unsup("a <precedence> of task \"" + str(t.get("name")) + "\" is not one pre list and at most one post list");
                }
                El pre = pres.get(0);
                check(pre, pre.tag.equals("pre-AND") ? attrs("quorum") : NONE, "activity");
                List<String> names = new ArrayList<String>();
                for (El x : pre.findall("activity")) names.add(name(x));
                for (El x : pre.findall("activity")) check(x, attrs("name"));
                if (names.isEmpty() || (pre.tag.equals("pre") && names.size() != 1)) {
                    throw xerr("a <" + pre.tag + "> of task \"" + str(t.get("name")) + "\" lists " + names.size() + " activities");
                }
                boolean anyPending = false;
                for (String x : names) if (pending.containsKey(x)) anyPending = true;
                if (posts.isEmpty() && !anyPending) {
                    continue;   // a bare activity says nothing, and lqns refuses it; the reader writes one for a reply
                }
                List<String> refs = new ArrayList<String>();
                for (String x : names) refs.add(ref(pending, x));
                StringBuilder s = new StringBuilder(join(pre.tag.equals("pre-AND") ? " & " : " + ", refs));
                if (pre.get("quorum") != null) s.append(" (").append(num(pre, "quorum")).append(')');
                if (!posts.isEmpty()) {
                    El post = posts.get(0);
                    List<El> items = post.findall("activity");
                    String rhs;
                    if (post.tag.equals("post-OR")) {
                        check(post, NONE, "activity");
                        for (El x : items) check(x, attrs("name", "prob"));
                        List<String> br = new ArrayList<String>();
                        for (El x : items) {
                            String p = num(x, "prob", "0");
                            br.add("(" + p + ") " + name(x));
                        }
                        rhs = join(" + ", br);
                    } else if (post.tag.equals("post-LOOP")) {
                        check(post, attrs("end"), "activity");
                        if (items.size() != 1) {
                            throw unsup("the loop in task \"" + str(t.get("name")) + "\" has " + items.size()
                                    + " bodies; SRVN gives a loop one body");
                        }
                        check(items.get(0), attrs("name", "count"));
                        String count = num(items.get(0), "count", "1");
                        rhs = count + " * " + name(items.get(0));
                        if (post.get("end") != null) rhs += ", " + name(post, "end");
                    } else if (post.tag.equals("post") || post.tag.equals("post-AND")) {
                        check(post, NONE, "activity");
                        for (El x : items) check(x, attrs("name"));
                        if (post.tag.equals("post") && items.size() != 1) {
                            throw xerr("a <post> of task \"" + str(t.get("name")) + "\" lists " + items.size() + " activities");
                        }
                        List<String> nn = new ArrayList<String>();
                        for (El x : items) nn.add(name(x));
                        rhs = join(" & ", nn);
                    } else {
                        throw unsup("<" + post.tag + "> in task \"" + str(t.get("name")) + "\" has no SRVN spelling");
                    }
                    if (items.isEmpty()) {
                        throw xerr("a <" + post.tag + "> of task \"" + str(t.get("name")) + "\" lists no activities");
                    }
                    s.append(" -> ").append(rhs);
                }
                conns.add(s.toString());
            }
            for (String nm : replies.keySet()) {
                if (pending.containsKey(nm)) conns.add(ref(pending, nm));
            }
            if (!conns.isEmpty()) {
                out.add("  :");
                for (int i = 0; i < conns.size(); i++) out.add("  " + conns.get(i) + (i < conns.size() - 1 ? ";" : ""));
            }
            out.add("-1");
        }
        return join("\n", out) + "\n";
    }

    /** lqns takes a reply list on the pre side of a connection only, so a terminal activity replies standalone. */
    private static String ref(Map<String, List<String>> pending, String nm) {
        List<String> ents = pending.remove(nm);
        if (ents == null) return nm;
        List<String> s = new ArrayList<String>();
        for (String e : ents) s.add(str(e));
        return nm + "[" + join(", ", s) + "]";
    }
}
