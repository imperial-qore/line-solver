package jline.lang.lal;

import jline.lang.ClosedClass;
import jline.lang.JobClass;
import jline.lang.Mode;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.Region;
import jline.lang.RoutingMatrix;
import jline.lang.constant.ReplacementStrategy;
import jline.lang.constant.RoutingStrategy;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.TimingStrategy;
import jline.lang.nodes.Cache;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Node;
import jline.lang.nodes.Place;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Router;
import jline.lang.nodes.ServiceNode;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.nodes.StatefulNode;
import jline.lang.nodes.Station;
import jline.lang.nodes.Transition;
import jline.lang.processes.APH;
import jline.lang.processes.BMAP;
import jline.lang.processes.Coxian;
import jline.lang.processes.Disabled;
import jline.lang.processes.DiscreteSampler;
import jline.lang.processes.HyperExp;
import jline.lang.processes.MAP;
import jline.lang.processes.MMPP2;
import jline.lang.processes.MPH;
import jline.lang.processes.MarkedMAP;
import jline.lang.processes.PH;
import jline.lang.processes.Distribution;
import jline.lang.processes.Erlang;
import jline.lang.processes.Exp;
import jline.lang.processes.Immediate;
import jline.lang.processes.Prior;
import jline.lang.processes.Replayer;
import jline.lang.processes.Zipf;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

/**
 * Experimental declarative queueing-network subset of LAL (Python
 * {@code line_solver.lal.network}).
 *
 * <p>Each line is a declaration; names are identifiers and strings can be
 * quoted. The compiler builds a native LINE {@link Network} and does not
 * evaluate arbitrary code. Supported declarations: {@code param}, {@code node}
 * (source, sink, delay, router, place, transition, cache, queue),
 * {@code class} (open, closed), {@code arrival}/{@code service} (exp,
 * prior_gaussian, immediate, replayer, replayer_aph, erlang_mean_order),
 * {@code route}, {@code completes}, {@code cache_read_zipf},
 * {@code cache_read_discrete}, {@code cache_hit}, {@code cache_miss},
 * {@code cache_retrieval}, {@code mode}, {@code enable}, {@code inhibit},
 * {@code fire}, {@code weight}, {@code state}, {@code link}, {@code dispatch}
 * and {@code region}.</p>
 */
public final class LalNetwork {
    private LalNetwork() {}

    /** Parsed declarations: the network name and its (line, words) rows. */
    public static final class NetworkSpec {
        private final String name;
        private final List<Object[]> declarations;

        NetworkSpec(String name, List<Object[]> declarations) {
            this.name = name;
            this.declarations = declarations;
        }

        public String getName() { return name; }

        /** Declarations after the header as (Integer line, String[] words) rows. */
        public List<Object[]> getDeclarations() { return Collections.unmodifiableList(declarations); }
    }

    /** Python {@code parse_network(text)}. */
    public static NetworkSpec parseNetwork(String text) {
        List<Object[]> lines = LalShlex.rows(text, true);
        if (lines.isEmpty() || ((String[]) lines.get(0)[1]).length != 2
                || !((String[]) lines.get(0)[1])[0].equals("network")) {
            throw new IllegalArgumentException("Expected network NAME as first declaration");
        }
        return new NetworkSpec(((String[]) lines.get(0)[1])[1],
                new ArrayList<Object[]>(lines.subList(1, lines.size())));
    }

    /** Python {@code build_network(parse_network(text))}. */
    public static Network buildNetwork(String text) {
        return buildNetwork(parseNetwork(text), null);
    }

    /** Python {@code build_network(spec)}. */
    public static Network buildNetwork(NetworkSpec spec) {
        return buildNetwork(spec, null);
    }

    /**
     * Python {@code build_network(spec, parameters)}: parameters override the
     * defaults of {@code param} declarations; a parameter the file does not
     * declare is an error.
     */
    public static Network buildNetwork(NetworkSpec spec, Map<String, ? extends Number> parameters) {
        final Map<String, Double> values = new HashMap<String, Double>();
        if (parameters != null) {
            for (Map.Entry<String, ? extends Number> e : parameters.entrySet()) {
                values.put(e.getKey(), e.getValue().doubleValue());
            }
        }
        Set<String> declared = new HashSet<String>();
        Network model = new Network(spec.name);
        Map<String, Node> nodes = new LinkedHashMap<String, Node>();
        Map<String, JobClass> classes = new LinkedHashMap<String, JobClass>();
        List<Object[]> routes = new ArrayList<Object[]>();
        List<String[]> links = new ArrayList<String[]>();
        List<String[]> dispatches = new ArrayList<String[]>();
        List<Object[]> regionSpecs = new ArrayList<Object[]>();
        Map<String, Mode> modes = new HashMap<String, Mode>();
        for (Object[] row : spec.declarations) {
            int line = (Integer) row[0];
            String[] w = (String[]) row[1];
            try {
                String kind = w[0];
                if (kind.equals("param") && w.length == 3) {
                    if (declared.contains(w[1])) throw new IllegalArgumentException("duplicate parameter");
                    declared.add(w[1]);
                    if (!values.containsKey(w[1])) values.put(w[1], LalShlex.toFloat(w[2]));
                } else if (kind.equals("node") && w.length >= 3) {
                    String name = w[1];
                    String typ = w[2];
                    String[] options = Arrays.copyOfRange(w, 3, w.length);
                    if (nodes.containsKey(name)) throw new IllegalArgumentException("duplicate node " + name);
                    Node obj;
                    if (typ.equals("source") && options.length == 0) obj = new Source(model, name);
                    else if (typ.equals("sink") && options.length == 0) obj = new Sink(model, name);
                    else if (typ.equals("delay") && options.length == 0) obj = new Delay(model, name);
                    else if (typ.equals("router") && options.length == 0) obj = new Router(model, name);
                    else if (typ.equals("place") && options.length <= 1) {
                        obj = options.length == 1
                                ? new Place(model, name, LalShlex.enumAttr(SchedStrategy.class, options[0]))
                                : new Place(model, name);
                    } else if (typ.equals("transition") && options.length == 0) obj = new Transition(model, name);
                    else if (typ.equals("cache") && options.length == 3) {
                        obj = new Cache(model, name, LalShlex.toInt(options[0]), LalShlex.toInt(options[1]),
                                LalShlex.enumAttr(ReplacementStrategy.class, options[2]));
                    } else if (typ.equals("queue") && (options.length == 1 || options.length == 2)) {
                        Queue q = new Queue(model, name, LalShlex.enumAttr(SchedStrategy.class, options[0]));
                        if (options.length == 2) q.setNumberOfServers(LalShlex.toInt(options[1]));
                        obj = q;
                    } else throw new IllegalArgumentException("invalid node declaration");
                    nodes.put(name, obj);
                } else if (kind.equals("class") && (w.length == 3 || w.length == 5)) {
                    String name = w[1];
                    String typ = w[2];
                    if (classes.containsKey(name)) throw new IllegalArgumentException("duplicate class " + name);
                    JobClass obj;
                    if (typ.equals("open") && w.length == 3) obj = new OpenClass(model, name);
                    else if (typ.equals("closed") && w.length == 5) {
                        int njobs = LalShlex.toInt(w[3]);
                        obj = new ClosedClass(model, name, njobs, asStation(node(nodes, w[4])));
                    } else throw new IllegalArgumentException("invalid class declaration");
                    classes.put(name, obj);
                } else if ((kind.equals("arrival") || kind.equals("service")) && w.length >= 5) {
                    Node target = node(nodes, w[1]);
                    JobClass cls = jobClass(classes, w[2]);
                    Distribution d = distribution(w[3], Arrays.copyOfRange(w, 4, w.length));
                    if (kind.equals("arrival")) {
                        if (!(target instanceof Source)) {
                            throw new IllegalArgumentException("'" + pyTypeName(target) + "' object has no attribute 'set_arrival'");
                        }
                        ((Source) target).setArrival(cls, d);
                    } else {
                        setService(target, cls, d);
                    }
                } else if (kind.equals("route") && w.length == 6) {
                    routes.add(new Object[]{w[1], w[2], w[3], w[4], numeric(values, w[5])});
                } else if (kind.equals("completes") && w.length == 3) {
                    if (!w[2].equals("true") && !w[2].equals("false")) {
                        throw new IllegalArgumentException("completes requires true or false");
                    }
                    jobClass(classes, w[1]).setCompletes(w[2].equals("true"));
                } else if (kind.equals("cache_read_zipf") && w.length == 5) {
                    asCache(node(nodes, w[1])).setRead(jobClass(classes, w[2]),
                            new Zipf(LalShlex.toFloat(w[3]), LalShlex.toInt(w[4])));
                } else if (kind.equals("cache_read_discrete") && w.length > 3) {
                    double[] p = new double[w.length - 3];
                    double total = 0.0;
                    for (int k = 3; k < w.length; k++) {
                        p[k - 3] = LalShlex.toFloat(w[k]);
                        total += p[k - 3];
                    }
                    Matrix pm = new Matrix(1, p.length);
                    for (int k = 0; k < p.length; k++) pm.set(0, k, p[k] / total);
                    Cache cache = asCache(node(nodes, w[1]));
                    cache.setRead(jobClass(classes, w[2]), new DiscreteSampler(pm));
                } else if ((kind.equals("cache_hit") || kind.equals("cache_miss")) && w.length == 4) {
                    Cache cache = asCache(node(nodes, w[1]));
                    if (kind.equals("cache_hit")) cache.setHitClass(jobClass(classes, w[2]), jobClass(classes, w[3]));
                    else cache.setMissClass(jobClass(classes, w[2]), jobClass(classes, w[3]));
                } else if (kind.equals("cache_retrieval") && w.length == 5) {
                    Node q = node(nodes, w[4]);
                    if (!(q instanceof Queue)) throw new IllegalArgumentException("cache retrieval node must be a queue");
                    asCache(node(nodes, w[1])).setRetrievalSystem(jobClass(classes, w[2]), jobClass(classes, w[3]), (Queue) q);
                } else if (kind.equals("mode") && (w.length == 4 || w.length == 5)) {
                    Transition t = asTransition(node(nodes, w[1]), "add_mode");
                    String timing = w[3];
                    Mode mode = t.addMode(w[2]);
                    modes.put(w[1] + "\u0000" + w[2], mode);
                    if (timing.equals("immediate") && w.length == 4) t.setTimingStrategy(mode, TimingStrategy.IMMEDIATE);
                    else if (!timing.equals("immediate")
                            && markovianDistribution(timing, Arrays.copyOfRange(w, 4, w.length)) != null) {
                        t.setDistribution(mode, markovianDistribution(timing, Arrays.copyOfRange(w, 4, w.length)));
                    } else throw new IllegalArgumentException("invalid mode timing");
                } else if ((kind.equals("enable") || kind.equals("inhibit") || kind.equals("fire")) && w.length == 6) {
                    String method = kind.equals("enable") ? "set_enabling_conditions"
                            : kind.equals("inhibit") ? "set_inhibiting_conditions" : "set_firing_outcome";
                    Transition t = asTransition(node(nodes, w[1]), method);
                    Mode mode = mode(modes, w[1], w[2]);
                    JobClass cls = jobClass(classes, w[3]);
                    Node place = node(nodes, w[4]);
                    int value = LalShlex.toInt(w[5]);
                    if (kind.equals("fire")) {
                        t.setFiringOutcome(mode, cls, place, value);
                    } else {
                        if (!(place instanceof Place)) throw new IllegalArgumentException(method + " requires a place");
                        if (kind.equals("enable")) t.setEnablingConditions(mode, cls, (Place) place, value);
                        else t.setInhibitingConditions(mode, cls, (Place) place, value);
                    }
                } else if (kind.equals("weight") && w.length == 4) {
                    Transition t = asTransition(node(nodes, w[1]), "set_firing_weights");
                    t.setFiringWeights(mode(modes, w[1], w[2]), LalShlex.toFloat(w[3]));
                } else if (kind.equals("state") && w.length >= 3) {
                    int[] vals = new int[w.length - 2];
                    for (int k = 2; k < w.length; k++) vals[k - 2] = LalShlex.toInt(w[k]);
                    Node target = node(nodes, w[1]);
                    if (vals.length == 1) {
                        if (target instanceof StatefulNode) ((StatefulNode) target).setState(vals[0]);
                        else target.setState(Matrix.singleton(vals[0]));
                    } else {
                        Matrix m = new Matrix(1, vals.length);
                        for (int k = 0; k < vals.length; k++) m.set(0, k, vals[k]);
                        target.setState(m);
                    }
                } else if (kind.equals("link") && w.length == 3) {
                    links.add(new String[]{w[1], w[2]});
                } else if (kind.equals("dispatch") && w.length == 4) {
                    dispatches.add(new String[]{w[1], w[2], w[3]});
                } else if (kind.equals("region") && w.length == 4) {
                    regionSpecs.add(new Object[]{w[1], LalShlex.toInt(w[2]), LalShlex.toInt(w[3])});
                } else {
                    throw new IllegalArgumentException("unknown or invalid declaration " + LalParser.pyRepr(kind));
                }
            } catch (IllegalArgumentException | ClassCastException | IndexOutOfBoundsException e) {
                throw new IllegalArgumentException("line " + line + ": " + e.getMessage(), e);
            }
        }
        Set<String> unknown = new TreeSet<String>();
        if (parameters != null) unknown.addAll(parameters.keySet());
        unknown.removeAll(declared);
        if (!unknown.isEmpty()) {
            StringBuilder sb = new StringBuilder("unknown parameters: [");
            boolean first = true;
            for (String u : unknown) {
                if (!first) sb.append(", ");
                sb.append(LalParser.pyRepr(u));
                first = false;
            }
            throw new IllegalArgumentException(sb.append(']').toString());
        }
        RoutingMatrix routing = model.initRoutingMatrix();
        for (Object[] r : routes) {
            double prob = (Double) r[4];
            if (!(0 <= prob && prob <= 1)) throw new IllegalArgumentException("routing probability must be in [0, 1]");
            routing.set(jobClass(classes, (String) r[0]), jobClass(classes, (String) r[1]),
                    node(nodes, (String) r[2]), node(nodes, (String) r[3]), prob);
        }
        if (!routes.isEmpty() && !links.isEmpty()) {
            throw new IllegalArgumentException("route and link declarations cannot be mixed");
        }
        if (!routes.isEmpty()) model.link(routing);
        for (String[] l : links) model.addLink(node(nodes, l[0]), node(nodes, l[1]));
        for (String[] d : dispatches) {
            node(nodes, d[0]).setRouting(jobClass(classes, d[1]), LalShlex.enumAttr(RoutingStrategy.class, d[2]));
        }
        for (Object[] rs : regionSpecs) {
            List<Node> members = new ArrayList<Node>();
            members.add(node(nodes, (String) rs[0]));
            Region region = model.addRegion(members);
            region.setGlobalMaxJobs((Integer) rs[1]);
            for (JobClass cls : classes.values()) {
                region.setClassMaxJobs(cls, (Integer) rs[2]);
                region.setDropRule(cls, true);
            }
        }
        // LAL admits Markovian specifications only (LINE:unsupported:NonMarkovian)
        LalMarkov.checkNetwork(model);
        return model;
    }

    /** A vector or matrix argument written as JSON, e.g. {@code [[-2,1],[0,-3]]} (a vector is a row). */
    static Matrix matrixArg(String token) {
        int[] pos = new int[]{0};
        Object v;
        try {
            v = jsonValue(token.trim(), pos);
            skipSpace(token.trim(), pos);
            if (pos[0] != token.trim().length()) throw new IllegalArgumentException("trailing text");
        } catch (RuntimeException exc) {
            throw new IllegalArgumentException("expected a JSON vector or matrix, got " + LalParser.pyRepr(token));
        }
        if (v instanceof Double) return Matrix.singleton((Double) v);
        List<?> outer = (List<?>) v;
        if (outer.isEmpty()) return new Matrix(0, 0);
        if (outer.get(0) instanceof Double) {
            Matrix m = new Matrix(1, outer.size());
            for (int j = 0; j < outer.size(); j++) m.set(0, j, (Double) outer.get(j));
            return m;
        }
        int cols = ((List<?>) outer.get(0)).size();
        Matrix m = new Matrix(outer.size(), cols);
        for (int i = 0; i < outer.size(); i++) {
            List<?> row = (List<?>) outer.get(i);
            if (row.size() != cols) throw new IllegalArgumentException("expected a JSON vector or matrix, got " + LalParser.pyRepr(token));
            for (int j = 0; j < cols; j++) m.set(i, j, (Double) row.get(j));
        }
        return m;
    }

    private static void skipSpace(String s, int[] pos) {
        while (pos[0] < s.length() && Character.isWhitespace(s.charAt(pos[0]))) pos[0]++;
    }

    private static Object jsonValue(String s, int[] pos) {
        skipSpace(s, pos);
        if (s.charAt(pos[0]) == '[') {
            pos[0]++;
            List<Object> items = new ArrayList<Object>();
            skipSpace(s, pos);
            if (s.charAt(pos[0]) == ']') {
                pos[0]++;
                return items;
            }
            while (true) {
                items.add(jsonValue(s, pos));
                skipSpace(s, pos);
                char c = s.charAt(pos[0]++);
                if (c == ']') return items;
                if (c != ',') throw new IllegalArgumentException("bad JSON");
            }
        }
        int start = pos[0];
        while (pos[0] < s.length() && "+-0123456789.eE".indexOf(s.charAt(pos[0])) >= 0) pos[0]++;
        return Double.parseDouble(s.substring(start, pos[0]));
    }

    private static List<Matrix> rowsAsColumns(Matrix m) {
        List<Matrix> out = new ArrayList<Matrix>();
        if (m.getNumRows() == 1) {
            // a 1-D JSON vector: each scalar is one exit "row" of length one
            for (int j = 0; j < m.getNumCols(); j++) out.add(Matrix.singleton(m.get(0, j)));
            return out;
        }
        for (int i = 0; i < m.getNumRows(); i++) {
            Matrix col = new Matrix(m.getNumCols(), 1);
            for (int j = 0; j < m.getNumCols(); j++) col.set(j, 0, m.get(i, j));
            out.add(col);
        }
        return out;
    }

    /**
     * Build one of the Markovian laws LAL admits from a declaration (Python
     * {@code markovian_distribution}): {@code exp RATE}, {@code erlang RATE PHASES},
     * {@code erlang_mean_order MEAN PHASES}, {@code hyperexp P RATE1 RATE2},
     * {@code ph ALPHA T}, {@code aph ALPHA T}, {@code coxian RATES PROBS},
     * {@code map D0 D1}, {@code mmpp2 L0 L1 S0 S1}, {@code mmap D0 D1 D11 ... D1K},
     * {@code bmap D0 D1 ... DB}, {@code mph ALPHA S EXITS}, {@code immediate now}
     * and {@code disabled}. Matrices are JSON. Returns {@code null} for any other form.
     */
    static Distribution markovianDistribution(String dist, String[] args) {
        int n = args.length;
        if (dist.equals("exp") && n == 1) return new Exp(LalShlex.toFloat(args[0]));
        if (dist.equals("erlang") && n == 2) return new Erlang(LalShlex.toFloat(args[0]), LalShlex.toInt(args[1]));
        if (dist.equals("erlang_mean_order") && n == 2) {
            return Erlang.fitMeanAndOrder(LalShlex.toFloat(args[0]), LalShlex.toInt(args[1]));
        }
        if (dist.equals("hyperexp") && n == 3) {
            return new HyperExp(LalShlex.toFloat(args[0]), LalShlex.toFloat(args[1]), LalShlex.toFloat(args[2]));
        }
        if (dist.equals("ph") && n == 2) return new PH(matrixArg(args[0]), matrixArg(args[1]));
        if (dist.equals("aph") && n == 2) return new APH(matrixArg(args[0]), matrixArg(args[1]));
        if (dist.equals("coxian") && n == 2) return new Coxian(matrixArg(args[0]), matrixArg(args[1]));
        if (dist.equals("map") && n == 2) return new MAP(matrixArg(args[0]), matrixArg(args[1]));
        if (dist.equals("mmpp2") && n == 4) {
            return new MMPP2(LalShlex.toFloat(args[0]), LalShlex.toFloat(args[1]), LalShlex.toFloat(args[2]),
                    LalShlex.toFloat(args[3]));
        }
        if (dist.equals("mmap") && n >= 3) {
            MatrixCell cell = new MatrixCell();
            for (int k = 0; k < n; k++) cell.set(k, matrixArg(args[k]));
            return new MarkedMAP(cell, n - 2);
        }
        if (dist.equals("bmap") && n >= 2) {
            MatrixCell cell = new MatrixCell();
            for (int k = 0; k < n; k++) cell.set(k, matrixArg(args[k]));
            return new BMAP(cell);
        }
        if (dist.equals("mph") && n == 3) {
            return new MPH(matrixArg(args[0]), matrixArg(args[1]), rowsAsColumns(matrixArg(args[2])));
        }
        if (dist.equals("immediate") && n == 1 && args[0].equals("now")) return new Immediate();
        if (dist.equals("disabled") && n == 0) return new Disabled();
        return null;
    }

    private static double numeric(Map<String, Double> values, String token) {
        if (values.containsKey(token)) return values.get(token);
        if (token.startsWith("1-") && values.containsKey(token.substring(2))) {
            return 1.0 - values.get(token.substring(2));
        }
        return LalShlex.toFloat(token);
    }

    private static Distribution distribution(String dist, String[] args) {
        Distribution markovian = markovianDistribution(dist, args);
        if (markovian != null) return markovian;
        if (dist.equals("prior_gaussian") && args.length == 5) {
            double lo = LalShlex.toFloat(args[0]);
            double hi = LalShlex.toFloat(args[1]);
            int count = LalShlex.toInt(args[2]);
            double mean = LalShlex.toFloat(args[3]);
            double sd = LalShlex.toFloat(args[4]);
            double[] rates = linspace(lo, hi, count);
            double[] probs = new double[count];
            double total = 0.0;
            for (int k = 0; k < count; k++) {
                double z = (rates[k] - mean) / sd;
                probs[k] = Math.exp(-0.5 * z * z);
                total += probs[k];
            }
            List<Distribution> alts = new ArrayList<Distribution>();
            for (int k = 0; k < count; k++) {
                probs[k] /= total;
                alts.add(new Exp(rates[k]));
            }
            return new Prior(alts, probs);
        }
        if (dist.equals("replayer_aph") && args.length == 1) return new Replayer(tracePath(args[0])).fitAPH();
        if (dist.equals("replayer") && args.length == 1) return new Replayer(tracePath(args[0]));
        throw new IllegalArgumentException("unsupported distribution");
    }

    /** numpy {@code linspace(lo, hi, count)} (endpoint included, last point exact). */
    static double[] linspace(double lo, double hi, int count) {
        if (count < 0) throw new IllegalArgumentException("Number of samples, " + count + ", must be non-negative.");
        double[] y = new double[count];
        if (count == 0) return y;
        if (count == 1) { y[0] = lo; return y; }
        double step = (hi - lo) / (count - 1);
        for (int k = 0; k < count; k++) y[k] = k * step + lo;
        y[count - 1] = hi;
        return y;
    }

    /**
     * Resolves a replayer trace path: as given, else relative to an ancestor of
     * the working directory (tutorial files name traces relative to the LINE
     * repository root, while tests may run from a subdirectory).
     */
    static String tracePath(String name) {
        File p = new File(name);
        if (!p.isAbsolute() && !p.exists()) {
            File dir = new File(System.getProperty("user.dir")).getAbsoluteFile();
            while (dir != null) {
                File alt = new File(dir, name);
                if (alt.exists()) { p = alt; break; }
                dir = dir.getParentFile();
            }
        }
        try {
            return p.getCanonicalPath();
        } catch (java.io.IOException e) {
            return p.getAbsolutePath();
        }
    }

    private static void setService(Node target, JobClass cls, Distribution d) {
        if (target instanceof Place) ((Place) target).setService(cls, d);
        else if (target instanceof Router) ((Router) target).setService(cls, d);
        else if (target instanceof ServiceNode) ((ServiceNode) target).setService(cls, d);
        else throw new IllegalArgumentException("'" + pyTypeName(target) + "' object has no attribute 'set_service'");
    }

    private static Node node(Map<String, Node> nodes, String name) {
        Node n = nodes.get(name);
        if (n == null) throw LalShlex.keyError(name);
        return n;
    }

    private static JobClass jobClass(Map<String, JobClass> classes, String name) {
        JobClass c = classes.get(name);
        if (c == null) throw LalShlex.keyError(name);
        return c;
    }

    private static Mode mode(Map<String, Mode> modes, String node, String name) {
        Mode m = modes.get(node + "\u0000" + name);
        if (m == null) throw new IllegalArgumentException("(" + LalParser.pyRepr(node) + ", " + LalParser.pyRepr(name) + ")");
        return m;
    }

    private static Station asStation(Node n) {
        if (!(n instanceof Station)) throw new IllegalArgumentException("reference node " + n.getName() + " is not a station");
        return (Station) n;
    }

    private static Cache asCache(Node n) {
        if (!(n instanceof Cache)) throw new IllegalArgumentException("'" + pyTypeName(n) + "' object is not a cache");
        return (Cache) n;
    }

    private static Transition asTransition(Node n, String method) {
        if (!(n instanceof Transition)) {
            throw new IllegalArgumentException("'" + pyTypeName(n) + "' object has no attribute '" + method + "'");
        }
        return (Transition) n;
    }

    private static String pyTypeName(Node n) {
        return n.getClass().getSimpleName();
    }
}
