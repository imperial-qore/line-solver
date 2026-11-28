package jline.lang.lal;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.io.Ret;
import jline.lang.Event;
import jline.lang.FJSync;
import jline.lang.FeatureSet;
import jline.lang.JobClass;
import jline.lang.ModeEvent;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.constant.EventType;
import jline.lang.constant.NodeType;
import jline.lang.nodeparam.TransitionNodeParam;
import jline.lang.nodes.Node;
import jline.lang.nodes.Source;
import jline.lang.processes.Disabled;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.lang.state.State;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.ctmc.handlers.LalCollect;
import jline.solvers.ctmc.handlers.LalCollectedException;
import jline.solvers.ctmc.handlers.RegionArrival;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixEntry;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

/**
 * A LINE {@code Network} embedded as one agent per node (Python
 * {@code embed.EmbeddedNetwork}).
 *
 * <p>The joint behaviour is not re-derived here: SolverCTMC's own state-space
 * preparation and sync-action generator builder run on the network, and their
 * per-event arcs are collected before any solve through the internal
 * {@link LalCollect} sink. The embedded agents therefore reproduce LINE's
 * generator exactly, including vanishing states, true BAS blocking, Petri-net
 * mode firings ({@code sn.gsync}) and fork firings ({@code sn.fjsync}).
 *
 * <p>Node actions are named with LINE's own event vocabulary, keyed by
 * {@link NodeEvent}. Each event of the network carries the keys of all its
 * participants, so a departure is reported at its source node and the matching
 * arrival at its destination as two rows of the same rate. A departure-arrival
 * event is split over the {@code sn.rtnodes} routing paths through
 * non-stateful nodes, each sub-event carrying the keys of the nodes it crosses.
 * The enumeration is lazy and is redone after {@link #refresh()}.
 */
public final class EmbeddedNetwork implements EmbeddedPart {
    private final Network network;
    private final String prefix;
    private String name;
    private final Integer cutoff;
    private Set<String> injected = new TreeSet<String>();

    // lazily built
    private boolean built;
    private NetworkStruct sn;
    private int[][] hashed;
    private int nstates;
    private Set<Integer> vanishing;
    private int initial;
    private Map<StateKey, Integer> globalHash;
    private List<String> nodeNames;
    private List<String> classNames;
    private List<Integer> statefulNodes;
    private List<List<Arc>> arcs;
    private List<NodeEvent> labels;
    private Matrix rtnodes;

    /** Hashable int row. */
    private static final class StateKey {
        final int[] s;
        final int h;

        StateKey(int[] s) {
            this.s = s;
            this.h = java.util.Arrays.hashCode(s);
        }

        @Override
        public boolean equals(Object o) {
            return o instanceof StateKey && java.util.Arrays.equals(s, ((StateKey) o).s);
        }

        @Override
        public int hashCode() { return h; }
    }

    /** The sink marker of a routing path (Python {@code ('sink', node)}). */
    private static final class SinkHop {
    }

    /**
     * @param network the Markovian network (refused otherwise with {@code LINE:unsupported:NonMarkovian})
     * @param prefix  embedding prefix, empty for none
     * @param cutoff  open-class cutoff as in SolverCTMC, or {@code null}
     */
    public EmbeddedNetwork(Network network, String prefix, Integer cutoff) {
        LalMarkov.checkNetwork(network);
        this.network = network;
        this.prefix = prefix == null ? "" : prefix;
        this.name = !this.prefix.isEmpty() ? this.prefix : LalEmbed.nameOf(network);
        this.cutoff = cutoff;
    }

    /** The embedded LINE network. */
    public Network getNetwork() { return network; }
    public String getName() { return name; }
    void setName(String name) { this.name = name; }
    public String getPrefix() { return prefix; }
    /** The cutoff of open classes, or {@code null}. */
    public Integer getCutoff() { return cutoff; }

    // ------------------------------------------------------------------ build

    private void ensureBuilt() {
        if (!built) build();
    }

    private void build() {
        Set<List<Integer>> placeholders = new HashSet<List<Integer>>();
        Network net = enumerationNetwork(placeholders);
        // SolverCTMC's feature gate, as its runAnalyzer applies it: the Python
        // embedding runs through runAnalyzer (runAnalyzerChecks), while the
        // generator builder reached by getGenerator() skips the gate and would
        // enumerate some refused features anyway (size-based disciplines,
        // setup/delay-off, server parallelism), so it is applied here.
        List<String> unsupported = FeatureSet.unsupportedFeatures(SolverCTMC.getFeatureSet(), net.getUsedLangFeatures());
        if (!unsupported.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                    "LAL cannot embed network " + name + ": SolverCTMC does not support its features (feature: "
                            + String.join(", ", unsupported) + ").");
        }
        SolverCTMC solver = cutoff == null ? new SolverCTMC(net) : new SolverCTMC(net, "cutoff", cutoff.intValue());
        LalCollect collect = new LalCollect();
        collect.stop = true;
        solver.setLalCollect(collect);
        try {
            solver.getGenerator();
        } catch (LalCollectedException exc) {
            // the sink is filled
        }
        if (!collect.filled) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                    "LAL could not embed network " + name + ": SolverCTMC did not build its "
                            + "generator through the sync-action builder for this model.");
        }
        NetworkStruct s = collect.sn;
        int n = collect.stateSpaceHashed.getNumRows();
        int w = collect.stateSpaceHashed.getNumCols();
        int[][] h = new int[n][w];
        for (int i = 0; i < n; i++) for (int j = 0; j < w; j++) h[i][j] = (int) collect.stateSpaceHashed.get(i, j);
        if (collect.initialIndex < 0) {
            throw new LineInputException(ErrorId.input("Model"),
                    "LAL could not locate the initial state of network " + name + " in its "
                            + "enumerated state space; check the initial state and the cutoff.");
        }
        this.sn = s;
        this.hashed = h;
        this.nstates = n;
        this.vanishing = new HashSet<Integer>(collect.vanishing);
        this.initial = collect.initialIndex;
        this.globalHash = new HashMap<StateKey, Integer>();
        for (int i = 0; i < n; i++) globalHash.put(new StateKey(h[i]), i);
        this.nodeNames = new ArrayList<String>(s.nodenames);
        this.classNames = new ArrayList<String>(s.classnames);
        // Native fork-join: SolverCTMC solves a tag-augmented struct whose
        // auxiliary sibling classes (A_f1_b0_t0, ...) are copies of an original
        // class (sn.fjclassmap, -1 for originals). Name each auxiliary class after
        // its original, as SolverCTMC folds its metrics back, so an action key
        // reads the user's class; the list keeps the augmented length for sn indexing.
        if (s.isfjaugmented && s.fjclassmap != null) {
            for (int a = 0; a < s.fjclassmap.length() && a < classNames.size(); a++) {
                int r = (int) s.fjclassmap.get(a);
                if (r >= 0 && r < classNames.size()) classNames.set(a, classNames.get(r));
            }
        }
        this.statefulNodes = new ArrayList<Integer>();
        for (int isf = 0; isf < s.nstateful; isf++) statefulNodes.add((int) s.statefulToNode.get(isf));
        this.rtnodes = s.rtnodes;
        List<List<Arc>> perState = new ArrayList<List<Arc>>();
        for (int i = 0; i < n; i++) perState.add(new ArrayList<Arc>());
        List<NodeEvent> labs = new ArrayList<NodeEvent>();
        this.built = true;   // _split and _key read the fields set above
        try {
            for (LalCollect.EventArcs ev : collect.events) {
                if (!placeholders.isEmpty() && ev.actives.size() == 1 && ev.actives.get(0) instanceof Event) {
                    Event a = (Event) ev.actives.get(0);
                    if (a.getEvent() == EventType.DEP
                            && placeholders.contains(java.util.Arrays.asList(a.getNode(), a.getJobClass()))) {
                        continue;   // the placeholder Source emission; the hand agent drives these arrivals
                    }
                }
                for (Object[] split : split(ev.actives, ev.passives)) {
                    double fraction = (Double) split[0];
                    @SuppressWarnings("unchecked")
                    List<NodeEvent> keys = (List<NodeEvent>) split[1];
                    for (NodeEvent k : keys) if (!labs.contains(k)) labs.add(k);
                    Iterator<MatrixEntry> it = ev.matrix.nonZeroIterator();
                    while (it.hasNext()) {
                        MatrixEntry e = it.next();
                        int row = e.row, col = e.col;
                        double rate = e.value;
                        if (rate > 0) perState.get(row).add(new Arc(col, keys, rate * fraction, ev.immediate));
                    }
                }
            }
        } catch (RuntimeException exc) {
            this.built = false;
            throw exc;
        }
        this.arcs = perState;
        this.labels = Collections.unmodifiableList(labs);
    }

    /**
     * Split one event over the routing paths it takes through non-stateful nodes
     * (Python {@code _split}). Returns {@code [fraction, keys]} pairs with
     * fractions summing to one.
     *
     * <p>Under a finite capacity region an arc can also carry region records
     * ({@link RegionArrival}): a PARKED passive is a job the region refused
     * (WAITQ) or destroyed (DROP), which crossed the routing path but arrived
     * nowhere, so its own ARV key is dropped as a Sink's is; a RELEASED record is
     * a head-of-line job the arc let into the region, whose ARV is appended. A
     * BMAP batch arc repeats its Source DEP once per job, each paired with its
     * own arrival (or parked record), so its split is the product of the per-job
     * splits; a key repeated in a split counts once per copy.
     */
    private List<Object[]> split(List<Object> actives, List<Object> passivesIn) {
        List<Object> passives = new ArrayList<Object>();
        List<NodeEvent> extra = new ArrayList<NodeEvent>();
        for (Object r : passivesIn) {
            if (r instanceof RegionArrival && ((RegionArrival) r).released) {
                NodeEvent k = key(r);
                if (k != null) extra.add(k);
            } else {
                passives.add(r);
            }
        }
        List<Object[]> out = new ArrayList<Object[]>();
        if (actives.size() > 1 && actives.size() == passives.size()) {
            // A BMAP batch: the Source DEP once per job, each job paired with its own
            // arrival (or parked record) and routed independently.
            List<Object[]> combos = new ArrayList<Object[]>();
            combos.add(new Object[]{1.0, new ArrayList<NodeEvent>()});
            for (int i = 0; i < actives.size(); i++) {
                List<Object[]> sub = split(Collections.singletonList(actives.get(i)),
                        Collections.singletonList(passives.get(i)));
                List<Object[]> next = new ArrayList<Object[]>();
                for (Object[] c : combos) {
                    for (Object[] t : sub) {
                        @SuppressWarnings("unchecked")
                        List<NodeEvent> k1 = (List<NodeEvent>) c[1];
                        @SuppressWarnings("unchecked")
                        List<NodeEvent> k2 = (List<NodeEvent>) t[1];
                        List<NodeEvent> k = new ArrayList<NodeEvent>(k1);
                        k.addAll(k2);
                        next.add(new Object[]{(Double) c[0] * (Double) t[0], k});
                    }
                }
                combos = next;
            }
            for (Object[] c : combos) {
                @SuppressWarnings("unchecked")
                List<NodeEvent> k = (List<NodeEvent>) c[1];
                k.addAll(extra);
                out.add(new Object[]{c[0], Collections.unmodifiableList(k)});
            }
            return out;
        }
        boolean parked = passives.size() == 1 && passives.get(0) instanceof RegionArrival
                && ((RegionArrival) passives.get(0)).parked;
        List<NodeEvent> base = new ArrayList<NodeEvent>();
        int transition = -1;
        for (Object r : actives) if (r instanceof ModeEvent) { transition = ((ModeEvent) r).getNode(); break; }
        for (Object r : actives) base.addAll(keys(r, transition));
        if (!parked) for (Object r : passives) base.addAll(keys(r, transition));
        base.addAll(extra);
        if (actives.size() != 1 || passives.size() != 1 || !(actives.get(0) instanceof Event)
                || !isArrival(passives.get(0)) || ((Event) actives.get(0)).getEvent() != EventType.DEP
                || rtnodes == null || rtnodes.isEmpty()) {
            out.add(new Object[]{1.0, Collections.unmodifiableList(base)});
            return out;
        }
        Event a = (Event) actives.get(0);
        Object p = passives.get(0);
        int pNode = p instanceof RegionArrival ? ((RegionArrival) p).node : ((Event) p).getNode();
        int pClass = p instanceof RegionArrival ? ((RegionArrival) p).jobClass : ((Event) p).getJobClass();
        List<Object[]> paths = paths(a.getNode(), a.getJobClass(), pNode, pClass);
        double total = 0;
        for (Object[] path : paths) total += (Double) path[0];
        if (paths.isEmpty() || total <= 0) {
            out.add(new Object[]{1.0, Collections.unmodifiableList(base)});
            return out;
        }
        NodeEvent akey = key(a), pkey = key(p);
        for (Object[] path : paths) {
            @SuppressWarnings("unchecked")
            List<NodeEvent> hops = (List<NodeEvent>) path[1];
            boolean viaSink = (Boolean) path[2];
            List<NodeEvent> keys = new ArrayList<NodeEvent>();
            if (akey != null) keys.add(akey);
            for (NodeEvent k : hops) if (k != null) keys.add(k);
            if (!viaSink && !parked && pkey != null) keys.add(pkey);
            keys.addAll(extra);
            out.add(new Object[]{(Double) path[0] / total, Collections.unmodifiableList(keys)});
        }
        return out;
    }

    /** True for an ARV passive record: a sync {@link Event} or a {@link RegionArrival}. */
    private static boolean isArrival(Object record) {
        if (record instanceof RegionArrival) return true;
        return record instanceof Event && ((Event) record).getEvent() == EventType.ARV;
    }

    /**
     * Acyclic routing paths from (nodeA, classA) to (nodeP, classP) (Python
     * {@code _paths}): {@code [probability, hop keys, via sink]}. A cycle among
     * non-stateful nodes has infinitely many paths and is refused.
     */
    private List<Object[]> paths(int nodeA, int classA, int nodeP, int classP) {
        List<Object[]> out = new ArrayList<Object[]>();
        walk(nodeA, classA, nodeP, classP, 1.0, new ArrayList<Object>(), new HashSet<List<Integer>>(), out);
        List<Object[]> clean = new ArrayList<Object[]>();
        for (Object[] r : out) {
            @SuppressWarnings("unchecked")
            List<Object> hops = (List<Object>) r[1];
            List<NodeEvent> keys = new ArrayList<NodeEvent>();
            for (Object h : hops) if (h instanceof NodeEvent) keys.add((NodeEvent) h);
            clean.add(new Object[]{r[0], keys, r[2]});
        }
        return clean;
    }

    private void walk(int node, int cls, int nodeP, int classP, double prob, List<Object> hops,
                      Set<List<Integer>> seen, List<Object[]> out) {
        int K = classNames.size();
        int row = node * K + cls;
        for (int col = 0; col < rtnodes.getNumCols(); col++) {
            double v = rtnodes.get(row, col);
            if (!(v > 0)) continue;
            int nxt = col / K, ncls = col % K;
            double q = prob * v;
            if (sn.isstateful.get(nxt, 0) == 1.0) {
                if (!hops.isEmpty() && hops.get(hops.size() - 1) instanceof SinkHop) {
                    if (nxt == nodeP && ncls == classP) out.add(new Object[]{q, new ArrayList<Object>(hops), Boolean.TRUE});
                    continue;
                }
                if (nxt == nodeP && ncls == classP) out.add(new Object[]{q, close(hops, ncls), Boolean.FALSE});
                continue;
            }
            List<Integer> pair = java.util.Arrays.asList(nxt, ncls);
            if (seen.contains(pair)) {
                throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                        "LAL cannot embed network " + name + ": the routing cycles among non-stateful nodes through "
                                + nodeNames.get(nxt) + ".");
            }
            List<Object> hop = close(hops, ncls);
            hop.add(new NodeEvent(prefix, nodeNames.get(nxt), EventType.ARV, classNames.get(ncls)));
            if (sn.nodetype.get(nxt) == NodeType.Sink) hop.add(new SinkHop());
            Set<List<Integer>> next = new HashSet<List<Integer>>(seen);
            next.add(pair);
            walk(nxt, ncls, nodeP, classP, q, hop, next, out);
        }
    }

    /** Append the DEP of the last crossed node, leaving it in class {@code cls}. */
    private List<Object> close(List<Object> hops, int cls) {
        List<Object> out = new ArrayList<Object>(hops);
        if (!out.isEmpty() && out.get(out.size() - 1) instanceof NodeEvent
                && ((NodeEvent) out.get(out.size() - 1)).getEvent() == EventType.ARV) {
            NodeEvent last = (NodeEvent) out.get(out.size() - 1);
            out.add(new NodeEvent(prefix, last.getNode(), EventType.DEP, classNames.get(cls)));
        }
        return out;
    }

    /**
     * The network whose space is enumerated, recording the placeholder emissions
     * to drop (Python {@code _enumeration_network}). LINE gives a class whose
     * Source arrival is Disabled no state holding its jobs, so for every injected
     * class with a disabled emission a copy of the network gives the Source a
     * placeholder Exp(1) law; its own emissions are dropped, and the hand agent
     * drives those arrivals instead.
     */
    private Network enumerationNetwork(Set<List<Integer>> placeholders) {
        if (injected.isEmpty()) return network;
        Network net = network.copy();
        List<JobClass> classes = net.getClasses();
        List<String> cnames = new ArrayList<String>();
        for (JobClass jc : classes) cnames.add(jc.getName());
        List<Node> nodes = net.getNodes();
        for (int ind = 0; ind < nodes.size(); ind++) {
            if (!(nodes.get(ind) instanceof Source)) continue;
            Source src = (Source) nodes.get(ind);
            for (String cname : injected) {
                int k = cnames.indexOf(cname);
                if (k < 0) continue;
                JobClass jc = classes.get(k);
                Distribution law = src.getArrivalProcess(jc);
                if (law == null || law instanceof Disabled) {
                    src.setArrival(jc, new Exp(1.0));
                    placeholders.add(java.util.Arrays.asList(ind, k));
                }
            }
        }
        if (!placeholders.isEmpty()) net.refreshStruct(true);
        return net;
    }

    /** Record the classes hand agents inject (names); a change invalidates the enumeration. */
    public void setInjected(Set<String> classes) {
        Set<String> c = new TreeSet<String>(classes);
        if (!c.equals(injected)) {
            injected = c;
            if (built) refresh();
        }
    }

    /** Drop the enumeration so that the next use re-reads the network. */
    public void refresh() {
        built = false;
        sn = null;
        hashed = null;
        vanishing = null;
        globalHash = null;
        arcs = null;
        labels = null;
        rtnodes = null;
    }

    /**
     * Node keys of one LINE record. A Petri-net PRE or POST record of the JAR
     * stands for one place and every class with a positive enabling (PRE) or
     * firing (POST) count in its mode's matrix, where Python's global sync has
     * one record per (place, class); one key per such class, in class order,
     * reproduces Python's keys. Every other record has at most one key.
     */
    private List<NodeEvent> keys(Object record, int transition) {
        List<NodeEvent> out = new ArrayList<NodeEvent>();
        if (record instanceof ModeEvent && transition >= 0) {
            ModeEvent m = (ModeEvent) record;
            EventType event = m.getEvent();
            int node = m.getNode();
            if ((event == EventType.PRE || event == EventType.POST) && node >= 0 && node < nodeNames.size()) {
                Object param = sn.nodeparam == null ? null : sn.nodeparam.get(sn.nodes.get(transition));
                if (param instanceof TransitionNodeParam) {
                    TransitionNodeParam tp = (TransitionNodeParam) param;
                    List<Matrix> mats = event == EventType.PRE ? tp.enabling : tp.firing;
                    if (mats != null && m.getMode() >= 0 && m.getMode() < mats.size() && mats.get(m.getMode()) != null) {
                        Matrix mat = mats.get(m.getMode());
                        if (node < mat.getNumRows()) {
                            for (int c = 0; c < mat.getNumCols() && c < classNames.size(); c++) {
                                if (mat.get(node, c) > 0) out.add(new NodeEvent(prefix, nodeNames.get(node), event, classNames.get(c)));
                            }
                            return out;
                        }
                    }
                }
            }
        }
        NodeEvent k = key(record);
        if (k != null) out.add(k);
        return out;
    }

    /** Translate a LINE sync, mode-event or fork record into a node key (Python {@code _key}). */
    private NodeEvent key(Object record) {
        if (record instanceof RegionArrival) {
            RegionArrival ra = (RegionArrival) record;
            if (ra.node < 0 || ra.node >= nodeNames.size()) return null;
            String index = ra.jobClass >= 0 && ra.jobClass < classNames.size() ? classNames.get(ra.jobClass) : null;
            return new NodeEvent(prefix, nodeNames.get(ra.node), EventType.ARV, index);
        }
        if (record instanceof FJSync) {
            FJSync f = (FJSync) record;
            return new NodeEvent(prefix, nodeNames.get(f.fork), EventType.DEP, classNames.get(f.jobclass));
        }
        if (record instanceof ModeEvent) {
            ModeEvent m = (ModeEvent) record;
            int node = m.getNode();
            if (node < 0 || node >= nodeNames.size()) return null;
            EventType event = m.getEvent();
            if (event == EventType.LOCAL) return null;
            if (event == EventType.ENABLE || event == EventType.FIRE || (event == EventType.PHASE && isTransition(node))) {
                return new NodeEvent(prefix, nodeNames.get(node), event, modeName(node, m.getMode()));
            }
            // a PRE/POST record reached without its transition (no mode matrices to read):
            // the JAR record carries no class of its own, and Python's default is class 0
            return new NodeEvent(prefix, nodeNames.get(node), event, classNames.isEmpty() ? null : classNames.get(0));
        }
        Event e = (Event) record;
        int node = e.getNode();
        if (node < 0 || node >= nodeNames.size()) return null;
        EventType event = e.getEvent();
        if (event == EventType.LOCAL) return null;
        if (event == EventType.PHASE && isTransition(node)) {
            return new NodeEvent(prefix, nodeNames.get(node), event, modeName(node, e.getJobClass()));
        }
        int cls = e.getJobClass();
        String index = cls >= 0 && cls < classNames.size() ? classNames.get(cls) : null;
        return new NodeEvent(prefix, nodeNames.get(node), event, index);
    }

    private boolean isTransition(int node) {
        return sn.nodetype.get(node) == NodeType.Transition;
    }

    private String modeName(int node, int mode) {
        Object param = sn.nodeparam == null ? null : sn.nodeparam.get(sn.nodes.get(node));
        if (param instanceof TransitionNodeParam) {
            List<String> names = ((TransitionNodeParam) param).modenames;
            if (names != null && mode >= 0 && mode < names.size() && names.get(mode) != null && !names.get(mode).isEmpty()) {
                return names.get(mode);
            }
        }
        return "mode" + mode;
    }

    // ------------------------------------------------------------ resolution

    /** Key of a node action, validating names against the network. */
    public NodeEvent resolve(Object node, EventType event, Object jobclass, String mode) {
        List<String> nnames = new ArrayList<String>();
        for (Node n : network.getNodes()) nnames.add(n.getName());
        List<String> cnames = new ArrayList<String>();
        for (JobClass c : network.getClasses()) cnames.add(c.getName());
        String nname = LalEmbed.nameOf(node);
        if (!nnames.contains(nname)) throw new IllegalArgumentException("network " + name + " has no node '" + nname + "'");
        if (event == null) throw new IllegalArgumentException("expected an EventType member, got None");
        if (mode != null && jobclass != null) throw new IllegalArgumentException("give jobclass or mode, not both");
        String index;
        if (mode != null) {
            index = mode;
        } else if (jobclass != null) {
            index = LalEmbed.nameOf(jobclass);
            if (!cnames.contains(index)) throw new IllegalArgumentException("network " + name + " has no class '" + index + "'");
        } else {
            index = null;
        }
        return new NodeEvent(prefix, nname, event, index);
    }

    // -------------------------------------------------------------- dynamics

    public int getInitial() {
        ensureBuilt();
        return initial;
    }

    public List<NodeEvent> getLabels() {
        ensureBuilt();
        return labels;
    }

    public boolean hasVanishing() {
        ensureBuilt();
        return !vanishing.isEmpty();
    }

    public boolean isVanishing(int s) {
        ensureBuilt();
        return vanishing.contains(s);
    }

    /** Number of enumerated global states. */
    public int getNumStates() {
        ensureBuilt();
        return nstates;
    }

    /** The private struct the generator builder read. */
    public NetworkStruct getStruct() {
        ensureBuilt();
        return sn;
    }

    /** Hashed global state {@code s}: one index into each stateful node's space. */
    int[] hashedState(int s) {
        ensureBuilt();
        return hashed[s];
    }

    /** Global index of a hashed state, or {@code null}. */
    Integer lookup(int[] row) {
        ensureBuilt();
        return globalHash.get(new StateKey(row));
    }

    public List<Arc> outgoing(int s) {
        ensureBuilt();
        return arcs.get(s);
    }

    /**
     * Passive response of a node to an injected arrival in global state
     * {@code s}; an empty list blocks the injection (no successor within LINE's
     * enumerated space, e.g. at the cutoff).
     */
    public List<Response> inject(int s, NodeEvent key) {
        ensureBuilt();
        int node = nodeNames.indexOf(key.getNode());
        int cls = classNames.indexOf(key.getIndex());
        int isf = (int) sn.nodeToStateful.get(node);
        int row = hashed[s][isf];
        Ret.EventResult res = State.afterEventHashed(sn, node, row, EventType.ARV, cls);
        List<Response> result = new ArrayList<Response>();
        Matrix out = res.outspace;
        Matrix prob = res.outprob;
        for (int i = 0; i < out.getNumElements(); i++) {
            double h = out.get(i);
            if (h < 0) continue;
            int[] target = hashed[s].clone();
            target[isf] = (int) h;
            Integer ns = globalHash.get(new StateKey(target));
            double p = prob != null && i < prob.getNumElements() ? prob.get(i) : 1.0;
            if (ns != null && p > 0) result.add(new Response(ns, p));
        }
        return result;
    }

    public void checkInjection(NodeEvent key) {
        if (key.getEvent() != EventType.ARV) {
            throw new IllegalArgumentException("only ARV node actions can be driven by a hand agent, not " + key.label());
        }
        if (key.getIndex() == null) {
            throw new IllegalArgumentException("an injected arrival needs a job class: " + key.label());
        }
        NetworkStruct s = network.getStruct();
        int node = s.nodenames.indexOf(key.getNode());
        if (s.isstateful.get(node, 0) != 1.0) {
            throw new IllegalArgumentException(key.getNode() + " is not a stateful node and cannot receive an injected arrival");
        }
        int cls = s.classnames.indexOf(key.getIndex());
        double njobs = s.njobs.get(cls);
        if (!Double.isInfinite(njobs) && !Double.isNaN(njobs)) {
            throw new LineInputException(ErrorId.input("Model"), "cannot inject arrivals of closed class " + key.getIndex()
                    + " into " + key.getNode() + ": it would break the population of the chain LINE enumerates.");
        }
    }

    // ----------------------------------------------------------- projections

    public NodeRow nodeRow(int s, Object node) {
        ensureBuilt();
        String nm = LalEmbed.nameOf(node);
        int ind = nodeNames.indexOf(nm);
        if (ind < 0 || sn.isstateful.get(ind, 0) != 1.0) throw new IllegalArgumentException(nm + " is not a stateful node");
        int isf = (int) sn.nodeToStateful.get(ind);
        Matrix space = sn.space.get(sn.stateful.get(isf));
        return new NodeRow(sn, ind, space.getRow(hashed[s][isf]));
    }

    public List<NodeAgent> nodeStates() {
        ensureBuilt();
        List<NodeAgent> out = new ArrayList<NodeAgent>();
        for (int isf = 0; isf < statefulNodes.size(); isf++) out.add(new NodeAgent(nodeNames.get(statefulNodes.get(isf)), isf));
        return out;
    }

    public String nodeStateLabel(int s, int isf) {
        ensureBuilt();
        int row = hashed[s][isf];
        Matrix space = sn.space.get(sn.stateful.get(isf));
        StringBuilder sb = new StringBuilder("[");
        if (row >= 0 && row < space.getNumRows()) {
            for (int j = 0; j < space.getNumCols(); j++) {
                if (j > 0) sb.append(' ');
                sb.append(LalFormat.pyG(space.get(row, j)));
            }
        }
        return sb.append(']').toString();
    }

    public int stageOf(int s) { return -1; }

    public List<String> stageNames() { return Collections.emptyList(); }

    /** Names of the injected classes. */
    Set<String> getInjected() { return Collections.unmodifiableSet(new LinkedHashSet<String>(injected)); }
}
