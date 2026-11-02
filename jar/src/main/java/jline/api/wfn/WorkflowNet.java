/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.wfn;

import java.io.IOException;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.GlobalConstants;
import jline.io.ErrorId;
import jline.io.PnmlIO;
import jline.lang.ClosedClass;
import jline.lang.JobClass;
import jline.lang.Mode;
import jline.lang.Model;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.RoutingMatrix;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.TimingStrategy;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Fork;
import jline.lang.nodes.Join;
import jline.lang.nodes.Node;
import jline.lang.nodes.Place;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Router;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.nodes.Transition;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.lang.processes.Immediate;
import jline.lang.processes.ME;
import jline.lang.processes.MMDP;
import jline.lang.processes.MarkovModulated;
import jline.lang.processes.Markovian;
import jline.lang.processes.PH;
import jline.lang.processes.RAP;
import jline.lang.workflow.Workflow;
import jline.lang.workflow.WorkflowActivity;
import jline.solvers.NetworkSolver;
import jline.solvers.SolverResult;
import jline.util.matrix.Matrix;

import static jline.io.InputOutput.line_error;

/**
 * A Workflow Net (WF-net) model for performance analysis.
 *
 * <p>A WF-net (van der Aalst, 1997/98) is a Petri net with exactly one source
 * place i (no incoming arcs), exactly one sink place o (no outgoing arcs), and
 * every place and transition on a directed path from i to o. A case is one
 * token put in i; it is complete when one token reaches o.</p>
 *
 * <p>WorkflowNet does not have a solver of its own. It checks that the net is a
 * WF-net and that it is sound, and then either analyses one case exactly or
 * compiles the net into an ordinary {@link Network}:</p>
 * <ul>
 *   <li>{@link #validate()}: structural WF-net conditions</li>
 *   <li>{@link #checkSoundness(int)}: k-soundness on the reachability graph</li>
 *   <li>{@link #getCycleTime()}: exact phase-type law of the case duration of
 *       one case without contention (any sound net, PH timing)</li>
 *   <li>{@link #getCycleTimeAnalysis()}: moments, CDF, percentiles, expected
 *       firings per transition and expected token-time per place</li>
 *   <li>{@link #getResourceLoads(double)}: per-resource load of an open stream of cases</li>
 *   <li>{@link #toWorkflow()}: equivalent Workflow, for block-structured nets</li>
 *   <li>{@code toNetwork("forkjoin")}: fork-join queueing network, block-structured nets</li>
 *   <li>{@code toNetwork("spn")}: stochastic Petri net with a case-counter place, any sound net</li>
 *   <li>{@link #getCaseMetrics(NetworkSolver)}: case throughput, WIP, cycle time
 *       and resource utilisation from a solver of a compiled network</li>
 * </ul>
 *
 * <p>TIMING. A timed transition fires after a phase-type delay (Exp, Erlang,
 * HyperExp, Coxian, Cox2, APH, PH) under race semantics with enabling memory: a
 * transition disabled by a conflicting firing loses its progress. An immediate
 * transition fires in zero time; among the enabled immediate transitions only
 * those of the highest priority fire, chosen with probability proportional to
 * their weights.</p>
 *
 * <p>SEMANTICS OF THE TWO NETWORK TARGETS WITH MANY CASES. The fork-join target
 * keeps case identity, since LINE joins only synchronise siblings of the same
 * job. The SPN target uses uncoloured tokens, so an AND-join may pair tokens of
 * different cases; its case-counter place gives the mean number of cases in
 * the system and, by Little's law, the exact mean cycle time under that
 * semantics. Percentiles are not available from it.</p>
 *
 * <pre>
 * WorkflowNet wfn = new WorkflowNet("SimpleWFN");
 * WFNPlace i = wfn.addPlace("i");
 * WFNPlace p = wfn.addPlace("p");
 * WFNPlace o = wfn.addPlace("o");
 * WFNTransition t1 = wfn.addTransition("Task1", new Exp(1.0));
 * WFNTransition t2 = wfn.addTransition("Task2", new Exp(2.0));
 * wfn.addArc(i, t1); wfn.addArc(t1, p);
 * wfn.addArc(p, t2); wfn.addArc(t2, o);
 * SoundnessReport report = wfn.checkSoundness();
 * PH ph = wfn.getCycleTime();          // hypoexponential, mean 1.5
 * </pre>
 *
 * <p>MATLAB twin: {@code matlab/src/api/wfn/WorkflowNet.m}.</p>
 */
public class WorkflowNet extends Model {

    /** Names prefixed so that compiled networks never collide with user names */
    public static final String RESERVED_PREFIX = "wfn_";

    private static final String CALLER = "WorkflowNet";

    private final List<WFNPlace> places = new ArrayList<WFNPlace>();
    private final List<WFNTransition> transitions = new ArrayList<WFNTransition>();
    private final List<WFNArc> arcs = new ArrayList<WFNArc>();
    private final List<WFNResource> resources = new ArrayList<WFNResource>();
    private final Map<String, Integer> placeMap = new HashMap<String, Integer>();
    private final Map<String, Integer> transitionMap = new HashMap<String, Integer>();

    /** Source place i, set by validate() if not given */
    private WFNPlace sourcePlace;

    /** Sink place o, set by validate() if not given */
    private WFNPlace sinkPlace;

    /** Interarrival distribution of cases (open analysis), or null */
    private Distribution arrivalProcess;

    /** Number of concurrent cases (closed analysis), 0 = open */
    private int closedCases = 0;

    /** Largest reachability graph explored before giving up */
    private double stateCap = 1e5;

    /** Element map of the last network built by toNetwork */
    private Compiled compiled;

    /**
     * Create a new WorkflowNet.
     *
     * @param name model name
     */
    public WorkflowNet(String name) {
        super(name);
    }

    // ------------------------------------------------------------------
    // construction
    // ------------------------------------------------------------------

    /**
     * Add a place without tokens.
     *
     * @param name place name
     * @return the new place
     */
    public WFNPlace addPlace(String name) {
        return addPlace(name, 0);
    }

    /**
     * Add a place.
     *
     * <p>INITIALMARKING is informational: the analyses always start from k
     * tokens in the source place, as WF-net soundness does.</p>
     *
     * @param name           place name
     * @param initialMarking initial token count
     * @return the new place
     */
    public WFNPlace addPlace(String name, int initialMarking) {
        checkNewName(name);
        WFNPlace place = new WFNPlace(this, name, initialMarking);
        place.setIndex(places.size());
        places.add(place);
        placeMap.put(name, place.getIndex());
        return place;
    }

    /**
     * Add a timed transition firing after an Exp(1) delay.
     *
     * @param name transition name
     * @return the new transition
     */
    public WFNTransition addTransition(String name) {
        return addTransition(name, null, null, null, null, null);
    }

    /**
     * Add a transition; an {@link Immediate} distribution makes it immediate.
     *
     * @param name         transition name
     * @param distribution firing-time distribution
     * @return the new transition
     */
    public WFNTransition addTransition(String name, Distribution distribution) {
        return addTransition(name, distribution, null, null, null, null);
    }

    /**
     * Add a transition. A null argument takes its default, as an empty
     * argument does in the MATLAB twin.
     *
     * @param name         transition name
     * @param distribution firing-time distribution (default Exp(1)); an
     *                     Immediate distribution makes the transition immediate
     * @param timing       TimingStrategy.TIMED or TimingStrategy.IMMEDIATE
     * @param servers      concurrent firings allowed (default
     *                     {@link WFNTransition#INFINITE_SERVERS}, i.e. no
     *                     contention unless a resource is assigned)
     * @param priority     firing priority of an immediate transition (default 1)
     * @param weight       firing weight of an immediate transition (default 1)
     * @return the new transition
     */
    public WFNTransition addTransition(String name, Distribution distribution, TimingStrategy timing,
                                       Integer servers, Integer priority, Double weight) {
        if (distribution == null) {
            distribution = new Exp(1);
        }
        if (timing == null) {
            timing = (distribution instanceof Immediate) ? TimingStrategy.IMMEDIATE : TimingStrategy.TIMED;
        }
        int srv = servers == null ? WFNTransition.INFINITE_SERVERS : servers;
        int prio = priority == null ? 1 : priority;
        double w = weight == null ? 1.0 : weight;
        if (timing == TimingStrategy.IMMEDIATE) {
            distribution = Immediate.getInstance();
        } else if (distribution instanceof Immediate) {
            throw fail(ErrorId.input("Argument"), String.format(
                    "Timed transition \"%s\" cannot have an Immediate distribution; declare it TimingStrategy.IMMEDIATE.", name));
        }
        if (!(srv >= 1)) {
            throw fail(ErrorId.input("Argument"), "Number of servers must be at least 1.");
        }
        if (!(w > 0) || !(prio > 0)) {
            throw fail(ErrorId.input("Argument"), "Firing weight and priority must be positive.");
        }
        checkNewName(name);
        WFNTransition transition = new WFNTransition(this, name, distribution, timing, srv, prio, w);
        transition.setIndex(transitions.size());
        transitions.add(transition);
        transitionMap.put(name, transition.getIndex());
        return transition;
    }

    /**
     * Add an arc of weight 1.
     *
     * @param source place or transition of this net
     * @param target transition or place of this net
     * @return the new arc
     */
    public WFNArc addArc(WFNNode source, WFNNode target) {
        return addArc(source, target, 1);
    }

    /**
     * Add an arc between elements named SOURCE and TARGET, weight 1.
     *
     * @param source name of a place or transition
     * @param target name of a transition or place
     * @return the new arc
     */
    public WFNArc addArc(String source, String target) {
        return addArc(getPlaceOrTransition(source), getPlaceOrTransition(target), 1);
    }

    /**
     * Add an arc between elements named SOURCE and TARGET.
     *
     * @param source name of a place or transition
     * @param target name of a transition or place
     * @param weight positive integer weight
     * @return the new arc
     */
    public WFNArc addArc(String source, String target, int weight) {
        return addArc(getPlaceOrTransition(source), getPlaceOrTransition(target), weight);
    }

    /**
     * Add an arc from a place to a transition or vice versa.
     *
     * @param source place or transition of this net
     * @param target transition or place of this net
     * @param weight positive integer weight
     * @return the new arc
     */
    public WFNArc addArc(WFNNode source, WFNNode target, int weight) {
        checkOwned(source);
        checkOwned(target);
        if ((source instanceof WFNPlace) == (target instanceof WFNPlace)) {
            throw fail(ErrorId.input("Model"),
                    "Arcs must connect a place to a transition or vice versa, not two places or two transitions.");
        }
        if (weight < 1) {
            throw fail(ErrorId.input("Model"), String.format(
                    "Arc %s -> %s has weight %d; arc weights must be positive integers.",
                    source.getName(), target.getName(), weight));
        }
        WFNArc arc = new WFNArc(this, source, target, weight);
        arcs.add(arc);
        return arc;
    }

    /** Declare the source place (checked by validate). @param place a place of this net */
    public void setSource(WFNPlace place) {
        checkOwned(place);
        this.sourcePlace = place;
    }

    /** Declare the source place by name (checked by validate). @param name place name */
    public void setSource(String name) {
        setSource(getPlace(name));
    }

    /** Declare the sink place (checked by validate). @param place a place of this net */
    public void setSink(WFNPlace place) {
        checkOwned(place);
        this.sinkPlace = place;
    }

    /** Declare the sink place by name (checked by validate). @param name place name */
    public void setSink(String name) {
        setSink(getPlace(name));
    }

    /** As {@link #setResource(WFNTransition, String, Integer, SchedStrategy)} with defaults. */
    public WFNResource setResource(WFNTransition transition, String name) {
        return setResource(transition, name, null, null);
    }

    /** As {@link #setResource(WFNTransition, String, Integer, SchedStrategy)} with default scheduling. */
    public WFNResource setResource(WFNTransition transition, String name, Integer servers) {
        return setResource(transition, name, servers, null);
    }

    /** As {@link #setResource(WFNTransition, String, Integer, SchedStrategy)}, transition by name. */
    public WFNResource setResource(String transition, String name) {
        return setResource(getTransition(transition), name, null, null);
    }

    /** As {@link #setResource(WFNTransition, String, Integer, SchedStrategy)}, transition by name. */
    public WFNResource setResource(String transition, String name, Integer servers) {
        return setResource(getTransition(transition), name, servers, null);
    }

    /** As {@link #setResource(WFNTransition, String, Integer, SchedStrategy)}, transition by name. */
    public WFNResource setResource(String transition, String name, Integer servers, SchedStrategy scheduling) {
        return setResource(getTransition(transition), name, servers, scheduling);
    }

    /**
     * Assign a shared resource to a timed transition.
     *
     * <p>A resource is shared by every task that names it and by every case.
     * Calling it again with an existing NAME reuses that resource; SERVERS and
     * SCHEDULING, when not null, update it.</p>
     *
     * @param transition timed transition of this net
     * @param name       resource name
     * @param servers    number of servers (default 1 for a new resource)
     * @param scheduling scheduling strategy (default FCFS for a new resource)
     * @return the resource
     */
    public WFNResource setResource(WFNTransition transition, String name, Integer servers, SchedStrategy scheduling) {
        if (transition == null) {
            throw fail(ErrorId.input("Argument"), "First argument must be a transition.");
        }
        checkOwned(transition);
        if (transition.isImmediate()) {
            throw fail(ErrorId.input("Argument"), String.format(
                    "Immediate transition \"%s\" takes no time and cannot hold a resource.", transition.getName()));
        }
        if (transition.hasFiniteServers()) {
            throw fail(ErrorId.input("Argument"), String.format(
                    "Transition \"%s\" already limits its own concurrency to %d servers; a task is constrained either "
                            + "by its own servers or by a shared resource, not both.",
                    transition.getName(), transition.getServers()));
        }
        WFNResource resource = null;
        for (WFNResource r : resources) {
            if (r.getName().equals(name)) {
                resource = r;
                break;
            }
        }
        if (resource == null) {
            resource = new WFNResource(name, servers == null ? 1 : servers,
                    scheduling == null ? SchedStrategy.FCFS : scheduling);
            resources.add(resource);
        } else {
            if (servers != null) {
                resource.setServers(servers);
            }
            if (scheduling != null) {
                resource.setScheduling(scheduling);
            }
        }
        transition.setResource(resource);
        return resource;
    }

    /**
     * Set the stream of cases for open analysis to an interarrival distribution.
     *
     * @param process interarrival distribution, or null to clear it
     */
    public void setArrivalProcess(Distribution process) {
        this.arrivalProcess = process;
    }

    /**
     * Set the stream of cases by type; only {@code "none"}, which clears it,
     * takes no parameter.
     *
     * @param process "none"
     */
    public void setArrivalProcess(String process) {
        setArrivalProcess(process, null);
    }

    /**
     * Set the stream of cases by type: {@code ("poisson", rate)},
     * {@code ("map", mapObject)} or {@code ("none", null)}.
     *
     * @param process stream type
     * @param param   its parameter
     */
    public void setArrivalProcess(String process, Object param) {
        String type = process == null ? "" : process.toLowerCase();
        if (type.equals("none")) {
            this.arrivalProcess = null;
        } else if (type.equals("poisson")) {
            if (!(param instanceof Number) || !(((Number) param).doubleValue() > 0)) {
                throw fail(ErrorId.input("Argument"), "A Poisson stream needs a positive rate.");
            }
            this.arrivalProcess = new Exp(((Number) param).doubleValue());
        } else if (type.equals("map")) {
            if (!(param instanceof MarkovModulated)) {
                throw fail(ErrorId.input("Argument"), "A MAP stream needs a MAP object.");
            }
            this.arrivalProcess = (Distribution) param;
        } else {
            throw fail(ErrorId.input("Argument"), String.format("Unknown arrival process type: %s", process));
        }
    }

    /**
     * Set k concurrent cases (closed analysis); 0 = open.
     *
     * @param k number of cases
     */
    public void setClosedCases(int k) {
        if (k < 0) {
            throw fail(ErrorId.input("Argument"), "The number of closed cases must be a non-negative integer.");
        }
        this.closedCases = k;
    }

    /**
     * Set the largest state space explored by the analyses.
     *
     * @param cap state cap
     */
    public void setStateCap(double cap) {
        if (!(cap >= 1)) {
            throw fail(ErrorId.input("Argument"), "The state cap must be a positive number.");
        }
        this.stateCap = cap;
    }

    public List<WFNPlace> getPlaces() {
        return places;
    }

    public List<WFNTransition> getTransitions() {
        return transitions;
    }

    public List<WFNArc> getArcs() {
        return arcs;
    }

    public List<WFNResource> getResources() {
        return resources;
    }

    public WFNPlace getSourcePlace() {
        return sourcePlace;
    }

    public WFNPlace getSinkPlace() {
        return sinkPlace;
    }

    public Distribution getArrivalProcess() {
        return arrivalProcess;
    }

    public int getClosedCases() {
        return closedCases;
    }

    public double getStateCap() {
        return stateCap;
    }

    /**
     * Get a place by name.
     *
     * @param name place name
     * @return the place
     */
    public WFNPlace getPlace(String name) {
        Integer idx = placeMap.get(name);
        if (idx == null) {
            throw fail(ErrorId.input("Model"), String.format("Place \"%s\" not found.", name));
        }
        return places.get(idx);
    }

    /**
     * Get a transition by name.
     *
     * @param name transition name
     * @return the transition
     */
    public WFNTransition getTransition(String name) {
        Integer idx = transitionMap.get(name);
        if (idx == null) {
            throw fail(ErrorId.input("Model"), String.format("Transition \"%s\" not found.", name));
        }
        return transitions.get(idx);
    }

    /**
     * Input and output arc weights, places x transitions.
     *
     * @return {Pre, Post}
     */
    public Matrix[] getIncidence() {
        int[][][] inc = incidence();
        int nP = places.size();
        int nT = transitions.size();
        Matrix pre = new Matrix(nP, nT);
        Matrix post = new Matrix(nP, nT);
        for (int p = 0; p < nP; p++) {
            for (int t = 0; t < nT; t++) {
                pre.set(p, t, inc[0][p][t]);
                post.set(p, t, inc[1][p][t]);
            }
        }
        return new Matrix[]{pre, post};
    }

    // ------------------------------------------------------------------
    // structure and soundness
    // ------------------------------------------------------------------

    /**
     * Check the structural WF-net conditions.
     *
     * <p>Requires exactly one place without incoming arcs (the source i),
     * exactly one place without outgoing arcs (the sink o), and every place and
     * transition on a directed path from i to o, which is strong connectivity
     * once the arc o -&gt; i is added. A declared source or sink must be that
     * place. On success sourcePlace and sinkPlace are set; on failure a
     * LINE:input:Model error names the offending nodes.</p>
     */
    public void validate() {
        if (places.isEmpty()) {
            throw fail(ErrorId.input("Model"), "A workflow net must have at least one place.");
        }
        if (transitions.isEmpty()) {
            throw fail(ErrorId.input("Model"), "A workflow net must have at least one transition.");
        }
        int[][][] inc = incidence();
        int[][] pre = inc[0];
        int[][] post = inc[1];
        int nP = places.size();
        int nT = transitions.size();
        for (int t = 0; t < nT; t++) {
            boolean hasIn = false;
            boolean hasOut = false;
            for (int p = 0; p < nP; p++) {
                hasIn |= pre[p][t] > 0;
                hasOut |= post[p][t] > 0;
            }
            if (!hasIn) {
                throw fail(ErrorId.input("Model"), String.format(
                        "Transition \"%s\" has no input place, so it is not on a path from the source.", transitions.get(t).getName()));
            }
            if (!hasOut) {
                throw fail(ErrorId.input("Model"), String.format(
                        "Transition \"%s\" has no output place, so it is not on a path to the sink.", transitions.get(t).getName()));
            }
        }
        List<Integer> srcCand = new ArrayList<Integer>();
        List<Integer> snkCand = new ArrayList<Integer>();
        for (int p = 0; p < nP; p++) {
            int in = 0;
            int out = 0;
            for (int t = 0; t < nT; t++) {
                in += post[p][t];
                out += pre[p][t];
            }
            if (in == 0) {
                srcCand.add(p);
            }
            if (out == 0) {
                snkCand.add(p);
            }
        }
        if (srcCand.size() != 1) {
            throw fail(ErrorId.input("Model"), String.format(
                    "A WF-net has exactly one source place (a place without incoming arcs); found %d: %s.",
                    srcCand.size(), nameList(places, srcCand)));
        }
        if (snkCand.size() != 1) {
            throw fail(ErrorId.input("Model"), String.format(
                    "A WF-net has exactly one sink place (a place without outgoing arcs); found %d: %s.",
                    snkCand.size(), nameList(places, snkCand)));
        }
        int src = srcCand.get(0);
        int snk = snkCand.get(0);
        if (sourcePlace != null && sourcePlace.getIndex() != src) {
            throw fail(ErrorId.input("Model"), String.format(
                    "Place \"%s\" was declared the source, but \"%s\" is the only place without incoming arcs.",
                    sourcePlace.getName(), places.get(src).getName()));
        }
        if (sinkPlace != null && sinkPlace.getIndex() != snk) {
            throw fail(ErrorId.input("Model"), String.format(
                    "Place \"%s\" was declared the sink, but \"%s\" is the only place without outgoing arcs.",
                    sinkPlace.getName(), places.get(snk).getName()));
        }
        // node graph: places 0..nP-1, transitions nP..nP+nT-1
        int n = nP + nT;
        boolean[][] A = new boolean[n][n];
        boolean[][] At = new boolean[n][n];
        for (int p = 0; p < nP; p++) {
            for (int t = 0; t < nT; t++) {
                if (pre[p][t] > 0) {
                    A[p][nP + t] = true;
                    At[nP + t][p] = true;
                }
                if (post[p][t] > 0) {
                    A[nP + t][p] = true;
                    At[p][nP + t] = true;
                }
            }
        }
        boolean[] fwd = bfs(A, new int[]{src});
        boolean[] bwd = bfs(At, new int[]{snk});
        List<String> off = new ArrayList<String>();
        for (int v = 0; v < n; v++) {
            if (!(fwd[v] && bwd[v])) {
                off.add("\"" + (v < nP ? places.get(v).getName() : transitions.get(v - nP).getName()) + "\"");
            }
        }
        if (!off.isEmpty()) {
            throw fail(ErrorId.input("Model"), String.format(
                    "Not a WF-net: %s not on a path from source \"%s\" to sink \"%s\".",
                    join(off, ", "), places.get(src).getName(), places.get(snk).getName()));
        }
        sourcePlace = places.get(src);
        sinkPlace = places.get(snk);
    }

    /** As {@link #checkSoundness(int, double)} with k = 1 and the stateCap property. */
    public SoundnessReport checkSoundness() {
        return checkSoundness(1, stateCap);
    }

    /** As {@link #checkSoundness(int, double)} with the stateCap property. */
    public SoundnessReport checkSoundness(int k) {
        return checkSoundness(k, stateCap);
    }

    /**
     * Decide k-soundness on the reachability graph.
     *
     * <p>From the marking with K tokens in the source the net is k-sound when
     * (1) the final marking, K tokens in the sink, is reachable from every
     * reachable marking (option to complete), (2) no reachable marking puts K
     * tokens in the sink together with other tokens (proper completion) and (3)
     * every transition fires in some reachable marking (no dead transitions).
     * The untimed net is explored, as soundness is a property of the net, not
     * of its timing. A marking that strictly covers one of its ancestors proves
     * the net unbounded, hence unsound. If STATECAP markings are explored
     * first, the verdict is "unknown", never "sound".</p>
     *
     * @param k        number of tokens in the source
     * @param stateCap largest number of markings explored
     * @return the report; {@link SoundnessReport#isSound()} is the verdict
     */
    public SoundnessReport checkSoundness(int k, double stateCap) {
        if (k < 1) {
            throw fail(ErrorId.input("Argument"), "k must be a positive integer.");
        }
        validate();
        int[][][] inc = incidence();
        int[][] pre = inc[0];
        int[][] C = diff(inc[1], pre);
        int nP = places.size();
        int nT = transitions.size();
        int s = sourcePlace.getIndex();
        int o = sinkPlace.getIndex();
        int[] m0 = new int[nP];
        m0[s] = k;
        int[] mf = new int[nP];
        mf[o] = k;

        SoundnessReport report = new SoundnessReport();
        report.k = k;
        report.verdict = SoundnessReport.UNKNOWN;

        Reach rg = untimedReachability(pre, C, m0, stateCap);
        report.stateSpaceSize = rg.M.size();
        if (rg.status.equals("unbounded")) {
            report.verdict = SoundnessReport.UNSOUND;
            report.unbounded = true;
            report.unboundedWitness = rg.witness[0];
            report.witnesses.add(String.format("unbounded: %s strictly covers its ancestor %s",
                    markingString(rg.witness[0]), markingString(rg.witness[1])));
            return report;
        } else if (rg.status.equals("cap")) {
            report.verdict = SoundnessReport.UNKNOWN;
            report.unboundedOrTooLarge = true;
            report.witnesses.add(String.format(
                    "state cap of %d markings reached before the reachability graph was complete", (long) stateCap));
            return report;
        }

        int n = rg.M.size();
        boolean[] isFinal = new boolean[n];
        boolean anyFinal = false;
        for (int i = 0; i < n; i++) {
            isFinal[i] = Arrays.equals(rg.M.get(i), mf);
            anyFinal |= isFinal[i];
        }
        int[] outdeg = new int[n];
        boolean[] fired = new boolean[nT];
        List<List<Integer>> rev = new ArrayList<List<Integer>>();
        for (int i = 0; i < n; i++) {
            rev.add(new ArrayList<Integer>());
        }
        for (int[] e : rg.E) {
            outdeg[e[0]]++;
            fired[e[2]] = true;
            rev.get(e[1]).add(e[0]);
        }
        for (int i = 0; i < n; i++) {
            if (outdeg[i] == 0 && !isFinal[i]) {
                report.deadlocks.add(rg.M.get(i));
                report.witnesses.add(String.format("deadlock: %s enables no transition", markingString(rg.M.get(i))));
            }
        }
        for (int i = 0; i < n; i++) {
            if (rg.M.get(i)[o] >= k && !isFinal[i]) {
                report.improperCompletion.add(rg.M.get(i));
                report.witnesses.add(String.format("improper completion: %s", markingString(rg.M.get(i))));
            }
        }
        // backward reachability from the final marking
        boolean[] coreach = new boolean[n];
        ArrayDeque<Integer> queue = new ArrayDeque<Integer>();
        for (int i = 0; i < n; i++) {
            if (isFinal[i]) {
                coreach[i] = true;
                queue.add(i);
            }
        }
        while (!queue.isEmpty()) {
            int cur = queue.poll();
            for (int prev : rev.get(cur)) {
                if (!coreach[prev]) {
                    coreach[prev] = true;
                    queue.add(prev);
                }
            }
        }
        for (int i = 0; i < n; i++) {
            if (!coreach[i]) {
                report.noOptionToComplete.add(rg.M.get(i));
                if (outdeg[i] > 0) {
                    report.witnesses.add(String.format(
                            "no option to complete: from %s the final marking is unreachable", markingString(rg.M.get(i))));
                }
            }
        }
        for (int t = 0; t < nT; t++) {
            if (!fired[t]) {
                report.deadTransitions.add(transitions.get(t).getName());
                report.witnesses.add(String.format("dead transition: \"%s\" never fires", transitions.get(t).getName()));
            }
        }
        boolean sound = anyFinal && report.deadlocks.isEmpty() && report.improperCompletion.isEmpty()
                && report.noOptionToComplete.isEmpty() && report.deadTransitions.isEmpty();
        report.verdict = sound ? SoundnessReport.SOUND : SoundnessReport.UNSOUND;
        return report;
    }

    // ------------------------------------------------------------------
    // exact single-case analysis
    // ------------------------------------------------------------------

    /**
     * Exact case cycle time of one case without contention.
     *
     * <p>The reachability graph of the timed net from one token in the source
     * becomes an absorbing CTMC whose absorbing state is the final marking;
     * immediate transitions are folded out of it, so the case duration is
     * exactly phase-type for any sound net with phase-type timing,
     * series-parallel or not. Requires 1-soundness.</p>
     *
     * @return the PH law of the case duration
     */
    public PH getCycleTime() {
        return getCycleTimeAnalysis().ph;
    }

    /**
     * Full single-case analysis: PH law, moments, CDF, percentiles, expected
     * firings per transition, expected token-time per place.
     *
     * @return the analysis
     */
    public CycleTimeAnalysis getCycleTimeAnalysis() {
        Chain ch = singleCaseChain();
        int n = ch.Q.length;
        double asum = 0;
        for (double a : ch.alpha) {
            asum += a;
        }
        if (n == 0 || asum <= GlobalConstants.FineTol) {
            throw fail(ErrorId.unsupported("Structure"), String.format(
                    "Every case of \"%s\" completes in zero time, so its cycle time has no phase-type law.", getName()));
        }
        double[][] negQ = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                negQ[i][j] = -ch.Q[i][j];
            }
        }
        double[] nrow = rowSolve(ch.alpha, negQ);
        double[] m = new double[3];
        double[] v = ch.alpha;
        double fact = 1;
        for (int j = 0; j < 3; j++) {
            v = rowSolve(v, negQ);
            fact *= (j + 1);
            double sv = 0;
            for (double x : v) {
                sv += x;
            }
            m[j] = fact * sv;
        }
        Matrix alphaM = new Matrix(1, n);
        for (int i = 0; i < n; i++) {
            alphaM.set(0, i, ch.alpha[i]);
        }
        Matrix QM = toMatrix(ch.Q);
        CycleTimeAnalysis an = new CycleTimeAnalysis(alphaM, QM);
        an.ph = new PH(alphaM, QM);
        an.mean = m[0];
        an.moments = m;
        an.variance = m[1] - m[0] * m[0];
        an.scv = an.variance / (m[0] * m[0]);
        an.zeroTimeProb = 1 - asum;
        int nT = transitions.size();
        int nP = places.size();
        an.transitions = new String[nT];
        an.expectedFirings = new double[nT];
        for (int t = 0; t < nT; t++) {
            an.transitions[t] = transitions.get(t).getName();
            double f = ch.firings0[t];
            for (int i = 0; i < n; i++) {
                f += nrow[i] * (ch.Rfire[i][t] + ch.Gfire[i][t]);
            }
            an.expectedFirings[t] = f;
        }
        an.places = new String[nP];
        an.expectedTokenTime = new double[nP];
        for (int p = 0; p < nP; p++) {
            an.places[p] = places.get(p).getName();
            double x = 0;
            for (int i = 0; i < n; i++) {
                x += nrow[i] * ch.Mtang[i][p];
            }
            an.expectedTokenTime[p] = x;
        }
        an.numStates = n;
        return an;
    }

    /**
     * Per-resource load of an open stream of cases at the rate of the arrival process.
     *
     * @return the loads
     */
    public ResourceLoads getResourceLoads() {
        if (arrivalProcess == null) {
            throw fail(ErrorId.input("Argument"), "Give LAMBDA or set an arrival process.");
        }
        return getResourceLoads(1.0 / arrivalProcess.getMean());
    }

    /**
     * Per-resource load of an open stream of cases.
     *
     * <p>One row per resource and per task with a finite server count: the
     * offered load LAMBDA * sum_t E[firings of t] * E[time of t] divided by the
     * servers, using the expected firings of one case. The open system is
     * stable only if every load is below 1.</p>
     *
     * @param lambda case arrival rate
     * @return the loads
     */
    public ResourceLoads getResourceLoads(double lambda) {
        CycleTimeAnalysis an = getCycleTimeAnalysis();
        double[] f = an.expectedFirings;
        List<String> names = new ArrayList<String>();
        List<Integer> servers = new ArrayList<Integer>();
        List<Double> demand = new ArrayList<Double>();
        for (WFNResource res : resources) {
            double d = 0;
            for (int t = 0; t < transitions.size(); t++) {
                WFNTransition tr = transitions.get(t);
                if (tr.getResource() == res) {
                    d += f[t] * tr.getDistribution().getMean();
                }
            }
            names.add(res.getName());
            servers.add(res.getServers());
            demand.add(d);
        }
        for (int t = 0; t < transitions.size(); t++) {
            WFNTransition tr = transitions.get(t);
            if (tr.isTimed() && tr.hasFiniteServers()) {
                names.add(tr.getName());
                servers.add(tr.getServers());
                demand.add(f[t] * tr.getDistribution().getMean());
            }
        }
        ResourceLoads loads = new ResourceLoads();
        int n = names.size();
        loads.resource = names.toArray(new String[n]);
        loads.servers = new int[n];
        loads.demandPerCase = new double[n];
        loads.load = new double[n];
        loads.stable = new boolean[n];
        for (int i = 0; i < n; i++) {
            loads.servers[i] = servers.get(i);
            loads.demandPerCase[i] = demand.get(i);
            loads.load[i] = lambda * demand.get(i) / servers.get(i);
            loads.stable[i] = loads.load[i] < 1;
        }
        return loads;
    }

    // ------------------------------------------------------------------
    // block structure, Workflow, Network
    // ------------------------------------------------------------------

    /**
     * True if the net reduces to a process tree.
     *
     * <p>The net is reduced by five rules until nothing applies: fold a
     * single-input single-output transition between two places into a place,
     * fold a single-input single-output place between two transitions into a
     * transition, merge parallel places (AND block), merge parallel transitions
     * (XOR block, choices resolved by immediate transitions of equal priority,
     * in proportion to their weights) and absorb a self-loop transition
     * (geometric loop). It is block-structured if it reduces to one place.</p>
     *
     * @return true if block-structured
     */
    public boolean isBlockStructured() {
        validate();
        return reduceToTree().ok;
    }

    /**
     * Equivalent Workflow of a block-structured net.
     *
     * <p>Each timed transition maps to an activity with its distribution and
     * each block to the Workflow precedence of the same meaning. Immediate
     * transitions take no time and disappear; where a fork or join needs an
     * anchor that the net does not provide, an Immediate activity named
     * wfn_aux_&lt;n&gt; is added. Workflow.Loop executes its body a geometric
     * number of times &gt;= 1, so a loop with work on its return path is
     * refused. Workflow models an Immediate activity at rate
     * GlobalConstants.Immediate, so its toPH() agrees with getCycleTime() up to
     * that rate, not to machine precision.</p>
     *
     * @return the workflow
     */
    public Workflow toWorkflow() {
        requireSound(1);
        Reduction red = reduceToTree();
        if (!red.ok) {
            throw fail(ErrorId.unsupported("Structure"),
                    String.format("toWorkflow requires a block-structured WF-net: %s", red.reason));
        }
        WfState st = new WfState(new Workflow(String.format("%s_workflow", getName())));
        wfBranch(red.tree, st);
        return st.wf;
    }

    /**
     * Compile the workflow net to a LINE Network, with the soundness gate on.
     *
     * @param target "forkjoin" or "spn"
     * @return the network
     * @see #toNetwork(String, Object...)
     */
    public Network toNetwork(String target) {
        return toNetwork(target, new Object[0]);
    }

    /**
     * Compile the workflow net to a LINE Network.
     *
     * <p>TARGET "forkjoin" (block-structured nets): AND-split -&gt; Fork,
     * AND-join -&gt; Join, XOR and loops -&gt; probabilistic routing, a task
     * -&gt; Delay (no contention), a Queue of its own (finite servers) or the
     * Queue of its resource. Tasks sharing a resource are told apart by class.
     * Solvers: MVA (fork-join approximations), JMT, LDES.</p>
     *
     * <p>TARGET "spn" (any sound net): a stochastic Petri net with a
     * case-counter place. A task on a resource becomes an immediate acquire
     * followed by the timed task, which releases the resource; waiting tasks
     * take a free server in random order, in proportion to their weights,
     * whatever the resource scheduling (the fork-join target honours it). Its
     * transitions create and destroy tokens (an AND-split makes two of one),
     * which SolverSSA and SolverLDES simulate; SolverCTMC and SolverJMT do not
     * support that.</p>
     *
     * <p>Open analysis (setArrivalProcess) gives a Source and a Sink; closed
     * analysis (setClosedCases(k)) recirculates k cases through a zero-time
     * restart. The soundness gate (k-soundness, k the number of closed cases or
     * 1) is on by default; pass {@code "checkSoundness", false} to skip it on
     * nets too large to explore.</p>
     *
     * @param target  "forkjoin" or "spn"
     * @param options name/value pairs: "checkSoundness", Boolean
     * @return the network
     */
    public Network toNetwork(String target, Object... options) {
        if (target == null || target.isEmpty()) {
            throw fail(ErrorId.input("Argument"), "Target must be specified as 'forkjoin' or 'spn'.");
        }
        boolean doCheck = true;
        for (int i = 0; i < options.length; i += 2) {
            String opt = String.valueOf(options[i]);
            if (opt.equalsIgnoreCase("checksoundness") && i + 1 < options.length) {
                doCheck = Boolean.TRUE.equals(options[i + 1]);
            } else {
                throw fail(ErrorId.input("Argument"), String.format("Unknown option \"%s\".", opt));
            }
        }
        if (closedCases == 0 && arrivalProcess == null) {
            throw fail(ErrorId.input("Model"),
                    "Set an arrival process (open analysis) or setClosedCases(k) (closed analysis) before compiling to a Network.");
        }
        if (closedCases > 0 && arrivalProcess != null) {
            throw fail(ErrorId.input("Model"),
                    "Both an arrival process and closed cases are set; clear one of them (setArrivalProcess(\"none\") or setClosedCases(0)).");
        }
        validate();
        if (doCheck) {
            requireSound(Math.max(1, closedCases));
        }
        String tgt = target.toLowerCase();
        if (tgt.equals("forkjoin")) {
            return compileToForkJoin();
        } else if (tgt.equals("spn")) {
            return compileToSPN();
        }
        throw fail(ErrorId.input("Argument"), String.format("Unknown compilation target: %s", target));
    }

    /**
     * Case-level metrics from a solver of the network returned by the last
     * toNetwork call: throughput, WIP, mean cycle time (Little's law), resource
     * utilisation, per-task response times (forkjoin) or tokens in service
     * (spn) and mean tokens per place (spn only).
     *
     * @param solver solver built on the last compiled network
     * @return the metrics
     */
    public CaseMetrics getCaseMetrics(NetworkSolver solver) {
        Compiled c = compiled;
        if (c == null || solver == null || solver.model != c.network) {
            throw fail(ErrorId.input("Argument"),
                    "The solver is not built on the network returned by the last toNetwork call of this WorkflowNet.");
        }
        SolverResult avg = solver.getAvg();
        Matrix Q = avg.QN;
        Matrix U = avg.UN;
        Matrix R = avg.RN;
        Matrix T = avg.TN;
        Network net = c.network;
        CaseMetrics metrics = new CaseMetrics();
        metrics.target = c.target;
        metrics.mode = c.mode;
        if (c.target.equals("forkjoin")) {
            double X;
            if (c.mode.equals("open")) {
                X = c.lambda;
                metrics.cycleTime = fjTreeTime(c.tree, c, R, net, new int[]{-1});
                metrics.wip = X * metrics.cycleTime;
            } else {
                X = T.get(net.getStationIndex(c.restart), 0);
                metrics.wip = c.k;
                metrics.cycleTime = c.k / X;
            }
            metrics.throughput = X;
            int nt = c.tasks.size();
            metrics.tasks = new String[nt];
            metrics.taskValues = new double[nt];
            for (int j = 0; j < nt; j++) {
                TaskRec tr = c.tasks.get(j);
                metrics.tasks[j] = tr.name;
                metrics.taskValues[j] = R.get(net.getStationIndex(tr.node), tr.cls);
            }
            int nr = c.resources.size();
            metrics.resources = new String[nr];
            metrics.resourceServers = new int[nr];
            metrics.resourceUtilization = new double[nr];
            for (int j = 0; j < nr; j++) {
                ResRec rr = c.resources.get(j);
                metrics.resources[j] = rr.name;
                metrics.resourceServers[j] = rr.servers;
                metrics.resourceUtilization[j] = rowSum(U, net.getStationIndex(rr.node));
            }
        } else {
            int ci = net.getStationIndex(c.counter);
            metrics.wip = rowSum(Q, ci);
            double X = c.mode.equals("open") ? c.lambda : rowSum(T, ci);
            metrics.throughput = X;
            metrics.cycleTime = metrics.wip / X;
            int np = c.places.length;
            metrics.places = new String[np];
            metrics.placeQLen = new double[np];
            for (int j = 0; j < np; j++) {
                metrics.places[j] = c.places[j].getName();
                metrics.placeQLen[j] = rowSum(Q, net.getStationIndex(c.places[j]));
            }
            int nb = c.busy.size();
            metrics.tasks = new String[nb];
            metrics.taskValues = new double[nb];
            for (int j = 0; j < nb; j++) {
                metrics.tasks[j] = c.busy.get(j).name;
                metrics.taskValues[j] = rowSum(Q, net.getStationIndex(c.busy.get(j).place));
            }
            int nr = c.resources.size();
            metrics.resources = new String[nr];
            metrics.resourceServers = new int[nr];
            metrics.resourceUtilization = new double[nr];
            for (int j = 0; j < nr; j++) {
                ResRec rr = c.resources.get(j);
                double busy = 0;
                for (int b : rr.busy) {
                    busy += rowSum(Q, net.getStationIndex(c.busy.get(b).place));
                }
                metrics.resources[j] = rr.name;
                metrics.resourceServers[j] = rr.servers;
                metrics.resourceUtilization[j] = busy / rr.servers;
            }
        }
        return metrics;
    }

    /**
     * Write the net to PNML with one token in the source.
     *
     * <p>Builds the plain Petri net (no case counter, no resources) and writes
     * it with {@link PnmlIO#save}, so that {@link #fromPNML(String)} reads it
     * back with its timing.</p>
     *
     * @param filename output path
     */
    public void savePNML(String filename) {
        validate();
        Network model = buildPlainNetwork(1);
        try {
            PnmlIO.save(model, filename);
        } catch (IOException e) {
            line_error(ErrorId.input("File"), CALLER, String.format("Cannot write %s: %s", filename, e.getMessage()), e);
        }
    }

    // ------------------------------------------------------------------
    // static constructors and helpers
    // ------------------------------------------------------------------

    /** As {@link #fromPNML(String, String)} reading the first net. */
    public static WorkflowNet fromPNML(String filename) {
        return fromPNML(filename, null);
    }

    /**
     * Create a WorkflowNet from a PNML file.
     *
     * <p>Reads the net with {@link PnmlIO#load} and converts it with
     * {@link #fromNetwork}; the source and sink are found from the structure. A
     * file from another tool is untimed and reads with every transition
     * exponential at rate 1.</p>
     *
     * @param filename input path
     * @param netName  id of the net to read, or null for the first
     * @return the workflow net
     */
    public static WorkflowNet fromPNML(String filename, String netName) {
        Network model = PnmlIO.load(filename, netName == null || netName.isEmpty() ? null : netName);
        return fromNetwork(model);
    }

    /**
     * Create a WorkflowNet from a LINE Petri net.
     *
     * <p>Copies the places, the transitions and their arcs of a single-class
     * Network made of Place and Transition nodes. A transition must have
     * exactly one mode and no inhibitor arcs or firing-rate dependence, since a
     * WF-net transition has one firing rule. The result is validated.</p>
     *
     * @param model the Petri net
     * @return the workflow net
     */
    public static WorkflowNet fromNetwork(Network model) {
        if (model == null) {
            throw fail(ErrorId.input("Argument"), "Argument must be a LINE Network object.");
        }
        if (model.getNumberOfClasses() != 1) {
            throw fail(ErrorId.unsupported("MultiClass"),
                    "A WF-net has uncoloured tokens; the Network must have exactly one class.");
        }
        WorkflowNet net = new WorkflowNet(String.format("%s_wfn", model.getName()));
        List<Node> nodes = model.getNodes();
        for (Node nd : nodes) {
            if (nd instanceof Place) {
                Matrix st = ((Place) nd).getState();
                int tokens = 0;
                if (st != null && !st.isEmpty()) {
                    tokens = (int) Math.round(st.elementSum());
                }
                WFNPlace newPlace = net.addPlace(nd.getName(), tokens);
                newPlace.setNetworkPlace((Place) nd);
            } else if (!(nd instanceof Transition)) {
                throw fail(ErrorId.unsupported("Node"), String.format(
                        "Node \"%s\" is a %s; a WF-net holds only places and transitions.",
                        nd.getName(), nd.getClass().getSimpleName()));
            }
        }
        for (Node node : nodes) {
            if (!(node instanceof Transition)) {
                continue;
            }
            Transition nd = (Transition) node;
            if (nd.getNumberOfModes() != 1) {
                throw fail(ErrorId.unsupported("Transition"), String.format(
                        "Transition \"%s\" has %d modes; a WF-net transition has exactly one firing rule.",
                        nd.getName(), nd.getNumberOfModes()));
            }
            Mode mode = nd.getModes().get(0);
            Matrix inh = nd.inhibitingConditions.get(mode);
            if (inh != null) {
                for (int i = 0; i < inh.getNumRows(); i++) {
                    for (int j = 0; j < inh.getNumCols(); j++) {
                        double x = inh.get(i, j);
                        if (!Double.isInfinite(x) && !Double.isNaN(x)) {
                            throw fail(ErrorId.unsupported("Transition"), String.format(
                                    "Transition \"%s\" has inhibitor arcs, which WF-nets do not have.", nd.getName()));
                        }
                    }
                }
            }
            if (nd.firingRateDependence.get(mode) != null) {
                throw fail(ErrorId.unsupported("Transition"), String.format(
                        "Transition \"%s\" has a marking-dependent firing rate, which WF-net analysis does not support.",
                        nd.getName()));
            }
            TimingStrategy timing = nd.timingStrategies.get(mode);
            if (timing == null) {
                timing = TimingStrategy.TIMED;
            }
            Distribution dist = timing == TimingStrategy.IMMEDIATE
                    ? Immediate.getInstance() : nd.distributions.get(mode);
            WFNTransition newT = net.addTransition(nd.getName(), dist, timing, nd.getNumberOfModeServers(mode),
                    (int) Math.round(nd.firingPriorities.get(0, 0)), nd.firingWeights.get(0, 0));
            newT.setNetworkTransition(nd);
            Matrix ein = nd.enablingConditions.get(mode);
            Matrix eout = nd.firingOutcomes.get(mode);
            for (int j = 0; j < nodes.size(); j++) {
                if (ein.get(j, 0) > 0) {
                    net.addArc(nodes.get(j).getName(), nd.getName(), (int) Math.round(ein.get(j, 0)));
                }
            }
            for (int j = 0; j < nodes.size(); j++) {
                if (eout.get(j, 0) > 0) {
                    if (!(nodes.get(j) instanceof Place)) {
                        throw fail(ErrorId.unsupported("Node"), String.format(
                                "Transition \"%s\" fires into \"%s\", which is not a place.",
                                nd.getName(), nodes.get(j).getName()));
                    }
                    net.addArc(nd.getName(), nodes.get(j).getName(), (int) Math.round(eout.get(j, 0)));
                }
            }
        }
        net.validate();
        return net;
    }

    /**
     * One-line summary of a soundness report.
     *
     * @param report the report
     * @return the summary
     */
    public static String formatReport(SoundnessReport report) {
        if (SoundnessReport.SOUND.equals(report.verdict)) {
            return String.format("%d-sound, %d reachable markings", report.k, report.stateSpaceSize);
        }
        String str = join(report.witnesses, "; ");
        if (str.isEmpty()) {
            str = report.verdict;
        }
        return str;
    }

    // ------------------------------------------------------------------
    // internals
    // ------------------------------------------------------------------

    private static RuntimeException fail(ErrorId id, String msg) {
        line_error(id, CALLER, msg);
        return new IllegalStateException(msg); // unreachable: line_error always throws
    }

    private void checkNewName(String name) {
        if (name == null) {
            throw fail(ErrorId.input("Argument"), "A name is required.");
        }
        if (placeMap.containsKey(name) || transitionMap.containsKey(name)) {
            throw fail(ErrorId.input("Model"), String.format(
                    "A place or transition named \"%s\" already exists in workflow net \"%s\".", name, getName()));
        }
        if (name.startsWith(RESERVED_PREFIX)) {
            throw fail(ErrorId.input("Model"), String.format(
                    "Names starting with \"%s\" are reserved for compiled networks: \"%s\".", RESERVED_PREFIX, name));
        }
    }

    private void checkOwned(WFNNode obj) {
        boolean ok = false;
        if (obj instanceof WFNPlace) {
            ok = obj.getIndex() >= 0 && obj.getIndex() < places.size() && places.get(obj.getIndex()) == obj;
        } else if (obj instanceof WFNTransition) {
            ok = obj.getIndex() >= 0 && obj.getIndex() < transitions.size() && transitions.get(obj.getIndex()) == obj;
        }
        if (!ok) {
            throw fail(ErrorId.input("Model"), String.format(
                    "Element is not a place or transition of workflow net \"%s\".", getName()));
        }
    }

    private WFNNode getPlaceOrTransition(String name) {
        Integer idx = placeMap.get(name);
        if (idx != null) {
            return places.get(idx);
        }
        idx = transitionMap.get(name);
        if (idx != null) {
            return transitions.get(idx);
        }
        throw fail(ErrorId.input("Model"), String.format("No place or transition named \"%s\" found.", name));
    }

    private String markingString(int[] m) {
        List<String> parts = new ArrayList<String>();
        for (int p = 0; p < m.length; p++) {
            if (m[p] != 0) {
                parts.add(String.format("%s:%d", places.get(p).getName(), m[p]));
            }
        }
        return "[" + join(parts, ", ") + "]";
    }

    private void requireSound(int k) {
        SoundnessReport report = checkSoundness(k);
        if (SoundnessReport.UNKNOWN.equals(report.verdict)) {
            throw fail(ErrorId.numerical("StateSpace"), String.format(
                    "Soundness of \"%s\" (k=%d) is undecided: %s. Raise stateCap, or skip the gate where the method allows it.",
                    getName(), k, formatReport(report)));
        }
        if (!report.isSound()) {
            throw fail(ErrorId.unsupported("Structure"), String.format(
                    "The WF-net \"%s\" is not %d-sound, so the case cycle time is undefined: %s",
                    getName(), k, formatReport(report)));
        }
    }

    /** {Pre, Post}, places x transitions */
    private int[][][] incidence() {
        int nP = places.size();
        int nT = transitions.size();
        int[][] pre = new int[nP][nT];
        int[][] post = new int[nP][nT];
        for (WFNArc arc : arcs) {
            if (arc.getSource() instanceof WFNPlace) {
                pre[arc.getSource().getIndex()][arc.getTarget().getIndex()] += arc.getWeight();
            } else {
                post[arc.getTarget().getIndex()][arc.getSource().getIndex()] += arc.getWeight();
            }
        }
        return new int[][][]{pre, post};
    }

    /**
     * Absorbing CTMC of one case, immediate states folded.
     *
     * <p>A state is the marking plus the phase of every enabled phase-type
     * transition with more than one phase. Zero-time states (an immediate
     * transition is enabled, or a newly enabled transition still has to draw
     * its initial phase) are eliminated by solving for their absorption
     * probabilities into tangible states, and the expected immediate firings
     * are carried along.</p>
     */
    private Chain singleCaseChain() {
        requireSound(1);
        int[][][] inc = incidence();
        int[][] pre = inc[0];
        int[][] C = diff(inc[1], pre);
        int nP = places.size();
        int nT = transitions.size();
        boolean[] isImm = new boolean[nT];
        int[] prio = new int[nT];
        double[] wgt = new double[nT];
        int[] srv = new int[nT];
        double[][] pha = new double[nT][];
        double[][][] phS = new double[nT][][];
        int[] ord = new int[nT];
        for (int t = 0; t < nT; t++) {
            WFNTransition tr = transitions.get(t);
            isImm[t] = tr.isImmediate();
            prio[t] = tr.getPriority();
            wgt[t] = tr.getWeight();
            srv[t] = tr.getServers();
            if (!isImm[t]) {
                Object[] rep = phRepresentation(tr.getDistribution(), tr.getName());
                pha[t] = (double[]) rep[0];
                phS[t] = (double[][]) rep[1];
                ord[t] = pha[t].length;
            }
        }
        int[] mf = new int[nP];
        mf[sinkPlace.getIndex()] = 1;
        int[] m0 = new int[nP];
        m0[sourcePlace.getIndex()] = 1;

        // states: marking then phase (0 = not drawn, else 1-based phase) of every transition
        Map<String, Integer> keys = new HashMap<String, Integer>();
        List<int[]> S = new ArrayList<int[]>();
        List<Integer> kind = new ArrayList<Integer>();   // 1 = zero-time, 2 = tangible, 3 = absorbing
        List<Integer> ef = new ArrayList<Integer>();
        List<Integer> et = new ArrayList<Integer>();
        List<Double> ev = new ArrayList<Double>();
        List<Integer> el = new ArrayList<Integer>();     // firing transition, -1 = none
        S.add(new int[nP + nT]);
        System.arraycopy(m0, 0, S.get(0), 0, nP);
        keys.put(Arrays.toString(S.get(0)), 0);
        for (int head = 0; head < S.size(); head++) {
            int[] x = S.get(head);
            int[] m = Arrays.copyOfRange(x, 0, nP);
            int[] ph = Arrays.copyOfRange(x, nP, nP + nT);
            int[] deg = enablingDegree(pre, m);
            List<int[]> succ = new ArrayList<int[]>();
            List<Double> val = new ArrayList<Double>();
            List<Integer> lab = new ArrayList<Integer>();
            boolean immEnabled = false;
            for (int t = 0; t < nT; t++) {
                immEnabled |= isImm[t] && deg[t] > 0;
            }
            if (Arrays.equals(m, mf)) {
                kind.add(3);
            } else if (immEnabled) {
                kind.add(1);
                int maxPrio = Integer.MIN_VALUE;
                for (int t = 0; t < nT; t++) {
                    if (isImm[t] && deg[t] > 0) {
                        maxPrio = Math.max(maxPrio, prio[t]);
                    }
                }
                double wsum = 0;
                for (int t = 0; t < nT; t++) {
                    if (isImm[t] && deg[t] > 0 && prio[t] == maxPrio) {
                        wsum += wgt[t];
                    }
                }
                for (int t = 0; t < nT; t++) {
                    if (isImm[t] && deg[t] > 0 && prio[t] == maxPrio) {
                        succ.add(afterFiring(m, ph, C, t, pre, ord));
                        val.add(wgt[t] / wsum);
                        lab.add(t);
                    }
                }
            } else {
                int[] act = new int[nT];
                for (int t = 0; t < nT; t++) {
                    act[t] = Math.min(deg[t], srv[t]);
                }
                for (int t = 0; t < nT; t++) {
                    if (!isImm[t] && ord[t] > 1 && act[t] > 1) {
                        throw fail(ErrorId.unsupported("Distribution"), String.format(
                                "Transition \"%s\" is enabled %d times at once with a %d-phase firing law; the exact "
                                        + "single-case analysis keeps one phase per transition, so it supports concurrent firings "
                                        + "only for exponential laws.", transitions.get(t).getName(), act[t], ord[t]));
                    }
                }
                int need = -1;
                for (int t = 0; t < nT; t++) {
                    if (!isImm[t] && ord[t] > 1 && act[t] > 0 && ph[t] == 0) {
                        need = t;
                        break;
                    }
                }
                if (need >= 0) {
                    kind.add(1);
                    for (int j = 0; j < ord[need]; j++) {
                        if (pha[need][j] > 0) {
                            int[] y = x.clone();
                            y[nP + need] = j + 1;
                            succ.add(y);
                            val.add(pha[need][j]);
                            lab.add(-1);
                        }
                    }
                } else {
                    kind.add(2);
                    boolean anyEn = false;
                    for (int t = 0; t < nT; t++) {
                        if (isImm[t] || act[t] <= 0) {
                            continue;
                        }
                        anyEn = true;
                        if (ord[t] == 1) {
                            succ.add(afterFiring(m, ph, C, t, pre, ord));
                            val.add(-phS[t][0][0] * act[t]);
                            lab.add(t);
                        } else {
                            int j = ph[t] - 1;
                            for (int j2 = 0; j2 < ord[t]; j2++) {
                                if (j2 != j && phS[t][j][j2] > 0) {
                                    int[] y = x.clone();
                                    y[nP + t] = j2 + 1;
                                    succ.add(y);
                                    val.add(phS[t][j][j2]);
                                    lab.add(-1);
                                }
                            }
                            double exitRate = 0;
                            for (int j2 = 0; j2 < ord[t]; j2++) {
                                exitRate -= phS[t][j][j2];
                            }
                            if (exitRate > GlobalConstants.FineTol) {
                                succ.add(afterFiring(m, ph, C, t, pre, ord));
                                val.add(exitRate);
                                lab.add(t);
                            }
                        }
                    }
                    if (!anyEn) {
                        throw fail(ErrorId.internal("Invariant"), String.format(
                                "Sound net \"%s\" reached a dead marking %s in the timed chain.", getName(), markingString(m)));
                    }
                }
            }
            for (int e = 0; e < succ.size(); e++) {
                String key = Arrays.toString(succ.get(e));
                Integer to = keys.get(key);
                if (to == null) {
                    to = S.size();
                    if (to + 1 > stateCap) {
                        throw fail(ErrorId.numerical("StateSpace"), String.format(
                                "The single-case chain of \"%s\" exceeds the state cap of %d states.", getName(), (long) stateCap));
                    }
                    S.add(succ.get(e));
                    keys.put(key, to);
                }
                ef.add(head);
                et.add(to);
                ev.add(val.get(e));
                el.add(lab.get(e));
            }
        }

        int n = S.size();
        int[] pos = new int[n];
        int nZ = 0;
        int nTT = 0;
        int nA = 0;
        List<Integer> iT = new ArrayList<Integer>();
        for (int i = 0; i < n; i++) {
            switch (kind.get(i)) {
                case 1:
                    pos[i] = nZ++;
                    break;
                case 2:
                    pos[i] = nTT++;
                    iT.add(i);
                    break;
                default:
                    pos[i] = nA++;
                    break;
            }
        }
        // zero-time part: probabilities
        double[][] PZZ = new double[nZ][nZ];
        double[][] PZT = new double[nZ][nTT];
        double[][] PZA = new double[nZ][1];
        double[][] CZ = new double[nZ][nT];
        for (int e = 0; e < ef.size(); e++) {
            if (kind.get(ef.get(e)) != 1) {
                continue;
            }
            int z = pos[ef.get(e)];
            int to = et.get(e);
            switch (kind.get(to)) {
                case 1:
                    PZZ[z][pos[to]] += ev.get(e);
                    break;
                case 2:
                    PZT[z][pos[to]] += ev.get(e);
                    break;
                default:
                    PZA[z][0] += ev.get(e);
                    break;
            }
            if (el.get(e) >= 0) {
                CZ[z][el.get(e)] += ev.get(e);
            }
        }
        double[][] IZ = new double[nZ][nZ];
        for (int i = 0; i < nZ; i++) {
            for (int j = 0; j < nZ; j++) {
                IZ[i][j] = (i == j ? 1.0 : 0.0) - PZZ[i][j];
            }
        }
        double[][] BT = solve(IZ, PZT);
        double[][] BA = solve(IZ, PZA);
        double[][] FZ = solve(IZ, CZ);
        // tangible part: rates
        double[][] Q = new double[nTT][nTT];
        double[][] Rfire = new double[nTT][nT];
        double[][] Gfire = new double[nTT][nT];
        for (int e = 0; e < ef.size(); e++) {
            if (kind.get(ef.get(e)) != 2) {
                continue;
            }
            int s = pos[ef.get(e)];
            double r = ev.get(e);
            Q[s][s] -= r;
            if (el.get(e) >= 0) {
                Rfire[s][el.get(e)] += r;
            }
            int to = et.get(e);
            if (kind.get(to) == 2) {
                Q[s][pos[to]] += r;
            } else if (kind.get(to) == 1) {
                int z = pos[to];
                for (int j = 0; j < nTT; j++) {
                    Q[s][j] += r * BT[z][j];
                }
                for (int j = 0; j < nT; j++) {
                    Gfire[s][j] += r * FZ[z][j];
                }
            }
        }
        Chain ch = new Chain();
        ch.Q = Q;
        ch.Rfire = Rfire;
        ch.Gfire = Gfire;
        ch.Mtang = new int[nTT][];
        for (int i = 0; i < nTT; i++) {
            ch.Mtang[i] = Arrays.copyOfRange(S.get(iT.get(i)), 0, nP);
        }
        switch (kind.get(0)) {
            case 2:
                ch.alpha = new double[nTT];
                ch.alpha[pos[0]] = 1;
                ch.firings0 = new double[nT];
                break;
            case 1:
                ch.alpha = BT[pos[0]].clone();
                ch.firings0 = FZ[pos[0]].clone();
                break;
            default:
                ch.alpha = new double[0];
                ch.firings0 = new double[nT];
                break;
        }
        ch.zeroTimeAbsorption = BA;
        return ch;
    }

    /** Reduce a block-structured WF-net to a process tree (rules R1..R5). */
    private Reduction reduceToTree() {
        int[][][] inc = incidence();
        Reduction red = new Reduction();
        red.reason = "";
        int nP = places.size();
        int nT = transitions.size();
        for (int p = 0; p < nP; p++) {
            for (int t = 0; t < nT; t++) {
                if (inc[0][p][t] > 1 || inc[1][p][t] > 1) {
                    red.ok = false;
                    red.reason = "an arc has weight greater than one";
                    return red;
                }
            }
        }
        boolean[][] pre = new boolean[nP][nT];
        boolean[][] post = new boolean[nP][nT];
        for (int p = 0; p < nP; p++) {
            for (int t = 0; t < nT; t++) {
                pre[p][t] = inc[0][p][t] > 0;
                post[p][t] = inc[1][p][t] > 0;
            }
        }
        boolean[] aliveP = new boolean[nP];
        Arrays.fill(aliveP, true);
        boolean[] aliveT = new boolean[nT];
        Arrays.fill(aliveT, true);
        int src = sourcePlace.getIndex();
        int snk = sinkPlace.getIndex();
        TreeNode[] ptree = new TreeNode[nP];
        for (int p = 0; p < nP; p++) {
            ptree[p] = TreeNode.eps();
        }
        TreeNode[] ttree = new TreeNode[nT];
        boolean[] headImm = new boolean[nT];
        double[] headW = new double[nT];
        int[] headPrio = new int[nT];
        for (int t = 0; t < nT; t++) {
            WFNTransition tr = transitions.get(t);
            if (tr.isImmediate()) {
                ttree[t] = TreeNode.eps();
                headImm[t] = true;
            } else {
                ttree[t] = TreeNode.task(t);
            }
            headW[t] = tr.getWeight();
            headPrio[t] = tr.getPriority();
        }
        boolean changed = true;
        while (changed) {
            changed = false;
            // R1: fold transition t between p1 and p2 into place p1
            for (int t : alive(aliveT)) {
                int[] ins = col(pre, t);
                int[] outs = col(post, t);
                if (ins.length == 1 && outs.length == 1 && ins[0] != outs[0]) {
                    int p1 = ins[0];
                    int p2 = outs[0];
                    if (isOnly(row(pre, p1), t) && isOnly(row(post, p2), t)) {
                        ptree[p1] = TreeNode.seq(Arrays.asList(ptree[p1], ttree[t], ptree[p2]));
                        pre[p1] = pre[p2].clone();
                        Arrays.fill(pre[p2], false);
                        Arrays.fill(post[p2], false);
                        clearCol(pre, t);
                        clearCol(post, t);
                        aliveT[t] = false;
                        aliveP[p2] = false;
                        if (p2 == snk) {
                            snk = p1;
                        }
                        changed = true;
                    }
                }
            }
            // R2: fold place p between t1 and t2 into transition t1
            for (int p : alive(aliveP)) {
                if (p == src || p == snk) {
                    continue;
                }
                int[] prod = row(post, p);
                int[] cons = row(pre, p);
                if (prod.length == 1 && cons.length == 1 && prod[0] != cons[0]) {
                    int t1 = prod[0];
                    int t2 = cons[0];
                    if (isOnly(col(post, t1), p) && isOnly(col(pre, t2), p)) {
                        ttree[t1] = TreeNode.seq(Arrays.asList(ttree[t1], ptree[p], ttree[t2]));
                        for (int q = 0; q < nP; q++) {
                            post[q][t1] = post[q][t2];
                        }
                        clearCol(pre, t2);
                        clearCol(post, t2);
                        Arrays.fill(pre[p], false);
                        Arrays.fill(post[p], false);
                        aliveT[t2] = false;
                        aliveP[p] = false;
                        changed = true;
                    }
                }
            }
            // R3: AND block, parallel places with the same single producer and consumer
            int[] ap = alive(aliveP);
            for (int a : ap) {
                if (!aliveP[a] || a == src || a == snk) {
                    continue;
                }
                int[] pa = row(post, a);
                int[] ca = row(pre, a);
                if (pa.length != 1 || ca.length != 1) {
                    continue;
                }
                for (int b : ap) {
                    if (b <= a || !aliveP[b] || b == src || b == snk) {
                        continue;
                    }
                    if (Arrays.equals(row(post, b), pa) && Arrays.equals(row(pre, b), ca)) {
                        ptree[a] = TreeNode.and(Arrays.asList(ptree[a], ptree[b]));
                        Arrays.fill(pre[b], false);
                        Arrays.fill(post[b], false);
                        aliveP[b] = false;
                        changed = true;
                    }
                }
            }
            // R4: XOR block, parallel transitions with the same single input and output
            int[] at = alive(aliveT);
            for (int a : at) {
                if (!aliveT[a]) {
                    continue;
                }
                int[] ia = col(pre, a);
                int[] oa = col(post, a);
                if (ia.length != 1 || oa.length != 1) {
                    continue;
                }
                for (int b : at) {
                    if (b <= a || !aliveT[b]) {
                        continue;
                    }
                    if (Arrays.equals(col(pre, b), ia) && Arrays.equals(col(post, b), oa)) {
                        int[] comp = row(pre, ia[0]);
                        String why = choiceResolvable(comp, headImm, headPrio, places.get(ia[0]).getName());
                        if (why != null) {
                            red.reason = why;
                            continue;
                        }
                        double wa = headW[a];
                        double wb = headW[b];
                        ttree[a] = TreeNode.xor(Arrays.asList(ttree[a], ttree[b]), new double[]{wa / (wa + wb), wb / (wa + wb)});
                        headW[a] = wa + wb;
                        clearCol(pre, b);
                        clearCol(post, b);
                        aliveT[b] = false;
                        changed = true;
                    }
                }
            }
            // R5: loop, a transition whose only input and only output is p
            for (int t : alive(aliveT)) {
                int[] ins = col(pre, t);
                int[] outs = col(post, t);
                if (ins.length == 1 && Arrays.equals(ins, outs)) {
                    int p = ins[0];
                    int[] comp = row(pre, p);
                    if (comp.length < 2) {
                        continue;
                    }
                    String why = choiceResolvable(comp, headImm, headPrio, places.get(p).getName());
                    if (why != null) {
                        red.reason = why;
                        continue;
                    }
                    double wsum = 0;
                    for (int c : comp) {
                        wsum += headW[c];
                    }
                    double q = headW[t] / wsum;
                    ptree[p] = TreeNode.loop(ptree[p], ttree[t], q);
                    clearCol(pre, t);
                    clearCol(post, t);
                    aliveT[t] = false;
                    changed = true;
                }
            }
        }
        int[] leftT = alive(aliveT);
        int[] leftP = alive(aliveP);
        red.ok = leftT.length == 0 && leftP.length == 1;
        if (red.ok) {
            red.tree = ptree[leftP[0]];
        } else if (red.reason.isEmpty()) {
            List<Integer> left = new ArrayList<Integer>();
            for (int t : leftT) {
                left.add(t);
            }
            red.reason = String.format("the reduction to series, AND, XOR and loop blocks stops with transitions %s left, "
                    + "so the net is not block-structured", nameList(transitions, left));
        }
        return red;
    }

    /** Emit NODE as a self-contained fragment, return its head and tail activities. */
    private WorkflowActivity[] wfBranch(TreeNode node, WfState st) {
        WorkflowActivity h;
        WorkflowActivity tl;
        if (node.type.equals("task")) {
            h = wfTask(node.t, st);
            tl = h;
        } else if (node.type.equals("seq")) {
            List<TreeNode> kids = new ArrayList<TreeNode>(node.kids);
            if (kids.get(0).type.equals("task")) {
                h = wfTask(kids.get(0).t, st);
                kids.remove(0);
            } else {
                h = wfAux(st);
            }
            if (!kids.isEmpty() && kids.get(kids.size() - 1).type.equals("task")) {
                tl = wfTask(kids.get(kids.size() - 1).t, st);
                kids.remove(kids.size() - 1);
            } else if (kids.isEmpty()) {
                tl = h;
            } else {
                tl = wfAux(st);
            }
            if (!h.getName().equals(tl.getName())) {
                wfEmit(TreeNode.seq(kids), h, tl, st);
            }
        } else if (node.type.equals("eps")) {
            h = wfAux(st);
            tl = h;
        } else {
            h = wfAux(st);
            tl = wfAux(st);
            wfEmit(node, h, tl, st);
        }
        return new WorkflowActivity[]{h, tl};
    }

    /** Emit precedences leading from activity PRE through NODE to activity POST. */
    private void wfEmit(TreeNode node, WorkflowActivity pre, WorkflowActivity post, WfState st) {
        if (node.type.equals("eps")) {
            st.wf.addPrecedence(Workflow.Serial(pre, post));
        } else if (node.type.equals("task")) {
            WorkflowActivity a = wfTask(node.t, st);
            st.wf.addPrecedence(Workflow.Serial(pre, a, post));
        } else if (node.type.equals("seq")) {
            List<TreeNode> kids = node.kids;
            WorkflowActivity cur = pre;
            int i = 0;
            while (i < kids.size()) {
                TreeNode k = kids.get(i);
                if (k.type.equals("task")) {
                    WorkflowActivity a = wfTask(k.t, st);
                    st.wf.addPrecedence(Workflow.Serial(cur, a));
                    cur = a;
                    i++;
                } else {
                    WorkflowActivity nxt;
                    int step;
                    if (i < kids.size() - 1 && kids.get(i + 1).type.equals("task")) {
                        nxt = wfTask(kids.get(i + 1).t, st);
                        step = 2;
                    } else if (i == kids.size() - 1) {
                        nxt = post;
                        step = 1;
                    } else {
                        nxt = wfAux(st);
                        step = 1;
                    }
                    wfEmit(k, cur, nxt, st);
                    cur = nxt;
                    i += step;
                }
            }
            if (!cur.getName().equals(post.getName())) {
                st.wf.addPrecedence(Workflow.Serial(cur, post));
            }
        } else if (node.type.equals("and") || node.type.equals("xor")) {
            List<WorkflowActivity> heads = new ArrayList<WorkflowActivity>();
            List<WorkflowActivity> tails = new ArrayList<WorkflowActivity>();
            for (TreeNode kid : node.kids) {
                WorkflowActivity[] ht = wfBranch(kid, st);
                heads.add(ht[0]);
                tails.add(ht[1]);
            }
            if (node.type.equals("and")) {
                st.wf.addPrecedence(Workflow.AndFork(pre, heads));
                st.wf.addPrecedence(Workflow.AndJoin(tails, post));
            } else {
                st.wf.addPrecedence(Workflow.OrFork(pre, heads, node.probs));
                st.wf.addPrecedence(Workflow.OrJoin(tails, post));
            }
        } else if (node.type.equals("loop")) {
            if (!node.kids.get(1).type.equals("eps")) {
                throw fail(ErrorId.unsupported("Structure"),
                        "toWorkflow cannot express a loop with work on its return path: Workflow.Loop repeats a "
                                + "single body a geometric number of times. getCycleTime and toNetwork handle this net.");
            }
            WorkflowActivity h = wfBranch(node.kids.get(0), st)[0];
            List<WorkflowActivity> body = new ArrayList<WorkflowActivity>();
            body.add(h);
            body.add(post);
            st.wf.addPrecedence(Workflow.Loop(pre, body, 1.0 / (1.0 - node.q)));
        }
    }

    private WorkflowActivity wfTask(int t, WfState st) {
        WFNTransition tr = transitions.get(t);
        WorkflowActivity act = st.wf.getActivity(tr.getName());
        if (act == null) {
            act = st.wf.addActivity(tr.getName(), tr.getDistribution());
            tr.setWorkflowActivity(act);
        }
        return act;
    }

    private static WorkflowActivity wfAux(WfState st) {
        st.naux++;
        return st.wf.addActivity(String.format("%saux_%d", RESERVED_PREFIX, st.naux), Immediate.getInstance());
    }

    /** Fork-join queueing network of a block-structured net. */
    private Network compileToForkJoin() {
        Reduction red = reduceToTree();
        if (!red.ok) {
            throw fail(ErrorId.unsupported("Structure"), String.format(
                    "toNetwork('forkjoin') requires a block-structured WF-net: %s. Use toNetwork('spn').", red.reason));
        }
        boolean closed = closedCases > 0;
        Network network = new Network(String.format("%s_forkjoin", getName()));
        // tasks on a resource shared with another task need their own class
        int nT = transitions.size();
        int nR = resources.size();
        int[] useCount = new int[nR];
        for (int t = 0; t < nT; t++) {
            int r = resourceIndex(transitions.get(t));
            if (r >= 0) {
                useCount[r]++;
            }
        }
        FjState fj = new FjState(nT, nR);
        // vertex 0 is the endpoint (restart or source), vertex 1 the sink when open
        if (closed) {
            fj.vertex("endpoint", new Delay(network, RESERVED_PREFIX + "restart"), -1);
        } else {
            fj.vertex("endpoint", new Source(network, RESERVED_PREFIX + "source"), -1);
            fj.vertex("sink", new Sink(network, RESERVED_PREFIX + "sink"), -1);
        }
        int vin = fj.vertex("virt", null, -1);
        int vout = fj.vertex("virt", null, -1);
        fj.edge(0, vin, 1, 0);
        fj.edge(vout, closed ? 0 : 1, 1, 0);
        fjEmit(red.tree, vin, vout, fj, network);
        List<double[]> dist = fjResolve(fj, network);
        // classes
        JobClass caseClass;
        if (closed) {
            caseClass = new ClosedClass(network, "Case", closedCases, (Delay) fj.g.get(0).node, 0);
        } else {
            caseClass = new OpenClass(network, "Case", 0);
        }
        List<JobClass> classes = new ArrayList<JobClass>();
        classes.add(caseClass);
        int[] clsOf = new int[nT];
        for (int t = 0; t < nT; t++) {
            int r = resourceIndex(transitions.get(t));
            if (r >= 0 && useCount[r] > 1) {
                String cname = "Case_" + transitions.get(t).getName();
                if (closed) {
                    classes.add(new ClosedClass(network, cname, 0, (Delay) fj.g.get(0).node, 0));
                } else {
                    classes.add(new OpenClass(network, cname, 0));
                }
                clsOf[t] = classes.size() - 1;
            } else {
                clsOf[t] = 0;
            }
        }
        int[] vcls = new int[fj.g.size()];
        for (int v = 0; v < fj.g.size(); v++) {
            vcls[v] = fj.g.get(v).cls >= 0 ? clsOf[fj.g.get(v).cls] : 0;
        }
        // service
        if (closed) {
            ((Delay) fj.g.get(0).node).setService(caseClass, Immediate.getInstance());
        } else {
            ((Source) fj.g.get(0).node).setArrival(caseClass, arrivalProcess);
        }
        List<TaskRec> tasks = new ArrayList<TaskRec>();
        for (int t = 0; t < nT; t++) {
            if (fj.taskVertex[t] >= 0) {
                WFNTransition tr = transitions.get(t);
                Queue nd = (Queue) fj.g.get(fj.taskVertex[t]).node;
                nd.setService(classes.get(clsOf[t]), tr.getDistribution());
                tasks.add(new TaskRec(tr.getName(), nd, clsOf[t]));
            }
        }
        // routing
        RoutingMatrix P = network.initRoutingMatrix();
        for (double[] e : dist) {
            int u = (int) e[0];
            int v = (int) e[1];
            JobClass r = classes.get(vcls[u]);
            JobClass s = fj.g.get(v).kind.equals("sink") ? r : classes.get(vcls[v]);
            Node nu = fj.g.get(u).node;
            Node nv = fj.g.get(v).node;
            P.set(r, s, nu, nv, P.get(r, s, nu, nv) + e[2]);
        }
        network.link(P);
        List<ResRec> res = new ArrayList<ResRec>();
        for (int r = 0; r < nR; r++) {
            if (fj.resNode[r] != null) {
                res.add(new ResRec(resources.get(r).getName(), resources.get(r).getServers(), fj.resNode[r]));
            }
        }
        for (int t = 0; t < nT; t++) {
            if (fj.taskNode[t] != null) {
                res.add(new ResRec(transitions.get(t).getName(), transitions.get(t).getServers(), fj.taskNode[t]));
            }
        }
        Compiled c = new Compiled();
        c.network = network;
        c.target = "forkjoin";
        c.k = closedCases;
        if (closed) {
            c.mode = "closed";
            c.lambda = Double.NaN;
            c.restart = fj.g.get(0).node;
        } else {
            c.mode = "open";
            c.lambda = 1.0 / arrivalProcess.getMean();
            c.restart = null;
        }
        c.tasks = tasks;
        c.tree = red.tree;
        c.joins = fj.joins;
        c.taskStation = new Node[nT];
        for (int t = 0; t < nT; t++) {
            if (fj.taskVertex[t] >= 0) {
                c.taskStation[t] = fj.g.get(fj.taskVertex[t]).node;
            }
        }
        c.taskClass = clsOf;
        c.resources = res;
        compiled = c;
        return network;
    }

    /** Add the flow graph of NODE between virtual vertices VIN and VOUT. */
    private void fjEmit(TreeNode node, int vin, int vout, FjState fj, Network network) {
        if (node.type.equals("eps")) {
            fj.edge(vin, vout, 1, 0);
        } else if (node.type.equals("task")) {
            int t = node.t;
            WFNTransition tr = transitions.get(t);
            int r = resourceIndex(tr);
            Queue nd;
            if (r >= 0) {
                if (fj.resNode[r] == null) {
                    WFNResource res = resources.get(r);
                    fj.resNode[r] = new Queue(network, res.getName(), res.getScheduling());
                    fj.resNode[r].setNumberOfServers(res.getServers());
                }
                nd = fj.resNode[r];
            } else if (tr.hasFiniteServers()) {
                nd = new Queue(network, tr.getName(), SchedStrategy.FCFS);
                nd.setNumberOfServers(tr.getServers());
                fj.taskNode[t] = nd;
            } else {
                nd = new Delay(network, tr.getName());
            }
            int v = fj.vertex("station", nd, t);
            fj.taskVertex[t] = v;
            fj.edge(vin, v, 1, 0);
            fj.edge(v, vout, 1, 0);
        } else if (node.type.equals("seq")) {
            int cur = vin;
            for (int j = 0; j < node.kids.size(); j++) {
                int nxt = (j == node.kids.size() - 1) ? vout : fj.vertex("virt", null, -1);
                fjEmit(node.kids.get(j), cur, nxt, fj, network);
                cur = nxt;
            }
        } else if (node.type.equals("xor")) {
            for (int j = 0; j < node.kids.size(); j++) {
                int b = fj.vertex("virt", null, -1);
                fj.edge(vin, b, node.probs[j], 0);
                fjEmit(node.kids.get(j), b, vout, fj, network);
            }
        } else if (node.type.equals("loop")) {
            int v1 = fj.vertex("virt", null, -1);
            int v2 = fj.vertex("virt", null, -1);
            int v3 = fj.vertex("virt", null, -1);
            fj.edge(vin, v1, 1, 0);
            fjEmit(node.kids.get(0), v1, v2, fj, network);
            fj.edge(v2, v3, node.q, 0);
            fjEmit(node.kids.get(1), v3, v1, fj, network);
            fj.edge(v2, vout, 1 - node.q, 0);
        } else if (node.type.equals("and")) {
            fj.nfork++;
            Fork fk = new Fork(network, String.format("%sfork%d", RESERVED_PREFIX, fj.nfork));
            Join jn = new Join(network, String.format("%sjoin%d", RESERVED_PREFIX, fj.nfork), fk);
            fj.joins.add(jn);
            int vf = fj.vertex("fork", fk, -1);
            int vj = fj.vertex("join", jn, -1);
            fj.edge(vin, vf, 1, 0);
            for (TreeNode kid : node.kids) {
                int b = fj.vertex("virt", null, -1);
                int bo = fj.vertex("virt", null, -1);
                fj.edge(vf, b, 1, 1);
                fjEmit(kid, b, bo, fj, network);
                fj.edge(bo, vj, 1, 0);
            }
            fj.edge(vj, vout, 1, 0);
        }
    }

    /**
     * Eliminate virtual vertices; route a fork branch through a Router when it
     * is not deterministic. Rows are {from, to, probability} between physical vertices.
     */
    private static List<double[]> fjResolve(FjState fj, Network network) {
        int nv = fj.g.size();
        boolean[] isVirt = new boolean[nv];
        List<Integer> iv = new ArrayList<Integer>();
        List<Integer> ip = new ArrayList<Integer>();
        int[] vpos = new int[nv];
        int[] ppos = new int[nv];
        for (int v = 0; v < nv; v++) {
            isVirt[v] = fj.g.get(v).kind.equals("virt");
            if (isVirt[v]) {
                vpos[v] = iv.size();
                iv.add(v);
            } else {
                ppos[v] = ip.size();
                ip.add(v);
            }
        }
        int nvv = iv.size();
        int npp = ip.size();
        Matrix Iv = new Matrix(nvv, nvv);
        Matrix Pvp = new Matrix(nvv, npp);
        for (int i = 0; i < nvv; i++) {
            Iv.set(i, i, 1.0);
        }
        for (double[] e : fj.E) {
            int u = (int) e[0];
            int v = (int) e[1];
            if (!isVirt[u]) {
                continue;
            }
            if (isVirt[v]) {
                Iv.set(vpos[u], vpos[v], Iv.get(vpos[u], vpos[v]) - e[2]);
            } else {
                Pvp.set(vpos[u], ppos[v], Pvp.get(vpos[u], ppos[v]) + e[2]);
            }
        }
        double cond;
        Matrix IvInv = null;
        try {
            IvInv = Iv.inv();
            cond = Iv.norm1() * IvInv.norm1();
        } catch (RuntimeException ex) {
            cond = Double.POSITIVE_INFINITY;
        }
        if (!(cond <= 1.0 / GlobalConstants.FineTol)) {
            throw fail(ErrorId.unsupported("Structure"),
                    "The net has a loop of zero-time choices that repeats with probability one, so a case never leaves it.");
        }
        Matrix res = IvInv.mult(Pvp);
        List<double[]> dist = new ArrayList<double[]>();
        int nrouter = 0;
        for (int u : ip) {
            if (fj.g.get(u).kind.equals("sink")) {
                continue;
            }
            List<double[]> outs = new ArrayList<double[]>();
            for (double[] e : fj.E) {
                if ((int) e[0] == u) {
                    outs.add(e);
                }
            }
            if (fj.g.get(u).kind.equals("fork")) {
                for (double[] e : outs) {
                    int b = (int) e[1];
                    List<Integer> tgt = new ArrayList<Integer>();
                    for (int j = 0; j < npp; j++) {
                        if (res.get(vpos[b], j) > GlobalConstants.FineTol) {
                            tgt.add(j);
                        }
                    }
                    if (tgt.size() == 1 && Math.abs(res.get(vpos[b], tgt.get(0)) - 1) < GlobalConstants.FineTol) {
                        dist.add(new double[]{u, ip.get(tgt.get(0)), 1});
                    } else {
                        nrouter++;
                        Router rt = new Router(network, String.format("%srouter%d", RESERVED_PREFIX, nrouter));
                        int r = fj.vertex("router", rt, -1);
                        dist.add(new double[]{u, r, 1});
                        for (int j : tgt) {
                            dist.add(new double[]{r, ip.get(j), res.get(vpos[b], j)});
                        }
                    }
                }
            } else {
                double[] d = new double[npp];
                for (double[] e : outs) {
                    int v = (int) e[1];
                    if (isVirt[v]) {
                        for (int j = 0; j < npp; j++) {
                            d[j] += e[2] * res.get(vpos[v], j);
                        }
                    } else {
                        d[ppos[v]] += e[2];
                    }
                }
                for (int j = 0; j < npp; j++) {
                    if (d[j] > GlobalConstants.FineTol) {
                        dist.add(new double[]{u, ip.get(j), d[j]});
                    }
                }
            }
        }
        return dist;
    }

    /**
     * Mean case time through NODE from the per-visit response times of a
     * fork-join network. An AND block takes the mean of its branch times plus
     * the response time of its join: a join reports the synchronisation wait
     * averaged over the sibling tasks, one per branch, and every sibling leaves
     * the block when the last one arrives. Joins are visited in the preorder
     * fjEmit created them in.
     */
    private static double fjTreeTime(TreeNode node, Compiled c, Matrix R, Network net, int[] jidx) {
        if (node.type.equals("eps")) {
            return 0;
        } else if (node.type.equals("task")) {
            return R.get(net.getStationIndex(c.taskStation[node.t]), c.taskClass[node.t]);
        } else if (node.type.equals("seq")) {
            double x = 0;
            for (TreeNode kid : node.kids) {
                x += fjTreeTime(kid, c, R, net, jidx);
            }
            return x;
        } else if (node.type.equals("xor")) {
            double x = 0;
            for (int j = 0; j < node.kids.size(); j++) {
                x += node.probs[j] * fjTreeTime(node.kids.get(j), c, R, net, jidx);
            }
            return x;
        } else if (node.type.equals("loop")) {
            double d = fjTreeTime(node.kids.get(0), c, R, net, jidx);
            double r = fjTreeTime(node.kids.get(1), c, R, net, jidx);
            return (d + node.q * r) / (1 - node.q);
        } else {
            jidx[0]++;
            Join jn = c.joins.get(jidx[0]);
            double y = 0;
            for (TreeNode kid : node.kids) {
                y += fjTreeTime(kid, c, R, net, jidx);
            }
            // fjEmit routes every task into a join in the case class
            return y / node.kids.size() + R.get(net.getStationIndex(jn), 0);
        }
    }

    private int resourceIndex(WFNTransition tr) {
        if (tr.getResource() == null) {
            return -1;
        }
        for (int j = 0; j < resources.size(); j++) {
            if (resources.get(j) == tr.getResource()) {
                return j;
            }
        }
        return -1;
    }

    /**
     * Stochastic Petri net with a case-counter place.
     *
     * <p>Arrivals (open) or the k recirculating cases (closed) wait in
     * wfn_arrivals; the immediate wfn_start moves one into the source and adds
     * a token to wfn_cases, and the immediate wfn_end takes the token in the
     * sink together with one of wfn_cases. The mean of wfn_cases is therefore
     * the mean number of cases in the system.</p>
     */
    private Network compileToSPN() {
        boolean closed = closedCases > 0;
        int[][][] inc = incidence();
        int[][] pre = inc[0];
        int[][] post = inc[1];
        int nP = places.size();
        int nT = transitions.size();
        for (int t = 0; t < nT; t++) {
            WFNTransition tr = transitions.get(t);
            if (tr.getResource() == null) {
                continue;
            }
            for (int p = 0; p < nP; p++) {
                if (pre[p][t] == 0) {
                    continue;
                }
                List<Integer> rivals = new ArrayList<Integer>();
                for (int t2 = 0; t2 < nT; t2++) {
                    if (t2 != t && pre[p][t2] > 0) {
                        rivals.add(t2);
                    }
                }
                if (!rivals.isEmpty()) {
                    throw fail(ErrorId.unsupported("Structure"), String.format(
                            "Task \"%s\" holds resource \"%s\" and competes for place \"%s\" with %s; in the SPN the "
                                    + "resource is acquired by an immediate transition, which would always win that race.",
                            tr.getName(), tr.getResource().getName(), places.get(p).getName(), nameList(transitions, rivals)));
                }
            }
        }
        String pfx = RESERVED_PREFIX;
        Network network = new Network(String.format("%s_spn", getName()));
        Source source = null;
        Sink sink = null;
        if (!closed) {
            source = new Source(network, pfx + "source");
            sink = new Sink(network, pfx + "sink");
        }
        Place[] pl = new Place[nP];
        for (int p = 0; p < nP; p++) {
            pl[p] = new Place(network, places.get(p).getName());
        }
        Place pArr = new Place(network, pfx + "arrivals");
        Place pCnt = new Place(network, pfx + "cases");
        int nR = resources.size();
        Place[] pRes = new Place[nR];
        for (int r = 0; r < nR; r++) {
            pRes[r] = new Place(network, pfx + "res_" + resources.get(r).getName());
        }
        Transition[] trs = new Transition[nT];
        Transition[] acq = new Transition[nT];
        Place[] pBusy = new Place[nT];
        for (int t = 0; t < nT; t++) {
            trs[t] = new Transition(network, transitions.get(t).getName());
            if (transitions.get(t).getResource() != null) {
                acq[t] = new Transition(network, pfx + "acq_" + transitions.get(t).getName());
                pBusy[t] = new Place(network, pfx + "busy_" + transitions.get(t).getName());
            }
        }
        Transition tStart = new Transition(network, pfx + "start");
        Transition tEnd = new Transition(network, pfx + "end");
        JobClass jc;
        if (closed) {
            // resource tokens are tokens of the same uncoloured class, so they count in the population
            int nRes = 0;
            for (WFNResource r : resources) {
                nRes += r.getServers();
            }
            jc = new ClosedClass(network, "Case", closedCases + nRes, pArr, 0);
        } else {
            jc = new OpenClass(network, "Case", 0);
            source.setArrival(jc, arrivalProcess);
        }
        RoutingMatrix R = network.initRoutingMatrix();
        Place srcPl = pl[sourcePlace.getIndex()];
        Place snkPl = pl[sinkPlace.getIndex()];
        // start and end
        Mode m = tStart.addMode("start");
        tStart.setTimingStrategy(m, TimingStrategy.IMMEDIATE);
        tStart.setEnablingConditions(m, jc, pArr, 1);
        tStart.setFiringOutcome(m, jc, srcPl, 1);
        tStart.setFiringOutcome(m, jc, pCnt, 1);
        R.set(jc, jc, pArr, tStart, 1);
        R.set(jc, jc, tStart, srcPl, 1);
        R.set(jc, jc, tStart, pCnt, 1);
        m = tEnd.addMode("end");
        tEnd.setTimingStrategy(m, TimingStrategy.IMMEDIATE);
        tEnd.setEnablingConditions(m, jc, snkPl, 1);
        tEnd.setEnablingConditions(m, jc, pCnt, 1);
        R.set(jc, jc, snkPl, tEnd, 1);
        R.set(jc, jc, pCnt, tEnd, 1);
        if (closed) {
            tEnd.setFiringOutcome(m, jc, pArr, 1);
            R.set(jc, jc, tEnd, pArr, 1);
        } else {
            tEnd.setFiringOutcome(m, jc, sink, 1);
            R.set(jc, jc, tEnd, sink, 1);
            R.set(jc, jc, source, pArr, 1);
        }
        List<BusyRec> busy = new ArrayList<BusyRec>();
        List<ResRec> resInfo = new ArrayList<ResRec>();
        for (int r = 0; r < nR; r++) {
            resInfo.add(new ResRec(resources.get(r).getName(), resources.get(r).getServers(), pRes[r]));
        }
        for (int t = 0; t < nT; t++) {
            WFNTransition w = transitions.get(t);
            int r = resourceIndex(w);
            if (r < 0) {
                m = trs[t].addMode(w.getName());
                setTransitionTiming(trs[t], m, w, w.getServers());
                for (int p = 0; p < nP; p++) {
                    if (pre[p][t] > 0) {
                        trs[t].setEnablingConditions(m, jc, pl[p], pre[p][t]);
                        R.set(jc, jc, pl[p], trs[t], 1);
                    }
                }
                for (int p = 0; p < nP; p++) {
                    if (post[p][t] > 0) {
                        trs[t].setFiringOutcome(m, jc, pl[p], post[p][t]);
                        R.set(jc, jc, trs[t], pl[p], 1);
                    }
                }
            } else {
                Mode ma = acq[t].addMode("acq_" + w.getName());
                acq[t].setTimingStrategy(ma, TimingStrategy.IMMEDIATE);
                acq[t].setFiringWeights(ma, w.getWeight());
                acq[t].setFiringPriorities(ma, w.getPriority());
                for (int p = 0; p < nP; p++) {
                    if (pre[p][t] > 0) {
                        acq[t].setEnablingConditions(ma, jc, pl[p], pre[p][t]);
                        R.set(jc, jc, pl[p], acq[t], 1);
                    }
                }
                acq[t].setEnablingConditions(ma, jc, pRes[r], 1);
                R.set(jc, jc, pRes[r], acq[t], 1);
                acq[t].setFiringOutcome(ma, jc, pBusy[t], 1);
                R.set(jc, jc, acq[t], pBusy[t], 1);
                m = trs[t].addMode(w.getName());
                setTransitionTiming(trs[t], m, w, WFNTransition.INFINITE_SERVERS);
                trs[t].setEnablingConditions(m, jc, pBusy[t], 1);
                R.set(jc, jc, pBusy[t], trs[t], 1);
                for (int p = 0; p < nP; p++) {
                    if (post[p][t] > 0) {
                        trs[t].setFiringOutcome(m, jc, pl[p], post[p][t]);
                        R.set(jc, jc, trs[t], pl[p], 1);
                    }
                }
                trs[t].setFiringOutcome(m, jc, pRes[r], 1);
                R.set(jc, jc, trs[t], pRes[r], 1);
                busy.add(new BusyRec(w.getName(), pBusy[t]));
                resInfo.get(r).busy.add(busy.size() - 1);
            }
        }
        network.link(R);
        for (int p = 0; p < nP; p++) {
            pl[p].setState(0);
        }
        pCnt.setState(0);
        for (int t = 0; t < nT; t++) {
            if (pBusy[t] != null) {
                pBusy[t].setState(0);
            }
        }
        for (int r = 0; r < nR; r++) {
            pRes[r].setState(resources.get(r).getServers());
        }
        pArr.setState(closed ? closedCases : 0);
        Compiled c = new Compiled();
        c.network = network;
        c.target = "spn";
        c.k = closedCases;
        if (closed) {
            c.mode = "closed";
            c.lambda = Double.NaN;
        } else {
            c.mode = "open";
            c.lambda = 1.0 / arrivalProcess.getMean();
        }
        c.counter = pCnt;
        c.places = pl;
        c.busy = busy;
        c.resources = new ArrayList<ResRec>();
        for (ResRec rr : resInfo) {
            if (rr.servers > 0 && !rr.busy.isEmpty()) {
                c.resources.add(rr);
            }
        }
        compiled = c;
        return network;
    }

    /** The net itself as a closed LINE Petri net, k tokens in the source. */
    private Network buildPlainNetwork(int k) {
        int[][][] inc = incidence();
        int nP = places.size();
        int nT = transitions.size();
        Network model = new Network(getName());
        Place[] pl = new Place[nP];
        for (int p = 0; p < nP; p++) {
            pl[p] = new Place(model, places.get(p).getName());
        }
        Transition[] tr = new Transition[nT];
        for (int t = 0; t < nT; t++) {
            tr[t] = new Transition(model, transitions.get(t).getName());
        }
        JobClass jc = new ClosedClass(model, "Case", k, pl[sourcePlace.getIndex()], 0);
        RoutingMatrix R = model.initRoutingMatrix();
        for (int t = 0; t < nT; t++) {
            WFNTransition w = transitions.get(t);
            Mode m = tr[t].addMode(w.getName());
            setTransitionTiming(tr[t], m, w, w.getServers());
            for (int p = 0; p < nP; p++) {
                if (inc[0][p][t] > 0) {
                    tr[t].setEnablingConditions(m, jc, pl[p], inc[0][p][t]);
                    R.set(jc, jc, pl[p], tr[t], 1);
                }
            }
            for (int p = 0; p < nP; p++) {
                if (inc[1][p][t] > 0) {
                    tr[t].setFiringOutcome(m, jc, pl[p], inc[1][p][t]);
                    R.set(jc, jc, tr[t], pl[p], 1);
                }
            }
        }
        model.link(R);
        for (int p = 0; p < nP; p++) {
            pl[p].setState(p == sourcePlace.getIndex() ? k : 0);
        }
        return model;
    }

    private static void setTransitionTiming(Transition lineT, Mode m, WFNTransition w, int servers) {
        if (w.isImmediate()) {
            lineT.setTimingStrategy(m, TimingStrategy.IMMEDIATE);
            lineT.setFiringWeights(m, w.getWeight());
            lineT.setFiringPriorities(m, w.getPriority());
        } else {
            lineT.setTimingStrategy(m, TimingStrategy.TIMED);
            lineT.setDistribution(m, w.getDistribution());
            lineT.setNumberOfServers(m, servers);
            lineT.setFiringPriorities(m, w.getPriority());
        }
    }

    // ------------------------------------------------------------------
    // static helpers
    // ------------------------------------------------------------------

    private static String nameList(List<? extends WFNNode> objs, List<Integer> idx) {
        List<String> names = new ArrayList<String>();
        for (int j : idx) {
            names.add("\"" + objs.get(j).getName() + "\"");
        }
        String str = join(names, ", ");
        return str.isEmpty() ? "none" : str;
    }

    private static String join(List<String> parts, String sep) {
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < parts.size(); i++) {
            if (i > 0) {
                sb.append(sep);
            }
            sb.append(parts.get(i));
        }
        return sb.toString();
    }

    private static boolean[] bfs(boolean[][] A, int[] starts) {
        int n = A.length;
        boolean[] visited = new boolean[n];
        ArrayDeque<Integer> queue = new ArrayDeque<Integer>();
        for (int s : starts) {
            visited[s] = true;
            queue.add(s);
        }
        while (!queue.isEmpty()) {
            int cur = queue.poll();
            for (int j = 0; j < n; j++) {
                if (A[cur][j] && !visited[j]) {
                    visited[j] = true;
                    queue.add(j);
                }
            }
        }
        return visited;
    }

    private static int[][] diff(int[][] a, int[][] b) {
        int[][] c = new int[a.length][];
        for (int i = 0; i < a.length; i++) {
            c[i] = new int[a[i].length];
            for (int j = 0; j < a[i].length; j++) {
                c[i][j] = a[i][j] - b[i][j];
            }
        }
        return c;
    }

    private static int[] enablingDegree(int[][] pre, int[] m) {
        int nT = pre.length == 0 ? 0 : pre[0].length;
        int[] deg = new int[nT];
        for (int t = 0; t < nT; t++) {
            int d = Integer.MAX_VALUE;
            for (int p = 0; p < pre.length; p++) {
                if (pre[p][t] > 0) {
                    d = Math.min(d, m[p] / pre[p][t]);
                }
            }
            deg[t] = d == Integer.MAX_VALUE ? 0 : d;
        }
        return deg;
    }

    /**
     * Breadth-first reachability graph of a P/T net. E rows are {from, to,
     * transition}. STATUS is "complete", "cap" or "unbounded"; for the latter
     * WITNESS holds the covering marking and the ancestor it strictly covers.
     */
    private static Reach untimedReachability(int[][] pre, int[][] C, int[] m0, double cap) {
        int nP = m0.length;
        int nT = pre.length == 0 ? 0 : pre[0].length;
        Reach rg = new Reach();
        Map<String, Integer> keys = new HashMap<String, Integer>();
        List<Integer> parent = new ArrayList<Integer>();
        rg.M.add(m0.clone());
        parent.add(-1);
        keys.put(Arrays.toString(m0), 0);
        rg.status = "complete";
        for (int head = 0; head < rg.M.size(); head++) {
            int[] m = rg.M.get(head);
            for (int t = 0; t < nT; t++) {
                boolean enabled = true;
                for (int p = 0; p < nP; p++) {
                    if (m[p] < pre[p][t]) {
                        enabled = false;
                        break;
                    }
                }
                if (!enabled) {
                    continue;
                }
                int[] m2 = new int[nP];
                for (int p = 0; p < nP; p++) {
                    m2[p] = m[p] + C[p][t];
                }
                String key = Arrays.toString(m2);
                Integer to = keys.get(key);
                if (to == null) {
                    for (int a = head; a >= 0; a = parent.get(a)) {
                        int[] ma = rg.M.get(a);
                        boolean geq = true;
                        boolean gt = false;
                        for (int p = 0; p < nP; p++) {
                            geq &= m2[p] >= ma[p];
                            gt |= m2[p] > ma[p];
                        }
                        if (geq && gt) {
                            rg.status = "unbounded";
                            rg.witness = new int[][]{m2, ma};
                            return rg;
                        }
                    }
                    if (rg.M.size() >= cap) {
                        rg.status = "cap";
                        return rg;
                    }
                    rg.M.add(m2);
                    parent.add(head);
                    to = rg.M.size() - 1;
                    keys.put(key, to);
                }
                rg.E.add(new int[]{head, to, t});
            }
        }
        return rg;
    }

    /**
     * Marking and phases after transition T fires. Phases of transitions
     * disabled by the firing are dropped (enabling memory), and so is the phase
     * of T itself, which starts a fresh firing if it is still enabled.
     */
    private static int[] afterFiring(int[] m, int[] ph, int[][] C, int t, int[][] pre, int[] ord) {
        int nP = m.length;
        int nT = ph.length;
        int[] m2 = new int[nP];
        for (int p = 0; p < nP; p++) {
            m2[p] = m[p] + C[p][t];
        }
        int[] deg = enablingDegree(pre, m2);
        int[] y = new int[nP + nT];
        System.arraycopy(m2, 0, y, 0, nP);
        for (int j = 0; j < nT; j++) {
            y[nP + j] = (deg[j] == 0 || j == t || ord[j] <= 1) ? 0 : ph[j];
        }
        return y;
    }

    /** {alpha (double[]), S (double[][])} of a phase-type firing law. */
    private static Object[] phRepresentation(Distribution dist, String name) {
        if (dist instanceof Markovian && !(dist instanceof MarkovModulated) && !(dist instanceof ME)
                && !(dist instanceof RAP) && !(dist instanceof MMDP)) {
            Markovian mk = (Markovian) dist;
            Matrix a = mk.getInitProb();
            Matrix S = mk.D(0);
            int n = S.getNumRows();
            double[] alpha = new double[n];
            double asum = 0;
            boolean negative = false;
            for (int i = 0; i < n; i++) {
                alpha[i] = a.get(i);
                asum += alpha[i];
                negative |= alpha[i] < -GlobalConstants.FineTol;
            }
            if (a.getNumElements() != n || Math.abs(asum - 1) > GlobalConstants.CoarseTol || negative) {
                throw fail(ErrorId.unsupported("Distribution"), String.format(
                        "The firing law of transition \"%s\" has a defective or negative initial vector.", name));
            }
            return new Object[]{alpha, toArray(S)};
        }
        throw fail(ErrorId.unsupported("Distribution"), String.format(
                "Transition \"%s\" has a %s firing law; the exact single-case analysis needs a phase-type law (Exp, "
                        + "Erlang, HyperExp, Coxian, Cox2, APH, PH). Compile with toNetwork('spn') and use a simulator "
                        + "(SolverSSA, SolverLDES) for other laws.", name, dist.getClass().getSimpleName()));
    }

    static double phCdf(Matrix alpha, Matrix Q, double t) {
        if (t <= 0) {
            return 1 - alpha.elementSum();
        }
        return 1 - alpha.mult(Q.scale(t).expm()).elementSum();
    }

    static double phQuantile(Matrix alpha, Matrix Q, double q, double mu) {
        if (!(q > 0 && q < 1)) {
            throw fail(ErrorId.input("Argument"), "Percentile levels must lie in (0,1).");
        }
        if (phCdf(alpha, Q, 0) >= q) {
            return 0;
        }
        double hi = mu;
        while (phCdf(alpha, Q, hi) < q) {
            hi = 2 * hi;
        }
        double lo = 0;
        for (int it = 0; it < 200; it++) {
            double mid = (lo + hi) / 2;
            if (phCdf(alpha, Q, mid) < q) {
                lo = mid;
            } else {
                hi = mid;
            }
            if (hi - lo <= 1e-12 * Math.max(1, hi)) {
                break;
            }
        }
        return (lo + hi) / 2;
    }

    /** null if the choice among COMP is resolvable, else the reason it is not */
    private static String choiceResolvable(int[] comp, boolean[] headImm, int[] headPrio, String placeName) {
        boolean ok = true;
        for (int c : comp) {
            ok &= headImm[c] && headPrio[c] == headPrio[comp[0]];
        }
        if (ok) {
            return null;
        }
        return String.format("the choice at place \"%s\" is not resolved by immediate transitions of equal priority, so "
                + "it is a race or a priority choice that the block structure cannot express", placeName);
    }

    private static int[] alive(boolean[] flags) {
        int n = 0;
        for (boolean f : flags) {
            n += f ? 1 : 0;
        }
        int[] idx = new int[n];
        int k = 0;
        for (int i = 0; i < flags.length; i++) {
            if (flags[i]) {
                idx[k++] = i;
            }
        }
        return idx;
    }

    private static int[] col(boolean[][] A, int j) {
        boolean[] c = new boolean[A.length];
        for (int i = 0; i < A.length; i++) {
            c[i] = A[i][j];
        }
        return alive(c);
    }

    private static int[] row(boolean[][] A, int i) {
        return alive(A[i]);
    }

    private static boolean isOnly(int[] idx, int x) {
        return idx.length == 1 && idx[0] == x;
    }

    private static void clearCol(boolean[][] A, int j) {
        for (boolean[] r : A) {
            r[j] = false;
        }
    }

    private static double rowSum(Matrix M, int i) {
        double s = 0;
        for (int j = 0; j < M.getNumCols(); j++) {
            s += M.get(i, j);
        }
        return s;
    }

    private static Matrix toMatrix(double[][] A) {
        int nr = A.length;
        int nc = nr == 0 ? 0 : A[0].length;
        Matrix M = new Matrix(nr, nc);
        for (int i = 0; i < nr; i++) {
            for (int j = 0; j < nc; j++) {
                if (A[i][j] != 0) {
                    M.set(i, j, A[i][j]);
                }
            }
        }
        return M;
    }

    private static double[][] toArray(Matrix M) {
        double[][] A = new double[M.getNumRows()][M.getNumCols()];
        for (int i = 0; i < A.length; i++) {
            for (int j = 0; j < A[i].length; j++) {
                A[i][j] = M.get(i, j);
            }
        }
        return A;
    }

    /** X with A X = B; A is n x n and B is n x c, either possibly empty. */
    private static double[][] solve(double[][] A, double[][] B) {
        int n = A.length;
        int c = n == 0 ? 0 : B[0].length;
        if (n == 0 || c == 0) {
            return new double[n][c];
        }
        Matrix x = new Matrix(0, 0);
        Matrix.solve(toMatrix(A), toMatrix(B), x);
        double[][] X = new double[n][c];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < c; j++) {
                X[i][j] = x.get(i, j);
            }
        }
        return X;
    }

    /** Row vector x with x A = v. */
    private static double[] rowSolve(double[] v, double[][] A) {
        int n = A.length;
        double[][] At = new double[n][n];
        double[][] b = new double[n][1];
        for (int i = 0; i < n; i++) {
            b[i][0] = v[i];
            for (int j = 0; j < n; j++) {
                At[i][j] = A[j][i];
            }
        }
        double[][] x = solve(At, b);
        double[] out = new double[n];
        for (int i = 0; i < n; i++) {
            out[i] = x[i][0];
        }
        return out;
    }

    // ------------------------------------------------------------------
    // internal records
    // ------------------------------------------------------------------

    /** Process-tree node: type in {eps, task, seq, and, xor, loop}. */
    private static final class TreeNode {
        String type;
        int t = -1;
        List<TreeNode> kids = new ArrayList<TreeNode>();
        double[] probs = new double[0];
        double q = 0;

        static TreeNode eps() {
            TreeNode n = new TreeNode();
            n.type = "eps";
            return n;
        }

        static TreeNode task(int t) {
            TreeNode n = new TreeNode();
            n.type = "task";
            n.t = t;
            return n;
        }

        static TreeNode seq(List<TreeNode> parts) {
            return flatten("seq", parts);
        }

        static TreeNode and(List<TreeNode> parts) {
            return flatten("and", parts);
        }

        private static TreeNode flatten(String type, List<TreeNode> parts) {
            List<TreeNode> kids = new ArrayList<TreeNode>();
            for (TreeNode p : parts) {
                if (p.type.equals("eps")) {
                    continue;
                } else if (p.type.equals(type)) {
                    kids.addAll(p.kids);
                } else {
                    kids.add(p);
                }
            }
            if (kids.isEmpty()) {
                return eps();
            } else if (kids.size() == 1) {
                return kids.get(0);
            }
            TreeNode n = new TreeNode();
            n.type = type;
            n.kids = kids;
            return n;
        }

        static TreeNode xor(List<TreeNode> parts, double[] probs) {
            List<TreeNode> kids = new ArrayList<TreeNode>();
            List<Double> pr = new ArrayList<Double>();
            for (int j = 0; j < parts.size(); j++) {
                TreeNode p = parts.get(j);
                if (p.type.equals("xor")) {
                    kids.addAll(p.kids);
                    for (double x : p.probs) {
                        pr.add(probs[j] * x);
                    }
                } else {
                    kids.add(p);
                    pr.add(probs[j]);
                }
            }
            boolean allEps = true;
            for (TreeNode k : kids) {
                allEps &= k.type.equals("eps");
            }
            if (allEps) {
                return eps();
            }
            TreeNode n = new TreeNode();
            n.type = "xor";
            n.kids = kids;
            n.probs = new double[pr.size()];
            for (int j = 0; j < pr.size(); j++) {
                n.probs[j] = pr.get(j);
            }
            return n;
        }

        static TreeNode loop(TreeNode doPart, TreeNode redoPart, double q) {
            TreeNode n = new TreeNode();
            n.type = "loop";
            n.kids.add(doPart);
            n.kids.add(redoPart);
            n.q = q;
            return n;
        }
    }

    private static final class Reduction {
        boolean ok;
        TreeNode tree;
        String reason;
    }

    private static final class Reach {
        List<int[]> M = new ArrayList<int[]>();
        List<int[]> E = new ArrayList<int[]>();
        String status;
        int[][] witness;
    }

    private static final class Chain {
        double[] alpha;
        double[][] Q;
        double[][] Rfire;
        double[][] Gfire;
        double[] firings0;
        int[][] Mtang;
        double[][] zeroTimeAbsorption;
    }

    private static final class WfState {
        final Workflow wf;
        int naux = 0;

        WfState(Workflow wf) {
            this.wf = wf;
        }
    }

    private static final class FjVertex {
        final String kind;
        final Node node;
        final int cls;    // task index whose class the vertex carries, -1 = case class

        FjVertex(String kind, Node node, int cls) {
            this.kind = kind;
            this.node = node;
            this.cls = cls;
        }
    }

    private static final class FjState {
        final List<FjVertex> g = new ArrayList<FjVertex>();
        final List<double[]> E = new ArrayList<double[]>();   // {from, to, probability, isForkEdge}
        int nfork = 0;
        final int[] taskVertex;
        final Queue[] resNode;
        final Queue[] taskNode;
        final List<Join> joins = new ArrayList<Join>();

        FjState(int nT, int nR) {
            taskVertex = new int[nT];
            Arrays.fill(taskVertex, -1);
            resNode = new Queue[nR];
            taskNode = new Queue[nT];
        }

        int vertex(String kind, Node node, int cls) {
            g.add(new FjVertex(kind, node, cls));
            return g.size() - 1;
        }

        void edge(int from, int to, double p, int fork) {
            E.add(new double[]{from, to, p, fork});
        }
    }

    private static final class TaskRec {
        final String name;
        final Node node;
        final int cls;

        TaskRec(String name, Node node, int cls) {
            this.name = name;
            this.node = node;
            this.cls = cls;
        }
    }

    private static final class ResRec {
        final String name;
        final int servers;
        final Node node;
        final List<Integer> busy = new ArrayList<Integer>();

        ResRec(String name, int servers, Node node) {
            this.name = name;
            this.servers = servers;
            this.node = node;
        }
    }

    private static final class BusyRec {
        final String name;
        final Place place;

        BusyRec(String name, Place place) {
            this.name = name;
            this.place = place;
        }
    }

    private static final class Compiled {
        Network network;
        String target;
        int k;
        String mode;
        double lambda;
        Node restart;
        List<TaskRec> tasks = new ArrayList<TaskRec>();
        TreeNode tree;
        List<Join> joins = new ArrayList<Join>();
        Node[] taskStation;
        int[] taskClass;
        List<ResRec> resources = new ArrayList<ResRec>();
        Place counter;
        Place[] places;
        List<BusyRec> busy = new ArrayList<BusyRec>();
    }
}
