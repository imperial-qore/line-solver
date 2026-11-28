package jline.lang.lal;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import java.util.function.ToDoubleFunction;

import jline.lang.Network;
import jline.lang.constant.EventType;
import jline.util.matrix.Matrix;

/**
 * A collection of agents with atomic synchronizations (Python
 * {@code builder.Composition}). Its parts are hand-declared {@link Agent}s and
 * embedded LINE models (a {@code Network}, {@code Environment},
 * {@code LayeredNetwork}, {@code MarkovProcess}, {@code MarkovChain} or
 * {@code Workflow}), mixed freely; an embedded model contributes one agent per
 * node, whose actions are named by {@link #action}. Agent changes are
 * reflected on the next call to {@link #getStruct()}; no derived matrices are
 * cached, and {@link #refresh()} re-reads embedded models after they change.
 */
public class Composition {
    private final List<Agent> agents;
    private final Network network;
    private final List<Sync> syncs = new ArrayList<Sync>();
    private final List<MinSync> minSyncs = new ArrayList<MinSync>();
    private final List<ExtSync> extSyncs = new ArrayList<ExtSync>();
    private final LinkedHashMap<String, EmbeddedPart> embedded = new LinkedHashMap<String, EmbeddedPart>();
    private final Set<String> hidden = new LinkedHashSet<String>();
    private final LinkedHashMap<String, ToDoubleFunction<StateView>> rewards = new LinkedHashMap<String, ToDoubleFunction<StateView>>();

    /** Source CTMC state space of a flattened LINE CTMC, set by test fixtures, else {@code null}. */
    Matrix sourceStateSpace;
    /** Event labels in filter order of a flattened LINE CTMC. */
    List<String> sourceEventOrder;
    /** LINE synchronisation records aligned with the filters, or {@code null} when unverified. */
    List<?> sourceSync;
    /** Whether the composition stands for a CTMC truncated by a cutoff. */
    Boolean sourceTruncated;

    /** Lowering provenance (SolverMAM): {@code agent.action} to node-event label, or {@code null}. */
    Map<String, String> lalLabels;
    /** The composition this one was lowered from, or {@code null}. */
    Composition lalSource;

    /**
     * Composition named {@code LAL}. Agents are optional here; a composition
     * with no part is refused when its model is compiled.
     */
    public Composition(Agent... agents) {
        this("LAL", agents == null ? Collections.<Agent>emptyList() : Arrays.asList(agents));
    }

    public Composition(List<Agent> agents) {
        this("LAL", agents);
    }

    /** Named composition; the name is that of the owned LINE {@link #getNetwork() network}. */
    public Composition(String name, Agent... agents) {
        this(name, agents == null ? Collections.<Agent>emptyList() : Arrays.asList(agents));
    }

    public Composition(String name, List<Agent> agents) {
        List<Agent> list = agents == null ? Collections.<Agent>emptyList() : agents;
        for (Agent a : list) if (a == null) throw new IllegalArgumentException("Composition arguments must be agents");
        Set<String> names = new HashSet<String>();
        for (Agent a : list) names.add(a.getName());
        if (names.size() != list.size()) throw new IllegalArgumentException("Agent names must be unique within a composition");
        this.agents = new ArrayList<Agent>(list);
        this.network = new Network(name);
    }

    /**
     * Composition of mixed parts: {@link Agent}s and LINE model objects, each
     * of the latter embedded as by {@link #add(Object)}. A leading string names
     * the composition.
     */
    public Composition(Object... parts) {
        String name = "LAL";
        int start = 0;
        if (parts != null && parts.length > 0 && parts[0] instanceof String) {
            name = (String) parts[0];
            start = 1;
        }
        List<Agent> list = new ArrayList<Agent>();
        if (parts != null) {
            for (int k = start; k < parts.length; k++) {
                if (parts[k] == null) throw new IllegalArgumentException("Composition arguments must be agents or LINE models");
                if (parts[k] instanceof Agent) list.add((Agent) parts[k]);
            }
        }
        Set<String> names = new HashSet<String>();
        for (Agent a : list) names.add(a.getName());
        if (names.size() != list.size()) throw new IllegalArgumentException("Agent names must be unique within a composition");
        this.agents = list;
        this.network = new Network(name);
        if (parts != null) {
            for (int k = start; k < parts.length; k++) if (!(parts[k] instanceof Agent)) add(parts[k]);
        }
    }

    public List<Agent> getAgents() { return Collections.unmodifiableList(agents); }

    /** The LINE network owned by the composition (named after it). */
    public Network getNetwork() { return network; }

    /** The embedded LINE models, by part name. */
    public Map<String, EmbeddedPart> getEmbedded() { return Collections.unmodifiableMap(embedded); }

    // ---------------------------------------------------------------- embedding

    /** {@link #add(Object, String, Integer)} with no prefix and no cutoff. */
    public Composition add(Object model) {
        return add(model, null, null);
    }

    /**
     * Embed a LINE model; each of its nodes becomes an agent of the composition.
     * {@code model} is a {@code Network}, {@code MarkovProcess},
     * {@code MarkovChain}, {@code Workflow}, {@code Environment} or
     * {@code LayeredNetwork}, a LAL {@link Agent}, or another composition
     * (nested). Node actions are then named by {@link #action}. {@code prefix}
     * names the embedded part (required when two parts would share node names);
     * {@code cutoff} bounds open classes as in SolverCTMC. The model must be
     * Markovian ({@code LINE:unsupported:NonMarkovian} otherwise).
     *
     * @param prefix part name, or {@code null}
     * @param cutoff open-class cutoff, or {@code null}
     */
    public Composition add(Object model, String prefix, Integer cutoff) {
        if (model instanceof Composition) {
            Composition other = (Composition) model;
            if (prefix != null || cutoff != null) {
                throw new IllegalArgumentException("prefix and cutoff apply to embedded LINE models, not to compositions");
            }
            Set<String> names = new HashSet<String>();
            for (Agent a : agents) names.add(a.getName());
            names.addAll(embedded.keySet());
            Set<String> theirs = new HashSet<String>();
            for (Agent a : other.agents) theirs.add(a.getName());
            theirs.addAll(other.embedded.keySet());
            TreeSet<String> both = new TreeSet<String>(names);
            both.retainAll(theirs);
            if (!both.isEmpty()) {
                List<String> quoted = new ArrayList<String>();
                for (String s : both) quoted.add("'" + s + "'");
                throw new IllegalArgumentException("nested composition repeats part names: " + quoted);
            }
            if (!embedded.isEmpty() && !other.embedded.isEmpty() && (anyUnprefixed(embedded) || anyUnprefixed(other.embedded))) {
                throw new IllegalArgumentException("several embedded models need distinct prefix= values");
            }
            agents.addAll(other.agents);
            embedded.putAll(other.embedded);
            syncs.addAll(other.syncs);
            minSyncs.addAll(other.minSyncs);
            extSyncs.addAll(other.extSyncs);
            hidden.addAll(other.hidden);
            rewards.putAll(other.rewards);
            return this;
        }
        if (model instanceof Agent) {
            Agent a = (Agent) model;
            if (prefix != null || cutoff != null) {
                throw new IllegalArgumentException("prefix and cutoff apply to embedded LINE models, not to agents");
            }
            if (hasPart(a.getName())) throw new IllegalArgumentException("Agent names must be unique within a composition");
            agents.add(a);
            return this;
        }
        Object part = LalEmbed.embedPart(model, prefix, cutoff);
        if (part instanceof Agent) {
            Agent a = (Agent) part;
            if (hasPart(a.getName())) {
                throw new IllegalArgumentException("a part named " + a.getName() + " is already in the composition; give a prefix");
            }
            agents.add(a);
            return this;
        }
        EmbeddedPart emb = (EmbeddedPart) part;
        Agent.identifier(emb.getName(), "embedded model name (give prefix= when the model name is not an identifier)");
        if (hasPart(emb.getName())) {
            throw new IllegalArgumentException("a part named " + emb.getName()
                    + " is already in the composition; give a distinct prefix");
        }
        if (!embedded.isEmpty() && emb.getPrefix().isEmpty()) {
            throw new IllegalArgumentException("several embedded models need distinct prefix= values");
        }
        if (!embedded.isEmpty() && anyUnprefixed(embedded)) {
            throw new IllegalArgumentException("several embedded models need distinct prefix= values");
        }
        embedded.put(emb.getName(), emb);
        return this;
    }

    private static boolean anyUnprefixed(Map<String, EmbeddedPart> parts) {
        for (EmbeddedPart p : parts.values()) if (p.getPrefix().isEmpty()) return true;
        return false;
    }

    private boolean hasPart(String name) {
        if (embedded.containsKey(name)) return true;
        for (Agent a : agents) if (a.getName().equals(name)) return true;
        return false;
    }

    /**
     * Make actions internal: they still occur, but leave the action tables.
     * Each action is named as in {@code getAvgAct}: a label string, an
     * {@link ActionRef}, a {@link NodeRef}, or an {@code Object[]} tuple
     * {@code {node, EventType[, jobclass]}}; an open class hides the whole family.
     */
    public Composition hide(Object... actions) {
        for (Object action : actions) {
            Object[] args = action instanceof Object[] ? (Object[]) action : new Object[]{action};
            LalTables.Resolved r = LalTables.resolveLabels(this, null, args);
            hidden.add(r.family ? r.label + "[*]" : r.label);
        }
        return this;
    }

    /**
     * Declare a state reward {@code fn(view)}, read back with the solvers'
     * {@code getAvgReward()}. {@code view.get(agent)} is an agent's local state;
     * {@code view.node(part, node)} is the state row of a node of an embedded model.
     */
    public Composition setReward(String name, ToDoubleFunction<StateView> fn) {
        if (name == null || name.isEmpty()) throw new IllegalArgumentException("a reward needs a nonempty name");
        if (fn == null) throw new IllegalArgumentException("a reward is a callable of the joint-state view");
        rewards.put(name, fn);
        return this;
    }

    /** Re-read every embedded LINE model after it was changed. */
    public Composition refresh() {
        for (EmbeddedPart part : embedded.values()) part.refresh();
        return this;
    }

    /** {@link #action(Object, EventType, Object, String, String)} matching every class. */
    public NodeRef action(Object node, EventType event) {
        return action(node, event, null, null, null);
    }

    /** {@link #action(Object, EventType, Object, String, String)} for one class (object or name). */
    public NodeRef action(Object node, EventType event, Object jobclass) {
        return action(node, event, jobclass, null, null);
    }

    /**
     * Return a reference to a node action of an embedded LINE model.
     *
     * @param node     the LINE node object or its name
     * @param event    the event type ({@code ARV}, {@code DEP}, {@code PHASE}, {@code READ},
     *                 {@code ENABLE}, {@code FIRE}, {@code PRE}, {@code POST}, {@code RENEGE},
     *                 {@code RETRY}, {@code SWITCH}, {@code FAILURE}, {@code REPAIR}, {@code STAGE})
     * @param jobclass a class object or name, or {@code null} to match every class
     * @param mode     a Petri-net mode name for {@code ENABLE}/{@code FIRE}, or {@code null}
     * @param part     the embedded part name, required when several models are embedded
     */
    public NodeRef action(Object node, EventType event, Object jobclass, String mode, String part) {
        if (embedded.isEmpty()) throw new IllegalArgumentException("the composition embeds no LINE model");
        if (part == null) {
            if (embedded.size() > 1) throw new IllegalArgumentException("several embedded models: give part=<prefix>");
            part = embedded.keySet().iterator().next();
        }
        if (!embedded.containsKey(part)) throw new IllegalArgumentException("no embedded model named " + part);
        return new NodeRef(part, embedded.get(part).resolve(node, event, jobclass, mode));
    }

    public List<Sync> getSyncs() { return Collections.unmodifiableList(syncs); }
    public List<MinSync> getMinSyncs() { return Collections.unmodifiableList(minSyncs); }
    /** Node-key synchronizations with hand passives. */
    public List<ExtSync> getExtSyncs() { return Collections.unmodifiableList(extSyncs); }

    private boolean owns(Agent a) {
        for (Agent b : agents) if (b == a) return true;
        return false;
    }

    /** Synchronize one active action with one or more passive actions of hand agents. */
    public Composition synchronize(ActionRef active, ActionRef... passives) {
        return synchronize((Object) active, (Object[]) passives);
    }

    /**
     * Synchronize one active action with one or more passive ones:
     * <ul>
     * <li>{@code synchronize(agent.action(a), other.action(p), ...)}: hand agents;</li>
     * <li>{@code synchronize(agent.action(a), comp.action(node, EventType.ARV, cls))}: the
     * hand action injects an arrival of an open class at the node;</li>
     * <li>{@code synchronize(comp.action(node, event, cls), agent.action(p), ...)}: the hand
     * passives join every network event carrying that node key, and block it while they
     * are disabled.</li>
     * </ul>
     */
    public Composition synchronize(Object active, Object... passives) {
        if (passives == null || passives.length == 0) {
            throw new IllegalArgumentException("Synchronization requires at least one passive endpoint");
        }
        if (active instanceof NodeRef) {
            NodeRef ref = (NodeRef) active;
            for (Object p : passives) {
                if (!(p instanceof ActionRef)) {
                    throw new IllegalArgumentException("a node action can be synchronized only with hand-agent passive actions");
                }
            }
            for (Object p : passives) {
                if (!owns(((ActionRef) p).getAgent())) {
                    throw new IllegalArgumentException("Synchronization endpoints must belong to the composition");
                }
            }
            List<Endpoint> partners = new ArrayList<Endpoint>();
            for (Object p : passives) partners.add(((ActionRef) p).endpoint());
            ExtSync entry = new ExtSync(ref.getPart(), ref.getKey(), partners);
            List<ExtSync> candidate = new ArrayList<ExtSync>(extSyncs);
            candidate.add(entry);
            model(null, candidate);
            extSyncs.add(entry);
            return this;
        }
        boolean typesOk = active instanceof ActionRef;
        for (Object p : passives) if (!(p instanceof ActionRef) && !(p instanceof NodeRef)) typesOk = false;
        if (!typesOk) throw new IllegalArgumentException("Synchronization endpoints must be agent or node action references");
        ActionRef act = (ActionRef) active;
        boolean ok = owns(act.getAgent());
        for (Object p : passives) if (p instanceof ActionRef && !owns(((ActionRef) p).getAgent())) ok = false;
        if (!ok) throw new IllegalArgumentException("Synchronization endpoints must belong to the composition");
        Endpoint activeEndpoint = act.endpoint();
        List<Endpoint> partners = new ArrayList<Endpoint>();
        for (Object p : passives) partners.add(p instanceof ActionRef ? ((ActionRef) p).endpoint() : ((NodeRef) p).endpoint());
        List<Endpoint> endpoints = new ArrayList<Endpoint>();
        endpoints.add(activeEndpoint);
        endpoints.addAll(partners);
        Set<String> agentNames = new HashSet<String>();
        for (Endpoint ep : endpoints) agentNames.add(ep.getAgent());
        if (agentNames.size() != endpoints.size()) throw new IllegalArgumentException("Synchronization requires distinct agents");
        Set<Endpoint> usedActive = new HashSet<Endpoint>();
        for (Sync s : syncs) usedActive.add(s.getActive());
        for (MinSync s : minSyncs) usedActive.addAll(s.getActives());
        Set<Endpoint> usedPassive = new HashSet<Endpoint>();
        for (Sync s : syncs) usedPassive.addAll(s.getPassives());
        boolean dup = usedActive.contains(activeEndpoint) || usedPassive.contains(activeEndpoint);
        for (Endpoint p : partners) if (usedActive.contains(p)) dup = true;
        if (dup) throw new IllegalArgumentException("An endpoint can participate in only one synchronization");
        Sync sync = new Sync(activeEndpoint, partners);
        List<Sync> candidate = new ArrayList<Sync>(syncs);
        candidate.add(sync);
        // validate roles now; other passive actions may be connected later, so
        // the unconnected-passive rule waits for the full composition
        model(candidate, null);
        syncs.add(sync);
        return this;
    }

    /** Minimum synchronization of two or more active actions with no passive partners. */
    public Composition synchronizeMin(ActionRef... actives) {
        return synchronizeMin(actives == null ? null : Arrays.asList(actives), Collections.<ActionRef>emptyList());
    }

    /**
     * Synchronize active actions at the minimum enabled total rate. Each
     * participant's enabled transition is sampled proportionally to its local
     * rate or passive weight; any disabled participant blocks the event. The
     * first active action names the event. Node actions of embedded models are
     * refused: a minimum would retime LINE's own event.
     */
    public Composition synchronizeMin(List<ActionRef> actives, List<ActionRef> passives) {
        List<ActionRef> pas = passives == null ? Collections.<ActionRef>emptyList() : passives;
        List<ActionRef> refs = new ArrayList<ActionRef>();
        if (actives != null) refs.addAll(actives);
        refs.addAll(pas);
        boolean bad = actives == null || actives.size() < 2;
        for (ActionRef r : refs) if (r == null) bad = true;
        if (bad) throw new IllegalArgumentException("minimum synchronization requires at least two active action references");
        for (ActionRef r : refs) {
            if (!owns(r.getAgent())) throw new IllegalArgumentException("Synchronization endpoints must belong to the composition");
        }
        List<Endpoint> active = new ArrayList<Endpoint>();
        for (ActionRef r : actives) active.add(r.endpoint());
        List<Endpoint> passive = new ArrayList<Endpoint>();
        for (ActionRef r : pas) passive.add(r.endpoint());
        List<Endpoint> endpoints = new ArrayList<Endpoint>(active);
        endpoints.addAll(passive);
        Set<String> agentNames = new HashSet<String>();
        for (Endpoint ep : endpoints) agentNames.add(ep.getAgent());
        if (agentNames.size() != endpoints.size()) throw new IllegalArgumentException("Synchronization requires distinct agents");
        Set<Endpoint> used = new HashSet<Endpoint>();
        for (Sync s : syncs) {
            used.add(s.getActive());
            used.addAll(s.getPassives());
        }
        for (MinSync s : minSyncs) used.addAll(s.endpoints());
        for (Endpoint ep : endpoints) {
            if (used.contains(ep)) throw new IllegalArgumentException("An endpoint can participate in only one synchronization");
        }
        LalModel candidate = getModel();
        for (Endpoint a : active) LalCore.checkRole(candidate.getAgents(), a, Transition.ACTIVE);
        for (Endpoint p : passive) LalCore.checkRole(candidate.getAgents(), p, Transition.PASSIVE);
        minSyncs.add(new MinSync(active, passive));
        return this;
    }

    /** Snapshot model; candidate syncs or ext-syncs are validated (Python {@code _model}). */
    private LalModel model(List<Sync> candidateSyncs, List<ExtSync> candidateExt) {
        if (agents.isEmpty() && embedded.isEmpty()) {
            throw new IllegalArgumentException("Composition requires one or more agents");
        }
        List<String> names = new ArrayList<String>();
        for (Agent a : agents) names.add(Agent.identifier(a.getName(), "agent name"));
        if (new HashSet<String>(names).size() != names.size()) {
            throw new IllegalArgumentException("Agent names must be unique within a composition");
        }
        LinkedHashMap<String, AgentRecord> records = new LinkedHashMap<String, AgentRecord>();
        for (Agent a : agents) records.put(a.getName(), a.record());
        List<Sync> s = candidateSyncs == null ? syncs : candidateSyncs;
        for (Map.Entry<String, EmbeddedPart> e : embedded.entrySet()) {
            Set<String> classes = new TreeSet<String>();
            for (Sync sy : s) {
                for (Endpoint ep : sy.getPassives()) {
                    if (ep.getAgent().equals(e.getKey()) && ep.isNodeEvent() && ep.getNodeEvent().getIndex() != null) {
                        classes.add(ep.getNodeEvent().getIndex());
                    }
                }
            }
            e.getValue().setInjected(classes);
        }
        for (Map.Entry<String, EmbeddedPart> e : embedded.entrySet()) {
            records.put(e.getKey(), AgentRecord.embedded(e.getKey(), e.getValue()));
        }
        LalModel model = new LalModel(records, new ArrayList<Sync>(s), new ArrayList<MinSync>(minSyncs),
                new ArrayList<ExtSync>(candidateExt == null ? extSyncs : candidateExt), hidden, rewards);
        if (candidateSyncs != null || candidateExt != null) {
            try {
                LalCore.validateModel(model, true);
            } catch (IllegalArgumentException exc) {
                if (exc.getMessage() == null || !exc.getMessage().contains("Unconnected passive action")) throw exc;
            }
        }
        return model;
    }

    /** Immutable model snapshot of the current parts and synchronizations (Python {@code _model}). */
    public LalModel getModel() {
        return model(null, null);
    }

    /** Return finite CTMC states, generator and labelled event matrices. */
    public LalCompiled getStruct() {
        LalModel model = getModel();
        LalCore.validateModel(model);
        return LalCore.compileModel(model);
    }

    /** Parse a LAL declaration into a programmatic composition. */
    public static Composition fromString(String source) {
        LalModel record = LalCore.parse(source);
        LinkedHashMap<String, Agent> built = new LinkedHashMap<String, Agent>();
        for (Map.Entry<String, AgentRecord> e : record.getAgents().entrySet()) {
            AgentRecord value = e.getValue();
            Agent agent = new Agent(e.getKey(), value.getStates(), value.getInitial());
            agent.transitions = new ArrayList<Transition>(value.getTransitions());
            agent.initialDistribution = value.getInitialDistribution();
            if (value.isUnboundedQueue()) {
                agent.unboundedQueue = true;
                agent.unboundedInitial = value.getUnboundedInitial();
                agent.unboundedTemplate = new Agent.Template(agent);
            }
            if (value.getQueueInfo() != null) {
                agent.queueInfo = value.getQueueInfo();
                agent.queueTemplate = new Agent.Template(agent);
            }
            built.put(e.getKey(), agent);
        }
        Composition result = new Composition(new ArrayList<Agent>(built.values()));
        for (Sync s : record.getSyncs()) {
            ActionRef[] partners = new ActionRef[s.getPassives().size()];
            for (int k = 0; k < partners.length; k++) {
                Endpoint p = s.getPassives().get(k);
                partners[k] = built.get(p.getAgent()).action(p.getAction());
            }
            result.synchronize(built.get(s.getActive().getAgent()).action(s.getActive().getAction()), partners);
        }
        for (MinSync s : record.getMinSyncs()) {
            List<ActionRef> act = new ArrayList<ActionRef>();
            for (Endpoint a : s.getActives()) act.add(built.get(a.getAgent()).action(a.getAction()));
            List<ActionRef> pas = new ArrayList<ActionRef>();
            for (Endpoint p : s.getPassives()) pas.add(built.get(p.getAgent()).action(p.getAction()));
            result.synchronizeMin(act, pas);
        }
        return result;
    }

    /** Load a LAL declaration from a UTF-8 text file. */
    public static Composition fromFile(String path) throws IOException {
        return fromString(new String(Files.readAllBytes(Paths.get(path)), StandardCharsets.UTF_8));
    }

    public Matrix getSourceStateSpace() { return sourceStateSpace == null ? null : sourceStateSpace.copy(); }
    public List<String> getSourceEventOrder() { return sourceEventOrder; }
    public List<?> getSourceSync() { return sourceSync; }
    public Boolean getSourceTruncated() { return sourceTruncated; }
    /** Mark the composition as a truncated source (Python {@code source_truncated} attribute). */
    public void setSourceTruncated(Boolean v) { this.sourceTruncated = v; }
    /** Record the state space of a flattened LINE CTMC (Python {@code source_state_space} attribute). */
    public void setSourceStateSpace(Matrix v) { this.sourceStateSpace = v == null ? null : v.copy(); }
    /** Record the filter order of a flattened LINE CTMC (Python {@code source_event_order} attribute). */
    public void setSourceEventOrder(List<String> v) {
        this.sourceEventOrder = v == null ? null : Collections.unmodifiableList(new ArrayList<String>(v));
    }
    /** Record the LINE synchronisations aligned with the filters (Python {@code source_sync} attribute). */
    public void setSourceSync(List<?> v) {
        this.sourceSync = v == null ? null : Collections.unmodifiableList(new ArrayList<Object>(v));
    }

    /** True when SolverMAM lowered this composition from embedded LINE networks. */
    public boolean isLowered() { return lalSource != null; }
    /** Lowered {@code agent.action} to node-event label map, empty when not lowered. */
    public Map<String, String> getLoweredLabels() {
        return lalLabels == null ? Collections.<String, String>emptyMap() : Collections.unmodifiableMap(lalLabels);
    }
    /** The composition this one was lowered from, or {@code null}. */
    public Composition getLoweredSource() { return lalSource; }

    /** Hidden labels of the composition (Python {@code _hidden}). */
    Set<String> hiddenLabels() { return hidden; }
    /** Declared rewards of the composition (Python {@code _rewards}). */
    Map<String, ToDoubleFunction<StateView>> rewardMap() { return rewards; }
    /** Mutable sync lists, for the MAM lowering. */
    List<Sync> syncList() { return syncs; }
    List<MinSync> minSyncList() { return minSyncs; }
}
