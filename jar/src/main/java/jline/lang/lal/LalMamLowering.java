package jline.lang.lal;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.JobClass;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.constant.DropStrategy;
import jline.lang.constant.EventType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Node;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.nodes.StatefulNode;
import jline.lang.processes.Disabled;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.lang.processes.MarkedMAP;
import jline.lang.processes.MarkedMMPP;
import jline.lang.processes.Markovian;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Lowering of embedded LINE networks to the agents SolverMAM's LAL methods read
 * (Python {@code lal/mam_lowering.py}).
 *
 * <p>SolverMAM's composition methods recognize a level agent whose states count
 * the jobs of a queue, and source agents whose states are the phases of a MAP
 * or MMAP. An embedded {@code Network} is lowered to exactly those agents when
 * its structure allows it:
 * <ul>
 * <li>every station is a {@code Queue} visited by ONE open class, with
 * exponential service on {@code c} servers, or phase-type service on one server
 * (a separate service clock whose completions are the departures), FCFS, LCFS,
 * SIRO or PS scheduling, and an infinite or finite capacity;</li>
 * <li>a finite capacity under LINE's {@code DROP} rule loses the arriving job,
 * a self-event of the full queue; under a blocking rule the arrival is blocked;</li>
 * <li>routing is {@code sn.rtnodes} between Queue nodes and to a Sink, with no
 * class switching; a {@code Source} contributes its Exp, MAP or marked-MAP
 * arrival process, each class going to a single queue;</li>
 * <li>hand agents may inject arrivals of a queue's class; a hand observer of a
 * node event is not lowered.</li>
 * </ul>
 * Lowered actions keep route-specific names; {@link #actionLabelMap} presents
 * them under LINE's event keys ({@code Q.DEP[Jobs]}, a service clock's phase
 * moves as {@code Q.PHASE[Jobs]}, a Source's emissions as {@code Src.DEP[cls]}).
 * A network outside this structure is refused by name.
 */
public final class LalMamLowering {
    private LalMamLowering() {}

    private static LineUnsupportedException refuse(String message) {
        return new LineUnsupportedException(ErrorId.unsupported("Model"),
                "SolverMAM cannot lower the embedded network: " + message);
    }

    /**
     * Return a composition of plain agents equivalent to {@code composition},
     * or {@code composition} itself when it embeds nothing. The result records
     * its source ({@link Composition#getLoweredSource()}) and label map.
     */
    public static Composition lower(Composition composition) {
        if (composition.getEmbedded().isEmpty()) return composition;
        if (!composition.getExtSyncs().isEmpty()) {
            throw refuse("a hand agent observes or gates a node event; only injected arrivals are lowered.");
        }
        if (composition.getEmbedded().size() != 1) throw refuse("it embeds more than one LINE model.");
        EmbeddedPart part = composition.getEmbedded().values().iterator().next();
        if (!(part instanceof EmbeddedNetwork)) {
            throw refuse("a " + part.getClass().getSimpleName() + " has no queue structure for the matrix-analytic methods.");
        }
        EmbeddedNetwork net = (EmbeddedNetwork) part;
        List<Agent> agents = new ArrayList<Agent>();
        List<Sync> syncs = new ArrayList<Sync>();
        LinkedHashMap<String, String> relabel = new LinkedHashMap<String, String>();
        lowerNetwork(net, composition, agents, syncs, relabel);
        List<Agent> all = new ArrayList<Agent>(composition.getAgents());
        all.addAll(agents);
        Composition lowered = new Composition(all);
        for (Sync s : composition.getSyncs()) if (!isInjection(s, net)) lowered.syncList().add(s);
        lowered.syncList().addAll(syncs);
        lowered.minSyncList().addAll(composition.getMinSyncs());
        lowered.hiddenLabels().addAll(composition.hiddenLabels());
        lowered.rewardMap().putAll(composition.rewardMap());
        lowered.lalLabels = relabel;
        lowered.lalSource = composition;
        lowered.sourceTruncated = composition.sourceTruncated;
        return lowered;
    }

    private static boolean isInjection(Sync sync, EmbeddedPart part) {
        for (Endpoint ep : sync.getPassives()) if (ep.getAgent().equals(part.getName())) return true;
        return false;
    }

    private static Endpoint ep(String agent, String action) { return new Endpoint(agent, action); }

    private static Sync sync(Endpoint active, List<Endpoint> partners) { return new Sync(active, partners); }

    private static void lowerNetwork(EmbeddedNetwork part, Composition composition, List<Agent> agents, List<Sync> syncs,
                                     Map<String, String> relabel) {
        Network network = part.getNetwork();
        NetworkStruct sn = network.getStruct();
        int K = sn.nclasses;
        List<String> names = new ArrayList<String>(sn.nodenames);
        List<String> cnames = new ArrayList<String>(sn.classnames);
        List<Node> nodes = network.getNodes();
        List<JobClass> classes = network.getClasses();
        for (int k = 0; k < sn.njobs.getNumElements(); k++) {
            double v = sn.njobs.get(k);
            if (!Double.isInfinite(v) && !Double.isNaN(v)) throw refuse("it has a closed class.");
        }
        Matrix rt = sn.rtnodes;
        LinkedHashMap<Integer, Queue> queues = new LinkedHashMap<Integer, Queue>();
        LinkedHashMap<Integer, Source> sources = new LinkedHashMap<Integer, Source>();
        for (int ind = 0; ind < nodes.size(); ind++) {
            Node node = nodes.get(ind);
            if (node instanceof Queue) queues.put(ind, (Queue) node);
            else if (node instanceof Source) sources.put(ind, (Source) node);
            else if (!(node instanceof Sink)) {
                throw refuse("node " + names.get(ind) + " is a " + node.getClass().getSimpleName()
                        + "; only Source, Queue and Sink are lowered.");
            }
        }
        if (queues.isEmpty()) throw refuse("it has no Queue node.");
        // the class of each queue, from the routing that reaches it
        LinkedHashMap<Integer, Set<Integer>> visits = new LinkedHashMap<Integer, Set<Integer>>();
        for (int q : queues.keySet()) visits.put(q, new LinkedHashSet<Integer>());
        for (int i = 0; i < nodes.size(); i++) {
            for (int r = 0; r < K; r++) {
                for (int j : queues.keySet()) {
                    for (int s = 0; s < K; s++) {
                        if (rt.get(i * K + r, j * K + s) > 0) {
                            if (r != s) throw refuse("it switches class.");
                            visits.get(j).add(s);
                        }
                    }
                }
            }
        }
        LinkedHashMap<Integer, List<Object[]>> injected = new LinkedHashMap<Integer, List<Object[]>>();
        for (Sync s : composition.getSyncs()) {
            for (Endpoint p : s.getPassives()) {
                if (!p.getAgent().equals(part.getName())) continue;
                NodeEvent key = p.getNodeEvent();
                if (key.getEvent() != EventType.ARV) throw refuse(key.label() + " is injected, but only arrivals are.");
                // Same refusals, in the same order, as Python mam_lowering.py: an injection that
                // the lowering cannot represent is refused by name, never skipped.
                int q = names.indexOf(key.getNode());
                if (q < 0) {
                    throw refuse(key.label() + " is injected, but " + part.getName() + " has no node "
                            + key.getNode() + ".");
                }
                if (!queues.containsKey(q)) {
                    throw refuse(key.getNode() + " is injected, but only queues are lowered.");
                }
                if (key.getIndex() == null) {
                    throw refuse(key.label() + " is injected without a class; name the class of the arrival.");
                }
                int c = cnames.indexOf(key.getIndex());
                if (c < 0) {
                    throw refuse(key.label() + " is injected, but " + part.getName() + " has no class "
                            + key.getIndex() + ".");
                }
                visits.get(q).add(c);
                List<Object[]> l = injected.get(q);
                if (l == null) {
                    l = new ArrayList<Object[]>();
                    injected.put(q, l);
                }
                l.add(new Object[]{s.getActive(), p});
            }
        }
        LinkedHashMap<Integer, Integer> qclass = new LinkedHashMap<Integer, Integer>();
        for (Map.Entry<Integer, Set<Integer>> e : visits.entrySet()) {
            if (e.getValue().size() != 1) {
                throw refuse("queue " + names.get(e.getKey()) + " is visited by " + e.getValue().size()
                        + " classes; each queue must serve one class.");
            }
            qclass.put(e.getKey(), e.getValue().iterator().next());
        }
        LinkedHashMap<Integer, List<String>> arrivals = new LinkedHashMap<Integer, List<String>>();
        for (int q : queues.keySet()) arrivals.put(q, new ArrayList<String>());
        // per queue: route name -> {probability, destination or null}
        LinkedHashMap<Integer, LinkedHashMap<String, Object[]>> routesOf = new LinkedHashMap<Integer, LinkedHashMap<String, Object[]>>();
        for (int q : queues.keySet()) {
            int r = qclass.get(q);
            LinkedHashMap<String, Object[]> out = new LinkedHashMap<String, Object[]>();
            for (int j = 0; j < nodes.size(); j++) {
                double p = rt.get(q * K + r, j * K + r);
                if (!(p > 0)) continue;
                if (queues.containsKey(j)) {
                    out.put("to_" + names.get(j), new Object[]{p, j});
                    arrivals.get(j).add("from_" + names.get(q));
                } else if (nodes.get(j) instanceof Sink) {
                    Object[] old = out.get("out");
                    out.put("out", new Object[]{(old == null ? 0.0 : (Double) old[0]) + p, null});
                } else {
                    throw refuse("queue " + names.get(q) + " routes to " + names.get(j) + ".");
                }
            }
            if (out.isEmpty()) out.put("out", new Object[]{1.0, null});
            routesOf.put(q, out);
        }
        for (Map.Entry<Integer, List<Object[]>> e : injected.entrySet()) {
            List<String> arr = arrivals.get(e.getKey());
            for (int k = 0; k < e.getValue().size(); k++) arr.add("in" + k);
        }
        for (Map.Entry<Integer, Source> e : sources.entrySet()) {
            int s = e.getKey();
            for (int r = 0; r < K; r++) {
                List<Integer> dests = new ArrayList<Integer>();
                for (int j : queues.keySet()) if (rt.get(s * K + r, j * K + r) > 0) dests.add(j);
                if (dests.isEmpty() || !emits(e.getValue(), classes.get(r))) continue;
                if (dests.size() != 1 || Math.abs(rt.get(s * K + r, dests.get(0) * K + r) - 1.0) > 1e-12) {
                    throw refuse("source " + names.get(s) + " splits class " + cnames.get(r) + " over several queues.");
                }
                arrivals.get(dests.get(0)).add("src_" + names.get(s) + "_" + cnames.get(r));
            }
        }

        for (Map.Entry<Integer, Queue> e : queues.entrySet()) {
            int q = e.getKey();
            Queue node = e.getValue();
            int r = qclass.get(q);
            int ist = (int) sn.nodeToStation.get(q);
            String qname = names.get(q), cname = cnames.get(r);
            SchedStrategy sched = sn.sched.get(sn.stations.get(ist));
            if (sched != SchedStrategy.FCFS && sched != SchedStrategy.LCFS && sched != SchedStrategy.SIRO
                    && sched != SchedStrategy.PS) {
                throw refuse("queue " + qname + " uses " + (sched == null ? "None" : sched.name()) + " scheduling.");
            }
            double servers = sn.nservers.get(ist);
            if (Double.isInfinite(servers)) throw refuse("queue " + qname + " has infinitely many servers.");
            int c = (int) servers;
            double cap = sn.cap.get(ist);
            // the JAR spells an unbounded station capacity Integer.MAX_VALUE (Station's
            // default cap), where MATLAB and Python store Inf
            Integer capacity = Double.isInfinite(cap) || Double.isNaN(cap) || cap >= Integer.MAX_VALUE
                    ? null : Integer.valueOf((int) cap);
            Distribution dist = node.getServiceProcess(classes.get(r));
            int isfQ = (int) sn.nodeToStateful.get(q);
            Matrix state = null;
            if (sn.state != null && isfQ >= 0 && isfQ < sn.stateful.size()) {
                StatefulNode sf = sn.stateful.get(isfQ);
                state = sn.state.get(sf);
            }
            int initial = 0;
            if (state != null && !state.isEmpty()) {
                Matrix row = Matrix.extractRows(state, 0, 1, null);
                initial = (int) Math.round(jline.lang.state.ToMarginal.toMarginal(sn, q, row, null, null, null, null, null).ni.get(0, 0));
            }
            LinkedHashMap<String, Double> routeProbs = new LinkedHashMap<String, Double>();
            for (Map.Entry<String, Object[]> re : routesOf.get(q).entrySet()) routeProbs.put(re.getKey(), (Double) re.getValue()[0]);
            String dep = qname + ".DEP[" + cname + "]";
            Agent agent;
            if (dist instanceof Exp) {
                agent = LalRecords.queue(qname, capacity, Double.valueOf(((Exp) dist).getRate()), arrivals.get(q), routeProbs,
                        c, initial, null, null, null);
            } else if (dist instanceof MarkedMAP || dist instanceof MarkedMMPP) {
                // Marked laws (MarkedMAP and its MPH, BMAP and MMAP subclasses, MarkedMMPP) are
                // Markovian subclasses here, so they must be classified before the PH branch
                // (Python mam_lowering.py marked_laws): a marked service is refused.
                throw refuse("queue " + qname + " has a " + dist.getClass().getSimpleName() + " service.");
            } else if (dist instanceof Markovian) {
                // Python: a PH, or any law with getInitProb (every Markovian law)
                if (c != 1) throw refuse("queue " + qname + " has phase-type service on " + c + " servers.");
                Markovian ph = (Markovian) dist;
                Matrix a = ph.getInitProb();
                double[] alpha = new double[a.getNumElements()];
                for (int k = 0; k < alpha.length; k++) alpha[k] = a.get(k);
                Matrix T = ph.D(0);
                Agent clock = LalRecords.phService(qname + "_service", alpha, T, routeProbs);
                List<String> inputs = new ArrayList<String>();
                for (String route : routeProbs.keySet()) inputs.add("svc_" + route);
                boolean phase = false;
                for (Transition t : clock.transitions) if ("_phase".equals(t.getAction())) phase = true;
                agent = LalRecords.queue(qname, capacity, null, arrivals.get(q), null, 1, initial, null, inputs,
                        phase ? "svc_phase" : null);
                for (Transition t : clock.transitions) {
                    relabel.put(clock.getName() + "." + t.getAction(),
                            routeProbs.containsKey(t.getAction()) ? dep : qname + ".PHASE[" + cname + "]");
                }
                agents.add(clock);
                for (String route : routeProbs.keySet()) {
                    Integer dest = (Integer) routesOf.get(q).get(route)[1];
                    List<Endpoint> partners = new ArrayList<Endpoint>();
                    partners.add(ep(qname, "svc_" + route));
                    if (dest != null) partners.add(ep(names.get(dest), "from_" + qname));
                    syncs.add(sync(ep(clock.getName(), route), partners));
                }
                if (phase) syncs.add(sync(ep(clock.getName(), "_phase"), Collections.singletonList(ep(qname, "svc_phase"))));
            } else {
                throw refuse("queue " + qname + " has a " + (dist == null ? "NoneType" : dist.getClass().getSimpleName()) + " service.");
            }
            // Python reads the first declared drop rule of the queue (any class);
            // the JAR stores them per class, read here in class order
            DropStrategy drop = null;
            for (JobClass jc : classes) {
                drop = node.getDropRule(jc);
                if (drop != null) break;
            }
            if (capacity != null && (drop == null || drop == DropStrategy.Drop)) {
                // LINE loses a job that finds the queue full: a self-event of n_K
                String full = "n_" + capacity;
                for (String a : arrivals.get(q)) agent.transitions.add(new Transition(full, a, Transition.PASSIVE, 1.0, full));
            }
            for (Transition t : agent.transitions) {
                if (t.isActive() && routeProbs.containsKey(t.getAction())) relabel.put(qname + "." + t.getAction(), dep);
            }
            if (agent.queueTemplate != null) agent.queueTemplate = new Agent.Template(agent);
            if (agent.unboundedTemplate != null) agent.unboundedTemplate = new Agent.Template(agent);
            agents.add(agent);
            if (dist instanceof Exp) {
                for (Map.Entry<String, Object[]> re : routesOf.get(q).entrySet()) {
                    Integer dest = (Integer) re.getValue()[1];
                    if (dest != null) {
                        syncs.add(sync(ep(qname, re.getKey()), Collections.singletonList(ep(names.get(dest), "from_" + qname))));
                    }
                }
            }
            List<Object[]> inj = injected.get(q);
            if (inj != null) {
                for (int k = 0; k < inj.size(); k++) {
                    syncs.add(sync((Endpoint) inj.get(k)[0], Collections.singletonList(ep(qname, "in" + k))));
                }
            }
        }

        for (Map.Entry<Integer, Source> e : sources.entrySet()) {
            int s = e.getKey();
            Source node = e.getValue();
            String sname = names.get(s);
            LinkedHashMap<Integer, Integer> routed = new LinkedHashMap<Integer, Integer>();
            for (int r = 0; r < K; r++) {
                for (int j : queues.keySet()) {
                    if (rt.get(s * K + r, j * K + r) > 0) {
                        routed.put(r, j);
                        break;
                    }
                }
            }
            Distribution process = node.getMarkedProcess();
            if (process != null) {
                if (!(process instanceof MarkedMAP)) throw new IllegalArgumentException("process must be a stationary LINE MarkedMAP");
                List<JobClass> marked = node.getMarkedClasses();
                List<String> labels = new ArrayList<String>();
                for (int k = 0; k < marked.size(); k++) labels.add("m" + k);
                Agent agent = LalRecords.fromMarkedMap(sname, (MarkedMAP) process, labels);
                List<Integer> ordered = new ArrayList<Integer>();
                for (JobClass jc : marked) ordered.add(classes.indexOf(jc));
                for (Transition t : agent.transitions) {
                    int li = labels.indexOf(t.getAction());
                    relabel.put(sname + "." + t.getAction(), li >= 0
                            ? sname + ".DEP[" + cnames.get(ordered.get(li)) + "]" : sname + ".PHASE");
                }
                agents.add(agent);
                for (int k = 0; k < ordered.size(); k++) {
                    int r = ordered.get(k);
                    if (routed.containsKey(r)) {
                        syncs.add(sync(ep(sname, labels.get(k)),
                                Collections.singletonList(ep(names.get(routed.get(r)), "src_" + sname + "_" + cnames.get(r)))));
                    }
                }
                continue;
            }
            for (Map.Entry<Integer, Integer> re : routed.entrySet()) {
                int r = re.getKey(), q = re.getValue();
                Distribution dist = node.getArrivalProcess(classes.get(r));
                if (dist == null || dist instanceof Disabled) continue;
                String aname = sname + "_" + cnames.get(r);
                Agent agent;
                LinkedHashMap<String, double[][]> marks = new LinkedHashMap<String, double[][]>();
                if (dist instanceof Exp) {
                    double rate = ((Exp) dist).getRate();
                    marks.put("arrival", new double[][]{{rate}});
                    agent = LalRecords.mmap(aname, new double[][]{{-rate}}, marks, 0, null);
                } else if (dist instanceof MarkedMAP || dist instanceof MarkedMMPP) {
                    // classified before the Markovian branch, which every marked law also satisfies
                    // (Python mam_lowering.py marked_laws, checked before any getD1 use)
                    throw refuse("source " + sname + " declares a marked process per class; use set_marked_arrival.");
                } else if (dist instanceof Markovian) {
                    // Python: a MAP or PH, or any law with getD1 (every Markovian law)
                    Markovian m = (Markovian) dist;
                    marks.put("arrival", LalRecords.dense(m.D(1)));
                    agent = LalRecords.mmap(aname, LalRecords.dense(m.D(0)), marks, 0, null);
                } else {
                    throw refuse("source " + sname + " has a " + dist.getClass().getSimpleName() + " arrival process.");
                }
                for (Transition t : agent.transitions) {
                    relabel.put(aname + "." + t.getAction(), "arrival".equals(t.getAction())
                            ? sname + ".DEP[" + cnames.get(r) + "]" : sname + ".PHASE[" + cnames.get(r) + "]");
                }
                agents.add(agent);
                syncs.add(sync(ep(aname, "arrival"), Collections.singletonList(ep(names.get(q), "src_" + sname + "_" + cnames.get(r)))));
            }
        }
    }

    /** True when the Source releases class {@code jc} (a live arrival law or a mark). */
    private static boolean emits(Source node, JobClass jc) {
        if (node.getMarkedProcess() != null) {
            List<JobClass> marked = node.getMarkedClasses();
            return marked != null && marked.contains(jc);
        }
        Distribution d = node.getArrivalProcess(jc);
        return d != null && !(d instanceof Disabled);
    }

    /** {@code agent.action -> node-event label} of a lowered composition (Python {@code action_label_map}). */
    public static Map<String, String> actionLabelMap(Composition lowered) {
        return lowered.getLoweredLabels();
    }

    /**
     * Rename lowered action rows to their node-event labels, summing rows that
     * share one (Python {@code relabel_action_table}).
     */
    public static LalTable relabelActionTable(LalTable table, Map<String, String> mapping) {
        if (table == null || mapping == null || mapping.isEmpty()) return table;
        LinkedHashMap<String, Double> values = new LinkedHashMap<String, Double>();
        for (int i = 0; i < table.getNumRows(); i++) {
            String label = String.valueOf(table.get(i, "Action"));
            String key = mapping.containsKey(label) ? mapping.get(label) : label;
            Double old = values.get(key);
            values.put(key, (old == null ? 0.0 : old) + table.getDouble(i, "Throughput"));
        }
        LalTable out = new LalTable("Action", "Throughput");
        for (Map.Entry<String, Double> e : values.entrySet()) out.addRow(e.getKey(), e.getValue());
        out.getAttrs().putAll(table.getAttrs());
        return out;
    }
}
