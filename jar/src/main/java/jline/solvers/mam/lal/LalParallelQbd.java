package jline.solvers.mam.lal;

import jline.lang.lal.ActionRef;
import jline.lang.lal.Agent;
import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.Endpoint;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
import jline.lang.lal.MinSync;
import jline.lang.lal.Sync;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

import static jline.solvers.mam.lal.LalMamNum.refuse;

/**
 * Exact marginal QBDs for independent stations with shared marked sources
 * (Python {@code solver_mam/lal_parallel_qbd.py}).
 */
public final class LalParallelQbd {
    private LalParallelQbd() {}

    /** Recognized parallel form: the queues, the sources and, in MAP form, the clocks. */
    static final class Match {
        List<AgentRecord> queues;
        List<AgentRecord> sources;
        Map<String, LalMapNetwork.Clock> clocks;
    }

    static Match recognize(LalModel snapshot, String[] reason) {
        String[] mapReason = new String[1];
        LalMapNetwork.Match match = LalMapNetwork.recognize(snapshot, true, mapReason);
        if (match == null) {
            // Outside the MAP-network form the parallel lowering takes exponential
            // (possibly multiserver) queues only, so it names its own constraint.
            List<AgentRecord> queues = new ArrayList<AgentRecord>();
            for (AgentRecord a : snapshot.getAgents().values()) if (a.getQueueInfo() != null) queues.add(a);
            boolean bounded = false;
            for (AgentRecord q : queues) if (q.getQueueInfo().capacity != null) bounded = true;
            if (queues.size() < 2 || bounded) {
                reason[0] = "Parallel QBD requires at least two unbounded queues.";
                return null;
            }
            TreeSet<String> clocked = new TreeSet<String>();
            for (AgentRecord q : queues) {
                if (q.getQueueInfo().serviceInputs != null && !q.getQueueInfo().serviceInputs.isEmpty()) clocked.add(q.getName());
            }
            if (!clocked.isEmpty()) {
                StringBuilder sb = new StringBuilder();
                for (String c : clocked) { if (sb.length() > 0) sb.append(", "); sb.append(c); }
                reason[0] = "Parallel QBD supports a queue driven by a PH service clock only in the "
                        + "MAP-network form, which requires unbounded queues, single-server PH clocks "
                        + "and no minimum synchronizations; PH-clocked queue(s): " + sb
                        + ". MAP-network form refused: " + mapReason[0];
                return null;
            }
            Set<String> queueNames = new HashSet<String>();
            for (AgentRecord q : queues) queueNames.add(q.getName());
            List<AgentRecord> sources = new ArrayList<AgentRecord>();
            for (AgentRecord a : snapshot.getAgents().values()) if (!queueNames.contains(a.getName())) sources.add(a);
            boolean unboundedSource = false;
            for (AgentRecord a : sources) if (a.isUnboundedQueue()) unboundedSource = true;
            if (sources.isEmpty() || unboundedSource) {
                reason[0] = "Parallel QBD requires finite autonomous background agents.";
                return null;
            }
            for (Sync s : snapshot.getSyncs()) {
                if (queueNames.contains(s.getActive().getAgent())) {
                    reason[0] = "Parallel QBD requires no synchronized queue departures.";
                    return null;
                }
                for (Endpoint p : s.getPassives()) {
                    if (queueNames.contains(p.getAgent())
                            && !snapshot.agent(p.getAgent()).getQueueInfo().arrivals.contains(p.getAction())) {
                        reason[0] = "Parallel QBD can only synchronize queue arrivals.";
                        return null;
                    }
                }
            }
            for (MinSync s : snapshot.getMinSyncs()) {
                for (Endpoint a : s.getActives()) {
                    if (queueNames.contains(a.getAgent())) {
                        reason[0] = "Parallel QBD requires autonomous active background agents.";
                        return null;
                    }
                }
                for (Endpoint p : s.getPassives()) {
                    if (queueNames.contains(p.getAgent())
                            && !snapshot.agent(p.getAgent()).getQueueInfo().arrivals.contains(p.getAction())) {
                        reason[0] = "Parallel QBD can only synchronize queue arrivals.";
                        return null;
                    }
                }
            }
            Match m = new Match();
            m.queues = queues;
            m.sources = sources;
            m.clocks = Collections.<String, LalMapNetwork.Clock>emptyMap();
            reason[0] = "";
            return m;
        }
        for (AgentRecord q : match.queues) {
            LalMapNetwork.Clock c = match.clocks.get(q.getName());
            if (c != null) {
                for (LalMapNetwork.Route r : c.routes.values()) {
                    if (r.target != null) {
                        reason[0] = "Parallel QBD requires no routing between queues.";
                        return null;
                    }
                }
            } else {
                for (String action : q.getQueueInfo().routes.keySet()) {
                    if (match.sync.containsKey(new Endpoint(q.getName(), action))) {
                        reason[0] = "Parallel QBD requires no routing between queues.";
                        return null;
                    }
                }
            }
        }
        Match m = new Match();
        m.queues = match.queues;
        m.sources = match.sources;
        m.clocks = match.clocks;
        reason[0] = "";
        return m;
    }

    private static boolean close(double a, double b) {
        return Math.abs(a - b) <= 1e-10 + 1e-8 * Math.abs(b);
    }

    public static LalMamResult solveComposition(Composition model, long maxPhases, long maxStates, int maxIter, double tol) {
        LalModel snapshot = model.getModel();
        LalCore.validateModel(snapshot, true);
        String[] reason = new String[1];
        Match match = recognize(snapshot, reason);
        if (match == null) throw refuse("Model", reason[0]);
        if (match.queues.size() > 100) throw refuse("StateSpace", "Parallel QBD exceeds 100 queues.");
        Map<String, Agent> builders = new HashMap<String, Agent>();
        for (Agent a : model.getAgents()) builders.put(a.getName(), a);
        Map<String, List<Object[]>> stateFrames = new LinkedHashMap<String, List<Object[]>>();
        Map<String, Double> actionValues = new HashMap<String, Double>();
        List<LalTable> queueFrames = new ArrayList<LalTable>();
        double residual = 0.0;
        for (AgentRecord queue : match.queues) {
            Set<String> names = new HashSet<String>();
            for (AgentRecord s : match.sources) names.add(s.getName());
            names.add(queue.getName());
            LalMapNetwork.Clock clock = match.clocks.get(queue.getName());
            if (clock != null) names.add(clock.agent.getName());
            List<Agent> members = new ArrayList<Agent>();
            for (String name : snapshot.agentNames()) if (names.contains(name)) members.add(builders.get(name));
            Composition local = new Composition(members);
            for (Sync s : snapshot.getSyncs()) {
                List<ActionRef> partners = new ArrayList<ActionRef>();
                for (Endpoint p : s.getPassives()) {
                    if (names.contains(p.getAgent())) partners.add(builders.get(p.getAgent()).action(p.getAction()));
                }
                if (names.contains(s.getActive().getAgent()) && !partners.isEmpty()) {
                    local.synchronize(builders.get(s.getActive().getAgent()).action(s.getActive().getAction()),
                            partners.toArray(new ActionRef[0]));
                }
            }
            for (MinSync s : snapshot.getMinSyncs()) {
                boolean all = true;
                for (Endpoint a : s.getActives()) if (!names.contains(a.getAgent())) all = false;
                if (!all) continue;
                List<ActionRef> actives = new ArrayList<ActionRef>();
                for (Endpoint a : s.getActives()) actives.add(builders.get(a.getAgent()).action(a.getAction()));
                List<ActionRef> partners = new ArrayList<ActionRef>();
                for (Endpoint p : s.getPassives()) {
                    if (names.contains(p.getAgent())) partners.add(builders.get(p.getAgent()).action(p.getAction()));
                }
                local.synchronizeMin(actives, partners);
            }
            LalMamAnalyzer.Options options = new LalMamAnalyzer.Options();
            options.method = "infiniteqbd";
            options.trafficMethod = "exact";
            options.maxPhases = maxPhases;
            options.maxStates = maxStates;
            options.maxIter = maxIter;
            options.tol = tol;
            LalMamResult result = LalMamAnalyzer.run(local, options);
            residual = Math.max(residual, result.residual);
            LinkedHashMap<String, List<Object[]>> groups = new LinkedHashMap<String, List<Object[]>>();
            for (int r = 0; r < result.stateTable.size(); r++) {
                Object[] row = result.stateTable.getRow(r);
                String name = (String) row[result.stateTable.columnIndex("Agent")];
                if (!groups.containsKey(name)) groups.put(name, new ArrayList<Object[]>());
                groups.get(name).add(row);
            }
            int pcol = result.stateTable.columnIndex("Probability");
            for (Map.Entry<String, List<Object[]>> e : groups.entrySet()) {
                List<Object[]> prior = stateFrames.get(e.getKey());
                if (prior == null) {
                    stateFrames.put(e.getKey(), e.getValue());
                } else {
                    boolean ok = prior.size() == e.getValue().size();
                    for (int i = 0; ok && i < prior.size(); i++) {
                        ok = close(((Number) prior.get(i)[pcol]).doubleValue(), ((Number) e.getValue().get(i)[pcol]).doubleValue());
                    }
                    if (!ok) throw refuse("Numerical", "Shared source marginals disagree across QBDs.");
                }
            }
            for (int r = 0; r < result.actionTable.size(); r++) {
                String action = result.actionTable.getString(r, "Action");
                double value = result.actionTable.getDouble(r, "Throughput");
                Double prior = actionValues.get(action);
                if (prior != null && !close(prior, value)) {
                    throw refuse("Numerical", "Shared source rates disagree across QBDs.");
                }
                actionValues.put(action, value);
            }
            queueFrames.add(LalMamAnalyzer.queueTable(local, result));
        }
        LalTable stateTable = new LalTable("Agent", "State", "Probability");
        for (String name : snapshot.agentNames()) {
            List<Object[]> rows = stateFrames.get(name);
            if (rows == null) throw new java.util.NoSuchElementException("No QBD reports agent " + name);
            for (Object[] row : rows) stateTable.addRow(row);
        }
        LinkedHashMap<String, AgentRecord> template = new LinkedHashMap<String, AgentRecord>();
        for (AgentRecord a : snapshot.getAgents().values()) {
            template.put(a.getName(), new AgentRecord(a.getName(), a.getStates(), a.getInitial(), a.getTransitions(),
                    a.getInitialDistribution(), false, a.getUnboundedInitial(), a.getQueueInfo()));
        }
        List<String> labels = LalCore.eventKernel(new LalModel(template, snapshot.getSyncs(), snapshot.getMinSyncs())).getLabels();
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (String label : labels) {
            Double v = actionValues.get(label);
            if (v == null) throw new IllegalStateException("No QBD reports action " + label);
            actionTable.addRow(label, v);
        }
        LalTable queueTable = new LalTable("Agent", "QLen", "Busy", "Util", "ArvR", "Tput", "RespT");
        for (LalTable t : queueFrames) for (int r = 0; r < t.size(); r++) queueTable.addRow(t.getRow(r));
        boolean truncated = Boolean.TRUE.equals(model.getSourceTruncated());
        for (LalTable t : new LalTable[]{stateTable, actionTable, queueTable}) {
            t.setAttr("method", "parallelqbd");
            t.setAttr("exact", !truncated);
            t.setAttr("truncated", truncated);
            t.setAttr("joint_queue_distribution", "unavailable");
        }
        LalMamResult result = new LalMamResult();
        result.stateTable = stateTable;
        result.actionTable = actionTable;
        result.queueMeasures = queueTable;
        result.residual = residual;
        result.truncated = truncated;
        result.exact = !truncated;
        result.method = "parallelqbd";
        result.extras.put("unavailable", Collections.singletonList("joint queue-state distribution"));
        result.extras.put("number_of_qbds", match.queues.size());
        return result;
    }
}
