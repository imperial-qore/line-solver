package jline.solvers.mam.lal;

import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.Endpoint;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
import jline.lang.lal.QueueInfo;
import jline.lang.lal.Sync;
import jline.lang.lal.Transition;
import org.apache.commons.math3.special.Gamma;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static jline.solvers.mam.lal.LalMamNum.*;

/**
 * Lossless lowering of open exponential LAL networks to scalar QBD factors
 * (Python {@code solver_mam/lal_jackson.py}).
 */
public final class LalJackson {
    private LalJackson() {}

    /** Recognized structure: queues, sources and the synchronized active endpoint to target-queue map. */
    static final class Recognized {
        final List<AgentRecord> queues;
        final List<AgentRecord> sources;
        final Map<Endpoint, String> sync;
        Recognized(List<AgentRecord> queues, List<AgentRecord> sources, Map<Endpoint, String> sync) {
            this.queues = queues;
            this.sources = sources;
            this.sync = sync;
        }
    }

    /** Conservatively recognize independent Poisson inputs and open M/M/c routing; null with reason[0] otherwise. */
    static Recognized recognize(LalModel snapshot, String[] reason) {
        if (!snapshot.getMinSyncs().isEmpty()) {
            reason[0] = "Jackson lowering does not support minimum synchronizations.";
            return null;
        }
        List<AgentRecord> queues = new ArrayList<AgentRecord>();
        for (AgentRecord a : snapshot.getAgents().values()) if (a.getQueueInfo() != null) queues.add(a);
        boolean bad = queues.isEmpty();
        for (AgentRecord q : queues) {
            QueueInfo qi = q.getQueueInfo();
            if (qi.capacity != null || (qi.serviceInputs != null && !qi.serviceInputs.isEmpty())) bad = true;
        }
        if (bad) {
            reason[0] = "Jackson lowering requires unbounded exponential queue declarations.";
            return null;
        }
        Set<String> names = new HashSet<String>();
        for (AgentRecord q : queues) names.add(q.getName());
        List<AgentRecord> sources = new ArrayList<AgentRecord>();
        for (AgentRecord a : snapshot.getAgents().values()) if (!names.contains(a.getName())) sources.add(a);
        for (AgentRecord a : sources) {
            boolean ok = a.getStates().size() == 1;
            for (Transition t : a.getTransitions()) {
                if (!t.isActive() || !t.getSource().equals(t.getTarget())) ok = false;
            }
            if (!ok) {
                reason[0] = "Jackson lowering requires independent one-phase Poisson source agents.";
                return null;
            }
        }
        Map<Endpoint, String> sync = new HashMap<Endpoint, String>();
        for (Sync s : snapshot.getSyncs()) {
            List<Endpoint> partners = s.getPassives();
            if (partners.size() != 1 || !names.contains(partners.get(0).getAgent())) {
                reason[0] = "Jackson routing requires one unbounded queue input per synchronized event.";
                return null;
            }
            String target = partners.get(0).getAgent();
            String action = partners.get(0).getAction();
            AgentRecord queue = snapshot.agent(target);
            if (!queue.getQueueInfo().arrivals.contains(action)) {
                reason[0] = "Jackson routing can only target declared queue arrivals.";
                return null;
            }
            Endpoint active = s.getActive();
            if (names.contains(active.getAgent())
                    && !snapshot.agent(active.getAgent()).getQueueInfo().routes.containsKey(active.getAction())) {
                reason[0] = "Jackson routing can only synchronize declared queue departures.";
                return null;
            }
            sync.put(active, target);
        }
        reason[0] = "";
        return new Recognized(queues, sources, sync);
    }

    public static LalMamResult solveComposition(Composition model, long maxStates) {
        return solve(model.getModel(), Boolean.TRUE.equals(model.getSourceTruncated()), maxStates);
    }

    public static LalMamResult solve(LalModel snapshot, boolean truncated, long maxStates) {
        LalCore.validateModel(snapshot, true);
        String[] reason = new String[1];
        Recognized rec = recognize(snapshot, reason);
        if (rec == null) throw refuse("Model", reason[0]);
        if (maxStates <= 0) throw new IllegalArgumentException("lal_max_states must be a positive integer");
        List<AgentRecord> queues = rec.queues;
        Map<String, Integer> index = new HashMap<String, Integer>();
        for (int i = 0; i < queues.size(); i++) index.put(queues.get(i).getName(), i);
        int n = queues.size();
        if (n > 512) throw refuse("StateSpace", "Jackson traffic system exceeds 512 queues.");
        double[] external = new double[n];
        LinkedHashMap<Endpoint, Double> sourceRates = new LinkedHashMap<Endpoint, Double>();
        for (AgentRecord agent : rec.sources) {
            for (Transition t : agent.getTransitions()) {
                Endpoint e = new Endpoint(agent.getName(), t.getAction());
                Double v = sourceRates.get(e);
                sourceRates.put(e, (v == null ? 0.0 : v) + t.getValue());
            }
        }
        for (Map.Entry<Endpoint, Double> e : sourceRates.entrySet()) {
            String target = rec.sync.get(e.getKey());
            if (target != null) external[index.get(target)] += e.getValue();
        }
        double[][] routing = new double[n][n];
        for (int i = 0; i < n; i++) {
            AgentRecord q = queues.get(i);
            for (Map.Entry<String, Double> r : q.getQueueInfo().routes.entrySet()) {
                String target = rec.sync.get(new Endpoint(q.getName(), r.getKey()));
                if (target != null) routing[i][index.get(target)] += r.getValue();
            }
        }
        if (spectralRadius(routing) >= 1 - 1e-12) {
            throw refuse("Stability", "Jackson routing must be open, with every job eventually departing.");
        }
        double[] rates;
        try {
            rates = LalMamNum.solve(sub(eye(n), transpose(routing)), external);
        } catch (ArithmeticException exc) {
            throw refuse("Numerical", "Jackson traffic equations are singular.", exc);
        }
        double[] back = mv(transpose(routing), rates);
        double residual = 0;
        for (int i = 0; i < n; i++) residual = Math.max(residual, Math.abs(rates[i] - external[i] - back[i]));
        double maxRate = Double.NEGATIVE_INFINITY;
        for (double r : rates) maxRate = Math.max(maxRate, r);
        if (!allFinite(rates) || min(rates) < -1e-10 || residual > 1e-8 * Math.max(1.0, maxRate)) {
            throw refuse("Numerical", "Jackson traffic equations produced invalid rates.");
        }
        for (int i = 0; i < n; i++) rates[i] = Math.max(rates[i], 0);
        Map<String, Double> queueMeans = new LinkedHashMap<String, Double>();
        Map<String, List<Double>> probs = new HashMap<String, List<Double>>();
        Map<String, Double> tails = new HashMap<String, Double>();
        for (int i = 0; i < n; i++) {
            AgentRecord q = queues.get(i);
            double rate = rates[i];
            double mu = q.getQueueInfo().serviceRate;
            int servers = q.getQueueInfo().servers;
            double rho = rate / (servers * mu);
            if (rho >= 1 - 1e-12) {
                throw refuse("Stability", "Jackson queue " + q.getName() + " is unstable or critically loaded (utilization "
                        + g(rho) + ").");
            }
            if (maxStates < servers + 1) {
                throw refuse("StateSpace", "Jackson display limit must exceed the number of servers.");
            }
            List<Double> probabilities = new ArrayList<Double>();
            double tail, mean;
            if (rate == 0) {
                probabilities.add(1.0);
                tail = 0.0;
                mean = 0.0;
            } else {
                double a = rate / mu;
                double[] logWeights = new double[servers + 1];
                for (int k = 0; k <= servers; k++) logWeights[k] = k * Math.log(a) - Gamma.logGamma(k + 1.0);
                double[] terms = new double[servers + 1];
                for (int k = 0; k < servers; k++) terms[k] = logWeights[k];
                terms[servers] = logWeights[servers] - Math.log1p(-rho);
                double logNorm = logSumExp(terms);
                double pc = Math.exp(logWeights[servers] - logNorm);
                double erlangC = pc / (1 - rho);
                mean = a + erlangC * rho / (1 - rho);
                long displayLimit = Math.min(maxStates, Math.max(1000L, servers + 1L));
                for (int k = 0; k < displayLimit; k++) {
                    double p = k <= servers ? Math.exp(logWeights[k] - logNorm) : pc * Math.pow(rho, k - servers);
                    probabilities.add(p);
                    if (k >= servers && p * rho / (1 - rho) < 1e-10) break;
                }
                tail = probabilities.get(probabilities.size() - 1) * rho / (1 - rho);
            }
            probs.put(q.getName(), probabilities);
            tails.put(q.getName(), tail);
            queueMeans.put(q.getName(), mean);
        }
        LalTable states = new LalTable("Agent", "State", "Probability");
        for (String name : snapshot.agentNames()) {
            if (index.containsKey(name)) {
                List<Double> p = probs.get(name);
                for (int k = 0; k < p.size(); k++) states.addRow(name, "n_" + k, p.get(k));
                states.addRow(name, "n_ge_" + p.size(), tails.get(name));
            } else {
                states.addRow(name, snapshot.agent(name).getStates().get(0), 1.0);
            }
        }
        Map<String, Double> actionRates = new HashMap<String, Double>();
        for (Map.Entry<Endpoint, Double> e : sourceRates.entrySet()) actionRates.put(e.getKey().label(), e.getValue());
        for (int i = 0; i < n; i++) {
            AgentRecord q = queues.get(i);
            for (Map.Entry<String, Double> r : q.getQueueInfo().routes.entrySet()) {
                actionRates.put(q.getName() + "." + r.getKey(), rates[i] * r.getValue());
            }
        }
        LinkedHashSet<String> labels = new LinkedHashSet<String>();
        for (String name : snapshot.agentNames()) {
            for (Transition t : snapshot.agent(name).getTransitions()) if (t.isActive()) labels.add(name + "." + t.getAction());
        }
        LalTable actions = new LalTable("Action", "Throughput");
        for (String l : labels) {
            Double v = actionRates.get(l);
            if (v == null) throw new IllegalStateException("Jackson lowering has no rate for action " + l);
            actions.addRow(l, v);
        }
        for (LalTable t : new LalTable[]{states, actions}) {
            t.setAttr("method", "jackson");
            t.setAttr("exact", !truncated);
            t.setAttr("truncated", truncated);
        }
        LalMamResult result = new LalMamResult();
        result.stateTable = states;
        result.actionTable = actions;
        result.queueMeans = queueMeans;
        result.residual = residual;
        result.truncated = truncated;
        result.exact = !truncated;
        result.method = "jackson";
        result.extras.put("routing", routing);
        result.extras.put("residual_kind", "traffic_balance");
        result.extras.put("external_rates", external);
        result.extras.put("queue_rates", rates);
        return result;
    }

    static double logSumExp(double[] x) {
        double mx = Double.NEGATIVE_INFINITY;
        for (double v : x) mx = Math.max(mx, v);
        if (Double.isInfinite(mx)) return mx;
        double s = 0;
        for (double v : x) s += Math.exp(v - mx);
        return mx + Math.log(s);
    }
}
