package jline.solvers.ag.lal;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.Endpoint;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
import jline.lang.lal.MinSync;
import jline.lang.lal.Sync;
import jline.lang.lal.Transition;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

/**
 * Finite LAL mean-field approximation for general atomic synchronizations
 * (Python {@code solver_ag.lal_meanfield}).
 *
 * <p>Joint agent states are approximated by independent local marginals.
 * Event rates are averaged over the other participants, retaining local state
 * dependence and the declared minimum rule. This is not an RCAT certificate.</p>
 */
public final class LalMeanField {
    private LalMeanField() {}

    /** One (rates, marginal) pair of a discrete survival law. */
    static final class Dist {
        final double[] rates;
        final double[] pi;

        Dist(double[] rates, double[] pi) {
            this.rates = rates;
            this.pi = pi;
        }
    }

    /**
     * Expectation of a minimum using products of discrete survival laws
     * (Python {@code expected_min}); {@code cutoff} may be {@code null}.
     */
    static double expectedMin(List<Dist> distributions, Double cutoff) {
        if (cutoff != null && cutoff <= 0) return 0.0;
        if (distributions.isEmpty()) return cutoff != null ? cutoff : 0.0;
        TreeSet<Double> values = new TreeSet<Double>();
        for (Dist d : distributions) for (double x : d.rates) if (x > 0) values.add(x);
        if (cutoff != null) {
            TreeSet<Double> kept = new TreeSet<Double>();
            for (double v : values) if (v < cutoff) kept.add(v);
            kept.add(cutoff);
            values = kept;
        }
        double last = 0.0, total = 0.0;
        for (double point : values) {
            double probability = 1.0;
            for (Dist d : distributions) {
                double s = 0;
                for (int j = 0; j < d.rates.length; j++) if (d.rates[j] >= point) s += d.pi[j];
                probability *= s;
            }
            total += (point - last) * probability;
            last = point;
        }
        return total;
    }

    /** Agent index, per-state totals and row-normalised probability of one endpoint. */
    static final class Block {
        final int agent;
        final double[] totals;
        final double[][] probability;

        Block(int agent, double[] totals, double[][] probability) {
            this.agent = agent;
            this.totals = totals;
            this.probability = probability;
        }
    }

    static Block matrix(List<AgentRecord> agents, Map<String, Integer> names, List<Map<String, Integer>> indexes,
                        Endpoint endpoint, boolean active) {
        int i = names.get(endpoint.getAgent());
        int n = agents.get(i).getStates().size();
        double[][] block = new double[n][n];
        for (Transition t : agents.get(i).getTransitions()) {
            if ((active ? t.isActive() : t.isPassive()) && t.getAction().equals(endpoint.getAction())) {
                block[indexes.get(i).get(t.getSource())][indexes.get(i).get(t.getTarget())] += t.getValue();
            }
        }
        double[] totals = new double[n];
        double[][] probability = new double[n][n];
        for (int r = 0; r < n; r++) {
            for (int c = 0; c < n; c++) totals[r] += block[r][c];
            if (totals[r] > 0) for (int c = 0; c < n; c++) probability[r][c] = block[r][c] / totals[r];
        }
        return new Block(i, totals, probability);
    }

    /** Active and passive participants of each event label, as in the Python {@code events} map. */
    static Map<String, List<Block>[]> events(LalModel snapshot, List<AgentRecord> agents, Map<String, Integer> names,
                                             List<Map<String, Integer>> indexes) {
        Map<Endpoint, List<Endpoint>> ordinary = new HashMap<Endpoint, List<Endpoint>>();
        for (Sync s : snapshot.getSyncs()) ordinary.put(s.getActive(), s.getPassives());
        Set<Endpoint> minMembers = new HashSet<Endpoint>();
        for (MinSync m : snapshot.getMinSyncs()) minMembers.addAll(m.getActives());
        Map<String, List<Block>[]> events = new LinkedHashMap<String, List<Block>[]>();
        for (AgentRecord agent : agents) {
            for (String action : LalAgUtil.activeActions(agent)) {
                Endpoint endpoint = new Endpoint(agent.getName(), action);
                if (minMembers.contains(endpoint)) continue;
                List<Block> act = new ArrayList<Block>();
                act.add(matrix(agents, names, indexes, endpoint, true));
                List<Block> pas = new ArrayList<Block>();
                List<Endpoint> ps = ordinary.get(endpoint);
                if (ps != null) for (Endpoint p : ps) pas.add(matrix(agents, names, indexes, p, false));
                events.put(agent.getName() + "." + action, pair(act, pas));
            }
        }
        for (MinSync m : snapshot.getMinSyncs()) {
            String label = m.getActives().get(0).label();
            List<Block> act = new ArrayList<Block>();
            for (Endpoint e : m.getActives()) act.add(matrix(agents, names, indexes, e, true));
            List<Block> pas = new ArrayList<Block>();
            for (Endpoint e : m.getPassives()) pas.add(matrix(agents, names, indexes, e, false));
            events.put(label, pair(act, pas));
        }
        return events;
    }

    @SuppressWarnings("unchecked")
    private static List<Block>[] pair(List<Block> a, List<Block> p) {
        return (List<Block>[]) new List[]{a, p};
    }

    private static final class Local {
        final List<double[]> marginals;
        final Map<String, Double> throughputs;

        Local(List<double[]> marginals, Map<String, Double> throughputs) {
            this.marginals = marginals;
            this.throughputs = throughputs;
        }
    }

    private static Local localSolve(List<AgentRecord> agents, List<String> labels, Map<String, List<Block>[]> events,
                                    List<double[]> marginals) {
        List<double[][]> blocks = new ArrayList<double[][]>();
        for (AgentRecord agent : agents) {
            int n = agent.getStates().size();
            blocks.add(new double[n][n]);
        }
        Map<String, Double> throughputs = new HashMap<String, Double>();
        for (String label : labels) {
            List<Block> active = events.get(label)[0];
            List<Block> passive = events.get(label)[1];
            List<Dist> distributions = new ArrayList<Dist>();
            for (Block b : active) distributions.add(new Dist(b.totals, marginals.get(b.agent)));
            double activeRate = expectedMin(distributions, null);
            double[] enabled = new double[passive.size()];
            double prodEnabled = 1.0;
            for (int p = 0; p < passive.size(); p++) {
                Block b = passive.get(p);
                double s = 0;
                for (int j = 0; j < b.totals.length; j++) if (b.totals[j] > 0) s += marginals.get(b.agent)[j];
                enabled[p] = s;
                prodEnabled *= s;
            }
            throughputs.put(label, activeRate * prodEnabled);
            for (int a = 0; a < active.size(); a++) {
                Block b = active.get(a);
                List<Dist> others = new ArrayList<Dist>(distributions);
                others.remove(a);
                double[][] target = blocks.get(b.agent);
                for (int r = 0; r < b.totals.length; r++) {
                    double factor = expectedMin(others, b.totals[r]) * prodEnabled;
                    for (int c = 0; c < b.totals.length; c++) target[r][c] += factor * b.probability[r][c];
                }
            }
            for (int p = 0; p < passive.size(); p++) {
                Block b = passive.get(p);
                double otherEnabled = 1.0;
                for (int q = 0; q < enabled.length; q++) if (q != p) otherEnabled *= enabled[q];
                double[][] target = blocks.get(b.agent);
                for (int r = 0; r < b.totals.length; r++) {
                    double factor = (b.totals[r] > 0 ? 1.0 : 0.0) * activeRate * otherEnabled;
                    for (int c = 0; c < b.totals.length; c++) target[r][c] += factor * b.probability[r][c];
                }
            }
        }
        List<double[]> updated = new ArrayList<double[]>();
        for (int i = 0; i < blocks.size(); i++) {
            double[][] off = blocks.get(i);
            for (int r = 0; r < off.length; r++) off[r][r] = 0.0;
            if (LalAgUtil.sccCount(off) != 1) {
                throw new LineUnsupportedException(ErrorId.unsupported("ReducibleCTMC"),
                        "Mean-field local chain for " + agents.get(i).getName()
                                + " is reducible; the stationary approximation is not uniquely determined.");
            }
            updated.add(LalAgUtil.stationary(off));
        }
        return new Local(updated, throughputs);
    }

    /** Python {@code solve_composition(model, tol=, max_iter=, damping=.5)}. */
    public static LalAGResult solveComposition(Composition model, double tol, int maxIter) {
        return solveComposition(model, tol, maxIter, 0.5);
    }

    public static LalAGResult solveComposition(Composition model, double tol, int maxIter, double damping) {
        LalModel snapshot = model.getModel();
        LalCore.validateModel(snapshot);
        if (Double.isNaN(tol) || Double.isInfinite(tol) || tol <= 0 || maxIter <= 0) {
            throw new IllegalArgumentException("Mean-field tolerance and maximum iterations must be positive");
        }
        List<AgentRecord> agents = new ArrayList<AgentRecord>(snapshot.getAgents().values());
        Map<String, Integer> names = new HashMap<String, Integer>();
        List<Map<String, Integer>> indexes = new ArrayList<Map<String, Integer>>();
        for (int k = 0; k < agents.size(); k++) {
            names.put(agents.get(k).getName(), k);
            indexes.add(LalAgUtil.stateIndex(agents.get(k)));
        }
        List<String> labels = LalCore.eventKernel(snapshot).getLabels();
        Map<String, List<Block>[]> events = events(snapshot, agents, names, indexes);
        List<double[]> marginals = new ArrayList<double[]>();
        for (AgentRecord agent : agents) {
            double[] m = new double[agent.getStates().size()];
            Arrays.fill(m, 1.0 / m.length);
            marginals.add(m);
        }
        boolean converged = false;
        double residual = Double.POSITIVE_INFINITY;
        int iteration = 0;
        for (iteration = 1; iteration <= maxIter; iteration++) {
            List<double[]> updated = localSolve(agents, labels, events, marginals).marginals;
            residual = Double.NEGATIVE_INFINITY;
            for (int k = 0; k < updated.size(); k++) residual = Math.max(residual, LalRcat.l1(updated.get(k), marginals.get(k)));
            if (residual <= tol) {
                converged = true;
                break;
            }
            List<double[]> next = new ArrayList<double[]>();
            for (int k = 0; k < updated.size(); k++) {
                double[] old = marginals.get(k), nw = updated.get(k), v = new double[old.length];
                for (int j = 0; j < v.length; j++) v[j] = (1 - damping) * old[j] + damping * nw[j];
                next.add(v);
            }
            marginals = next;
        }
        if (iteration > maxIter) iteration = maxIter;
        Map<String, Double> throughputs = localSolve(agents, labels, events, marginals).throughputs;
        LalTable stateTable = new LalTable("Agent", "State", "Probability");
        for (int k = 0; k < agents.size(); k++) {
            AgentRecord agent = agents.get(k);
            for (int j = 0; j < agent.getStates().size(); j++) stateTable.addRow(agent.getName(), agent.getStates().get(j), marginals.get(k)[j]);
        }
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (String label : labels) actionTable.addRow(label, throughputs.get(label));
        for (LalTable t : new LalTable[]{stateTable, actionTable}) {
            t.setAttr("method", "meanfield");
            t.setAttr("exact", false);
            t.setAttr("converged", converged);
            t.setAttr("fixed_point_residual", residual);
            t.setAttr("product_form_certified", false);
        }
        LalAGResult result = LalAGResult.withDiagnostics();
        result.diagnostics.put("product_form_certified", false);
        result.diagnostics.put("fixed_point_residual", residual);
        result.diagnostics.put("approximation", "independent local marginals");
        result.diagnostics.put("damping", damping);
        result.diagnostics.put("certificate_reason", "Mean-field independence is an approximation, not an RCAT proof.");
        result.stateTable = stateTable;
        result.actionTable = actionTable;
        result.iterations = iteration;
        result.converged = converged;
        result.residual = residual;
        result.method = "meanfield";
        result.exact = false;
        return result;
    }
}
