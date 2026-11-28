package jline.solvers.ag.lal;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.Endpoint;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalCtmc;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
import jline.lang.lal.Sync;
import jline.lang.lal.Transition;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Finite-agent RCAT fixed-point approximations for LAL compositions (Python
 * {@code solver_ag.lal_rcat}).
 *
 * <p>The result is an approximation unless the additional product-form
 * conditions are established by {@link #certifyResult}. Passive actions must be
 * enabled in every local state.</p>
 */
public final class LalRcat {
    private LalRcat() {}

    /**
     * Check the decomposition constraints without building a global state
     * space; {@code null} when supported, else the reason.
     */
    public static String structuralSupport(LalModel snapshot, String method) {
        LalCore.validateModel(snapshot);
        LalAgUtil.Lowered lowered = LalAgUtil.lowerMinimum(snapshot);
        if (lowered.model == null) return lowered.reason;
        LalModel model = lowered.model;
        for (Sync sync : model.getSyncs()) {
            for (Endpoint p : sync.getPassives()) {
                AgentRecord agent = model.agent(p.getAgent());
                java.util.Set<String> enabled = new java.util.HashSet<String>();
                for (Transition t : agent.getTransitions()) {
                    if (t.isPassive() && t.getAction().equals(p.getAction()) && t.getValue() > 0) enabled.add(t.getSource());
                }
                for (String state : agent.getStates()) {
                    if (!enabled.contains(state)) {
                        return "SolverAG LAL " + method + " requires " + p.getAgent() + "." + p.getAction()
                                + " to be enabled in every state; use the finite CTMC path for blocking interactions.";
                    }
                }
            }
        }
        for (AgentRecord agent : model.getAgents().values()) {
            Map<String, Integer> index = LalAgUtil.stateIndex(agent);
            int n = agent.getStates().size();
            double[][] graph = new double[n][n];
            for (Transition t : agent.getTransitions()) {
                if (t.getValue() > 0 && !t.getSource().equals(t.getTarget())) graph[index.get(t.getSource())][index.get(t.getTarget())] = 1;
            }
            if (LalAgUtil.sccCount(graph) != 1) {
                return "SolverAG LAL " + method + " requires an irreducible isolated agent; "
                        + agent.getName() + " is structurally reducible.";
            }
        }
        return null;
    }

    /** The certificate's conservative structural prerequisites; {@code null} when met. */
    public static String certificateSupport(LalModel snapshot) {
        LalAgUtil.Lowered lowered = LalAgUtil.lowerMinimum(snapshot);
        if (lowered.model == null) return lowered.reason;
        LalModel model = lowered.model;
        List<AgentRecord> agents = new ArrayList<AgentRecord>(model.getAgents().values());
        boolean tooBig = model.getSyncs().size() > 12;
        for (AgentRecord a : agents) if (a.getStates().size() > 12) tooBig = true;
        if (tooBig) return "Certificate supports at most 12 actions and 12 states per finite agent.";
        Set<Endpoint> synced = LalAgUtil.activeSynced(model);
        for (AgentRecord agent : agents) {
            Map<String, Integer> index = LalAgUtil.stateIndex(agent);
            int n = agent.getStates().size();
            double[][] graph = new double[n][n];
            for (Transition t : agent.getTransitions()) {
                if (t.isActive() && !synced.contains(new Endpoint(agent.getName(), t.getAction()))
                        && !t.getSource().equals(t.getTarget()) && t.getValue() > 0) {
                    graph[index.get(t.getSource())][index.get(t.getTarget())] = 1;
                }
            }
            if (LalAgUtil.sccCount(graph) != 1) {
                double prod = 1;
                for (AgentRecord a : agents) prod *= a.getStates().size();
                if (prod > 10000) {
                    return "Autonomous transitions are not irreducible and full reachability "
                            + "exceeds the 10000-state certificate limit.";
                }
            }
        }
        return null;
    }

    private static final class Action {
        final int active;
        final List<Integer> passiveAgents = new ArrayList<Integer>();
        final List<double[][]> passiveMatrices = new ArrayList<double[][]>();
        final double[][] activeMatrix;
        final String label;

        Action(int active, double[][] activeMatrix, String label) {
            this.active = active;
            this.activeMatrix = activeMatrix;
            this.label = label;
        }
    }

    /** Finite-agent INAP / INAPRC reversed-rate fixed point (Python {@code solve_composition}). */
    public static LalAGResult solveComposition(Composition model, double tol, int maxIter, String method) {
        final LalModel original = model.getModel();
        LalCore.validateModel(original);
        if (!"inap".equals(method) && !"inaprc".equals(method)) {
            throw new IllegalArgumentException("finite LAL RCAT method must be inap or inaprc");
        }
        String reason = structuralSupport(original, method);
        if (reason != null) throw new LineUnsupportedException(ErrorId.unsupported("Synchronization"), reason);
        LalAgUtil.Lowered lowered = LalAgUtil.lowerMinimum(original);
        LalModel snapshot = lowered.model;
        List<Map<String, Object>> transformations = lowered.transformations;
        Map<String, String> renames = LalAgUtil.renames(transformations);
        if (Double.isNaN(tol) || Double.isInfinite(tol) || tol <= 0 || maxIter <= 0) {
            throw new IllegalArgumentException("RCAT tolerance and maximum iterations must be positive");
        }
        final List<AgentRecord> agents = new ArrayList<AgentRecord>(snapshot.getAgents().values());
        Map<String, Integer> names = new HashMap<String, Integer>();
        List<Map<String, Integer>> indexes = new ArrayList<Map<String, Integer>>();
        for (int k = 0; k < agents.size(); k++) {
            names.put(agents.get(k).getName(), k);
            indexes.add(LalAgUtil.stateIndex(agents.get(k)));
        }
        Set<Endpoint> activeSynced = LalAgUtil.activeSynced(snapshot);
        final List<double[][]> local = new ArrayList<double[][]>();
        for (int k = 0; k < agents.size(); k++) {
            AgentRecord agent = agents.get(k);
            int n = agent.getStates().size();
            double[][] m = new double[n][n];
            for (Transition t : agent.getTransitions()) {
                if (t.isActive() && !activeSynced.contains(new Endpoint(agent.getName(), t.getAction()))) {
                    m[indexes.get(k).get(t.getSource())][indexes.get(k).get(t.getTarget())] += t.getValue();
                }
            }
            local.add(m);
        }
        final List<Action> actions = new ArrayList<Action>();
        for (Sync sync : snapshot.getSyncs()) {
            String aname = sync.getActive().getAgent(), alabel = sync.getActive().getAction();
            int ai = names.get(aname);
            int na = agents.get(ai).getStates().size();
            double[][] active = new double[na][na];
            for (Transition t : agents.get(ai).getTransitions()) {
                if (t.isActive() && t.getAction().equals(alabel)) {
                    active[indexes.get(ai).get(t.getSource())][indexes.get(ai).get(t.getTarget())] += t.getValue();
                }
            }
            String label = aname + "." + alabel;
            Action action = new Action(ai, active, LalAgUtil.rename(renames, label));
            for (Endpoint p : sync.getPassives()) {
                int pi = names.get(p.getAgent());
                int np = agents.get(pi).getStates().size();
                double[][] matrix = new double[np][np];
                for (Transition t : agents.get(pi).getTransitions()) {
                    if (t.isPassive() && t.getAction().equals(p.getAction())) {
                        matrix[indexes.get(pi).get(t.getSource())][indexes.get(pi).get(t.getTarget())] += t.getValue();
                    }
                }
                for (int i = 0; i < np; i++) {
                    double total = 0;
                    for (int j = 0; j < np; j++) total += matrix[i][j];
                    if (total <= 0) {
                        throw new LineUnsupportedException(ErrorId.unsupported("Blocking"),
                                p.getAgent() + "." + p.getAction() + " must be enabled in every state.");
                    }
                    for (int j = 0; j < np; j++) matrix[i][j] /= total;
                }
                action.passiveAgents.add(pi);
                action.passiveMatrices.add(matrix);
            }
            actions.add(action);
        }

        double[] rates = new double[actions.size()];
        Arrays.fill(rates, 1.0);
        boolean converged = actions.isEmpty();
        int iterations = 0;
        double diff = 0.0;
        List<double[]> marginals = stationary(local, actions, agents, rates, method);
        if (!actions.isEmpty()) {
            for (iterations = 1; iterations <= maxIter; iterations++) {
                double[] newRates = new double[actions.size()];
                for (int a = 0; a < actions.size(); a++) {
                    Action action = actions.get(a);
                    double[] incoming = vecMat(marginals.get(action.active), action.activeMatrix);
                    if ("inaprc".equals(method)) {
                        double s = 0;
                        for (double v : incoming) s += v;
                        newRates[a] = s;
                    } else {
                        double[] pi = marginals.get(action.active);
                        double s = 0;
                        int count = 0;
                        for (int j = 0; j < incoming.length; j++) {
                            double col = 0;
                            for (double[] row : action.activeMatrix) col += row[j];
                            if (col > 0 && pi[j] > 0 && incoming[j] > 0) {
                                s += incoming[j] / pi[j];
                                count++;
                            }
                        }
                        newRates[a] = count > 0 ? s / count : 0.0;
                    }
                }
                List<double[]> next = stationary(local, actions, agents, newRates, method);
                double d = 0;
                for (int a = 0; a < rates.length; a++) d = Math.max(d, Math.abs(newRates[a] - rates[a]));
                double dm = Double.NEGATIVE_INFINITY;
                for (int k = 0; k < next.size(); k++) dm = Math.max(dm, l1(next.get(k), marginals.get(k)));
                diff = Math.max(d, dm);
                rates = newRates;
                marginals = next;
                if (diff <= tol) {
                    converged = true;
                    break;
                }
            }
            if (iterations > maxIter) iterations = maxIter;
        }
        double residual = 0.0;
        for (int a = 0; a < actions.size(); a++) {
            Action action = actions.get(a);
            double[] pi = marginals.get(action.active);
            double[] incoming = vecMat(pi, action.activeMatrix);
            double r = 0;
            for (int j = 0; j < pi.length; j++) r += Math.abs(incoming[j] - rates[a] * pi[j]);
            residual = Math.max(residual, r);
        }
        List<Map<String, Object>> actionDiagnostics = new ArrayList<Map<String, Object>>();
        boolean pairwise = true;
        for (int a = 0; a < actions.size(); a++) {
            Action action = actions.get(a);
            double[] pi = marginals.get(action.active);
            double[] incoming = vecMat(pi, action.activeMatrix);
            double[] byState = new double[pi.length];
            boolean finite = true;
            double res = 0;
            for (int j = 0; j < pi.length; j++) {
                byState[j] = pi[j] > 0 ? incoming[j] / pi[j] : Double.NaN;
                if (Double.isNaN(byState[j]) || Double.isInfinite(byState[j])) finite = false;
                else res = Math.max(res, Math.abs(byState[j] - rates[a]));
            }
            List<String> passiveAgents = new ArrayList<String>();
            for (int pi2 : action.passiveAgents) passiveAgents.add(agents.get(pi2).getName());
            if (action.passiveAgents.size() != 1) pairwise = false;
            Map<String, Object> d = new LinkedHashMap<String, Object>();
            d.put("action", action.label);
            d.put("active_agent", agents.get(action.active).getName());
            d.put("passive_agent", action.passiveAgents.size() == 1 ? passiveAgents.get(0) : null);
            d.put("passive_agents", passiveAgents);
            d.put("effective_rate", rates[a]);
            d.put("reversed_rates_by_state", byState);
            d.put("reversed_rate_residual", finite ? res : Double.POSITIVE_INFINITY);
            actionDiagnostics.add(d);
        }
        Map<String, Object> autonomousIrreducible = new LinkedHashMap<String, Object>();
        for (int k = 0; k < local.size(); k++) {
            autonomousIrreducible.put(agents.get(k).getName(), LalAgUtil.sccCount(LalAgUtil.offDiagonal(local.get(k))) == 1);
        }
        LalAGResult result = LalAGResult.withDiagnostics();
        Map<String, Object> structural = new LinkedHashMap<String, Object>();
        structural.put("pairwise", pairwise);
        // Both hold whenever this point is reached: structuralSupport refused
        // the model above otherwise, so they record that gate.
        structural.put("passive_always_enabled", true);
        structural.put("isolated_agents_irreducible", true);
        result.diagnostics.put("structural_conditions", structural);
        result.diagnostics.put("transformations", transformations);
        result.diagnostics.put("autonomous_irreducible", autonomousIrreducible);
        result.diagnostics.put("actions", actionDiagnostics);
        result.diagnostics.put("fixed_point_change", diff);
        result.diagnostics.put("product_form_certified", false);
        result.diagnostics.put("certificate_reason",
                "Numerical residuals alone do not establish all product-form conditions or global uniqueness.");
        LalTable stateTable = new LalTable("Agent", "State", "Probability");
        for (int k = 0; k < agents.size(); k++) {
            AgentRecord agent = agents.get(k);
            for (int j = 0; j < agent.getStates().size(); j++) stateTable.addRow(agent.getName(), agent.getStates().get(j), marginals.get(k)[j]);
        }
        Map<String, Double> rowsByLabel = new HashMap<String, Double>();
        for (int k = 0; k < agents.size(); k++) {
            AgentRecord agent = agents.get(k);
            for (String label : LalAgUtil.activeActions(agent)) {
                double rate = 0;
                for (Transition t : agent.getTransitions()) {
                    if (t.isActive() && t.getAction().equals(label)) rate += marginals.get(k)[indexes.get(k).get(t.getSource())] * t.getValue();
                }
                String name = agent.getName() + "." + label;
                rowsByLabel.put(LalAgUtil.rename(renames, name), rate);
            }
        }
        LalTable actionTable = orderedActionTable(LalCore.eventKernel(original).getLabels(), rowsByLabel);
        for (LalTable table : new LalTable[]{stateTable, actionTable}) {
            table.setAttr("method", method);
            table.setAttr("exact", false);
            table.setAttr("converged", converged);
            table.setAttr("rcat_residual", residual);
            table.setAttr("product_form_certified", false);
        }
        result.stateTable = stateTable;
        result.actionTable = actionTable;
        result.reversedRates = rates;
        result.rcatResidual = residual;
        result.iterations = iterations;
        result.converged = converged;
        result.method = method;
        result.exact = false;
        return result;
    }

    /**
     * The Action/Throughput table in the order of {@code labels}, reading each throughput from
     * {@code throughputs}. A label with no throughput raises, as the Python
     * {@code rows_by_label[label]} lookup raises {@code KeyError}, instead of writing a null
     * throughput. Internal to the RCAT solver; public only so the regression test can reach it.
     */
    public static LalTable orderedActionTable(List<String> labels, Map<String, Double> throughputs) {
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (String label : labels) {
            Double v = throughputs.get(label);
            if (v == null) throw new IllegalStateException("KeyError: '" + label + "'");
            actionTable.addRow(label, v);
        }
        return actionTable;
    }

    private static List<double[]> stationary(List<double[][]> local, List<Action> actions, List<AgentRecord> agents,
                                             double[] rates, String method) {
        List<double[]> results = new ArrayList<double[]>();
        for (int k = 0; k < local.size(); k++) {
            double[][] base = local.get(k);
            int n = base.length;
            double[][] off = new double[n][];
            for (int i = 0; i < n; i++) off[i] = base[i].clone();
            for (int a = 0; a < actions.size(); a++) {
                Action action = actions.get(a);
                if (action.active == k) add(off, action.activeMatrix, 1.0);
                for (int p = 0; p < action.passiveAgents.size(); p++) {
                    if (action.passiveAgents.get(p) == k) add(off, action.passiveMatrices.get(p), rates[a]);
                }
            }
            for (int i = 0; i < n; i++) off[i][i] = 0.0;
            if (LalAgUtil.sccCount(off) != 1) {
                throw new LineUnsupportedException(ErrorId.unsupported("ReducibleCTMC"),
                        "SolverAG LAL " + method + " requires an irreducible isolated agent; "
                                + agents.get(k).getName() + " is reducible.");
            }
            results.add(LalAgUtil.stationary(off));
        }
        return results;
    }

    private static void add(double[][] target, double[][] m, double scale) {
        for (int i = 0; i < target.length; i++) for (int j = 0; j < target.length; j++) target[i][j] += scale * m[i][j];
    }

    static double[] vecMat(double[] v, double[][] m) {
        int n = m.length == 0 ? 0 : m[0].length;
        double[] out = new double[n];
        for (int i = 0; i < v.length; i++) {
            if (v[i] == 0) continue;
            for (int j = 0; j < n; j++) out[j] += v[i] * m[i][j];
        }
        return out;
    }

    static double l1(double[] a, double[] b) {
        double s = 0;
        for (int i = 0; i < a.length; i++) s += Math.abs(a[i] - b[i]);
        return s;
    }

    /**
     * Replace an approximate solution with an exactly verified RCAT solution
     * (Python {@code certify_result}); {@code null} when certified, else the reason.
     */
    @SuppressWarnings("unchecked")
    public static String certifyResult(Composition model, LalAGResult result, double tol) {
        if (!result.converged) return "The reversed-rate fixed point did not converge.";
        LalAgUtil.Lowered lowered = LalAgUtil.lowerMinimum(model.getModel());
        if (lowered.model == null) return lowered.reason;
        LalModel snapshot = lowered.model;
        LalCertificate.Outcome outcome = LalCertificate.certify(snapshot, result.reversedRates, tol);
        if (outcome.proof == null) return outcome.reason;
        List<AgentRecord> agents = new ArrayList<AgentRecord>(snapshot.getAgents().values());
        LalRational[] rates = outcome.proof.rates;
        List<LalRational[]> marginals = outcome.proof.marginals;
        double[] reversed = new double[rates.length];
        for (int i = 0; i < rates.length; i++) reversed[i] = rates[i].doubleValue();
        result.reversedRates = reversed;
        LalTable oldState = result.stateTable;
        LalTable stateTable = new LalTable(oldState.getColumns());
        int row = 0;
        for (LalRational[] marginal : marginals) {
            for (LalRational value : marginal) {
                stateTable.addRow(oldState.get(row, "Agent"), oldState.get(row, "State"), value.doubleValue());
                row++;
            }
        }
        Map<String, String> renames = LalAgUtil.renames((List<Map<String, Object>>) result.diagnostics.get("transformations"));
        Map<String, Double> throughputs = new HashMap<String, Double>();
        for (int k = 0; k < agents.size(); k++) {
            AgentRecord agent = agents.get(k);
            Map<String, Integer> index = LalAgUtil.stateIndex(agent);
            for (String label : LalAgUtil.activeActions(agent)) {
                LalRational value = LalRational.ZERO;
                for (Transition t : agent.getTransitions()) {
                    if (t.isActive() && t.getAction().equals(label)) {
                        value = value.add(marginals.get(k)[index.get(t.getSource())].multiply(LalRational.fromDouble(t.getValue())));
                    }
                }
                throughputs.put(LalAgUtil.rename(renames, agent.getName() + "." + label), value.doubleValue());
            }
        }
        LalTable oldAction = result.actionTable;
        List<String> oldLabels = new ArrayList<String>();
        for (int r = 0; r < oldAction.size(); r++) oldLabels.add(oldAction.getString(r, "Action"));
        LalTable actionTable = orderedActionTable(oldLabels, throughputs);
        copyAttrs(oldState, stateTable);
        copyAttrs(oldAction, actionTable);
        result.stateTable = stateTable;
        result.actionTable = actionTable;
        result.rcatResidual = 0.0;
        result.exact = true;
        result.method = "rcat";
        result.diagnostics.put("product_form_certified", true);
        result.diagnostics.put("certificate_reason", null);
        result.diagnostics.put("certificate_type", "exact rational local balance");
        result.diagnostics.put("irreducibility_proof", outcome.proof.irreducibility);
        List<String> certificateRates = new ArrayList<String>();
        for (LalRational r : rates) certificateRates.add(r.toString());
        result.diagnostics.put("certificate_rates", certificateRates);
        List<Map<String, Object>> actions = (List<Map<String, Object>>) result.diagnostics.get("actions");
        for (int a = 0; a < Math.min(actions.size(), rates.length); a++) {
            Map<String, Object> action = actions.get(a);
            double rate = rates[a].doubleValue();
            action.put("effective_rate", rate);
            double[] old = (double[]) action.get("reversed_rates_by_state");
            double[] filled = new double[old.length];
            Arrays.fill(filled, rate);
            action.put("reversed_rates_by_state", filled);
            action.put("reversed_rate_residual", 0.0);
        }
        for (LalTable table : new LalTable[]{stateTable, actionTable}) {
            table.setAttr("method", "rcat");
            table.setAttr("exact", true);
            table.setAttr("product_form_certified", true);
            table.setAttr("rcat_residual", 0.0);
        }
        return null;
    }

    static void copyAttrs(LalTable from, LalTable to) {
        for (Map.Entry<String, Object> e : from.getAttrs().entrySet()) to.setAttr(e.getKey(), e.getValue());
    }

    /**
     * Numerically compare the product of agent marginals with the exact finite
     * CTMC (Python {@code compare_with_ctmc}). {@code max_probability_error},
     * {@code total_variation} and {@code generator_residual} compare the product
     * CONDITIONED on the reachable states. Conditioning can hide product mass on
     * states the CTMC never reaches, so that mass is reported separately as
     * {@code unreachable_product_mass}, and {@code unconditioned_total_variation}
     * compares the raw product, counting the unreachable mass as error.
     */
    @SuppressWarnings("unchecked")
    public static Map<String, Object> compareWithCtmc(Composition model, LalAGResult result, Integer maxStates) {
        if (maxStates != null && maxStates <= 0) {
            throw new IllegalArgumentException("max_states must be None or a positive integer");
        }
        LalCtmc.Result exact = LalCtmc.solveComposition(model, maxStates == null ? null : Long.valueOf(maxStates));
        List<String> agents = model.getModel().agentNames();
        Map<String, Double> marginals = keyed(result.stateTable);
        List<Map<String, Object>> groups = result.diagnostics == null ? null
                : (List<Map<String, Object>>) result.diagnostics.get("group_distributions");
        int n = exact.states.size();
        double[] product = new double[n];
        if (groups != null) {
            Map<String, Integer> index = new HashMap<String, Integer>();
            for (int i = 0; i < agents.size(); i++) index.put(agents.get(i), i);
            List<int[]> positions = new ArrayList<int[]>();
            List<Map<List<String>, Double>> lookups = new ArrayList<Map<List<String>, Double>>();
            for (Map<String, Object> g : groups) {
                List<String> members = (List<String>) g.get("agents");
                int[] pos = new int[members.size()];
                for (int i = 0; i < pos.length; i++) pos[i] = index.get(members.get(i));
                positions.add(pos);
                List<String[]> states = (List<String[]>) g.get("states");
                double[] probs = (double[]) g.get("probabilities");
                Map<List<String>, Double> lookup = new HashMap<List<String>, Double>();
                for (int s = 0; s < states.size(); s++) lookup.put(Arrays.asList(states.get(s)), probs[s]);
                lookups.add(lookup);
            }
            for (int s = 0; s < n; s++) {
                String[] state = exact.states.get(s);
                double p = 1;
                for (int g = 0; g < positions.size(); g++) {
                    int[] pos = positions.get(g);
                    String[] sub = new String[pos.length];
                    for (int i = 0; i < pos.length; i++) sub[i] = state[pos[i]];
                    Double v = lookups.get(g).get(Arrays.asList(sub));
                    p *= v == null ? 0.0 : v;
                }
                product[s] = p;
            }
        } else {
            for (int s = 0; s < n; s++) {
                String[] state = exact.states.get(s);
                double p = 1;
                for (int i = 0; i < agents.size(); i++) p *= marginals.get(agents.get(i) + "\u0000" + state[i]);
                product[s] = p;
            }
        }
        double mass = 0;
        for (double v : product) mass += v;
        if (Double.isNaN(mass) || Double.isInfinite(mass)) {
            throw new IllegalArgumentException("The product of agent marginals is not finite on the reachable states");
        }
        // The marginals (or group distributions) each sum to one, so the product
        // has unit mass over the full product space; what is missing here sits
        // on unreachable states.
        double unreachable = Math.max(0.0, 1.0 - mass);
        double rawSumDiff = 0;
        for (int s = 0; s < n; s++) rawSumDiff += Math.abs(product[s] - exact.probabilities[s]);
        double unconditionedTv = (rawSumDiff + unreachable) / 2;
        if (mass <= 0) {
            throw new IllegalArgumentException("The product of agent marginals has no mass on the reachable states");
        }
        // The errors below compare the product CONDITIONED on the reachable
        // states; the mass conditioning hides is reported separately.
        for (int s = 0; s < n; s++) product[s] /= mass;
        double maxDiff = 0, sumDiff = 0;
        for (int s = 0; s < n; s++) {
            double d = Math.abs(product[s] - exact.probabilities[s]);
            maxDiff = Math.max(maxDiff, d);
            sumDiff += d;
        }
        double[][] q = exact.compiled.generatorArray();
        double genResidual = 0;
        for (int j = 0; j < n; j++) {
            double s = 0;
            for (int i = 0; i < n; i++) s += product[i] * q[i][j];
            genResidual += Math.abs(s);
        }
        Map<String, Double> exactMarginals = keyed(exact.stateTable);
        double marginalError = maxAbsDiff(marginals, exactMarginals);
        Map<String, Double> approxActions = new LinkedHashMap<String, Double>();
        for (int r = 0; r < result.actionTable.size(); r++) approxActions.put(result.actionTable.getString(r, "Action"), result.actionTable.getDouble(r, "Throughput"));
        Map<String, Double> exactActions = new LinkedHashMap<String, Double>();
        for (int r = 0; r < exact.actionTable.size(); r++) exactActions.put(exact.actionTable.getString(r, "Action"), exact.actionTable.getDouble(r, "Throughput"));
        double actionError = maxAbsDiff(approxActions, exactActions);
        Map<String, Object> out = new LinkedHashMap<String, Object>();
        out.put("states", n);
        out.put("reachable_product_mass", mass);
        out.put("unreachable_product_mass", unreachable);
        out.put("unconditioned_total_variation", unconditionedTv);
        out.put("max_probability_error", maxDiff);
        out.put("max_marginal_error", marginalError);
        out.put("max_action_throughput_error", exactActions.isEmpty() ? 0.0 : actionError);
        out.put("total_variation", sumDiff / 2);
        out.put("generator_residual", genResidual);
        out.put("numerical_comparison_only", true);
        return out;
    }

    private static Map<String, Double> keyed(LalTable table) {
        Map<String, Double> out = new LinkedHashMap<String, Double>();
        for (int r = 0; r < table.size(); r++) {
            out.put(table.getString(r, "Agent") + "\u0000" + table.getString(r, "State"), table.getDouble(r, "Probability"));
        }
        return out;
    }

    /** pandas {@code (a - b).abs().max()} over aligned keys (missing keys are NaN and skipped). */
    private static double maxAbsDiff(Map<String, Double> a, Map<String, Double> b) {
        double m = Double.NaN;
        for (Map.Entry<String, Double> e : a.entrySet()) {
            Double o = b.get(e.getKey());
            if (o == null) continue;
            double d = Math.abs(e.getValue() - o);
            if (Double.isNaN(m) || d > m) m = d;
        }
        return m;
    }
}
