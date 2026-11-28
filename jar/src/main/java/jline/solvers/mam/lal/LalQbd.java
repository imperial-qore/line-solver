package jline.solvers.mam.lal;

import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.EventKernel;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import static jline.solvers.mam.lal.LalMamNum.*;

/**
 * Exact finite, level-dependent QBD analysis of LAL compositions (Python
 * {@code solver_mam/lal_qbd.py}). The level agent has states n_0,...,n_K; all
 * other agents form the phase. Events come directly from the LAL kernel,
 * including observable self-events.
 */
public final class LalQbd {
    private LalQbd() {}

    private static volatile Runnable afterSolveHook = null;

    /**
     * TEST-ONLY: installs (or, with null, removes) an action run after every
     * {@link #solveComposition} returns its result and before the caller sees
     * it. The Python tests monkeypatch {@code lal_qbd.solve_composition} the
     * same way, to change the model while MAM analysis is in flight. It is
     * never set in production code.
     *
     * @param hook the action, or null for none
     * @return the hook it replaces, so a test can restore it
     */
    public static Runnable setAfterSolveHookForTesting(Runnable hook) {
        Runnable previous = afterSolveHook;
        afterSolveHook = hook;
        return previous;
    }

    /** Python {@code structure}: the level agent, or {@code null} with the reason in {@code reason[0]}. */
    public static AgentRecord structure(LalModel snapshot, long maxPhases, long maxStates, String levelName, String[] reason) {
        List<AgentRecord> candidates = new ArrayList<AgentRecord>();
        for (AgentRecord a : snapshot.getAgents().values()) {
            if (a.getStates().size() < 2) continue;
            boolean match;
            if (levelName != null) {
                match = a.getName().equals(levelName);
            } else {
                match = true;
                for (int i = 0; i < a.getStates().size(); i++) {
                    if (!a.getStates().get(i).equals("n_" + i)) { match = false; break; }
                }
            }
            if (match) candidates.add(a);
        }
        if (candidates.size() != 1) {
            reason[0] = "Finite QBD requires one level agent with states n_0,...,n_K (K >= 1); "
                    + "set lal_level_agent when several agents qualify.";
            return null;
        }
        if (maxPhases <= 0 || maxStates <= 0) {
            reason[0] = "lal_max_phases and lal_max_states must be positive integers.";
            return null;
        }
        AgentRecord level = candidates.get(0);
        long phases = 1;
        for (AgentRecord a : snapshot.getAgents().values()) {
            if (!a.getName().equals(level.getName())) phases = satMul(phases, a.getStates().size());
        }
        long states = satMul(phases, level.getStates().size());
        if (phases > maxPhases || states > maxStates) {
            reason[0] = "Finite QBD needs " + phases + " phases and " + states + " states; limits are "
                    + maxPhases + " and " + maxStates + ".";
            return null;
        }
        reason[0] = "";
        return level;
    }

    /** Cartesian product of the phase agents' local indices, last fastest. */
    static List<int[]> phaseProduct(int[] sizes) {
        List<int[]> out = new ArrayList<int[]>();
        int n = sizes.length;
        for (int s : sizes) if (s == 0) return out;
        int[] c = new int[n];
        while (true) {
            out.add(c.clone());
            int a = n - 1;
            while (a >= 0) {
                c[a]++;
                if (c[a] < sizes[a]) break;
                c[a] = 0;
                a--;
            }
            if (a < 0) break;
        }
        return out;
    }

    static String key(int[] v) {
        StringBuilder sb = new StringBuilder();
        for (int x : v) sb.append(x).append(',');
        return sb.toString();
    }

    static int[] withLevel(int[] phase, int levelPos, int n) {
        int[] s = new int[phase.length + 1];
        for (int i = 0, k = 0; i < s.length; i++) s[i] = (i == levelPos) ? n : phase[k++];
        return s;
    }

    static int[] withoutLevel(int[] state, int levelPos) {
        int[] s = new int[state.length - 1];
        for (int i = 0, k = 0; i < state.length; i++) if (i != levelPos) s[k++] = state[i];
        return s;
    }

    public static LalMamResult solveComposition(Composition model, long maxPhases, long maxStates, String levelName) {
        LalMamResult result = solve(model.getModel(), Boolean.TRUE.equals(model.getSourceTruncated()), maxPhases,
                maxStates, levelName);
        Runnable hook = afterSolveHook;
        if (hook != null) hook.run();
        return result;
    }

    public static LalMamResult solve(LalModel snapshot, boolean truncated, long maxPhases, long maxStates, String levelName) {
        String[] reason = new String[1];
        AgentRecord levelAgent = structure(snapshot, maxPhases, maxStates, levelName, reason);
        if (levelAgent == null) throw refuse("Model", reason[0]);
        List<String> names = snapshot.agentNames();
        int levelPos = names.indexOf(levelAgent.getName());
        List<String> phaseNames = new ArrayList<String>(names);
        phaseNames.remove(levelPos);
        int[] sizes = new int[phaseNames.size()];
        for (int k = 0; k < sizes.length; k++) sizes[k] = snapshot.agent(phaseNames.get(k)).getStates().size();
        List<int[]> phases = phaseProduct(sizes);
        Map<String, Integer> index = new HashMap<String, Integer>();
        for (int i = 0; i < phases.size(); i++) index.put(key(phases.get(i)), i);
        int m = phases.size(), levels = levelAgent.getStates().size();
        EventKernel kernel = LalCore.eventKernel(snapshot);
        List<String> labels = kernel.getLabels();
        double estimated = 8.0 * (5.0 * levels * m * m + (double) labels.size() * levels * m);
        if (estimated > 256.0 * MIB) throw refuse("StateSpace", "Finite QBD block storage exceeds 256 MiB.");
        double[][][] diag = new double[levels][m][m];
        double[][][] up = new double[levels][m][m];
        double[][][] down = new double[levels][m][m];
        Map<String, double[][]> rewards = new HashMap<String, double[][]>();
        for (String l : labels) rewards.put(l, new double[levels][m]);
        long eventCount = 0;
        for (int n = 0; n < levels; n++) {
            for (int i = 0; i < m; i++) {
                int[] state = withLevel(phases.get(i), levelPos, n);
                for (EventKernel.Move mv : kernel.outgoing(state)) {
                    eventCount++;
                    if (eventCount > 5000000L) throw refuse("StateSpace", "Finite QBD exceeds the event-branch limit.");
                    if (mv.rate <= 0) continue;
                    int targetLevel = mv.target[levelPos];
                    int delta = targetLevel - n;
                    if (Math.abs(delta) > 1) {
                        throw refuse("Model", "Finite QBD requires every event to change the level by at most one.");
                    }
                    int j = index.get(key(withoutLevel(mv.target, levelPos)));
                    rewards.get(mv.label)[n][i] += mv.rate;
                    if (delta == 0) {
                        if (i != j) diag[n][i][j] += mv.rate;
                    } else if (delta == 1) {
                        up[n][i][j] += mv.rate;
                    } else {
                        down[n][i][j] += mv.rate;
                    }
                }
            }
            for (int i = 0; i < m; i++) {
                double s = 0;
                for (int j = 0; j < m; j++) s += diag[n][i][j];
                for (int j = 0; j < m; j++) s += up[n][i][j];
                for (int j = 0; j < m; j++) s += down[n][i][j];
                diag[n][i][i] = -s;
            }
        }
        List<int[]> edges = new ArrayList<int[]>();
        for (int n = 0; n < levels; n++) {
            double[][][] blocks = {diag[n], up[n], down[n]};
            int[] tl = {n, n + 1, n - 1};
            for (int b = 0; b < 3; b++) {
                if (tl[b] < 0 || tl[b] >= levels) continue;
                for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) {
                    if (blocks[b][i][j] > 0) edges.add(new int[]{n * m + i, tl[b] * m + j});
                }
            }
        }
        if (!uniqueClosedClass(adjacency(levels * m, edges))) {
            throw refuse("Model", "Finite QBD requires a unique closed class; use SolverCTMC for reducible models with multiple closed classes.");
        }
        double[][] probabilities = new double[levels][];
        try {
            double[][][] schur = new double[levels][][];
            for (int n = 0; n < levels; n++) schur[n] = copy(diag[n]);
            double[][][] ratios = new double[Math.max(0, levels - 1)][][];
            for (int n = levels - 2; n >= 0; n--) {
                ratios[n] = transpose(LalMamNum.solve(transpose(schur[n + 1]), scale(transpose(up[n]), -1)));
                addInPlace(schur[n], mul(ratios[n], down[n + 1]));
            }
            probabilities[0] = stationaryGenerator(schur[0]);
            for (int n = 0; n < levels - 1; n++) probabilities[n + 1] = vm(probabilities[n], ratios[n]);
        } catch (ArithmeticException exc) {
            throw refuse("Numerical", "Finite QBD block elimination failed due to a singular block.", exc);
        }
        double total = sum(probabilities);
        if (!allFinite(probabilities) || min(probabilities) < -1e-10 || total <= 0) {
            throw refuse("Numerical", "Finite QBD produced invalid stationary probabilities.");
        }
        clampNormalize(probabilities);
        double residual = 0;
        double maxNegDiag = Double.NEGATIVE_INFINITY;
        for (int n = 0; n < levels; n++) {
            double[] r = vm(probabilities[n], diag[n]);
            if (n > 0) addVec(r, vm(probabilities[n - 1], up[n - 1]));
            if (n + 1 < levels) addVec(r, vm(probabilities[n + 1], down[n + 1]));
            for (double x : r) residual += Math.abs(x);
            for (int i = 0; i < m; i++) maxNegDiag = Math.max(maxNegDiag, -diag[n][i][i]);
        }
        double scl = Math.max(Double.MIN_NORMAL, maxNegDiag);
        if (residual > 1e-8 * scl) throw refuse("Numerical", "Finite QBD residual " + g(residual) + " is too large.");
        LalTable stateTable = new LalTable("Agent", "State", "Probability");
        for (String name : names) {
            AgentRecord agent = snapshot.agent(name);
            for (int s = 0; s < agent.getStates().size(); s++) {
                double p = 0;
                if (name.equals(levelAgent.getName())) {
                    p = sum(probabilities[s]);
                } else {
                    int pos = phaseNames.indexOf(name);
                    for (int n = 0; n < levels; n++) for (int i = 0; i < m; i++) {
                        if (phases.get(i)[pos] == s) p += probabilities[n][i];
                    }
                }
                stateTable.addRow(name, agent.getStates().get(s), p);
            }
        }
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (String l : labels) {
            double[][] rw = rewards.get(l);
            double s = 0;
            for (int n = 0; n < levels; n++) for (int i = 0; i < m; i++) s += probabilities[n][i] * rw[n][i];
            actionTable.addRow(l, s);
        }
        for (LalTable t : new LalTable[]{stateTable, actionTable}) {
            t.setAttr("method", "finiteqbd");
            t.setAttr("exact", !truncated);
            t.setAttr("truncated", truncated);
        }
        Map<String, Object> traffic = null;
        if (8.0 * m * m * (labels.size() + 2) <= 32.0 * MIB) {
            traffic = LalTraffic.offeredTraffic(snapshot, levelAgent.getName(), true);
        }
        LalMamResult r = new LalMamResult();
        r.stateTable = stateTable;
        r.actionTable = actionTable;
        r.levelProbabilities = probabilities;
        r.phaseStates = phaseNamesOf(snapshot, phaseNames, phases);
        r.levelAgent = levelAgent.getName();
        r.residual = residual;
        r.truncated = truncated;
        r.exact = !truncated;
        r.method = "finiteqbd";
        r.traffic = traffic;
        return r;
    }

    static List<String[]> phaseNamesOf(LalModel snapshot, List<String> phaseNames, List<int[]> phases) {
        List<String[]> out = new ArrayList<String[]>();
        for (int[] p : phases) {
            String[] s = new String[p.length];
            for (int k = 0; k < p.length; k++) s[k] = snapshot.agent(phaseNames.get(k)).getStates().get(p[k]);
            out.add(s);
        }
        return out;
    }

    static void addVec(double[] a, double[] b) {
        for (int i = 0; i < a.length; i++) a[i] += b[i];
    }

    static void clampNormalize(double[][] p) {
        for (double[] r : p) for (int i = 0; i < r.length; i++) r[i] = Math.max(r[i], 0);
        double s = sum(p);
        for (double[] r : p) for (int i = 0; i < r.length; i++) r[i] /= s;
    }
}
