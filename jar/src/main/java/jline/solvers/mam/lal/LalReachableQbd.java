package jline.solvers.mam.lal;

import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.EventKernel;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
import jline.io.LineNumericalException;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import static jline.solvers.mam.lal.LalMamNum.*;

/**
 * Finite QBD blocks restricted to the states reachable from the LAL initial law
 * (Python {@code solver_mam/lal_reachable_qbd.py}).
 */
public final class LalReachableQbd {
    private LalReachableQbd() {}

    public static LalMamResult solveComposition(Composition model, long maxPhases, long maxStates, String levelName) {
        return solve(model.getModel(), Boolean.TRUE.equals(model.getSourceTruncated()), maxPhases, maxStates, levelName);
    }

    public static LalMamResult solve(LalModel snapshot, boolean truncated, long maxPhases, long maxStates, String levelName) {
        String[] reason = new String[1];
        AgentRecord level = LalQbd.structure(snapshot, Long.MAX_VALUE, Long.MAX_VALUE, levelName, reason);
        if (level == null) throw refuse("Model", reason[0]);
        if (maxPhases <= 0 || maxStates <= 0) {
            throw new IllegalArgumentException("lal_max_phases and lal_max_states must be positive integers");
        }
        List<String> names = snapshot.agentNames();
        int position = names.indexOf(level.getName());
        int nlev = level.getStates().size();
        EventKernel kernel = LalCore.eventKernel(snapshot);
        List<String> labels = kernel.getLabels();
        int na = names.size();
        List<List<int[]>> choices = new ArrayList<List<int[]>>();
        List<List<Double>> choiceProbs = new ArrayList<List<Double>>();
        long product = 1;
        for (int a = 0; a < na; a++) {
            AgentRecord agent = snapshot.agent(names.get(a));
            List<int[]> c = new ArrayList<int[]>();
            List<Double> p = new ArrayList<Double>();
            double[] dist = agent.getInitialDistribution();
            if (dist == null) {
                c.add(new int[]{agent.stateIndex(agent.getInitial())});
                p.add(1.0);
            } else {
                for (int s = 0; s < dist.length; s++) {
                    if (dist[s] > 0) { c.add(new int[]{s}); p.add(dist[s]); }
                }
            }
            choices.add(c);
            choiceProbs.add(p);
            product = satMul(product, c.size());
        }
        if (product > maxStates) {
            throw refuse("StateSpace", "Initial support exceeds the reachable QBD state limit.");
        }
        List<int[]> states = new ArrayList<int[]>();
        List<Double> initialProbabilities = new ArrayList<Double>();
        int[] idx = new int[na];
        while (true) {
            int[] s = new int[na];
            double pr = 1.0;
            for (int a = 0; a < na; a++) {
                s[a] = choices.get(a).get(idx[a])[0];
                pr *= choiceProbs.get(a).get(idx[a]);
            }
            states.add(s);
            initialProbabilities.add(pr);
            int k = na - 1;
            while (k >= 0) {
                idx[k]++;
                if (idx[k] < choices.get(k).size()) break;
                idx[k] = 0;
                k--;
            }
            if (k < 0) break;
        }
        Map<String, Integer> lookup = new HashMap<String, Integer>();
        for (int i = 0; i < states.size(); i++) lookup.put(LalQbd.key(states.get(i)), i);
        List<double[]> edges = new ArrayList<double[]>();
        List<List<Object[]>> eventRows = new ArrayList<List<Object[]>>();
        long eventCount = 0;
        for (int i = 0; i < states.size(); i++) {
            int[] state = states.get(i);
            List<Object[]> row = new ArrayList<Object[]>();
            for (EventKernel.Move mv : kernel.outgoing(state)) {
                eventCount++;
                if (eventCount > 5000000L) throw refuse("StateSpace", "Reachable QBD exceeds the event-branch limit.");
                if (mv.rate <= 0) continue;
                if (Math.abs(mv.target[position] - state[position]) > 1) {
                    throw refuse("Model", "Reachable QBD requires level jumps of at most one.");
                }
                String key = LalQbd.key(mv.target);
                Integer j = lookup.get(key);
                if (j == null) {
                    if (states.size() >= maxStates) throw refuse("StateSpace", "Reachable QBD exceeds the state limit.");
                    j = states.size();
                    lookup.put(key, j);
                    states.add(mv.target.clone());
                }
                row.add(new Object[]{j, mv.label, mv.rate});
                if (i != j) edges.add(new double[]{i, j, mv.rate});
            }
            eventRows.add(row);
        }
        int ns = states.size();
        LinkedHashMap<String, Integer> phaseIndex = new LinkedHashMap<String, Integer>();
        List<int[]> phaseStates = new ArrayList<int[]>();
        for (int[] s : states) {
            int[] ph = LalQbd.withoutLevel(s, position);
            String k = LalQbd.key(ph);
            if (!phaseIndex.containsKey(k)) { phaseIndex.put(k, phaseStates.size()); phaseStates.add(ph); }
        }
        if (phaseStates.size() > maxPhases) throw refuse("StateSpace", "Reachable QBD exceeds the phase limit.");
        List<int[]> intEdges = new ArrayList<int[]>();
        for (double[] e : edges) intEdges.add(new int[]{(int) e[0], (int) e[1]});
        int[] component = scc(adjacency(ns, intEdges));
        int ncomp = count(component);
        boolean[] open = new boolean[ncomp];
        for (int[] e : intEdges) if (component[e[0]] != component[e[1]]) open[component[e[0]]] = true;
        List<Integer> closed = new ArrayList<Integer>();
        for (int c = 0; c < ncomp; c++) if (!open[c]) closed.add(c);
        Map<Integer, Integer> closedPos = new HashMap<Integer, Integer>();
        for (int k = 0; k < closed.size(); k++) closedPos.put(closed.get(k), k);
        List<Integer> trans = new ArrayList<Integer>();
        for (int i = 0; i < ns; i++) if (!closedPos.containsKey(component[i])) trans.add(i);
        double[] initialVector = new double[ns];
        for (int i = 0; i < initialProbabilities.size(); i++) initialVector[i] = initialProbabilities.get(i);
        double[] weights = new double[closed.size()];
        for (int i = 0; i < ns; i++) {
            Integer k = closedPos.get(component[i]);
            if (k != null) weights[k] += initialVector[i];
        }
        if (!trans.isEmpty()) {
            if ((double) trans.size() * closed.size() * 8 > 256.0 * MIB) {
                throw refuse("StateSpace", "QBD absorption weights exceed the 256 MiB limit.");
            }
            int nt = trans.size();
            int[] tpos = new int[ns];
            java.util.Arrays.fill(tpos, -1);
            for (int t = 0; t < nt; t++) tpos[trans.get(t)] = t;
            double[] exit = new double[ns];
            for (double[] e : edges) exit[(int) e[0]] += e[2];
            Map<Long, Double> qtt = new HashMap<Long, Double>();
            double[][] rhs = new double[nt][closed.size()];
            for (double[] e : edges) {
                int i = (int) e[0], j = (int) e[1];
                if (tpos[i] < 0) continue;
                if (tpos[j] >= 0) {
                    long key = (long) tpos[i] * nt + tpos[j];
                    Double v = qtt.get(key);
                    qtt.put(key, (v == null ? 0.0 : v) - e[2]);
                } else {
                    rhs[tpos[i]][closedPos.get(component[j])] += e[2];
                }
            }
            Matrix a = new Matrix(nt, nt);
            for (int t = 0; t < nt; t++) a.set(t, t, exit[trans.get(t)]);
            for (Map.Entry<Long, Double> en : qtt.entrySet()) {
                int r = (int) (en.getKey() / nt), c = (int) (en.getKey() % nt);
                a.set(r, c, a.get(r, c) + en.getValue());
            }
            Matrix b = new Matrix(nt, closed.size());
            for (int t = 0; t < nt; t++) for (int k = 0; k < closed.size(); k++) if (rhs[t][k] != 0) b.set(t, k, rhs[t][k]);
            Matrix x = new Matrix(nt, closed.size());
            boolean ok;
            try {
                ok = Matrix.solve(a, b, x);
            } catch (LineNumericalException exc) {
                ok = false;
            }
            for (int k = 0; k < closed.size(); k++) {
                double w = 0;
                for (int t = 0; t < nt; t++) {
                    double v = ok ? x.get(t, k) : Double.NaN;
                    if (Double.isNaN(v) || Double.isInfinite(v) || v < -1e-9 || v > 1 + 1e-9) {
                        throw refuse("Numerical", "QBD absorption probabilities are numerically invalid.");
                    }
                    w += initialVector[trans.get(t)] * v;
                }
                weights[k] += w;
            }
        }
        if (!allFinite(weights) || min(weights) < -1e-10 || Math.abs(sum(weights) - 1) > 1e-8) {
            throw refuse("Numerical", "QBD closed-class weights are numerically invalid.");
        }
        for (int k = 0; k < weights.length; k++) weights[k] = Math.max(weights[k], 0);
        double wsum = sum(weights);
        for (int k = 0; k < weights.length; k++) weights[k] /= wsum;
        double[] joint = new double[ns];
        double residual = 0.0;
        for (int ci = 0; ci < closed.size(); ci++) {
            int c = closed.get(ci);
            double weight = weights[ci];
            List<List<Integer>> groups = new ArrayList<List<Integer>>();
            for (int n = 0; n < nlev; n++) groups.add(new ArrayList<Integer>());
            for (int i = 0; i < ns; i++) if (component[i] == c) groups.get(states.get(i)[position]).add(i);
            int low = -1, high = -1;
            for (int n = 0; n < nlev; n++) if (!groups.get(n).isEmpty()) { if (low < 0) low = n; high = n; }
            for (int n = low; n <= high; n++) {
                if (groups.get(n).isEmpty()) throw refuse("Model", "A closed QBD class has noncontiguous levels.");
            }
            int[] local = new int[ns];
            for (List<Integer> g : groups) for (int j = 0; j < g.size(); j++) local[g.get(j)] = j;
            double estimate = 0;
            for (List<Integer> g : groups) estimate += 4.0 * g.size() * g.size();
            estimate = 8 * (estimate + (double) labels.size() * ns);
            if (estimate > 256.0 * MIB) throw refuse("StateSpace", "Reachable QBD blocks exceed 256 MiB.");
            double[][][] diag = new double[nlev][][];
            double[][][] up = new double[nlev][][];
            double[][][] down = new double[nlev][][];
            for (int n = 0; n < nlev; n++) {
                int sz = groups.get(n).size();
                diag[n] = new double[sz][sz];
                if (n < nlev - 1) up[n] = new double[sz][groups.get(n + 1).size()];
                if (n > 0) down[n] = new double[sz][groups.get(n - 1).size()];
            }
            for (int n = 0; n < nlev; n++) {
                for (int i : groups.get(n)) {
                    int x = local[i];
                    for (Object[] ev : eventRows.get(i)) {
                        int j = (Integer) ev[0];
                        double rate = (Double) ev[2];
                        if (i == j) continue;
                        if (component[j] != c) throw refuse("Numerical", "Invalid closed QBD class.");
                        int tl = states.get(j)[position];
                        int y = local[j];
                        if (tl == n) diag[n][x][y] += rate;
                        else if (tl == n + 1) up[n][x][y] += rate;
                        else down[n][x][y] += rate;
                    }
                }
            }
            for (int n = low; n <= high; n++) {
                double[] exits = rowSums(diag[n]);
                if (n < high) LalQbd.addVec(exits, rowSums(up[n]));
                if (n > low) LalQbd.addVec(exits, rowSums(down[n]));
                for (int x = 0; x < exits.length; x++) diag[n][x][x] = -exits[x];
            }
            double[][][] schur = new double[nlev][][];
            for (int n = 0; n < nlev; n++) schur[n] = copy(diag[n]);
            double[][][] ratios = new double[nlev][][];
            double[][] probabilities = new double[nlev][];
            for (int n = 0; n < nlev; n++) probabilities[n] = new double[groups.get(n).size()];
            try {
                for (int n = high - 1; n >= low; n--) {
                    ratios[n] = transpose(LalMamNum.solve(transpose(schur[n + 1]), scale(transpose(up[n]), -1)));
                    addInPlace(schur[n], mul(ratios[n], down[n + 1]));
                }
                probabilities[low] = stationaryGenerator(schur[low]);
                for (int n = low; n < high; n++) probabilities[n + 1] = vm(probabilities[n], ratios[n]);
            } catch (ArithmeticException exc) {
                throw refuse("Numerical", "Reachable QBD block elimination is singular.", exc);
            }
            double total = 0;
            boolean neg = false;
            for (double[] p : probabilities) { total += sum(p); for (double v : p) if (v < -1e-10) neg = true; }
            if (Double.isNaN(total) || Double.isInfinite(total) || total <= 0 || neg) {
                throw refuse("Numerical", "Reachable QBD produced invalid probabilities.");
            }
            LalQbd.clampNormalize(probabilities);
            double classResidual = 0.0;
            double scl = Double.MIN_NORMAL;
            for (int n = low; n <= high; n++) {
                double[] row = vm(probabilities[n], diag[n]);
                if (n > low) LalQbd.addVec(row, vm(probabilities[n - 1], up[n - 1]));
                if (n < high) LalQbd.addVec(row, vm(probabilities[n + 1], down[n + 1]));
                for (double v : row) classResidual += Math.abs(v);
                double mx = Double.NEGATIVE_INFINITY;
                for (int x = 0; x < diag[n].length; x++) mx = Math.max(mx, -diag[n][x][x]);
                scl = Math.max(scl, mx);
            }
            if (classResidual > 1e-8 * scl) throw refuse("Numerical", "Reachable QBD residual is too large.");
            residual += weight * classResidual;
            for (int n = 0; n < nlev; n++) {
                List<Integer> g = groups.get(n);
                for (int j = 0; j < g.size(); j++) joint[g.get(j)] = weight * probabilities[n][j];
            }
        }
        double[][] matrix = new double[nlev][phaseStates.size()];
        for (int i = 0; i < ns; i++) {
            int[] s = states.get(i);
            matrix[s[position]][phaseIndex.get(LalQbd.key(LalQbd.withoutLevel(s, position)))] = joint[i];
        }
        Map<String, double[]> rewards = new HashMap<String, double[]>();
        for (String l : labels) rewards.put(l, new double[ns]);
        for (int i = 0; i < ns; i++) for (Object[] ev : eventRows.get(i)) rewards.get((String) ev[1])[i] += (Double) ev[2];
        LalTable stateTable = new LalTable("Agent", "State", "Probability");
        for (int p = 0; p < na; p++) {
            AgentRecord agent = snapshot.agent(names.get(p));
            double[] marg = new double[agent.getStates().size()];
            for (int i = 0; i < ns; i++) marg[states.get(i)[p]] += joint[i];
            for (int s = 0; s < marg.length; s++) stateTable.addRow(names.get(p), agent.getStates().get(s), marg[s]);
        }
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (String l : labels) actionTable.addRow(l, dot(joint, rewards.get(l)));
        for (LalTable t : new LalTable[]{stateTable, actionTable}) {
            t.setAttr("method", "reachableqbd");
            t.setAttr("exact", !truncated);
            t.setAttr("truncated", truncated);
        }
        List<String> phaseNames = new ArrayList<String>(names);
        phaseNames.remove(position);
        LalMamResult result = new LalMamResult();
        result.stateTable = stateTable;
        result.actionTable = actionTable;
        result.levelProbabilities = matrix;
        result.phaseStates = LalQbd.phaseNamesOf(snapshot, phaseNames, phaseStates);
        result.levelAgent = level.getName();
        result.residual = residual;
        result.truncated = truncated;
        result.exact = !truncated;
        result.method = "reachableqbd";
        result.reachableStates = ns;
        result.closedClassWeights = weights;
        long cartesian = 1;
        for (String name : names) if (!name.equals(level.getName())) cartesian = satMul(cartesian, snapshot.agent(name).getStates().size());
        if (8.0 * cartesian * cartesian * (labels.size() + 2) <= 32.0 * MIB) {
            result.traffic = LalTraffic.offeredTraffic(snapshot, level.getName(), true);
        }
        return result;
    }
}
