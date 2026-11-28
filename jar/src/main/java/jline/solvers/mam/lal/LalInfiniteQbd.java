package jline.solvers.mam.lal;

import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.EventKernel;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import static jline.solvers.mam.lal.LalMamNum.*;

/**
 * Matrix-geometric analysis for one structured unbounded LAL queue (Python
 * {@code solver_mam/lal_infinite_qbd.py}).
 */
public final class LalInfiniteQbd {
    private LalInfiniteQbd() {}

    /** The snapshot with the named unbounded queue replaced by its finite template. */
    public static LalModel boundedTemplate(LalModel snapshot, String queueName) {
        LinkedHashMap<String, AgentRecord> template = new LinkedHashMap<String, AgentRecord>(snapshot.getAgents());
        AgentRecord q = template.get(queueName);
        template.put(queueName, new AgentRecord(q.getName(), q.getStates(), q.getInitial(), q.getTransitions(),
                q.getInitialDistribution(), false, q.getUnboundedInitial(), q.getQueueInfo()));
        return new LalModel(template, snapshot.getSyncs(), snapshot.getMinSyncs());
    }

    public static LalMamResult solveComposition(Composition model, long maxPhases, long maxStates, String levelName,
                                                int maxIter, double tol) {
        return solve(model.getModel(), Boolean.TRUE.equals(model.getSourceTruncated()), maxPhases, maxStates,
                levelName, maxIter, tol);
    }

    public static LalMamResult solve(LalModel snapshot, boolean truncated, long maxPhases, long maxStates,
                                     String levelName, int maxIter, double tol) {
        List<AgentRecord> unbounded = new ArrayList<AgentRecord>();
        for (AgentRecord a : snapshot.getAgents().values()) if (a.isUnboundedQueue()) unbounded.add(a);
        if (unbounded.size() != 1 || (levelName != null && !levelName.equals(unbounded.get(0).getName()))) {
            throw refuse("Model", "Infinite QBD requires exactly one selected unbounded queue.");
        }
        AgentRecord queue = unbounded.get(0);
        List<String> names = snapshot.agentNames();
        int pos = names.indexOf(queue.getName());
        List<String> phaseNames = new ArrayList<String>(names);
        phaseNames.remove(pos);
        int[] sizes = new int[phaseNames.size()];
        long mm = 1;
        for (int k = 0; k < sizes.length; k++) {
            sizes[k] = snapshot.agent(phaseNames.get(k)).getStates().size();
            mm = satMul(mm, sizes[k]);
        }
        int threshold = queue.getStates().size() - 2;
        if (maxPhases <= 0 || maxStates <= 0) {
            throw new IllegalArgumentException("lal_max_phases and lal_max_states must be positive integers");
        }
        if (maxIter <= 0 || Double.isNaN(tol) || Double.isInfinite(tol) || tol <= 0) {
            throw new IllegalArgumentException("max_iter and tol must be positive");
        }
        if (mm > maxPhases || satMul(threshold + 2, mm) > maxStates) {
            throw refuse("StateSpace", "Infinite QBD exceeds the phase or boundary-state limit.");
        }
        int m = (int) mm;
        if (8.0 * (threshold + 2) * m * m * 5 > 256.0 * MIB) {
            throw refuse("StateSpace", "Infinite QBD block storage exceeds 256 MiB.");
        }
        List<int[]> phases = LalQbd.phaseProduct(sizes);
        Map<String, Integer> phaseIndex = new HashMap<String, Integer>();
        for (int i = 0; i < phases.size(); i++) phaseIndex.put(LalQbd.key(phases.get(i)), i);
        EventKernel kernel = LalCore.eventKernel(boundedTemplate(snapshot, queue.getName()));
        List<String> labels = kernel.getLabels();
        int count = threshold + 1;
        if (8.0 * (5.0 * (count + 1) * m * m + (double) labels.size() * count * m) > 256.0 * MIB) {
            throw refuse("StateSpace", "Infinite QBD block and reward storage exceeds 256 MiB.");
        }
        double[][][] diag = new double[count][m][m];
        double[][][] up = new double[count][m][m];
        double[][][] down = new double[count][m][m];
        Map<String, double[][]> rewards = new HashMap<String, double[][]>();
        for (String l : labels) rewards.put(l, new double[count][m]);
        List<int[]> edges = new ArrayList<int[]>();
        long eventCount = 0;
        for (int n = 0; n <= count; n++) {
            for (int i = 0; i < m; i++) {
                int[] state = LalQbd.withLevel(phases.get(i), pos, n);
                for (EventKernel.Move mv : kernel.outgoing(state)) {
                    eventCount++;
                    if (eventCount > 5000000L) throw refuse("StateSpace", "Infinite QBD exceeds the event-branch limit.");
                    if (mv.rate <= 0) continue;
                    int dest = mv.target[pos];
                    int delta = dest - n;
                    if (Math.abs(delta) > 1) throw refuse("Model", "Infinite QBD requires level jumps of at most one.");
                    int j = phaseIndex.get(LalQbd.key(LalQbd.withoutLevel(mv.target, pos)));
                    if (dest != n || j != i) edges.add(new int[]{n * m + i, dest * m + j});
                    if (n == count) continue;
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
            if (n < count) {
                for (int i = 0; i < m; i++) {
                    double s = 0;
                    for (int j = 0; j < m; j++) s += diag[n][i][j] + up[n][i][j] + down[n][i][j];
                    diag[n][i][i] = -s;
                }
            }
        }
        if (!uniqueClosedClass(adjacency((count + 1) * m, edges))) {
            throw refuse("Model", "Infinite QBD requires a unique closed boundary/phase class.");
        }
        double[][] bB = down[count - 1], lL = diag[count - 1], fF = up[count - 1];
        double[][] phaseGenerator = add(add(bB, lL), fF);
        if (!uniqueClosedClass(adjacency(phaseGenerator))) {
            throw refuse("Model", "Infinite QBD requires a unique closed homogeneous phase class.");
        }
        double[] theta = stationaryGenerator(phaseGenerator);
        double[] ones = new double[m];
        java.util.Arrays.fill(ones, 1.0);
        double drift = dot(vm(theta, sub(fF, bB)), ones);
        double maxNegL = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < m; i++) maxNegL = Math.max(maxNegL, -lL[i][i]);
        double rateScale = Math.max(Math.max(Double.MIN_NORMAL, maxNegL), Math.max(normInf(fF), normInf(bB)));
        if (drift >= -1e-12 * rateScale) {
            throw refuse("Stability", "Infinite QBD is unstable or critically loaded (drift " + g(drift) + ").");
        }
        double[][] rR, zZ;
        double rResidual, rho, scl;
        double[][] boundary = new double[count][];
        try {
            rR = qbdRLogred(bB, lL, fF, maxIter, Math.min(tol, 1e-12));
            rResidual = normInf(add(add(fF, mul(rR, lL)), mul(mul(rR, rR), bB)));
            rho = spectralRadius(rR);
            scl = Math.max(Math.max(Double.MIN_NORMAL, normInf(fF)), Math.max(normInf(lL), normInf(bB)));
            if (!allFinite(rR) || min(rR) < -1e-10 || rho >= 1 || rResidual > 1e-8 * scl) {
                throw refuse("Numerical", "Infinite QBD rate matrix failed stability or residual checks.");
            }
            for (double[] r : rR) for (int j = 0; j < r.length; j++) r[j] = Math.max(r[j], 0);
            zZ = LalMamNum.solve(sub(eye(m), rR), eye(m));
            double[][][] schur = new double[count][][];
            for (int n = 0; n < count; n++) schur[n] = copy(diag[n]);
            addInPlace(schur[count - 1], mul(rR, bB));
            double[][][] ratios = new double[threshold][][];
            for (int n = threshold - 1; n >= 0; n--) {
                ratios[n] = transpose(LalMamNum.solve(transpose(schur[n + 1]), scale(transpose(up[n]), -1)));
                addInPlace(schur[n], mul(ratios[n], down[n + 1]));
            }
            boundary[0] = stationaryGenerator(schur[0]);
            for (int n = 0; n < threshold; n++) boundary[n + 1] = vm(boundary[n], ratios[n]);
            double mass = mass(boundary, zZ, ones);
            for (double[] r : boundary) for (int j = 0; j < r.length; j++) r[j] /= mass;
        } catch (ArithmeticException exc) {
            throw refuse("Numerical", "Infinite QBD matrix solution is singular.", exc);
        }
        if (!allFinite(boundary) || min(boundary) < -1e-10) {
            throw refuse("Numerical", "Infinite QBD produced invalid probabilities.");
        }
        for (double[] r : boundary) for (int j = 0; j < r.length; j++) r[j] = Math.max(r[j], 0);
        double mass2 = mass(boundary, zZ, ones);
        for (double[] r : boundary) for (int j = 0; j < r.length; j++) r[j] /= mass2;
        double residual = 0;
        for (int n = 0; n < count; n++) {
            double[] row = vm(boundary[n], diag[n]);
            if (n > 0) LalQbd.addVec(row, vm(boundary[n - 1], up[n - 1]));
            if (n + 1 < count) {
                LalQbd.addVec(row, vm(boundary[n + 1], down[n + 1]));
            } else {
                LalQbd.addVec(row, vm(vm(boundary[n], rR), bB));
            }
            for (double x : row) residual += Math.abs(x);
        }
        if (residual > 1e-8 * scl) throw refuse("Numerical", "Infinite QBD boundary residual is too large.");
        double[] lastZ = vm(boundary[count - 1], zZ);
        double[] phaseMarginal = lastZ.clone();
        for (int n = 0; n < count - 1; n++) LalQbd.addVec(phaseMarginal, boundary[n]);
        Map<String, Double> eventRates = new HashMap<String, Double>();
        for (String l : labels) {
            double[][] value = rewards.get(l);
            double s = 0;
            for (int n = 0; n < count - 1; n++) for (int i = 0; i < m; i++) s += boundary[n][i] * value[n][i];
            s += dot(lastZ, value[count - 1]);
            eventRates.put(l, s);
        }
        List<double[]> vectors = new ArrayList<double[]>();
        for (double[] r : boundary) vectors.add(r.clone());
        long limit = Math.min(1000L, Math.max(threshold + 1L, maxStates / m - 1));
        while (vectors.size() < limit) {
            double[] next = vm(vectors.get(vectors.size() - 1), rR);
            if (dot(vm(next, zZ), ones) < 1e-10) break;
            vectors.add(next);
        }
        double tail = dot(vm(vm(vectors.get(vectors.size() - 1), rR), zZ), ones);
        LalTable states = new LalTable("Agent", "State", "Probability");
        for (String name : names) {
            AgentRecord agent = snapshot.agent(name);
            if (name.equals(queue.getName())) {
                for (int n = 0; n < vectors.size(); n++) states.addRow(name, "n_" + n, sum(vectors.get(n)));
                states.addRow(name, "n_ge_" + vectors.size(), tail);
            } else {
                int p = phaseNames.indexOf(name);
                for (int s = 0; s < agent.getStates().size(); s++) {
                    double v = 0;
                    for (int i = 0; i < m; i++) if (phases.get(i)[p] == s) v += phaseMarginal[i];
                    states.addRow(name, agent.getStates().get(s), v);
                }
            }
        }
        LalTable actions = new LalTable("Action", "Throughput");
        for (String l : labels) actions.addRow(l, eventRates.get(l));
        for (LalTable t : new LalTable[]{states, actions}) {
            t.setAttr("method", "infiniteqbd");
            t.setAttr("exact", !truncated);
            t.setAttr("truncated", truncated);
            t.setAttr("level_tail", tail);
        }
        LalMamResult result = new LalMamResult();
        result.stateTable = states;
        result.actionTable = actions;
        result.levelProbabilities = vectors.toArray(new double[0][]);
        result.phaseStates = LalQbd.phaseNamesOf(snapshot, phaseNames, phases);
        result.levelAgent = queue.getName();
        result.residual = residual;
        result.truncated = truncated;
        result.exact = !truncated;
        result.method = "infiniteqbd";
        result.rateMatrix = rR;
        result.rateMatrixResidual = rResidual;
        result.spectralRadius = rho;
        result.drift = drift;
        result.tailProbability = tail;
        result.phaseMarginal = phaseMarginal;
        double ml = 0;
        for (int n = 0; n < count - 1; n++) ml += n * sum(boundary[n]);
        ml += threshold * dot(lastZ, ones);
        ml += dot(vm(vm(vm(boundary[count - 1], rR), zZ), zZ), ones);
        result.meanLevel = ml;
        if (8.0 * m * m * (labels.size() + 2) <= 32.0 * MIB) {
            result.traffic = LalTraffic.offeredTraffic(snapshot, queue.getName(), true);
        }
        return result;
    }

    private static double mass(double[][] boundary, double[][] z, double[] ones) {
        double s = 0;
        for (int n = 0; n < boundary.length - 1; n++) s += sum(boundary[n]);
        return s + dot(vm(boundary[boundary.length - 1], z), ones);
    }
}
