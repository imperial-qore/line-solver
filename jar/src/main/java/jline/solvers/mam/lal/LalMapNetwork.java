package jline.solvers.mam.lal;

import jline.lang.JobClass;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.RoutingMatrix;
import jline.lang.constant.SchedStrategy;
import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.Endpoint;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
import jline.lang.lal.QueueInfo;
import jline.lang.lal.Sync;
import jline.lang.lal.Transition;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Exp;
import jline.lang.processes.MAP;
import jline.lang.processes.PH;
import jline.solvers.SolverOptions;
import jline.solvers.mam.SolverMAM;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static jline.solvers.mam.lal.LalMamNum.*;

/**
 * Lower a restricted open MAP/exponential LAL network to the native MAM
 * decomposition (Python {@code solver_mam/lal_map_network.py}).
 */
public final class LalMapNetwork {
    private LalMapNetwork() {}

    /**
     * TEST-ONLY seam over the native SolverMAM solve of a lowered network. The
     * Python tests monkeypatch {@code SolverMAM.getAvgTable} to feed the
     * lowering a native result that loses throughput; this hook plays that
     * role. It is never set in production code.
     */
    public interface NativeSolveHook {
        /**
         * @param network the lowered native network
         * @param options the SolverMAM options the lowering would solve it with
         * @return {QLen, Tput}, indexed as {@code getAvgQLen} and {@code getAvgTput}
         */
        Matrix[] solve(Network network, SolverOptions options);
    }

    private static volatile NativeSolveHook nativeSolveHook = null;

    /**
     * TEST-ONLY: installs (or, with null, removes) the {@link NativeSolveHook}
     * used by the MAP-network and marked-network lowerings.
     *
     * @param hook the replacement native solve, or null for SolverMAM
     * @return the hook it replaces, so a test can restore it
     */
    public static NativeSolveHook setNativeSolveHookForTesting(NativeSolveHook hook) {
        NativeSolveHook previous = nativeSolveHook;
        nativeSolveHook = hook;
        return previous;
    }

    /** {QLen, Tput} of a lowered network from SolverMAM, or from the test hook when one is set. */
    static Matrix[] nativeAvg(Network network, SolverOptions options) {
        NativeSolveHook hook = nativeSolveHook;
        if (hook != null) return hook.solve(network, options);
        SolverMAM nativeSolver = new SolverMAM(network, options);
        return new Matrix[]{nativeSolver.getAvgQLen(), nativeSolver.getAvgTput()};
    }

    /** One PH completion route of a clocked queue. */
    static final class Route {
        String input;
        List<Endpoint> partners;
        String target;
        double probability;
    }

    /** A PH service clock agent bound to one queue. */
    static final class Clock {
        AgentRecord agent;
        LinkedHashMap<String, Route> routes;
        double[][] t;
        double[] alpha;
        double mean;
        double[] busyPhases;
        boolean phaseDependentRouting;
        boolean correlatedReset;
    }

    /** Recognized MAP-network structure (Python tuple {@code (queues, sources, marks, sync, target, clocks)}). */
    static final class Match {
        List<AgentRecord> queues;
        List<AgentRecord> sources;
        LinkedHashMap<String, List<String>> marks = new LinkedHashMap<String, List<String>>();
        Map<Endpoint, String> sync = new HashMap<Endpoint, String>();
        String target;
        LinkedHashMap<String, Clock> clocks = new LinkedHashMap<String, Clock>();
    }

    private static boolean phaseStates(AgentRecord a) {
        for (int i = 0; i < a.getStates().size(); i++) if (!a.getStates().get(i).equals("phase_" + i)) return false;
        for (Transition t : a.getTransitions()) if (!t.isActive()) return false;
        return true;
    }

    static Match recognize(LalModel snapshot, boolean allowSplit, String[] reason) {
        if (!snapshot.getMinSyncs().isEmpty()) {
            reason[0] = "MAP network lowering does not support minimum synchronizations.";
            return null;
        }
        List<AgentRecord> queues = new ArrayList<AgentRecord>();
        for (AgentRecord a : snapshot.getAgents().values()) if (a.getQueueInfo() != null) queues.add(a);
        boolean bad = queues.size() < 2;
        for (AgentRecord q : queues) if (q.getQueueInfo().capacity != null) bad = true;
        if (bad) {
            reason[0] = "MAP network lowering requires at least two unbounded queues.";
            return null;
        }
        for (AgentRecord q : queues) {
            List<String> si = q.getQueueInfo().serviceInputs;
            if (si != null && !si.isEmpty() && q.getQueueInfo().servers != 1) {
                reason[0] = "MAP network PH-service lowering requires a single server per PH station.";
                return null;
            }
        }
        if (queues.size() > 100) {
            reason[0] = "MAP network lowering supports at most 100 queues.";
            return null;
        }
        Set<String> queueNames = new HashSet<String>();
        for (AgentRecord q : queues) queueNames.add(q.getName());
        List<Sync> syncs = snapshot.getSyncs();
        Map<Endpoint, Sync> passiveBindings = new HashMap<Endpoint, Sync>();
        for (Sync s : syncs) for (Endpoint e : s.getPassives()) passiveBindings.put(e, s);
        Match match = new Match();
        Set<String> clockNames = new HashSet<String>();
        for (AgentRecord q : queues) {
            QueueInfo info = q.getQueueInfo();
            List<String> inputs = info.serviceInputs;
            if (inputs == null || inputs.isEmpty()) continue;
            List<Sync> bindings = new ArrayList<Sync>();
            for (String action : inputs) bindings.add(passiveBindings.get(new Endpoint(q.getName(), action)));
            if (bindings.contains(null)) {
                reason[0] = "PH service completions must synchronize with their queue.";
                return null;
            }
            Set<String> names = new HashSet<String>();
            for (Sync b : bindings) names.add(b.getActive().getAgent());
            if (names.size() != 1) {
                reason[0] = "Each PH queue needs one service clock agent.";
                return null;
            }
            String name = names.iterator().next();
            if (queueNames.contains(name) || clockNames.contains(name) || !snapshot.getAgents().containsKey(name)) {
                reason[0] = "Each PH queue needs its own service clock agent.";
                return null;
            }
            AgentRecord clock = snapshot.agent(name);
            if (!phaseStates(clock)) {
                reason[0] = "PH service clocks must be matrix-valued phase agents.";
                return null;
            }
            Set<String> markSet = new HashSet<String>();
            for (Transition t : clock.getTransitions()) if (!t.getAction().equals("_phase")) markSet.add(t.getAction());
            Set<String> actions = new HashSet<String>();
            for (Sync b : bindings) actions.add(b.getActive().getAction());
            if (!markSet.equals(actions) || actions.size() != bindings.size()) {
                reason[0] = "Every PH completion mark must have one queue service input.";
                return null;
            }
            LinkedHashMap<String, Route> routes = new LinkedHashMap<String, Route>();
            for (int k = 0; k < inputs.size(); k++) {
                String inputName = inputs.get(k);
                Sync b = bindings.get(k);
                List<Endpoint> arrivals = new ArrayList<Endpoint>();
                Endpoint self = new Endpoint(q.getName(), inputName);
                for (Endpoint e : b.getPassives()) if (!e.equals(self)) arrivals.add(e);
                boolean badRoute = arrivals.size() > 1;
                for (Endpoint e : arrivals) {
                    if (!queueNames.contains(e.getAgent())
                            || !snapshot.agent(e.getAgent()).getQueueInfo().arrivals.contains(e.getAction())) badRoute = true;
                }
                if (badRoute) {
                    reason[0] = "A PH completion may route to at most one queue.";
                    return null;
                }
                Route r = new Route();
                r.input = inputName;
                r.partners = b.getPassives();
                r.target = arrivals.isEmpty() ? null : arrivals.get(0).getAgent();
                routes.put(b.getActive().getAction(), r);
            }
            String progress = info.servicePhase;
            boolean hasPhase = false;
            for (Transition t : clock.getTransitions()) if (t.getAction().equals("_phase") && t.getValue() > 0) hasPhase = true;
            if (hasPhase) {
                boolean okPhase = progress != null;
                if (okPhase) {
                    Sync pb = passiveBindings.get(new Endpoint(q.getName(), progress));
                    okPhase = pb != null && pb.getActive().equals(new Endpoint(name, "_phase"))
                            && pb.getPassives().equals(Collections.singletonList(new Endpoint(q.getName(), progress)));
                }
                if (!okPhase) {
                    reason[0] = "PH service phase transitions must be enabled only while its queue is busy.";
                    return null;
                }
            }
            int n = clock.getStates().size();
            if (n > 256) {
                reason[0] = "PH service clock exceeds the 256-phase inspection limit.";
                return null;
            }
            double[][] tT = new double[n][n];
            LinkedHashMap<String, double[][]> marked = new LinkedHashMap<String, double[][]>();
            for (String a : routes.keySet()) marked.put(a, new double[n][n]);
            for (Transition t : clock.getTransitions()) {
                int i = clock.stateIndex(t.getSource()), j = clock.stateIndex(t.getTarget());
                if (t.getAction().equals("_phase")) {
                    if (i != j) tT[i][j] += t.getValue();
                } else {
                    marked.get(t.getAction())[i][j] += t.getValue();
                }
            }
            double[][] d1 = new double[n][n];
            for (double[][] mk : marked.values()) addInPlace(d1, mk);
            double[] exits = rowSums(d1);
            double[] trs = rowSums(tT);
            for (int i = 0; i < n; i++) tT[i][i] = -(trs[i] + exits[i]);
            boolean anyExit = false;
            for (double e : exits) if (e > 0) anyExit = true;
            if (!anyExit) {
                reason[0] = "PH service must eventually complete.";
                return null;
            }
            double[] alpha, visits;
            try {
                double[][] embedded = LalMamNum.solve(scale(tT, -1), d1);
                double[] ones = new double[n];
                Arrays.fill(ones, 1.0);
                if (!allFinite(embedded) || min(embedded) < -1e-10 || !allclose(rowSums(embedded), ones, 0, 1e-10)) {
                    reason[0] = "Service completion phase transitions must form a stochastic matrix.";
                    return null;
                }
                for (double[] row : embedded) {
                    double rs = 0;
                    for (int j = 0; j < row.length; j++) { row[j] = Math.max(row[j], 0); rs += row[j]; }
                    for (int j = 0; j < row.length; j++) row[j] /= rs;
                }
                if (!uniqueClosedClass(adjacency(embedded))) {
                    reason[0] = "The service completion phase chain must have one closed class.";
                    return null;
                }
                alpha = stationaryGenerator(sub(embedded, eye(n)));
                if (!allFinite(alpha) || min(alpha) < -1e-10 || sum(alpha) <= 0) {
                    reason[0] = "Service completion phase probabilities are invalid.";
                    return null;
                }
                for (int j = 0; j < n; j++) alpha[j] = Math.max(alpha[j], 0);
                double alphaSum = sum(alpha);
                for (int j = 0; j < n; j++) alpha[j] /= alphaSum;
                visits = LalMamNum.solve(scale(transpose(tT), -1), alpha);
            } catch (ArithmeticException exc) {
                reason[0] = "PH service subgenerator must be transient.";
                return null;
            }
            double mean = sum(visits);
            if (Double.isNaN(mean) || Double.isInfinite(mean) || mean <= 0 || min(visits) < -1e-10) {
                reason[0] = "PH service subgenerator must be transient.";
                return null;
            }
            boolean phaseDependent = false;
            double markingScale = Math.max(maxAbs(d1), Double.MIN_NORMAL);
            double[] ones = new double[n];
            Arrays.fill(ones, 1.0);
            for (Map.Entry<String, double[][]> e : marked.entrySet()) {
                double probability = dot(vm(visits, e.getValue()), ones);
                if (probability < -1e-10 || probability > 1 + 1e-10) {
                    reason[0] = "PH completion routing probabilities are invalid.";
                    return null;
                }
                routes.get(e.getKey()).probability = Math.max(0.0, Math.min(1.0, probability));
                if (maxAbs(sub(e.getValue(), scale(d1, probability))) > 1e-10 * markingScale) phaseDependent = true;
            }
            Clock c = new Clock();
            c.agent = clock;
            c.routes = routes;
            c.t = tT;
            c.alpha = alpha;
            c.mean = mean;
            c.busyPhases = new double[n];
            for (int i = 0; i < n; i++) c.busyPhases[i] = visits[i] / mean;
            c.phaseDependentRouting = phaseDependent;
            double[][] outer = new double[n][n];
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) outer[i][j] = exits[i] * alpha[j];
            c.correlatedReset = maxAbs(sub(d1, outer)) > 1e-10 * markingScale;
            match.clocks.put(q.getName(), c);
            clockNames.add(name);
        }
        List<AgentRecord> sources = new ArrayList<AgentRecord>();
        for (AgentRecord a : snapshot.getAgents().values()) {
            if (!queueNames.contains(a.getName()) && !clockNames.contains(a.getName())) sources.add(a);
        }
        if (sources.isEmpty()) {
            reason[0] = "MAP network lowering requires independent MAP or MMAP sources.";
            return null;
        }
        for (AgentRecord source : sources) {
            if (!phaseStates(source)) {
                reason[0] = "MAP network lowering requires MAP or MMAP source agents.";
                return null;
            }
            LinkedHashSet<String> mk = new LinkedHashSet<String>();
            for (Transition t : source.getTransitions()) if (!t.getAction().equals("_phase")) mk.add(t.getAction());
            match.marks.put(source.getName(), new ArrayList<String>(mk));
            if (mk.isEmpty()) {
                reason[0] = "Every MAP network source must have a mark.";
                return null;
            }
        }
        for (Sync s : syncs) {
            Endpoint active = s.getActive();
            List<Endpoint> partners = s.getPassives();
            if (clockNames.contains(active.getAgent())) {
                String qname = null;
                for (Map.Entry<String, Clock> e : match.clocks.entrySet()) {
                    if (e.getValue().agent.getName().equals(active.getAgent())) { qname = e.getKey(); break; }
                }
                Clock entry = match.clocks.get(qname);
                QueueInfo qinfo = snapshot.agent(qname).getQueueInfo();
                if (entry.routes.containsKey(active.getAction())) {
                    Route route = entry.routes.get(active.getAction());
                    if (!partners.equals(route.partners)) {
                        reason[0] = "Unsupported PH completion synchronization.";
                        return null;
                    }
                    if (route.target != null) match.sync.put(active, route.target);
                } else if (active.getAction().equals("_phase")) {
                    if (qinfo.servicePhase == null
                            || !partners.equals(Collections.singletonList(new Endpoint(qname, qinfo.servicePhase)))) {
                        reason[0] = "Unsupported PH progress synchronization.";
                        return null;
                    }
                } else {
                    reason[0] = "Unsupported PH clock action.";
                    return null;
                }
                continue;
            }
            if (partners.size() != 1 || !queueNames.contains(partners.get(0).getAgent())) {
                reason[0] = "MAP network routing requires one queue input per synchronized event.";
                return null;
            }
            String target = partners.get(0).getAgent();
            String action = partners.get(0).getAction();
            if (!snapshot.agent(target).getQueueInfo().arrivals.contains(action)) {
                reason[0] = "MAP network routing can only target queue arrivals.";
                return null;
            }
            if (match.marks.containsKey(active.getAgent())) {
                if (!match.marks.get(active.getAgent()).contains(active.getAction())) {
                    reason[0] = "The MAP phase action must not be synchronized.";
                    return null;
                }
            } else if (queueNames.contains(active.getAgent())) {
                if (!snapshot.agent(active.getAgent()).getQueueInfo().routes.containsKey(active.getAction())) {
                    reason[0] = "MAP network routing must use declared queue departures.";
                    return null;
                }
            } else {
                reason[0] = "Unsupported MAP network synchronization.";
                return null;
            }
            match.sync.put(active, target);
        }
        LinkedHashSet<String> targets = new LinkedHashSet<String>();
        for (AgentRecord source : sources) {
            for (String mk : match.marks.get(source.getName())) {
                String t = match.sync.get(new Endpoint(source.getName(), mk));
                if (t == null) {
                    reason[0] = "Every MAP source mark must feed a queue.";
                    return null;
                }
                targets.add(t);
            }
        }
        if (targets.size() != 1 && !allowSplit) {
            reason[0] = "All source marks must feed the same queue to preserve their shared phases.";
            return null;
        }
        match.queues = queues;
        match.sources = sources;
        match.target = targets.size() == 1 ? targets.iterator().next() : null;
        reason[0] = "";
        return match;
    }

    static List<String> sourceMarks(Match match) {
        List<String> out = new ArrayList<String>();
        for (AgentRecord s : match.sources) for (String mk : match.marks.get(s.getName())) out.add(s.getName() + "." + mk);
        return Collections.unmodifiableList(out);
    }

    public static LalMamResult solveComposition(Composition model, double tol, int maxIter, boolean verbose,
                                                long maxPhases, String trafficMethod, String compressMethod,
                                                double fitTime, double fitTolerance) {
        return solve(model.getModel(), Boolean.TRUE.equals(model.getSourceTruncated()), tol, maxIter, verbose,
                maxPhases, trafficMethod, compressMethod, fitTime, fitTolerance);
    }

    public static LalMamResult solve(LalModel snapshot, boolean truncated, double tol, int maxIter, boolean verbose,
                                     long maxPhases, String trafficMethod, String compressMethod,
                                     double fitTime, double fitTolerance) {
        LalCore.validateModel(snapshot, true);
        String[] reason = new String[1];
        Match match = recognize(snapshot, false, reason);
        if (match == null) throw refuse("Model", reason[0]);
        List<AgentRecord> queues = match.queues, sources = match.sources;
        long phaseOrder = 1;
        int markCount = 0;
        double localBytes = 0;
        for (AgentRecord s : sources) {
            int ns = s.getStates().size();
            phaseOrder = satMul(phaseOrder, ns);
            int nm = match.marks.get(s.getName()).size();
            markCount += nm;
            localBytes += (double) ns * ns * (nm + 2) * 8;
        }
        if (queues.size() > 100 || markCount > 64 || localBytes > 32.0 * MIB) {
            throw refuse("StateSpace", "MAP network exceeds its queue, mark or source-storage limit.");
        }
        List<double[][][]> streams = new ArrayList<double[][][]>();
        Map<String, double[]> sourceDistributions = new HashMap<String, double[]>();
        Map<String, Double> actionRates = new HashMap<String, Double>();
        double offered = 0.0;
        for (AgentRecord source : sources) {
            int np = source.getStates().size();
            double[][] d0 = new double[np][np];
            List<String> mks = match.marks.get(source.getName());
            LinkedHashMap<String, double[][]> marked = new LinkedHashMap<String, double[][]>();
            for (String mk : mks) marked.put(mk, new double[np][np]);
            double[] phaseReward = new double[np];
            for (Transition t : source.getTransitions()) {
                int i = source.stateIndex(t.getSource()), j = source.stateIndex(t.getTarget());
                if (t.getAction().equals("_phase")) {
                    phaseReward[i] += t.getValue();
                    if (i != j) d0[i][j] += t.getValue();
                } else {
                    marked.get(t.getAction())[i][j] += t.getValue();
                }
            }
            double[][] d1 = new double[np][np];
            for (double[][] mk : marked.values()) addInPlace(d1, mk);
            double[] r0 = rowSums(d0), r1 = rowSums(d1);
            for (int i = 0; i < np; i++) d0[i][i] = -(r0[i] + r1[i]);
            if (!irreducible(add(d0, d1))) {
                throw refuse("Model", "MAP network source phase processes must be irreducible.");
            }
            double[] pi = stationaryGenerator(add(d0, d1));
            sourceDistributions.put(source.getName(), pi);
            actionRates.put(source.getName() + "._phase", dot(pi, phaseReward));
            for (Map.Entry<String, double[][]> e : marked.entrySet()) {
                double rate = sum(vm(pi, e.getValue()));
                actionRates.put(source.getName() + "." + e.getKey(), rate);
                offered += rate;
            }
            double[][][] stream = new double[2 + marked.size()][][];
            stream[0] = d0;
            stream[1] = d1;
            int k = 2;
            for (double[][] mk : marked.values()) stream[k++] = mk;
            streams.add(stream);
        }
        if (offered <= 0) {
            throw refuse("Model", "MAP network decomposition requires a positive offered arrival rate.");
        }
        Map<String, Object> fittedDiagnostics = null;
        String selected = trafficMethod;
        if ("auto".equals(selected)) {
            selected = phaseOrder <= Math.min(64, maxPhases) ? "exact" : streams.size() > 1 ? "interpos" : "compress";
        }
        boolean materialize = (double) phaseOrder * phaseOrder * (markCount + 2) * 8 <= 32.0 * MIB;
        if ("exact".equals(selected) && phaseOrder > Math.min(64, maxPhases)) {
            throw refuse("StateSpace", "MAP network exceeds the exact source phase limit.");
        }
        double[][][] aggregate = null;
        if (materialize) {
            aggregate = streams.get(0);
            for (int k = 1; k < streams.size(); k++) aggregate = mmapSuper(aggregate, streams.get(k));
        }
        List<String> markLabels = sourceMarks(match);
        if (!"exact".equals(selected)) {
            Map<String, Object> description = new LinkedHashMap<String, Object>();
            description.put("streams", streams);
            description.put("marks", markLabels);
            LalTraffic.Fit fit = LalTraffic.fitTraffic(description, aggregate, selected, compressMethod, fitTime, fitTolerance);
            fittedDiagnostics = new LinkedHashMap<String, Object>();
            fittedDiagnostics.put("kind", "offered");
            fittedDiagnostics.put("method", selected);
            fittedDiagnostics.put("exact", false);
            fittedDiagnostics.put("feasible", true);
            fittedDiagnostics.put("marks", markLabels);
            fittedDiagnostics.put("original_streams", Collections.unmodifiableList(streams));
            fittedDiagnostics.put("original_matrices", aggregate);
            fittedDiagnostics.put("fitted_matrices", fit.fitted);
            fittedDiagnostics.put("fit_time", fitTime);
            fittedDiagnostics.put("fit_tolerance", fitTolerance);
            fittedDiagnostics.put("original_rates", fit.beforeRate);
            fittedDiagnostics.put("fitted_rates", fit.afterRate);
            fittedDiagnostics.put("original_count_covariance", fit.beforeCov);
            fittedDiagnostics.put("fitted_count_covariance", fit.afterCov);
            fittedDiagnostics.put("rate_error", fit.rateError);
            fittedDiagnostics.put("count_covariance_error", fit.covarianceError);
            if ("auto".equals(trafficMethod)) {
                fittedDiagnostics.put("fallback_reason", "Exact source superposition has " + phaseOrder + " phases.");
            }
            aggregate = fit.fitted;
        }
        if (aggregate == null || aggregate[0].length > maxPhases) {
            throw refuse("StateSpace", "MAP network traffic exceeds the configured phase limit.");
        }
        for (Clock c : match.clocks.values()) {
            if ((long) aggregate[0].length * c.agent.getStates().size() > maxPhases) {
                throw refuse("StateSpace", "MAP/PH station exceeds the configured phase limit.");
            }
        }
        double[][] d0 = aggregate[0], d1 = aggregate[1];
        int nq = queues.size();
        Map<String, Integer> queueIndex = new HashMap<String, Integer>();
        for (int i = 0; i < nq; i++) queueIndex.put(queues.get(i).getName(), i);
        double[][] routing = new double[nq][nq];
        for (int i = 0; i < nq; i++) {
            AgentRecord q = queues.get(i);
            Clock c = match.clocks.get(q.getName());
            if (c != null) {
                for (Route r : c.routes.values()) if (r.target != null) routing[i][queueIndex.get(r.target)] += r.probability;
            } else {
                for (Map.Entry<String, Double> r : q.getQueueInfo().routes.entrySet()) {
                    String t = match.sync.get(new Endpoint(q.getName(), r.getKey()));
                    if (t != null) routing[i][queueIndex.get(t)] += r.getValue();
                }
            }
        }
        if (spectralRadius(routing) >= 1 - 1e-12) throw refuse("Stability", "MAP network routing must be open.");
        double[] external = new double[nq];
        external[queueIndex.get(match.target)] = offered;
        double[] traffic;
        try {
            traffic = LalMamNum.solve(sub(eye(nq), transpose(routing)), external);
        } catch (ArithmeticException exc) {
            throw refuse("Numerical", "MAP network traffic equations are singular.", exc);
        }
        if (!allFinite(traffic) || min(traffic) < -1e-10) {
            throw refuse("Numerical", "MAP network traffic equations produced invalid rates.");
        }
        for (int i = 0; i < nq; i++) traffic[i] = Math.max(traffic[i], 0);
        for (int i = 0; i < nq; i++) {
            if (traffic[i] <= 0 && match.clocks.containsKey(queues.get(i).getName())) {
                throw refuse("Initial", "A PH station with no arrivals can retain an initial-dependent idle phase.");
            }
        }
        double[] serviceMeans = new double[nq];
        for (int i = 0; i < nq; i++) {
            Clock c = match.clocks.get(queues.get(i).getName());
            serviceMeans[i] = c != null ? c.mean : 1.0 / queues.get(i).getQueueInfo().serviceRate;
        }
        for (int i = 0; i < nq; i++) {
            if (traffic[i] * serviceMeans[i] >= queues.get(i).getQueueInfo().servers * (1 - 1e-12)) {
                throw refuse("Stability", "A MAP network queue is unstable or critically loaded.");
            }
        }
        if (fittedDiagnostics != null && offered > 0) {
            double fittedTotal = sum((double[]) fittedDiagnostics.get("fitted_rates"));
            for (int i = 0; i < nq; i++) {
                if (traffic[i] * (fittedTotal / offered) * serviceMeans[i] >= queues.get(i).getQueueInfo().servers * (1 - 1e-12)) {
                    throw refuse("Stability", "Traffic fitting makes a MAP network queue unstable.");
                }
            }
        }
        double nativeScale = Math.max(maxAbs(d0), maxAbs(d1));
        for (int i = 0; i < nq; i++) {
            Clock c = match.clocks.get(queues.get(i).getName());
            nativeScale = Math.max(nativeScale, c != null ? maxAbs(c.t) : queues.get(i).getQueueInfo().serviceRate);
        }
        if (Double.isNaN(nativeScale) || Double.isInfinite(nativeScale) || nativeScale <= 0) {
            throw refuse("Numerical", "MAP network has an invalid time scale.");
        }
        Network network = new Network("LAL_MAP_Network");
        Source nativeSource = new Source(network, "LALSource");
        Queue[] nativeQueues = new Queue[nq];
        for (int i = 0; i < nq; i++) nativeQueues[i] = new Queue(network, "LALQueue" + i, SchedStrategy.FCFS);
        Sink sink = new Sink(network, "LALSink");
        JobClass job = new OpenClass(network, "LALClass");
        nativeSource.setArrival(job, new MAP(toMatrix(scale(d0, 1.0 / nativeScale)), toMatrix(scale(d1, 1.0 / nativeScale))));
        for (int i = 0; i < nq; i++) {
            Clock c = match.clocks.get(queues.get(i).getName());
            nativeQueues[i].setNumberOfServers(queues.get(i).getQueueInfo().servers);
            if (c != null) {
                nativeQueues[i].setService(job, new PH(toMatrix(new double[][]{c.alpha}), toMatrix(scale(c.t, 1.0 / nativeScale))));
            } else {
                nativeQueues[i].setService(job, new Exp(queues.get(i).getQueueInfo().serviceRate / nativeScale));
            }
        }
        RoutingMatrix route = network.initRoutingMatrix();
        route.set(job, job, nativeSource, nativeQueues[queueIndex.get(match.target)], 1.0);
        for (int i = 0; i < nq; i++) {
            double exitProbability = 1.0 - sum(routing[i]);
            for (int j = 0; j < nq; j++) {
                if (routing[i][j] != 0) route.set(job, job, nativeQueues[i], nativeQueues[j], routing[i][j]);
            }
            if (exitProbability > 1e-14) route.set(job, job, nativeQueues[i], sink, exitProbability);
        }
        network.link(route);
        SolverOptions options = SolverMAM.defaultOptions();
        options.method = "dec.source";
        options.tol = tol;
        options.iter_max = maxIter;
        options.verbose(verbose);
        options.config.space_max = (int) Math.min(Integer.MAX_VALUE, maxPhases);
        Matrix[] nativeMeasures = nativeAvg(network, options);
        Matrix qn = nativeMeasures[0];
        Matrix tn = nativeMeasures[1];
        double fittedRatio = 1.0;
        if (fittedDiagnostics != null && offered > 0) fittedRatio = sum((double[]) fittedDiagnostics.get("fitted_rates")) / offered;
        LalTable queueTable = new LalTable("Agent", "QLen", "Busy", "Util", "ArvR", "Tput", "RespT");
        for (int i = 0; i < nq; i++) {
            double qlen = qn.get(network.getStationIndex("LALQueue" + i), 0);
            if (Double.isNaN(qlen) || Double.isInfinite(qlen) || qlen < 0) {
                throw refuse("Numerical", "Native MAM decomposition returned an invalid queue length.");
            }
            double nativeThroughput = tn.get(network.getStationIndex("LALQueue" + i), 0) * nativeScale;
            double expectedThroughput = (fittedDiagnostics != null && offered > 0) ? traffic[i] * fittedRatio : traffic[i];
            double throughputScale = Math.max(Math.abs(expectedThroughput), Double.MIN_NORMAL);
            if (Double.isNaN(nativeThroughput) || Double.isInfinite(nativeThroughput)
                    || Math.abs(nativeThroughput - expectedThroughput) > 1e-6 * throughputScale) {
                throw refuse("Numerical", "Native MAM decomposition did not preserve the station traffic rate.");
            }
            int servers = queues.get(i).getQueueInfo().servers;
            double utilization = traffic[i] * serviceMeans[i] / servers;
            double busy = servers == 1 ? utilization : Double.NaN;
            double response = traffic[i] > 0 ? qlen / traffic[i] : Double.NaN;
            queueTable.addRow(queues.get(i).getName(), qlen, busy, utilization, traffic[i], traffic[i], response);
        }
        Map<String, String> clockOwner = new HashMap<String, String>();
        for (Map.Entry<String, Clock> e : match.clocks.entrySet()) clockOwner.put(e.getValue().agent.getName(), e.getKey());
        LalTable stateTable = new LalTable("Agent", "State", "Probability");
        for (String name : snapshot.agentNames()) {
            AgentRecord agent = snapshot.agent(name);
            if (sourceDistributions.containsKey(name)) {
                double[] pi = sourceDistributions.get(name);
                for (int i = 0; i < agent.getStates().size(); i++) stateTable.addRow(name, agent.getStates().get(i), pi[i]);
            } else if (!clockOwner.containsKey(name)) {
                stateTable.addRow(name, "unavailable", Double.NaN);
            } else {
                String qname = clockOwner.get(name);
                Clock c = match.clocks.get(qname);
                double u = traffic[queueIndex.get(qname)] * c.mean;
                boolean unavailable = c.correlatedReset || c.phaseDependentRouting;
                for (int i = 0; i < agent.getStates().size(); i++) {
                    double p = unavailable ? Double.NaN : (1 - u) * c.alpha[i] + u * c.busyPhases[i];
                    stateTable.addRow(name, agent.getStates().get(i), p);
                }
            }
        }
        for (int i = 0; i < nq; i++) {
            AgentRecord q = queues.get(i);
            Clock c = match.clocks.get(q.getName());
            if (c != null) {
                for (Map.Entry<String, Route> e : c.routes.entrySet()) {
                    actionRates.put(c.agent.getName() + "." + e.getKey(), traffic[i] * e.getValue().probability);
                }
                double[] phaseReward = new double[c.agent.getStates().size()];
                for (Transition t : c.agent.getTransitions()) {
                    if (t.getAction().equals("_phase")) phaseReward[c.agent.stateIndex(t.getSource())] += t.getValue();
                }
                actionRates.put(c.agent.getName() + "._phase", traffic[i] * c.mean * dot(c.busyPhases, phaseReward));
            } else {
                for (Map.Entry<String, Double> r : q.getQueueInfo().routes.entrySet()) {
                    actionRates.put(q.getName() + "." + r.getKey(), traffic[i] * r.getValue());
                }
            }
        }
        LinkedHashSet<String> labels = new LinkedHashSet<String>();
        for (String name : snapshot.agentNames()) {
            for (Transition t : snapshot.agent(name).getTransitions()) if (t.isActive()) labels.add(name + "." + t.getAction());
        }
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (String l : labels) {
            Double v = actionRates.get(l);
            if (v == null) throw new IllegalStateException("MAP network lowering has no rate for action " + l);
            actionTable.addRow(l, v);
        }
        for (LalTable t : new LalTable[]{stateTable, actionTable, queueTable}) {
            t.setAttr("method", "dec.source");
            t.setAttr("exact", false);
            t.setAttr("truncated", truncated);
        }
        double[] back = mv(transpose(routing), traffic);
        double residual = 0;
        for (int i = 0; i < nq; i++) residual = Math.max(residual, Math.abs(traffic[i] - external[i] - back[i]));
        LalMamResult result = new LalMamResult();
        result.stateTable = stateTable;
        result.actionTable = actionTable;
        result.queueMeasures = queueTable;
        result.residual = residual;
        result.truncated = truncated;
        result.exact = false;
        result.method = "dec.source";
        if (fittedDiagnostics != null) {
            result.traffic = fittedDiagnostics;
            result.fallbackReason = (String) fittedDiagnostics.get("fallback_reason");
        } else {
            Map<String, Object> tr = new LinkedHashMap<String, Object>();
            tr.put("kind", "offered");
            tr.put("method", "mmap_super");
            tr.put("exact", true);
            tr.put("marks", markLabels);
            tr.put("original_streams", Collections.unmodifiableList(streams));
            tr.put("matrices", aggregate);
            result.traffic = tr;
        }
        List<String> phaseDep = new ArrayList<String>(), corr = new ArrayList<String>(), unavail = new ArrayList<String>();
        for (Map.Entry<String, Clock> e : match.clocks.entrySet()) {
            if (e.getValue().phaseDependentRouting) phaseDep.add(e.getKey());
            if (e.getValue().correlatedReset) corr.add(e.getKey());
            if (e.getValue().correlatedReset || e.getValue().phaseDependentRouting) unavail.add(e.getValue().agent.getName());
        }
        String approximation = "Native MAM network decomposition; queue-state distributions unavailable.";
        if (!phaseDep.isEmpty()) approximation += " Service-phase-dependent routing is replaced by its mean probabilities.";
        if (!corr.isEmpty()) approximation += " Correlated service resets are replaced by independent PH services.";
        result.extras.put("native_method", "dec.source");
        result.extras.put("native_time_scale", nativeScale);
        List<String> unavailableBusy = new ArrayList<String>();
        for (AgentRecord q : queues) if (q.getQueueInfo().servers > 1) unavailableBusy.add(q.getName());
        result.extras.put("unavailable_busy_probabilities", unavailableBusy);
        result.extras.put("residual_kind", "traffic_balance");
        result.extras.put("approximation", approximation);
        result.extras.put("phase_dependent_routing", phaseDep);
        result.extras.put("correlated_service_reset", corr);
        result.extras.put("unavailable_clock_phases", unavail);
        result.extras.put("converged", null);
        result.extras.put("native_internal_fitting", "not exposed by native dec.source");
        result.extras.put("tolerance", tol);
        result.extras.put("max_iterations", maxIter);
        result.extras.put("source_matrices", new double[][][]{d0, d1});
        result.extras.put("source_marks", markLabels);
        result.extras.put("routing", routing);
        result.extras.put("queue_rates", traffic);
        return result;
    }
}
