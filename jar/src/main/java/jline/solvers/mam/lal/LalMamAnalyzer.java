package jline.solvers.mam.lal;

import jline.io.LineUnsupportedException;
import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.Endpoint;
import jline.lang.lal.LalCtmc;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
import jline.lang.lal.MinSync;
import jline.lang.lal.QueueInfo;
import jline.lang.lal.Sync;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

import static jline.solvers.mam.lal.LalMamNum.refuse;

/**
 * Dispatch, applicability gate, queue measures, capabilities and diagnostics of
 * SolverMAM on a LAL {@link Composition} (the Composition branches of Python
 * {@code solver_mam/__init__.py}).
 */
public final class LalMamAnalyzer {
    private LalMamAnalyzer() {}

    /** The LAL option set of SolverMAM (Python {@code SolverMAMOptions} lal_* fields). */
    public static final class Options {
        public String method = "default";
        public double tol = 1e-4;
        public int maxIter = 100;
        public boolean verbose = false;
        public long maxPhases = 64;
        public long maxStates = 50000;
        public String levelAgent = null;
        public String trafficMethod = "auto";
        public String compressMethod = "exponential";
        public double fitTime = 1.0;
        public double fitTolerance = 0.05;

        public Options copy() {
            Options o = new Options();
            o.method = method; o.tol = tol; o.maxIter = maxIter; o.verbose = verbose;
            o.maxPhases = maxPhases; o.maxStates = maxStates; o.levelAgent = levelAgent;
            o.trafficMethod = trafficMethod; o.compressMethod = compressMethod;
            o.fitTime = fitTime; o.fitTolerance = fitTolerance;
            return o;
        }

        @Override
        public String toString() {
            return "Options(method=" + method + ", tol=" + tol + ", max_iter=" + maxIter + ", verbose=" + verbose
                    + ", lal_max_phases=" + maxPhases + ", lal_max_states=" + maxStates
                    + ", lal_level_agent=" + levelAgent + ", lal_traffic_method=" + trafficMethod
                    + ", lal_compress_method=" + compressMethod + ", lal_fit_time=" + fitTime
                    + ", lal_fit_tolerance=" + fitTolerance + ")";
        }
    }

    private static final List<String> NETWORK_METHODS = Arrays.asList("jackson", "dec.source", "parallelqbd", "marked.thinning");
    private static final List<String> TRAFFIC_METHODS = Arrays.asList("auto", "exact", "compress", "interpos");
    private static final BigInteger HUGE = BigInteger.TEN.pow(100);

    private static boolean exactTraffic(Options o) {
        return "auto".equals(o.trafficMethod) || "exact".equals(o.trafficMethod);
    }

    /** Snapshot signature used to invalidate a cached result. */
    public static String signature(Composition model, Options options) {
        return model.getModel().toString() + "|" + Boolean.TRUE.equals(model.getSourceTruncated()) + "|" + options;
    }

    private static List<AgentRecord> unbounded(LalModel snapshot) {
        List<AgentRecord> out = new ArrayList<AgentRecord>();
        for (AgentRecord a : snapshot.getAgents().values()) if (a.isUnboundedQueue()) out.add(a);
        return out;
    }

    private static AgentRecord level(LalModel snapshot, Options o) {
        String[] r = new String[1];
        return LalQbd.structure(snapshot, Long.MAX_VALUE, Long.MAX_VALUE, o.levelAgent, r);
    }

    /**
     * Python {@code supportsModelMethod} on a composition: {@code null} when the
     * method applies, else the reason it does not.
     */
    public static String supports(Composition model, Options o, String method) {
        LalModel snapshot = model.getModel();
        if (o.maxPhases <= 0 || o.maxStates <= 0) return "lal_max_phases and lal_max_states must be positive integers.";
        java.util.SortedSet<String> features = jline.lang.lal.LalCore.modelFeatures(snapshot);
        if (!features.isEmpty() || snapshot.hasDiscreteAgent()) {
            return "SolverMAM LAL methods recognize timed hand-declared agents only; the composition uses "
                    + (features.isEmpty() ? "discrete-time" : jline.lang.lal.LalCore.joinFeatures(features)) + " actions.";
        }
        List<AgentRecord> unb = unbounded(snapshot);
        if (!unb.isEmpty()) {
            if (unb.size() > 1 || "jackson".equals(method)) {
                if (!"default".equals(method) && !NETWORK_METHODS.contains(method)) {
                    return "Multiple unbounded queues require jackson, dec.source, parallelqbd or marked.thinning.";
                }
                if (o.levelAgent != null) return "This network lowering does not select a single level agent.";
                if (!TRAFFIC_METHODS.contains(o.trafficMethod)) return "lal_traffic_method must be auto, exact, compress or interpos.";
                String[] r = new String[1];
                Object recognized = LalJackson.recognize(snapshot, r);
                String jacksonReason = r[0];
                if (!Arrays.asList("dec.source", "parallelqbd", "marked.thinning").contains(method) && recognized != null) {
                    if (!exactTraffic(o)) return "Jackson lowering does not use marked-traffic fitting.";
                    return null;
                }
                if ("jackson".equals(method)) return r[0];
                String[] mr = new String[1];
                recognized = LalMapNetwork.recognize(snapshot, false, mr);
                String mapReason = mr[0];
                if ("dec.source".equals(method)) return recognized != null ? null : mapReason;
                String[] pr = new String[1];
                Object parallel = LalParallelQbd.recognize(snapshot, pr);
                String parallelReason = pr[0];
                if (!"marked.thinning".equals(method) && parallel != null) {
                    if (exactTraffic(o)) return null;
                    if ("parallelqbd".equals(method)) return "Parallel QBD currently requires exact source phases.";
                }
                if ("parallelqbd".equals(method)) return parallelReason;
                if (!"marked.thinning".equals(method) && recognized != null) return null;
                String[] sr = new String[1];
                recognized = LalMapNetwork.recognize(snapshot, true, sr);
                String reason = sr[0];
                if (recognized == null && "default".equals(method)) {
                    // Each recognizer was tried in turn: report why each refused,
                    // not only the last one consulted.
                    if (parallel != null) parallelReason = "Parallel QBD currently requires exact source phases.";
                    reason = "No LAL network lowering applies. jackson: " + jacksonReason + " dec.source: " + mapReason
                            + " parallelqbd: " + parallelReason + " marked.thinning: " + reason;
                }
                return recognized != null ? null : reason;
            }
            if (o.levelAgent != null && !o.levelAgent.equals(unb.get(0).getName())) {
                return "Infinite QBD requires the unbounded queue as its selected level.";
            }
            if (!"default".equals(method) && !"infiniteqbd".equals(method)) {
                return "Unbounded LAL queues support the infiniteqbd MAM method.";
            }
            if (!TRAFFIC_METHODS.contains(o.trafficMethod)) return "lal_traffic_method must be auto, exact, compress or interpos.";
            return null;
        }
        if (!"default".equals(method) && !"finiteqbd".equals(method) && !"reachableqbd".equals(method)) {
            return "Finite LAL compositions support the finiteqbd and reachableqbd MAM methods.";
        }
        if ("reachableqbd".equals(method) && !exactTraffic(o)) return "reachableqbd does not use traffic reduction.";
        if (!TRAFFIC_METHODS.contains(o.trafficMethod)) return "lal_traffic_method must be auto, exact, compress or interpos.";
        boolean bound = "exact".equals(o.trafficMethod) && !"reachableqbd".equals(method);
        String[] r = new String[1];
        AgentRecord lv = LalQbd.structure(snapshot, bound ? o.maxPhases : Long.MAX_VALUE,
                bound ? o.maxStates : Long.MAX_VALUE, o.levelAgent, r);
        return lv != null ? null : r[0];
    }

    private static boolean isStateSpace(LineUnsupportedException e) {
        return "LINE:unsupported:StateSpace".equals(e.getIdentifier());
    }

    /** Python {@code SolverMAM.runAnalyzer} on a composition. */
    public static LalMamResult run(Composition model, Options o) {
        String reason0 = supports(model, o, o.method);
        if (reason0 != null) throw refuse("Method", reason0);
        if (Double.isNaN(o.tol) || Double.isInfinite(o.tol) || o.tol <= 0 || o.maxIter <= 0) {
            throw new IllegalArgumentException("LAL MAM tol and max_iter must be finite and positive");
        }
        String signature = signature(model, o);
        LalModel snapshot = model.getModel();
        List<AgentRecord> unb = unbounded(snapshot);
        boolean hasUnbounded = !unb.isEmpty();
        String trafficMethod = o.trafficMethod;
        String fallbackReason = null;
        LalMamResult reachable = null;
        LalMamResult result;
        boolean useNetwork = unb.size() > 1 || NETWORK_METHODS.contains(o.method);
        Object jacksonMatch = null, mapMatch = null, parallelMatch = null;
        if (useNetwork) {
            String[] r = new String[1];
            jacksonMatch = LalJackson.recognize(snapshot, r);
            mapMatch = LalMapNetwork.recognize(snapshot, false, r);
            parallelMatch = LalParallelQbd.recognize(snapshot, r);
        }
        if (useNetwork && ("jackson".equals(o.method) || ("default".equals(o.method) && jacksonMatch != null))) {
            reachable = LalJackson.solveComposition(model, o.maxStates);
        } else if (useNetwork && ("parallelqbd".equals(o.method)
                || ("default".equals(o.method) && parallelMatch != null && exactTraffic(o)))) {
            try {
                reachable = LalParallelQbd.solveComposition(model, o.maxPhases, o.maxStates, o.maxIter, o.tol);
            } catch (LineUnsupportedException exc) {
                if (!"default".equals(o.method) || !isStateSpace(exc)) throw exc;
                String[] r = new String[1];
                if (LalMapNetwork.recognize(snapshot, true, r) == null) throw exc;
                fallbackReason = "Exact parallel QBD exceeded a resource limit: " + exc.getMessage();
                if (mapMatch != null) {
                    reachable = LalMapNetwork.solveComposition(model, o.tol, o.maxIter, o.verbose, o.maxPhases,
                            o.trafficMethod, o.compressMethod, o.fitTime, o.fitTolerance);
                } else {
                    reachable = LalMarkedNetwork.solveComposition(model, o.tol, o.maxIter, o.verbose, o.maxPhases,
                            o.trafficMethod, o.compressMethod, o.fitTime, o.fitTolerance);
                }
            }
        } else if (useNetwork && ("marked.thinning".equals(o.method) || ("default".equals(o.method) && mapMatch == null))) {
            reachable = LalMarkedNetwork.solveComposition(model, o.tol, o.maxIter, o.verbose, o.maxPhases,
                    o.trafficMethod, o.compressMethod, o.fitTime, o.fitTolerance);
        } else if (useNetwork) {
            reachable = LalMapNetwork.solveComposition(model, o.tol, o.maxIter, o.verbose, o.maxPhases,
                    o.trafficMethod, o.compressMethod, o.fitTime, o.fitTolerance);
        } else if (!hasUnbounded && "reachableqbd".equals(o.method)) {
            reachable = LalReachableQbd.solveComposition(model, o.maxPhases, o.maxStates, o.levelAgent);
        } else if ("auto".equals(trafficMethod)) {
            AgentRecord lv = hasUnbounded ? unb.get(0) : level(snapshot, o);
            BigInteger phaseCount = BigInteger.ONE;
            for (AgentRecord a : snapshot.getAgents().values()) {
                if (!a.getName().equals(lv.getName())) phaseCount = phaseCount.multiply(BigInteger.valueOf(a.getStates().size()));
            }
            BigInteger boundary = phaseCount.multiply(BigInteger.valueOf(lv.getStates().size()));
            if (phaseCount.compareTo(BigInteger.valueOf(o.maxPhases)) > 0 || boundary.compareTo(BigInteger.valueOf(o.maxStates)) > 0) {
                fallbackReason = "Exact QBD requires " + phaseCount + " phases and " + boundary
                        + " boundary states, exceeding configured limits.";
                if (!hasUnbounded) {
                    try {
                        reachable = LalReachableQbd.solveComposition(model, o.maxPhases, o.maxStates, o.levelAgent);
                    } catch (LineUnsupportedException exc) {
                        if (!isStateSpace(exc)) throw exc;
                    }
                }
                if (reachable == null) trafficMethod = snapshot.getAgents().size() > 2 ? "interpos" : "compress";
            } else {
                trafficMethod = "exact";
            }
        }
        if (reachable != null) {
            result = reachable;
        } else if (hasUnbounded && "exact".equals(trafficMethod)) {
            result = LalInfiniteQbd.solveComposition(model, o.maxPhases, o.maxStates, o.levelAgent, o.maxIter, o.tol);
        } else if ("exact".equals(trafficMethod)) {
            try {
                result = LalQbd.solveComposition(model, o.maxPhases, o.maxStates, o.levelAgent);
            } catch (LineUnsupportedException exc) {
                String msg = exc.getMessage() == null ? "" : exc.getMessage();
                if (!"default".equals(o.method)
                        || (!msg.contains("unique closed class") && !"LINE:unsupported:Numerical".equals(exc.getIdentifier()))) {
                    throw exc;
                }
                result = LalReachableQbd.solveComposition(model, o.maxPhases, o.maxStates, o.levelAgent);
                fallbackReason = "Cartesian QBD could not be used (" + msg + "); restricted to initial reachability.";
            }
        } else {
            AgentRecord lv = hasUnbounded ? unb.get(0) : level(snapshot, o);
            result = LalTraffic.solveReduced(model, lv.getName(), trafficMethod, o.compressMethod, o.fitTime,
                    o.fitTolerance, o.maxPhases, o.maxStates, o.maxIter, o.tol);
        }
        if (fallbackReason == null) fallbackReason = result.fallbackReason;
        result.fallbackReason = fallbackReason;
        if (fallbackReason != null) {
            if (result.traffic != null) result.traffic.put("fallback_reason", fallbackReason);
            result.stateTable.setAttr("fallback_reason", fallbackReason);
            result.actionTable.setAttr("fallback_reason", fallbackReason);
            if (result.queueMeasures != null) result.queueMeasures.setAttr("fallback_reason", fallbackReason);
        }
        if (model.isLowered()) {
            // some recognizers name rows agent.action; a lowered model reads them
            // as LINE node events (Q.DEP[Jobs]); getQueueTable keeps the
            // per-route rows it needs in rawActionTable
            result.rawActionTable = result.actionTable;
            result.actionTable = jline.lang.lal.LalMamLowering.relabelActionTable(result.actionTable,
                    model.getLoweredLabels());
        }
        if (!signature.equals(signature(model, o))) {
            throw refuse("Model", "The LAL model or solver options changed during MAM analysis; retry with a stable snapshot.");
        }
        return result;
    }

    /** Python {@code getQueueTable}: measures of the structured queue declarations. */
    public static LalTable queueTable(Composition model, LalMamResult result) {
        if (result.queueMeasures != null) return result.queueMeasures.copy();
        LalModel snapshot = model.getModel();
        Map<Endpoint, String> events = new HashMap<Endpoint, String>();
        for (Sync s : snapshot.getSyncs()) {
            String label = s.getActive().label();
            for (Endpoint p : s.getPassives()) events.put(p, label);
        }
        for (MinSync s : snapshot.getMinSyncs()) {
            String label = s.getActives().get(0).label();
            for (Endpoint e : s.getActives()) events.put(e, label);
            for (Endpoint e : s.getPassives()) events.put(e, label);
        }
        Map<String, Double> actionValues = new HashMap<String, Double>();
        LalTable raw = result.rawActionTable != null ? result.rawActionTable : result.actionTable;
        for (int r = 0; r < raw.size(); r++) {
            actionValues.put(raw.getString(r, "Action"), raw.getDouble(r, "Throughput"));
        }
        LalTable table = new LalTable("Agent", "QLen", "Busy", "Util", "ArvR", "Tput", "RespT");
        for (Map.Entry<String, AgentRecord> e : snapshot.getAgents().entrySet()) {
            String name = e.getKey();
            AgentRecord agent = e.getValue();
            QueueInfo info = agent.getQueueInfo();
            if (info == null) continue;
            double busy = 0, occupancy = 0, busyServers = 0;
            for (int r = 0; r < result.stateTable.size(); r++) {
                if (!name.equals(result.stateTable.getString(r, "Agent"))) continue;
                String state = result.stateTable.getString(r, "State");
                double p = result.stateTable.getDouble(r, "Probability");
                boolean tail = state.startsWith("n_ge_");
                int n = Integer.parseInt(tail ? state.substring(5) : state.substring(2));
                if (!tail) occupancy += n * p;
                if (n != 0) busy += p;
                busyServers += Math.min(n, info.servers) * p;
            }
            if (agent.isUnboundedQueue()) {
                occupancy = result.queueMeans != null ? result.queueMeans.get(name) : result.meanLevel;
            }
            List<String> arrivals = new ArrayList<String>();
            for (String a : info.arrivals) {
                String l = events.get(new Endpoint(name, a));
                if (l != null) arrivals.add(l);
            }
            List<String> departures = new ArrayList<String>();
            for (String a : info.departures) {
                String l = events.get(new Endpoint(name, a));
                departures.add(l != null ? l : name + "." + a);
            }
            if (info.serviceInputs != null) {
                for (String a : info.serviceInputs) {
                    String l = events.get(new Endpoint(name, a));
                    if (l != null) departures.add(l);
                }
            }
            double arrivalRate = throughput(actionValues, arrivals), departureRate = throughput(actionValues, departures);
            double response = departureRate > 0 ? occupancy / departureRate : Double.NaN;
            table.addRow(name, occupancy, busy, busyServers / info.servers, arrivalRate, departureRate, response);
        }
        table.setAttr("method", result.method);
        table.setAttr("exact", result.exact);
        table.setAttr("truncated", result.truncated);
        return table;
    }

    // Every queue input/output appears at most once in a sync; retain unique
    // labels if a multiparty event supplies several endpoints.
    private static double throughput(Map<String, Double> values, List<String> labels) {
        double total = 0;
        for (String l : new LinkedHashSet<String>(labels)) {
            Double v = values.get(l);
            if (v == null) throw new java.util.NoSuchElementException("No throughput for action " + l);
            total += v;
        }
        return total;
    }

    /** Python {@code getCompositionCapabilities}. */
    public static Map<String, Object> capabilities(Composition model, Options o, LalMamResult result, boolean resultCurrent) {
        String reason = supports(model, o, o.method);
        boolean ok = reason == null;
        String trafficMethod = o.trafficMethod;
        LalModel snapshot = model.getModel();
        int unboundedCount = unbounded(snapshot).size();
        boolean hasUnbounded = unboundedCount > 0;
        boolean jackson = false, mapNetwork = false, parallel = false, markedNetwork = false;
        if (unboundedCount > 1 || NETWORK_METHODS.contains(o.method)) {
            String[] r = new String[1];
            jackson = !Arrays.asList("dec.source", "parallelqbd", "marked.thinning").contains(o.method)
                    && LalJackson.recognize(snapshot, r) != null;
            if (!jackson) {
                parallel = !"dec.source".equals(o.method) && !"marked.thinning".equals(o.method) && exactTraffic(o)
                        && LalParallelQbd.recognize(snapshot, r) != null;
                if (!parallel) {
                    mapNetwork = !"parallelqbd".equals(o.method) && !"marked.thinning".equals(o.method)
                            && LalMapNetwork.recognize(snapshot, false, r) != null;
                    markedNetwork = !mapNetwork;
                }
            }
        }
        Map<String, Object> cap = new LinkedHashMap<String, Object>();
        cap.put("solver", "MAM");
        cap.put("requested_method", o.method);
        String selected = null;
        if (ok) {
            selected = jackson ? "jackson" : mapNetwork ? "dec.source" : parallel ? "parallelqbd"
                    : markedNetwork ? "marked.thinning" : hasUnbounded ? "infiniteqbd"
                    : "reachableqbd".equals(o.method) ? "reachableqbd" : "finiteqbd";
        }
        cap.put("selected_method", selected);
        cap.put("supported", ok);
        cap.put("reason", ok ? "" : reason);
        String exactness = null;
        if (ok) {
            exactness = (mapNetwork || markedNetwork) ? "approximate"
                    : ("exact".equals(trafficMethod) || "auto".equals(trafficMethod)) ? "conditional" : "approximate";
        }
        cap.put("exactness", exactness);
        List<String> conditions = new ArrayList<String>(Arrays.asList(
                "Events change the selected level by at most one.", "The block system is numerically solvable."));
        if (markedNetwork || jackson || mapNetwork || parallel) {
            conditions.add("Routing is open and every queue is stable.");
        } else if (hasUnbounded) {
            conditions.add("The homogeneous phase process has one closed class and negative drift.");
        } else {
            conditions.add("The Cartesian method requires a unique closed class; reachableqbd handles multiple classes.");
        }
        cap.put("conditions", conditions);
        List<String> transformations = new ArrayList<String>();
        if (markedNetwork) transformations.addAll(Arrays.asList("visit_thinning", "poisson_feedback_if_needed"));
        else if (mapNetwork) transformations.add("native_queue_decomposition");
        if (!"exact".equals(trafficMethod)) transformations.add(trafficMethod);
        cap.put("transformations", transformations);
        Map<String, Object> limits = new LinkedHashMap<String, Object>();
        limits.put("phases", o.maxPhases);
        limits.put("states", o.maxStates);
        cap.put("limits", limits);
        cap.put("measures", Arrays.asList("agent-state probabilities", "labelled action throughputs",
                "structured queue occupancy, utilization and throughput"));
        List<String> unavailable;
        if (mapNetwork || markedNetwork) unavailable = new ArrayList<String>(Arrays.asList("queue-state distributions", "convergence certificate"));
        else if (parallel) unavailable = new ArrayList<String>(Collections.singletonList("joint queue-state distribution"));
        else if ("exact".equals(trafficMethod)) unavailable = new ArrayList<String>();
        else unavailable = new ArrayList<String>(Arrays.asList("original source phase probabilities if fitted",
                    "original source internal action throughputs if fitted"));
        cap.put("unavailable", unavailable);
        if (ok && result != null && resultCurrent) {
            cap.put("selected_method", result.method);
            cap.put("exactness", result.exact ? "exact" : "approximate");
            cap.put("fallback_reason", result.fallbackReason);
            List<String> un;
            if ("dec.source".equals(result.method) || "marked.thinning".equals(result.method)) {
                un = new ArrayList<String>(Arrays.asList("queue-state distributions", "convergence certificate"));
                Object clocks = result.extras.get("unavailable_clock_phases");
                if (clocks instanceof List) for (Object c : (List<?>) clocks) un.add(c + " phase probabilities");
                Object busy = result.extras.get("unavailable_busy_probabilities");
                if (busy instanceof List) for (Object b : (List<?>) busy) un.add(b + " busy probability");
            } else if ("parallelqbd".equals(result.method)) {
                un = new ArrayList<String>(Collections.singletonList("joint queue-state distribution"));
            } else if (result.traffic != null && !result.traffic.isEmpty() && Boolean.FALSE.equals(result.traffic.get("exact"))) {
                un = new ArrayList<String>(Arrays.asList("original source phase probabilities if fitted",
                        "original source internal action throughputs if fitted"));
            } else {
                un = new ArrayList<String>();
            }
            cap.put("unavailable", un);
            if ("marked.thinning".equals(result.method)) {
                cap.put("transformations", new ArrayList<Object>(Arrays.asList("visit_thinning", "poisson_feedback_if_needed")));
            }
            Object routing = result.extras.get("phase_dependent_routing");
            Object reset = result.extras.get("correlated_service_reset");
            if ((routing instanceof java.util.Collection && !((java.util.Collection<?>) routing).isEmpty())
                    || (reset instanceof java.util.Collection && !((java.util.Collection<?>) reset).isEmpty())) {
                @SuppressWarnings("unchecked")
                List<Object> tr = new ArrayList<Object>((List<Object>) cap.get("transformations"));
                if (routing instanceof java.util.Collection && !((java.util.Collection<?>) routing).isEmpty()) {
                    tr.add("mean_service_routing_probabilities");
                }
                if (reset instanceof java.util.Collection && !((java.util.Collection<?>) reset).isEmpty()) {
                    tr.add("independent_ph_service");
                }
                cap.put("transformations", tr);
            }
        }
        return cap;
    }

    private static Object extra(LalMamResult r, String key, Object fallback) {
        return r.extras.containsKey(key) ? r.extras.get(key) : fallback;
    }

    /** Python {@code getMAMDiagnostics}. */
    public static Map<String, Object> diagnostics(Composition model, LalMamResult result, boolean compareCtmc, long maxStates) {
        Map<String, Object> d = new LinkedHashMap<String, Object>();
        d.put("method", result.method);
        d.put("exact", result.exact);
        d.put("truncated", result.truncated);
        d.put("residual", result.residual);
        d.put("residual_kind", extra(result, "residual_kind", "stationary_balance"));
        d.put("fallback_reason", result.fallbackReason);
        d.put("traffic", result.traffic);
        d.put("approximation", extra(result, "approximation", null));
        d.put("converged", extra(result, "converged", null));
        d.put("phase_dependent_routing", extra(result, "phase_dependent_routing", Collections.emptyList()));
        d.put("correlated_service_reset", extra(result, "correlated_service_reset", Collections.emptyList()));
        d.put("unavailable_clock_phases", extra(result, "unavailable_clock_phases", Collections.emptyList()));
        d.put("unavailable_busy_probabilities", extra(result, "unavailable_busy_probabilities", Collections.emptyList()));
        d.put("native_time_scale", extra(result, "native_time_scale", null));
        d.put("native_time_scales", extra(result, "native_time_scales", null));
        d.put("poissonised_visit_excess", extra(result, "poissonised_visit_excess", Collections.emptyMap()));
        d.put("native_internal_fitting", extra(result, "native_internal_fitting", null));
        if (compareCtmc) {
            if (!unbounded(model.getModel()).isEmpty()) {
                throw refuse("Model", "CTMC comparison requires a finite composition.");
            }
            LalCtmc.Result reference = LalCtmc.solveComposition(model, maxStates);
            LalTable states = new LalTable("Agent", "State", "Probability_mam", "Probability_ctmc", "AbsoluteError");
            for (int r = 0; r < result.stateTable.size(); r++) {
                String a = result.stateTable.getString(r, "Agent"), s = result.stateTable.getString(r, "State");
                double pm = result.stateTable.getDouble(r, "Probability");
                for (int k = 0; k < reference.stateTable.size(); k++) {
                    if (a.equals(reference.stateTable.getString(k, "Agent")) && s.equals(reference.stateTable.getString(k, "State"))) {
                        double pc = reference.stateTable.getDouble(k, "Probability");
                        states.addRow(a, s, pm, pc, Math.abs(pm - pc));
                    }
                }
            }
            LalTable actions = new LalTable("Action", "Throughput_mam", "Throughput_ctmc", "AbsoluteError");
            for (int r = 0; r < result.actionTable.size(); r++) {
                String a = result.actionTable.getString(r, "Action");
                double tm = result.actionTable.getDouble(r, "Throughput");
                for (int k = 0; k < reference.actionTable.size(); k++) {
                    if (a.equals(reference.actionTable.getString(k, "Action"))) {
                        double tc = reference.actionTable.getDouble(k, "Throughput");
                        actions.addRow(a, tm, tc, Math.abs(tm - tc));
                    }
                }
            }
            double[] se = states.getDoubleColumn("AbsoluteError"), ae = actions.getDoubleColumn("AbsoluteError");
            Map<String, Object> cmp = new LinkedHashMap<String, Object>();
            cmp.put("states", states);
            cmp.put("actions", actions);
            cmp.put("max_state_error", nanMax(se));
            cmp.put("max_action_error", nanMax(ae));
            cmp.put("compared_state_rows", countFinite(se, true));
            cmp.put("unavailable_state_rows", countFinite(se, false));
            cmp.put("compared_action_rows", countFinite(ae, true));
            cmp.put("unavailable_action_rows", countFinite(ae, false));
            cmp.put("reference_states", reference.states.size());
            d.put("ctmc_comparison", cmp);
        }
        return d;
    }

    private static double nanMax(double[] x) {
        double m = Double.NaN;
        for (double v : x) if (!Double.isNaN(v) && (Double.isNaN(m) || v > m)) m = v;
        return m;
    }

    private static int countFinite(double[] x, boolean notNan) {
        int c = 0;
        for (double v : x) if (Double.isNaN(v) != notNan) c++;
        return c;
    }
}
