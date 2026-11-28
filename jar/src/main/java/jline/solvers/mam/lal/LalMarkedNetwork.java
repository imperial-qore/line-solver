package jline.solvers.mam.lal;

import jline.lang.JobClass;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.constant.SchedStrategy;
import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.Endpoint;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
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
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

import static jline.solvers.mam.lal.LalMamNum.*;

/**
 * Marked-source network decomposition with explicit visit thinning (Python
 * {@code solver_mam/lal_marked_network.py}).
 */
public final class LalMarkedNetwork {
    private LalMarkedNetwork() {}

    private static final class Stream {
        AgentRecord source;
        double[][] d0;
        LinkedHashMap<String, double[][]> marked;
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
        LalMapNetwork.Match match = LalMapNetwork.recognize(snapshot, true, reason);
        if (match == null) throw refuse("Model", reason[0]);
        List<AgentRecord> queues = match.queues, sources = match.sources;
        Map<String, LalMapNetwork.Clock> clocks = match.clocks;
        double sourceBytes = 0;
        int markTotal = 0;
        for (AgentRecord s : sources) {
            int ns = s.getStates().size();
            int nm = match.marks.get(s.getName()).size();
            sourceBytes += (double) ns * ns * (nm + 2) * 8;
            markTotal += nm;
        }
        if (queues.size() > 100 || markTotal > 64 || sourceBytes > 32.0 * MIB) {
            throw refuse("StateSpace", "Marked network exceeds its queue or mark limit.");
        }
        int count = queues.size();
        Map<String, Integer> queueIndex = new HashMap<String, Integer>();
        for (int i = 0; i < count; i++) queueIndex.put(queues.get(i).getName(), i);
        double[][] routing = new double[count][count];
        for (int i = 0; i < count; i++) {
            AgentRecord q = queues.get(i);
            LalMapNetwork.Clock c = clocks.get(q.getName());
            if (c != null) {
                for (LalMapNetwork.Route r : c.routes.values()) {
                    if (r.target != null) routing[i][queueIndex.get(r.target)] += r.probability;
                }
            } else {
                for (Map.Entry<String, Double> r : q.getQueueInfo().routes.entrySet()) {
                    String t = match.sync.get(new Endpoint(q.getName(), r.getKey()));
                    if (t != null) routing[i][queueIndex.get(t)] += r.getValue();
                }
            }
        }
        if (spectralRadius(routing) >= 1 - 1e-12) throw refuse("Stability", "Marked network routing must be open.");
        double[][] visits;
        try {
            visits = LalMamNum.solve(sub(eye(count), routing), eye(count));
        } catch (ArithmeticException exc) {
            throw refuse("Numerical", "Marked network visit equations are singular.", exc);
        }
        List<Stream> streams = new ArrayList<Stream>();
        Map<String, double[]> distributions = new HashMap<String, double[]>();
        Map<String, Double> actionRates = new HashMap<String, Double>();
        for (AgentRecord source : sources) {
            int n = source.getStates().size();
            List<String> mks = match.marks.get(source.getName());
            if ((double) n * n * (mks.size() + 2) * 8 > 32.0 * MIB) {
                throw refuse("StateSpace", "Marked source exceeds the storage limit.");
            }
            double[][] d0 = new double[n][n];
            LinkedHashMap<String, double[][]> marked = new LinkedHashMap<String, double[][]>();
            for (String mk : mks) marked.put(mk, new double[n][n]);
            double[] phaseReward = new double[n];
            for (Transition t : source.getTransitions()) {
                int i = source.stateIndex(t.getSource()), j = source.stateIndex(t.getTarget());
                if (t.getAction().equals("_phase")) {
                    phaseReward[i] += t.getValue();
                    if (i != j) d0[i][j] += t.getValue();
                } else {
                    marked.get(t.getAction())[i][j] += t.getValue();
                }
            }
            double[][] aggregate = new double[n][n];
            for (double[][] mk : marked.values()) addInPlace(aggregate, mk);
            double[] r0 = rowSums(d0), r1 = rowSums(aggregate);
            for (int i = 0; i < n; i++) d0[i][i] = -(r0[i] + r1[i]);
            double[][] generator = add(d0, aggregate);
            if (!irreducible(generator)) throw refuse("Model", "Marked source phases must be irreducible.");
            double[] pi = stationaryGenerator(generator);
            distributions.put(source.getName(), pi);
            actionRates.put(source.getName() + "._phase", dot(pi, phaseReward));
            for (Map.Entry<String, double[][]> e : marked.entrySet()) {
                actionRates.put(source.getName() + "." + e.getKey(), sum(vm(pi, e.getValue())));
            }
            Stream s = new Stream();
            s.source = source;
            s.d0 = d0;
            s.marked = marked;
            streams.add(s);
        }
        double[] external = new double[count];
        for (Stream s : streams) {
            for (String mk : s.marked.keySet()) {
                external[queueIndex.get(match.sync.get(new Endpoint(s.source.getName(), mk)))]
                        += actionRates.get(s.source.getName() + "." + mk);
            }
        }
        double[] rates = mv(transpose(visits), external);
        if (!allFinite(rates) || min(rates) < -1e-10) {
            throw refuse("Numerical", "Marked network traffic equations produced invalid rates.");
        }
        for (int i = 0; i < count; i++) rates[i] = Math.max(rates[i], 0);
        for (int i = 0; i < count; i++) {
            if (rates[i] <= 0 && clocks.containsKey(queues.get(i).getName())) {
                throw refuse("Initial", "A PH station with no arrivals can retain an initial-dependent idle phase.");
            }
        }
        double[] means = new double[count];
        for (int i = 0; i < count; i++) {
            LalMapNetwork.Clock c = clocks.get(queues.get(i).getName());
            means[i] = c != null ? c.mean : 1.0 / queues.get(i).getQueueInfo().serviceRate;
        }
        for (int i = 0; i < count; i++) {
            if (rates[i] * means[i] >= queues.get(i).getQueueInfo().servers * (1 - 1e-12)) {
                throw refuse("Stability", "A marked network queue is unstable or critically loaded.");
            }
        }
        LalTable queueTable = new LalTable("Agent", "QLen", "Busy", "Util", "ArvR", "Tput", "RespT");
        List<Map<String, Object>> stationFits = new ArrayList<Map<String, Object>>();
        List<Map<String, Double>> feedbackRates = new ArrayList<Map<String, Double>>();
        Map<String, Double> nativeScales = new LinkedHashMap<String, Double>();
        for (int j = 0; j < count; j++) {
            AgentRecord queue = queues.get(j);
            List<double[][][]> inputs = new ArrayList<double[][][]>();
            List<String> labels = new ArrayList<String>();
            LinkedHashMap<String, Double> stationFeedback = new LinkedHashMap<String, Double>();
            for (Stream s : streams) {
                int n = s.d0.length;
                LinkedHashMap<String, Double> probabilities = new LinkedHashMap<String, Double>();
                for (String mk : s.marked.keySet()) {
                    probabilities.put(mk, visits[queueIndex.get(match.sync.get(new Endpoint(s.source.getName(), mk)))][j]);
                }
                for (double p : probabilities.values()) {
                    if (p < -1e-10) throw refuse("Numerical", "Marked network produced a negative visit count.");
                }
                LinkedHashMap<String, Double> excess = new LinkedHashMap<String, Double>();
                double excessSum = 0;
                for (String mk : s.marked.keySet()) {
                    double ex = Math.max(0.0, probabilities.get(mk) - 1) * actionRates.get(s.source.getName() + "." + mk);
                    excess.put(mk, ex);
                    excessSum += ex;
                    if (ex > 0) stationFeedback.put(s.source.getName() + "." + mk, ex);
                }
                List<double[][]> kept = new ArrayList<double[][]>();
                boolean anyPositive = false;
                for (Map.Entry<String, double[][]> e : s.marked.entrySet()) {
                    double p = Math.max(0.0, Math.min(1.0, probabilities.get(e.getKey())));
                    double[][] k = add(scale(e.getValue(), p), scale(eye(n), excess.get(e.getKey())));
                    for (double[] r : k) for (double x : r) if (x > 0) anyPositive = true;
                    kept.add(k);
                }
                if (!anyPositive) continue;
                double[][] hidden = new double[n][n];
                for (Map.Entry<String, double[][]> e : s.marked.entrySet()) {
                    double p = Math.max(0.0, Math.min(1.0, probabilities.get(e.getKey())));
                    addInPlace(hidden, scale(e.getValue(), 1 - p));
                }
                double[][] visible = new double[n][n];
                for (double[][] k : kept) addInPlace(visible, k);
                double[][][] in = new double[2 + kept.size()][][];
                in[0] = sub(add(s.d0, hidden), scale(eye(n), excessSum));
                in[1] = visible;
                for (int k = 0; k < kept.size(); k++) in[2 + k] = kept.get(k);
                inputs.add(in);
                for (String mk : s.marked.keySet()) labels.add(s.source.getName() + "." + mk);
            }
            feedbackRates.add(stationFeedback);
            double qlen;
            if (inputs.isEmpty() || rates[j] <= 0) {
                qlen = 0.0;
                stationFits.add(null);
                nativeScales.put(queue.getName(), null);
            } else {
                long order = 1;
                for (double[][][] in : inputs) order = satMul(order, in[0].length);
                String selected = trafficMethod;
                if ("auto".equals(selected)) {
                    selected = order <= Math.min(64, maxPhases) ? "exact" : inputs.size() > 1 ? "interpos" : "compress";
                }
                boolean materialize = (double) order * order * (labels.size() + 2) * 8 <= 32.0 * MIB;
                double[][][] aggregate = null;
                if (materialize) {
                    aggregate = inputs.get(0);
                    for (int k = 1; k < inputs.size(); k++) aggregate = mmapSuper(aggregate, inputs.get(k));
                }
                Map<String, Object> fit = null;
                if (!"exact".equals(selected)) {
                    Map<String, Object> description = new LinkedHashMap<String, Object>();
                    description.put("streams", inputs);
                    description.put("marks", labels);
                    LalTraffic.Fit f = LalTraffic.fitTraffic(description, aggregate, selected, compressMethod, fitTime, fitTolerance);
                    fit = new LinkedHashMap<String, Object>();
                    fit.put("method", selected);
                    fit.put("marks", Collections.unmodifiableList(labels));
                    fit.put("original_rates", f.beforeRate);
                    fit.put("fitted_rates", f.afterRate);
                    fit.put("original_count_covariance", f.beforeCov);
                    fit.put("fitted_count_covariance", f.afterCov);
                    fit.put("rate_error", f.rateError);
                    fit.put("count_covariance_error", f.covarianceError);
                    fit.put("fit_time", fitTime);
                    fit.put("fit_tolerance", fitTolerance);
                    aggregate = f.fitted;
                }
                if (aggregate == null || aggregate[0].length > maxPhases) {
                    throw refuse("StateSpace", "A marked station exceeds the phase limit.");
                }
                LalMapNetwork.Clock c = clocks.get(queue.getName());
                if (c != null && (long) aggregate[0].length * c.agent.getStates().size() > maxPhases) {
                    throw refuse("StateSpace", "A marked MAP/PH station exceeds the phase limit.");
                }
                double fittedRate = fit != null ? sum((double[]) fit.get("fitted_rates")) : rates[j];
                if (fittedRate * means[j] >= queue.getQueueInfo().servers * (1 - 1e-12)) {
                    throw refuse("Stability", "A fitted marked station is unstable.");
                }
                double serviceScale = c != null ? maxAbs(c.t) : queue.getQueueInfo().serviceRate;
                double nativeScale = Math.max(Math.max(maxAbs(aggregate[0]), maxAbs(aggregate[1])), serviceScale);
                if (Double.isNaN(nativeScale) || Double.isInfinite(nativeScale) || nativeScale <= 0) {
                    throw refuse("Numerical", "Marked station has an invalid time scale.");
                }
                nativeScales.put(queue.getName(), nativeScale);
                Network network = new Network("LAL_Marked_Station");
                Source src = new Source(network, "Source");
                Queue node = new Queue(network, "Queue", SchedStrategy.FCFS);
                Sink sink = new Sink(network, "Sink");
                node.setNumberOfServers(queue.getQueueInfo().servers);
                JobClass job = new OpenClass(network, "Class");
                src.setArrival(job, new MAP(toMatrix(scale(aggregate[0], 1.0 / nativeScale)),
                        toMatrix(scale(aggregate[1], 1.0 / nativeScale))));
                if (c != null) {
                    node.setService(job, new PH(toMatrix(new double[][]{c.alpha}), toMatrix(scale(c.t, 1.0 / nativeScale))));
                } else {
                    node.setService(job, new Exp(queue.getQueueInfo().serviceRate / nativeScale));
                }
                network.link(Network.serialRouting(job, src, node, sink));
                SolverOptions options = SolverMAM.defaultOptions();
                options.method = "dec.source";
                options.tol = tol;
                options.iter_max = maxIter;
                options.verbose(verbose);
                options.config.space_max = (int) Math.min(Integer.MAX_VALUE, maxPhases);
                Matrix[] nativeMeasures = LalMapNetwork.nativeAvg(network, options);
                Matrix qn = nativeMeasures[0];
                Matrix tn = nativeMeasures[1];
                int station = network.getStationIndex("Queue");
                qlen = qn.get(station, 0);
                if (Double.isNaN(qlen) || Double.isInfinite(qlen) || qlen < 0) {
                    throw refuse("Numerical", "Marked station decomposition returned invalid queue length.");
                }
                double nativeThroughput = tn.get(station, 0) * nativeScale;
                double throughputScale = Math.max(Math.abs(fittedRate), Double.MIN_NORMAL);
                if (Double.isNaN(nativeThroughput) || Double.isInfinite(nativeThroughput)
                        || Math.abs(nativeThroughput - fittedRate) > 1e-6 * throughputScale) {
                    throw refuse("Numerical", "Native MAM station did not preserve the fitted traffic rate.");
                }
                stationFits.add(fit);
            }
            double util = rates[j] * means[j] / queue.getQueueInfo().servers;
            double busy = queue.getQueueInfo().servers == 1 ? util : Double.NaN;
            double response = rates[j] > 0 ? qlen / rates[j] : Double.NaN;
            queueTable.addRow(queue.getName(), qlen, busy, util, rates[j], rates[j], response);
        }
        Map<String, String> clockOwner = new HashMap<String, String>();
        for (Map.Entry<String, LalMapNetwork.Clock> e : clocks.entrySet()) clockOwner.put(e.getValue().agent.getName(), e.getKey());
        LalTable stateTable = new LalTable("Agent", "State", "Probability");
        for (String name : snapshot.agentNames()) {
            AgentRecord agent = snapshot.agent(name);
            if (distributions.containsKey(name)) {
                double[] pi = distributions.get(name);
                for (int i = 0; i < agent.getStates().size(); i++) stateTable.addRow(name, agent.getStates().get(i), pi[i]);
            } else if (queueIndex.containsKey(name)) {
                stateTable.addRow(name, "unavailable", Double.NaN);
            } else {
                String qname = clockOwner.get(name);
                if (qname == null) throw new java.util.NoSuchElementException("No PH clock owns agent " + name);
                LalMapNetwork.Clock c = clocks.get(qname);
                double u = rates[queueIndex.get(qname)] * c.mean;
                boolean unavailable = c.correlatedReset || c.phaseDependentRouting;
                for (int i = 0; i < agent.getStates().size(); i++) {
                    double p = unavailable ? Double.NaN : (1 - u) * c.alpha[i] + u * c.busyPhases[i];
                    stateTable.addRow(name, agent.getStates().get(i), p);
                }
            }
        }
        for (int j = 0; j < count; j++) {
            AgentRecord q = queues.get(j);
            LalMapNetwork.Clock c = clocks.get(q.getName());
            if (c != null) {
                for (Map.Entry<String, LalMapNetwork.Route> e : c.routes.entrySet()) {
                    actionRates.put(c.agent.getName() + "." + e.getKey(), rates[j] * e.getValue().probability);
                }
                double[] reward = new double[c.agent.getStates().size()];
                for (Transition t : c.agent.getTransitions()) {
                    if (t.getAction().equals("_phase")) reward[c.agent.stateIndex(t.getSource())] += t.getValue();
                }
                actionRates.put(c.agent.getName() + "._phase", rates[j] * means[j] * dot(c.busyPhases, reward));
            } else {
                for (Map.Entry<String, Double> r : q.getQueueInfo().routes.entrySet()) {
                    actionRates.put(q.getName() + "." + r.getKey(), rates[j] * r.getValue());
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
            if (v == null) throw new IllegalStateException("Marked network lowering has no rate for action " + l);
            actionTable.addRow(l, v);
        }
        for (LalTable t : new LalTable[]{stateTable, actionTable, queueTable}) {
            t.setAttr("method", "marked.thinning");
            t.setAttr("exact", false);
            t.setAttr("truncated", truncated);
        }
        double[] back = mv(transpose(routing), rates);
        double residual = 0;
        for (int i = 0; i < count; i++) residual = Math.max(residual, Math.abs(rates[i] - external[i] - back[i]));
        LalMamResult result = new LalMamResult();
        result.stateTable = stateTable;
        result.actionTable = actionTable;
        result.queueMeasures = queueTable;
        result.residual = residual;
        result.truncated = truncated;
        result.exact = false;
        result.method = "marked.thinning";
        String approximation = "Visit thinning ignores queue-induced changes to source correlations and network delays; "
                + "visits beyond the first are approximated as independent Poisson events.";
        List<String> phaseDep = new ArrayList<String>(), corr = new ArrayList<String>(), unavail = new ArrayList<String>();
        for (Map.Entry<String, LalMapNetwork.Clock> e : clocks.entrySet()) {
            if (e.getValue().phaseDependentRouting) phaseDep.add(e.getKey());
            if (e.getValue().correlatedReset) corr.add(e.getKey());
            if (e.getValue().correlatedReset || e.getValue().phaseDependentRouting) unavail.add(e.getValue().agent.getName());
        }
        if (!phaseDep.isEmpty()) approximation += " Service-phase-dependent routing is replaced by its mean probabilities.";
        if (!corr.isEmpty()) approximation += " Correlated service resets are replaced by independent PH services.";
        LinkedHashMap<String, Map<String, Double>> excessByQueue = new LinkedHashMap<String, Map<String, Double>>();
        for (int j = 0; j < count; j++) {
            if (!feedbackRates.get(j).isEmpty()) excessByQueue.put(queues.get(j).getName(), feedbackRates.get(j));
        }
        if (!excessByQueue.isEmpty()) {
            double total = 0;
            for (Map<String, Double> m : excessByQueue.values()) for (double v : m.values()) total += v;
            StringBuilder sb = new StringBuilder();
            for (String k : excessByQueue.keySet()) { if (sb.length() > 0) sb.append(", "); sb.append(k); }
            approximation += " Poissonised visit excess (rate " + g(total) + " in total) at: " + sb + ".";
        }
        result.extras.put("approximation", approximation);
        result.extras.put("phase_dependent_routing", phaseDep);
        result.extras.put("correlated_service_reset", corr);
        result.extras.put("unavailable_clock_phases", unavail);
        result.extras.put("poissonised_visit_excess", excessByQueue);
        result.extras.put("residual_kind", "traffic_balance");
        result.extras.put("converged", null);
        result.extras.put("native_internal_fitting", "not exposed by native dec.source");
        result.extras.put("routing", routing);
        result.extras.put("queue_rates", rates);
        result.extras.put("native_time_scales", nativeScales);
        List<String> unavailableBusy = new ArrayList<String>();
        for (AgentRecord q : queues) if (q.getQueueInfo().servers > 1) unavailableBusy.add(q.getName());
        result.extras.put("unavailable_busy_probabilities", unavailableBusy);
        List<String> stationNames = new ArrayList<String>();
        for (AgentRecord q : queues) stationNames.add(q.getName());
        Map<String, Object> traffic = new LinkedHashMap<String, Object>();
        traffic.put("method", "marked.thinning");
        traffic.put("exact", false);
        traffic.put("visits", visits);
        traffic.put("stations", stationNames);
        traffic.put("station_fits", stationFits);
        traffic.put("feedback_poisson_rates", feedbackRates);
        traffic.put("poissonised_visit_excess", excessByQueue);
        result.traffic = traffic;
        return result;
    }
}
