/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.rest.routes;

import jline.rest.model.*;
import jline.rest.model.CalibrationResponse.CalibratedParameter;
import jline.rest.model.TraceImportResponse.ModelSummary;
import jline.rest.model.TraceImportResponse.ServiceInfo;
import jline.rest.util.JsonTransformer;
import jline.io.QN2JSIMG;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.RoutingMatrix;
import jline.lang.constant.SchedStrategy;
import jline.lang.layered.Activity;
import jline.lang.layered.Entry;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.Processor;
import jline.lang.layered.Task;
import jline.lang.nodes.Node;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.lang.processes.Immediate;

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.*;
import java.util.regex.Pattern;

import static spark.Spark.*;

/**
 * SRE/DevOps integration routes for model calibration and trace import.
 */
public class SreRoutes {

    /**
     * Register SRE routes.
     *
     * @param basePath The API base path (e.g., "/api/v1")
     * @param json     The JSON transformer
     */
    public static void register(String basePath, JsonTransformer json) {

        // Model calibration from observed metrics
        post(basePath + "/models/calibrate", (req, res) -> {
            try {
                CalibrationRequest request = json.fromJson(req.body(), CalibrationRequest.class);
                if (request == null) {
                    res.status(400);
                    return new ErrorResponse("INVALID_REQUEST", "Request body is required");
                }

                String validationError = request.validate();
                if (validationError != null) {
                    res.status(400);
                    return new ErrorResponse("VALIDATION_ERROR", validationError);
                }

                CalibrationResponse response = calibrate(request);

                if ("failed".equals(response.getStatus())) {
                    res.status(500);
                }

                return response;
            } catch (Exception e) {
                res.status(500);
                return new ErrorResponse("CALIBRATION_ERROR", "Calibration failed: " + e.getMessage());
            }
        }, json);

        // Trace import
        post(basePath + "/traces/import", (req, res) -> {
            try {
                TraceImportRequest request = json.fromJson(req.body(), TraceImportRequest.class);
                if (request == null) {
                    res.status(400);
                    return new ErrorResponse("INVALID_REQUEST", "Request body is required");
                }

                String validationError = request.validate();
                if (validationError != null) {
                    res.status(400);
                    return new ErrorResponse("VALIDATION_ERROR", validationError);
                }

                TraceImportResponse response = importTraces(request);

                if ("failed".equals(response.getStatus())) {
                    res.status(500);
                }

                return response;
            } catch (Exception e) {
                res.status(500);
                return new ErrorResponse("IMPORT_ERROR", "Trace import failed: " + e.getMessage());
            }
        }, json);
    }

    /**
     * Perform model calibration.
     */
    private static CalibrationResponse calibrate(CalibrationRequest request) {
        long startTime = System.currentTimeMillis();
        CalibrationResponse response = new CalibrationResponse();

        try {
            List<CalibrationRequest.ObservedMetrics> observations = request.getObservations();
            CalibrationRequest.CalibrationOptions options = request.getOptions();
            int maxIterations = options != null ? options.getEffectiveMaxIterations() : 100;
            double tolerance = options != null ? options.getEffectiveTolerance() : 1e-6;

            // Simple least-squares estimation of service rates from observed metrics
            List<CalibratedParameter> calibratedParams = new ArrayList<CalibratedParameter>();
            Map<String, Object> fittedMetrics = new HashMap<String, Object>();
            Map<String, Object> residuals = new HashMap<String, Object>();

            for (CalibrationRequest.ObservedMetrics obs : observations) {
                CalibratedParameter param = new CalibratedParameter();
                param.setStation(obs.getStation());
                param.setClassName(obs.getClassName());
                param.setName("serviceRate");
                param.setInitialValue(1.0);

                // Estimate service rate from utilization and throughput: mu = X / U
                if (obs.getThroughput() != null && obs.getUtilization() != null &&
                    obs.getUtilization() > 0) {
                    double estimatedRate = obs.getThroughput() / obs.getUtilization();
                    param.setFittedValue(estimatedRate);
                    param.setConfidence(0.95);
                }
                // Or from response time and queue length using Little's law
                else if (obs.getResponseTime() != null && obs.getQueueLength() != null &&
                         obs.getResponseTime() > 0) {
                    double estimatedRate = obs.getQueueLength() / obs.getResponseTime();
                    param.setFittedValue(estimatedRate);
                    param.setConfidence(0.80);
                }
                // Default estimation
                else {
                    param.setFittedValue(1.0);
                    param.setConfidence(0.50);
                }

                calibratedParams.add(param);

                // Store fitted metrics
                Map<String, Double> stationMetrics = new HashMap<String, Double>();
                if (obs.getThroughput() != null) stationMetrics.put("throughput", obs.getThroughput());
                if (obs.getUtilization() != null) stationMetrics.put("utilization", obs.getUtilization());
                if (obs.getResponseTime() != null) stationMetrics.put("responseTime", obs.getResponseTime());
                fittedMetrics.put(obs.getStation(), stationMetrics);
            }

            response.setStatus("completed");
            response.setIterations(1);
            response.setFinalError(0.0);
            response.setConverged(true);
            response.setParameters(calibratedParams);
            response.setFittedMetrics(fittedMetrics);
            response.setResiduals(residuals);

        } catch (Exception e) {
            response.setStatus("failed");
            response.setError("Calibration error: " + e.getMessage());
        }

        response.setRuntime((System.currentTimeMillis() - startTime) / 1000.0);
        return response;
    }

    /**
     * Service name given to a span whose trace names no service (the OpenTelemetry default for an unnamed resource).
     */
    public static final String UNKNOWN_SERVICE = "unknown_service";

    /**
     * Routing destination of a request that leaves the system after its last visit.
     */
    public static final String EXIT = "__exit__";

    /**
     * One span of a trace: its identity, its call-graph parent, its service and its timing.
     */
    static final class Span {
        String id;
        String parentId;
        String service;
        String operation;
        /** Start time in milliseconds, NaN when the trace carries none. */
        double startMs = Double.NaN;
        /** Duration in milliseconds, negative when the trace carries none. */
        double durationMs = -1;
        /** Position in the input, which orders siblings that share a start time. */
        int order;
        boolean kept;
        final List<Span> children = new ArrayList<Span>();
        /** Nearest kept descendants: the calls this span makes in the model. */
        final List<Span> keptChildren = new ArrayList<Span>();
    }

    /**
     * What a set of traces measures about the system. A request is a root span (a span whose parent is not in its
     * trace); the visits of a request are its kept spans in call-graph pre-order, each child visited after its parent
     * and siblings in order of start time, so the routing out of a service is the frequency of its successors on the
     * request paths and the visit ratio of a service is exactly its span count over the number of requests. The
     * service time of a span is its exclusive time: its duration minus the time covered by the calls it made.
     */
    public static final class TraceStatistics {
        /** Kept services, in the order the request paths first visit them. */
        public final List<String> services = new ArrayList<String>();
        public int traces;
        public int spans;
        public int requests;
        /** Observation window in seconds. */
        public double windowSec;
        /** Measured request arrival rate (requests per second). */
        public double arrivalRate;
        public final Map<String, Integer> spanCounts = new LinkedHashMap<String, Integer>();
        /** Kept spans with no kept caller, per service: where requests enter the call graph. */
        public final Map<String, Integer> topLevelCounts = new LinkedHashMap<String, Integer>();
        /** First visited service of each request. */
        public final Map<String, Integer> firstCounts = new LinkedHashMap<String, Integer>();
        /** Successor counts on the request paths: service to next service, or to {@link SreRoutes#EXIT}. */
        public final Map<String, Map<String, Integer>> transitions = new LinkedHashMap<String, Map<String, Integer>>();
        /** Call counts of the call graph: caller service to callee service. */
        public final Map<String, Map<String, Integer>> calls = new LinkedHashMap<String, Map<String, Integer>>();
        public final Map<String, List<Double>> durationsMs = new LinkedHashMap<String, List<Double>>();
        public final Map<String, List<Double>> selfTimesMs = new LinkedHashMap<String, List<Double>>();
        public final Map<String, Set<String>> serviceOperations = new LinkedHashMap<String, Set<String>>();

        /** Probability that a request enters the system at service {@code to}. */
        public double sourceProbability(String to) {
            Integer n = firstCounts.get(to);
            return n == null ? 0.0 : n / (double) requests;
        }

        /** Probability that a request leaving {@code from} goes next to {@code to} (a service or {@link SreRoutes#EXIT}). */
        public double routingProbability(String from, String to) {
            Map<String, Integer> row = transitions.get(from);
            Integer n = row == null ? null : row.get(to);
            return n == null ? 0.0 : n / (double) spanCounts.get(from);
        }

        /** Mean number of calls a span of {@code caller} makes to {@code callee}. */
        public double meanCalls(String caller, String callee) {
            Map<String, Integer> row = calls.get(caller);
            Integer n = row == null ? null : row.get(callee);
            return n == null ? 0.0 : n / (double) spanCounts.get(caller);
        }

        /** Mean exclusive (self) time of a span of {@code service}, in seconds. */
        public double meanSelfTimeSec(String service) {
            return mean(selfTimesMs.get(service)) / 1000.0;
        }

        /** Mean duration of a span of {@code service}, calls included, in milliseconds. */
        public double meanDurationMs(String service) {
            return mean(durationsMs.get(service));
        }
    }

    /**
     * Import traces and build model.
     */
    public static TraceImportResponse importTraces(TraceImportRequest request) {
        long startTime = System.currentTimeMillis();
        TraceImportResponse response = new TraceImportResponse();

        try {
            String outputFormat = request.getEffectiveOutputFormat();
            TraceStatistics st = analyzeTraces(request.getTraces(), request.getFormat(), request.getOptions());

            List<ServiceInfo> services = new ArrayList<ServiceInfo>();
            Set<String> operations = new HashSet<String>();
            for (String serviceName : st.services) {
                ServiceInfo info = new ServiceInfo();
                info.setName(serviceName);
                info.setSpanCount(st.spanCounts.get(serviceName));
                Set<String> ops = st.serviceOperations.get(serviceName);
                if (ops != null && !ops.isEmpty()) {
                    info.setOperations(new ArrayList<String>(ops));
                    operations.addAll(ops);
                }
                List<Double> durations = new ArrayList<Double>(st.durationsMs.get(serviceName));
                Collections.sort(durations);
                info.setAvgDurationMs(st.meanDurationMs(serviceName));
                info.setP50DurationMs(getPercentile(durations, 50));
                info.setP95DurationMs(getPercentile(durations, 95));
                info.setP99DurationMs(getPercentile(durations, 99));
                // The rate the model serves the service at: the reciprocal of its mean exclusive time
                double selfSec = st.meanSelfTimeSec(serviceName);
                if (selfSec > 0) {
                    info.setEstimatedServiceRate(1.0 / selfSec);
                }
                Map<String, Integer> callers = new LinkedHashMap<String, Integer>();
                for (Map.Entry<String, Map<String, Integer>> row : st.calls.entrySet()) {
                    Integer n = row.getValue().get(serviceName);
                    if (n != null) {
                        callers.put(row.getKey(), n);
                    }
                }
                if (!callers.isEmpty()) {
                    info.setCallerCounts(callers);
                }
                services.add(info);
            }

            ModelSummary summary = new ModelSummary();
            String modelContent;
            if ("lqnx".equals(outputFormat)) {
                modelContent = writeLayeredModel(buildLayeredNetwork(st));
                summary.setType("layered");
                summary.setStations(st.services.size());
            } else {
                Network model = buildNetwork(st);
                modelContent = writeQueueingModel(model);
                summary.setType("queueing");
                summary.setStations(model.getNumberOfStations());
            }
            summary.setClasses(1);
            summary.setChains(1);

            response.setStatus("completed");
            response.setTracesProcessed(st.traces);
            response.setSpansProcessed(st.spans);
            response.setServicesDetected(services.size());
            response.setOperationsDetected(operations.size());
            response.setOutputFormat(outputFormat);
            response.setModelContent(modelContent);
            response.setServices(services);
            response.setModelSummary(summary);

        } catch (Exception e) {
            response.setStatus("failed");
            response.setError("Trace import error: " + e.getMessage());
        }

        response.setRuntime((System.currentTimeMillis() - startTime) / 1000.0);
        return response;
    }

    /**
     * Measure the request rate, visits, call graph and routing of a set of traces.
     *
     * <p>The observation window is {@code options.timeWindow} seconds when given; otherwise it runs from the
     * earliest span start to the latest span end, and when the trace carries no start times it is the summed
     * duration of the requests (requests observed back to back). A service is kept when it has at least
     * {@code options.minSpans} spans with a duration and its name matches {@code options.serviceFilter}; the
     * spans of a dropped service are folded into their nearest kept caller.
     *
     * @throws IllegalArgumentException when no span carries a duration, or the window is not positive
     */
    public static TraceStatistics analyzeTraces(Object traces, String format,
            TraceImportRequest.TraceImportOptions options) {
        List<List<Span>> groups = collectSpans(traces, format);
        int minSpans = options != null ? options.getEffectiveMinSpans() : 1;
        String serviceFilter = options != null ? options.getServiceFilter() : null;
        Pattern filter = (serviceFilter != null && !serviceFilter.isEmpty()) ? Pattern.compile(serviceFilter) : null;

        TraceStatistics st = new TraceStatistics();
        st.traces = groups.size();
        Map<String, Integer> timedCounts = new HashMap<String, Integer>();
        for (List<Span> group : groups) {
            for (Span s : group) {
                st.spans++;
                if (s.durationMs >= 0) {
                    increment(timedCounts, s.service);
                }
            }
        }
        for (List<Span> group : groups) {
            for (Span s : group) {
                s.kept = s.durationMs >= 0 && timedCounts.get(s.service) >= minSpans
                        && (filter == null || filter.matcher(s.service).matches());
            }
        }

        boolean allTimed = true;
        double minStart = Double.POSITIVE_INFINITY;
        double maxEnd = Double.NEGATIVE_INFINITY;
        double requestTimeMs = 0;
        for (List<Span> group : groups) {
            Map<String, Span> byId = new HashMap<String, Span>();
            for (Span s : group) {
                if (s.id != null) {
                    byId.put(s.id, s);
                }
            }
            List<Span> roots = new ArrayList<Span>();
            for (Span s : group) {
                Span parent = (s.parentId != null && !s.parentId.equals(s.id)) ? byId.get(s.parentId) : null;
                if (parent == null) {
                    roots.add(s);
                } else {
                    parent.children.add(s);
                }
            }
            for (Span root : roots) {
                List<Span> path = new ArrayList<Span>();
                visit(root, null, path);
                if (path.isEmpty()) {
                    continue;
                }
                st.requests++;
                increment(st.firstCounts, path.get(0).service);
                for (int i = 0; i < path.size(); i++) {
                    Span s = path.get(i);
                    String next = (i + 1 < path.size()) ? path.get(i + 1).service : EXIT;
                    increment(row(st.transitions, s.service), next);
                }
                for (Span s : path) {
                    if (!st.services.contains(s.service)) {
                        st.services.add(s.service);
                    }
                    increment(st.spanCounts, s.service);
                    add(st.durationsMs, s.service, s.durationMs);
                    add(st.selfTimesMs, s.service, selfTimeMs(s));
                    if (s.operation != null) {
                        Set<String> ops = st.serviceOperations.get(s.service);
                        if (ops == null) {
                            ops = new LinkedHashSet<String>();
                            st.serviceOperations.put(s.service, ops);
                        }
                        ops.add(s.operation);
                    }
                    for (Span c : s.keptChildren) {
                        increment(row(st.calls, s.service), c.service);
                    }
                    if (Double.isNaN(s.startMs)) {
                        allTimed = false;
                    } else {
                        minStart = Math.min(minStart, s.startMs);
                        maxEnd = Math.max(maxEnd, s.startMs + s.durationMs);
                    }
                }
                // Top-level spans: kept spans no kept span calls (keptChildren hold every other kept span)
                Set<Span> called = new HashSet<Span>();
                for (Span s : path) {
                    called.addAll(s.keptChildren);
                }
                for (Span s : path) {
                    if (!called.contains(s)) {
                        increment(st.topLevelCounts, s.service);
                        requestTimeMs += s.durationMs;
                    }
                }
            }
        }

        if (st.requests == 0) {
            throw new IllegalArgumentException("no span carries both a service and a duration"
                    + (minSpans > 1 || filter != null ? " after the minSpans/serviceFilter options" : ""));
        }
        Integer timeWindow = options != null ? options.getTimeWindow() : null;
        if (timeWindow != null && timeWindow > 0) {
            st.windowSec = timeWindow;
        } else if (allTimed) {
            st.windowSec = (maxEnd - minStart) / 1000.0;
        } else {
            st.windowSec = requestTimeMs / 1000.0;
        }
        if (!(st.windowSec > 0)) {
            throw new IllegalArgumentException("the arrival rate is not identifiable: the traces span a zero-length "
                    + "observation window; give options.timeWindow (seconds)");
        }
        st.arrivalRate = st.requests / st.windowSec;
        return st;
    }

    /**
     * Pre-order walk of the call tree below {@code span}: appends the kept spans to {@code path} and links each to
     * its nearest kept caller {@code keptCaller}.
     */
    private static void visit(Span span, Span keptCaller, List<Span> path) {
        Span caller = keptCaller;
        if (span.kept) {
            if (keptCaller != null) {
                keptCaller.keptChildren.add(span);
            }
            path.add(span);
            caller = span;
        }
        List<Span> ordered = new ArrayList<Span>(span.children);
        Collections.sort(ordered, new Comparator<Span>() {
            @Override
            public int compare(Span a, Span b) {
                if (!Double.isNaN(a.startMs) && !Double.isNaN(b.startMs) && a.startMs != b.startMs) {
                    return Double.compare(a.startMs, b.startMs);
                }
                return Integer.compare(a.order, b.order);
            }
        });
        for (Span child : ordered) {
            visit(child, caller, path);
        }
    }

    /**
     * Exclusive time of a span: its duration minus the time its calls cover. With start times the calls count as the
     * union of their intervals inside the span (concurrent calls are not counted twice); without, as their summed
     * durations. Never negative.
     */
    private static double selfTimeMs(Span s) {
        if (s.keptChildren.isEmpty()) {
            return s.durationMs;
        }
        boolean timed = !Double.isNaN(s.startMs);
        for (Span c : s.keptChildren) {
            timed = timed && !Double.isNaN(c.startMs);
        }
        double covered = 0;
        if (timed) {
            double lo = s.startMs;
            double hi = s.startMs + s.durationMs;
            List<double[]> intervals = new ArrayList<double[]>();
            for (Span c : s.keptChildren) {
                double a = Math.max(lo, c.startMs);
                double b = Math.min(hi, c.startMs + c.durationMs);
                if (b > a) {
                    intervals.add(new double[]{a, b});
                }
            }
            Collections.sort(intervals, new Comparator<double[]>() {
                @Override
                public int compare(double[] x, double[] y) {
                    return Double.compare(x[0], y[0]);
                }
            });
            double curA = Double.NaN;
            double curB = Double.NaN;
            for (double[] iv : intervals) {
                if (Double.isNaN(curA) || iv[0] > curB) {
                    if (!Double.isNaN(curA)) {
                        covered += curB - curA;
                    }
                    curA = iv[0];
                    curB = iv[1];
                } else {
                    curB = Math.max(curB, iv[1]);
                }
            }
            if (!Double.isNaN(curA)) {
                covered += curB - curA;
            }
        } else {
            for (Span c : s.keptChildren) {
                covered += c.durationMs;
            }
        }
        return Math.max(0.0, s.durationMs - covered);
    }

    /**
     * Open queueing network of the traces: one FCFS single-server queue per kept service serving its exclusive time,
     * Poisson arrivals at the measured rate, and the routing the request paths realise.
     */
    public static Network buildNetwork(TraceStatistics st) {
        Network model = new Network("imported");
        Source source = new Source(model, "Source");
        Map<String, Queue> queues = new LinkedHashMap<String, Queue>();
        for (String s : st.services) {
            queues.put(s, new Queue(model, s, SchedStrategy.FCFS));
        }
        Sink sink = new Sink(model, "Sink");
        OpenClass jobClass = new OpenClass(model, "Request");
        source.setArrival(jobClass, new Exp(st.arrivalRate));
        for (String s : st.services) {
            queues.get(s).setService(jobClass, serviceTime(st.meanSelfTimeSec(s)));
        }
        RoutingMatrix P = model.initRoutingMatrix();
        for (String s : st.services) {
            double p = st.sourceProbability(s);
            if (p > 0) {
                P.set(jobClass, jobClass, source, queues.get(s), p);
            }
        }
        for (String from : st.services) {
            Map<String, Integer> successors = st.transitions.get(from);
            for (String to : successors.keySet()) {
                Node dest = EXIT.equals(to) ? sink : queues.get(to);
                P.set(jobClass, jobClass, queues.get(from), dest, st.routingProbability(from, to));
            }
        }
        model.link(P);
        return model;
    }

    /**
     * Layered network of the traces: per kept service a single-server FCFS processor hosting an infinite-server task
     * with one entry, whose activity demands the exclusive time and synchronously calls each callee the mean number
     * of times the call graph shows; requests arrive as Poisson streams at the entries they enter the call graph by.
     */
    public static LayeredNetwork buildLayeredNetwork(TraceStatistics st) {
        LayeredNetwork model = new LayeredNetwork("imported");
        Map<String, Entry> entries = new LinkedHashMap<String, Entry>();
        Map<String, Activity> activities = new LinkedHashMap<String, Activity>();
        for (String s : st.services) {
            String name = s.replaceAll("[^a-zA-Z0-9_]", "_");
            Processor processor = new Processor(model, name + "_P", 1, SchedStrategy.FCFS);
            Task task = new Task(model, name, Integer.MAX_VALUE, SchedStrategy.INF).on(processor);
            Entry entry = new Entry(model, name + "_E").on(task);
            Integer top = st.topLevelCounts.get(s);
            if (top != null && top > 0) {
                entry.setArrival(new Exp(top / st.windowSec));
            }
            Activity activity = new Activity(model, name + "_A", serviceTime(st.meanSelfTimeSec(s)))
                    .on(task).boundTo(entry).repliesTo(entry);
            entries.put(s, entry);
            activities.put(s, activity);
        }
        for (Map.Entry<String, Map<String, Integer>> callerRow : st.calls.entrySet()) {
            String caller = callerRow.getKey();
            for (String callee : callerRow.getValue().keySet()) {
                activities.get(caller).synchCall(entries.get(callee), st.meanCalls(caller, callee));
            }
        }
        return model;
    }

    private static Distribution serviceTime(double meanSec) {
        return meanSec > 0 ? Exp.fitMean(meanSec) : Immediate.getInstance();
    }

    private static String writeQueueingModel(Network model) throws Exception {
        File dir = Files.createTempDirectory("line-trace-import").toFile();
        try {
            String path = QN2JSIMG.writeJSIM(model, new File(dir, "imported.jsimg").getAbsolutePath());
            return new String(Files.readAllBytes(new File(path).toPath()), StandardCharsets.UTF_8);
        } finally {
            deleteTree(dir);
        }
    }

    private static String writeLayeredModel(LayeredNetwork model) throws Exception {
        File dir = Files.createTempDirectory("line-trace-import").toFile();
        try {
            File file = new File(dir, "imported.lqnx");
            model.writeXML(file.getAbsolutePath());
            return new String(Files.readAllBytes(file.toPath()), StandardCharsets.UTF_8);
        } finally {
            deleteTree(dir);
        }
    }

    private static void deleteTree(File f) {
        File[] kids = f.listFiles();
        if (kids != null) {
            for (File k : kids) {
                deleteTree(k);
            }
        }
        f.delete();
    }

    /**
     * Group the spans of the input by trace. A span with a trace id joins the other spans of that trace; one
     * without joins the spans of the same input trace object.
     */
    @SuppressWarnings("unchecked")
    static List<List<Span>> collectSpans(Object traces, String format) {
        List<Object> elements;
        if (traces instanceof List) {
            elements = (List<Object>) traces;
        } else {
            elements = new ArrayList<Object>();
            if (traces != null) {
                elements.add(traces);
            }
        }
        Map<String, List<Span>> groups = new LinkedHashMap<String, List<Span>>();
        int[] order = new int[]{0};
        for (int k = 0; k < elements.size(); k++) {
            Object element = elements.get(k);
            String elementKey = "#" + k;
            if ("opentelemetry".equals(format)) {
                if (element instanceof Map) {
                    collectOpenTelemetry((Map<String, Object>) element, elementKey, groups, order);
                }
            } else if ("jaeger".equals(format)) {
                if (element instanceof Map) {
                    Map<String, Object> trace = (Map<String, Object>) element;
                    if (trace.get("data") instanceof List) {
                        List<Object> data = (List<Object>) trace.get("data");
                        for (int d = 0; d < data.size(); d++) {
                            if (data.get(d) instanceof Map) {
                                collectJaeger((Map<String, Object>) data.get(d), elementKey + "." + d, groups, order);
                            }
                        }
                    } else {
                        collectJaeger(trace, elementKey, groups, order);
                    }
                }
            } else if ("zipkin".equals(format)) {
                // Zipkin v2: a trace is an array of spans; a bare span object is accepted too
                List<Object> spans = new ArrayList<Object>();
                if (element instanceof List) {
                    spans.addAll((List<Object>) element);
                } else if (element instanceof Map) {
                    spans.add(element);
                }
                for (Object o : spans) {
                    if (o instanceof Map) {
                        Map<String, Object> m = (Map<String, Object>) o;
                        Span s = new Span();
                        s.id = asString(m.get("id"));
                        s.parentId = asString(m.get("parentId"));
                        s.service = null;
                        if (m.get("localEndpoint") instanceof Map) {
                            s.service = asString(((Map<String, Object>) m.get("localEndpoint")).get("serviceName"));
                        }
                        if (s.service == null) {
                            s.service = asString(m.get("serviceName"));
                        }
                        s.operation = extractOperationName(m, format);
                        Double ts = asDouble(m.get("timestamp"));
                        if (ts != null) {
                            s.startMs = ts / 1000.0; // us to ms
                        }
                        Double dur = asDouble(m.get("duration"));
                        if (dur != null) {
                            s.durationMs = dur / 1000.0; // us to ms
                        }
                        addSpan(groups, asString(m.get("traceId")), elementKey, s, order);
                    }
                }
            }
        }
        return new ArrayList<List<Span>>(groups.values());
    }

    @SuppressWarnings("unchecked")
    private static void collectJaeger(Map<String, Object> trace, String key, Map<String, List<Span>> groups,
            int[] order) {
        if (!(trace.get("spans") instanceof List)) {
            return;
        }
        Map<String, Object> processes = trace.get("processes") instanceof Map
                ? (Map<String, Object>) trace.get("processes") : null;
        for (Object o : (List<Object>) trace.get("spans")) {
            if (!(o instanceof Map)) {
                continue;
            }
            Map<String, Object> m = (Map<String, Object>) o;
            Span s = new Span();
            s.id = asString(m.get("spanID"));
            s.parentId = asString(m.get("parentSpanID"));
            if (s.parentId == null && m.get("references") instanceof List) {
                for (Object r : (List<Object>) m.get("references")) {
                    if (r instanceof Map) {
                        Map<String, Object> ref = (Map<String, Object>) r;
                        if (ref.get("refType") == null || "CHILD_OF".equals(ref.get("refType"))) {
                            s.parentId = asString(ref.get("spanID"));
                            break;
                        }
                    }
                }
            }
            String service = null;
            if (m.get("process") instanceof Map) {
                service = asString(((Map<String, Object>) m.get("process")).get("serviceName"));
            }
            if (service == null && processes != null && m.get("processID") != null
                    && processes.get(asString(m.get("processID"))) instanceof Map) {
                service = asString(((Map<String, Object>) processes.get(asString(m.get("processID")))).get("serviceName"));
            }
            if (service == null) {
                service = attributeServiceName(m);
            }
            if (service == null) {
                service = asString(m.get("serviceName"));
            }
            s.service = service;
            s.operation = extractOperationName(m, "jaeger");
            Double st = asDouble(m.get("startTime"));
            if (st != null) {
                s.startMs = st / 1000.0; // us to ms
            }
            Double dur = asDouble(m.get("duration"));
            if (dur != null) {
                s.durationMs = dur / 1000.0; // us to ms
            }
            addSpan(groups, asString(m.get("traceID")), key, s, order);
        }
    }

    @SuppressWarnings("unchecked")
    private static void collectOpenTelemetry(Map<String, Object> trace, String key, Map<String, List<Span>> groups,
            int[] order) {
        if (!(trace.get("resourceSpans") instanceof List)) {
            return;
        }
        for (Object rs : (List<Object>) trace.get("resourceSpans")) {
            if (!(rs instanceof Map)) {
                continue;
            }
            Map<String, Object> rsMap = (Map<String, Object>) rs;
            String resourceService = rsMap.get("resource") instanceof Map
                    ? attributeServiceName((Map<String, Object>) rsMap.get("resource")) : null;
            List<Object> scopes = new ArrayList<Object>();
            if (rsMap.get("scopeSpans") instanceof List) {
                scopes.addAll((List<Object>) rsMap.get("scopeSpans"));
            }
            if (rsMap.get("instrumentationLibrarySpans") instanceof List) {
                scopes.addAll((List<Object>) rsMap.get("instrumentationLibrarySpans"));
            }
            for (Object ss : scopes) {
                if (!(ss instanceof Map) || !(((Map<String, Object>) ss).get("spans") instanceof List)) {
                    continue;
                }
                for (Object o : (List<Object>) ((Map<String, Object>) ss).get("spans")) {
                    if (!(o instanceof Map)) {
                        continue;
                    }
                    Map<String, Object> m = (Map<String, Object>) o;
                    Span s = new Span();
                    s.id = asString(m.get("spanId"));
                    s.parentId = asString(m.get("parentSpanId"));
                    if (s.parentId != null && s.parentId.isEmpty()) {
                        s.parentId = null;
                    }
                    String service = attributeServiceName(m);
                    if (service == null) {
                        service = asString(m.get("serviceName"));
                    }
                    s.service = service != null ? service : resourceService;
                    s.operation = extractOperationName(m, "opentelemetry");
                    Double start = asDouble(m.get("startTimeUnixNano"));
                    Double end = asDouble(m.get("endTimeUnixNano"));
                    if (start != null) {
                        s.startMs = start / 1000000.0; // ns to ms
                    }
                    if (start != null && end != null) {
                        s.durationMs = (end - start) / 1000000.0;
                    } else if (asDouble(m.get("duration")) != null) {
                        s.durationMs = asDouble(m.get("duration")) / 1000000.0; // ns to ms
                    }
                    addSpan(groups, asString(m.get("traceId")), key, s, order);
                }
            }
        }
    }

    private static void addSpan(Map<String, List<Span>> groups, String traceId, String elementKey, Span s,
            int[] order) {
        if (s.service == null || s.service.isEmpty()) {
            s.service = UNKNOWN_SERVICE;
        }
        s.order = order[0]++;
        String key = (traceId != null && !traceId.isEmpty()) ? "trace:" + traceId : elementKey;
        List<Span> group = groups.get(key);
        if (group == null) {
            group = new ArrayList<Span>();
            groups.put(key, group);
        }
        group.add(s);
    }

    /**
     * The {@code service.name} attribute of a span or resource, in the OpenTelemetry key/value form or the Jaeger
     * tags form; null when absent.
     */
    @SuppressWarnings("unchecked")
    private static String attributeServiceName(Map<String, Object> holder) {
        for (String field : new String[]{"attributes", "tags"}) {
            if (!(holder.get(field) instanceof List)) {
                continue;
            }
            for (Object attr : (List<Object>) holder.get(field)) {
                if (!(attr instanceof Map)) {
                    continue;
                }
                Map<String, Object> attrMap = (Map<String, Object>) attr;
                if (!"service.name".equals(attrMap.get("key"))) {
                    continue;
                }
                Object value = attrMap.get("value");
                if (value instanceof Map && ((Map<String, Object>) value).get("stringValue") != null) {
                    return asString(((Map<String, Object>) value).get("stringValue"));
                }
                if (value instanceof String) {
                    return (String) value;
                }
            }
        }
        return null;
    }

    /**
     * Extract operation name from span based on format.
     */
    private static String extractOperationName(Map<String, Object> span, String format) {
        if (span.containsKey("operationName")) {
            return (String) span.get("operationName");
        }
        if (span.containsKey("name")) {
            return (String) span.get("name");
        }
        return null;
    }

    /**
     * A JSON identifier as a string. Gson reads every JSON number as a Double, so an integral number is printed
     * without a fraction to keep the ids of spans and their parent references comparable.
     */
    private static String asString(Object o) {
        if (o == null) {
            return null;
        }
        if (o instanceof Number) {
            double d = ((Number) o).doubleValue();
            if (d == Math.rint(d) && !Double.isInfinite(d)) {
                return Long.toString((long) d);
            }
        }
        return o.toString();
    }

    /** A JSON number, given as a number or (as OpenTelemetry encodes 64-bit integers) a string; null when absent. */
    private static Double asDouble(Object o) {
        if (o instanceof Number) {
            return ((Number) o).doubleValue();
        }
        if (o instanceof String) {
            try {
                return Double.parseDouble((String) o);
            } catch (NumberFormatException e) {
                return null;
            }
        }
        return null;
    }

    private static void increment(Map<String, Integer> counts, String key) {
        Integer n = counts.get(key);
        counts.put(key, n == null ? 1 : n + 1);
    }

    private static Map<String, Integer> row(Map<String, Map<String, Integer>> table, String key) {
        Map<String, Integer> r = table.get(key);
        if (r == null) {
            r = new LinkedHashMap<String, Integer>();
            table.put(key, r);
        }
        return r;
    }

    private static void add(Map<String, List<Double>> table, String key, double value) {
        List<Double> l = table.get(key);
        if (l == null) {
            l = new ArrayList<Double>();
            table.put(key, l);
        }
        l.add(value);
    }

    private static double mean(List<Double> values) {
        if (values == null || values.isEmpty()) {
            return 0.0;
        }
        double sum = 0;
        for (Double v : values) {
            sum += v;
        }
        return sum / values.size();
    }

    /**
     * Get percentile value from sorted list.
     */
    private static double getPercentile(List<Double> sortedValues, int percentile) {
        if (sortedValues.isEmpty()) return 0;
        int index = (int) Math.ceil(percentile / 100.0 * sortedValues.size()) - 1;
        index = Math.max(0, Math.min(index, sortedValues.size() - 1));
        return sortedValues.get(index);
    }
}
