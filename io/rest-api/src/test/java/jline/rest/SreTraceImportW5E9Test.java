/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.rest;

import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.rest.model.TraceImportRequest;
import jline.rest.model.TraceImportResponse;
import jline.rest.routes.SreRoutes;
import org.junit.jupiter.api.Test;

import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static org.junit.jupiter.api.Assertions.*;

/**
 * The trace importer builds its model from what the trace measures: arrival rate, routing along the call graph,
 * calls per span and exclusive service times. Every expected value below is computed by hand from the synthetic
 * trace in {@link #jaegerTraces()}.
 *
 * <p>Four requests start at 0, 1, 2 and 3 s. Each is a {@code frontend} span of 100 ms that calls {@code backend}
 * at +10 ms for 30 ms; requests 0 and 2 call {@code backend} again at +50 ms for 20 ms; in requests 0 and 1 the
 * first backend call itself calls {@code db} at +15 ms for 10 ms.
 * <ul>
 *   <li>window = 3.1 s (first start 0, last end 3.1 s), so lambda = 4 / 3.1 per second;</li>
 *   <li>pre-order paths: (f,b,d,b), (f,b,d), (f,b,b), (f,b), so from frontend: backend 4/4; from backend (6 spans):
 *       db 2/6, backend 1/6, exit 3/6; from db (2 spans): backend 1/2, exit 1/2; the source feeds frontend only;</li>
 *   <li>exclusive times: frontend 50, 70, 50, 70 ms (mean 60 ms); backend 20, 30, 30, 20, 20, 20 ms (mean
 *       140/6 ms); db 10 ms;</li>
 *   <li>calls per span: frontend to backend 6/4, backend to db 2/6.</li>
 * </ul>
 */
class SreTraceImportW5E9Test {

    private static final double TOL = 1e-12;

    private static Map<String, Object> jaegerSpan(String id, String parent, String service, long startUs,
            long durationUs) {
        Map<String, Object> span = new HashMap<String, Object>();
        span.put("traceID", "t" + (startUs / 1000000L));
        span.put("spanID", id);
        if (parent != null) {
            List<Object> refs = new ArrayList<Object>();
            Map<String, Object> ref = new HashMap<String, Object>();
            ref.put("refType", "CHILD_OF");
            ref.put("spanID", parent);
            refs.add(ref);
            span.put("references", refs);
        }
        Map<String, Object> process = new HashMap<String, Object>();
        process.put("serviceName", service);
        span.put("process", process);
        span.put("operationName", service + "-op");
        span.put("startTime", startUs);
        span.put("duration", durationUs);
        return span;
    }

    private static List<Object> jaegerTraces() {
        List<Object> traces = new ArrayList<Object>();
        for (int k = 0; k < 4; k++) {
            long t0 = k * 1000000L;
            List<Object> spans = new ArrayList<Object>();
            spans.add(jaegerSpan("f" + k, null, "frontend", t0, 100000L));
            spans.add(jaegerSpan("ba" + k, "f" + k, "backend", t0 + 10000L, 30000L));
            if (k % 2 == 0) {
                spans.add(jaegerSpan("bb" + k, "f" + k, "backend", t0 + 50000L, 20000L));
            }
            if (k < 2) {
                spans.add(jaegerSpan("d" + k, "ba" + k, "db", t0 + 15000L, 10000L));
            }
            Map<String, Object> trace = new HashMap<String, Object>();
            trace.put("spans", spans);
            traces.add(trace);
        }
        return traces;
    }

    @Test
    void statisticsMatchHandCalculation() {
        SreRoutes.TraceStatistics st = SreRoutes.analyzeTraces(jaegerTraces(), "jaeger", null);
        assertEquals(Arrays.asList("frontend", "backend", "db"), st.services);
        assertEquals(4, st.requests);
        assertEquals(12, st.spans);
        assertEquals(3.1, st.windowSec, TOL);
        assertEquals(4.0 / 3.1, st.arrivalRate, TOL);
        assertEquals(1.0, st.sourceProbability("frontend"), TOL);
        assertEquals(0.0, st.sourceProbability("backend"), TOL);
        assertEquals(1.0, st.routingProbability("frontend", "backend"), TOL);
        assertEquals(2.0 / 6, st.routingProbability("backend", "db"), TOL);
        assertEquals(1.0 / 6, st.routingProbability("backend", "backend"), TOL);
        assertEquals(3.0 / 6, st.routingProbability("backend", SreRoutes.EXIT), TOL);
        assertEquals(0.5, st.routingProbability("db", "backend"), TOL);
        assertEquals(0.5, st.routingProbability("db", SreRoutes.EXIT), TOL);
        assertEquals(0.060, st.meanSelfTimeSec("frontend"), TOL);
        assertEquals(0.140 / 6, st.meanSelfTimeSec("backend"), TOL);
        assertEquals(0.010, st.meanSelfTimeSec("db"), TOL);
        assertEquals(1.5, st.meanCalls("frontend", "backend"), TOL);
        assertEquals(2.0 / 6, st.meanCalls("backend", "db"), TOL);
        assertEquals(Integer.valueOf(4), st.topLevelCounts.get("frontend"));
        assertNull(st.topLevelCounts.get("backend"));
    }

    @Test
    void queueingNetworkCarriesMeasuredRatesAndRouting() {
        SreRoutes.TraceStatistics st = SreRoutes.analyzeTraces(jaegerTraces(), "jaeger", null);
        Network model = SreRoutes.buildNetwork(st);
        NetworkStruct sn = model.getStruct();
        // nodes: Source 0, frontend 1, backend 2, db 3, Sink 4; stations: Source 0, frontend 1, backend 2, db 3
        assertEquals(4, sn.nstations);
        assertEquals(4.0 / 3.1, sn.rates.get(0, 0), 1e-9);
        assertEquals(1.0 / 0.060, sn.rates.get(1, 0), 1e-9);
        assertEquals(6.0 / 0.140, sn.rates.get(2, 0), 1e-9);
        assertEquals(1.0 / 0.010, sn.rates.get(3, 0), 1e-9);
        assertEquals(1.0, sn.rtnodes.get(0, 1), TOL);
        assertEquals(1.0, sn.rtnodes.get(1, 2), TOL);
        assertEquals(1.0 / 6, sn.rtnodes.get(2, 2), TOL);
        assertEquals(2.0 / 6, sn.rtnodes.get(2, 3), TOL);
        assertEquals(3.0 / 6, sn.rtnodes.get(2, 4), TOL);
        assertEquals(0.5, sn.rtnodes.get(3, 2), TOL);
        assertEquals(0.5, sn.rtnodes.get(3, 4), TOL);
        // visit ratios equal span counts per request: 4/4, 6/4, 2/4
        assertEquals(1.0, sn.visits.get(0).get(1, 0), 1e-9);
        assertEquals(1.5, sn.visits.get(0).get(2, 0), 1e-9);
        assertEquals(0.5, sn.visits.get(0).get(3, 0), 1e-9);
    }

    @Test
    void importedJsimgAndLqnxCarryTheMeasuredModel() {
        TraceImportRequest request = new TraceImportRequest();
        request.setFormat("jaeger");
        request.setTraces(jaegerTraces());
        request.setOutputFormat("jsimg");
        TraceImportResponse response = SreRoutes.importTraces(request);
        assertEquals("completed", response.getStatus(), response.getError());
        assertEquals(4, response.getTracesProcessed());
        assertEquals(12, response.getSpansProcessed());
        assertEquals(3, response.getServicesDetected());
        String jsimg = response.getModelContent();
        assertTrue(jsimg.contains("<sim"), jsimg);
        assertFalse(jsimg.contains("RandomStrategy"), "routing must be probabilistic, not random");
        assertTrue(jsimg.contains("EmpiricalStrategy"), jsimg);
        TraceImportResponse.ServiceInfo backend = response.getServices().get(1);
        assertEquals("backend", backend.getName());
        assertEquals(6, backend.getSpanCount());
        assertEquals(6.0 / 0.140, backend.getEstimatedServiceRate(), 1e-9);
        assertEquals(Integer.valueOf(6), backend.getCallerCounts().get("frontend"));

        request.setOutputFormat("lqnx");
        response = SreRoutes.importTraces(request);
        assertEquals("completed", response.getStatus(), response.getError());
        String lqnx = response.getModelContent();
        assertEquals(4.0 / 3.1, attribute(lqnx, "entry name=\"frontend_E\" open-arrival-rate"), 1e-9);
        assertEquals(1.5, attribute(lqnx, "synch-call calls-mean", "dest=\"backend_E\""), 1e-12);
        assertEquals(2.0 / 6, attribute(lqnx, "synch-call calls-mean", "dest=\"db_E\""), 1e-12);
        assertEquals(0.060, attribute(lqnx, "host-demand-mean", "name=\"frontend_A\""), 1e-12);
    }

    @Test
    void openTelemetryWithoutServiceNameUsesUnknownService() {
        Map<String, Object> span = new HashMap<String, Object>();
        span.put("name", "HTTP GET");
        span.put("startTimeUnixNano", "1000000000");
        span.put("endTimeUnixNano", "1050000000");
        Map<String, Object> ss = new HashMap<String, Object>();
        ss.put("spans", new ArrayList<Object>(Collections.singletonList(span)));
        Map<String, Object> rs = new HashMap<String, Object>();
        rs.put("scopeSpans", new ArrayList<Object>(Collections.singletonList(ss)));
        Map<String, Object> trace = new HashMap<String, Object>();
        trace.put("resourceSpans", new ArrayList<Object>(Collections.singletonList(rs)));
        List<Object> traces = new ArrayList<Object>(Collections.singletonList(trace));

        SreRoutes.TraceStatistics st = SreRoutes.analyzeTraces(traces, "opentelemetry", null);
        assertEquals(Collections.singletonList(SreRoutes.UNKNOWN_SERVICE), st.services);
        assertEquals(0.050, st.windowSec, TOL);
        assertEquals(20.0, st.arrivalRate, 1e-9);

        TraceImportRequest.TraceImportOptions options = new TraceImportRequest.TraceImportOptions();
        options.setTimeWindow(10);
        st = SreRoutes.analyzeTraces(traces, "opentelemetry", options);
        assertEquals(0.1, st.arrivalRate, TOL);
    }

    /**
     * The number in {@code key="..."} on the first XML element that contains {@code key} and, when given,
     * {@code marker}.
     */
    private static double attribute(String xml, String key, String... marker) {
        String attr = key.substring(key.lastIndexOf(' ') + 1);
        String prefix = key.substring(0, key.lastIndexOf(' ') + 1);
        Matcher m = Pattern.compile("<[^<>]*>").matcher(xml);
        while (m.find()) {
            String tag = m.group();
            if (!tag.contains(prefix.trim()) || (marker.length > 0 && !tag.contains(marker[0]))) {
                continue;
            }
            Matcher v = Pattern.compile("\\b" + Pattern.quote(attr) + "=\"([^\"]*)\"").matcher(tag);
            if (v.find()) {
                return Double.parseDouble(v.group(1));
            }
        }
        fail("no element with " + key + " in\n" + xml);
        return Double.NaN;
    }
}
