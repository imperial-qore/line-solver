package jline.lang.lal;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Queue metadata recorded by {@link LalRecords#queue}. It is attached to an agent
 * record only while the agent's transitions are exactly those the factory built;
 * any direct modification drops it, so the MAM lowering never trusts a stale queue.
 */
public final class QueueInfo implements Serializable {
    private static final long serialVersionUID = 1L;
    /** Capacity, or {@code null} for an unbounded queue. */
    public final Integer capacity;
    public final int servers;
    public final List<String> arrivals;
    public final List<String> departures;
    /** The single {@code service_input} argument, or {@code null}. */
    public final String serviceInput;
    public final List<String> serviceInputs;
    public final String servicePhase;
    /** Service rate, or {@code null} for an externally clocked (passive) service. */
    public final Double serviceRate;
    public final Map<String, Double> routes;

    public QueueInfo(Integer capacity, int servers, List<String> arrivals, List<String> departures,
                     String serviceInput, List<String> serviceInputs, String servicePhase,
                     Double serviceRate, Map<String, Double> routes) {
        this.capacity = capacity;
        this.servers = servers;
        this.arrivals = Collections.unmodifiableList(new ArrayList<String>(arrivals));
        this.departures = Collections.unmodifiableList(new ArrayList<String>(departures));
        this.serviceInput = serviceInput;
        this.serviceInputs = Collections.unmodifiableList(new ArrayList<String>(serviceInputs));
        this.servicePhase = servicePhase;
        this.serviceRate = serviceRate;
        this.routes = Collections.unmodifiableMap(new LinkedHashMap<String, Double>(routes));
    }

    @Override
    public String toString() {
        return "{'capacity': " + capacity + ", 'servers': " + servers + ", 'arrivals': " + arrivals
                + ", 'departures': " + departures + ", 'service_input': " + serviceInput
                + ", 'service_inputs': " + serviceInputs + ", 'service_phase': " + servicePhase
                + ", 'service_rate': " + serviceRate + ", 'routes': " + routes + "}";
    }
}
