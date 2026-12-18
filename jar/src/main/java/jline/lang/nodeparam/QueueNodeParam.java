package jline.lang.nodeparam;

import jline.lang.JobClass;
import jline.lang.constant.PollingOrder;
import jline.lang.constant.PollingTimer;
import jline.lang.constant.PollingType;
import jline.lang.processes.Distribution;

import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Parameter container for queue nodes in queueing networks.
 *
 * <p>This class extends {@link ServiceNodeParam} to add queue-specific parameters,
 * particularly for polling scheduling strategies. Queue nodes may use polling
 * disciplines (gated, exhaustive, or k-limited) with associated switchover times
 * between job classes.</p>
 *
 * @see jline.lang.nodes.Queue
 * @see PollingType
 * @since 1.0
 */
public class QueueNodeParam extends ServiceNodeParam {

    /**
     * Polling type for queues with polling scheduling strategy.
     * <p>Specifies the polling discipline: GATED, EXHAUSTIVE, or KLIMITED.</p>
     */
    public PollingType pollingType;

    /**
     * K parameter for K-LIMITED polling.
     * <p>Specifies the maximum number of jobs to serve per polling cycle.</p>
     */
    public Integer pollingPar;

    /**
     * Switchover time distributions by job class for polling servers.
     * <p>Defines the time distribution for switching between job classes.</p>
     */
    public Map<JobClass, Distribution> switchoverTime;

    /**
     * Polling table (Queue.setPollingTable): the visit sequence, walked
     * cyclically. Null when the server polls in the plain cyclic order.
     */
    public List<JobClass> pollingTable;

    /**
     * Switchover of the leg from each table position to the next, same length
     * as {@link #pollingTable}; a null entry falls back to the
     * {@link #switchoverTime} of the class at that position.
     */
    public List<Distribution> pollingTableSw;

    /** Load-dependent visit order (Queue.setPollingOrder); null or CYCLIC = none. */
    public PollingOrder pollingOrder;

    /** Priority class of the THRESHOLD polling order. */
    public JobClass pollingOrderClass;

    /** Queue-length threshold L of the THRESHOLD polling order. */
    public Integer pollingOrderThreshold;

    /** Visit-timer scope (Queue.setPollingTimer); null or NONE = none. */
    public PollingTimer pollingTimerScope;

    /** Whether a visit-timer expiry preempts the job in service. */
    public boolean pollingTimerPreempt;

    /** Visit-timer law per class (holding time, or target rotation time under GLOBAL). */
    public Map<JobClass, Distribution> pollingTimer;

    /**
     * Setup (cold-start) time distributions by job class.
     * <p>Populated from {@code Queue.setDelayOff}, as in MATLAB
     * refreshLocalVars.m. Always paired with {@link #delayoffTime}.</p>
     */
    public Map<JobClass, Distribution> setupTime;

    /**
     * Delay-off (teardown) time distributions by job class.
     * <p>Populated from {@code Queue.setDelayOff}, as in MATLAB
     * refreshLocalVars.m. Always paired with {@link #setupTime}.</p>
     */
    public Map<JobClass, Distribution> delayoffTime;

    /**
     * Memoized derived description of the polling controller (server position,
     * switchover phase-type, visit budget) for a POLLING queue.
     * <p>Built on demand by {@code State.Polling.info}, which is read once per
     * state per synchronization while the CTMC generator is built; rebuilding it
     * per call is orders of magnitude slower than the analysis itself.</p>
     */
    public jline.lang.state.Polling.Info pollinfo;

    /**
     * Pass-and-swap (PAS) class compatibility/swap graph (nclasses x nclasses).
     */
    public jline.util.matrix.Matrix swapGraph;

    /**
     * Matching (FCFM) class compatibility graph (nclasses x nclasses, symmetric
     * 0/1, zero diagonal), from {@code Matching.setCompatibility}.
     */
    public jline.util.matrix.Matrix compatibility;

    /**
     * Round-robin (RR) time-slice (quantum) distribution by job class, from
     * {@code Queue.setQuantum} (Haverkort 1998, Sect. 6.4).
     */
    public Map<JobClass, Distribution> rrQuantum;

    /**
     * Memoized derived description of the RR node block, built on demand by
     * {@code State.RoundRobin.info}.
     */
    public jline.lang.state.RoundRobin.Info rrinfo;

    /**
     * Pass-and-swap (PAS) total service rate function mu(c) of the ordered state.
     */
    public jline.util.SerializableFunction<jline.util.matrix.Matrix, Double> svcRateFun;

    /**
     * Constructs an empty QueueNodeParam with initialized parameter maps.
     */
    public QueueNodeParam() {
        super();
        switchoverTime = new HashMap<JobClass, Distribution>();
        setupTime = new HashMap<JobClass, Distribution>();
        delayoffTime = new HashMap<JobClass, Distribution>();
    }

    /**
     * Checks if this queue parameter container is empty.
     *
     * @return true if no parameters are specified, false otherwise
     */
    @Override
    public boolean isEmpty() {
        return super.isEmpty() &&
                pollingType == null &&
                pollingPar == null &&
                (switchoverTime == null || switchoverTime.isEmpty()) &&
                pollingTable == null &&
                (pollingOrder == null || pollingOrder == PollingOrder.CYCLIC) &&
                (pollingTimerScope == null || pollingTimerScope == PollingTimer.NONE);
    }
}
