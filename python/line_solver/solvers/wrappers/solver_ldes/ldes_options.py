"""
LDES solver options and result dataclasses.

This module provides configuration options and result containers for the
LDES solver, which runs via subprocess
calling ldes.jar.
"""

import copy
from dataclasses import dataclass, field
from typing import Optional, Dict, Any, List
import numpy as np

from ....constants import default_verbose


def _default_verbose_level() -> str:
    """Inherit the banner verbosity from GlobalConstants ('std' or 'silent')."""
    return 'std' if default_verbose() else 'silent'


@dataclass
class LDESOptions:
    """
    Configuration options for LDES solver.

    Options map to CLI flags of `java -jar ldes.jar solve`.

    Key characteristics:
    - Discrete event simulation via ldes.jar subprocess
    - Handles multiclass Jackson queueing networks
    - Supports steady-state analysis
    - Provides statistical estimates with confidence intervals
    - Uses event-count based stopping (samples = max service completions)
    - Default: 200,000 service completion events
    """

    samples: int = 200_000
    """Maximum number of service completion events (-s). Default: 200,000.
    Deprecated alias of events; when events is set it overrides this value."""

    events: Optional[int] = None
    """DES event budget (service completion events). None (default) = unset:
    the solver falls back to samples. When set, overrides samples."""

    seed: int = 23000
    """Random seed for reproducibility (--seed). Use -1 for random seed."""

    method: str = "default"
    """Simulation method (--method). Default: 'default'"""

    cnvgon: bool = False
    """Enable convergence-based stopping (--cnvgon). Default: False"""

    cnvgtol: float = 0.05
    """Convergence tolerance (--cnvgtol). Default: 0.05 (5%)"""

    tranfilter: str = "mser5"
    """Transient filter method (--tranfilter): 'mser5', 'fixed', 'none'. Default: 'mser5'"""

    mserbatch: int = 5
    """MSER batch size (--mserbatch). Only used when tranfilter='mser5'. Default: 5"""

    warmupfrac: float = 0.2
    """Warmup fraction for fixed filter (--warmupfrac). Default: 0.2 (20%)"""

    tranobs: Optional[int] = None
    """Equally spaced transient observation points over the timespan (--tranobs).
    Fixes the time grid of a transient trajectory only, not the simulated event budget.
    None = engine default (1000 in both engines)."""

    cimethod: str = "obm"
    """CI computation method (--cimethod): 'obm', 'bm', 'spectral', 'none'. Default: 'obm'.
    'spectral' uses Heidelberger-Welch spectral analysis (log-periodogram regression) to
    account for autocorrelation between batches, giving wider but more honest CIs."""

    obmoverlap: float = 0.5
    """Overlap fraction for OBM confidence intervals (--obmoverlap). Only used when
    cimethod='obm'; 0.0 reduces it to non-overlapping batch means. Default: 0.5"""

    ciminbatch: int = 10
    """Minimum batch size for CI computation (--ciminbatch); the batch size used is
    max(ciminbatch, sqrt(n)) on n observations. Default: 10"""

    ciminobs: int = 100
    """Minimum post-warmup observations below which no CI is reported (--ciminobs).
    Default: 100"""

    spectral_low_freq_frac: float = 0.25
    """Fraction of lowest frequencies for spectral log-periodogram regression
    (--spectrallowfreqfrac). Only used when cimethod='spectral'. Default: 0.25"""

    cnvgbatch: int = 20
    """Minimum batches before the first convergence check (--cnvgbatch). Only used
    when cnvgon=True. Default: 20"""

    cnvgchk: int = 0
    """Events between convergence checks (--cnvgchk); 0 selects samples/50. Only
    used when cnvgon=True. Default: 0 (auto)"""

    slotted: bool = False
    """Run on a discrete time scale (--slotted). Every sampled interarrival and
    service time must fall on the slot lattice; a non-lattice sample is an error,
    not something the engine rounds. Intra-slot events are ordered by a fixed
    phase and NHPP / processor-sharing models are rejected. Default: False"""

    slot_length: float = 1.0
    """Slot length in model time units (--slotlength). Only meaningful when
    slotted is True. Default: 1.0"""

    replications: Optional[int] = None
    """Number of independent replications (--replications). Default: None (one path)"""

    numthreads: Optional[int] = None
    """Threads running the replications (--numthreads), in both the native and the JAR engine.
    Default: None (half the cores, the engine default)"""

    verbose: str = field(default_factory=_default_verbose_level)
    """Verbosity level: 'silent', 'std', 'debug'. Default inherits GlobalConstants."""

    timespan: Optional[List[float]] = None
    """Time horizon [T0, T1] for transient analysis. None = steady-state."""

    timeout: float = float('inf')
    """Wall-clock time budget in seconds (--maxtime). inf = no budget."""

    keep: bool = False
    """Keep the model.json/result.json exchange directory after the run (as SolverJMT's keep)."""

    init_sol: Optional[np.ndarray] = None
    """Warm-start initial placement (--initsol): station-major vector
    [st0_cl0, st0_cl1, ..., stM-1_clK-1]. None = default initialization
    (closed jobs at their reference stations)."""

    init_jobs: Optional[np.ndarray] = None
    """Job-level initial state (--initjobs), one row per job:
    [station, class, remaining, elapsed, qage, sage, order, id], 0-based station
    and class indexes. Unlike init_sol, each row carries the job's residual
    service work, so a run continues where an earlier one stopped
    (LDESResult.final_jobs is written in this layout). remaining > 0 is used as
    given, -1 draws a full service time, -2 draws the residual given the
    attained service `elapsed`. qage and sage are the time already spent at the
    station and in the system; order ranks the jobs of a station (the first take
    the servers); id (optional, -1 untagged) is echoed in final_jobs and
    job_departures. Takes precedence over init_sol. Supported at FCFS queues, the
    PS family and Delays. None = not set."""

    track_jobs: bool = False
    """Return final_jobs and job_departures (--trackjobs); implied by init_jobs."""

    busy_period_orders: int = 0
    """Highest busy period order measured (--busyperiod). A busy period of order n
    for a set of stations runs from the instant an arrival raises the jobs held by
    the set to n up to the instant the set falls back below n (H. Daduna, J. ACM
    35(3), 1988). When positive, the orders 1..busy_period_orders are measured for
    every station, every station-class pair and every busy_period_subnets entry.
    Default: 0 (no measurement)"""

    busy_period_subnets: List[List[int]] = field(default_factory=list)
    """Station sets whose joint busy period is measured (--busyperiod-subnet),
    each a list of station indexes. Default: empty"""

    confint: Any = False
    """Report confidence-interval half-widths next to the means (QLenCI, UtilCI, ... columns of the avg table):
    False/0 off, True or 0.95 on. The engine computes 95% intervals, so another level is refused."""

    config: Dict[str, Any] = field(default_factory=dict)
    """options.config keys read by SolverLDES itself (runLengthPlan); validated against
    doc/line-config.schema.json, so an engine knob spelled here is refused as misplaced."""

    rest_url: Optional[str] = None
    """Base URL of an LDES REST server (the imperialqore/ldes container), e.g.
    'http://localhost:29203' (its allocated host port, api/io/ports.py). When
    set, the model is POSTed to <url>/api/v1/solve instead of being solved by a
    local native binary or ldes.jar. None = local."""

    def copy(self) -> 'LDESOptions':
        """Create a deep copy of this options object."""
        return LDESOptions(
            samples=self.samples,
            events=self.events,
            seed=self.seed,
            method=self.method,
            cnvgon=self.cnvgon,
            cnvgtol=self.cnvgtol,
            cnvgbatch=self.cnvgbatch,
            cnvgchk=self.cnvgchk,
            tranfilter=self.tranfilter,
            mserbatch=self.mserbatch,
            warmupfrac=self.warmupfrac,
            tranobs=self.tranobs,
            cimethod=self.cimethod,
            obmoverlap=self.obmoverlap,
            ciminbatch=self.ciminbatch,
            ciminobs=self.ciminobs,
            spectral_low_freq_frac=self.spectral_low_freq_frac,
            slotted=self.slotted,
            slot_length=self.slot_length,
            replications=self.replications,
            numthreads=self.numthreads,
            verbose=self.verbose,
            timespan=list(self.timespan) if self.timespan else None,
            timeout=self.timeout,
            keep=self.keep,
            init_sol=np.array(self.init_sol, copy=True) if self.init_sol is not None else None,
            init_jobs=np.array(self.init_jobs, copy=True) if self.init_jobs is not None else None,
            track_jobs=self.track_jobs,
            busy_period_orders=self.busy_period_orders,
            busy_period_subnets=[list(v) for v in self.busy_period_subnets],
            rest_url=self.rest_url,
            config=copy.deepcopy(self.config),
        )


@dataclass
class LNLDESResult:
    """Result container for a LayeredNetwork LDES simulation.

    Twin of the JAR's ``jline.solvers.ldes.LNLDESResult``, parsed from the
    layered ``ldes-result`` document. Metrics are VECTORS over the LQN element
    index space -- hosts, then tasks, then entries, then activities, 0-based,
    with the shifts carried alongside -- not the (station, class) matrices of
    :class:`LDESResult`. Calls have no room in that space, so their metrics are
    separate vectors indexed by the call's own 0-based index.
    """

    # Index space
    nidx: int = 0
    nhosts: int = 0
    ntasks: int = 0
    nentries: int = 0
    nacts: int = 0
    ncalls: int = 0
    tshift: int = 0
    eshift: int = 0
    ashift: int = 0
    names: list = field(default_factory=list)
    """Element names, indexed by the absolute LQN index."""

    # Mean metrics [nidx]
    QLN: Optional[np.ndarray] = None
    ULN: Optional[np.ndarray] = None
    RLN: Optional[np.ndarray] = None
    WLN: Optional[np.ndarray] = None
    TLN: Optional[np.ndarray] = None
    ALN: Optional[np.ndarray] = None
    ZLN: Optional[np.ndarray] = None

    # Per-call and per-entry-stream occupancy
    UCallLN: Optional[np.ndarray] = None
    TCallLN: Optional[np.ndarray] = None
    UEntryClassLN: Optional[np.ndarray] = None

    # Confidence interval half-widths [nidx]
    QLNCI: Optional[np.ndarray] = None
    ULNCI: Optional[np.ndarray] = None
    RLNCI: Optional[np.ndarray] = None
    TLNCI: Optional[np.ndarray] = None

    cache_metrics: list = field(default_factory=list)

    # Transient series (--timespan, the document's `transient` block, 2026-12-14).
    # t is the grid k*T/tranobs (k = 0..tranobs); each series is [ntimes x nidx], row k
    # the instant t[k] and column i the element of the same index as QLN. Row 0 is
    # the empty start state, row k the bucket ending at t[k]. ULNt is RAW like ULN
    # (busy servers). The *CI arrays are half-widths across `tran_replications`
    # independent paths (None for one path). None on a steady-state run.
    t: Optional[np.ndarray] = None
    QLNt: Optional[np.ndarray] = None
    ULNt: Optional[np.ndarray] = None
    TLNt: Optional[np.ndarray] = None
    QLNtCI: Optional[np.ndarray] = None
    ULNtCI: Optional[np.ndarray] = None
    TLNtCI: Optional[np.ndarray] = None
    tran_replications: int = 0

    entryRespTimeSamples: Optional[list] = None
    """Per-entry response time observations, one array per entry in LOCAL index
    space. ``RLN`` is their mean; these are what ``getCdfRespT`` builds the
    empirical law from, so its tail is measured rather than fitted."""

    runtime: float = 0.0
    solver: str = "LDES"
    method: str = "default"

    stopping_reason: str = "max_events"
    """Why the layered run stopped: 'max_events' (the activity-completion budget
    was spent) or 'max_time' (a wall-clock budget cut it short, so the metrics
    are interim estimates). JSON key ``stoppingReason``."""

    timedOut: bool = False
    """True if a wall-clock budget (options.timeout / --maxtime) stopped the run."""


@dataclass
class LDESResult:
    """
    Result container for LDES solver computations.

    All metrics are stored as numpy arrays with dimensions [stations x classes].
    Populated from the JSON output of ldes.jar.
    """

    # Mean performance metrics [stations x classes]
    QN: Optional[np.ndarray] = None
    """Average queue lengths [stations x classes]"""

    UN: Optional[np.ndarray] = None
    """Server utilizations [stations x classes]"""

    RN: Optional[np.ndarray] = None
    """Response times [stations x classes]"""

    TN: Optional[np.ndarray] = None
    """Throughputs [stations x classes]"""

    AN: Optional[np.ndarray] = None
    """Arrival rates [stations x classes]"""

    WN: Optional[np.ndarray] = None
    """Residence times [stations x classes]"""

    CN: Optional[np.ndarray] = None
    """Visit counts [stations x classes]"""

    XN: Optional[np.ndarray] = None
    """System throughput per class [1 x classes]"""

    # Confidence interval half-widths [stations x classes]
    QNCI: Optional[np.ndarray] = None
    """CI half-widths for queue lengths"""

    UNCI: Optional[np.ndarray] = None
    """CI half-widths for utilizations"""

    RNCI: Optional[np.ndarray] = None
    """CI half-widths for response times"""

    TNCI: Optional[np.ndarray] = None
    """CI half-widths for throughputs"""

    ANCI: Optional[np.ndarray] = None
    """CI half-widths for arrival rates"""

    WNCI: Optional[np.ndarray] = None
    """CI half-widths for residence times"""

    # Relative precision (CI half-width / mean) [stations x classes]
    QNRelPrec: Optional[np.ndarray] = None
    """Relative precision for queue lengths"""

    UNRelPrec: Optional[np.ndarray] = None
    """Relative precision for utilizations"""

    RNRelPrec: Optional[np.ndarray] = None
    """Relative precision for response times"""

    TNRelPrec: Optional[np.ndarray] = None
    """Relative precision for throughputs"""

    # Transient time-series data [stations][classes] -> numpy array (numTimePoints x 2)
    QNt: Optional[List[List[Optional[np.ndarray]]]] = None
    """Queue length time series [stations][classes], each (numTimePoints x 2) with [value, time]"""

    UNt: Optional[List[List[Optional[np.ndarray]]]] = None
    """Utilization time series [stations][classes]"""

    TNt: Optional[List[List[Optional[np.ndarray]]]] = None
    """Throughput time series [stations][classes]"""

    t: Optional[np.ndarray] = None
    """Time vector for transient analysis (numTimePoints x 1)"""

    respTimeSamples: Optional[List[List[Optional[List[float]]]]] = None
    """Response time samples [stations][classes] -> list of individual observations"""

    respTimeSamplesRep: Optional[List[List[List[Optional[List[float]]]]]] = None
    """Per-replication response time samples [replications][stations][classes] in
    departure order; set only for a replicated run (replications >= 2), when
    respTimeSamples is their concatenation in replication order"""

    sample_path: Optional[dict] = None
    """Exact sample path (--sample-path N), the parsed `samplePath` block: keys
    't' (N,), 'events' (E x 7: step, t, wire type, node, class, job, phase; node
    and class 0-based), 'statefulNodes' (0-based node indexes), 'state' (per
    stateful node an N x W array, None where refused), 'aggr' (per stateful node
    N x R), 'refusals' (per stateful node None or the reason), 'phases',
    'unboundScripts', 'simTime'. +-inf is written as +-1e999; a pre-2026-11-17
    document's +-1e308 is read back as +-inf too."""

    # Metadata
    method: str = "default"
    """Simulation method used"""

    runtime: float = 0.0
    """Execution time in seconds"""

    converged: bool = False
    """Whether simulation converged before reaching max events/time"""

    stopping_reason: str = ""
    """Stopping reason: 'convergence', 'max_events' (service-completion budget,
    options.samples/events, reached), 'max_sim_events' (all-event cap,
    maxSimEvents, reached), or 'max_time' (wall-clock budget)."""

    timedOut: bool = False
    """True if the wall-clock time budget (options.timeout) was exceeded."""

    convergence_batches: int = 0
    """Number of batches used for final CI estimation"""

    cache_metrics: Optional[dict] = None
    """Per-cache hit/miss ratios and expected latency, keyed by cache node name."""

    state_histogram_space: Optional[np.ndarray] = None
    """Exact joint-state residence-time histogram states [nstates x nstations*nclasses]
    in the CTMC stateSpaceAggr layout (present when run with --export-histogram)."""

    state_histogram_time: Optional[np.ndarray] = None
    """Residence time per state in state_histogram_space [nstates]."""

    state_trajectory_space: Optional[np.ndarray] = None
    """Integer joint-state trajectory along the sampled path [npoints x nstations*nclasses],
    downsampled; used by get_tran_reward."""

    state_trajectory_time: Optional[np.ndarray] = None
    """Time points for state_trajectory_space [npoints]."""

    busy_periods: Optional[list] = None
    """Busy period measurement (present when run with --busyperiod). One dict per
    target with keys name, stations (station indexes), class (-1 aggregates every
    class), mean and count, both indexed by order 1..K."""

    final_jobs: Optional[np.ndarray] = None
    """Jobs present at the end of the run, in the init_jobs layout (track_jobs or
    init_jobs set): pass it back as options.init_jobs to continue the run."""

    job_departures: Optional[np.ndarray] = None
    """[id, station, class, time] of each departure of a tagged init_jobs job."""

    # Finite capacity region (FCR) metrics [regions x classes]
    QNfcr: Optional[np.ndarray] = None
    """FCR mean queue lengths (raw in-region job count) [regions x classes]"""

    UNfcr: Optional[np.ndarray] = None
    """FCR mean utilizations (NaN; not applicable) [regions x classes]"""

    RNfcr: Optional[np.ndarray] = None
    """FCR mean response times [regions x classes]"""

    TNfcr: Optional[np.ndarray] = None
    """FCR mean throughputs [regions x classes]"""

    ANfcr: Optional[np.ndarray] = None
    """FCR mean arrival rates [regions x classes]"""

    WNfcr: Optional[np.ndarray] = None
    """FCR mean residence times [regions x classes]"""

    WeightNfcr: Optional[np.ndarray] = None
    """FCR mean total weight (weighted occupation); row sum = region aggregate [regions x classes]"""

    MemOccNfcr: Optional[np.ndarray] = None
    """FCR mean memory occupation; row sum = region aggregate [regions x classes]"""

    DropRateJoin: Optional[np.ndarray] = None
    """Fork-Join quorum sibling-drop rate [stations x classes]: rate of forked
    siblings discarded because they arrive after a quorum/PARTIAL Join already
    fired. Non-zero only at Join station rows; folded into getAvgLossTable."""

    FJ: Optional[dict] = None
    """Fork-join section metrics from the engine's top-level "forkJoin" block: forks, joins
    (0-based node indices, one per pair of sn.fj, fork-major) and QLen, RespT, Tput
    [pairs x classes]. None when the model has no pair or the engine wrote no block."""
