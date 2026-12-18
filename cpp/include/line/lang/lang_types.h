/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LANG_TYPES_H
#define LINE_LANG_LANG_TYPES_H

/**
 * @file
 * @ingroup line_lang
 * Enumerations and the minimal distribution descriptor shared by the model
 * layer of the C++ port.
 *
 * The numeric values are the MATLAB ones (matlab/src/lang/constant), not a
 * fresh numbering, because they cross the JSON boundary and appear in the
 * dumps used as parity oracles. _kb/11 records that MATLAB and Python disagree
 * on ProcessType numbering (MATLAB starts at EXP=0, Python at EXP=1); this port
 * follows MATLAB, the reference implementation, so a numeric comparison against
 * a MATLAB dump is meaningful and one against a Python dump is not -- compare
 * by name there.
 *
 * SCOPE: the model layer added here exists to run SolverLN over a layered
 * queueing network whose layers are solved by SolverMVA. It carries the
 * scheduling disciplines, node kinds and precedence types that path reaches
 * and REFUSES the rest by name rather than silently mapping them onto a
 * neighbour, because a discipline that is silently treated as FCFS returns a
 * plausible number that is wrong.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "line/api/mam/map_moment.h"
#include "line/api/mc/dtmc_solve.h"
#include "line/lang/nnpp.h"
#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/lu.h"
#include "line/util/matrix.h"

namespace line {
namespace lang {

/** Solver output metrics, with the numeric values of MATLAB `MetricType`. */
enum class MetricType {
    ResidT = 0,
    RespT = 1,
    DropRate = 2,
    QLen = 3,
    QueueT = 4,
    FCRWeight = 5,
    FCRMemOcc = 6,
    FJQLen = 7,
    FJRespT = 8,
    RespTSink = 9,
    SysQLen = 10,
    SysRespT = 11,
    SysTput = 12,
    Tput = 13,
    ArvR = 14,
    TputSink = 15,
    Util = 16,
    TranQLen = 17,
    TranUtil = 18,
    TranTput = 19,
    TranRespT = 20,
    Tard = 21,
    SysTard = 22
};

/** Port of `MetricType.toText`. */
inline const char* metric_to_text(MetricType metric) {
    switch (metric) {
        case MetricType::ResidT: return "Residence Time";
        case MetricType::RespT: return "Response Time";
        case MetricType::DropRate: return "Drop Rate";
        case MetricType::QLen: return "Number of Customers";
        case MetricType::QueueT: return "Queue Time";
        case MetricType::FCRWeight: return "FCR Total Weight";
        case MetricType::FCRMemOcc: return "FCR Memory Occupation";
        case MetricType::FJQLen: return "Fork Join Number of Customers";
        case MetricType::FJRespT: return "Fork Join Response Time";
        case MetricType::RespTSink: return "Response Time per Sink";
        case MetricType::SysQLen: return "System Number of Customers";
        case MetricType::SysRespT: return "System Response Time";
        case MetricType::SysTput: return "System Throughput";
        case MetricType::Tput: return "Throughput";
        case MetricType::ArvR: return "Arrival Rate";
        case MetricType::TputSink: return "Throughput per Sink";
        case MetricType::Util: return "Utilization";
        case MetricType::TranQLen: return "Tran Number of Customers";
        case MetricType::TranUtil: return "Tran Utilization";
        case MetricType::TranTput: return "Tran Throughput";
        case MetricType::TranRespT: return "Tran Response Time";
        case MetricType::Tard: return "Tardiness";
        case MetricType::SysTard: return "System Tardiness";
        default: return "Unknown Metric";
    }
}

/**
 * The events a state can undergo, with the values of MATLAB EventType.
 *
 * An event is ACTIVE at the node that schedules it and PASSIVE at the node
 * that receives it: a DEP at one station is the ARV at the next, and only the
 * active half carries a rate. The passive half is marked with a rate of -1,
 * which the generator assembly replaces with the active rate -- a convention
 * that only reads as a sentinel because a rate can never be negative.
 */
enum class EventType {
    INIT = -1,     ///< the model is initialized, t = 0
    LOCAL = 0,     ///< dummy event, no state change outside the node
    ARV = 1,       ///< a job arrives
    DEP = 2,       ///< a job departs
    PHASE = 3,     ///< service advances a phase WITHOUT departing
    READ = 4,      ///< a cache item is read
    STAGE = 5,     ///< a random environment changes stage
    ENABLE = 6,    ///< an SPN mode becomes enabled
    FIRE = 7,      ///< an SPN mode fires
    PRE = 8,       ///< consume from a place or queue buffer, no server effect
    POST = 9,      ///< produce to a place or queue buffer
    RENEGE = 10,   ///< a waiting job abandons the queue (impatience)
    RETRY = 11,    ///< an orbiting job retries entry at a retrial station
    SWITCH = 12,   ///< a polling server advances its switchover timer
    FAILURE = 13,  ///< the server breaks down, going from up to down
    REPAIR = 14,   ///< the server is repaired, going from down to up, resuming
                   ///< the held job, which is why it emits no START
    START = 15,    ///< a job begins or resumes holding a server
    PREEMPT = 16,  ///< a job holding a server is pushed back into the buffer
    DROP = 17,     ///< an arriving job is lost (full buffer or region, balking);
                   ///< emitted only by simulation event logs
    SETUP = 18,    ///< a station server's setup clock moves a phase or completes
                   ///< (Queue.setDelayOff), making the server ACTIVE
    DELAYOFF = 19  ///< a station server's delay-off clock moves a phase or expires,
                   ///< turning the server OFF
};
// START and PREEMPT are instantaneous tags on the arc of the ARV or DEP that
// causes them, never the active half of an sn.sync entry: no clock, no state,
// no change to any numerical result. PREEMPT is spelled in full because PRE
// already names the Petri-net pre-arc.

inline const char* event_to_text(EventType e) {
    switch (e) {
        case EventType::ARV: return "ARV";
        case EventType::DEP: return "DEP";
        case EventType::PHASE: return "PHASE";
        case EventType::READ: return "READ";
        case EventType::LOCAL: return "LOCAL";
        case EventType::STAGE: return "STAGE";
        case EventType::ENABLE: return "ENABLE";
        case EventType::FIRE: return "FIRE";
        case EventType::PRE: return "PRE";
        case EventType::POST: return "POST";
        case EventType::RENEGE: return "RENEGE";
        case EventType::RETRY: return "RETRY";
        case EventType::SWITCH: return "SWITCH";
        case EventType::FAILURE: return "FAILURE";
        case EventType::REPAIR: return "REPAIR";
        case EventType::START: return "START";
        case EventType::PREEMPT: return "PREEMPT";
        case EventType::SETUP: return "SETUP";
        case EventType::DELAYOFF: return "DELAYOFF";
        default: return "INIT";
    }
}

/**
 * G-network signal classes, with the values of MATLAB SignalType.
 *
 * A signal is not a job: it never joins a station, it acts on the jobs already
 * there and is annihilated. REPLY is the odd one out -- it completes a
 * synchronous call and then joins as an ordinary job.
 */
enum class SignalType {
    REPLY = 0,       ///< completes a synchronous call, releasing a held server
    NEGATIVE = 1,    ///< removes a batch of jobs (Gelenbe's negative customer)
    CATASTROPHE = 2  ///< removes EVERY job at the station
};

/** Which job a negative signal removes, with the values of MATLAB RemovalPolicy. */
enum class RemovalPolicy {
    RANDOM = 0,  ///< uniform over waiting AND in-service jobs
    FCFS = 1,    ///< the oldest waiting job; servers only once nobody waits
    LCFS = 2     ///< the newest waiting job; servers only once nobody waits
};

/** Scheduling disciplines, with the values of MATLAB SchedStrategy. */
enum class SchedStrategy {
    INF = 0,
    FCFS = 1,
    LCFS = 2,
    SIRO = 3,
    SJF = 4,
    LJF = 5,
    PS = 6,
    DPS = 7,
    GPS = 8,
    SEPT = 9,
    LEPT = 10,
    HOL = 11,
    FORK = 12,
    EXT = 13,
    REF = 14,
    LCFSPR = 15,
    POLLING = 16,
    // The preemptive and priority families. PR resumes an interrupted job in
    // the phase it held; PI restarts it from the entry phase, which is why the
    // two cannot share an encoding: PR must carry the phase of EVERY preempted
    // job, PI need not. FCFSPRIO is MATLAB's alias for HOL, so it is not a
    // distinct enumerator here.
    PSPRIO = 17,
    DPSPRIO = 18,
    GPSPRIO = 19,
    LCFSPI = 20,
    LCFSPRIO = 21,
    LCFSPRPRIO = 22,
    LCFSPIPRIO = 23,
    FCFSPR = 24,
    FCFSPI = 25,
    FCFSPRPRIO = 26,
    FCFSPIPRIO = 27,
    SRPT = 28,
    SRPTPRIO = 29,
    EDD = 30,
    EDF = 31,
    LPS = 32,
    PSJF = 33,
    FB = 34,
    LAS = 34,  // Least Attained Service: an ALIAS of FB (same value), as SchedStrategy.LAS in MATLAB and Python
    LRPT = 35,
    SETF = 36,
    FSP = 37,
    PAS = 38,
    OI = 39,
    // Round robin with a finite time slice (quantum), Haverkort (1998), Sect. 6.4.
    // Solved by this port's CTMC and SSA (rr_info.h, after_event_station_rr)
    // and simulated by the native LDES engine (EV_QUANTUM in ldes_engine.h).
    RR = 40,
    // First-come-first-matched stochastic matching (Comte 2022): the
    // discipline of the Matching node (nodes.h). Solved by SolverNC through
    // qsys_match_fcfm and by the CTMC/SSA ordered-word chain (matching_station.h).
    FCFM = 41,
    NONE = -1
};

inline const char* sched_to_text(SchedStrategy s) {
    switch (s) {
        case SchedStrategy::INF: return "inf";
        case SchedStrategy::FCFS: return "fcfs";
        case SchedStrategy::LCFS: return "lcfs";
        case SchedStrategy::SIRO: return "siro";
        case SchedStrategy::SJF: return "sjf";
        case SchedStrategy::LJF: return "ljf";
        case SchedStrategy::PS: return "ps";
        case SchedStrategy::DPS: return "dps";
        case SchedStrategy::GPS: return "gps";
        case SchedStrategy::SEPT: return "sept";
        case SchedStrategy::LEPT: return "lept";
        case SchedStrategy::HOL: return "hol";
        case SchedStrategy::FORK: return "fork";
        case SchedStrategy::EXT: return "ext";
        case SchedStrategy::REF: return "ref";
        case SchedStrategy::LCFSPR: return "lcfspr";
        case SchedStrategy::POLLING: return "polling";
        case SchedStrategy::SRPT: return "srpt";
        case SchedStrategy::LPS: return "lps";
        case SchedStrategy::PSJF: return "psjf";
        case SchedStrategy::FB: return "fb";
        case SchedStrategy::LRPT: return "lrpt";
        case SchedStrategy::SETF: return "setf";
        case SchedStrategy::FSP: return "fsp";
        case SchedStrategy::PSPRIO: return "psprio";
        case SchedStrategy::DPSPRIO: return "dpsprio";
        case SchedStrategy::GPSPRIO: return "gpsprio";
        case SchedStrategy::LCFSPI: return "lcfspi";
        case SchedStrategy::LCFSPRIO: return "lcfsprio";
        case SchedStrategy::LCFSPRPRIO: return "lcfsprprio";
        case SchedStrategy::LCFSPIPRIO: return "lcfspiprio";
        case SchedStrategy::FCFSPR: return "fcfspr";
        case SchedStrategy::FCFSPI: return "fcfspi";
        case SchedStrategy::FCFSPRPRIO: return "fcfsprprio";
        case SchedStrategy::FCFSPIPRIO: return "fcfspiprio";
        case SchedStrategy::SRPTPRIO: return "srptprio";
        case SchedStrategy::EDD: return "edd";
        case SchedStrategy::EDF: return "edf";
        case SchedStrategy::PAS: return "pas";
        case SchedStrategy::OI: return "oi";
        case SchedStrategy::RR: return "rr";
        case SchedStrategy::FCFM: return "fcfm";
        default: return "none";
    }
}

/** Parse the `scheduling` attribute of an .lqnx processor or task. */
inline SchedStrategy sched_from_lqnx(const std::string& s) {
    if (s == "inf" || s == "INF") return SchedStrategy::INF;
    if (s == "fcfs" || s == "FCFS") return SchedStrategy::FCFS;
    if (s == "ps" || s == "PS") return SchedStrategy::PS;
    if (s == "ref" || s == "REF") return SchedStrategy::REF;
    if (s == "hol" || s == "HOL") return SchedStrategy::HOL;
    // lqns spells preemptive priority resume (SCHEDULE_PPR) "pri"; "pp" is the
    // stale lqn-core.xsd spelling, absent from the lqns 6.2.31 sources. It is
    // preemptive, so it is FCFSPRPRIO and not the non-preemptive HOL
    if (s == "pri" || s == "PRI" || s == "pp") return SchedStrategy::FCFSPRPRIO;
    if (s == "rand" || s == "siro") return SchedStrategy::SIRO;
    if (s == "sjf") return SchedStrategy::SJF;
    if (s == "ljf") return SchedStrategy::LJF;
    if (s == "lcfs") return SchedStrategy::LCFS;
    if (s == "burst" || s == "poll") return SchedStrategy::FCFS;
    // lqns completely fair scheduling: SchedStrategy.fromText maps it to GPS; <group> shares are not read there either
    if (s == "cfs" || s == "CFS") return SchedStrategy::GPS;
    throw UnsupportedError(ErrorKind{"Import"}, "lqn reader: unsupported scheduling discipline '" + s + "'");
}

/**
 * The `scheduling` attribute an .lqnx processor or task carries for a strategy.
 *
 * The inverse of sched_from_lqnx over the disciplines the schema spells, and a
 * refusal by name for every other one. It refuses rather than falling back on
 * fcfs because the file is handed to an external solver: a task written as fcfs
 * when the model says lcfspr is answered, not rejected, and the discipline
 * would be lost inside a number that looks ordinary.
 */
inline std::string sched_to_lqnx(SchedStrategy s) {
    switch (s) {
        case SchedStrategy::INF: return "inf";
        case SchedStrategy::FCFS: return "fcfs";
        case SchedStrategy::PS: return "ps";
        case SchedStrategy::REF: return "ref";
        case SchedStrategy::HOL: return "hol";
        case SchedStrategy::FCFSPRPRIO: return "pri";
        case SchedStrategy::SIRO: return "rand";
        case SchedStrategy::SJF: return "sjf";
        case SchedStrategy::LJF: return "ljf";
        case SchedStrategy::LCFS: return "lcfs";
        default:
            throw UnsupportedError(ErrorKind{"Export"},
                std::string("the LQN XML schema has no spelling for scheduling discipline '") +
                sched_to_text(s) + "'; it carries inf, fcfs, ps, ref, hol, pri, rand, sjf, ljf and lcfs");
    }
}

/** Node kinds, with the values of MATLAB NodeType. */
enum class NodeType {
    Queue = 0,
    Source = 1,
    Delay = 2,
    ClassSwitch = 3,
    Logger = 4,
    Cache = 5,
    Router = 6,
    Fork = 7,
    Place = 8,
    Transition = 9,
    Region = 10,
    Join = 11,
    Sink = 12
};

/** Name of a node kind, for diagnostics. The JSON spelling lives in the writer. */
inline const char* node_type_to_text(NodeType t) {
    switch (t) {
        case NodeType::Queue: return "Queue";
        case NodeType::Source: return "Source";
        case NodeType::Delay: return "Delay";
        case NodeType::ClassSwitch: return "ClassSwitch";
        case NodeType::Logger: return "Logger";
        case NodeType::Cache: return "Cache";
        case NodeType::Router: return "Router";
        case NodeType::Fork: return "Fork";
        case NodeType::Place: return "Place";
        case NodeType::Transition: return "Transition";
        case NodeType::Region: return "Region";
        case NodeType::Join: return "Join";
        case NodeType::Sink: return "Sink";
    }
    return "Unknown";
}

/** SPN transition timing, with the values of MATLAB TimingStrategy. */
enum class TimingStrategy {
    TIMED = 0,      ///< fires after its firing distribution elapses
    IMMEDIATE = 1   ///< fires with zero delay, resolved by weight and priority
};

/** Job class kinds, with the values of MATLAB JobClassType. */
enum class JobClassType { OPEN = 0, CLOSED = 1 };

/** Polling service disciplines, with the values of MATLAB PollingType. */
enum class PollingType {
    GATED = 0,        ///< serve exactly the jobs present at the polling instant
    EXHAUSTIVE = 1,   ///< serve until the queue empties
    KLIMITED = 2,     ///< serve at most K per visit (K in pollingPar)
    DECREMENTING = 3, ///< serve until the queue is one shorter than at arrival
    GLIMITED = 4      ///< serve at most K of the jobs present at the polling instant
};

/**
 * Visit-order rules of a polling server, with the values of MATLAB
 * PollingOrder. CYCLIC walks the ring (or the polling table); the others are
 * load-dependent and choose the next buffer when a visit ends.
 */
enum class PollingOrder {
    CYCLIC = 0,     ///< fixed cyclic order (or the polling table)
    SKIPEMPTY = 1,  ///< next non-empty buffer in cyclic order
    LQF = 2,        ///< longest buffer first, ties to the cyclic successor
    THRESHOLD = 3   ///< a priority buffer above its threshold, else SKIPEMPTY
};

/** Visit-timer scopes of a polling server, with the values of MATLAB PollingTimer. */
enum class PollingTimer {
    NONE = 0,    ///< no visit timer
    LOCAL = 1,   ///< a timer per visit, drawn at the polling instant
    GLOBAL = 2   ///< a timed token: per-class target rotation timers
};

/** Cache replacement policies, with the values of MATLAB ReplacementStrategy. */
enum class ReplacementStrategy {
    RR = 0,     ///< random replacement
    FIFO = 1,   ///< first in, first out
    SFIFO = 2,  ///< strict FIFO
    LRU = 3,    ///< least recently used
    HLRU = 4,   ///< h-LRU / LRU(m): h lists, promote i -> i+1 on a hit
    CLIMB = 5,  ///< move up one position on a hit (transposition rule)
    QLRU = 6    ///< q-LRU: LRU with probabilistic admission on a miss
};

/** Routing strategies, with the values of MATLAB RoutingStrategy. */
enum class RoutingStrategy {
    RAND = 0,
    PROB = 1,
    RROBIN = 2,
    WRROBIN = 3,
    JSQ = 4,
    FIRING = 5,
    SQ = 6,
    /** Krzesinski (1987) product-form state-dependent routing. */
    SDR = 7,
    DISABLED = -1
};

inline const char* routing_to_text(RoutingStrategy r) {
    switch (r) {
        case RoutingStrategy::RAND: return "rand";
        case RoutingStrategy::PROB: return "prob";
        case RoutingStrategy::RROBIN: return "rrobin";
        case RoutingStrategy::WRROBIN: return "wrrobin";
        case RoutingStrategy::JSQ: return "jsq";
        case RoutingStrategy::FIRING: return "firing";
        case RoutingStrategy::SQ: return "sq";
        case RoutingStrategy::SDR: return "sdr";
        default: return "disabled";
    }
}

/**
 * Blocking and loss rules, with the values of MATLAB DropStrategy.
 *
 * WAITQ is -1 and is also the marker `refreshCapacity` writes where the rule is
 * never consulted (an unbounded station, or a closed class), so it means two
 * different things depending on the station's capacity; see the comment in
 * refresh_capacity().
 */
enum class DropStrategy {
    WAITQ = -1,
    DROP = 1,
    BAS = 2,
    BBS = 3,
    RSRD = 4,
    RETRIAL = 5,
    RETRIAL_WITH_LIMIT = 6
};

/**
 * Impatience kinds, with the values of MATLAB ImpatienceType.
 *
 * RENEGING is a timer a job started at a queue; BALKING is a decision taken
 * BEFORE joining, on the state of the queue, and is parameterized by
 * `Station::balking` rather than by a distribution; RETRIAL sends the job to an
 * orbit and is parameterized by `RetrialParam`.
 */
enum class ImpatienceType { NONE = 0, RENEGING = 1, BALKING = 2, RETRIAL = 3 };

/** Balking rules, with the values of MATLAB BalkingStrategy. */
enum class BalkingStrategy { NONE = 0, QUEUE_LENGTH = 1, EXPECTED_WAIT = 2, COMBINED = 3 };

/**
 * How a heterogeneous station picks among its server types, MATLAB
 * HeteroSchedPolicy. ORDER is the default: the declared order of the types.
 */
enum class HeteroSchedPolicy { ORDER = 0, ALIS = 1, ALFS = 2, FAIRNESS = 3, FSF = 4, RAIS = 5 };

/**
 * When a Place releases a served token, MATLAB DepartureDiscipline. NORMAL is
 * the standard queueing-Petri-net rule (available on completion); FIFO holds
 * it until every earlier arrival to the depository has been released.
 */
enum class DepartureDiscipline { NORMAL = 0, FIFO = 1 };

/** Join rules, with the values of MATLAB JoinStrategy. */
enum class JoinStrategy { STD = 1, PARTIAL = 2 };

/** LQN element kinds, with the values of MATLAB LayeredNetworkElement. */
enum class LqnElement { HOST = 0, TASK = 1, ENTRY = 2, ACTIVITY = 3, CALL = 4 };

/** Call kinds, with the values of MATLAB CallType. */
enum class CallType { NONE = 0, SYNC = 1, ASYNC = 2, FWD = 3 };

/** Activity precedence kinds, with the values of MATLAB ActivityPrecedenceType. */
enum class PrecedenceType {
    NONE = 0,
    PRE_SEQ = 1,
    PRE_AND = 2,
    PRE_OR = 3,
    POST_SEQ = 11,
    POST_AND = 12,
    POST_OR = 13,
    POST_LOOP = 14,
    POST_CACHE = 15
};

/** Distribution kinds, with the values of MATLAB ProcessType. */
enum class ProcessType {
    EXP = 0,
    ERLANG = 1,
    HYPEREXP = 2,
    PH = 3,
    APH = 4,
    MAP = 5,
    UNIFORM = 6,
    DET = 7,
    COXIAN = 8,
    GAMMA = 9,
    PARETO = 10,
    MMPP2 = 11,
    REPLAYER = 12,
    IMMEDIATE = 13,
    DISABLED = 14,
    COX2 = 15,
    WEIBULL = 16,
    LOGNORMAL = 17,
    DUNIFORM = 18,
    BERNOULLI = 19,
    /**
     * A `Prior`: a weighted set of ALTERNATIVE distributions, or a density over
     * a scalar parameter plus a factory from it. It is not a mixture -- each
     * alternative is a separate model realization -- and only SolverUQ consumes
     * it; every other solver refuses it through Feature::Prior.
     */
    PRIOR = 20,
    BINOMIAL = 21,
    POISSON = 22,
    GEOMETRIC = 23,
    BMAP = 24,
    ME = 25,
    RAP = 26,
    DISCRETESAMPLER = 27,
    ZIPF = 28,
    DMAP = 29,
    MMAP = 31,
    EMPIRICALCDF = 32,
    /**
     * The time-INHOMOGENEOUS families of Ko and Pender (ORL 45, 2017): an
     * NHPP is a rate schedule lambda(t), a MAPt a (D0(t), D1(t)) schedule and a
     * PHt an (alpha(t), S(t)) one, all piecewise constant on one breakpoint
     * vector and optionally cyclic. The numeric values are MATLAB's
     * (`ProcessType.m:41-43`).
     *
     * THEY CARRY A NOMINAL PAIR TOO. `Distrib::D0`/`D1` hold the width-weighted
     * time average of the schedule, which is what `sn_schedule_nominal` returns
     * as its first two outputs and what every consumer that has no notion of
     * time -- the phase count, the rate, the fluid layout -- reads. The schedule
     * itself lives in `sched_bp`/`sched_D0`/`sched_D1` beside it, and only a
     * solver that integrates in time looks at it.
     */
    NHPP = 33,
    MAPT = 34,
    PHT = 35,
    /**
     * The MARKED families, MATLAB's `ProcessType.m:36-38`. A mark is a label
     * carried by an event, and at a Source it selects the class of the arriving
     * job (`Source.setMarkedArrival`, `sn.markidx`, `marked_classes`).
     *
     * MPH is the RENEWAL special case of MMAP: a PH with K marked exits,
     * lowered by D0 = S and D1k = s_k*alpha. MMAPT is MMAP with a
     * piecewise-constant matrix schedule, carried in `sched_Dmark` beside
     * `sched_D0`/`sched_D1`. MPHT is the same lowering applied segment by
     * segment, so it is STORED CONVERTED to MMAPT form exactly as a PHt is
     * stored as its equivalent MAPt pair, and the marked schedule walk serves
     * both.
     *
     * MPH keeps an id of its own rather than aliasing MMAP, so a solver that
     * cannot honour a marked renewal process refuses it explicitly instead of
     * inheriting MMAP's support. Every `procid == MMAP` test that should also
     * accept a marked renewal process is therefore a MEMBERSHIP test.
     */
    MPH = 36,
    MMAPT = 37,
    MPHT = 38,
    /**
     * BMMAPT crosses the BATCH axis with the two above: a block is indexed by
     * segment, mark and batch size, carried in `sched_Dbatch` beside
     * `sched_Dmark`, and one epoch releases a batch of jobs that all carry the
     * same mark. It reduces to MMAPT when every batch size is 1 and to BMAP
     * when the schedule is flat.
     *
     * Like MPH it keeps an id of its own so a solver that cannot release
     * batches refuses it by name instead of inheriting MMAPT's support, and
     * every `procid == BMAP` test that should serve every batch family is
     * therefore a MEMBERSHIP test, `process_is_batch`.
     */
    BMMAPT = 39,
    /**
     * Three reliability laws of Trivedi and Bobbio, "Reliability and
     * Availability Engineering" (2017), Sec. 3.2: the log-logistic (Fisk) law,
     * an atom at zero mixed with any law, and a mass at infinity mixed with
     * any law. The values are MATLAB `ProcessType.m`'s. The two wrappers carry
     * the law they wrap in `Distrib::inner`; a Defective has an infinite mean,
     * so it is a lifetime law only and no Network accepts it.
     */
    LOGLOGISTIC = 40,
    MASSATORIGIN = 41,
    DEFECTIVE = 42,
    /**
     * A nonstationary non-Poisson arrival process (thinning + SCIATA): a rate
     * function lambda(t) on [0, S] and a dispersion ratio C, generated by
     * thinning a Weibull equilibrium renewal process inverted through a
     * piecewise-constant majorizer (`line/lang/nnpp.h`). MATLAB's value. The law
     * itself is carried in `Distrib::nnpp`; `D0`/`D1` hold the Poisson nominal at
     * the time-average rate, as an NHPP's do. Only SolverLDES simulates it.
     */
    NNPP = 43,
    /**
     * A Gaussian, and the ONE family whose value is not MATLAB's, because
     * MATLAB has none to copy: `ProcessType.m` stops at 35 and `Normal.m` is a
     * `ContinuousDistribution` with no id at all, exactly as `Normal.java` and
     * the python `Normal` have none. That is not an oversight in the reference
     * -- a Gaussian has mass below zero, so it can never be a service or
     * interarrival process and can never appear in `sn.proc`. It reaches this
     * port only as the PARAMETER density of a continuous `Prior`, where it is
     * read through `dist_cdf` and `dist_quantile` and never through
     * `dist_to_map`.
     *
     * The value is deliberately far outside the ids MATLAB assigns (0..38 as of
     * the marked families) so that it can never collide with one added later; `sn.procid` must never carry it, and
     * `dist_to_map` refuses it by name rather than handing back the Erlang fit
     * its default arm would otherwise produce for a law with negative support.
     */
    NORMAL = 100,
    NONE = -1
};

/** The MATLAB ProcessType name, as `sn.procid` prints it. */
inline const char* process_to_text(ProcessType p) {
    switch (p) {
        case ProcessType::EXP: return "Exp";
        case ProcessType::ERLANG: return "Erlang";
        case ProcessType::HYPEREXP: return "HyperExp";
        case ProcessType::PH: return "PH";
        case ProcessType::APH: return "APH";
        case ProcessType::MAP: return "MAP";
        case ProcessType::UNIFORM: return "Uniform";
        case ProcessType::DET: return "Det";
        case ProcessType::COXIAN: return "Coxian";
        case ProcessType::GAMMA: return "Gamma";
        case ProcessType::PARETO: return "Pareto";
        case ProcessType::MMPP2: return "MMPP2";
        case ProcessType::REPLAYER: return "Replayer";
        case ProcessType::IMMEDIATE: return "Immediate";
        case ProcessType::DISABLED: return "Disabled";
        case ProcessType::COX2: return "Cox2";
        case ProcessType::WEIBULL: return "Weibull";
        case ProcessType::LOGNORMAL: return "Lognormal";
        case ProcessType::DUNIFORM: return "DiscreteUniform";
        case ProcessType::BERNOULLI: return "Bernoulli";
        case ProcessType::BINOMIAL: return "Binomial";
        case ProcessType::POISSON: return "Poisson";
        case ProcessType::GEOMETRIC: return "Geometric";
        case ProcessType::BMAP: return "BMAP";
        case ProcessType::ME: return "ME";
        case ProcessType::RAP: return "RAP";
        case ProcessType::DISCRETESAMPLER: return "DiscreteSampler";
        case ProcessType::ZIPF: return "Zipf";
        case ProcessType::DMAP: return "DMAP";
        case ProcessType::MMAP: return "MMAP";
        case ProcessType::EMPIRICALCDF: return "EmpiricalCDF";
        case ProcessType::PRIOR: return "Prior";
        case ProcessType::NHPP: return "NHPP";
        case ProcessType::MAPT: return "MAPt";
        case ProcessType::PHT: return "PHt";
        case ProcessType::MPH: return "MPH";
        case ProcessType::MMAPT: return "MMAPt";
        case ProcessType::MPHT: return "MPHt";
        case ProcessType::BMMAPT: return "BMMAPt";
        case ProcessType::LOGLOGISTIC: return "LogLogistic";
        case ProcessType::MASSATORIGIN: return "MassAtOrigin";
        case ProcessType::DEFECTIVE: return "Defective";
        case ProcessType::NNPP: return "NNPP";
        case ProcessType::NORMAL: return "Normal";
        default: return "none";
    }
}

/**
 * `ProcessType.isMarkovian`: true when `sn.proc` carries an exact matrix
 * representation of the law, rather than the Erlang fit `convertToMAP` leaves
 * there for the parameter-only families. ME and RAP count -- their
 * representation is the matrix-exponential analogue, not a generator -- and the
 * discrete families do not, so a solver reading `sn.proc` as the law must gate
 * on this exactly as MATLAB `ProcessType.m` does.
 */
inline bool process_is_markovian(ProcessType p) {
    switch (p) {
        case ProcessType::EXP:
        case ProcessType::ERLANG:
        case ProcessType::HYPEREXP:
        case ProcessType::PH:
        case ProcessType::APH:
        case ProcessType::MAP:
        case ProcessType::COXIAN:
        case ProcessType::COX2:
        case ProcessType::MMPP2:
        case ProcessType::ME:
        case ProcessType::RAP:
        case ProcessType::DMAP:
        case ProcessType::BMAP:
        case ProcessType::MMAP:
        case ProcessType::MPH:
        case ProcessType::MMAPT:
        case ProcessType::MPHT:
        case ProcessType::BMMAPT: return true;
        default: return false;
    }
}

/**
 * True when the type carries PER-MARK arrival blocks, i.e. an event of this
 * process is labelled and the label is meaningful to the model. At a Source the
 * label selects the class of the arriving job (`marked_classes`, `sn.markidx`).
 */
inline bool process_is_marked_stationary(ProcessType p) {
    return p == ProcessType::MMAP || p == ProcessType::MPH;
}

/**
 * True when `sn.proc` holds the MARKED SCHEDULE slot. MPHt is stored lowered to
 * MMAPt form segment by segment, so one walk serves both, exactly as one MAPt
 * walk serves MAPt and PHt.
 */
inline bool process_is_marked_schedule(ProcessType p) {
    return p == ProcessType::MMAPT || p == ProcessType::MPHT || p == ProcessType::BMMAPT;
}

/**
 * True when an EVENT of this process releases (or, as a service process, completes) a
 * BATCH of jobs whose size the process itself carries in its blocks.
 *
 * The batch twin of `process_is_marked_stationary` and `process_is_marked_schedule`,
 * and the same rule applies: a procid test that should serve every batch family is a
 * MEMBERSHIP test, never equality with `ProcessType::BMAP`.
 *
 * Disjoint from `Station::arrival_batch`, which is a SEPARATE batch-size law bolted
 * onto a renewal stream by `Source.setArrivalBatch`. A process that is batch already
 * carries its own sizes, so the two are mutually exclusive by construction.
 *
 * BMMAPT is ALSO `process_is_marked_schedule`, and deliberately: a consumer gated on
 * that predicate reads it as the MMAPt it aggregates down to, which is right for
 * anything batch-blind and WRONG for anything that releases jobs.
 */
inline bool process_is_batch(ProcessType p) {
    return p == ProcessType::BMAP || p == ProcessType::BMMAPT;
}

/**
 * True for every marked family. MPH is the renewal special case of MMAP and
 * lowers to the same M3A cell (D0 = S, D1k = s_k*alpha), so a consumer reading
 * that layout must gate on `process_is_marked_stationary` rather than on
 * equality with `ProcessType::MMAP`.
 */
inline bool process_is_marked(ProcessType p) {
    return process_is_marked_stationary(p) || process_is_marked_schedule(p);
}

/**
 * A class-dependent scaling map, `sn.cdscaling`.
 *
 * It takes the per-class population vector at one station and returns the
 * per-class rate multipliers, which is the signature `pfqn_cdfun` consumes; the
 * alias resolves to the same std::function type as `pfqn::CdScaling`, so a map
 * built here is passed straight through to the api layer.
 */
template <class T>
using CdScaling = std::function<std::vector<T>(const std::vector<T>&)>;

/**
 * A globally state-dependent scaling, `sn.gdscaling`.
 *
 * Unlike CdScaling it is declared on the NETWORK, not on a station: the argument
 * is the FULL population matrix, given row-major as nstations rows of nclasses
 * entries, and the result is either one scalar, one entry per station, or one
 * entry per (station, class) in the same row-major order. This is the Whittle
 * primitive -- a rate that reads the whole state -- and no per-station scaling
 * can express it when one route holds several resources at once.
 */
template <class T>
using GdScaling = std::function<std::vector<T>(const std::vector<T>&)>;

// ---------------------------------------------------------------------------
// Global constants
// ---------------------------------------------------------------------------

/**
 * The MATLAB GlobalConstants, as reported by lineStart at its defaults.
 *
 * These are doubles on purpose even in the exact instantiation: they are
 * tolerances and sentinels of the ALGORITHM, not quantities of the model, and
 * `lineStart` prints exactly these values. Converting them through
 * num_traits<T>::from_double keeps the exact backend reproducing the same
 * branch decisions as the reference rather than a mathematically cleaner set.
 */
struct GlobalConstants {
    static constexpr double FineTol = 1e-8;
    static constexpr double CoarseTol = 1e-3;
    static constexpr double Zero = 1e-14;
    /** Below this an off-diagonal entry is NO ARC of the phase / state graph. */
    static constexpr double ArcTol = 1e-12;
    /** Rate of an Immediate distribution; its mean is 1/Immediate = 1e-8. */
    static constexpr double Immediate = 1e8;
    /**
     * Stand-in for an unbounded COUNT, MATLAB `GlobalConstants.MaxInt`. Used
     * where a state row must hold a server count and Inf is not a count.
     */
    static constexpr double MaxInt = 2147483647.0;
};

// ---------------------------------------------------------------------------
// Distribution descriptor
// ---------------------------------------------------------------------------

/**
 * A LINE Distribution, as the model layer and `sn` carry it.
 *
 * WHAT EACH CONSUMER READS, which is why all of it is here:
 *   sn.rates, sn.scv     the first two moments -- every AMVA path
 *   sn.procid            the type tag -- the qsys and QNA dispatch
 *   sn.proc, sn.pie      the (D0,D1) pair -- QNA, RQNA, cache, polling
 *   sn.mu, sn.phi        the phase rates and completion probabilities
 *   sn.phases            the order of that representation
 *   sn.lst               the Laplace-Stieltjes transform -- M/G/1 analyzers
 *
 * `params` holds the constructor arguments in MATLAB's getParam order, so a
 * dump can be compared parameter by parameter rather than through the moments,
 * which two different distributions can share.
 *
 * Two values are special and must not be confused, because they enter the
 * struct as opposite extremes:
 *   Immediate  mean = 1/GlobalConstants.Immediate = 1e-8, rate = 1e8
 *   Disabled   rate = NaN, which marks a (station, class) pair the class never
 *              visits; the chain and visit machinery keys on it.
 *
 * ARITHMETIC. The Markovian families are rational in their parameters and are
 * built exactly. Gamma, Weibull and Lognormal are not -- their moments call
 * tgamma or exp -- so their factories refuse by name under exact arithmetic
 * rather than returning a rounded rational that would look exact.
 */
template <class T>
struct PriorSpec;

template <class T>
struct Distrib;
template <class T>
void dmap_refresh_moments(Distrib<T>& d);

template <class T>
struct Distrib {
    ProcessType type = ProcessType::DISABLED;
    /**
     * The law as DECLARED, when this one is a surrogate fitted over it.
     *
     * `sn_nonmarkov_toph` installs a fitted (D0,D1) over a Gamma or a Lognormal
     * and retags `type` PH or ME, after which nothing names or evaluates the law
     * the user wrote. MMAP[K]/G[K]/1 reads that law's TRANSFORM rather than the
     * fit, so it needs the original; every other consumer wants the surrogate
     * and reads this struct as before. Null when no substitution has happened.
     * A POINTER, and shared, for the reason `prior` below is one: an inline
     * member would make the type self-embedding.
     */
    std::shared_ptr<Distrib<T>> declared;
    T mean = num_traits<T>::from_int(0);
    T scv = num_traits<T>::from_int(1);
    bool disabled = true;
    /** Constructor arguments, in MATLAB getParam order. */
    std::vector<T> params;
    /** Replayer / Trace samples; empty for every other type. */
    std::vector<T> trace;
    /**
     * The trace FILE a Replayer was read from, when there was one.
     *
     * The samples above are what every solver in this port uses, so the path is
     * carried only for the exporters: `saveServiceStrategy` hands JMT a
     * `ReplayerPar` naming a file, and a Replayer exported without it is a JMT
     * model that reads nothing. Empty when the samples were supplied directly.
     * `network_writer.h` emits it for the same reason: the samples have no wire
     * form, so without the path a Replayer is written back as the moments and
     * reloads as a different law.
     */
    std::string trace_file;
    /** Built by cox2(mu1, mu2, phi1), MATLAB's 3-argument `Coxian(mu1, mu2, phi1)`; read only by the code generators. */
    bool cox_scalar_form = false;
    /**
     * The (D0,D1) pair when the type carries one directly.
     *
     * EMPTY for Det, Uniform, Pareto, Gamma, Weibull, Lognormal and Replayer:
     * MATLAB's getProcess returns their raw PARAMETERS there, and
     * refreshProcessRepresentations replaces them with an Erlang approximation
     * (`convertToMAP`) on the way into sn.proc. That conversion is a property
     * of the refresh, not of the distribution, so it is not done here; see
     * dist_to_map() in lang/distribution.h.
     */
    Matrix<T> D0, D1;
    /**
     * MMAP per-class D1 blocks / BMAP per-batch-size blocks; empty otherwise.
     *
     * OVERLOADED, and the type says which reading applies. For a BMMAPt it carries
     * the MARK reading -- the width-weighted, BATCH-AGGREGATED per-mark averages --
     * because that is what `mam::mmap_lambda` is asked for when the engine reports
     * per-mark source throughputs. Its batch nominal is derived from `sched_Dbatch`
     * instead, so the two axes never contend for this one field.
     */
    std::vector<Matrix<T>> Dmark;
    /**
     * The alternatives of a `Prior`, set only when `type == PRIOR`.
     *
     * A POINTER, and shared: `PriorSpec` holds `Distrib<T>` values, so an
     * inline member would make the type self-embedding, and the spec is
     * immutable once built, so copying a service table copies a pointer rather
     * than a design. `mean` and `scv` beside it are the MIXTURE moments, as
     * MATLAB's `Prior.getMean`/`getSCV` return: a Prior that reaches
     * `refresh_rates` therefore lowers to a rate rather than to a NaN. That is
     * for honesty of the struct dump only -- the featset gate refuses the model
     * before any solver reads those rates, and `dist_to_map`, `dist_lst` and
     * `dist_moment` refuse a Prior by name.
     */
    std::shared_ptr<PriorSpec<T>> prior;
    /**
     * The wrapped law of a MassAtOrigin or a Defective, null otherwise. Its
     * probability (p0 or pInf) is `params[0]`, MATLAB getParam(1). A pointer
     * for the reason `declared` is one.
     */
    std::shared_ptr<Distrib<T>> inner;
    /**
     * The NNPP law, set only when `type == NNPP`, null otherwise. It is the C++
     * form of MATLAB's `sn.proc{i}{r} = {majBreakpoints, majRates, cyclic,
     * dispersion, kind, params, horizon}`: `majorizer_breakpoints()`,
     * `majorizer_rates()`, `is_cyclic()`, `dispersion()`, `kind()`, `params()`
     * and `horizon()` return those seven entries in that order. Immutable and
     * shared, so copying a service table copies a pointer.
     */
    std::shared_ptr<const Nnpp> nnpp;
    bool is_prior() const { return type == ProcessType::PRIOR; }

    /**
     * `sn.proc{i}{r} = {breakpoints, A, B, cyclic}` of a MAPt / PHt / NHPP.
     *
     * `sched_bp` has one more entry than there are segments -- it is the
     * BOUNDARY vector, so segment k is in force on [bp(k), bp(k+1)) -- and
     * `sched_D0[k]`, `sched_D1[k]` are the pair of segment k, ALREADY in MAP
     * form. A PHt is stored converted, D0 = S and D1 = (-S e) alpha, because
     * `sn_schedule_nominal` converts it on every read and keeping the raw
     * (alpha, S) here would make every consumer repeat that conversion and one
     * of them eventually forget. The raw form is not needed: the conversion is
     * lossless and nothing downstream asks for alpha again.
     *
     * EMPTY FOR EVERY OTHER TYPE. `has_schedule()` is the test, and a solver
     * with no notion of time simply never calls it -- the nominal pair in
     * `D0`/`D1` is a complete, time-averaged answer for such a solver.
     */
    std::vector<T> sched_bp;
    std::vector<Matrix<T>> sched_D0, sched_D1;
    /**
     * The MARKED schedule, `sched_Dmark[c][k]` being the block of mark c+1 in segment k.
     * Empty for an unmarked schedule. `sched_D1[k]` stays the per-segment AGGREGATE
     * sum_c sched_Dmark[c][k], so every consumer that ignores marks reads the same
     * unmarked schedule it always did; this is the schedule twin of `Dmark` beside `D1`.
     */
    std::vector<std::vector<Matrix<T>>> sched_Dmark;
    /**
     * The BATCH marked schedule, `sched_Dbatch[c][b][k]` being the block that, in
     * segment k, releases a batch of b+1 jobs all carrying mark c+1. Empty for every
     * family but BMMAPt.
     *
     * The two derived levels stay populated beside it and are what keeps every
     * existing consumer working: `sched_Dmark[c][k]` is the batch-aggregated
     * sum_b sched_Dbatch[c][b][k], and `sched_D1[k]` the aggregate over marks as
     * well. So a consumer that ignores batches reads the MMAPt this hides down to,
     * and one that ignores marks too reads the MAPt. Only a consumer that actually
     * RELEASES jobs has to look here; `has_batch_schedule()` is the test.
     *
     * The batch axis is DENSE in b = 1..B, as BMAP's blocks are, so an unused batch
     * size is a zero block rather than a gap.
     */
    std::vector<std::vector<std::vector<Matrix<T>>>> sched_Dbatch;
    bool sched_cyclic = false;
    bool has_schedule() const { return !sched_D0.empty(); }
    bool has_marked_schedule() const { return !sched_Dmark.empty(); }
    bool has_batch_schedule() const { return !sched_Dbatch.empty(); }
    /** Largest batch size the schedule declares, or 1 when it carries no batch axis. */
    std::size_t max_batch_size() const {
        return sched_Dbatch.empty() ? std::size_t(1) : sched_Dbatch[0].size();
    }

    static Distrib exp_mean(const T& m) {
        const T one = num_traits<T>::from_int(1);
        Distrib d;
        d.type = ProcessType::EXP;
        d.mean = m;
        d.scv = one;
        d.disabled = false;
        const T lambda = m > num_traits<T>::from_int(0) ? T(one / m)
                                                       : num_traits<T>::from_double(
                                                             GlobalConstants::Immediate);
        // A non-positive mean is Exp.fitMean's clamp to rate Immediate, whose
        // mean is 1/Immediate, not 0: a zero mean beside a 1e8 rate is refused
        // by the native LDES sampler and written as rate 0 to JSIM (the srvn
        // phantom call seed at a processor layer, seedCallService).
        if (!(m > num_traits<T>::from_int(0))) d.mean = T(one / lambda);
        d.params.push_back(lambda);
        d.D0 = Matrix<T>(1, 1, T(-lambda));
        d.D1 = Matrix<T>(1, 1, lambda);
        return d;
    }
    static Distrib exp_rate(const T& r) {
        const T zero = num_traits<T>::from_int(0);
        if (r <= zero) {
            // Exp.fitRate(0) rationale: see _kb/04-networkstruct.md (cpp port notes)
            return exp_mean(num_traits<T>::from_double(1.0 / GlobalConstants::Zero));
        }
        return exp_mean(T(num_traits<T>::from_int(1) / r));
    }
    /**
     * The point mass at zero.
     *
     * The Immediate singleton. Its MEAN is zero and its RATE is 1e8, and the
     * two are deliberately not reciprocal: MATLAB's Immediate.getMean() returns
     * 0 while Immediate.getRate() returns GlobalConstants.Immediate, and both
     * are read, by different callers. SolverLN reads the mean (a task with an
     * Immediate think time contributes no think time); Network.refreshRates
     * reads the rate (the station serves the class in 1e-8 time units, not in
     * zero, which would be an infinite service rate the MVA recursion cannot
     * carry). Collapsing them onto 1/mean or 1/rate breaks one caller or the
     * other, so the type tag decides.
     *
     * Its SCV is 1, NOT the 0 of a degenerate distribution. The reference makes
     * this explicit -- `Immediate.getSCV` returns 1 in MATLAB, in the JAR and in
     * Python -- because Immediate is realised downstream as an exponential of
     * rate GlobalConstants.Immediate rather than as a Dirac: `rate()` below
     * returns 1e8, and the SCV has to be the one that goes with it. Declaring 0
     * here is invisible on a layer of PS or infinite-server stations, where the
     * AMVA correction does not read the SCV at all, and shows up only once a
     * layer holds an FCFS or multiserver station -- so it survives a model like
     * lqn_ofbiz and breaks a model like lqn_basic.
     */
    static Distrib immediate() {
        Distrib d;
        d.type = ProcessType::IMMEDIATE;
        d.mean = num_traits<T>::from_int(0);
        d.scv = num_traits<T>::from_int(1);
        d.disabled = false;
        const T imm = num_traits<T>::from_double(GlobalConstants::Immediate);
        d.D0 = Matrix<T>(1, 1, T(-imm));
        d.D1 = Matrix<T>(1, 1, imm);
        return d;
    }
    static Distrib disabled_dist() { return Distrib(); }
    static Distrib det(const T& m) {
        Distrib d;
        d.type = ProcessType::DET;
        d.mean = m;
        d.scv = num_traits<T>::from_int(0);
        d.disabled = false;
        d.params.push_back(m);
        return d;
    }

    // -----------------------------------------------------------------------
    // The Markovian families: (D0,D1) is built here, exactly
    // -----------------------------------------------------------------------

    /** Erlang(alpha, r): r phases of rate alpha, as MATLAB's Erlang(phaseRate, nphases). */
    static Distrib erlang(const T& phase_rate, std::size_t r) {
        const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
        if (r == 0) throw InputError("Erlang: the number of phases must be positive");
        if (!(phase_rate > zero)) throw InputError("Erlang: the phase rate must be positive");
        Distrib d;
        d.type = ProcessType::ERLANG;
        d.disabled = false;
        d.params.push_back(phase_rate);
        d.params.push_back(num_traits<T>::from_int(static_cast<long>(r)));
        d.mean = T(num_traits<T>::from_int(static_cast<long>(r)) / phase_rate);
        d.scv = T(one / num_traits<T>::from_int(static_cast<long>(r)));
        d.D0 = Matrix<T>(r, r, zero);
        d.D1 = Matrix<T>(r, r, zero);
        for (std::size_t i = 0; i < r; ++i) {
            d.D0(i, i) = T(-phase_rate);
            if (i + 1 < r) d.D0(i, i + 1) = phase_rate;
        }
        d.D1(r - 1, 0) = phase_rate;
        return d;
    }

    /**
     * Erlang fitted to a mean and an SCV, as MATLAB's Erlang.fitMeanAndSCV.
     *
     * AN SCV ABOVE ONE IS REFUSED, not answered. An Erlang of order r has
     * SCV = 1/r, so the family reaches 1 and no higher; ceil(1/c2) is 1 for
     * every c2 > 1, and returning that means handing back an EXPONENTIAL under
     * the name of the distribution the caller asked for. MATLAB errors here and
     * this port now does too, so a mis-specified SCV is a diagnostic rather
     * than a silently different service process.
     */
    static Distrib erlang_fit(const T& m, const T& c2) {
        const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
        if (!(c2 > zero)) throw InputError("Erlang.fitMeanAndSCV: the SCV must be positive");
        if (c2 > one)
            throw InputError(
                "Erlang.fitMeanAndSCV: the Erlang distribution requires a squared coefficient "
                "of variation <= 1; use HyperExp, Coxian or APH above 1");
        // MATLAB: r = ceil(1/scv); alpha = r/mean
        const double r_d = std::ceil(1.0 / num_traits<T>::to_double(c2));
        const std::size_t r = static_cast<std::size_t>(r_d < 1.0 ? 1.0 : r_d);
        return erlang(T(num_traits<T>::from_int(static_cast<long>(r)) / m), r);
    }

    /**
     * The same for any number of branches, which is what MATLAB `HyperExp`
     * accepts and what the writers emit as vector `p` and `lambda`. The
     * two-branch entry point stays because it carries MATLAB's getParam order
     * (p, lambda1, lambda2), which a parameter-by-parameter dump compares
     * against.
     */
    static Distrib hyperexp_n(const std::vector<T>& p, const std::vector<T>& lambda) {
        const T zero = num_traits<T>::from_int(0), two = num_traits<T>::from_int(2);
        const std::size_t n = p.size();
        if (n == 0 || lambda.size() != n)
            throw InputError("HyperExp: p and lambda must be non-empty and of equal length");
        Distrib d;
        d.type = ProcessType::HYPEREXP;
        d.disabled = false;
        for (const T& v : p) d.params.push_back(v);
        for (const T& v : lambda) d.params.push_back(v);
        d.D0 = Matrix<T>(n, n, zero);
        d.D1 = Matrix<T>(n, n, zero);
        T m1 = zero, m2 = zero;
        for (std::size_t i = 0; i < n; ++i) {
            if (!(lambda[i] > zero)) throw InputError("HyperExp: the phase rates must be positive");
            d.D0(i, i) = T(-lambda[i]);
            for (std::size_t j = 0; j < n; ++j) d.D1(i, j) = T(lambda[i] * p[j]);
            m1 += T(p[i] / lambda[i]);
            m2 += T(two * p[i] / (lambda[i] * lambda[i]));
        }
        d.mean = m1;
        d.scv = T((m2 - m1 * m1) / (m1 * m1));
        return d;
    }

    /**
     * HyperExp(p, lambda1, lambda2): phase i chosen with probability p_i.
     *
     * D1(i,j) = mu(i) p(j) -- the OUTER product. Associating the other way
     * gives D1(i,j) = mu(i) p(i) replicated across the row, whose rows no
     * longer sum with D0 to zero; _kb records that trap in the MATLAB class.
     */
    static Distrib hyperexp(const T& p, const T& lambda1, const T& lambda2) {
        const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
        if (!(lambda1 > zero) || !(lambda2 > zero))
            throw InputError("HyperExp: the phase rates must be positive");
        if (p < zero || p > one) throw InputError("HyperExp: p is not a probability");
        Distrib d;
        d.type = ProcessType::HYPEREXP;
        d.disabled = false;
        d.params.push_back(p);
        d.params.push_back(lambda1);
        d.params.push_back(lambda2);
        const T q = T(one - p);
        d.mean = T(p / lambda1 + q / lambda2);
        const T m2 = T(num_traits<T>::from_int(2) *
                       (p / (lambda1 * lambda1) + q / (lambda2 * lambda2)));
        d.scv = T((m2 - d.mean * d.mean) / (d.mean * d.mean));
        d.D0 = Matrix<T>(2, 2, zero);
        d.D1 = Matrix<T>(2, 2, zero);
        d.D0(0, 0) = T(-lambda1);
        d.D0(1, 1) = T(-lambda2);
        d.D1(0, 0) = T(lambda1 * p);
        d.D1(0, 1) = T(lambda1 * q);
        d.D1(1, 0) = T(lambda2 * p);
        d.D1(1, 1) = T(lambda2 * q);
        return d;
    }

    /**
     * Coxian(mu, phi): phase i completes with probability phi(i) and otherwise
     * moves to phase i+1. The last phase always completes.
     */
    static Distrib coxian(const std::vector<T>& mu, const std::vector<T>& phi) {
        const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
        const std::size_t n = mu.size();
        if (n == 0 || phi.size() != n)
            throw InputError("Coxian: mu and phi must be non-empty and of equal length");
        Distrib d;
        d.type = n == 2 ? ProcessType::COX2 : ProcessType::COXIAN;
        d.disabled = false;
        for (const T& v : mu) d.params.push_back(v);
        for (const T& v : phi) d.params.push_back(v);
        d.D0 = Matrix<T>(n, n, zero);
        d.D1 = Matrix<T>(n, n, zero);
        for (std::size_t i = 0; i < n; ++i) {
            if (!(mu[i] > zero)) throw InputError("Coxian: the phase rates must be positive");
            d.D0(i, i) = T(-mu[i]);
            if (i + 1 < n) d.D0(i, i + 1) = T(mu[i] * (one - phi[i]));
            d.D1(i, 0) = T(mu[i] * phi[i]);
        }
        // moments of the absorbing chain started in phase 1: m_k = k! e_1 (-D0)^-k e
        d.mean = ph_moment_from(d.D0, 1, 1);
        const T m2 = ph_moment_from(d.D0, 1, 2);
        d.scv = T((m2 - d.mean * d.mean) / (d.mean * d.mean));
        return d;
    }

    /** Cox2(mu1, mu2, phi1), MATLAB's two-phase Coxian constructor. */
    static Distrib cox2(const T& mu1, const T& mu2, const T& phi1) {
        std::vector<T> mu, phi;
        mu.push_back(mu1);
        mu.push_back(mu2);
        phi.push_back(phi1);
        phi.push_back(num_traits<T>::from_int(1));
        Distrib d = coxian(mu, phi);
        d.cox_scalar_form = true;
        return d;
    }

    /**
     * PH / APH given by (alpha, A): D0 = A and D1 = (-A e) alpha.
     *
     * `acyclic` selects the type tag only; the representation is the same, and
     * no consumer of sn.proc distinguishes them.
     */
    static Distrib phase_type(const std::vector<T>& alpha, const Matrix<T>& A, bool acyclic) {
        const T zero = num_traits<T>::from_int(0);
        const std::size_t n = alpha.size();
        if (n == 0 || A.rows() != n || A.cols() != n)
            throw InputError("PH: alpha and the subgenerator have inconsistent sizes");
        Distrib d;
        d.type = acyclic ? ProcessType::APH : ProcessType::PH;
        d.disabled = false;
        for (const T& v : alpha) d.params.push_back(v);
        d.D0 = A;
        d.D1 = Matrix<T>(n, n, zero);
        for (std::size_t i = 0; i < n; ++i) {
            T out = zero;
            for (std::size_t j = 0; j < n; ++j) out += A(i, j);
            for (std::size_t j = 0; j < n; ++j) d.D1(i, j) = T(-out * alpha[j]);
        }
        d.mean = ph_moment(alpha, A, 1);
        const T m2 = ph_moment(alpha, A, 2);
        d.scv = T((m2 - d.mean * d.mean) / (d.mean * d.mean));
        return d;
    }

    /** A MAP given by its two matrices; the moments are those of its stationary phase. */
    static Distrib map_dist(const Matrix<T>& D0, const Matrix<T>& D1, ProcessType tag) {
        if (D0.rows() != D0.cols() || D1.rows() != D1.cols() || D0.rows() != D1.rows())
            throw InputError("MAP: D0 and D1 must be square and of the same order");
        // A PH/APH given in MAP form is the renewal D1 = s alpha with s = -D0 e: recover
        // alpha, so the law carries its entry vector and moments like any phase_type.
        if (tag == ProcessType::PH || tag == ProcessType::APH) {
            const std::size_t n = D0.rows();
            std::vector<T> s(n, num_traits<T>::from_int(0)), alpha(n, num_traits<T>::from_int(0));
            T stot = num_traits<T>::from_int(0);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) s[i] -= D0(i, j);
                stot += s[i];
            }
            if (n == 0 || num_traits<T>::to_double(stot) <= 0.0)
                throw InputError("PH: the subgenerator D0 has no exit rate");
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t i = 0; i < n; ++i) alpha[j] += D1(i, j);
                alpha[j] = T(alpha[j] / stot);
            }
            double scale = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                    scale = std::max(scale, std::fabs(num_traits<T>::to_double(D1(i, j))));
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                    if (std::fabs(num_traits<T>::to_double(T(D1(i, j) - s[i] * alpha[j]))) >
                        1e-10 * std::max(1.0, scale))
                        throw InputError("PH: D1 must equal the exit vector -D0 e times the entry "
                                         "vector; this (D0, D1) is not a renewal phase-type");
            return phase_type(alpha, D0, tag == ProcessType::APH);
        }
        Distrib d;
        d.type = tag;
        d.disabled = false;
        d.D0 = D0;
        d.D1 = D1;
        // The moments of the law itself, so a MAP read before it is installed is not a zero-mean service.
        // A pair with no arrivals has no finite mean: keep the placeholders and let installation refuse it.
        d.mean = num_traits<T>::from_int(0);
        d.scv = num_traits<T>::from_int(1);
        if (tag == ProcessType::DMAP) {
            dmap_refresh_moments(d);
        } else {
            mam::Map<T> m;
            m.D0 = D0;
            m.D1 = D1;
            if (mam::map_lambda(m) != num_traits<T>::from_int(0)) {
                d.mean = mam::map_mean(m);
                d.scv = mam::map_scv(m);
            }
        }
        return d;
    }

    // -----------------------------------------------------------------------
    // The time-inhomogeneous families (Ko-Pender)
    // -----------------------------------------------------------------------

    /**
     * Reject a schedule segment that is not a generator, the check MATLAB, the JAR
     * and Python all apply and this port used to skip.
     *
     * D0's off-diagonal and every arrival block must be non-negative, and
     * D0 + sum(blocks) must have zero row sums in every segment. Without it a
     * negative rate or a leaking row reaches the sampler, where it surfaces as a
     * negative holding time or a walk that never fires -- a wrong answer rather
     * than a refusal.
     */
    static void check_sched_generator(const std::string& who,
                                      const std::vector<Matrix<T>>& D0segs,
                                      const std::vector<std::vector<Matrix<T>>>& blocks) {
        const T zero = num_traits<T>::from_int(0);
        for (std::size_t k = 0; k < D0segs.size(); ++k) {
            const Matrix<T>& A = D0segs[k];
            for (std::size_t i = 0; i < A.rows(); ++i) {
                T rowsum = zero;
                for (std::size_t j = 0; j < A.cols(); ++j) {
                    if (i != j && num_traits<T>::to_double(A(i, j)) < 0.0)
                        throw InputError(who + ": off-diagonal D0 entries must be non-negative; "
                                         "segment " + std::to_string(k + 1) + " entry (" +
                                         std::to_string(i) + "," + std::to_string(j) + ") is not");
                    rowsum += A(i, j);
                }
                for (const std::vector<Matrix<T>>& blk : blocks) {
                    for (std::size_t j = 0; j < blk[k].cols(); ++j) {
                        if (num_traits<T>::to_double(blk[k](i, j)) < 0.0)
                            throw InputError(who + ": every arrival block must be non-negative; "
                                             "segment " + std::to_string(k + 1) + " entry (" +
                                             std::to_string(i) + "," + std::to_string(j) +
                                             ") is not");
                        rowsum += blk[k](i, j);
                    }
                }
                if (std::fabs(num_traits<T>::to_double(rowsum)) > 1e-10)
                    throw InputError(who + ": D0 plus every arrival block must have zero row sums "
                                     "(generator); segment " + std::to_string(k + 1) + " row " +
                                     std::to_string(i) + " sums to " +
                                     std::to_string(num_traits<T>::to_double(rowsum)));
            }
        }
    }

    /**
     * Reject a schedule whose matrices do not share one sparsity pattern, the twin of
     * MATLAB's `MAPt.checkCommonSupport`.
     *
     * The fluid solver expresses a segment as a per-entry multiplier on a nominal
     * matrix, and that multiplier is undefined where the nominal entry is zero.
     */
    static void check_common_support(const std::string& who, const std::string& label,
                                     const std::vector<Matrix<T>>& mats, bool ignore_diagonal) {
        if (mats.empty()) return;
        for (std::size_t k = 1; k < mats.size(); ++k) {
            for (std::size_t i = 0; i < mats[0].rows(); ++i)
                for (std::size_t j = 0; j < mats[0].cols(); ++j) {
                    if (ignore_diagonal && i == j) continue;
                    const bool a = num_traits<T>::to_double(mats[0](i, j)) != 0.0;
                    const bool b = num_traits<T>::to_double(mats[k](i, j)) != 0.0;
                    if (a != b)
                        throw InputError(who + ": the " + label + " sparsity pattern must be "
                                         "identical across segments; segment " +
                                         std::to_string(k + 1) + " differs from segment 1 at (" +
                                         std::to_string(i) + "," + std::to_string(j) + "). A "
                                         "schedule that switches a transition on or off cannot be "
                                         "expressed as a per-entry multiplier on the time-averaged "
                                         "process. Keep the entry present with a small positive "
                                         "rate instead.");
                }
        }
    }

    /** The shared constructor of the three schedule families. */
    static Distrib sched_dist(const std::vector<T>& breakpoints,
                              const std::vector<Matrix<T>>& D0segs,
                              const std::vector<Matrix<T>>& D1segs, bool cyclic, ProcessType tag) {
        const T zero = num_traits<T>::from_int(0);
        const std::string who = process_to_text(tag);
        const std::size_t n = D0segs.size();
        if (n == 0 || D1segs.size() != n)
            throw InputError(who + ": the two segment lists must be non-empty and equally long");
        if (breakpoints.size() != n + 1)
            throw InputError(who +
                             ": breakpoints is the BOUNDARY vector and must hold one more entry "
                             "than there are segments");
        for (std::size_t k = 0; k + 1 < breakpoints.size(); ++k)
            if (!(breakpoints[k + 1] > breakpoints[k]))
                throw InputError(who + ": breakpoints must be strictly increasing");
        const std::size_t order = D0segs[0].rows();
        for (std::size_t k = 0; k < n; ++k)
            if (D0segs[k].rows() != order || D0segs[k].cols() != order ||
                D1segs[k].rows() != order || D1segs[k].cols() != order)
                throw InputError(who +
                                 ": every segment must have the same order; the schedule "
                                 "modulates one phase structure and does not switch between them");
        // The generator check the other three codebases apply and this port used to
        // skip. It runs on the AGGREGATE arrival matrix, so it serves every schedule
        // family: a marked or batched one has already summed its blocks into D1segs.
        {
            std::vector<std::vector<Matrix<T>>> one;
            one.push_back(D1segs);
            check_sched_generator(who, D0segs, one);
        }

        Distrib d;
        d.type = tag;
        d.disabled = false;
        d.sched_bp = breakpoints;
        d.sched_D0 = D0segs;
        d.sched_D1 = D1segs;
        d.sched_cyclic = cyclic;
        // The nominal pair: the width-weighted time average, i.e. the first two
        // outputs of `sn_schedule_nominal`.
        T total = zero;
        for (std::size_t k = 0; k < n; ++k) total += T(breakpoints[k + 1] - breakpoints[k]);
        d.D0 = Matrix<T>(order, order, zero);
        d.D1 = Matrix<T>(order, order, zero);
        for (std::size_t k = 0; k < n; ++k) {
            const T w = T(T(breakpoints[k + 1] - breakpoints[k]) / total);
            for (std::size_t a = 0; a < order; ++a)
                for (std::size_t b = 0; b < order; ++b) {
                    d.D0(a, b) += w * D0segs[k](a, b);
                    d.D1(a, b) += w * D1segs[k](a, b);
                }
        }
        // Same convention as `map_dist`: the moments of a MAP are computed by
        // `dist_moment`, not stored.
        d.mean = zero;
        d.scv = num_traits<T>::from_int(1);
        return d;
    }

    /**
     * MAPt(breakpoints, {D0_k}, {D1_k}, cyclic): a piecewise-constant
     * (D0(t), D1(t)).
     *
     * `breakpoints` is the boundary vector, so it holds one more entry than
     * there are segments and must be strictly increasing. Every segment must
     * have the SAME ORDER: the schedule modulates one phase structure, it does
     * not switch between structures, and a solver that integrated across a
     * change of order would have no way to map the phase occupancy across the
     * boundary. That is the reference's own constructor requirement.
     *
     * `D0` / `D1` are set to the WIDTH-WEIGHTED TIME AVERAGE of the segments,
     * which is `sn_schedule_nominal`'s nominal pair: it is the stationary
     * carrier of the phase structure the schedule modulates, so the phase count
     * and the mean rate a time-blind consumer reads are the ones the model
     * actually has.
     */
    static Distrib mapt(const std::vector<T>& breakpoints, const std::vector<Matrix<T>>& D0segs,
                        const std::vector<Matrix<T>>& D1segs, bool cyclic) {
        check_common_support("MAPt", "off-diagonal D0", D0segs, true);
        check_common_support("MAPt", "D1", D1segs, false);
        return sched_dist(breakpoints, D0segs, D1segs, cyclic, ProcessType::MAPT);
    }

    /**
     * PHt(breakpoints, {alpha_k}, {S_k}, cyclic), stored as its equivalent MAP
     * schedule: D0 = S and D1 = (-S e) alpha, the pair `sn_schedule_nominal`
     * builds from a PHt slot.
     */
    static Distrib pht(const std::vector<T>& breakpoints, const std::vector<std::vector<T>>& alphas,
                       const std::vector<Matrix<T>>& Ssegs, bool cyclic) {
        const T zero = num_traits<T>::from_int(0);
        if (alphas.size() != Ssegs.size() || alphas.empty())
            throw InputError("PHt: alpha and S must have the same, non-zero number of segments");
        std::vector<Matrix<T>> D0segs, D1segs;
        for (std::size_t k = 0; k < Ssegs.size(); ++k) {
            const Matrix<T>& S = Ssegs[k];
            const std::vector<T>& a = alphas[k];
            if (S.rows() != S.cols() || S.rows() != a.size())
                throw InputError("PHt: alpha and the sub-generator disagree in order");
            Matrix<T> D1(S.rows(), S.cols(), zero);
            for (std::size_t i = 0; i < S.rows(); ++i) {
                T s = zero;
                for (std::size_t j = 0; j < S.cols(); ++j) s += S(i, j);
                for (std::size_t j = 0; j < S.cols(); ++j) D1(i, j) = T(-s * a[j]);
            }
            D0segs.push_back(S);
            D1segs.push_back(D1);
        }
        Distrib d = sched_dist(breakpoints, D0segs, D1segs, cyclic, ProcessType::PHT);
        return d;
    }

    /**
     * MMAPt(breakpoints, {D0_k}, {{D1^(c)_k}}, cyclic): the marked schedule.
     *
     * `Dmarksegs` is MARK-MAJOR, `Dmarksegs[c][k]` being the block of mark c+1 in segment
     * k, matching the wire order of the `D1k` key. The aggregate per segment becomes
     * `sched_D1`, so the unmarked schedule this lowers to is exactly the MAPt with the
     * same matrices and a K = 1 MMAPt IS that MAPt.
     */
    static Distrib mmapt(const std::vector<T>& breakpoints, const std::vector<Matrix<T>>& D0segs,
                         const std::vector<std::vector<Matrix<T>>>& Dmarksegs, bool cyclic) {
        const T zero = num_traits<T>::from_int(0);
        if (Dmarksegs.empty()) throw InputError("MMAPt: no marked arrival block was given");
        const std::size_t n = D0segs.size();
        for (const std::vector<Matrix<T>>& blk : Dmarksegs)
            if (blk.size() != n)
                throw InputError("MMAPt: every mark must be defined on the whole schedule; one "
                                 "carries " + std::to_string(blk.size()) + " segments against " +
                                 std::to_string(n) + " in D0");
        std::vector<Matrix<T>> D1segs;
        for (std::size_t k = 0; k < n; ++k) {
            Matrix<T> agg(D0segs[k].rows(), D0segs[k].cols(), zero);
            for (const std::vector<Matrix<T>>& blk : Dmarksegs) {
                if (blk[k].rows() != D0segs[k].rows() || blk[k].cols() != D0segs[k].cols())
                    throw InputError("MMAPt: a mark block and D0 disagree in order in segment " +
                                     std::to_string(k + 1));
                for (std::size_t a = 0; a < agg.rows(); ++a)
                    for (std::size_t b = 0; b < agg.cols(); ++b) agg(a, b) += blk[k](a, b);
            }
            D1segs.push_back(agg);
        }
        check_common_support("MMAPt", "off-diagonal D0", D0segs, true);
        for (std::size_t c = 0; c < Dmarksegs.size(); ++c)
            check_common_support("MMAPt", "D1 of mark " + std::to_string(c + 1), Dmarksegs[c],
                                 false);
        check_common_support("MMAPt", "aggregate D1", D1segs, false);
        Distrib d = sched_dist(breakpoints, D0segs, D1segs, cyclic, ProcessType::MMAPT);
        d.sched_Dmark = Dmarksegs;
        // The nominal per-mark blocks, beside the nominal aggregate `sched_dist` built.
        T total = zero;
        for (std::size_t k = 0; k < n; ++k) total += T(breakpoints[k + 1] - breakpoints[k]);
        const std::size_t order = D0segs[0].rows();
        for (const std::vector<Matrix<T>>& blk : Dmarksegs) {
            Matrix<T> nom(order, order, zero);
            for (std::size_t k = 0; k < n; ++k) {
                const T w = T(T(breakpoints[k + 1] - breakpoints[k]) / total);
                for (std::size_t a = 0; a < order; ++a)
                    for (std::size_t b = 0; b < order; ++b) nom(a, b) += w * blk[k](a, b);
            }
            d.Dmark.push_back(nom);
        }
        return d;
    }

    /**
     * BMMAPt(breakpoints, {D0_k}, {{{D^(c,b)_k}}}, cyclic): the BATCH marked schedule.
     *
     * `Dbatchsegs` is MARK-MAJOR, then BATCH, then segment: `Dbatchsegs[c][b][k]` is
     * the block that, in segment k, releases a batch of b+1 jobs all carrying mark
     * c+1. The batch axis is DENSE, as BMAP's blocks are, so an unused batch size is
     * declared as a zero block rather than omitted.
     *
     * Two derived levels are built here and are what makes the family cheap: the
     * batch-aggregated per-mark blocks become `sched_Dmark`, so every MMAPt consumer
     * reads the marked schedule unchanged, and their sum becomes `sched_D1`, so every
     * MAPt consumer reads the unmarked one. A B = 1 BMMAPt therefore IS the MMAPt
     * with the same blocks, and with K = 1 as well it IS the MAPt.
     *
     * The support rule binds the per-mark AGGREGATES and the total, not the
     * individual (mark, batch) blocks: requiring one pattern there too would forbid
     * a batch composition that changes with the segment, which is the one thing this
     * family exists to express and which neither reduction needs.
     */
    static Distrib bmmapt(const std::vector<T>& breakpoints, const std::vector<Matrix<T>>& D0segs,
                          const std::vector<std::vector<std::vector<Matrix<T>>>>& Dbatchsegs,
                          bool cyclic) {
        const T zero = num_traits<T>::from_int(0);
        if (Dbatchsegs.empty()) throw InputError("BMMAPt: no marked batch block was given");
        const std::size_t n = D0segs.size();
        if (n == 0) throw InputError("BMMAPt: D0 must carry at least one segment");
        const std::size_t B = Dbatchsegs[0].size();
        if (B == 0) throw InputError("BMMAPt: mark 1 declares no batch size");
        for (std::size_t c = 0; c < Dbatchsegs.size(); ++c) {
            if (Dbatchsegs[c].size() != B)
                throw InputError("BMMAPt: mark " + std::to_string(c + 1) + " declares " +
                                 std::to_string(Dbatchsegs[c].size()) + " batch sizes against " +
                                 std::to_string(B) + " in mark 1; the batch axis is dense and "
                                 "every mark must span it (use a zero block for an unused size)");
            for (std::size_t b = 0; b < B; ++b)
                if (Dbatchsegs[c][b].size() != n)
                    throw InputError("BMMAPt: block (mark " + std::to_string(c + 1) + ", batch " +
                                     std::to_string(b + 1) + ") carries " +
                                     std::to_string(Dbatchsegs[c][b].size()) +
                                     " segments against " + std::to_string(n) + " in D0; every "
                                     "block must be defined on the whole schedule");
        }
        // The two derived levels: batch-aggregated per mark, then aggregated over marks.
        std::vector<std::vector<Matrix<T>>> Dmarksegs;
        for (std::size_t c = 0; c < Dbatchsegs.size(); ++c) {
            std::vector<Matrix<T>> permark;
            for (std::size_t k = 0; k < n; ++k) {
                Matrix<T> acc(D0segs[k].rows(), D0segs[k].cols(), zero);
                for (std::size_t b = 0; b < B; ++b) {
                    const Matrix<T>& M = Dbatchsegs[c][b][k];
                    if (M.rows() != D0segs[k].rows() || M.cols() != D0segs[k].cols())
                        throw InputError("BMMAPt: block (mark " + std::to_string(c + 1) +
                                         ", batch " + std::to_string(b + 1) + ") and D0 disagree "
                                         "in order in segment " + std::to_string(k + 1));
                    for (std::size_t a = 0; a < acc.rows(); ++a)
                        for (std::size_t d = 0; d < acc.cols(); ++d) acc(a, d) += M(a, d);
                }
                permark.push_back(acc);
            }
            Dmarksegs.push_back(permark);
        }
        // Through mmapt, which builds sched_D1, the nominal pair and the nominal
        // per-mark blocks, and applies the generator and common-support checks to
        // exactly the three levels the reductions are constructed from.
        Distrib d = mmapt(breakpoints, D0segs, Dmarksegs, cyclic);
        d.type = ProcessType::BMMAPT;
        d.sched_Dbatch = Dbatchsegs;
        return d;
    }

    /**
     * MPHt(breakpoints, {alpha_k}, {S_k}, {{s^(c)_k}}, cyclic), stored LOWERED to MMAPt
     * form segment by segment: D0_k = S_k and D1^(c)_k = s^(c)_k alpha_k.
     *
     * Same treatment a PHt gets, for the same reason: one representation means one walk.
     * The exit vectors must partition the absorption rate, sum_c s^(c)_k = -S_k e, which
     * is what makes D0 plus the blocks a generator in every segment.
     */
    static Distrib mpht(const std::vector<T>& breakpoints,
                        const std::vector<std::vector<T>>& alphas,
                        const std::vector<Matrix<T>>& Ssegs,
                        const std::vector<std::vector<std::vector<T>>>& exits, bool cyclic) {
        const T zero = num_traits<T>::from_int(0);
        if (alphas.size() != Ssegs.size() || alphas.empty())
            throw InputError("MPHt: alpha and S must have the same, non-zero number of segments");
        if (exits.empty()) throw InputError("MPHt: no marked exit vector was given");
        const std::size_t n = Ssegs.size();
        for (const std::vector<std::vector<T>>& ex : exits)
            if (ex.size() != n)
                throw InputError("MPHt: every mark must be defined on the whole schedule");
        std::vector<std::vector<Matrix<T>>> Dmarksegs;
        for (const std::vector<std::vector<T>>& ex : exits) {
            std::vector<Matrix<T>> blocks;
            for (std::size_t k = 0; k < n; ++k) {
                const Matrix<T>& S = Ssegs[k];
                const std::vector<T>& a = alphas[k];
                if (S.rows() != S.cols() || S.rows() != a.size() || ex[k].size() != S.rows())
                    throw InputError("MPHt: alpha, S and the exit vector disagree in order in "
                                     "segment " + std::to_string(k + 1));
                Matrix<T> block(S.rows(), S.cols(), zero);
                for (std::size_t i = 0; i < S.rows(); ++i)
                    for (std::size_t j = 0; j < S.cols(); ++j) block(i, j) = T(ex[k][i] * a[j]);
                blocks.push_back(block);
            }
            Dmarksegs.push_back(blocks);
        }
        // The partition identity, checked where it is still readable as exit vectors.
        for (std::size_t k = 0; k < n; ++k) {
            const Matrix<T>& S = Ssegs[k];
            for (std::size_t i = 0; i < S.rows(); ++i) {
                T rowsum = zero, marked = zero;
                for (std::size_t j = 0; j < S.cols(); ++j) rowsum += S(i, j);
                for (const std::vector<std::vector<T>>& ex : exits) marked += ex[k][i];
                const double slack = num_traits<T>::to_double(T(marked + rowsum));
                if (std::fabs(slack) > 1e-10)
                    throw InputError("MPHt: the exit vectors must partition the absorption rate "
                                     "of S; in segment " + std::to_string(k + 1) + " phase " +
                                     std::to_string(i) + " they miss it by " +
                                     std::to_string(slack));
            }
        }
        Distrib d = mmapt(breakpoints, Ssegs, Dmarksegs, cyclic);
        d.type = ProcessType::MPHT;
        return d;
    }

    /**
     * NHPP(breakpoints, rates, cyclic): a MAPt of ORDER ONE, which is what an
     * inhomogeneous Poisson process is. Building it through the same path is
     * what makes every schedule consumer see one representation.
     */
    static Distrib nhpp(const std::vector<T>& breakpoints, const std::vector<T>& rates,
                        bool cyclic) {
        std::vector<Matrix<T>> D0segs, D1segs;
        for (std::size_t k = 0; k < rates.size(); ++k) {
            Matrix<T> a(1, 1, T(-rates[k])), b(1, 1, rates[k]);
            D0segs.push_back(a);
            D1segs.push_back(b);
        }
        return sched_dist(breakpoints, D0segs, D1segs, cyclic, ProcessType::NHPP);
    }

    /**
     * The Distrib that carries an NNPP law. `D0`/`D1` are the Poisson nominal at the
     * time-average rate mu(S)/S, which is what a time-blind consumer of an NHPP reads
     * too; `params` is the `sn.proc` params row. No schedule is set, so
     * `has_schedule()` stays false and the matrix-schedule consumers never see it.
     */
    static Distrib nnpp_dist(const Nnpp& n) {
        Distrib d;
        d.type = ProcessType::NNPP;
        d.disabled = false;
        d.nnpp = std::make_shared<const Nnpp>(n);
        for (double v : n.params()) d.params.push_back(num_traits<T>::from_double(v));
        const T lam = num_traits<T>::from_double(n.time_average_rate());
        d.D0 = Matrix<T>(1, 1, T(-lam));
        d.D1 = Matrix<T>(1, 1, lam);
        d.mean = num_traits<T>::from_double(n.mean());
        d.scv = num_traits<T>::from_int(1);
        return d;
    }

    /**
     * NNPP.eptmp(alpha, gamma, omega, phi, horizon, dispersion, cyclic, Q):
     * lambda(t) = exp(sum alpha_i t^i + sum gamma_k sin(omega_k t + phi_k)) on [0, horizon].
     */
    static Distrib nnpp_eptmp(const std::vector<double>& alpha, const std::vector<double>& gamma,
                              const std::vector<double>& omega, const std::vector<double>& phi,
                              double horizon, double dispersion = 1.0, bool cyclic = true,
                              int Q = 200) {
        return nnpp_dist(Nnpp::eptmp(alpha, gamma, omega, phi, horizon, dispersion, cyclic, Q));
    }

    /** NNPP.piecewiseLinear(times, rates, dispersion, cyclic, Q): linear interpolation of knots. */
    static Distrib nnpp_piecewise_linear(const std::vector<double>& times,
                                         const std::vector<double>& rates, double dispersion = 1.0,
                                         bool cyclic = true, int Q = 200) {
        return nnpp_dist(Nnpp::piecewise_linear(times, rates, dispersion, cyclic, Q));
    }

    // -----------------------------------------------------------------------
    // The non-Markovian families: parameters only, as MATLAB's getProcess
    // -----------------------------------------------------------------------

    /** Uniform(a, b). */
    static Distrib uniform(const T& a, const T& b) {
        if (!(b > a)) throw InputError("Uniform: the upper bound must exceed the lower bound");
        Distrib d;
        d.type = ProcessType::UNIFORM;
        d.disabled = false;
        d.params.push_back(a);
        d.params.push_back(b);
        d.mean = T((a + b) / num_traits<T>::from_int(2));
        const T w = T(b - a);
        d.scv = T((w * w / num_traits<T>::from_int(12)) / (d.mean * d.mean));
        return d;
    }

    /** Pareto(shape, scale), with the MATLAB parameter order (alpha, k). */
    static Distrib pareto(const T& shape, const T& scale) {
        const T one = num_traits<T>::from_int(1), two = num_traits<T>::from_int(2);
        if (!(shape > two))
            throw InputError("Pareto: the shape must exceed 2 for a finite variance");
        Distrib d;
        d.type = ProcessType::PARETO;
        d.disabled = false;
        d.params.push_back(shape);
        d.params.push_back(scale);
        d.mean = T(shape * scale / (shape - one));
        const T var = T(scale * scale * shape / ((shape - one) * (shape - one)) / (shape - two));
        d.scv = T(var / (d.mean * d.mean));
        return d;
    }

    /**
     * Gamma(shape, scale), Weibull(scale, shape) and Lognormal(mu, sigma).
     *
     * Their moments are values of the gamma function or of exp, so they exist
     * only where the arithmetic has transcendentals. Under exact arithmetic the
     * factory REFUSES rather than storing a rounded rational: a rational that
     * came out of tgamma is not the exact moment of the distribution, and every
     * downstream claim of exactness would be false.
     */
    static Distrib gamma_dist(const T& shape, const T& scale) {
        const T one = num_traits<T>::from_int(1);
        Distrib d;
        d.type = ProcessType::GAMMA;
        d.disabled = false;
        d.params.push_back(shape);
        d.params.push_back(scale);
        d.mean = T(shape * scale);
        d.scv = T(one / shape);
        return d;
    }

    static Distrib weibull(const T& scale, const T& shape) {
        if constexpr (!num_traits<T>::has_transcendental) {
            throw UnsupportedError(ErrorKind{"Arithmetic"},
                "Weibull: its moments are values of the gamma function, which exact arithmetic "
                "has no representation for; use the double or real backend");
        } else {
            const double a = num_traits<T>::to_double(scale);
            const double r = num_traits<T>::to_double(shape);
            if (!(a > 0.0) || !(r > 0.0))
                throw InputError("Weibull: the scale and the shape must be positive");
            const double g1 = std::tgamma(1.0 + 1.0 / r);
            const double g2 = std::tgamma(1.0 + 2.0 / r);
            Distrib d;
            d.type = ProcessType::WEIBULL;
            d.disabled = false;
            d.params.push_back(scale);
            d.params.push_back(shape);
            d.mean = num_traits<T>::from_double(a * g1);
            d.scv = num_traits<T>::from_double((g2 - g1 * g1) / (g1 * g1));
            return d;
        }
    }

    /**
     * `LogLogistic(shape, scale)`, stored in getParam order {alpha = scale,
     * beta = shape}. E[X^k] = alpha^k b/sin(b), b = k pi/beta, for k < beta;
     * the mean is Inf for beta <= 1 and the SCV tan(b)/b - 1 (b = pi/beta) is
     * Inf for beta <= 2.
     */
    static Distrib loglogistic(const T& shape, const T& scale) {
        if constexpr (!num_traits<T>::has_transcendental) {
            throw UnsupportedError(ErrorKind{"Arithmetic"},
                "LogLogistic: its moments are values of sin and tan, which exact arithmetic "
                "has no representation for; use the double or real backend");
        } else {
            const double b = num_traits<T>::to_double(shape);
            const double a = num_traits<T>::to_double(scale);
            if (!(b > 0.0)) throw InputError("LogLogistic: shape parameter must be > 0.0");
            if (!(a > 0.0)) throw InputError("LogLogistic: scale parameter must be > 0.0");
            const double inf = std::numeric_limits<double>::infinity();
            const double pi = 3.14159265358979323846;
            Distrib d;
            d.type = ProcessType::LOGLOGISTIC;
            d.disabled = false;
            d.params.push_back(scale);
            d.params.push_back(shape);
            const double b1 = pi / b;
            d.mean = num_traits<T>::from_double(b <= 1.0 ? inf : a * b1 / std::sin(b1));
            d.scv = num_traits<T>::from_double(b <= 2.0 ? inf : std::tan(b1) / b1 - 1.0);
            return d;
        }
    }

    /**
     * `MassAtOrigin(inner, p0)`: zero with probability p0, else `inner`.
     * Mean (1-p0) E[Y], SCV (1+SCV_Y)/(1-p0) - 1. `params` = {p0}.
     */
    static Distrib mass_at_origin(const Distrib& in, const T& p0) {
        const T one = num_traits<T>::from_int(1);
        if (in.type == ProcessType::DEFECTIVE)
            throw InputError("MassAtOrigin: nest MassAtOrigin inside Defective, not the other way round");
        if (in.disabled || in.type == ProcessType::IMMEDIATE || in.is_prior())
            throw InputError("MassAtOrigin: the first argument must be a continuous distribution");
        const double p0d = num_traits<T>::to_double(p0);
        if (!(p0d >= 0.0) || !(p0d < 1.0)) throw InputError("MassAtOrigin: p0 must lie in [0,1)");
        Distrib d;
        d.type = ProcessType::MASSATORIGIN;
        d.disabled = false;
        d.params.push_back(p0);
        d.inner = std::make_shared<Distrib>(in);
        const T q = T(one - p0);
        d.mean = T(q * in.mean);
        d.scv = T((one + in.scv) / q - one);
        return d;
    }

    /**
     * `Defective(inner, pInf)`: infinite with probability pInf, else `inner`.
     * Mean and SCV are Inf when pInf > 0, so it is a lifetime law only and
     * every solver refuses it. `params` = {pInf}.
     */
    static Distrib defective(const Distrib& in, const T& pInf) {
        if (in.type == ProcessType::DEFECTIVE)
            throw InputError("Defective: nested Defective laws: combine them into one, pInf = 1-(1-p1)(1-p2)");
        if (in.disabled || in.type == ProcessType::IMMEDIATE || in.is_prior())
            throw InputError("Defective: the first argument must be a continuous distribution");
        const double pd = num_traits<T>::to_double(pInf);
        if (!(pd >= 0.0) || !(pd < 1.0)) throw InputError("Defective: pInf must lie in [0,1)");
        Distrib d;
        d.type = ProcessType::DEFECTIVE;
        d.disabled = false;
        d.params.push_back(pInf);
        d.inner = std::make_shared<Distrib>(in);
        if (pd > 0.0) {
            if constexpr (num_traits<T>::has_transcendental) {
                d.mean = num_traits<T>::from_double(std::numeric_limits<double>::infinity());
                d.scv = d.mean;
            } else {
                throw UnsupportedError(ErrorKind{"Arithmetic"},
                    "Defective: its mean is infinite, which exact arithmetic has no representation for");
            }
        } else {
            d.mean = in.mean;
            d.scv = in.scv;
        }
        return d;
    }

    /** `dist.with_mass_at_origin(p0)`: shorthand for `MassAtOrigin(dist, p0)`. */
    Distrib with_mass_at_origin(const T& p0) const { return mass_at_origin(*this, p0); }

    /** `dist.with_defect(pInf)`: shorthand for `Defective(dist, pInf)`. */
    Distrib with_defect(const T& pInf) const { return defective(*this, pInf); }

    static Distrib lognormal(const T& logmean, const T& logsigma) {
        if constexpr (!num_traits<T>::has_transcendental) {
            throw UnsupportedError(ErrorKind{"Arithmetic"},
                "Lognormal: its moments are values of exp, which exact arithmetic has no "
                "representation for; use the double or real backend");
        } else {
            const double mu = num_traits<T>::to_double(logmean);
            const double sg = num_traits<T>::to_double(logsigma);
            if (!(sg > 0.0)) throw InputError("Lognormal: sigma must be positive");
            Distrib d;
            d.type = ProcessType::LOGNORMAL;
            d.disabled = false;
            d.params.push_back(logmean);
            d.params.push_back(logsigma);
            d.mean = num_traits<T>::from_double(std::exp(mu + sg * sg / 2.0));
            d.scv = num_traits<T>::from_double(std::exp(sg * sg) - 1.0);
            return d;
        }
    }

    /**
     * `Normal(mu, sigma)`: the Gaussian, for use as a continuous `Prior`'s
     * parameter density.
     *
     * `scv` is Inf at mu = 0, which is `Normal.m:52-63`'s own answer and not a
     * degradation: the SCV of a zero-mean law is not defined, and the reference
     * says so rather than dividing.
     */
    static Distrib normal(const T& mu, const T& sigma) {
        if (!(num_traits<T>::to_double(sigma) > 0.0))
            throw InputError("Normal: sigma must be positive");
        Distrib d;
        d.type = ProcessType::NORMAL;
        d.disabled = false;
        d.params.push_back(mu);
        d.params.push_back(sigma);
        d.mean = mu;
        const double m = num_traits<T>::to_double(mu), s = num_traits<T>::to_double(sigma);
        d.scv = std::abs(m) < GlobalConstants::FineTol
                    ? num_traits<T>::from_double(std::numeric_limits<double>::infinity())
                    : num_traits<T>::from_double((s * s) / (m * m));
        return d;
    }

    /**
     * Replayer / Trace read FROM A FILE, which keeps the path beside the samples.
     *
     * Every solver in this port replays `trace`; the path is what the EXPORTERS
     * need. JMT is handed a `ReplayerPar` naming a file and has no way to take
     * samples inline, so a Replayer exported without it is a JMT model that
     * reads nothing -- `oqn_trace_driven` was refused outright for exactly that.
     */
    static Distrib replayer_from(const std::vector<T>& samples, const std::string& path) {
        Distrib d = replayer(samples);
        d.trace_file = path;
        return d;
    }

    /** Replayer / Trace: the samples, with their empirical first two moments. */
    static Distrib replayer(const std::vector<T>& samples) {
        if (samples.empty()) throw InputError("Replayer: the trace is empty");
        Distrib d;
        d.type = ProcessType::REPLAYER;
        d.disabled = false;
        d.trace = samples;
        const T n = num_traits<T>::from_int(static_cast<long>(samples.size()));
        T s1 = num_traits<T>::from_int(0), s2 = num_traits<T>::from_int(0);
        for (const T& x : samples) {
            s1 += x;
            s2 += T(x * x);
        }
        d.mean = T(s1 / n);
        d.scv = T((s2 / n - d.mean * d.mean) / (d.mean * d.mean));
        return d;
    }

    // -----------------------------------------------------------------------
    // The discrete families
    //
    // MATLAB's getProcess for each of these returns [mean, scv] and nothing
    // else, so they carry NO (D0,D1): refreshProcessRepresentations replaces
    // them with the Erlang fit convertToMAP, which `dist_to_map` reproduces
    // from the two moments alone. Storing an invented representation here
    // would make sn.proc disagree with the reference for the same model.
    // -----------------------------------------------------------------------

    /** DiscreteUniform(a, b) over the integers a..b inclusive. */
    static Distrib discrete_uniform(const T& a, const T& b) {
        const T two = num_traits<T>::from_int(2), one = num_traits<T>::from_int(1);
        if (!(b >= a)) throw InputError("DiscreteUniform: the upper bound must not be below the lower");
        Distrib d;
        d.type = ProcessType::DUNIFORM;
        d.disabled = false;
        d.params.push_back(a);
        d.params.push_back(b);
        d.mean = T((a + b) / two);
        const T w = T(b - a + one);
        const T var = T((w * w - one) / num_traits<T>::from_int(12));
        d.scv = T(var / (d.mean * d.mean));
        return d;
    }

    /** Bernoulli(p): one trial, mean p and variance p(1-p). */
    static Distrib bernoulli(const T& p) {
        const T one = num_traits<T>::from_int(1);
        Distrib d;
        d.type = ProcessType::BERNOULLI;
        d.disabled = false;
        d.params.push_back(p);
        d.mean = p;
        d.scv = T((one - p) / p);
        return d;
    }

    /** Binomial(n, p). */
    static Distrib binomial(const T& n, const T& p) {
        const T one = num_traits<T>::from_int(1);
        Distrib d;
        d.type = ProcessType::BINOMIAL;
        d.disabled = false;
        d.params.push_back(n);
        d.params.push_back(p);
        d.mean = T(n * p);
        d.scv = T((one - p) / (n * p));
        return d;
    }

    /**
     * Poisson(lambda), whose SCV is 1/lambda -- the count's variance is lambda
     * and its mean is lambda, so this is NOT the exponential's SCV of 1.
     */
    static Distrib poisson(const T& lambda) {
        const T one = num_traits<T>::from_int(1);
        Distrib d;
        d.type = ProcessType::POISSON;
        d.disabled = false;
        d.params.push_back(lambda);
        d.mean = lambda;
        d.scv = T(one / lambda);
        return d;
    }

    /**
     * Geometric(p) on the MATLAB convention: the NUMBER OF TRIALS to the first
     * success, support {1, 2, ...}, so the mean is 1/p and the SCV is 1-p.
     */
    static Distrib geometric(const T& p) {
        const T one = num_traits<T>::from_int(1);
        Distrib d;
        d.type = ProcessType::GEOMETRIC;
        d.disabled = false;
        d.params.push_back(p);
        d.mean = T(one / p);
        d.scv = T(one - p);
        return d;
    }

    /**
     * Zipf(s, n) over the ranks 1..n, with the generalized harmonic moments
     * H(s-1,n)/H(s,n) and H(s-2,n)/H(s,n) MATLAB `Zipf.m` uses.
     *
     * The harmonic sums call pow for a non-integer shape, so the factory is
     * gated on transcendental arithmetic exactly as Weibull and Lognormal are.
     */
    static Distrib zipf(const T& s, std::size_t n) {
        if constexpr (!num_traits<T>::has_transcendental) {
            (void)s;
            (void)n;
            throw UnsupportedError(ErrorKind{"Arithmetic"},
                "Zipf: its moments are generalized harmonic sums of a real exponent, which exact "
                "arithmetic has no representation for; use the double or real backend");
        } else {
            if (n == 0) throw InputError("Zipf: the item count must be positive");
            const double sv = num_traits<T>::to_double(s);
            auto harmonic = [n](double e) {
                double acc = 0.0;
                for (std::size_t k = 1; k <= n; ++k) acc += std::pow(double(k), -e);
                return acc;
            };
            const double h0 = harmonic(sv), h1 = harmonic(sv - 1.0), h2 = harmonic(sv - 2.0);
            Distrib d;
            d.type = ProcessType::ZIPF;
            d.disabled = false;
            d.params.push_back(s);
            d.params.push_back(num_traits<T>::from_int(static_cast<long>(n)));
            const double m1 = h1 / h0;
            d.mean = num_traits<T>::from_double(m1);
            d.scv = num_traits<T>::from_double((h2 / h0 - m1 * m1) / (m1 * m1));
            return d;
        }
    }

    /**
     * DiscreteSampler(p, x): the pmf p over the points x.
     *
     * THE MOMENTS ARE TAKEN OVER x. This port, and MATLAB
     * `DiscreteSampler.getMean` with it, used to weight by the RANKS 1..n
     * instead; the two agree on the default x = 1:n, which is the form the
     * cache popularity vectors are written in, so the rank form survived
     * unnoticed until a fork's jobs-per-link distribution arrived on a shifted
     * support. The JAR and native Python already weighted by x.
     */
    static Distrib discrete_sampler(const std::vector<T>& p, const std::vector<T>& x) {
        if (p.empty()) throw InputError("DiscreteSampler: the probability vector is empty");
        if (!x.empty() && x.size() != p.size())
            throw InputError("DiscreteSampler: p and x must have the same length");
        Distrib d;
        d.type = ProcessType::DISCRETESAMPLER;
        d.disabled = false;
        d.params = p;
        d.trace = x;
        T m1 = num_traits<T>::from_int(0), m2 = num_traits<T>::from_int(0);
        T tot = num_traits<T>::from_int(0);
        for (std::size_t k = 0; k < p.size(); ++k) {
            // an absent x is the default support 1..n
            const T pt = x.empty() ? num_traits<T>::from_int(static_cast<long>(k + 1)) : x[k];
            m1 += T(p[k] * pt);
            m2 += T(p[k] * pt * pt);
            tot += p[k];
        }
        m1 = T(m1 / tot);
        m2 = T(m2 / tot);
        d.mean = m1;
        d.scv = T((m2 - m1 * m1) / (m1 * m1));
        return d;
    }

    /**
     * EmpiricalCDF(x, F): the moments of the MIDPOINT rule over the CDF bins,
     * which is what MATLAB `EmpiricalCDF.getMoments` integrates -- the atom
     * F_1 at x_1, then each bin's midpoint raised to the moment order, weighted
     * by the CDF increment. The rows are the (F, x) pairs in the order they arrive.
     */
    static Distrib empirical_cdf(const std::vector<T>& x, const std::vector<T>& F) {
        if (x.size() != F.size() || x.size() < 2)
            throw InputError("EmpiricalCDF: x and F must be equally long and hold at least two points");
        const T two = num_traits<T>::from_int(2);
        Distrib d;
        d.type = ProcessType::EMPIRICALCDF;
        d.disabled = false;
        d.trace = x;
        d.params = F;
        // the F_1 atom at x_1 (mass the first point already holds), then the bins
        T m1 = T(F[0] * x[0]), m2 = T(F[0] * x[0] * x[0]);
        for (std::size_t i = 0; i + 1 < x.size(); ++i) {
            const T mid = T((x[i + 1] - x[i]) / two + x[i]);
            const T w = T(F[i + 1] - F[i]);
            m1 += T(mid * w);
            m2 += T(mid * mid * w);
        }
        d.mean = m1;
        d.scv = T(m2 / (m1 * m1) - num_traits<T>::from_int(1));
        return d;
    }

    // -----------------------------------------------------------------------
    // The matrix-exponential and discrete-time Markovian families
    // -----------------------------------------------------------------------

    /**
     * ME(alpha, A): the matrix-exponential distribution, whose moments are the
     * phase-type ones -- k! alpha (-A)^-k e -- evaluated by DEFINITION rather
     * than through the stationary vector of A + (-Ae)alpha. MATLAB `ME.getMean`
     * makes the same choice and says why: the stationary solve is a
     * probabilistic object that a non-Markovian A degrades badly (a CME of
     * order 101 lost 2.6e-4 in the SCV that way, against 1e-13 by definition).
     */
    static Distrib me(const std::vector<T>& alpha, const Matrix<T>& A) {
        Distrib d = phase_type(alpha, A, false);
        d.type = ProcessType::ME;
        return d;
    }

    /** RAP(H0, H1): a rational arrival process, whose moments are the MAP ones. */
    static Distrib rap(const Matrix<T>& H0, const Matrix<T>& H1) {
        return map_dist(H0, H1, ProcessType::RAP);
    }

    /**
     * DMAP(D0, D1): a DISCRETE-time MAP, where D0 + D1 is stochastic rather
     * than a generator. Its moments cannot come from `dist_refresh_moments`'s
     * continuous formulas; `map_dist` fills them through `dmap_refresh_moments`.
     */
    static Distrib dmap(const Matrix<T>& D0, const Matrix<T>& D1) {
        return map_dist(D0, D1, ProcessType::DMAP);
    }

    /**
     * MMAP: D0 plus one D1 block per mark. `D1` is their sum, the aggregate
     * arrival matrix every unmarked consumer reads, and the blocks stay in
     * `Dmark` for the ones that distinguish marks.
     */
    static Distrib mmap(const Matrix<T>& D0, const std::vector<Matrix<T>>& D1k) {
        if (D1k.empty()) throw InputError("MMAP: no marked arrival block was given");
        Matrix<T> agg(D0.rows(), D0.cols(), num_traits<T>::from_int(0));
        for (const Matrix<T>& Dk : D1k) {
            if (Dk.rows() != D0.rows() || Dk.cols() != D0.cols())
                throw InputError("MMAP: every marked block must have the order of D0");
            for (std::size_t i = 0; i < agg.rows(); ++i)
                for (std::size_t j = 0; j < agg.cols(); ++j) agg(i, j) += Dk(i, j);
        }
        Distrib d = map_dist(D0, agg, ProcessType::MMAP);
        d.Dmark = D1k;
        return d;
    }

    /**
     * MMPP(Q, lambda): the Markov-modulated Poisson process, i.e. the MAP with
     * D0 = Q - diag(lambda) and D1 = diag(lambda). It IS a MAP and keeps that
     * process type, as MATLAB, the JAR and Python derive MMPP from MAP, so every
     * consumer of a MAP serves it; MMPP2 is its two-phase case.
     */
    static Distrib mmpp(const Matrix<T>& Q, const std::vector<T>& lambda) {
        const std::size_t n = Q.rows();
        if (Q.cols() != n) throw InputError("MMPP: Q must be a square matrix");
        if (lambda.size() != n)
            throw InputError("MMPP: lambda must have length " + std::to_string(n));
        Matrix<T> D0 = Q;
        Matrix<T> D1(n, n, num_traits<T>::from_int(0));
        for (std::size_t i = 0; i < n; ++i) {
            if (num_traits<T>::to_double(lambda[i]) < 0.0)
                throw InputError("MMPP: lambda must be non-negative");
            D0(i, i) -= lambda[i];
            D1(i, i) = lambda[i];
        }
        return map_dist(D0, D1, ProcessType::MAP);
    }

    /**
     * MarkedMMPP(D0, {D1k}): the marked MMPP (M3PP), i.e. the MMAP whose marked
     * blocks are all DIAGONAL, so an arrival never changes the phase. It is an
     * MMAP and is stored as one (ProcessType::MMAP), exactly as MATLAB, the JAR
     * and Python derive MarkedMMPP from MarkedMAP; only the diagonal check is its
     * own, matching their constructors.
     */
    static Distrib marked_mmpp(const Matrix<T>& D0, const std::vector<Matrix<T>>& D1k) {
        for (const Matrix<T>& Dk : D1k)
            for (std::size_t i = 0; i < Dk.rows(); ++i)
                for (std::size_t j = 0; j < Dk.cols(); ++j)
                    if (i != j && num_traits<T>::to_double(Dk(i, j)) != 0.0)
                        throw InputError("MarkedMMPP: non-diagonal elements in the D1k matrices, not a Marked MMPP");
        return mmap(D0, D1k);
    }

    /**
     * MPH(alpha, S, {s_k}): the marked phase-type law, a PH with K labelled exits.
     * It is the RENEWAL special case of an MMAP and is stored LOWERED to that cell,
     * D0 = S and D1k = s_k alpha, keeping the MPH process type so a featset gate can
     * still tell the two apart. Validated as MATLAB's MPH constructor: alpha is a
     * proper (non-defective) law, S a sub-generator, the exit vectors non-negative,
     * not all zero, and partitioning the absorption rate, sum_k s_k = -S e.
     */
    static Distrib mph(const std::vector<T>& alpha, const Matrix<T>& S,
                       const std::vector<std::vector<T>>& exits) {
        const double tol = 1e-10;
        const T zero = num_traits<T>::from_int(0);
        const std::size_t h = alpha.size();
        if (h == 0 || exits.empty())
            throw InputError("MPH: alpha, S and a non-empty list of exit vectors are all required");
        if (S.rows() != h || S.cols() != h)
            throw InputError("MPH: S must be square of order " + std::to_string(h) + " to match alpha");
        double asum = 0.0;
        for (const T& a : alpha) {
            if (num_traits<T>::to_double(a) < 0.0) throw InputError("MPH: alpha must be non-negative");
            asum += num_traits<T>::to_double(a);
        }
        if (std::fabs(asum - 1.0) > tol)
            throw InputError("MPH: alpha must sum to one; it sums to " + std::to_string(asum) +
                             ". A defective entry law would put mass on an instantaneous "
                             "completion that carries no mark.");
        for (std::size_t i = 0; i < h; ++i)
            for (std::size_t j = 0; j < h; ++j) {
                const double v = num_traits<T>::to_double(S(i, j));
                if (i == j && v >= 0.0) throw InputError("MPH: the diagonal of S must be negative");
                if (i != j && v < 0.0)
                    throw InputError("MPH: off-diagonal entries of S must be non-negative");
            }
        std::vector<double> marked(h, 0.0);
        for (std::size_t k = 0; k < exits.size(); ++k) {
            if (exits[k].size() != h)
                throw InputError("MPH: exit vector " + std::to_string(k + 1) + " must have " +
                                 std::to_string(h) + " entries");
            for (std::size_t i = 0; i < h; ++i) {
                const double v = num_traits<T>::to_double(exits[k][i]);
                if (v < 0.0)
                    throw InputError("MPH: exit vector " + std::to_string(k + 1) + " must be non-negative");
                marked[i] += v;
            }
        }
        bool any_exit = false;
        for (std::size_t i = 0; i < h; ++i) {
            double absorb = 0.0;
            for (std::size_t j = 0; j < h; ++j) absorb -= num_traits<T>::to_double(S(i, j));
            if (std::fabs(marked[i] - absorb) > tol)
                throw InputError("MPH: the exit vectors must partition the absorption rate of S. "
                                 "Every way of leaving the transient phases must carry exactly one mark.");
            if (marked[i] != 0.0) any_exit = true;
        }
        if (!any_exit) throw InputError("MPH: every exit vector is zero, so absorption can never occur");
        std::vector<Matrix<T>> blocks;
        for (const std::vector<T>& sk : exits) {
            Matrix<T> block(h, h, zero);
            for (std::size_t i = 0; i < h; ++i)
                for (std::size_t j = 0; j < h; ++j) block(i, j) = T(sk[i] * alpha[j]);
            blocks.push_back(block);
        }
        Distrib d = mmap(S, blocks);
        d.type = ProcessType::MPH;
        return d;
    }

    /**
     * BMAP: the batch-size blocks D0, D1, ..., Dk, where Dj carries an arrival
     * of batch size j. The wire form is the whole list including D0, so the
     * head is split off here.
     */
    static Distrib bmap(const std::vector<Matrix<T>>& D) {
        if (D.size() < 2) throw InputError("BMAP: the block list must carry D0 and at least one batch block");
        const std::vector<Matrix<T>> batches(D.begin() + 1, D.end());
        Distrib d = mmap(D[0], batches);
        d.type = ProcessType::BMAP;
        return d;
    }

    bool is_immediate() const { return type == ProcessType::IMMEDIATE; }

    /** True when the type carries a (D0,D1) pair of its own. */
    bool has_map() const { return D0.rows() > 0; }

    /**
     * Phase rates, MATLAB's getMu: the total outgoing rate of each phase.
     *
     * Empty when the type carries no representation, which is what
     * refreshProcessPhases writes as NaN for a Fork or a Join.
     */
    std::vector<T> mu_vec() const {
        std::vector<T> v;
        if (!has_map()) {
            if (disabled) return v;
            v.push_back(rate());  // one phase at the mean rate, as MATLAB does
            return v;
        }
        for (std::size_t i = 0; i < D0.rows(); ++i) v.push_back(T(-D0(i, i)));
        return v;
    }

    /** Completion probabilities, MATLAB's getPhi: (D1 e) ./ (-diag(D0)). */
    std::vector<T> phi_vec() const {
        std::vector<T> v;
        if (!has_map()) {
            if (disabled) return v;
            v.push_back(num_traits<T>::from_int(1));
            return v;
        }
        const T zero = num_traits<T>::from_int(0);
        for (std::size_t i = 0; i < D1.rows(); ++i) {
            T s = zero;
            for (std::size_t j = 0; j < D1.cols(); ++j) s += D1(i, j);
            const T out = T(-D0(i, i));
            v.push_back(out == zero ? num_traits<T>::from_int(1) : T(s / out));
        }
        return v;
    }

    /** The order of the representation, MATLAB's sn.phases. */
    std::size_t phases() const {
        if (disabled) return 0;
        return has_map() ? D0.rows() : 1;
    }

    /**
     * The k-th raw moment of a phase-type (alpha, A): k! alpha (-A)^-k e.
     *
     * The inverse is never formed: the powers are accumulated by repeated
     * solves of (-A) x = b, which is exact in rational arithmetic and stable
     * in floating point.
     */
    static T ph_moment(const std::vector<T>& alpha, const Matrix<T>& A, unsigned k) {
        const std::size_t n = alpha.size();
        std::vector<T> x(n, num_traits<T>::from_int(1));
        for (unsigned i = 0; i < k; ++i) x = solve_neg(A, x);
        T acc = num_traits<T>::from_int(0);
        for (std::size_t i = 0; i < n; ++i) acc += alpha[i] * x[i];
        T fact = num_traits<T>::from_int(1);
        for (unsigned i = 2; i <= k; ++i) fact *= num_traits<T>::from_int(static_cast<long>(i));
        return T(fact * acc);
    }

    /** The same, for a representation entered in a single phase (1-based). */
    static T ph_moment_from(const Matrix<T>& A, std::size_t start, unsigned k) {
        std::vector<T> alpha(A.rows(), num_traits<T>::from_int(0));
        alpha[start - 1] = num_traits<T>::from_int(1);
        return ph_moment(alpha, A, k);
    }

  private:
    /** Solve (-A) x = b by Gaussian elimination with partial pivoting. */
    static std::vector<T> solve_neg(const Matrix<T>& A, const std::vector<T>& b) {
        const T zero = num_traits<T>::from_int(0);
        const std::size_t n = A.rows();
        if (A.cols() != n || b.size() != n)
            throw InputError("phase-type moment: the subgenerator is not square");
        Matrix<T> M(n, n, zero);
        std::vector<T> x = b;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) M(i, j) = T(-A(i, j));
        for (std::size_t col = 0; col < n; ++col) {
            std::size_t best = col;
            double bv = std::fabs(num_traits<T>::to_double(M(col, col)));
            for (std::size_t r = col + 1; r < n; ++r) {
                const double v = std::fabs(num_traits<T>::to_double(M(r, col)));
                if (v > bv) {
                    bv = v;
                    best = r;
                }
            }
            if (best != col) {
                for (std::size_t j = 0; j < n; ++j) std::swap(M(col, j), M(best, j));
                std::swap(x[col], x[best]);
            }
            if (M(col, col) == zero)
                throw NumericError(ErrorKind{"Singular"}, "phase-type moment: the subgenerator is singular");
            for (std::size_t r = 0; r < n; ++r) {
                if (r == col) continue;
                const T f = T(M(r, col) / M(col, col));
                if (f == zero) continue;
                for (std::size_t j = 0; j < n; ++j) M(r, j) = T(M(r, j) - f * M(col, j));
                x[r] = T(x[r] - f * x[col]);
            }
        }
        for (std::size_t i = 0; i < n; ++i) x[i] = T(x[i] / M(i, i));
        return x;
    }

  public:


    /**
     * The rate MATLAB's refreshRates would store: 1/mean, with the Immediate
     * singleton short-circuited to its declared rate so that the reciprocal of
     * 1e-8 is exactly 1e8 in every arithmetic rather than 1e8 plus rounding.
     */
    T rate() const {
        if (type == ProcessType::IMMEDIATE) return num_traits<T>::from_double(GlobalConstants::Immediate);
        const T zero = num_traits<T>::from_int(0);
        if (mean <= zero) return num_traits<T>::from_double(GlobalConstants::Immediate);
        return T(num_traits<T>::from_int(1) / mean);
    }
};

/**
 * What a `Prior` carries, in either of its two forms.
 *
 * DISCRETE: an explicit set of alternative distributions and their prior
 * weights, which must sum to one. This is the form the model.json wire carries
 * (`{"type":"Prior","distributions":[...],"probabilities":[...]}`), because a
 * factory cannot cross JSON.
 *
 * CONTINUOUS: a density over a scalar parameter theta plus a map theta ->
 * Distribution, the form the epistemic propagation of Trivedi and Bobbio
 * (2017), Sec. 3.4 needs. It is reduced to the discrete form by
 * `prior_discretize` (lang/prior.h) before anything downstream sees it, so both
 * forms are consumed identically. It can only be BUILT programmatically.
 *
 * IT IS NOT A MIXTURE. Each alternative is a separate model realization whose
 * weight is a prior probability over models, not a branching probability inside
 * one model. The mixture moments are still computed (see `Distrib::prior`)
 * because MATLAB's `Prior.getMean`/`getSCV` do, but they are a summary of the
 * epistemic uncertainty and not the law any station serves.
 */
template <class T>
struct PriorSpec {
    /** True for the parameter-density form, false for the alternative-set form. */
    bool continuous = false;
    /** The alternatives and their weights; the discrete form only. */
    std::vector<Distrib<T>> alternatives;
    std::vector<T> probabilities;
    /** The law of the scalar parameter; the continuous form only. */
    Distrib<T> param_dist;
    /**
     * theta -> Distribution; the continuous form only.
     *
     * A `std::function` and not a serializable description, exactly as MATLAB's
     * `distFactory` is a function handle: the map is arbitrary code (a rate
     * becomes an Exp, a scale becomes an Erlang of fixed order), and no wire
     * format in this codebase encodes it. That is why the JSON reader builds
     * the discrete form only.
     */
    std::function<Distrib<T>(const T&)> factory;
};

/**
 * The first two moments of a DISCRETE-time MAP, from its own law.
 *
 * With alpha the arrival-epoch stationary vector -- `dmap_pie`, the stationary
 * vector of (I - D0)^-1 D1 -- the interarrival count has
 * P(N = k) = alpha D0^(k-1) D1 e, so
 *
 *   E[N]      = alpha (I - D0)^-1 e            (MATLAB `DMAP.getMean`)
 *   E[N(N-1)] = 2 alpha D0 (I - D0)^-2 e
 *
 * THE SCV IS NOT MATLAB'S INHERITED ONE. `DMAP` declares no getSCV, so it falls
 * through to `Markovian.getSCV` = map_scv({D0,D1}), a CONTINUOUS-time formula
 * that reads D0 + D1 as a generator; for a DMAP that matrix is stochastic, so
 * the stationary solve behind it is singular and the number it returns is not
 * the SCV of anything. Reproducing it would propagate an undefined value into
 * every AMVA path, so the discrete second moment is computed here and the
 * reference defect is recorded in BUGS.md.
 */
template <class T>
void dmap_refresh_moments(Distrib<T>& d) {
    const std::size_t n = d.D0.rows();
    const T one = num_traits<T>::from_int(1), two = num_traits<T>::from_int(2);
    Matrix<T> ImD0(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) ImD0(i, j) = T((i == j ? one : T(0)) - d.D0(i, j));
    // alpha: the stationary vector of P = (I - D0)^-1 D1, formed column by
    // column through one factorization rather than by inverting ImD0.
    Matrix<T> LU = ImD0;
    const std::vector<std::size_t> piv = lu_factor(LU);
    Matrix<T> P(n, n);
    for (std::size_t j = 0; j < n; ++j) {
        std::vector<T> col(n);
        for (std::size_t i = 0; i < n; ++i) col[i] = d.D1(i, j);
        lu_solve(LU, piv, col);
        for (std::size_t i = 0; i < n; ++i) P(i, j) = col[i];
    }
    const std::vector<T> alpha = mc::dtmc_solve(P);
    std::vector<T> y(n, one);
    lu_solve(LU, piv, y);  // (I - D0)^-1 e
    std::vector<T> z = y;
    lu_solve(LU, piv, z);  // (I - D0)^-2 e
    T m1 = num_traits<T>::from_int(0), fac2 = num_traits<T>::from_int(0);
    for (std::size_t i = 0; i < n; ++i) {
        m1 += T(alpha[i] * y[i]);
        T dz = num_traits<T>::from_int(0);
        for (std::size_t j = 0; j < n; ++j) dz += T(d.D0(i, j) * z[j]);
        fac2 += T(alpha[i] * dz);
    }
    fac2 = T(two * fac2);
    const T m2 = T(fac2 + m1);
    d.mean = m1;
    d.scv = T((m2 - m1 * m1) / (m1 * m1));
}

}  // namespace lang
}  // namespace line

#endif  // LINE_LANG_LANG_TYPES_H
