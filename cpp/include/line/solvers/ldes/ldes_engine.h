/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_LDES_LDES_ENGINE_H
#define LINE_SOLVERS_LDES_LDES_ENGINE_H

/**
 * @file
 * @ingroup line_solvers
 * The NATIVE LDES discrete-event engine.
 *
 * WHAT THIS IS. `solvers/wrappers/ldes/solver_ldes.h` is a CLIENT: it writes a
 * model.json, runs the Java engine as a subprocess and parses the result back.
 * This header is the engine itself, in process, and is the C++ twin of
 * `jline/solvers/ldes/handlers/Solver_ssj.java`. Do not confuse the two
 * directories -- `wrappers/ldes/` shells out, `ldes/` simulates.
 *
 * WHAT IT COVERS TODAY. Networks over Source, Queue, Delay, Router,
 * ClassSwitch, Logger and Sink; every renewal, Markovian and trace-driven
 * service law the language carries (see `ldes_sampler.h`); the buffered
 * disciplines FCFS, LCFS, SIRO, HOL, the LCFS priority variants, SJF, LJF,
 * SEPT, LEPT, EDD, EDF, INF; the preemptive disciplines FCFSPR/PI,
 * LCFSPR/PI, their PRIO variants, SRPT, SRPTPRIO, PSJF, FB, LRPT, SETF and
 * FSP, in both resume and restart; the sharing disciplines PS, DPS, GPS,
 * their priority variants and LPS; multi-server stations; class priorities;
 * finite station and per-class capacity with DROP; balking (all three
 * strategies, one job-count table, as the Java engine) and reneging;
 * load dependence (`sn.lldscaling`) and class dependence (`sn.cdscaling`);
 * open and closed classes; class switching; G-network NEGATIVE and CATASTROPHE
 * signals, with their batch-size law and removal policy; and confidence
 * intervals by overlapping or non-overlapping batch means.
 *
 * WHAT IT REFUSES, by name, in `ldes_engine_reject` (re-checked against the
 * code and against `ldes.jar` on 2026-12-05): the EXT discipline at a served
 * station (the Java model layer refuses it too, `Queue.<init>`); a synchronous
 * call made at a PS-family or INF station, which has no server slot to hold
 * across the call (the Java engine refuses the same models, `Solver_ssj`
 * "no server slot to hold across it"); a retrial rule without a declared
 * retrial process (DROP, BAS, BBS, RSRD and WAITQ are all simulated, RSRD as a
 * re-service at the upstream slot server, as the Java engine's
 * `departureActions` does); a continuously shared server,
 * an NHPP, MAPt, PHt or NNPP, or a breakdown under SLOTTED mode, none of which
 * lands on the slot lattice (the reference's `assertSlottedModelIsSupported`
 * refuses the same set); an NNPP anywhere but at a Source (it is an arrival
 * process only); heterogeneous server pools under a sharing discipline or PAS;
 * a non-NORMAL depository departure discipline; a user-defined cache access
 * matrix; and the node kind Region, which no reader or builder ever places in
 * `sn.nodes` (a finite capacity region travels as `sn.regions` and IS simulated,
 * see `ldes_region.h`). REPLY signals are simulated wherever the caller holds
 * a server slot (`pending_reply`). POLLING, PAS, FSP, SETF, EDD, EDF and RR
 * (round robin, a quantum clock per busy slot) ARE simulated, as are caches, Petri nets, fork-join, finite capacity regions,
 * retrial orbits, setup/delay-off, MAPt/PHt, slotted time, transient runs, busy
 * periods and replications. SERVER BREAKDOWNS are simulated as of 2026-08-15:
 * `NetworkStruct::breakdownparam` carries the two clocks and the degraded
 * `downServiceRates`, and the engine runs the outage as a state-dependent rate
 * change -- a zero multiplier stalls the job in service with its residual
 * intact, a positive one is the degraded server -- so a job is interrupted and
 * never evicted. They are refused under SLOTTED mode, where the failure and
 * repair epochs would have to land on the lattice too. Each refusal is a
 * definite feature with a definite semantics, and serving one as though it were
 * something else produces a run that finishes and reports numbers no downstream
 * test can distinguish from correct ones.
 *
 * WHAT IS TRANSCRIBED FROM THE JAVA ENGINE, because these choices decide the
 * numbers and not just the speed:
 *
 *  - THE BUDGET IS SERVICE COMPLETIONS, not simulated time and not arrivals.
 *  - WARMUP IS MSER-5 over EVENT-SPACED observations, interval
 *    `maxEvents / 1000` completions, truncation chosen on the AGGREGATE queue
 *    length with a per-series fallback (the closed-network case, whose
 *    constant total carries no transient signal).
 *  - THE ESTIMATORS ARE TIME-WEIGHTED AND TRUNCATION-DIFFERENCED: QLen and
 *    Util are (integral at the end - integral at the truncation) / elapsed,
 *    never an unweighted mean of the per-interval averages, which overweights
 *    congested epochs because they contain more events per unit time.
 *  - RESPONSE TIME IS THE FULL TALLY. `getAvgResponseTime` averages every
 *    observation including the warmup ones, so Little's law holds only up to
 *    the warmup mass. That is the reference's behaviour, mirrored rather than
 *    corrected, or the two engines would disagree on a short run.
 *  - THE SOURCE ROW OF TN IS THE NOMINAL ARRIVAL RATE, not a measured one.
 *
 * RANDOMNESS, AND HOW FAR IT NOW AGREES WITH THE JAVA ENGINE. The generators
 * are no longer Mersenne Twisters: `ldes_sampler.h` draws every renewal family
 * from `rng::Mrg32k3a`, a bit-exact reproduction of SSJ's MRG32k3a, through the
 * inverse-CDF quantiles of `ldes_ssj_variates.h`, and every Markovian family
 * from `rng::JavaRandom` through the transcribed `Map_sample.MapSampler` walk,
 * because the reference sends those two families to those two generators (the
 * ME and RAP samplers included, since 2026-12-05). Stream OWNERSHIP is aligned
 * too: one stream per (node, class) at the reference's own offsets, its six MRG
 * seeds hashed from (seed, offset) by the splitmix64 both engines share
 * (`rng::SeedHash`, Java `LdesStreamSeeds`), so on a model whose routing takes
 * no extra draws a fixed seed reproduces the Java sample path and a
 * cross-engine test may compare element by element. The seed bands are kept separate
 * per role (arrivals, services, routing) for the reason the Java engine
 * separates them: one shared stream makes the routing draw the very uniform
 * that generated the interarrival time, which correlates a probabilistic split
 * with the gap length and biases the destinations in opposite directions.
 */

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <deque>
#include <exception>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include "line/api/mam/mmap_lambda.h"
#include "line/lang/qn/network_struct.h"
#include "line/lang/qn/state.h"
#include "line/solvers/ldes/ldes_busyperiod.h"
#include "line/solvers/ldes/ldes_cache.h"
#include "line/solvers/ldes/ldes_region.h"
#include "line/solvers/ldes/ldes_samplepath.h"
#include "line/solvers/ldes/ldes_spn.h"
#include "line/solvers/ldes/ldes_sampler.h"
#include "line/solvers/ldes/ldes_station.h"
#include "line/solvers/ldes/ldes_stats.h"
#include "line/solvers/fj_metrics.h"
#include "line/solvers/wrappers/ldes/ldes_options.h"
#include "line/util/error.h"
#include "line/util/line_timeout.h"
#include "line/util/matrix.h"

namespace line {
namespace ldes {
namespace engine {

/**
 * Station roles this engine simulates.
 *
 * A Fork and a Join appear in `sn.stations` because the refresh registers
 * them, but they SERVE NOTHING: they are handled by the routing layer, which
 * replicates at one and synchronizes at the other. Giving them a role of their
 * own keeps them out of the service-station setup, which would otherwise
 * demand a service law they do not have.
 */
enum class Role { Source, Queue, Delay, Synchronization };

/**
 * Event tags, ordered so that a service completion precedes an arrival
 * scheduled for the same instant.
 *
 * The order matters on any model whose rates produce exact ties (a Det
 * service, a closed class placed at t=0), and it is the completions-then-
 * arrivals phase order of the Java engine's `slotPhase`. Ties inside one tag
 * break on the insertion sequence, so the event list is a total order and the
 * path is reproducible from the seed.
 */
enum EventKind {
    EV_DEPARTURE = 0,
    EV_FIRING = 6,
    EV_SWITCHOVER = 1,
    EV_SETUP = 2,
    EV_RETRIAL = 3,
    EV_RENEGE = 4,
    EV_ARRIVAL = 5,
    EV_BREAKDOWN = 7,
    /**
     * A service completion in the EMBEDDED QUEUE of a queueing place: the token
     * leaves the place's servers for its depository, where the output arcs can
     * finally see it. `station` is the place SLOT and `cls` the token colour.
     *
     * It sorts AFTER a firing at the same instant, which matters only for the
     * degenerate Immediate service law: a token whose service ends exactly when
     * a transition fires reaches the depository after that firing read it, which
     * is the reference's own order (`placeDepartureActions` re-checks enabling
     * once it has deposited, so the firing simply happens next).
     */
    EV_PLACE_SVC = 8,
    /** A job abandons the retrial orbit (`sn.orbitImpatience`); `tag` is its id. */
    EV_ORBIT_ABANDON = 9,
    /**
     * Round robin: the quantum of the job in `slot` expires; `tag` is the slot's
     * `rr_qtag` when it was armed. It sorts after a departure at the same
     * instant, so a service that ends exactly when its quantum does completes,
     * as `Solver_ssj` arms the expiry only for a quantum strictly shorter.
     */
    EV_QUANTUM = 10,
    /** A polling visit timer expires; `station` is the station and `tag` the timer id. */
    EV_POLL_TIMER = 11
};

/**
 * The power state of one server of a setup/delay-off station, the reference's
 * `Solver_ssj.ServerState`. An EV_SETUP event ends whichever timer the slot is
 * running (SETUP -> ACTIVE, DELAYOFF -> OFF) and is discarded when its tag no
 * longer matches the slot's `power_tag`, which is how a cancelled delay-off is
 * neutralised.
 */
enum PowerState { PW_ACTIVE = 0, PW_OFF = 1, PW_SETUP = 2, PW_DELAYOFF = 3 };

/** One scheduled event. */
struct Event {
    double t = 0.0;
    int kind = EV_ARRIVAL;
    std::size_t station = 0;
    std::size_t cls = 0;
    std::size_t slot = 0;   ///< server slot at a buffered station
    /**
     * Identifies the job the event was scheduled for.
     *
     * A preempted or resharing job leaves a departure event behind that the
     * event list gives no way to cancel, so every completion carries the tag
     * its job held when it was scheduled and is DISCARDED if the two no longer
     * agree. Without it a preempted job would depart twice: once on its stale
     * event and once on the one its resumption schedules.
     */
    std::uint64_t tag = 0;
    Job job;                ///< Delay and PS carry the job in the event
    std::uint64_t seq = 0;
};

/** Later-is-greater, so the priority queue pops the earliest event. */
struct EventLater {
    bool operator()(const Event& a, const Event& b) const {
        if (a.t != b.t) return a.t > b.t;
        if (a.kind != b.kind) return a.kind > b.kind;
        return a.seq > b.seq;
    }
};

/** One routing alternative out of a (node, class) pair. */
struct RouteEntry {
    std::size_t node = 0;     ///< 1-based destination NODE
    std::size_t station = 0;  ///< its station index, or M when it is not one
    std::size_t cls = 0;
    bool sink = false;
    double cum = 0.0;
};

/**
 * One destination NODE of a (node, class) pair, with the class it switches to.
 *
 * THE STRATEGY CHOOSES THE NODE AND THE SWITCH ROW CHOOSES THE CLASS, in that
 * order, which is `selectDestinationWithClassSwitch` and the reason the two are
 * separated at all. A strategy applied to (node, class) PAIRS would resample
 * the class as well -- uniformly under RAND, in turn under RROBIN -- and
 * destroy the class-switch probabilities the pair was carrying.
 *
 * The list is built in ASCENDING NODE INDEX because a round-robin pointer walks
 * it in order: any other order is a different, and equally arbitrary, cycle.
 */
struct RouteDest {
    std::size_t node = 0;     ///< 1-based destination NODE
    std::size_t station = 0;  ///< its station index, or M when it is not one
    bool sink = false;
    double mass = 0.0;        ///< total probability into this node, over classes
    std::vector<std::pair<std::size_t, double>> cls;  ///< (class, probability)
};

/**
 * A double as Java's `Double.toString` spells it, which is how the reference's
 * Logger writes its time columns: the shortest digit string that reads back to
 * the same value, plain between 1e-3 and 1e7 and `d.dddE<n>` outside, always
 * with one digit after the point (`1.0`, `2.5E-4`).
 */
inline std::string java_double_str(double v) {
    if (std::isnan(v)) return "NaN";
    if (std::isinf(v)) return v > 0 ? "Infinity" : "-Infinity";
    if (v == 0.0) return std::signbit(v) ? "-0.0" : "0.0";
    char buf[40];
    int p = 1;
    for (; p < 17; ++p) {
        std::snprintf(buf, sizeof buf, "%.*e", p - 1, v);
        if (std::strtod(buf, nullptr) == v) break;
    }
    std::snprintf(buf, sizeof buf, "%.*e", p - 1, v);
    const std::string e(buf);
    const bool neg = e[0] == '-';
    const std::size_t epos = e.find('e');
    std::string digits;
    for (std::size_t i = neg ? 1 : 0; i < epos; ++i)
        if (e[i] != '.') digits += e[i];
    const int ex = std::atoi(e.c_str() + epos + 1);
    while (digits.size() > 1 && digits[digits.size() - 1] == '0') digits.erase(digits.size() - 1);
    std::string out = neg ? "-" : "";
    const double a = std::fabs(v);
    if (a >= 1e-3 && a < 1e7) {
        if (ex >= 0) {
            const std::size_t ip = static_cast<std::size_t>(ex) + 1;
            std::string ipart = digits.substr(0, std::min(ip, digits.size()));
            while (ipart.size() < ip) ipart += '0';
            const std::string fpart = digits.size() > ip ? digits.substr(ip) : "0";
            out += ipart + "." + fpart;
        } else {
            out += "0." + std::string(static_cast<std::size_t>(-ex - 1), '0') + digits;
        }
    } else {
        out += digits.substr(0, 1) + "." + (digits.size() > 1 ? digits.substr(1) : "0") + "E" +
               std::to_string(ex);
    }
    return out;
}

/**
 * Refuse, by name, every model outside this engine's scope.
 *
 * The refusal is the point. A PS station served FCFS, a preemptive-resume
 * station served non-preemptively, or a blocking model run without blocking
 * all finish and report plausible numbers; nothing downstream can tell them
 * from correct ones, so the check has to happen here, before the run.
 */
template <class T>
void ldes_engine_reject(const qn::NetworkStruct<T>& sn, const LdesOptions& o) {
    using lang::NodeType;
    using lang::SchedStrategy;

    // A USER-DEFINED ACCESS-COST MATRIX (Cache.setAccessProb / setAccessGraph) is not read by this engine, which
    // always promotes one list per hit and inserts misses into the first list -- the default matrix. Anything else
    // would be simulated as the default, so it is refused and the subprocess client falls back to the JAR engine,
    // which samples the target list from the matrix as MATLAB afterEventCache does.
    for (const auto& kv : sn.nodeparam) {
        const qn::CacheParam<T>& cp = kv.second;
        if (cp.accost.empty()) continue;
        for (const auto& row : cp.accost)
            for (const Matrix<T>& A : row) {
                const std::size_t H = A.rows();
                if (H == 0) continue;
                for (std::size_t r = 0; r < H; ++r)
                    for (std::size_t c = 0; c < A.cols(); ++c) {
                        const std::size_t want = (r == 0) ? 1 : std::min(r + 1, H - 1);
                        const double v = num_traits<T>::to_double(A(r, c));
                        const double expect = (c == want) ? 1.0 : 0.0;
                        // rows only matter up to normalization: compare the support, not the scale
                        if ((v > 0.0) != (expect > 0.0))
                            throw UnsupportedError(ErrorKind{"CacheAccessProb"},
                                "SolverLDES (native engine): a user-defined cache access-cost matrix "
                                "(setAccessProb/setAccessGraph) is not read by this engine; use the subprocess client");
                    }
            }
    }

    for (const auto& nd : sn.nodes) {
        switch (nd.nodetype) {
            case NodeType::Source:
            case NodeType::Sink:
            case NodeType::Queue:
            case NodeType::Delay:
            case NodeType::Router:
            case NodeType::ClassSwitch:
            case NodeType::Logger:
            case NodeType::Fork:
            case NodeType::Join:
            case NodeType::Cache:
            case NodeType::Place:
            case NodeType::Transition:
                break;
            default:
                // Only NodeType::Region reaches here, and nothing builds one: a
                // finite capacity region is carried by `sn.regions`, not as a
                // node, and is simulated (ldes_region.h). A Region node would be
                // a model this engine cannot interpret, so it is refused by name.
                throw UnsupportedError(ErrorKind{"NodeType"},
                    std::string("SolverLDES (native engine): node kind ") +
                    lang::node_type_to_text(nd.nodetype) +
                    " is not a simulated node; a finite capacity region is declared on the "
                    "model, not as a node");
        }
    }
    // HETEROGENEOUS SERVER POOLS are simulated here as of 2026-09-04: each job
    // occupies one server of one compatible pool and is served at that pool's
    // own law, which is what makes a pooled model a different system from the
    // multiserver it would otherwise look like. What is NOT ported is the pools
    // under a SHARING discipline, where the reference has no per-pool treatment
    // either -- `calculatePSRates` never consults the server types, so the JAR
    // silently flattens them. Rather than reproduce that, the sharing case is
    // refused by name; the max-min fair allocation it would need is the layered
    // engine's `SnCompatShare`, and neither engine carries it for a flat model.
    //
    // A FIFO depository is still understood by no engine at all.
    for (std::size_t si = 0; si < sn.stations.size(); ++si) {
        const auto& st = sn.stations[si];
        if (!st.server_types.empty()) {
            const SchedStrategy sc = st.sched;
            const bool sharing = (sc == SchedStrategy::PS || sc == SchedStrategy::DPS ||
                                  sc == SchedStrategy::GPS || sc == SchedStrategy::LPS ||
                                  sc == SchedStrategy::PSPRIO || sc == SchedStrategy::DPSPRIO ||
                                  sc == SchedStrategy::GPSPRIO);
            if (sharing)
                throw UnsupportedError(ErrorKind{"HeteroServers"},
                    std::string("SolverLDES (native engine): station '") + st.name +
                    "' declares heterogeneous server pools under a sharing discipline, which "
                    "no engine allocates per pool; use a queueing discipline");
            // POLLING with pools is simulated as of 2026-11-14: the server still
            // serves one job at a time, on the slot of the pool the station's
            // policy picks and at that pool's law (Java `pollingStartService`).
            if (sc == SchedStrategy::PAS)
                throw UnsupportedError(ErrorKind{"HeteroServers"},
                    std::string("SolverLDES (native engine): station '") + st.name +
                    "' declares heterogeneous server pools under " +
                    std::string(lang::sched_to_text(sc)) +
                    ", whose controller picks the server itself and has no pool to pick from");
        }
        for (lang::DepartureDiscipline d : st.departure_discipline)
            if (d != lang::DepartureDiscipline::NORMAL)
                throw UnsupportedError(ErrorKind{"DepartureDiscipline"},
                    std::string("SolverLDES (native engine): station '") + st.name +
                    "' sets a non-NORMAL depository departure discipline, which no "
                    "engine implements");
        // A TIME-INHOMOGENEOUS MATRIX-SCHEDULE SERVICE (PHt or MAPt) is sampled
        // by walking a phase process forward from the SERVICE START instant,
        // which is exact only while service is then delivered continuously at
        // unit rate. Sharing hands the job a varying fraction of the server,
        // preemption interrupts the walk, a load- or class-dependent rate
        // rescales it, and a pool serves it under a law of its own; none of
        // those is recoverable from a start instant alone, and unlike an NHPP
        // rate there is no operational-time transform to fall back on, because
        // tau = int mu du presumes a SCALAR rate while these vary their matrix
        // entries independently. Refusing mirrors the reference engine's
        // `assertMatrixScheduleServiceSupported`; the alternative is a silently
        // wrong sample path.
        for (std::size_t r = 0; r < sn.service[si].size(); ++r) {
            const lang::ProcessType pt = sn.service[si][r].type;
            if (pt != lang::ProcessType::PHT && pt != lang::ProcessType::MAPT) continue;
            const SchedStrategy sc = st.sched;
            const std::string family = (pt == lang::ProcessType::MAPT) ? "MAPt" : "PHt";
            const std::string where = std::string(" service is not supported at station '") +
                                      st.name + "' for class '" + sn.classes[r].name + "'";
            if (is_ps_family(sc) || is_preemptive(sc))
                throw UnsupportedError(ErrorKind{"MAPt"}, "SolverLDES (native engine): " + family + where +
                                       " under " + std::string(lang::sched_to_text(sc)) +
                                       ". A time-inhomogeneous matrix schedule is walked from"
                                       " the service start instant, which is exact only while"
                                       " service runs continuously at unit rate; use INF or a"
                                       " non-preemptive FCFS/LCFS-family discipline");
            if (!st.lldscaling.empty())
                throw UnsupportedError(ErrorKind{"LoadDependence"}, "SolverLDES (native engine): " + family + where +
                                       " with load dependence: the rate rescaling cannot be"
                                       " applied to a phase walk taken from the service start"
                                       " instant");
            if (sn.gdscaling)
                throw UnsupportedError(ErrorKind{"GlobalDependence"}, "SolverLDES (native engine): " + family + where +
                                       " with a global dependence: phi(n) rescales the rate at"
                                       " every population change anywhere in the network, which"
                                       " a phase walk taken from the service start instant"
                                       " cannot be asked for");
            if (!st.server_types.empty())
                throw UnsupportedError(ErrorKind{"HeteroServers"}, "SolverLDES (native engine): " + family + where +
                                       " with heterogeneous server types: the pool draws its"
                                       " own duration, which the walk cannot be asked for");
        }
    }
    for (std::size_t i = 0; i < sn.nstations; ++i) {
        const auto& st = sn.stations[i];
        if (st.nodetype == NodeType::Source) continue;
        switch (st.sched) {
            case SchedStrategy::INF:
            case SchedStrategy::FCFS:
            case SchedStrategy::LCFS:
            case SchedStrategy::SIRO:
            case SchedStrategy::HOL:
            case SchedStrategy::LCFSPRIO:
            case SchedStrategy::SJF:
            case SchedStrategy::LJF:
            case SchedStrategy::SEPT:
            case SchedStrategy::LEPT:
            case SchedStrategy::PS:
            case SchedStrategy::DPS:
            case SchedStrategy::GPS:
            case SchedStrategy::PSPRIO:
            case SchedStrategy::DPSPRIO:
            case SchedStrategy::GPSPRIO:
            case SchedStrategy::LPS:
            case SchedStrategy::LCFSPR:
            case SchedStrategy::LCFSPI:
            case SchedStrategy::LCFSPRPRIO:
            case SchedStrategy::LCFSPIPRIO:
            case SchedStrategy::FCFSPR:
            case SchedStrategy::FCFSPI:
            case SchedStrategy::FCFSPRPRIO:
            case SchedStrategy::FCFSPIPRIO:
            case SchedStrategy::SRPT:
            case SchedStrategy::SRPTPRIO:
            case SchedStrategy::PSJF:
            case SchedStrategy::FB:
            case SchedStrategy::LRPT:
            case SchedStrategy::SETF:
            case SchedStrategy::FSP:
            case SchedStrategy::EDD:
            case SchedStrategy::EDF:
            case SchedStrategy::POLLING:
            case SchedStrategy::PAS:
            case SchedStrategy::OI:
                break;
            case SchedStrategy::RR:
                // Round robin with a finite quantum (Haverkort 1998, Sect. 6.4),
                // simulated as `Solver_ssj` does (RRQuantumExpiry): a quantum
                // clock per busy slot, EV_QUANTUM. Any law the sampler can draw
                // is accepted, a Det quantum included.
                for (std::size_t r = 0; r < sn.nclasses; ++r)
                    if (r >= st.quantum.size() || st.quantum[r].disabled)
                        throw InputError(ErrorKind{"Model"},
                            "LDES: round-robin station '" + st.name + "' has no quantum for class '" +
                            sn.classes[r].name + "'.");
                break;
            default:
                // EXT IS NOT A SERVICE DISCIPLINE AND IS REFUSED ON PURPOSE.
                // `Source.m` and `Sink.m` set it as their own marker, so it
                // never reaches a served station by any supported route; a
                // Queue explicitly built with it is refused by the reference
                // too, at its model layer -- `Queue.<init>` throws "Routing
                // Strategy is not supported in JLINE" before the Java engine
                // sees the model. Serving it as INF, which is how `npfqn_sqd`
                // and `sn_has_product_form` group it, would be a guess at a
                // semantics neither reference implements.
                throw UnsupportedError(ErrorKind{"SchedStrategy_EXT"},
                    "SolverLDES (native engine): station '" + st.name +
                    "' uses a scheduling this engine does not simulate (EXT is the "
                    "Source and Sink marker, not a queueing discipline)");
        }
    }
    // BAS, BBS and RSRD are simulated (RSRD re-serves the refused job where it
    // stands, see the completion arm), and so is RETRIAL on a class that declares a
    // retrial process (the capacity then bounds service plus orbit, setOrbit's
    // finite orbit). Only a rule on a CAPPED station can ever fire,
    // and the refresh gives every station a default rule including the Source,
    // so an uncapped station is not consulted -- rejecting on the default would
    // refuse every model.
    for (std::size_t i = 0; i < sn.nstations; ++i) {
        if (sn.stations[i].nodetype == NodeType::Source) continue;
        if (!std::isfinite(sn.stations[i].cap)) continue;
        const auto rpit = sn.retrialparam.find(i + 1);
        for (std::size_t r = 0; r < sn.nclasses; ++r) {
            if (i >= sn.droprule.size() || r >= sn.droprule[i].size()) continue;
            const lang::DropStrategy d = sn.droprule[i][r];
            const bool simulated_retrial =
                (d == lang::DropStrategy::RETRIAL || d == lang::DropStrategy::RETRIAL_WITH_LIMIT) &&
                rpit != sn.retrialparam.end() && r < rpit->second.retrial_proc.size() &&
                !rpit->second.retrial_proc[r].disabled;
            if (simulated_retrial) continue;
            if (d != lang::DropStrategy::DROP && d != lang::DropStrategy::BAS &&
                d != lang::DropStrategy::BBS && d != lang::DropStrategy::RSRD &&
                d != lang::DropStrategy::WAITQ)
                throw UnsupportedError(ErrorKind{"FiniteCapacity"},
                    "SolverLDES (native engine): station '" + sn.stations[i].name +
                    "' declares a blocking rule that is not DROP, BAS, BBS or RSRD");
        }
    }
    // AN ARRIVAL BATCH IS DRAWN AND RELEASED (see the EV_ARRIVAL arm). It used to be
    // stored and ignored -- `Station::arrival_batch` crossed the wire and BatchArrival
    // was declared, but every epoch released one job, so an M[3]/M/2 queue came back
    // as the M/M/2 queue at a third of the task rate -- and was then refused by name
    // rather than answered wrongly. Both are now gone.
    //
    // `Source.setArrivalBatch` and a process that carries its OWN batch sizes are
    // MUTUALLY EXCLUSIVE: a BMAP or a BMMAPt already says how many jobs an epoch
    // releases, so a second law bolted on top would multiply the two.
    for (std::size_t i = 0; i < sn.nstations; ++i) {
        const auto& stb = sn.stations[i];
        for (std::size_t r = 0; r < stb.arrival_batch.size(); ++r) {
            if (stb.arrival_batch[r].disabled) continue;
            if (r < sn.service[i].size() && lang::process_is_batch(sn.service[i][r].type))
                throw InputError(
                    "SolverLDES (native engine): station '" + stb.name + "' class '" +
                    sn.classes[r].name + "' declares BOTH an arrival batch and a " +
                    lang::process_to_text(sn.service[i][r].type) +
                    " arrival process, which carries its own batch sizes; the two are "
                    "mutually exclusive");
        }
    }
    // A BULK SERVER (BMSP) is refused with immediate feedback and with a blocking
    // (BAS, BBS or RSRD) destination, the two model-level features its per-firing
    // release cannot honour.
    // Feedback would have to hand a completed job back into a server the firing clock
    // owns rather than a slot, and blocking has no answer to "which of the b jobs
    // just released is the one that blocks". The per-station guards -- single server,
    // single class, FCFS, no preemption/polling/PAS/setup/load dependence/pools --
    // are applied where the stations are built.
    for (std::size_t i = 0; i < sn.nstations; ++i) {
        if (sn.stations[i].nodetype == NodeType::Source) continue;
        bool bulk = false;
        for (std::size_t r = 0; r < sn.nclasses && r < sn.service[i].size(); ++r)
            if (!sn.disabled[i][r] && lang::process_is_batch(sn.service[i][r].type)) bulk = true;
        if (!bulk) continue;
        for (std::size_t r = 0; r < sn.nclasses; ++r)
            if (i < sn.immfeed.size() && r < sn.immfeed[i].size() && sn.immfeed[i][r])
                throw UnsupportedError(ErrorKind{"BMAP"},
                    "SolverLDES (native engine): batch (BMSP) service at station '" +
                    sn.stations[i].name + "' is incompatible with immediate feedback");
        for (std::size_t d = 0; d < sn.nstations && d < sn.droprule.size(); ++d)
            for (std::size_t r = 0; r < sn.droprule[d].size(); ++r)
                if (sn.droprule[d][r] == lang::DropStrategy::BAS ||
                    sn.droprule[d][r] == lang::DropStrategy::BBS ||
                    sn.droprule[d][r] == lang::DropStrategy::RSRD)
                    throw UnsupportedError(ErrorKind{"BMAP"},
                        "SolverLDES (native engine): batch (BMSP) service at station '" +
                        sn.stations[i].name + "' is incompatible with the blocking rule at "
                        "station '" + sn.stations[d].name +
                        "'; a firing releases several jobs at once and none of them can hold "
                        "or re-take the server on the destination's behalf");
    }
    // A REPLY SIGNAL completes a SYNCHRONOUS CALL: the caller keeps its server
    // while the callee runs and gets it back only when the reply arrives. That
    // is simulated -- see the `pending_reply` map below -- but only where a
    // server EXISTS to hold. A sharing station divides one server continuously
    // among everyone present and has no slot to park, so a caller there would
    // be served as though its call were asynchronous.
    for (std::size_t r = 0; r < sn.nclasses; ++r) {
        if (r >= sn.syncreply.size() || sn.syncreply[r] == 0) continue;
        for (std::size_t i = 0; i < sn.nstations; ++i) {
            if (sn.stations[i].nodetype == NodeType::Source) continue;
            if (i < sn.disabled.size() && r < sn.disabled[i].size() && sn.disabled[i][r]) continue;
            // A SERVICE DECLARED FOR A CLASS THE ROUTING NEVER SENDS HERE IS NOT
            // A VISIT: only a station some (node, class) pair routes class r
            // into can see the caller. Same rule as the reference.
            {
                const std::size_t ind = sn.station_to_node[i];
                bool routed = false;
                for (std::size_t from = 1; from <= sn.nof_nodes() && !routed; ++from)
                    for (std::size_t s2 = 0; s2 < sn.nclasses && !routed; ++s2)
                        routed = num_traits<T>::to_double(sn.route_eff(s2 + 1, r + 1, from, ind)) > 0.0;
                if (!routed) continue;
            }
            if (is_ps_family(sn.stations[i].sched) || sn.stations[i].sched == SchedStrategy::INF)
                throw UnsupportedError(ErrorKind{"SyncCall"},
                    "SolverLDES (native engine): class '" + sn.classes[r].name +
                    "' makes a synchronous call at station '" + sn.stations[i].name +
                    "', which has no server slot to hold across it");
        }
    }
    // AN NNPP IS AN ARRIVAL PROCESS ONLY. Its thinning-plus-SCIATA construction
    // generates a point process on absolute time; it defines no service-time
    // law, so it is refused anywhere but at a Source.
    for (std::size_t i = 0; i < sn.nstations; ++i) {
        if (sn.stations[i].nodetype == NodeType::Source) continue;
        for (std::size_t r = 0; r < sn.nclasses; ++r)
            if (!sn.disabled[i][r] && sn.procid(i + 1, r + 1) == lang::ProcessType::NNPP)
                throw UnsupportedError(ErrorKind{"NNPP"},
                    "SolverLDES (native engine): station '" + sn.stations[i].name + "' uses an NNPP as the "
                    "service process of class '" + sn.classes[r].name + "'; an NNPP is an arrival process "
                    "and is supported only at a Source");
    }
    // SLOTTED TIME EXCLUDES TWO FAMILIES, and refuses rather than approximates.
    // NHPP integrates a cumulative intensity over CONTINUOUS time, so its
    // inverse transform does not land on the lattice; the PS family divides the
    // server continuously among the jobs in service, which has no discrete-time
    // counterpart at all. Serving either on a lattice would answer a different
    // model.
    if (o.slotted) {
        // A rate SCHEDULE (NHPP, MAPt, PHt) is refused at EVERY station, the Source
        // included, as the reference's assertSlottedModelIsSupported does: before
        // 2026-11-14 this loop skipped the Source and let MAPt/PHt through, so an
        // NHPP or MAPt arrival failed later, at its first off-lattice draw, with an
        // InputError where the reference refuses up front with LINE:unsupported:Slotted.
        for (std::size_t i = 0; i < sn.nstations; ++i) {
            if (sn.stations[i].nodetype != NodeType::Source && is_ps_family(sn.stations[i].sched))
                throw UnsupportedError(ErrorKind{"Slotted"},
                    "SolverLDES (native engine): station '" + sn.stations[i].name +
                    "' shares its server continuously, which slotted mode has no "
                    "counterpart for");
            for (std::size_t r = 0; r < sn.nclasses; ++r) {
                if (sn.disabled[i][r]) continue;
                const lang::ProcessType pt = sn.procid(i + 1, r + 1);
                if (pt == lang::ProcessType::NHPP || pt == lang::ProcessType::MAPT ||
                    pt == lang::ProcessType::PHT)
                    throw UnsupportedError(ErrorKind{"Slotted"},
                        "SolverLDES (native engine): station '" + sn.stations[i].name +
                        "' carries a " +
                        std::string(pt == lang::ProcessType::NHPP ? "NHPP" :
                                    pt == lang::ProcessType::MAPT ? "MAPt" : "PHt") +
                        ", whose rate schedule is integrated over continuous "
                        "time and does not land on the slot lattice");
            }
        }
        // An NNPP thins a continuous-time renewal stream, so its epochs do not land
        // on the slot lattice either. It sits at a Source, which the loop above skips.
        for (std::size_t i = 0; i < sn.nstations; ++i)
            for (std::size_t r = 0; r < sn.nclasses; ++r)
                if (!sn.disabled[i][r] && sn.procid(i + 1, r + 1) == lang::ProcessType::NNPP)
                    throw UnsupportedError(ErrorKind{"Slotted"},
                        "SolverLDES (native engine): station '" + sn.stations[i].name +
                        "' carries an NNPP, whose arrival epochs are generated in continuous "
                        "time and do not land on the slot lattice");
        for (std::size_t i = 0; i < sn.nstations; ++i)
            if (sn.breakdownparam.find(i + 1) != sn.breakdownparam.end())
                throw UnsupportedError(ErrorKind{"Slotted"},
                    "SolverLDES (native engine): station '" + sn.stations[i].name +
                    "' declares a server breakdown, whose failure and repair epochs are drawn on "
                    "a continuous clock and do not land on the slot lattice");
    }
}

/** One station's mutable state. */
struct StationState {
    Role role = Role::Queue;
    lang::SchedStrategy sched = lang::SchedStrategy::FCFS;
    bool ps = false;
    bool preemptive = false;
    bool resume = false;   ///< PR (continue the residual) as against PI (redraw)
    /**
     * The waiting room is ranked by the job's SAMPLED size, so the size has to
     * exist before the job enters service. A time-inhomogeneous law is drawn at
     * the service start instant everywhere else (see `draw_at_arrival`); here it
     * cannot be, and is drawn on arrival as the reference does.
     */
    bool size_ordered = false;
    std::size_t nservers = 1;
    std::size_t lps_limit = 0;  ///< LPS admission cap; 0 = none
    double cap = std::numeric_limits<double>::infinity();
    std::vector<double> classcap;
    /**
     * `sn.droprule`, per class, declared on the DESTINATION station.
     *
     * JMT's convention and the reference's: the policy belongs to the station
     * whose capacity is limited, not to the upstream one whose server ends up
     * blocked. A model that declared it on the source would be read as having
     * no policy at all.
     */
    std::vector<lang::DropStrategy> droprule;
    /**
     * Jobs held OUTSIDE this station's buffer but counted in its queue length:
     * a BAS or BBS job whose destination is full occupies the upstream server
     * and is charged to the destination, which is where it is queueing for.
     * Charging it upstream would let a full station report a queue below its
     * own capacity while jobs pile up in front of it.
     */
    std::vector<double> blocked_at;
    std::vector<double> weight;      ///< schedparam, the DPS/GPS weights
    std::vector<double> class_mean;  ///< mean service per class, for SEPT/LEPT
    /**
     * `sn.lldscaling`: the RATE multiplier when n jobs are present, indexed
     * n-1. It divides the sampled service time at an ordinary station and IS
     * the effective server count at a sharing one -- the same table read two
     * ways, because a share of c servers and a c-fold rate are the same thing
     * only for PS.
     */
    std::vector<double> lld;
    /** `sn.cdscaling`: beta_r(n), a per-class RATE at the station's population. */
    lang::CdScaling<double> cd;
    bool has_cd = false;
    /**
     * A PASS-AND-SWAP station serves an ORDERED LIST whose total rate is a
     * function of the whole class sequence (Dorsman and Gardner 2024).
     *
     * The rate of the token at position p is the INCREMENT
     * mu(c1..cp) - mu(c1..c_{p-1}), which is what makes the station
     * order-independent. On a completion at position p the departing job is not
     * the one at p: the SWAP GRAPH chains forward from p to the last position
     * reachable through it, and that job departs while the chain shifts into
     * the hole. An empty swap graph is the plain OI station, where p itself
     * departs.
     */
    bool pas = false;
    std::function<double(const std::vector<std::size_t>&)> pas_rate;
    std::vector<std::vector<bool>> pas_swap;
    std::vector<Job> pas_list;
    std::uint64_t pas_tag = 0;

    /**
     * A POLLING SERVER visits the per-class buffers in a fixed cyclic order,
     * paying a SWITCHOVER on each leg.
     *
     * It advances ONE STEP AT A TIME and pays that step's switchover whether or
     * not the buffer it reaches holds work. Skipping ahead to the next
     * non-empty buffer for a single switchover is a different and much faster
     * discipline: it shortens the cycle and understates the waiting time by
     * tens of percent against Takagi's exact formulas, which assume the walking
     * server. The one exception is a lap made entirely of zero-time legs, which
     * would spin forever at the same instant: there the server PARKS and the
     * next arrival restarts it.
     *
     * The switchover charged to a leg is the one stored against the buffer
     * being LEFT -- that is Takagi's r_i and what `Queue.setSwitchover` means --
     * not the one against the buffer being entered.
     */
    bool polling = false;
    std::size_t poll_at = 0;         ///< the buffer the server is serving or heading to
    bool poll_switching = false;
    bool poll_parked = false;
    std::size_t poll_budget = 0;     ///< remaining visit budget; 0 = exhausted
    std::size_t poll_gate = 0;       ///< DECREMENTING: jobs found at the polling instant
    lang::PollingType poll_type = lang::PollingType::EXHAUSTIVE;
    std::size_t poll_k = 1;
    std::vector<Sampler> switchover;
    std::vector<bool> has_switchover;

    /**
     * ROUND ROBIN (`SchedStrategy::RR`): the per-class quantum law, and per slot
     * the identity of the quantum clock armed for the job it serves, 0 when
     * none. The clock has its OWN identity rather than the slot's `server_tag`
     * because a rate change retags the departure (`sd_reschedule_one`) without
     * restarting the quantum, which is wall-clock time.
     */
    bool rr = false;
    std::vector<Sampler> rr_quantum;
    std::vector<std::uint64_t> rr_qtag;

    /**
     * POLLING EXTENSIONS (`set_polling_table`, `set_polling_order`,
     * `set_polling_timer`), the event-driven counterpart of
     * `State.pollingInfo`/`pollingAdvance` and of the Java engine's
     * `pollingExtAdvance`. A station with none of them leaves `poll_ext` false
     * and keeps the cyclic walk above untouched.
     *
     * The server walks a RING of positions: the table entries, or the polled
     * classes in cyclic order, or (under a load-dependent order) the classes
     * themselves. `poll_leg[p]` is the walk OUT of position p (under a
     * load-dependent order, out of class p), absent when immediate. Under a
     * visit timer the visit ends when the timer fires: after the job in
     * service (non-preemptive), or at once with that job put back at the head
     * of its buffer to restart (preemptive). A GLOBAL timer is a timed token:
     * `poll_trt[r]` is the absolute expiry of class r's token rotation timer,
     * restarted at every arrival of the token at r, and the visit may hold the
     * server only for what was left of the previous rotation.
     */
    bool poll_ext = false;
    std::vector<std::size_t> poll_ring;     ///< class (0-based) at each position
    std::size_t poll_pos = 0;               ///< current position in the ring
    std::vector<Sampler> poll_leg;
    std::vector<bool> poll_has_leg;
    lang::PollingOrder poll_order = lang::PollingOrder::CYCLIC;
    std::size_t poll_thr_class = 0;         ///< THRESHOLD priority class, 0-based
    long poll_thr_l = 0;
    lang::PollingTimer poll_timer = lang::PollingTimer::NONE;
    bool poll_preempt = false;
    std::vector<Sampler> poll_tlaw;         ///< visit timer law per class
    std::vector<bool> poll_has_tlaw;
    std::vector<bool> poll_polled;
    std::vector<double> poll_trt;           ///< GLOBAL: token rotation timer expiry per class
    bool poll_trt_ready = false;
    std::uint64_t poll_timer_tag = 0;       ///< the live visit timer, 0 = none
    bool poll_expired = false;              ///< non-preemptive: end the visit at the next completion

    /**
     * SETUP AND DELAY-OFF: servers that power down when they fall idle.
     *
     * EACH SERVER runs its own four-state machine, as the reference's
     * `Solver_ssj.ServerState` does: ACTIVE, OFF, SETUP, DELAYOFF, all servers
     * starting ACTIVE. An arrival takes the first ACTIVE idle server; failing
     * that the first DELAYOFF one, whose timer is cancelled so the job pays
     * nothing; failing that the first OFF one, which starts a setup under the
     * ARRIVING class's law while the job waits; failing all three it waits.
     * A server freed with nobody waiting enters DELAYOFF under the DEPARTING
     * class's law, and only when that class declares both laws; a completed
     * setup serves the head of the queue or idles ACTIVE with no timer.
     *
     * Keeping ONE machine per station, as this engine did before 2026-11-24,
     * let one setup power every server and started the delay-off only when the
     * whole station emptied: at c = 2 that read 1.822 against CTMC 1.789.
     *
     * The laws are PER CLASS (`sn.setupparam`). A declared delay-off of zero
     * mean shuts the server down the instant it empties; see `doff_zero`.
     */
    bool has_setup = false;
    std::vector<Sampler> setup_law;     ///< [class], valid where has_setup_law
    std::vector<bool> has_setup_law;    ///< a setup of positive mean is declared
    std::vector<Sampler> doff_law;      ///< [class], valid where has_doff_law
    std::vector<bool> has_doff_law;     ///< a delay-off of positive mean is declared
    std::vector<bool> doff_zero;        ///< a delay-off is declared with zero mean
    std::vector<int> power;             ///< [slot] PowerState
    std::vector<std::uint64_t> power_tag;  ///< [slot] generation of the live power timer
    /** Does a server freed by class `r` enter DELAYOFF (or power down at once)? */
    bool powers_down_after(std::size_t r) const {
        return has_setup && r < has_setup_law.size() && has_setup_law[r] &&
               (has_doff_law[r] || doff_zero[r]);
    }

    /**
     * RETRIAL: a retrial station has NO WAITING ROOM. A job of a retrial class
     * that finds every server busy joins an ORBIT and re-offers itself later;
     * a freed server is never filled from the orbit, only by a retry.
     *
     * The orbit is not a waiting line, but it IS part of the station
     * population, as in the reference (MATLAB SSA holds it in the station, MAM
     * and CTMC count it in QLen, manual Section 5.3.5): QLen counts orbiting
     * jobs, the response time runs from the first arrival, and the capacity
     * bounds service plus orbit, so setOrbit's cap = nservers + maxOrbit is
     * what loses a job arriving to a full orbit.
     */
    std::vector<Sampler> retrial;
    std::vector<bool> has_retrial;
    std::vector<int> max_attempts;
    std::vector<int> retrial_policy;  ///< 1 = LINEAR (a clock per job), 2 = CONSTANT (one per orbit)
    std::vector<bool> const_pending;  ///< CONSTANT: the shared clock is armed
    std::vector<std::deque<Job> > orbit;  ///< per class, oldest first
    std::vector<Sampler> orbit_abandon;
    std::vector<bool> has_orbit_abandon;
    std::vector<double> orbit_size;   ///< live, per class
    std::vector<double> tot_orbit;    ///< time integral of the orbit size
    double orbit_last = 0.0;
    std::vector<double> retried, retrial_lost;

    /** Reneging: the abandonment timer of a WAITING job, per class. */
    std::vector<Sampler> patience;
    std::vector<bool> has_patience;
    /** Balking: the (min, max, probability) triples an arrival consults. */
    struct BalkRule {
        double min_jobs = 0.0;
        double max_jobs = -1.0;  ///< -1 = unbounded above, the wire's spelling
        double probability = 0.0;
    };
    std::vector<std::vector<BalkRule>> balk;
    std::vector<Sampler> svc;
    std::vector<bool> off;

    /**
     * BULK SERVICE (BMSP): a THIRD station kind, beside the buffered one and the
     * sharing one.
     *
     * A BMAP or BMMAPt assigned as a SERVICE process is a batch Markovian service
     * process: the station has no per-job service time at all, only a station-level
     * FIRING CLOCK, and one firing completes min(b, present) jobs at once. Neither
     * existing path can express that -- `draw_at_arrival` gives every job a
     * `Job::service`, and a sharing station divides one server among everyone -- so
     * this is its own arm in the admit path and in the departure arm.
     *
     * The clock is armed when the station goes from EMPTY to non-empty and re-armed
     * at every firing, so the server fires continuously while it holds work. That is
     * what makes a wall-clock schedule walk exact for a BMMAPt clock: the firing
     * interval is drawn from the instant the clock is armed, never from a job's
     * arrival.
     *
     * Restricted BY NAME to a single-server, single-class FCFS queue with no
     * preemption, polling, PAS, setup, load dependence, server pools, immediate
     * feedback or blocking destination, exactly as the Java engine restricts it: a
     * bulk server is a single server by construction, and "which of the b jobs it
     * just released is the one blocking" has no answer.
     */
    bool bmsp = false;
    std::size_t bmsp_cls = 0;        ///< the one enabled class
    std::size_t bmsp_pending = 1;    ///< jobs the armed firing will complete
    std::uint64_t bmsp_tag = 0;      ///< neutralises a superseded firing

    /**
     * HETEROGENEOUS SERVER POOLS, empty on a station whose servers are alike.
     *
     * A pool is `count` servers that accept only `compatible` classes and serve
     * them at a law of their own, so a model that declares them is a DIFFERENT
     * system from the multiserver it would otherwise look like: flattening the
     * pools into `nservers` answers that other system, plausibly and silently.
     *
     * The slots are laid out POOL BY POOL in declaration order, so slot
     * `type_first[t] .. type_first[t] + type_count[t] - 1` belongs to pool `t`
     * and `server_type[slot]` is the inverse. Every other part of the engine
     * addresses a server by its slot and needs to know nothing about this.
     */
    bool has_pools = false;
    std::vector<std::size_t> server_type;   ///< per slot, its pool
    std::vector<std::size_t> type_first;    ///< per pool, its first slot
    std::vector<std::size_t> type_count;    ///< per pool, its server count
    std::vector<std::vector<bool>> type_compat;   ///< [pool][class]
    std::vector<std::vector<Sampler>> type_svc;   ///< [pool][class]
    std::vector<std::vector<bool>> type_has_svc;  ///< [pool][class], a law of its own
    std::vector<std::vector<double>> type_rate;   ///< [pool][class], 1/mean, for FSF
    lang::HeteroSchedPolicy hetero_policy = lang::HeteroSchedPolicy::ORDER;
    /** ALIS/FAIRNESS rotate this order; a used pool goes to the back. */
    std::vector<std::size_t> type_order;
    /** ALFS walks the pools least-flexible first: fewest compatible classes. */
    std::vector<std::size_t> alfs_order;

    /**
     * The waiting room, as an EXPLICIT HEAP rather than a `std::priority_queue`.
     *
     * FSP is why. Its order is the virtual finish time of a processor-sharing
     * schedule over the residual work PRESENT AT THE STATION, so it changes
     * whenever the station's composition does and cannot be stamped on a job
     * when it arrives. A container that hides its storage cannot be reordered
     * or rescanned; this one is scanned linearly for FSP and kept as a heap
     * for every other discipline, whose keys are per-job constants.
     */
    std::vector<Job> buffer;
    WaitCmp cmp;
    std::vector<Job> server;
    std::vector<bool> server_busy;
    std::vector<double> server_start;   ///< instant the held job entered service
    std::vector<std::uint64_t> server_tag;
    /**
     * A server holding a completed job it cannot hand on, because its
     * destination is full. It is NOT free: refusing to start a new service is
     * the whole content of blocking, and a blocked slot treated as idle turns
     * a blocking network into a lossless one with the same topology.
     */
    std::vector<bool> server_blocked;
    /**
     * A server HELD ACROSS A SYNCHRONOUS CALL. Its job has left for the callee
     * and the slot is NOT free: releasing it would let the caller serve someone
     * else while its own call is outstanding, which is the asynchronous model
     * under the synchronous one's name. Separate from `server_blocked`, which
     * holds a COMPLETED job whose destination is full.
     */
    std::vector<bool> server_held;
    std::vector<std::size_t> held_cls;
    std::vector<Job> blocked_job;
    std::vector<std::size_t> blocked_dest;
    std::vector<std::size_t> blocked_dest_cls;

    // sharing disciplines
    std::vector<PsJob> ps_jobs;
    double ps_last_update = 0.0;

    /**
     * True when the station's service RATE depends on its own population, i.e.
     * it declares a load- or class-dependence table.
     *
     * Such a station cannot schedule a departure once and forget it: the rate
     * in force changes every time the population does, so the residual work
     * must be integrated forward and the completion re-timed at each change --
     * the same discipline a sharing station needs, for a different reason.
     * Applying the scaling only at service start would time every completion
     * at the rate that happened to hold when it began.
     */
    bool state_dependent = false;
    /**
     * True when the service requirement is drawn when a server TAKES the job,
     * not when it joins the station: every non-preemptive, non-sharing queue
     * outside polling, round robin, PAS, bulk service and the size-ranked
     * disciplines. That is where the reference draws it (`serviceTimeOnServer`),
     * and the instant matters to the sample path whenever the service order
     * differs from the arrival order on one (station, class) stream: LCFS,
     * SIRO, an immediate feedback that keeps the server. Under
     * FCFS the two instants consume the stream in the same order.
     */
    bool draw_at_start = false;
    /** max(c, max(alpha)): the peak capacity the utilization is reported against. */
    double util_peak = 1.0;
    /**
     * Class or joint dependence: the declared peak per class, the product over the declared families of the
     * largest entry within the class's CHAIN, as solver_nc_conv normalizes. A single station-wide maximum halved
     * the utilization of a class whose own peak is 1 (setClassDependence(beta, [2 1]) gave B 0.22 for 0.44).
     */
    std::vector<double> cd_peak_class;
    /**
     * `Queue.setServerParallelism(class, n)`: the servers a class-r job seizes
     * for the whole of its service, one entry per class.
     *
     * The job holds the WHOLE SET or it waits, so the station serves at most
     * floor(c/n) of them at once and the utilization one contributes is n/c
     * rather than 1/c. That is JMT's `Server.serverNumRequired`, and it is not
     * the same model as an n-fold slower server, which would leave the other
     * slots free for someone else.
     */
    std::vector<std::size_t> parallelism;
    bool has_parallelism = false;
    /**
     * The further slots held beside each primary one, so that releasing the
     * primary releases the whole set. Empty at a station that declares none.
     */
    std::vector<std::vector<std::size_t> > held_extra;
    /**
     * The declared peak of the GLOBAL (Whittle) dependence at this station, one
     * entry per class, 1 when the model declares none.
     *
     * It MULTIPLIES whatever peak the station already reports against, because
     * phi multiplies the rate the class-, joint- and load-dependent scalings
     * have already set; `getPeakScaling` folds the same product.
     */
    std::vector<double> gd_peak;
    /**
     * The class-dependent speed a SHARING station is running at right now, one
     * entry per class.
     *
     * It is cached rather than recomputed because `ps_advance` integrates the
     * interval that just ENDED while the caller has already written the new
     * population: reading the handle there would credit that interval at the
     * speed that only starts now. `ps_reschedule` refreshes it in the same
     * breath as it re-times the departures, which is the moment the new speed
     * actually takes effect -- the same flush-then-install order
     * `Accum::set_busy_scale` uses for load dependence.
     */
    std::vector<double> ps_cd;
    /**
     * Server breakdown: the server alternates up and down on two clocks.
     *
     * `down_scale[r]` is the RATE MULTIPLIER while down, `down_rate(r) *
     * E[S(i,r)]`, so the whole outage is expressed as a state-dependent rate
     * change and needs no separate machinery: a zero multiplier stalls the job
     * with its residual intact (nothing is rescheduled, so nothing departs
     * until repair) and a positive one is the degraded server. That is exactly
     * the reference's semantics -- a breakdown does not evict the job in
     * service, and `downServiceRates` degrades rather than stops.
     */
    bool has_breakdown = false;
    bool up = true;
    std::vector<double> down_scale;
    /** The declared absolute rate, kept so the scale can be formed once E[S] is known. */
    std::vector<double> down_rate_raw;
    Sampler failure_time, repair_time;
    double sd_last_update = 0.0;
};

/**
 * The job placement the model's DECLARED initial state stands for, station-major
 * like `init_sol`, or empty when there is none to take.
 *
 * Port of the JAR's `Solver_ldes_analyzer.deriveInitSolFromState`, so both engines
 * start from the same placement and inject it in the same order. A station's
 * declared state is its (statespace, stateprior) pair, which
 * `Network::set_state_prior` and the reader of `initialState` write and which
 * CTMC, SSA, FLD and JMT start from; the weighed row gives the per-class COUNT
 * at each Queue and Delay. The engine draws every service afresh, so buffer
 * order and phase are not carried, exactly as for `init_sol`. Empty, and so the
 * reference-station default, when a Queue or Delay declares nothing or the
 * counts do not conserve every closed population; a prior over rows with
 * different counts is refused, since one run starts from one placement.
 */
template <class T>
std::vector<double> ldes_declared_placement(const qn::NetworkStruct<T>& sn) {
    using lang::NodeType;
    const std::size_t M = sn.stations.size(), K = sn.nclasses;
    std::vector<double> placed(M * K, 0.0), totals(K, 0.0);
    for (std::size_t ist = 1; ist <= M; ++ist) {
        const NodeType nt = sn.stations[ist - 1].nodetype;
        if (nt != NodeType::Queue && nt != NodeType::Delay) continue;
        const std::size_t ind = sn.node_of_station(ist);
        typename std::map<std::size_t, std::vector<T> >::const_iterator sp = sn.stateprior.find(ind);
        typename std::map<std::size_t, Matrix<T> >::const_iterator ss = sn.statespace.find(ind);
        if (sp == sn.stateprior.end() || ss == sn.statespace.end() || ss->second.rows() == 0)
            return std::vector<double>();
        std::vector<std::size_t> ph(K, 1), shift(K, 0);
        std::size_t w = 0;
        for (std::size_t k = 0; k < K; ++k) {
            ph[k] = sn.phasessz_of(ist, k + 1);
            shift[k] = w;
            w += ph[k];
        }
        const std::size_t nvar = sn.nvars_of(ind);
        const Matrix<T>& space = ss->second;
        const std::size_t base = (ist - 1) * K;
        bool first = true;
        for (std::size_t row = 0; row < space.rows(); ++row) {
            if (row >= sp->second.size() || !(num_traits<T>::to_double(sp->second[row]) > 0.0)) continue;
            std::vector<T> v(space.cols());
            for (std::size_t c = 0; c < space.cols(); ++c) v[c] = space(row, c);
            const qn::Marginal<T> m = qn::to_marginal(sn, ist, v, ph, shift, nvar);
            for (std::size_t r = 0; r < K; ++r) {
                const double n = num_traits<T>::to_double(m.nir[r]);
                if (first) {
                    placed[base + r] = n;
                } else if (n != placed[base + r]) {
                    throw UnsupportedError(ErrorKind{"StatePrior"},
                                           "SolverLDES (native engine): the initial state of station '" +
                                               sn.stations[ist - 1].name + "' is a distribution over different "
                                               "job counts; LDES starts every run from one placement");
                }
            }
            first = false;
        }
        if (first) return std::vector<double>();
        for (std::size_t r = 0; r < K; ++r) totals[r] += placed[base + r];
    }
    for (std::size_t r = 0; r < K; ++r) {
        if (sn.classes[r].type == lang::JobClassType::OPEN) continue;
        if (std::fabs(totals[r] - sn.classes[r].population) > 1e-6) return std::vector<double>();
    }
    return placed;
}

}  // namespace engine

/**
 * Simulate `sn` in process and return the same record the subprocess client
 * parses out of an `ldes-result` document.
 *
 * A metric the run did not measure stays EMPTY rather than becoming a matrix
 * of zeros: zero is a measurement and absence is not.
 */
template <class T>
LdesResult ldes_engine_solve_one(const qn::NetworkStruct<T>& sn, const LdesOptions& o_in) {
    using namespace engine;
    using lang::NodeType;
    using lang::SchedStrategy;

    /**
     * --sample-path: ONE UNAVERAGED RUN FROM TIME 0, stopped by its row count,
     * as the reference runs it: no warmup removal, no convergence stop and no
     * completion cap. With the export off `o` IS the caller's options and
     * nothing below takes a different branch.
     */
    const bool sp_on = o_in.sample_path_events > 0;
    LdesOptions o_sp;
    if (sp_on) {
        o_sp = o_in;
        o_sp.tranfilter = "none";
        o_sp.cnvgon = false;
    }
    const LdesOptions& o = sp_on ? o_sp : o_in;

    ldes_engine_reject(sn, o);

    const std::size_t M = sn.nstations, K = sn.nclasses;
    if (M == 0 || K == 0) throw InputError("SolverLDES (native engine): empty model");

    // --maxtime / options.timeout: the COOPERATIVE wall-clock budget, capped by
    // any budget armed around this call. The event loop polls it on a stride
    // and stops with stoppingReason "max_time", the JAR's label, keeping what
    // it measured so far as the interim result.
    util::TimeoutScope wall_budget = util::timeout_arm(o.timeout);
    bool time_stopped = false;
    std::uint64_t wall_tick = 0;

    const std::uint64_t max_events =
        sp_on ? std::numeric_limits<std::uint64_t>::max()
              : static_cast<std::uint64_t>(o.events > 0 ? o.events : o.samples);
    if (max_events == 0)
        throw InputError("SolverLDES (native engine): the completion budget is zero");

    // ---- random streams, one band per role ---------------------------------
    const std::uint64_t base =
        (o.seed >= 0) ? static_cast<std::uint64_t>(o.seed) : std::random_device{}();
    /**
     * Snap a sampled duration onto the slot lattice, or REFUSE it.
     *
     * A non-lattice sample is an ERROR, not something to round: rounding
     * silently changes the distribution, and a model whose service law is not
     * lattice-valued is not a discrete-time model. The reference refuses for
     * the same reason. Only Geometric, Det with an integral slot count, and
     * DMAP produce lattice values.
     */
    const bool slotted = o.slotted;
    const double slot_len = o.slot_length;
    auto slot_snap = [&](double v, const char* what) -> double {
        if (!slotted || v == 0.0) return v;
        const double slots = v / slot_len;
        const double rounded = std::floor(slots + 0.5);
        if (rounded < 1.0 || std::fabs(slots - rounded) > 1e-9 * std::max(1.0, slots))
            throw InputError(std::string("SolverLDES (native engine): slotted mode sampled a ") +
                             what + " of " + std::to_string(v) +
                             ", which is not a positive multiple of the slot length " +
                             std::to_string(slot_len) +
                             "; a discrete-time model needs lattice-valued interarrival and "
                             "service times, e.g. Geometric or Det on an integral slot count");
        return rounded * slot_len;
    };

    /**
     * SAMPLE-PATH CAPTURE AROUND A DRAW. With the export off these are the bare
     * draw, so the run is the one it always was; with it on, a walked family is
     * handed the recorder's trace for this one draw and the value is captured
     * AFTER the slot snap, as the reference captures it. Nothing here touches a
     * simulation stream: the trace reads the walk the draw takes anyway.
     */
    sp::Tracker spt;
    // An NHPP SERVICE draws its Exp(1) operational-time budget instead of a wall
    // duration (`Sampler::op_time`); the engine times it with `svc_delay`.
    auto svc_variate = [](Sampler& smp, Rng& g, double at) -> double {
        return smp.op_time() ? smp.op_budget(g) : smp.next_at(g, at);
    };
    auto sp_draw_svc = [&](std::size_t i, std::size_t k, Sampler& smp, Rng& g, double at) -> double {
        if (!sp_on) return slot_snap(svc_variate(smp, g, at), "service time");
        if (sp::walked(smp, false)) smp.set_trace(spt.trace_fill());
        const double v = slot_snap(svc_variate(smp, g, at), "service time");
        smp.set_trace(nullptr);
        spt.capture_service(i, k, v, smp.erlang_k());
        return v;
    };
    auto sp_draw_arr = [&](std::size_t st, std::size_t k, Sampler& smp, Rng& g, double at) -> double {
        if (!sp_on) return slot_snap(smp.next_at(g, at), "interarrival time");
        if (sp::walked(smp, true)) smp.set_trace(spt.trace_fill());
        const double v = slot_snap(smp.next_at(g, at), "interarrival time");
        smp.set_trace(nullptr);
        spt.capture_arrival(st, k, v, smp.erlang_k(), at);
        return v;
    };

    /**
     * ONE STREAM PER (node, class), with the reference's own offsets.
     *
     * `Solver_ssj` never shares a stream between two generators: it builds one
     * MRG32k3a and one java.util.Random per (node, class) and seeds them from
     * (seed, offset), the MRG stream through the `rng::SeedHash` of the pair and
     * the Random from `seed + offset`, with
     *
     *     arrival (source s, class k)   stream (s*K + k)*10,  random the same + 2000
     *     service (svc j, class k)      both ((numSources + j)*K + k)*10 + 1000
     *     routing                       ROUTING_SEED_BASE = 900000
     *
     * where `numSources` counts SOURCE nodes and `j` indexes the SERVICE nodes
     * in order, neither of which is the station index. Sharing three run-wide
     * streams instead, as this engine did, changes the interleaving of every
     * draw: two stations that each consume their own stream in the reference
     * would take turns from one here, so the paths diverge from the first event
     * even with identical generators and identical quantiles.
     *
     * The station-level draws that are not per-class -- a polling switchover,
     * a setup or delay-off, an SPN transition -- sit on `g_aux[station]` in a
     * band of their own, mirroring the reference's own
     * `(numSources + numServiceNodes + j)` family without claiming to match it
     * draw for draw.
     */
    const long long seed_ll = static_cast<long long>(base);
    const long long Kll = static_cast<long long>(K);
    std::size_t num_sources = 0, num_service_nodes = 0;
    std::vector<std::size_t> svc_index(M, 0);
    for (std::size_t i = 0; i < M; ++i) {
        if (sn.stations[i].nodetype == NodeType::Source) {
            ++num_sources;
        } else {
            svc_index[i] = num_service_nodes++;
        }
    }
    const long long nsrc = static_cast<long long>(num_sources);
    const long long nsvc = static_cast<long long>(num_service_nodes);

    std::vector<Rng> g_arr;   ///< [class], at the (single) source
    g_arr.reserve(K);
    for (std::size_t k = 0; k < K; ++k) {
        const long long off = (static_cast<long long>(k)) * 10;  // srcIdx == 0
        g_arr.push_back(Rng(seed_ll, off, off + 2000));
    }
    std::vector<std::vector<Rng>> g_svc;  ///< [station][class]
    g_svc.reserve(M);
    for (std::size_t i = 0; i < M; ++i) {
        std::vector<Rng> row;
        row.reserve(K);
        for (std::size_t k = 0; k < K; ++k) {
            const long long off =
                ((nsrc + static_cast<long long>(svc_index[i])) * Kll + static_cast<long long>(k)) *
                    10 + 1000;
            row.push_back(Rng(seed_ll, off));
        }
        g_svc.push_back(row);
    }
    // [station][pool][class]: a heterogeneous pool's own service stream, on the
    // reference's own bands (`createHeteroServiceGenerator` and the
    // `heteroServiceRng` loop of Solver_ssj): base svcIdx*1000 + pool*100 + k,
    // with svcIdx WITHOUT the source offset, plus 7000 for the MRG stream and
    // 8000 for the java.util.Random the Markovian samplers read (aligned
    // 2026-11-14; the old private band 600000 + 137*pool drew a different path).
    std::vector<std::vector<std::vector<Rng>>> g_hsvc(M);
    for (std::size_t i = 0; i < M; ++i) {
        const std::size_t nT = sn.stations[i].server_types.size();
        g_hsvc[i].resize(nT);
        for (std::size_t t = 0; t < nT; ++t) {
            g_hsvc[i][t].reserve(K);
            for (std::size_t k = 0; k < K; ++k) {
                const long long base = static_cast<long long>(svc_index[i]) * 1000 +
                                       static_cast<long long>(t) * 100 +
                                       static_cast<long long>(k);
                g_hsvc[i][t].push_back(Rng(seed_ll, base + 7000, base + 8000));
            }
        }
    }
    // [station][class]: the PATIENCE and RETRIAL clocks, on the reference's own
    // bands. `Solver_ssj` seeds each from (svcIdx*K + k)*10 + 50000 (patience)
    // and + 60000 (retrial), with svcIdx WITHOUT the source offset the service
    // band carries, and the java.util.Random that `createImpatienceGenerator`
    // gives the Markovian families from + 70000 for both. Drawing them off the
    // SERVICE stream instead, as before 2026-11-14, interleaved every reneging
    // or retrial clock with the service draws of the same (station, class).
    std::vector<std::vector<Rng>> g_pat(M), g_retr(M);
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k) {
            const long long b = (static_cast<long long>(svc_index[i]) * Kll +
                                 static_cast<long long>(k)) * 10;
            g_pat[i].push_back(Rng(seed_ll, b + 50000, b + 70000));
            g_retr[i].push_back(Rng(seed_ll, b + 60000, b + 70000));
        }
    std::vector<Rng> g_aux;  ///< [station], the draws that carry no class
    g_aux.reserve(M);
    for (std::size_t i = 0; i < M; ++i) {
        const long long off = ((nsrc + nsvc + static_cast<long long>(svc_index[i])) * Kll) * 10;
        g_aux.push_back(Rng(seed_ll, off));
    }
    // [station][class]: the SETUP and DELAY-OFF clocks, on the reference's own
    // bands. `Solver_ssj` seeds one MRG32k3a per (service node, class) from
    // ((numSources + numServiceNodes + svcIdx)*K + k)*10 + 3000 (setup) and
    // + 4000 (delay-off). Its Markovian samplers there read a java.util.Random
    // seeded from the stream's identity hash, which no other process can
    // reproduce, so only the renewal families (Exp, Erlang, HyperExp, Det, ...)
    // can share a sample path with it; the Random here takes the same offset.
    std::vector<std::vector<Rng>> g_setup(M), g_doff(M);
    for (std::size_t i = 0; i < M; ++i) {
        if (sn.setupparam.find(i + 1) == sn.setupparam.end()) continue;
        for (std::size_t k = 0; k < K; ++k) {
            const long long b = ((nsrc + nsvc + static_cast<long long>(svc_index[i])) * Kll +
                                 static_cast<long long>(k)) * 10;
            g_setup[i].push_back(Rng(seed_ll, b + 3000));
            g_doff[i].push_back(Rng(seed_ll, b + 4000));
        }
    }
    // The round-robin quantum of [station][class], on the band `Solver_ssj`
    // gives `rrQuantumGens` (4400000 + svcIdx*K + k). Only an RR station has a
    // row, so no other model's streams are touched.
    std::vector<std::vector<Rng>> g_rr(M);
    for (std::size_t i = 0; i < M; ++i) {
        if (sn.stations[i].sched != SchedStrategy::RR) continue;
        g_rr[i].reserve(K);
        for (std::size_t k = 0; k < K; ++k)
            g_rr[i].push_back(Rng(seed_ll, 4400000LL + static_cast<long long>(svc_index[i]) * Kll +
                                               static_cast<long long>(k)));
    }
    Rng g_routing(seed_ll, 900000);  // ROUTING_SEED_BASE
    // The SPN transition clocks are a model-level draw, not a station's.
    // The reference bands the place generators at +5000; this is that band.
    Rng g_spn(seed_ll, 5000);
    // The SIRO pick of a queueing place's embedded queue, on a band of its own:
    // a place that serves FCFS or INF never reaches it, so adding the discipline
    // to the engine moves no other model's draws.
    Rng g_qplace(seed_ll, 5001);
    // The fork degree and branch activation draws, on the reference's own
    // `new Random(seed + 88888)` band. DRAWN FROM ONLY BY A FORK THAT DECLARES
    // AN OVERRIDE: a plain fork must consume nothing here, or every seeded
    // golden and the bit-exact agreement with the Java engine would move.
    Rng g_fork(seed_ll, 88888);
    // THE SIRO KEY of an admitted job, on the reference's `new Random(seed + 99999)` band (`siroRng`). It used to
    // come off g_routing, which made every admission consume a ROUTING draw the Java engine never takes, so any
    // model whose routing stream is read at all (a probabilistic split, a balk) parted company with the reference
    // path. Only SIRO reads the key; the routing stream now carries only the draws Java's routingRng carries.
    Rng g_siro(seed_ll, 99999);

    /**
     * True when a fork's parameters actually vary: some branch is uncertain,
     * some link carries a count other than the scalar, or some link draws its
     * count. A fork that declares the matrices but leaves them uniform stays on
     * the fixed path, so it keeps drawing nothing.
     */
    auto fork_is_variable = [&](std::size_t node) -> bool {
        const auto* fp = sn.fork_param_of(node);
        if (fp == 0) return false;
        const double tpl = sn.nodes[node - 1].tasks_per_link;
        for (std::size_t k = 0; k < fp->fan_out_link.rows(); ++k)
            for (std::size_t r = 0; r < fp->fan_out_link.cols(); ++r) {
                const double p = static_cast<double>(fp->fan_out_prob(k, r));
                if (p == 0.0) continue;  // link not taken
                if (p != 1.0) return true;
                if (static_cast<double>(fp->fan_out_link(k, r)) != tpl) return true;
                if (!fp->fan_out_dist[k][r].disabled) return true;
            }
        return false;
    };

    /** One draw from a jobs-per-link distribution, by inverse CDF on its pmf. */
    auto sample_fork_degree = [&](const auto& d) -> int {
        double tot = 0.0;
        for (std::size_t e = 0; e < d.params.size(); ++e) tot += static_cast<double>(d.params[e]);
        const double u = g_fork.aux.next_double() * tot;
        double accp = 0.0;
        for (std::size_t e = 0; e < d.params.size(); ++e) {
            accp += static_cast<double>(d.params[e]);
            if (u <= accp)
                return static_cast<int>((d.trace.empty() ? static_cast<double>(e + 1) : static_cast<double>(d.trace[e])) +
                                        0.5);
        }
        return static_cast<int>(
            (d.trace.empty() ? static_cast<double>(d.params.size()) : static_cast<double>(d.trace.back())) + 0.5);
    };

    // ---- stations ----------------------------------------------------------
    std::vector<StationState> S(M);
    std::size_t source_st = M;
    std::vector<int> classprio(K, 0);
    std::vector<double> classdeadline(K, std::numeric_limits<double>::infinity());
    for (std::size_t r = 0; r < K; ++r) {
        classprio[r] = sn.classes[r].prio;
        classdeadline[r] = sn.classes[r].deadline;
    }

    for (std::size_t i = 0; i < M; ++i) {
        const auto& st = sn.stations[i];
        StationState& s = S[i];
        s.sched = st.sched;
        s.off.assign(K, true);
        s.class_mean.assign(K, 0.0);
        s.weight.assign(K, 1.0);
        for (std::size_t r = 0; r < K; ++r)
            if (r < st.schedparam.size()) s.weight[r] = num_traits<T>::to_double(st.schedparam[r]);

        if (st.nodetype == NodeType::Source) {
            s.role = Role::Source;
            source_st = i;
        } else if (st.nodetype == NodeType::Fork || st.nodetype == NodeType::Join ||
                   st.nodetype == NodeType::Place || st.nodetype == NodeType::Transition) {
            // A Place holds tokens and a Transition moves them; neither serves,
            // so neither belongs in the service-station setup.
            s.role = Role::Synchronization;
            // A JOIN STILL REPORTS. It serves nothing, so it stays out of the
            // setup below, but it holds siblings and releases parents and the
            // result assembly must read those rows; leaving every class OFF is
            // what emitted it as an all-zero station. `off` gates the report
            // here, not admission: `admit` is never reached through a Join.
            if (st.nodetype == NodeType::Join) s.off.assign(K, false);
            // A PLACE STILL REPORTS, for the same reason a Join does: it holds
            // tokens and the result assembly has to read its rows. The marking
            // is carried in `acc.qlen` by the SPN section below, which is what
            // QN, TN and (for a queueing place) UN are read off.
            //
            // THE SERVER COUNT IS THE EMBEDDED QUEUE'S, and it doubles as the
            // utilization denominator: a c-server place reports busy/(t*c),
            // while an INF one leaves `nservers` at 1 so that busy/t is the mean
            // number in service, which is the convention LINE uses for every
            // infinite server (U == Q).
            if (st.nodetype == NodeType::Place) {
                s.off.assign(K, false);
                if (std::isfinite(st.nservers))
                    s.nservers = static_cast<std::size_t>(st.nservers + 0.5);
            }
        } else if (st.nodetype == NodeType::Delay || st.sched == SchedStrategy::INF) {
            s.role = Role::Delay;
        } else {
            s.role = Role::Queue;
            s.ps = is_ps_family(st.sched);
            s.preemptive = is_preemptive(st.sched);
            s.resume = is_preemptive_resume(st.sched);
            // The disciplines whose WaitCmp reads job.service or job.remaining.
            s.size_ordered = (st.sched == SchedStrategy::SJF ||
                              st.sched == SchedStrategy::LJF ||
                              st.sched == SchedStrategy::SRPT ||
                              st.sched == SchedStrategy::SRPTPRIO ||
                              st.sched == SchedStrategy::PSJF ||
                              st.sched == SchedStrategy::LRPT ||
                              st.sched == SchedStrategy::FSP);
            const double c = st.nservers;
            if (!(c >= 1.0) || !std::isfinite(c))
                throw InputError("SolverLDES (native engine): station '" + st.name +
                                 "' has a server count that is neither finite nor at least one");
            s.nservers = static_cast<std::size_t>(c + 0.5);
            s.cap = st.cap;
            s.classcap.assign(K, std::numeric_limits<double>::infinity());
            s.blocked_at.assign(K, 0.0);
            s.droprule.assign(K, lang::DropStrategy::DROP);
            for (std::size_t r = 0; r < K; ++r)
                if (i < sn.droprule.size() && r < sn.droprule[i].size())
                    s.droprule[r] = sn.droprule[i][r];
            for (std::size_t r = 0; r < K; ++r)
                if (i < sn.classcap.size() && r < sn.classcap[i].size())
                    s.classcap[r] = sn.classcap[i][r];
            if (st.sched == SchedStrategy::LPS) s.lps_limit = s.nservers;
            // SERVER PARALLELISM. Read unconditionally so that a station
            // declaring only ones keeps every path it had: `has_parallelism`
            // is what the seize, the release and the admission gate consult.
            s.parallelism.assign(K, 1);
            for (std::size_t r = 0; r < K && r < st.server_parallelism.size(); ++r)
                if (st.server_parallelism[r] > 1) {
                    s.parallelism[r] = st.server_parallelism[r];
                    s.has_parallelism = true;
                }
        }

        // One entry per class, neutral until a sharing station with a class
        // dependence refreshes it in `ps_reschedule`.
        s.ps_cd.assign(K, 1.0);
        s.gd_peak.assign(K, 1.0);
        for (const T& v : st.lldscaling) s.lld.push_back(num_traits<T>::to_double(v));
        // The peak capacity that normalizes this station's utilization is
        // max(c, max(alpha)) -- CTMC's own ceff, which is what makes the two
        // report the same number on a load-dependent station. Without load
        // dependence it is just c, so nothing else moves.
        s.util_peak = static_cast<double>(s.nservers);
        for (double a : s.lld) s.util_peak = std::max(s.util_peak, a);
        // CLASS DEPENDENCE beta_r(n) AND JOINT DEPENDENCE eta_i(n) ENTER THE
        // SAMPLE-PATH RATE THE SAME WAY, and a station declaring both is scaled
        // by their PRODUCT -- `initializeClassDependence` and `State.java` both
        // fold them that way. They stay separate on the struct because they
        // carry different modelling claims (beta keeps the product form, eta
        // does not), but a simulator has no use for that distinction: it needs
        // the rate in force, which is the product.
        if (st.cdscaling || st.jdscaling) {
            s.has_cd = true;
            // THE DECLARED PEAK IS THE NORMALIZER, not a peak swept out of the
            // handle. `solver_ssa_serial` and `solver_ssa_nrm_space` take the
            // PRODUCT of whichever declared peaks are present, and drop the
            // server count while doing so, because the rate in force is that
            // same product; this engine must answer with their number. A handle
            // with no declared peak is a model defect here exactly as it is
            // there -- an open class has no lattice to sweep, so a swept peak
            // would be an invented bound.
            double dep_peak = 1.0;
            const std::vector<T>* pks[2] = {&st.cdscalingpeak, &st.jdscalingpeak};
            const bool on[2] = {static_cast<bool>(st.cdscaling), static_cast<bool>(st.jdscaling)};
            const char* names[2] = {"setClassDependence", "setJointDependence"};
            for (std::size_t h = 0; h < 2; ++h) {
                if (!on[h]) continue;
                if (pks[h]->empty())
                    throw InputError(
                        std::string("SolverLDES: station '") + st.name +
                        "' declares a dependent scaling with no declared peak rate. Utilization "
                        "there is T*E[S]/peak, so pass the peak to " + names[h]);
                double m = 0.0;
                for (const T& v : *pks[h]) m = std::max(m, num_traits<T>::to_double(v));
                if (!(m > 0.0))
                    throw InputError(std::string("SolverLDES: station '") + st.name +
                                     "' declares a non-positive peak rate for " + names[h]);
                dep_peak *= m;
            }
            s.util_peak = dep_peak;
            s.cd_peak_class.assign(sn.nclasses, 1.0);
            for (std::size_t r = 0; r < sn.nclasses; ++r) {
                std::size_t cr = sn.chains.size();
                for (std::size_t c = 0; c < sn.chains.size(); ++c)
                    if (r < sn.chains[c].size() && sn.chains[c][r]) { cr = c; break; }
                for (std::size_t h = 0; h < 2; ++h) {
                    if (!on[h]) continue;
                    double m = 0.0;
                    for (std::size_t k = 0; k < sn.nclasses; ++k) {
                        const bool same = (cr < sn.chains.size()) ? (k < sn.chains[cr].size() && sn.chains[cr][k])
                                                                  : (k == r);
                        if (!same) continue;
                        const std::size_t e = pks[h]->size() > 1 ? k : 0;
                        if (e < pks[h]->size()) m = std::max(m, num_traits<T>::to_double((*pks[h])[e]));
                    }
                    s.cd_peak_class[r] *= (m > 0.0) ? m : 1.0;
                }
            }
            const auto& beta = st.cdscaling;
            const auto& eta = st.jdscaling;
            s.cd = [beta, eta](const std::vector<double>& n) {
                std::vector<T> nt(n.size());
                for (std::size_t k = 0; k < n.size(); ++k) nt[k] = num_traits<T>::from_double(n[k]);
                std::vector<double> bd, ed;
                if (beta) {
                    const std::vector<T> b = beta(nt);
                    bd.resize(b.size());
                    for (std::size_t k = 0; k < b.size(); ++k) bd[k] = num_traits<T>::to_double(b[k]);
                }
                if (eta) {
                    const std::vector<T> e = eta(nt);
                    ed.resize(e.size());
                    for (std::size_t k = 0; k < e.size(); ++k) ed[k] = num_traits<T>::to_double(e[k]);
                }
                if (bd.empty()) return ed;
                if (ed.empty()) return bd;
                // Elementwise, with scalar broadcasting: either factor may be a
                // single value shared across the classes.
                const std::size_t n2 = std::max(bd.size(), ed.size());
                std::vector<double> out(n2, 1.0);
                for (std::size_t k = 0; k < n2; ++k)
                    out[k] = bd[bd.size() > 1 ? k : 0] * ed[ed.size() > 1 ? k : 0];
                return out;
            };
        }
        if (st.sched == SchedStrategy::PAS || st.sched == SchedStrategy::OI) {
            s.pas = true;
            auto pp = sn.pasparam.find(i + 1);
            if (pp != sn.pasparam.end()) {
                if (pp->second.svc_rate_fun) {
                    const auto f = pp->second.svc_rate_fun;
                    // mu(c) TAKES 1-BASED CLASS TAGS -- it is the state
                    // encoding's own convention, the one `state.h` and
                    // `after_event_station_pas` hand it and the one
                    // `oi_rate_from_json` decodes (it drops any entry below 1).
                    // This engine's `Job::cls` is 0-based, so shift on the way
                    // in: unshifted, class 0 is invisible to mu, contributes no
                    // rate increment at any position, and its jobs pile up at
                    // the station and never complete.
                    s.pas_rate = [f](const std::vector<std::size_t>& seq) {
                        std::vector<std::size_t> tags(seq.size());
                        for (std::size_t k = 0; k < seq.size(); ++k) tags[k] = seq[k] + 1;
                        return num_traits<T>::to_double(f(tags));
                    };
                }
                s.pas_swap = pp->second.swap_graph;
            }
            if (!s.pas_rate)
                throw InputError("SolverLDES (native engine): station '" + st.name +
                                 "' is a pass-and-swap station with no service rate function");
        }
        if (st.sched == SchedStrategy::POLLING) {
            s.polling = true;
            const auto pp = sn.effective_polling(i + 1);
            s.poll_type = pp.ptype;
            s.poll_k = (pp.pk >= 1) ? pp.pk : 1;
            s.poll_budget = (s.poll_type == lang::PollingType::EXHAUSTIVE)
                                ? std::numeric_limits<std::size_t>::max()
                                : ((s.poll_type == lang::PollingType::KLIMITED) ? s.poll_k : 1);
            s.poll_parked = true;
            s.switchover.resize(K);
            s.has_switchover.assign(K, false);
            for (std::size_t r = 0; r < K && r < pp.switchover.size(); ++r)
                if (!pp.switchover[r].disabled &&
                    num_traits<T>::to_double(pp.switchover[r].mean) > 0.0) {
                    s.switchover[r] = Sampler(pp.switchover[r],
                                              "the switchover of station '" + st.name +
                                                  "', class '" + sn.classes[r].name + "'");
                    s.has_switchover[r] = true;
                }
            // ---- the polling extensions (Solver_ssj.initializePollingExtensions)
            const bool ptab = !pp.table.empty();
            const bool pld = pp.order != lang::PollingOrder::CYCLIC;
            if (ptab || pld || pp.timer_scope != lang::PollingTimer::NONE) {
                const std::string at = "SolverLDES (native engine): polling station '" + st.name + "'";
                s.poll_ext = true;
                s.poll_order = pp.order;
                s.poll_timer = pp.timer_scope;
                s.poll_preempt = pp.timer_preempt;
                s.poll_polled = sn.polling_polled(i + 1);
                s.poll_polled.resize(K, false);
                if (ptab && pld)
                    throw InputError(ErrorKind{"Model"}, at + ": a polling table cannot be combined with a "
                                                              "load-dependent polling order.");
                std::vector<const lang::Distrib<T>*> legd;
                if (ptab) {
                    std::vector<bool> listed(K, false);
                    for (std::size_t p = 0; p < pp.table.size(); ++p) {
                        const std::size_t c = pp.table[p] - 1;
                        if (pp.table[p] < 1 || c >= K || !s.poll_polled[c])
                            throw InputError(ErrorKind{"Model"},
                                             at + ": the polling table lists a class that is not served there.");
                        listed[c] = true;
                        s.poll_ring.push_back(c);
                        const lang::Distrib<T>* d = nullptr;
                        if (p < pp.table_sw.size() && !pp.table_sw[p].disabled)
                            d = &pp.table_sw[p];
                        else if (c < pp.switchover.size())
                            d = &pp.switchover[c];
                        legd.push_back(d);
                    }
                    for (std::size_t c = 0; c < K; ++c)
                        if (s.poll_polled[c] && !listed[c])
                            throw InputError(ErrorKind{"Model"}, at + ": the polling table must list every class "
                                                                      "served there at least once.");
                } else if (pld) {
                    // positions are the classes; the leg out of buffer c is
                    // class c's switchover, paid only when the server moves away
                    for (std::size_t c = 0; c < K; ++c) {
                        s.poll_ring.push_back(c);
                        legd.push_back((s.poll_polled[c] && c < pp.switchover.size()) ? &pp.switchover[c]
                                                                                      : nullptr);
                    }
                } else {
                    for (std::size_t c = 0; c < K; ++c)
                        if (s.poll_polled[c]) {
                            s.poll_ring.push_back(c);
                            legd.push_back(c < pp.switchover.size() ? &pp.switchover[c] : nullptr);
                        }
                }
                if (s.poll_ring.empty())
                    throw InputError(ErrorKind{"Model"}, at + " serves no class.");
                s.poll_leg.resize(s.poll_ring.size());
                s.poll_has_leg.assign(s.poll_ring.size(), false);
                bool any_timed_leg = false;
                for (std::size_t p = 0; p < legd.size(); ++p) {
                    const lang::Distrib<T>* d = legd[p];
                    if (d == nullptr || d->disabled || d->type == lang::ProcessType::IMMEDIATE ||
                        d->type == lang::ProcessType::DISABLED)
                        continue;
                    const double mean = num_traits<T>::to_double(d->mean);
                    if (!(mean > 0.0) || !std::isfinite(mean)) continue;
                    s.poll_leg[p] = Sampler(*d, "the switchover out of polling position " +
                                                    std::to_string(p + 1) + " of station '" + st.name + "'");
                    s.poll_has_leg[p] = true;
                    any_timed_leg = true;
                }
                s.poll_pos = 0;
                if (pld) {
                    for (std::size_t c = 0; c < K; ++c)
                        if (s.poll_polled[c]) {
                            s.poll_pos = c;
                            break;
                        }
                }
                s.poll_at = s.poll_ring[s.poll_pos];
                if (pp.order == lang::PollingOrder::THRESHOLD) {
                    const std::size_t c = pp.order_class;  // 1-based
                    if (c < 1 || c > K || !s.poll_polled[c - 1])
                        throw InputError(ErrorKind{"Model"}, at + ": the THRESHOLD polling order names a class "
                                                                  "that is not served there.");
                    s.poll_thr_class = c - 1;
                    s.poll_thr_l = pp.order_threshold;
                }
                s.poll_tlaw.resize(K);
                s.poll_has_tlaw.assign(K, false);
                s.poll_trt.assign(K, 0.0);
                if (pp.timer_scope != lang::PollingTimer::NONE) {
                    for (std::size_t c = 0; c < K; ++c) {
                        if (!s.poll_polled[c]) continue;
                        if (c >= pp.timer.size() || pp.timer[c].disabled ||
                            pp.timer[c].type == lang::ProcessType::DISABLED)
                            throw InputError(ErrorKind{"Model"}, at + " declares a visit timer without a law for "
                                                                      "class '" + sn.classes[c].name + "'.");
                        const lang::Distrib<T>& td = pp.timer[c];
                        const double mean = num_traits<T>::to_double(td.mean);
                        // Det and every other positive law are sampled as they are
                        if (td.type != lang::ProcessType::IMMEDIATE && mean > 0.0 && std::isfinite(mean)) {
                            s.poll_tlaw[c] = Sampler(td, "the polling timer of station '" + st.name +
                                                             "', class '" + sn.classes[c].name + "'");
                            s.poll_has_tlaw[c] = true;
                        }
                    }
                    if (pp.timer_scope == lang::PollingTimer::GLOBAL) {
                        if (pld)
                            throw InputError(ErrorKind{"Model"},
                                             at + ": a GLOBAL (timed-token) polling timer needs a fixed visit "
                                                  "order; it cannot be combined with a load-dependent polling order.");
                        if (!any_timed_leg)
                            throw InputError(ErrorKind{"Model"},
                                             at + ": a GLOBAL (timed-token) polling timer needs at least one timed "
                                                  "switchover: with zero walk times the token would rotate in zero "
                                                  "time.");
                        // the rotation timers run from t = 0; they are drawn at the
                        // first arrival of the token (poll_trt_ready), when the
                        // station's stream exists, and that draw is from t = 0
                    }
                }
            }
        }
        if (st.sched == SchedStrategy::RR) {
            s.rr = true;
            s.rr_quantum.resize(K);
            for (std::size_t r = 0; r < K && r < st.quantum.size(); ++r)
                s.rr_quantum[r] = Sampler(st.quantum[r], "the quantum of station '" + st.name +
                                                             "', class '" + sn.classes[r].name + "'");
        }
        s.retrial.resize(K);
        s.has_retrial.assign(K, false);
        s.max_attempts.assign(K, 0);
        s.retrial_policy.assign(K, 1);
        s.const_pending.assign(K, false);
        s.orbit.assign(K, std::deque<Job>());
        s.orbit_abandon.resize(K);
        s.has_orbit_abandon.assign(K, false);
        s.orbit_size.assign(K, 0.0);
        s.tot_orbit.assign(K, 0.0);
        s.retried.assign(K, 0.0);
        s.retrial_lost.assign(K, 0.0);
        {
            auto rp = sn.retrialparam.find(i + 1);
            if (rp != sn.retrialparam.end())
                for (std::size_t r = 0; r < K && r < rp->second.retrial_proc.size(); ++r)
                    if (!rp->second.retrial_proc[r].disabled) {
                        s.retrial[r] = Sampler(rp->second.retrial_proc[r],
                                               "the retrial process of station '" + st.name +
                                                   "', class '" + sn.classes[r].name + "'");
                        s.has_retrial[r] = true;
                        if (r < rp->second.max_attempts.size())
                            s.max_attempts[r] = rp->second.max_attempts[r];
                        if (r < rp->second.policy.size())
                            s.retrial_policy[r] = rp->second.policy[r];
                        if (r < st.orbit_impatience.size() && !st.orbit_impatience[r].disabled) {
                            s.orbit_abandon[r] = Sampler(st.orbit_impatience[r],
                                                         "the orbit impatience of station '" + st.name +
                                                             "', class '" + sn.classes[r].name + "'");
                            s.has_orbit_abandon[r] = true;
                        }
                    }
        }
        s.patience.resize(K);
        s.has_patience.assign(K, false);
        s.balk.assign(K, std::vector<StationState::BalkRule>());
        for (std::size_t r = 0; r < K; ++r) {
            if (r < st.impatience.size() && st.impatience[r] == lang::ImpatienceType::RENEGING &&
                r < st.patience.size() && !st.patience[r].disabled) {
                s.patience[r] = Sampler(st.patience[r], "the patience of station '" + st.name +
                                                            "', class '" + sn.classes[r].name + "'");
                s.has_patience[r] = true;
            }
            // ALL THREE STRATEGIES READ THE SAME TABLE, as in the Java engine
            // (Solver_ssj.shouldBalk), which never consults the strategy: the
            // model layer stores EXPECTED_WAIT and COMBINED thresholds in JOBS,
            // {minJobs, maxJobs, probability}, and carries no wait parameter.
            if (r < st.balking.size() &&
                st.balking[r].strategy != lang::BalkingStrategy::NONE) {
                for (const auto& th : st.balking[r].thresholds) {
                    StationState::BalkRule br;
                    br.min_jobs = th.min_jobs;
                    br.max_jobs = th.max_jobs;
                    br.probability = num_traits<T>::to_double(th.probability);
                    s.balk[r].push_back(br);
                }
            }
        }

        {
            auto sp = sn.setupparam.find(i + 1);
            if (sp != sn.setupparam.end()) {
                // A law of ZERO mean (Det(0), Immediate) gets no sampler, as the
                // reference builds no generator for one. A zero SETUP is a cold
                // start that costs nothing, so the class never powers a server
                // down; a zero DELAY-OFF is not the absence of the window but a
                // window of length zero: the server shuts down the instant it
                // empties, so every busy period starts cold.
                auto zero_mean = [](const lang::Distrib<T>& d) -> bool {
                    if (d.type == lang::ProcessType::IMMEDIATE) return true;
                    if (d.type == lang::ProcessType::DET || d.type == lang::ProcessType::EXP)
                        return !(num_traits<T>::to_double(d.mean) > 0.0);
                    return false;
                };
                const qn::SetupDelayOffParam<T>& P = sp->second;
                s.setup_law.assign(K, Sampler());
                s.has_setup_law.assign(K, false);
                s.doff_law.assign(K, Sampler());
                s.has_doff_law.assign(K, false);
                s.doff_zero.assign(K, false);
                for (std::size_t r = 0; r < K; ++r) {
                    const std::string at = "class '" + sn.classes[r].name + "' at station '" + st.name + "'";
                    if (r < P.setup.size() && !P.setup[r].disabled) {
                        s.has_setup = true;
                        if (!zero_mean(P.setup[r])) {
                            s.setup_law[r] = Sampler(P.setup[r], "the setup time of " + at);
                            s.has_setup_law[r] = true;
                        }
                    }
                    if (r < P.delayoff.size() && !P.delayoff[r].disabled) {
                        if (zero_mean(P.delayoff[r])) {
                            s.doff_zero[r] = true;
                        } else {
                            s.doff_law[r] = Sampler(P.delayoff[r], "the delay-off time of " + at);
                            s.has_doff_law[r] = true;
                        }
                    }
                }
            }
        }
        {
            typename std::map<std::size_t, qn::BreakdownParam<T> >::const_iterator bp =
                sn.breakdownparam.find(i + 1);
            if (bp != sn.breakdownparam.end()) {
                s.has_breakdown = true;
                s.up = true;
                s.failure_time =
                    Sampler(bp->second.failure, "the failure time of station '" + st.name + "'");
                s.repair_time =
                    Sampler(bp->second.repair, "the repair time of station '" + st.name + "'");
                s.down_scale.assign(K, 0.0);
                s.down_rate_raw.assign(K, 0.0);
                for (std::size_t r = 0; r < K && r < bp->second.down_service_rates.size(); ++r)
                    s.down_rate_raw[r] = num_traits<T>::to_double(bp->second.down_service_rates[r]);
            }
        }
        // A BREAKDOWN IS A STATE-DEPENDENT RATE, so it reuses sd_advance /
        // sd_reschedule rather than growing a second freeze-and-retime path.
        s.state_dependent = (!s.lld.empty() || s.has_cd || s.has_breakdown);

        s.svc.resize(K);
        if (s.role == Role::Synchronization) continue;
        for (std::size_t r = 0; r < K; ++r) {
            s.off[r] = sn.disabled[i][r];
            if (s.off[r]) continue;
            const std::string where = "station '" + st.name + "', class '" + sn.classes[r].name + "'";
            s.svc[r] = Sampler(sn.service[i][r], where);
            s.class_mean[r] = s.svc[r].mean();
            if (!(s.class_mean[r] > 0.0))
                throw InputError("SolverLDES (native engine): " + where +
                                 " has a non-positive mean service time");
        }

        // ---- bulk service (BMSP) ----------------------------------------------
        //
        // Detected from the PROCESS, not from a flag: a BMAP or BMMAPt assigned as a
        // service process IS a batch Markovian service process. Every guard below is
        // the Java engine's, refused by name rather than answered wrongly -- before
        // this arm existed the batch blocks were read and never consulted, so a bulk
        // server was simulated as an ordinary one completing one job per firing.
        // A SOURCE's `service` column holds its ARRIVAL processes, so a batch family
        // there is a batch ARRIVAL and has nothing to do with bulk service.
        if (s.role != Role::Source) {
            std::size_t nbatch = 0, enabled = 0, bcls = K;
            for (std::size_t r = 0; r < K; ++r) {
                if (s.off[r]) continue;
                ++enabled;
                if (lang::process_is_batch(sn.service[i][r].type)) {
                    ++nbatch;
                    bcls = r;
                }
            }
            if (nbatch > 0) {
                const std::string fam = lang::process_to_text(sn.service[i][bcls].type);
                const std::string at = fam + " service (BMSP) at station '" + st.name + "'";
                if (s.role == Role::Delay)
                    throw UnsupportedError(ErrorKind{"BMAP"}, "SolverLDES (native engine): " + at +
                                           " is not supported at an infinite-server station; "
                                           "batch service requires a single-server FCFS queue");
                if (s.nservers != 1)
                    throw UnsupportedError(ErrorKind{"BMAP"}, "SolverLDES (native engine): " + at +
                                           " requires a single server; multiserver bulk service "
                                           "is not supported");
                if (s.sched != lang::SchedStrategy::FCFS)
                    throw UnsupportedError(ErrorKind{"BMAP"}, "SolverLDES (native engine): " + at +
                                           " requires FCFS scheduling");
                if (enabled != 1)
                    throw UnsupportedError(ErrorKind{"BMAP"}, "SolverLDES (native engine): " + at +
                                           " requires exactly one job class; multiclass bulk "
                                           "service is not supported");
                if (s.pas || s.preemptive || s.polling)
                    throw UnsupportedError(ErrorKind{"BMAP"}, "SolverLDES (native engine): " + at +
                                           " is incompatible with PAS/preemptive/polling "
                                           "scheduling");
                if (s.has_setup)
                    throw UnsupportedError(ErrorKind{"BMAP"}, "SolverLDES (native engine): " + at +
                                           " is incompatible with server setup/delayoff");
                if (s.state_dependent)
                    throw UnsupportedError(ErrorKind{"BMAP"}, "SolverLDES (native engine): " + at +
                                           " is not supported with load or class dependence or "
                                           "breakdowns: the rate rescaling cannot be applied to "
                                           "a firing clock armed at the instant the station "
                                           "became busy");
                if (!st.server_types.empty())
                    throw UnsupportedError(ErrorKind{"BMAP"}, "SolverLDES (native engine): " + at +
                                           " is not supported with heterogeneous server types; a "
                                           "bulk server is a single server by construction");
                s.bmsp = true;
                s.bmsp_cls = bcls;
                s.bmsp_pending = 1;
            }
        }

        // ---- heterogeneous server pools ---------------------------------------
        //
        // The pools REPLACE the flat server bank rather than sitting beside it:
        // `nservers` becomes their total, so every slot loop below is already
        // over the right range and only the CHOICE of slot has to learn about
        // compatibility. A pool that declares no law of its own for a class
        // serves it at the station's class-level default, which is what the
        // reference's `generateHeteroServiceTime` falls back to.
        if (!st.server_types.empty()) {
            // A per-pool law has no operational-time branch, so an NHPP service
            // here would be drawn as a wall duration and silently mistimed. The
            // reference refuses the same pairing (`assertScheduleServiceSupported`).
            for (std::size_t k = 0; k < K; ++k)
                if (!s.off[k] && s.svc[k].type() == lang::ProcessType::NHPP)
                    throw UnsupportedError(ErrorKind{"NHPP"},
                        "SolverLDES (native engine): NHPP service is not supported at station '" +
                        sn.stations[i].name + "' for class '" + sn.classes[k].name +
                        "' with heterogeneous server types; use homogeneous servers, for "
                        "which mu(t) is supported under any scheduling discipline");
            const std::size_t nT = st.server_types.size();
            s.has_pools = true;
            s.hetero_policy = st.hetero_policy;
            s.type_count.assign(nT, 0);
            s.type_first.assign(nT, 0);
            s.type_compat.assign(nT, std::vector<bool>(K, true));
            s.type_svc.assign(nT, std::vector<Sampler>(K));
            s.type_has_svc.assign(nT, std::vector<bool>(K, false));
            s.type_rate.assign(nT, std::vector<double>(K, 0.0));
            std::size_t total = 0;
            for (std::size_t t = 0; t < nT; ++t) {
                const typename qn::Station<T>::ServerType& pt = st.server_types[t];
                const double c = pt.count;
                if (!(c >= 1.0))
                    throw InputError("SolverLDES (native engine): station '" + st.name +
                                     "' declares server pool '" + pt.name +
                                     "' with fewer than one server");
                s.type_first[t] = total;
                s.type_count[t] = static_cast<std::size_t>(c + 0.5);
                total += s.type_count[t];
                for (std::size_t r = 0; r < K; ++r) {
                    // An empty compatibility row means every class, as the
                    // struct documents; a short one is padded the same way.
                    s.type_compat[t][r] = pt.compatible.empty() || r >= pt.compatible.size()
                                              ? true
                                              : pt.compatible[r];
                    if (s.off[r]) s.type_compat[t][r] = false;
                    if (r < pt.service.size() && !pt.service[r].disabled) {
                        const std::string where = "station '" + st.name + "', pool '" + pt.name +
                                                  "', class '" + sn.classes[r].name + "'";
                        s.type_svc[t][r] = Sampler(pt.service[r], where);
                        s.type_has_svc[t][r] = true;
                        const double mu = s.type_svc[t][r].mean();
                        if (!(mu > 0.0))
                            throw InputError("SolverLDES (native engine): " + where +
                                             " has a non-positive mean service time");
                        s.type_rate[t][r] = 1.0 / mu;
                    } else if (!s.off[r]) {
                        s.type_rate[t][r] =
                            (s.class_mean[r] > 0.0) ? 1.0 / s.class_mean[r] : 0.0;
                    }
                }
            }
            for (std::size_t r = 0; r < K; ++r) {
                if (s.off[r]) continue;
                bool served = false;
                for (std::size_t t = 0; t < nT && !served; ++t) served = s.type_compat[t][r];
                if (!served)
                    throw InputError("SolverLDES (native engine): station '" + st.name +
                                     "' declares no server pool compatible with class '" +
                                     sn.classes[r].name +
                                     "', so a job of that class would wait forever");
            }
            // The pools ARE the server bank. A declared `nservers` that
            // disagrees is the flattened view of the same pools, and taking it
            // instead would serve more or fewer jobs at once than declared.
            s.nservers = total;
            s.util_peak = static_cast<double>(total);
            if (s.sched == lang::SchedStrategy::LPS) s.lps_limit = total;
            s.server_type.assign(total, 0);
            for (std::size_t t = 0; t < nT; ++t)
                for (std::size_t j = 0; j < s.type_count[t]; ++j)
                    s.server_type[s.type_first[t] + j] = t;
            s.type_order.resize(nT);
            for (std::size_t t = 0; t < nT; ++t) s.type_order[t] = t;
            // ALFS: fewest compatible classes first, ties by declaration order,
            // so the least flexible pool is spent before the more flexible one.
            s.alfs_order = s.type_order;
            std::stable_sort(s.alfs_order.begin(), s.alfs_order.end(),
                             [&](std::size_t a, std::size_t b) {
                                 std::size_t ca = 0, cb = 0;
                                 for (std::size_t r = 0; r < K; ++r) {
                                     if (s.type_compat[a][r]) ++ca;
                                     if (s.type_compat[b][r]) ++cb;
                                 }
                                 return ca < cb;
                             });
        }
        // THE DEGRADED RATE BECOMES A MULTIPLIER, and it can only be formed
        // here, once the mean service time of each class is known: the wire
        // carries an ABSOLUTE rate while the engine's state-dependent path
        // takes a factor on the nominal one.
        if (s.has_breakdown) {
            s.down_scale.assign(K, 0.0);
            for (std::size_t r = 0; r < K; ++r) {
                if (s.off[r] || !(s.class_mean[r] > 0.0)) continue;
                if (r < s.down_rate_raw.size() && s.down_rate_raw[r] > 0.0)
                    s.down_scale[r] = s.down_rate_raw[r] * s.class_mean[r];
            }
        }
        if (!s.ps) {
            s.cmp.sched = s.sched;
            s.cmp.class_mean = &s.class_mean;
            if (s.role == Role::Queue) {
                s.server.assign(s.nservers, Job());
                s.server_busy.assign(s.nservers, false);
                s.server_start.assign(s.nservers, 0.0);
                s.server_tag.assign(s.nservers, 0);
                s.server_blocked.assign(s.nservers, false);
                s.server_held.assign(s.nservers, false);
                s.held_cls.assign(s.nservers, 0);
                s.blocked_job.assign(s.nservers, Job());
                s.blocked_dest.assign(s.nservers, 0);
                s.blocked_dest_cls.assign(s.nservers, 0);
                if (s.has_parallelism) s.held_extra.assign(s.nservers, std::vector<std::size_t>());
                if (s.rr) s.rr_qtag.assign(s.nservers, 0);
                // Every server starts ACTIVE, as the reference's do: the first
                // busy period of a run pays no setup.
                if (s.has_setup) {
                    s.power.assign(s.nservers, PW_ACTIVE);
                    s.power_tag.assign(s.nservers, 0);
                }
            }
        }
    }

    // ---- setup / delay-off: a station of interchangeable FCFS-family servers ----
    //
    // The power states live on the SERVER SLOTS, as the reference's do, so a
    // station with no bank of slots to power up and down -- a sharing
    // discipline, a pass-and-swap or polling controller -- has nothing for a
    // setup to act on. The reference takes the setup path only in its
    // non-preemptive slot arrival and would silently ignore the declaration
    // under a preemptive discipline too; all of these are refused by name.
    for (std::size_t i = 0; i < M; ++i) {
        const StationState& s = S[i];
        if (!s.has_setup) continue;
        if (s.role != Role::Queue || s.ps || s.pas || s.polling || s.preemptive)
            throw UnsupportedError(ErrorKind{"SetupDelayOff"},
                                   "SolverLDES (native engine): station '" + sn.stations[i].name +
                                       "' declares a setup/delay-off but serves under " +
                                       lang::sched_to_text(s.sched) +
                                       "; setup is simulated per server at a queue with a bank of "
                                       "FCFS-family server slots");
    }

    // ---- server parallelism: what a station must be for a job to seize n ----
    //
    // Every refusal below is the reference engine's `initializeServerParallelism`,
    // named rather than answered wrongly. What they have in common is that the
    // station has no BANK OF INTERCHANGEABLE SLOTS to take n of: an infinite
    // server never makes a job wait for one, a sharing discipline hands out
    // fractions of its whole capacity instead of slots, a polling or
    // pass-and-swap controller picks the server itself, a bulk server has only a
    // station-level firing clock, a heterogeneous pool binds a job to the one
    // type whose law serves it, and a setup station powers its slots up one at a
    // time so "n free at once" is not a state it passes through.
    for (std::size_t i = 0; i < M; ++i) {
        const auto& st = sn.stations[i];
        std::size_t maxpar = 1;
        for (std::size_t r = 0; r < st.server_parallelism.size(); ++r)
            maxpar = std::max(maxpar, st.server_parallelism[r]);
        if (maxpar <= 1) continue;
        StationState& s = S[i];
        const std::string where = std::string("SolverLDES (native engine): station '") +
                                  st.name + "' declares server parallelism";
        if (s.role != Role::Queue)
            throw UnsupportedError(ErrorKind{"ServerParallelism"}, where + " at an infinite server, which never makes a job "
                                           "wait for a slot; drop the declaration or give the "
                                           "station a finite server count");
        if (s.ps)
            throw UnsupportedError(ErrorKind{"ServerParallelism"}, where + " under " + std::string(lang::sched_to_text(s.sched)) +
                                   ", which shares its whole capacity rather than handing out "
                                   "slots, so a job cannot hold n of them; use a queueing "
                                   "discipline, or a class weight to slow the class down");
        if (s.polling || s.pas)
            throw UnsupportedError(ErrorKind{"ServerParallelism"}, where + " under " + std::string(lang::sched_to_text(s.sched)) +
                                   ", whose controller picks the server itself and has no pool "
                                   "to seize n slots from");
        if (s.bmsp)
            throw UnsupportedError(ErrorKind{"ServerParallelism"}, where + " at a bulk (BMSP) server, which has only a "
                                           "station-level firing clock and no per-job server "
                                           "to seize");
        if (s.has_pools)
            throw UnsupportedError(ErrorKind{"ServerParallelism"}, where + " together with heterogeneous server pools: a job is "
                                           "served at the law of the one pool it occupies, which "
                                           "n servers of mixed types cannot express");
        if (s.has_setup)
            throw UnsupportedError(ErrorKind{"ServerParallelism"}, where + " together with setup/delayoff: the slots of such a "
                                           "station power up one at a time, so 'n free at once' "
                                           "is not a state it passes through");
        if (maxpar > s.nservers)
            throw InputError(where + " of " + std::to_string(maxpar) + " above its " +
                             std::to_string(s.nservers) + " servers, so the job could never "
                             "enter service");
    }

    // ---- global (Whittle) dependence ----------------------------------------
    /**
     * `sn.gdscaling`: ONE handle phi(n), read at the FULL (nstations x nclasses)
     * population, that multiplies every station's service rate at once.
     *
     * It is not a station's own state dependence under another name. A job
     * moving ANYWHERE changes the rate EVERYWHERE, so the four advance and
     * reschedule calls fan out over the whole network instead of touching the
     * station that moved. That fan-out is cheap here precisely because this
     * engine rescales RESIDUAL WORK rather than resampling: repeating a
     * reschedule burns no variate and lands on the same completion instant, so
     * it is idempotent in a way the reference engine's cancel-and-redraw is not.
     */
    const bool has_gd = static_cast<bool>(sn.gdscaling);
    std::vector<std::vector<double> > gd_cache(M, std::vector<double>(K, 1.0));
    if (has_gd) {
        if (sn.gdscalingpeak.size() < M * K)
            throw InputError(
                "SolverLDES (native engine): a global dependence requires an explicit peak rate, "
                "because utilization under it is reported as T*E[S]/peak; pass one to "
                "setGlobalDependence");
        for (std::size_t i = 0; i < M; ++i) {
            StationState& s = S[i];
            const std::string& nm = sn.stations[i].name;
            if (s.bmsp)
                throw UnsupportedError(ErrorKind{"GlobalDependence"},
                    "SolverLDES (native engine): station '" + nm +
                    "' is a bulk (BMSP) server under a global dependence, which holds only a "
                    "station-level firing clock and no per-job residual work to rescale");
            if (s.pas)
                throw UnsupportedError(ErrorKind{"GlobalDependence"},
                    "SolverLDES (native engine): station '" + nm +
                    "' is a pass-and-swap station under a global dependence, whose single "
                    "aggregate clock is armed from its own list and carries no residual work "
                    "to rescale");
            for (std::size_t r = 0; r < K; ++r) {
                const double pk = num_traits<T>::to_double(sn.gdscalingpeak[i * K + r]);
                if (!(pk > 0.0) || !std::isfinite(pk))
                    throw InputError("SolverLDES (native engine): the global dependence declares "
                                     "a peak rate that is not finite and positive at station '" +
                                     nm + "'");
                s.gd_peak[r] = pk;
            }
            // Its rate is now a function of the whole population, so it has to
            // be re-timed at every change -- which is what `state_dependent`
            // means and is why a global dependence needs no flag of its own on
            // the buffered path.
            if (s.role == Role::Queue) s.state_dependent = true;
        }
    }

    /**
     * RE-TIMING UNDER A STATE-DEPENDENT RATE RESCALES THE RESIDUAL WORK, at the
     * station whose rate changed and nowhere else (decided 2026-11-14, for
     * load, class, joint and global dependence alike). Each in-service job keeps
     * its remaining work and its completion is re-timed by old_rate/new_rate.
     * That is the time change CTMC and MATLAB apply when they scale the phase
     * rates of a PH service by phi(n), so it is the reference law for any
     * phase-type service, and for exponential service it equals the former
     * cancel-and-resample in law. The Java engine is being moved to the same
     * mechanism in `Solver_ssj.java`.
     *
     * The service requirement is drawn when a server TAKES the job wherever
     * the reference draws it there (`serviceTimeOnServer`).
     */
    for (std::size_t i = 0; i < M; ++i) {
        StationState& s = S[i];
        s.draw_at_start = s.role == Role::Queue && !s.ps && !s.pas && !s.preemptive &&
                          !s.polling && !s.rr && !s.bmsp && !s.size_ordered;
    }

    // ---- routing, resolved once per (station, class) -----------------------
    // A Router, a ClassSwitch and a Logger are not stations. `Peff` is a
    // NODE-level matrix and keeps them, so they appear as destinations here and
    // `deliver` walks through them in one instant; a destination that is none of
    // those and none of Source/Queue/Delay/Sink/Fork/Join/Cache/Place/Transition
    // is a node this engine must not guess at.
    const std::size_t nnodes = sn.nof_nodes();
    std::vector<std::size_t> node_to_station(nnodes + 1, M);
    for (std::size_t i = 0; i < M; ++i) node_to_station[sn.station_to_node[i]] = i;

    /**
     * ROUTING IS RESOLVED OVER NODES, not over stations.
     *
     * A Router, a ClassSwitch and a Logger appear here as destinations: the
     * stochastic complement that removes them lives in `rt`, not in the
     * NODE-level `Peff` this table is read off. They hold nothing, so `deliver`
     * walks straight through them. A FORK and a JOIN are different again: they
     * are stateful, they change the NUMBER of jobs in flight, and no stochastic
     * complement can express that, so `deliver` replicates at a Fork and
     * synchronizes at a Join.
     */
    std::vector<std::vector<std::vector<RouteDest>>> nroute(
        nnodes + 1, std::vector<std::vector<RouteDest>>(K));
    /**
     * The dispatcher each (node, class) declares, and its round-robin pointer.
     *
     * The pointer is per (node, class) and NOT per destination: a round-robin
     * dispatcher hands out its outgoing links in turn, and one counter per link
     * would let two classes at the same node walk the cycle independently and
     * both start at the head.
     */
    std::vector<std::vector<lang::RoutingStrategy>> node_routing(
        nnodes + 1, std::vector<lang::RoutingStrategy>(K, lang::RoutingStrategy::PROB));
    std::vector<std::vector<std::size_t>> rr_counter(nnodes + 1, std::vector<std::size_t>(K, 0));
    for (std::size_t inode = 1; inode <= nnodes; ++inode)
        for (std::size_t r = 0; r < K; ++r)
            if (sn.nodes[inode - 1].routing.size() > r)
                node_routing[inode][r] = sn.nodes[inode - 1].routing[r];
    for (std::size_t inode = 1; inode <= nnodes; ++inode) {
        // THE SINK HAS NO OUTGOING PATH. The refresh writes a Sink -> Source
        // closure into the effective routing so the visit ratios of an open
        // model have a cycle to solve on; it is bookkeeping, not a route a job
        // takes. Reading it as one sends every departing job back to the
        // Source. The station-level table never saw it because the Sink is not
        // a station.
        if (sn.nodes[inode - 1].nodetype == NodeType::Sink) continue;
        // A PETRI NET DOES NOT ROUTE. Its arcs declare the structure, but the
        // tokens move by the enabling and firing matrices of the transitions,
        // so walking the routing here would move them twice.
        if (sn.nodes[inode - 1].nodetype == NodeType::Place ||
            sn.nodes[inode - 1].nodetype == NodeType::Transition)
            continue;
        for (std::size_t r = 0; r < K; ++r) {
            // ASCENDING NODE INDEX in the outer loop: this is the order the
            // round-robin pointer walks, and it is the reference's order.
            for (std::size_t j = 1; j <= nnodes; ++j) {
                RouteDest d;
                d.node = j;
                d.sink = (sn.nodes[j - 1].nodetype == NodeType::Sink);
                d.station = node_to_station[j];
                for (std::size_t s2 = 0; s2 < K; ++s2) {
                    const double p = num_traits<T>::to_double(sn.route_eff(r + 1, s2 + 1, inode, j));
                    if (!(p > 0.0)) continue;
                    d.mass += p;
                    d.cls.push_back(std::make_pair(s2, p));
                }
                if (d.cls.empty()) continue;
                // A Fork, a Join and a Cache are STATEFUL and hold jobs; a
                // ClassSwitch, a Router and a Logger do not and are walked
                // through in one step by `deliver`. Neither kind is folded away
                // by the refresh -- `Peff` is a NODE-level matrix and keeps
                // every intermediate hop -- so both must be reachable here.
                // Anything else is a node this engine would have to guess at.
                if (!d.sink && d.station >= M && sn.nodes[j - 1].nodetype != NodeType::Fork &&
                    sn.nodes[j - 1].nodetype != NodeType::Join &&
                    sn.nodes[j - 1].nodetype != NodeType::Cache &&
                    sn.nodes[j - 1].nodetype != NodeType::ClassSwitch &&
                    sn.nodes[j - 1].nodetype != NodeType::Router &&
                    sn.nodes[j - 1].nodetype != NodeType::Logger &&
                    sn.nodes[j - 1].nodetype != NodeType::Place &&
                    sn.nodes[j - 1].nodetype != NodeType::Transition)
                    throw UnsupportedError(ErrorKind{"RoutingStrategy"},
                        "SolverLDES (native engine): the routing crosses node '" +
                        sn.nodes[j - 1].name +
                        "', which the refresh did not fold into the station-to-station "
                        "routing");
                if (d.station < M && S[d.station].role == Role::Source)
                    throw InputError("SolverLDES (native engine): the routing sends a "
                                     "job back into the Source");
                nroute[inode][r].push_back(d);
            }
        }
    }

    // ---- fork and join --------------------------------------------------------
    // A Fork replicates the arriving job onto every outgoing edge; a Join holds
    // the siblings until the strategy is satisfied and releases ONE job. The
    // pair is matched by `sn.fj`, so a Fork with no Join is a model whose
    // siblings never recombine and is refused rather than run.
    std::vector<int> join_of_fork(nnodes + 1, -1);
    std::vector<bool> is_fork(nnodes + 1, false), is_join(nnodes + 1, false);
    for (const auto& fjp : sn.fj) {
        if (fjp.first > nnodes || fjp.second > nnodes) continue;
        is_fork[fjp.first] = true;
        is_join[fjp.second] = true;
        join_of_fork[fjp.first] = static_cast<int>(fjp.second);
    }
    // Whether a class routes into a Join ANYWHERE: it decides whether a phase-2
    // continuation of that class inherits the trigger's fork identity.
    std::vector<bool> spawn_joins_at(K, false);
    for (std::size_t inode = 1; inode <= nnodes; ++inode)
        for (std::size_t r = 0; r < K; ++r)
            for (const RouteDest& d : nroute[inode][r])
                if (d.node >= 1 && d.node <= nnodes &&
                    sn.nodes[d.node - 1].nodetype == NodeType::Join)
                    for (std::size_t c = 0; c < d.cls.size(); ++c)
                        spawn_joins_at[d.cls[c].first] = true;
    for (std::size_t nd = 1; nd <= nnodes; ++nd) {
        if (sn.nodes[nd - 1].nodetype == NodeType::Fork && !is_fork[nd])
            throw InputError("SolverLDES (native engine): Fork node '" + sn.nodes[nd - 1].name +
                             "' has no matching Join");
        if (sn.nodes[nd - 1].nodetype == NodeType::Join && !is_join[nd])
            throw InputError("SolverLDES (native engine): Join node '" + sn.nodes[nd - 1].name +
                             "' closes no Fork");
    }

    /**
     * One forked parent awaiting its siblings.
     *
     * `required` is fixed at FORK time, not at join time: the quorum is a
     * fraction of the siblings THIS fork produced, and a Join shared by two
     * forks of different fan-out would otherwise apply one fork's count to the
     * other's siblings.
     */
    struct ForkSync {
        std::size_t cls = 0;
        double t_sys = 0.0;
        int sys_cls = -1;  ///< Job::sys_cls of the parent
        int total = 0;
        int required = 0;
        /**
         * (class, instant) of every sibling this parent has parked at the Join.
         *
         * Held PER PARENT, not per Join: the Join's queue length must fall by
         * the siblings THIS synchronization releases, and a node-wide tally
         * would clear the siblings of every other parent still waiting. It also
         * dates each sibling's own wait, which is `forkedJobJoinArrivalTimes`.
         */
        std::vector<std::pair<std::size_t, double>> siblings;
        /** The parent's own fork identity, restored on release so a NESTED section rejoins its outer one. */
        std::uint64_t outer = 0;
        double t_fork = 0.0;  ///< when the parent arrived at the Fork, the start of its FJRespT sample
        int pair = -1;        ///< index of the (Fork, Join) pair in fj_pairs, -1 when unpaired
    };
    std::map<std::uint64_t, ForkSync> fork_sync;
    std::uint64_t next_parent = 0;
    // FORK-JOIN SECTION METRICS (getAvgFJ). One sojourn sample per parent, from its arrival at the Fork to its
    // release by the Join, under the (pair, class it arrived in). Release epochs are kept so FJTput is
    // differenced at the truncation point exactly as TN is; the sojourn is the full tally, as RN is.
    const std::vector<std::pair<std::size_t, std::size_t>> fj_pairs = solvers::fj_sorted_pairs(sn);
    std::vector<int> fj_pair_of_fork(nnodes + 1, -1);
    for (std::size_t p = 0; p < fj_pairs.size(); ++p)
        if (fj_pairs[p].first <= nnodes &&
            join_of_fork[fj_pairs[p].first] == static_cast<int>(fj_pairs[p].second))
            fj_pair_of_fork[fj_pairs[p].first] = static_cast<int>(p);
    std::vector<std::vector<double>> fj_resp_sum(fj_pairs.size(), std::vector<double>(K, 0.0));
    std::vector<std::vector<double>> fj_resp_cnt(fj_pairs.size(), std::vector<double>(K, 0.0));
    std::vector<std::vector<std::vector<double>>> fj_release(fj_pairs.size(),
                                                             std::vector<std::vector<double>>(K));


    // ---- cache nodes ----------------------------------------------------------
    // A Cache is a ROUTING node with state: it reads an item, decides hit or
    // miss on its real list contents, and switches the job onto the hit or the
    // miss class. That makes the hit an exact sample-path event rather than a
    // rate, which is the reason to ask a simulator about a cache at all.
    std::map<std::size_t, CacheState> caches;
    for (const auto& np : sn.nodeparam) {
        const std::size_t nd = np.first;
        if (nd == 0 || nd > nnodes) continue;
        if (sn.nodes[nd - 1].nodetype != NodeType::Cache) continue;
        const auto& cp = np.second;
        CacheState cs;
        cs.node = nd;
        cs.nitems = cp.nitems;
        cs.policy = cp.replacestrat;
        for (int c : cp.itemcap)
            if (c > 0) cs.capacity.push_back(static_cast<std::size_t>(c));
        if (cs.capacity.empty()) cs.capacity.push_back(1);
        cs.lists.assign(cs.capacity.size(), std::list<std::size_t>());
        for (int v : cp.itemsize) cs.item_size.push_back(v);
        for (int v : cp.costcap) cs.cost_cap.push_back(v);
        cs.hits.assign(K, 0.0);
        cs.misses.assign(K, 0.0);
        cs.hits_per_list.assign(K, std::vector<double>(cs.lists.size(), 0.0));
        cs.item_level_time.assign(cs.nitems, std::vector<double>(cs.lists.size(), 0.0));
        cs.hit_class.assign(K, -1);
        cs.miss_class.assign(K, -1);
        for (std::size_t r = 0; r < K && r < cp.hitclass.size(); ++r)
            if (cp.hitclass[r] > 0) cs.hit_class[r] = static_cast<int>(cp.hitclass[r] - 1);
        for (std::size_t r = 0; r < K && r < cp.missclass.size(); ++r)
            if (cp.missclass[r] > 0) cs.miss_class[r] = static_cast<int>(cp.missclass[r] - 1);
        // The popularity is stored as a pmf per class and used as a CUMULATIVE
        // law here, so one uniform draw picks an item.
        cs.popularity.assign(K, std::vector<double>());
        for (std::size_t r = 0; r < K && r < cp.pread.size(); ++r) {
            double acc = 0.0;
            for (const T& v : cp.pread[r]) {
                acc += num_traits<T>::to_double(v);
                cs.popularity[r].push_back(acc);
            }
            if (!cs.popularity[r].empty()) cs.popularity[r].back() = 1.0;
        }
        // Delayed-hit retrieval: one class per (item, read class) carries the
        // fetch through the retrieval stations and back here.
        if (cp.retrieval_capacity > 0 && !cp.retrieval_classes.empty()) {
            cs.has_retrieval = true;
            cs.retrieval_class = cp.retrieval_classes;
            cs.retrieval_class_to_item.assign(K, -1);
            for (std::size_t it = 0; it < cs.retrieval_class.size(); ++it)
                for (std::size_t r = 0; r < cs.retrieval_class[it].size(); ++r) {
                    const std::size_t rc = cs.retrieval_class[it][r];
                    if (rc > 0 && rc <= K) cs.retrieval_class_to_item[rc - 1] = static_cast<int>(it);
                }
            cs.in_flight.assign(cs.nitems, 0);
            cs.fetch_start.assign(cs.nitems, 0.0);
            cs.held.assign(cs.nitems, std::vector<CacheState::HeldRequest>());
            cs.delayed.assign(K, 0.0);
        }
        caches[nd] = cs;
    }


    // ---- Petri net: places and transitions --------------------------------------
    // A Place is a STATION holding tokens per class; a Transition is a node that
    // moves them. The marking is the places' token counts, and it is the only
    // state the net has.
    std::vector<std::size_t> place_of(nnodes + 1, M);
    std::vector<std::size_t> place_nodes;
    for (std::size_t nd = 1; nd <= nnodes; ++nd)
        if (sn.nodes[nd - 1].nodetype == NodeType::Place) {
            place_of[nd] = place_nodes.size();
            place_nodes.push_back(nd);
        }
    std::vector<std::size_t> place_station(place_nodes.size(), M);
    for (std::size_t p = 0; p < place_nodes.size(); ++p)
        place_station[p] = node_to_station[place_nodes[p]];
    /**
     * The initial marking: what the model DECLARED, widened by the closed
     * populations whose reference station is this place.
     *
     * The widening is not a convenience. A closed class in a Petri net has its
     * jobs in the marking and nowhere else, and `Network.initDefault` is what
     * puts them there -- which the JSON document only records once someone has
     * called `setState`, so a net that never did would start EMPTY and never
     * fire. `default_init_state` takes the same maximum for the CTMC, and
     * `initClosedClassPopulations` skips its own injection on a Place for the
     * same reason, so all three agree on the state the model starts in.
     */
    std::vector<std::vector<double>> marking(place_nodes.size(), std::vector<double>(K, 0.0));
    for (std::size_t p = 0; p < place_nodes.size(); ++p) {
        auto im = sn.initmarking.find(place_nodes[p]);
        if (im != sn.initmarking.end())
            for (std::size_t r = 0; r < K && r < im->second.size(); ++r)
                marking[p][r] = num_traits<T>::to_double(im->second[r]);
        for (std::size_t r = 0; r < K; ++r) {
            if (sn.classes[r].type == lang::JobClassType::OPEN) continue;
            const double n = sn.classes[r].population;
            if (!std::isfinite(n) || !(n > 0.0)) continue;
            if (sn.classes[r].refstat != place_station[p] + 1) continue;
            marking[p][r] = std::max(marking[p][r], n);
        }
    }

    // ---- queueing places -----------------------------------------------------
    /**
     * A QUEUEING PLACE holds its tokens in three compartments, and only the last
     * of them is what a Petri net normally calls the marking.
     *
     *   waiting    tokens queued for one of the place's own servers
     *   in service tokens a server is working on
     *   depository tokens whose service is finished
     *
     * THE OUTPUT ARCS SEE THE DEPOSITORY ALONE. That is the entire construct: a
     * token deposited by an input transition has to be SERVED before it can
     * enable an output one, which is how a queueing Petri net puts a scheduling
     * station inside a place. `marking` stays the sum of the three, because that
     * is what the place's token count means and what QN reports.
     *
     * An ORDINARY place keeps `avail == marking` and never touches the rest, so
     * every existing net is unmoved.
     */
    std::vector<std::vector<double>> avail(place_nodes.size(), std::vector<double>(K, 0.0));
    std::vector<bool> qplace(place_nodes.size(), false);
    std::vector<std::size_t> place_servers(place_nodes.size(), 1);
    std::vector<std::deque<std::size_t>> place_wait(place_nodes.size());
    std::vector<std::size_t> place_busy(place_nodes.size(), 0);
    std::vector<std::vector<double>> place_insvc(place_nodes.size(), std::vector<double>(K, 0.0));
    std::vector<std::vector<Sampler>> place_svc(place_nodes.size(), std::vector<Sampler>(K));
    /**
     * One stream per (place, class), on the reference's own band.
     *
     * `Solver_ssj` seeds a queueing place's generators at
     * `((numSources + numServiceNodes + placeIdx) * K + k) * 10 + 5000`, and
     * this is that expression: `svc_index` already numbers the non-Source
     * stations the way `numServiceNodes` counts them, and a place IS one of
     * them here. The transition clocks sit at the bare +5000 of `g_spn`, which
     * the expression never reaches because an SPN has at least one place and so
     * at least one full stride of K*10 above it.
     */
    std::vector<std::vector<Rng>> g_place(place_nodes.size());
    for (std::size_t p = 0; p < place_nodes.size(); ++p) {
        const std::size_t ist = place_station[p];
        g_place[p].reserve(K);
        for (std::size_t k = 0; k < K; ++k) {
            const long long off =
                ((nsrc + nsvc + static_cast<long long>(p)) * Kll + static_cast<long long>(k)) *
                    10 + 5000;
            g_place[p].push_back(Rng(seed_ll, off));
        }
        if (ist >= M) continue;
        qplace[p] = sn.is_queueing_place(ist);
        if (!qplace[p]) {
            for (std::size_t r = 0; r < K; ++r) avail[p][r] = marking[p][r];
            continue;
        }
        const auto& pst = sn.stations[ist];
        // The embedded queue's discipline. FCFS, LCFS and SIRO differ only in
        // WHICH waiting token is taken next; INF takes every one of them at
        // once and so has no order to choose. Anything else is refused by name:
        // sharing a place's server among its tokens, or ordering them by a size
        // the place never sampled, is a queue this construct does not describe.
        if (pst.sched != SchedStrategy::FCFS && pst.sched != SchedStrategy::LCFS &&
            pst.sched != SchedStrategy::SIRO && pst.sched != SchedStrategy::INF)
            throw UnsupportedError(ErrorKind{"QueueingPlace"},
                "SolverLDES (native engine): queueing place '" + pst.name +
                "' is scheduled " + lang::sched_to_text(pst.sched) +
                ", which the embedded-queue algorithm does not support "
                "(supported: FCFS, LCFS, SIRO, INF)");
        place_servers[p] = (pst.sched == SchedStrategy::INF || !std::isfinite(pst.nservers))
                               ? std::numeric_limits<std::size_t>::max()
                               : static_cast<std::size_t>(pst.nservers + 0.5);
        for (std::size_t r = 0; r < K; ++r) {
            if (sn.service[ist][r].disabled) continue;
            place_svc[p][r] =
                Sampler(sn.service[ist][r],
                        "queueing place '" + pst.name + "', class '" + sn.classes[r].name + "'");
        }
        // The initial tokens are QUEUED, not deposited: a token the model puts
        // in a queueing place has not been served yet, so it must pass through
        // the embedded queue before an output arc may take it. ASCENDING class
        // order, which is the order `Solver_ssj` enqueues them in.
        for (std::size_t k = 0; k < K; ++k)
            for (double t = 0.0; t + 0.5 < marking[p][k]; t += 1.0) place_wait[p].push_back(k);
    }

    std::vector<SpnTransition> transitions;
    // The firing LAW of each timed mode, [transition][mode]; `SpnMode::rate` keeps only its mean.
    std::vector<std::vector<Sampler>> spn_law;
    for (const auto& tp : sn.transparam) {
        const std::size_t nd = tp.first;
        if (nd == 0 || nd > nnodes) continue;
        SpnTransition tr;
        tr.node = nd;
        tr.places = place_nodes;
        for (std::size_t m = 0; m < tp.second.nmodes; ++m) {
            SpnMode mode;
            // (place slot, class), flattened p*K + r, the layout `flat_marking`
            // produces and `spn_enabled`/`spn_fire` read.
            for (std::size_t p = 0; p < place_nodes.size(); ++p) {
                const std::size_t pn = place_nodes[p];
                for (std::size_t r = 0; r < K; ++r) {
                    mode.enabling.push_back(
                        (m < tp.second.enabling.size() && pn - 1 < tp.second.enabling[m].rows() &&
                         r < tp.second.enabling[m].cols())
                            ? num_traits<T>::to_double(tp.second.enabling[m](pn - 1, r))
                            : 0.0);
                    mode.inhibiting.push_back(
                        (m < tp.second.inhibiting.size() &&
                         pn - 1 < tp.second.inhibiting[m].rows() &&
                         r < tp.second.inhibiting[m].cols())
                            ? num_traits<T>::to_double(tp.second.inhibiting[m](pn - 1, r))
                            : std::numeric_limits<double>::infinity());
                    mode.firing.push_back(
                        (m < tp.second.firing.size() && pn - 1 < tp.second.firing[m].rows() &&
                         r < tp.second.firing[m].cols())
                            ? num_traits<T>::to_double(tp.second.firing[m](pn - 1, r))
                            : 0.0);
                }
            }
            if (m < tp.second.firing.size())
                for (std::size_t nd2 = 1; nd2 <= nnodes && nd2 - 1 < tp.second.firing[m].rows(); ++nd2) {
                    if (sn.nodes[nd2 - 1].nodetype == NodeType::Place) continue;
                    for (std::size_t r = 0; r < K && r < tp.second.firing[m].cols(); ++r) {
                        const double f = num_traits<T>::to_double(tp.second.firing[m](nd2 - 1, r));
                        if (f > 0.0) mode.exits.emplace_back(nd2, r, f);
                    }
                }
            if (m < tp.second.nmodeservers.size()) mode.servers = tp.second.nmodeservers[m];
            if (m < tp.second.firingprio.size()) mode.priority = tp.second.firingprio[m];
            if (m < tp.second.fireweight.size())
                mode.weight = num_traits<T>::to_double(tp.second.fireweight[m]);
            mode.immediate = (m < tp.second.timing.size() &&
                              tp.second.timing[m] == lang::TimingStrategy::IMMEDIATE);
            if (m < tp.second.firingproc.size() && !tp.second.firingproc[m].disabled) {
                const double mean = num_traits<T>::to_double(tp.second.firingproc[m].mean);
                if (mean > 0.0) mode.rate = 1.0 / mean;
            }
            if (m < tp.second.firingdep.size() && tp.second.firingdep[m]) {
                const auto f = tp.second.firingdep[m];
                const std::vector<std::size_t> pl = place_nodes;
                const std::size_t nn = nnodes, KK = K;
                // g(marking) reads the NODE-indexed (node, class) marking flattened node-major, the vector
                // `state_events.h` builds; the engine's own (place, class) vector is re-laid onto it by node.
                mode.dep = [f, pl, nn, KK](const std::vector<double>& tok) {
                    std::vector<T> mk(nn * KK, num_traits<T>::from_int(0));
                    for (std::size_t p = 0; p < pl.size(); ++p) {
                        if (pl[p] < 1 || pl[p] - 1 >= nn) continue;
                        for (std::size_t r = 0; r < KK; ++r)
                            if (p * KK + r < tok.size())
                                mk[(pl[p] - 1) * KK + r] = num_traits<T>::from_double(tok[p * KK + r]);
                    }
                    return num_traits<T>::to_double(f(mk));
                };
            }
            tr.modes.push_back(mode);
        }
        tr.fired.assign(tr.modes.size(), 0.0);
        std::vector<Sampler> law(tr.modes.size());
        const std::string tname = sn.nodes[nd - 1].name;
        for (std::size_t m = 0; m < tr.modes.size(); ++m)
            if (!tr.modes[m].immediate && m < tp.second.firingproc.size() &&
                !tp.second.firingproc[m].disabled)
                law[m] = Sampler(tp.second.firingproc[m], "the firing time of mode " +
                                 std::to_string(m + 1) + " of transition '" + tname + "'");
        spn_law.push_back(law);
        transitions.push_back(tr);
    }

    // ---- statistics --------------------------------------------------------
    Accum acc(M, K);
    for (std::size_t i = 0; i < M; ++i) acc.util_peak[i] = S[i].util_peak;
    // A PLACE'S QUEUE LENGTH IS ITS MARKING, and it starts at the initial one.
    // The integral is lazy, so the value has to be in `acc.qlen` from t = 0 and
    // every later write has to go through `update_qlen` first, exactly as a
    // station's does.
    for (std::size_t p = 0; p < place_nodes.size(); ++p) {
        if (place_station[p] >= M) continue;
        for (std::size_t r = 0; r < K; ++r) acc.qlen[place_station[p]][r] = marking[p][r];
    }
    // Declared here and populated below: the admission lambda tracks into it,
    // and a lambda cannot capture a name introduced after it.
    BusyPeriods bp;
    std::vector<double> sys_resp_sum(K, 0.0), sys_resp_cnt(K, 0.0), sys_completed(K, 0.0);
    // Per (station, class): a model can drop at one station and balk at
    // another, and a per-class total would not say which.
    std::vector<std::vector<double>> dropped(M, std::vector<double>(K, 0.0));
    std::vector<std::vector<double>> balked(M, std::vector<double>(K, 0.0));
    std::vector<std::vector<double>> reneged(M, std::vector<double>(K, 0.0));
    // Epoch of the LAST job lost unserved (reneged, or removed by a NEGATIVE/CATASTROPHE signal) per (station, class),
    // -1 when none: compared with the truncation epoch it says whether any loss falls in the measured window.
    std::vector<std::vector<double>> last_lost(M, std::vector<double>(K, -1.0));
    // A station whose slot server re-served a job under an RSRD destination at
    // any point of the run reports its utilization by the law T*E[S]/peak (see
    // the result section), not by the busy integral.
    std::vector<bool> rsrd_reserved(M, false);
    std::vector<std::vector<double>> blocked_count(M, std::vector<double>(K, 0.0));
    /**
     * Every per-visit response time, when either flag asked for them.
     *
     * --trajectory counts as asking: the reference NESTS the same samples inside
     * its `transient` block, and MATLAB's `sample()` and `sampleSys()` read them
     * from there. Recording only under --respt-samples left those two returning
     * nothing on the transient path.
     */
    const bool want_respt = o.export_respt || o.export_trajectory;
    std::vector<std::vector<std::vector<double>>> resp_samples(
        want_respt ? M : 0, std::vector<std::vector<double>>(K));
    std::uint64_t job_id = 0;
    double now = 0.0;

    /**
     * THE TWO OPERATIONAL-TIME PRIMITIVES (`Sampler::op_time`), and the identity
     * off an NHPP service. `svc_work` is the work delivered at full share over a
     * wall interval and `svc_delay` the wall delay until `work` units are
     * delivered from now, computed as the reference does (`t1 - now`, then
     * scheduled at `now + delay`). Every residual this engine carries is in
     * operational time, so these are the only two places the schedule enters.
     */
    auto svc_nhpp = [&](std::size_t i, std::size_t c) -> const Sampler* {
        if (i >= M || c >= S[i].svc.size()) return nullptr;
        const Sampler& sm = S[i].svc[c];
        return sm.op_time() ? &sm : nullptr;
    };
    auto svc_work = [&](std::size_t i, std::size_t c, double t0, double t1) -> double {
        const Sampler* sm = svc_nhpp(i, c);
        if (!sm) return t1 - t0;
        return sm->op_work_between(t0, t1);
    };
    auto svc_delay = [&](std::size_t i, std::size_t c, double work) -> double {
        const Sampler* sm = svc_nhpp(i, c);
        if (!sm) return work;
        return sm->op_wall_after(now, work) - now;
    };

    /**
     * LOGGER TRACES, the reference's `initializeLoggers` and `logJobPassage`.
     *
     * Every Logger writes one CSV row per job crossing it, into `filePath` (or
     * the model's log path when the node names none) joined with `fileName`
     * (`logger_<name>.csv` when unnamed). The header always carries all seven
     * columns and a column whose flag is off is left EMPTY, delimiters kept,
     * so a trace has the same shape whatever it records. The interarrival
     * columns measure from time 0 for the first crossing, as the reference's
     * zero-initialized last-crossing times do. JOB_ID is a counter taken
     * once per routing walk through pass-through nodes, which is what the
     * reference's `nextJobId++` in `selectDestination` numbers.
     */
    struct LoggerTrace {
        std::unique_ptr<std::ofstream> out;
        qn::NodeDef::LoggerParam par;
        std::string name;
        double last_any = 0.0;
        std::vector<double> last_cls;
    };
    std::map<std::size_t, LoggerTrace> logger_traces;
    std::string log_start_time;
    std::uint64_t log_walk_id = 0;
    for (std::size_t nd = 1; nd <= sn.nof_nodes(); ++nd) {
        if (sn.nodes[nd - 1].nodetype != NodeType::Logger) continue;
        if (log_start_time.empty()) {
            const std::time_t tt = std::time(nullptr);
            char buf[32];
            std::strftime(buf, sizeof buf, "%Y-%m-%d %H:%M:%S", std::localtime(&tt));
            log_start_time = buf;
        }
        LoggerTrace lt;
        lt.par = sn.nodes[nd - 1].logger;
        lt.name = sn.nodes[nd - 1].name;
        lt.last_cls.assign(K, 0.0);
        const std::string file =
            lt.par.file_name.empty() ? "logger_" + lt.name + ".csv" : lt.par.file_name;
        std::string dir = lt.par.file_path.empty() ? sn.log_path : lt.par.file_path;
        if (!dir.empty() && dir[dir.size() - 1] != '/') dir += '/';
        const std::string path = dir + file;
        lt.out.reset(new std::ofstream(path.c_str(), std::ios::out | std::ios::trunc));
        // A trace is a side output: a path that cannot be opened is reported and the run goes on.
        if (!*lt.out) {
            std::fprintf(stderr, "Warning: solver_ldes: failed to create logger file for %s: %s\n",
                         lt.name.c_str(), path.c_str());
            continue;
        }
        *lt.out << "LOGGERNAME,TIMESTAMP,JOB_ID,CLASS_ID,INTERARRIVAL_SAMECLASS,"
                   "INTERARRIVAL_ANYCLASS,SIMUL_START_TIME\n";
        logger_traces[nd] = std::move(lt);
    }
    auto log_passage = [&](std::size_t nd, std::size_t r, std::uint64_t id) {
        typename std::map<std::size_t, LoggerTrace>::iterator it = logger_traces.find(nd);
        if (it == logger_traces.end()) return;
        LoggerTrace& lt = it->second;
        const double same = now - lt.last_cls[r], any = now - lt.last_any;
        lt.last_cls[r] = now;
        lt.last_any = now;
        std::ostream& w = *lt.out;
        if (lt.par.logger_name) w << lt.name;
        w << ',';
        if (lt.par.timestamp) w << java_double_str(now);
        w << ',';
        if (lt.par.job_id) w << id;
        w << ',';
        if (lt.par.job_class) w << sn.classes[r].name;
        w << ',';
        if (lt.par.time_same_class) w << java_double_str(same);
        w << ',';
        if (lt.par.time_any_class) w << java_double_str(any);
        w << ',';
        if (lt.par.start_time) w << log_start_time;
        w << '\n';
    };

    /**
     * G-NETWORK REMOVAL SIGNALS, resolved once per class.
     *
     * A removal signal is a class like any other while it is in transit and
     * stops being one the instant it reaches a station: it never joins, it
     * removes jobs already there and it is annihilated. `is_removal_signal`
     * is the whole gate, and everything the removal costs -- the registry of
     * jobs held at a Delay station, the extra draws -- is paid only where it
     * is true, so a model without signals runs exactly as before.
     */
    std::vector<bool> is_removal_signal(K, false);
    bool has_removal_signal = false;
    for (std::size_t r = 0; r < K; ++r) {
        if (r >= sn.issignal.size() || !sn.issignal[r]) continue;
        const lang::SignalType kind =
            (r < sn.signaltype.size()) ? sn.signaltype[r] : lang::SignalType::NEGATIVE;
        if (kind == lang::SignalType::NEGATIVE || kind == lang::SignalType::CATASTROPHE) {
            is_removal_signal[r] = true;
            has_removal_signal = true;
        }
    }
    /**
     * The Delay job registry is kept for a GLOBAL DEPENDENCE as well as for a
     * removal signal: phi re-times the think times with everything else, and
     * the registry is the only handle on them (an infinite server has no slot
     * to hang a generation off).
     */
    // `options.init_jobs` and `options.track_jobs`: see the injection below and
    // the export at the end of the run.
    const bool init_jobs_on = o.init_jobs.rows() > 0;
    const bool track_jobs = o.track_jobs || init_jobs_on;
    // The sample-path export reads a Delay's occupants from this registry too.
    const bool track_delay_jobs = has_removal_signal || has_gd || track_jobs || sp_on;
    /** [id, station, class, time] of each departure of a tagged init_jobs job. */
    std::vector<std::array<double, 4>> job_departure_log;
    /**
     * The jobs a Delay station currently holds, in arrival order.
     *
     * A Delay keeps no buffer and no server: its occupants live only in the
     * departure events already scheduled for them, and the event list has no
     * handle to cancel one. The registry is that handle -- a job removed by a
     * signal is erased from it, and the departure that arrives later finds no
     * entry and is discarded, which is the same tag trick the buffered
     * stations use against a preempted departure.
     */
    std::vector<std::vector<Job>> delay_live(track_delay_jobs ? M : 0);

    /**
     * SYNCHRONOUS CALLS, `sn.syncreply`: the class a caller expects its reply in.
     *
     * A caller that expects one KEEPS ITS SERVER when it leaves for the callee
     * and gets it back only when the matching REPLY class returns, which is the
     * whole difference between a synchronous call and an ordinary hop. The
     * pending calls are keyed by an identity that rides on the job, because the
     * reply comes back from a station the caller never names.
     */
    std::vector<std::size_t> sync_reply(K, K);
    std::vector<bool> is_reply_signal(K, false);
    bool has_sync_call = false;
    for (std::size_t r = 0; r < K; ++r) {
        if (r < sn.syncreply.size() && sn.syncreply[r] >= 1 && sn.syncreply[r] <= K) {
            sync_reply[r] = sn.syncreply[r] - 1;
            has_sync_call = true;
        }
        if (r < sn.issignal.size() && sn.issignal[r] && r < sn.signaltype.size() &&
            sn.signaltype[r] == lang::SignalType::REPLY)
            is_reply_signal[r] = true;
    }
    /** One outstanding call: the slot it holds and the class that holds it. */
    struct PendingCall {
        std::size_t station = 0;
        std::size_t slot = 0;
        std::size_t cls = 0;
        double since = 0.0;
    };
    std::map<std::uint64_t, PendingCall> pending_reply;
    std::uint64_t next_call = 0;
    /**
     * REPLIES THAT ANSWERED A CALL, per (station, class): the completions a
     * reply makes at the caller WHILE THE CALLEE'S DEPARTURE IS ROUTED. They
     * are downstream of the completion that triggers a fixed-warmup reset, and
     * the reference resets before routing, so the reset keeps the ones that
     * event made instead of zeroing them with the station's own completions.
     */
    std::vector<std::vector<double>> reply_passed(M, std::vector<double>(K, 0.0));

    /** Whether any (station, class) declares immediate feedback at all. */
    bool has_immfeed = false;
    for (std::size_t i = 0; i < M && i < sn.immfeed.size(); ++i)
        for (std::size_t r = 0; r < sn.immfeed[i].size(); ++r)
            if (sn.immfeed[i][r]) has_immfeed = true;

    /**
     * SPAWN ON COMPLETION, `sn.classspawn`: completing a job of class r injects
     * a FRESH job of the mapped class at the same station.
     *
     * It is an LQN phase-2 continuation: the work the server owes after the
     * reply has gone back. The continuation is a new passage, so it starts its
     * own response-time clock and is not the completing job under another name.
     */
    std::vector<std::size_t> spawn_of(K, K);
    bool has_spawn = false;
    for (std::size_t r = 0; r < K; ++r)
        if (sn.classes[r].spawn >= 1 && sn.classes[r].spawn <= K) {
            spawn_of[r] = sn.classes[r].spawn - 1;
            has_spawn = true;
        }

    // ---- event list --------------------------------------------------------
    std::priority_queue<Event, std::vector<Event>, EventLater> evq;
    std::uint64_t seq = 0, ps_tag = 0;

    auto push = [&](Event e) {
        e.seq = seq++;
        evq.push(e);
    };

    // ---- the embedded queue of a queueing place ------------------------------
    /**
     * Take the next waiting token into service, as often as a server is free.
     *
     * THE DISCIPLINE CHOOSES WHICH TOKEN, and nothing else about the place:
     * FCFS takes the token that has waited longest, LCFS the one that has waited
     * least, SIRO one at random, and INF takes all of them because it never runs
     * out of servers. The reference's engine accepts the same four names but
     * polls the head of one deque for all of them, so LCFS and SIRO are served
     * FIFO there; the mean token count is the same under any work-conserving
     * order at exponential service, and the two engines part company only in the
     * sojourn-time DISTRIBUTION they report.
     */
    std::function<void(std::size_t)> place_try_start = [&](std::size_t p) {
        const std::size_t ist = place_station[p];
        if (ist >= M) return;
        while (place_busy[p] < place_servers[p] && !place_wait[p].empty()) {
            std::size_t r = 0;
            if (S[ist].sched == SchedStrategy::LCFS) {
                r = place_wait[p].back();
                place_wait[p].pop_back();
            } else if (S[ist].sched == SchedStrategy::SIRO) {
                const std::size_t at = std::min(
                    place_wait[p].size() - 1,
                    static_cast<std::size_t>(uniform01(g_qplace) *
                                             static_cast<double>(place_wait[p].size())));
                r = place_wait[p][at];
                place_wait[p].erase(place_wait[p].begin() + static_cast<std::ptrdiff_t>(at));
            } else {
                r = place_wait[p].front();
                place_wait[p].pop_front();
            }
            // A COLOUR THE PLACE CANNOT SERVE IS A MODEL DEFECT, not a token to
            // pass through: a queueing place is queueing for every colour at
            // once, so a token arriving in a colour `setService` never named has
            // no service time to draw and would otherwise sit in the queue
            // forever, silently draining the net.
            if (place_svc[p][r].disabled())
                throw InputError("SolverLDES (native engine): a token of class '" +
                                 sn.classes[r].name + "' entered queueing place '" +
                                 sn.stations[ist].name +
                                 "', which has no service process for that class; call "
                                 "setService for every token colour of a queueing place");
            acc.update_busy(ist, r, now);
            ++place_busy[p];
            place_insvc[p][r] += 1.0;
            acc.busy[ist][r] = place_insvc[p][r];
            Event e;
            e.t = now + place_svc[p][r].next(g_place[p][r]);
            e.kind = EV_PLACE_SVC;
            e.station = p;
            e.cls = r;
            push(e);
        }
    };

    /** Tokens an input arc puts at place `p`: into the queue, or straight to the arcs. */
    auto place_deposit = [&](std::size_t p, std::size_t r, double n) {
        const std::size_t ist = place_station[p];
        if (ist < M) {
            acc.update_qlen(ist, r, now);
            marking[p][r] += n;
            acc.qlen[ist][r] = marking[p][r];
            acc.arrived[ist][r] += n;
        } else {
            marking[p][r] += n;
        }
        if (!qplace[p]) {
            avail[p][r] += n;
            return;
        }
        for (double t = 0.0; t + 0.5 < n; t += 1.0) place_wait[p].push_back(r);
        place_try_start(p);
    };

    /**
     * Tokens an output arc takes from place `p`, which are its COMPLETIONS.
     *
     * TN at a place is the rate at which tokens leave it, which is
     * `placeCompletions` in the reference and what Little's law turns back into
     * the mean token sojourn reported as RespT. A queueing place takes them from
     * the depository, the only compartment an arc can see.
     */
    auto place_take = [&](std::size_t p, std::size_t r, double n) {
        const std::size_t ist = place_station[p];
        marking[p][r] -= n;
        avail[p][r] -= n;
        if (ist < M) {
            acc.update_qlen(ist, r, now);
            acc.qlen[ist][r] = marking[p][r];
            acc.completed[ist][r] += n;
        }
    };


    /**
     * Push onto, and pop from, a station's waiting room.
     *
     * FSP takes the linear branch: its key is recomputed against the residual
     * work present at the station RIGHT NOW, over the waiting jobs and the
     * ones in service alike, so no stamped ordering can stand in for it. Every
     * other discipline has a per-job constant key and rides the heap.
     */
    auto buffer_push = [&](std::size_t i, const Job& job) {
        StationState& s = S[i];
        if (s.sched != SchedStrategy::FSP)
            jpq_offer(s.buffer, job, s.cmp);
        else
            s.buffer.push_back(job);
    };
    auto buffer_pop = [&](std::size_t i) -> Job {
        StationState& s = S[i];
        if (s.sched != SchedStrategy::FSP) {
            return jpq_poll(s.buffer, s.cmp);
        }
        std::vector<double> works;
        for (const Job& j : s.buffer) works.push_back(j.remaining);
        for (std::size_t sl = 0; sl < s.nservers; ++sl)
            if (s.server_busy[sl])
                works.push_back(std::max(0.0, s.server[sl].remaining -
                                                  svc_work(i, s.server[sl].cls,
                                                           s.server_start[sl], now)));
        std::size_t best = 0;
        double best_vft = std::numeric_limits<double>::infinity();
        for (std::size_t j = 0; j < s.buffer.size(); ++j) {
            const double v = fsp_virtual_finish(works, s.buffer[j].remaining,
                                                static_cast<double>(s.nservers), now);
            if (v < best_vft) {
                best_vft = v;
                best = j;
            }
        }
        Job job = s.buffer[best];
        s.buffer.erase(s.buffer.begin() + static_cast<std::ptrdiff_t>(best));
        return job;
    };

    // ---- heterogeneous server pools: slot choice and buffer matching ---------
    //
    // Two questions the flat server bank never had to ask. WHICH SLOT can take
    // this job, and WHICH WAITING JOB can this slot take. Everything else in the
    // engine addresses a server by its slot and is untouched.
    //
    // On a station with no pools both reduce to what was there before -- the
    // first free slot, and the head of the waiting room -- so the pool-free path
    // keeps its exact draw sequence and a seeded homogeneous run is unchanged.

    /**
     * Set only while the setup arrival path asks `free_slot_for` which POOL a
     * job goes to: the reference counts every non-busy server of a pool there,
     * powered or not (`getCompatibleServerTypes`), and only then looks inside
     * the pool for an ACTIVE, a DELAYOFF or an OFF server.
     */
    bool power_blind = false;
    /** Free, unblocked, unheld, POWERED (ACTIVE), and its pool accepts `cls`. */
    auto slot_ok_for = [&](const StationState& s, std::size_t sl, std::size_t cls) -> bool {
        if (s.server_busy[sl] || s.server_blocked[sl] || s.server_held[sl]) return false;
        if (s.has_setup && !power_blind && !s.power.empty() && s.power[sl] != PW_ACTIVE) return false;
        if (!s.has_pools) return true;
        return s.type_compat[s.server_type[sl]][cls];
    };

    /** Idle, unblocked, unheld slots: the pool a job seizing n of them draws from. */
    auto free_slot_count = [&](std::size_t i) -> std::size_t {
        const StationState& s = S[i];
        std::size_t n = 0;
        for (std::size_t sl = 0; sl < s.server_busy.size(); ++sl)
            if (!s.server_busy[sl] && !s.server_blocked[sl] && !s.server_held[sl]) ++n;
        return n;
    };

    /**
     * The free slot a job of class `cls` may enter, or `s.nservers` for none.
     *
     * The POOL is chosen first, by the station's heterogeneous scheduling
     * policy, and the slot is then the first free one inside it. That is the
     * reference's order and it matters: picking the globally-first free slot
     * would make every policy behave as ORDER.
     */
    auto free_slot_for = [&](std::size_t i, std::size_t cls) -> std::size_t {
        StationState& s = S[i];
        // A JOB DECLARING SERVER PARALLELISM NEEDS ITS WHOLE SET AT ONCE: a
        // station with fewer than n idle slots cannot start it even though one
        // of them is free, which is the entire content of the feature.
        if (s.has_parallelism && free_slot_count(i) < s.parallelism[cls]) return s.nservers;
        if (!s.has_pools) {
            for (std::size_t sl = 0; sl < s.nservers; ++sl)
                if (slot_ok_for(s, sl, cls)) return sl;
            return s.nservers;
        }
        // The pools that accept the class AND still hold a free slot.
        std::vector<std::size_t> cand;
        for (std::size_t t = 0; t < s.type_count.size(); ++t) {
            if (!s.type_compat[t][cls]) continue;
            for (std::size_t j = 0; j < s.type_count[t]; ++j)
                if (slot_ok_for(s, s.type_first[t] + j, cls)) {
                    cand.push_back(t);
                    break;
                }
        }
        if (cand.empty()) return s.nservers;
        std::size_t chosen = cand[0];
        if (cand.size() > 1) {
            switch (s.hetero_policy) {
                case lang::HeteroSchedPolicy::ALIS:
                case lang::HeteroSchedPolicy::FAIRNESS: {
                    // Round robin over the pools: the one just used goes to the
                    // back, so a steady stream spreads over the compatible
                    // pools instead of filling the first one.
                    for (std::size_t k = 0; k < s.type_order.size(); ++k) {
                        const std::size_t t = s.type_order[k];
                        if (std::find(cand.begin(), cand.end(), t) == cand.end()) continue;
                        chosen = t;
                        s.type_order.erase(s.type_order.begin() +
                                           static_cast<std::ptrdiff_t>(k));
                        s.type_order.push_back(t);
                        break;
                    }
                    break;
                }
                case lang::HeteroSchedPolicy::ALFS: {
                    // Least flexible first: spend the pool that fewest classes
                    // can use before the one that many can.
                    for (std::size_t k = 0; k < s.alfs_order.size(); ++k)
                        if (std::find(cand.begin(), cand.end(), s.alfs_order[k]) != cand.end()) {
                            chosen = s.alfs_order[k];
                            break;
                        }
                    break;
                }
                case lang::HeteroSchedPolicy::FSF: {
                    // Fastest server first, by this class's rate at the pool.
                    double best = -1.0;
                    for (std::size_t k = 0; k < cand.size(); ++k) {
                        const double rt = s.type_rate[cand[k]][cls];
                        if (rt > best) {
                            best = rt;
                            chosen = cand[k];
                        }
                    }
                    break;
                }
                case lang::HeteroSchedPolicy::RAIS: {
                    // A uniform draw over the candidate pools, off the ROUTING
                    // stream as the reference draws it.
                    std::size_t at = static_cast<std::size_t>(
                        uniform01(g_routing) * static_cast<double>(cand.size()));
                    if (at >= cand.size()) at = cand.size() - 1;
                    chosen = cand[at];
                    break;
                }
                case lang::HeteroSchedPolicy::ORDER:
                default: {
                    // Declaration order, which `cand` is already built in.
                    chosen = cand[0];
                    break;
                }
            }
        }
        for (std::size_t j = 0; j < s.type_count[chosen]; ++j) {
            const std::size_t sl = s.type_first[chosen] + j;
            if (slot_ok_for(s, sl, cls)) return sl;
        }
        return s.nservers;
    };

    /** Is any waiting job servable by slot `sl`? */
    auto buffer_has_for_slot = [&](std::size_t i, std::size_t sl) -> bool {
        StationState& s = S[i];
        if (s.buffer.empty()) return false;
        // A server that is OFF, in SETUP or in DELAYOFF takes no job from here:
        // a setup completion and an arrival are the only ways it starts one.
        if (s.has_setup && !s.power.empty() && s.power[sl] != PW_ACTIVE) return false;
        if (!s.has_pools) return true;
        const std::vector<bool>& ok = s.type_compat[s.server_type[sl]];
        for (std::size_t j = 0; j < s.buffer.size(); ++j)
            if (ok[s.buffer[j].cls]) return true;
        return false;
    };

    /**
     * Pop the job slot `sl` should serve next.
     *
     * Off a pooled station this IS `buffer_pop`. On one it is the job the
     * station's own order would have taken FIRST AMONG THOSE THE SLOT CAN
     * SERVE, which is what a pool means: a server does not skip the queue, it
     * skips the jobs it is not compatible with. The heap is drained and rebuilt
     * because the discipline's order lives in the comparator, not in the
     * sequence, so scanning the vector would answer in heap order rather than
     * in service order.
     */
    auto buffer_pop_for_slot = [&](std::size_t i, std::size_t sl) -> Job {
        StationState& s = S[i];
        if (!s.has_pools) return buffer_pop(i);
        const std::vector<bool>& ok = s.type_compat[s.server_type[sl]];
        std::vector<Job> skipped;
        Job job;
        bool got = false;
        while (!s.buffer.empty()) {
            Job cand = buffer_pop(i);
            if (ok[cand.cls]) {
                job = cand;
                got = true;
                break;
            }
            skipped.push_back(cand);
        }
        for (std::size_t j = 0; j < skipped.size(); ++j) buffer_push(i, skipped[j]);
        if (!got)
            throw InputError("SolverLDES (native engine): buffer_pop_for_slot was asked for a "
                             "job no pool of this slot can serve; guard with buffer_has_for_slot");
        return job;
    };


    /**
     * The RATE multiplier a station applies to a class at its current
     * population: load dependence times class dependence.
     *
     * A sampled requirement is DIVIDED by this, so a multiplier above one is a
     * faster station. `lldscaling` is indexed by the total population minus
     * one, saturating at the table's end, which is the reference's convention
     * and not a guard: the table is declared up to the station's capacity and a
     * closed model can hold exactly that many.
     *
     * A SHARING station does NOT take the load-dependent factor here. Its
     * `lldscaling` is read instead as the effective SERVER COUNT in
     * `ps_shares`, because c servers and a c-fold rate are the same thing only
     * when the capacity is shared -- applying both would scale it twice.
     */
    // The load-dependent speed alone, which is both a factor of the service
    // rate below and the scale the busy integral is measured in. Sharing one
    // definition is what keeps `U = T*E[S]/peak` exact on the sample path.
    auto lld_factor = [&](std::size_t i) -> double {
        StationState& s = S[i];
        if (s.lld.empty() || s.ps) return 1.0;
        double total = 0.0;
        for (std::size_t k = 0; k < K; ++k) total += acc.qlen[i][k];
        if (!(total > 0.0)) return 1.0;
        const std::size_t idx = std::min(static_cast<std::size_t>(total) - 1, s.lld.size() - 1);
        return s.lld[idx] > 0.0 ? s.lld[idx] : 1.0;
    };
    // The class-dependent speed alone. It is a factor of the RATE, so every
    // path that turns a population into a departure time has to apply it -- the
    // sharing disciplines included, which is what `ps_advance`/`ps_reschedule`
    // below missed: they built their shares from `ps_shares` and the breakdown
    // clock and never read the handle, so a PS station carrying a `cdscaling`
    // ran its whole sample path at the UNSCALED rates. On a closed
    // Delay+Queue(PS), N=3, beta(n)=min(n,2), that was Tput 0.935 against the
    // exact 1.412, and utilization inherited the error through T*E[S]/peak.
    auto cd_factor = [&](std::size_t i, std::size_t r) -> double {
        StationState& s = S[i];
        if (!s.has_cd) return 1.0;
        std::vector<double> nvec(K, 0.0);
        for (std::size_t k = 0; k < K; ++k) nvec[k] = acc.qlen[i][k];
        const std::vector<double> beta = s.cd(nvec);
        const double b = (beta.size() > 1) ? beta[r] : (beta.empty() ? 1.0 : beta[0]);
        return (b > 1e-10) ? b : 1.0;
    };
    /**
     * Read phi at the LIVE population and install it in the cache.
     *
     * It is called from the RESCHEDULE fan-out and from nowhere else, because
     * that is the instant the new speed takes effect: an advance has to credit
     * the interval that just ended at the speed which held THROUGH it, and the
     * cache still holds that one. Same flush-then-install order as `ps_cd` and
     * `Accum::set_busy_scale`.
     */
    auto gd_refresh = [&]() {
        std::vector<T> nvec(M * K);
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r)
                nvec[i * K + r] = num_traits<T>::from_double(acc.qlen[i][r]);
        const std::vector<T> v = sn.gdscaling(nvec);
        if (v.empty())
            throw InputError("SolverLDES (native engine): the global dependence handle returned "
                             "no scaling");
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r) {
                // Scalar, one per station, or one per (station, class): the same
                // broadcast `set_global_dependence` validates at declaration.
                const double f = num_traits<T>::to_double(
                    (v.size() == 1) ? v[0] : ((v.size() == M) ? v[i] : v[i * K + r]));
                if (!std::isfinite(f) || f < 0.0)
                    throw InputError("SolverLDES (native engine): the global dependence handle "
                                     "returned a scaling that is not finite and nonnegative at "
                                     "station '" + sn.stations[i].name + "'");
                if (!(f > 0.0) && acc.qlen[i][r] > 0.0)
                    throw InputError(
                        "SolverLDES (native engine): the global dependence handle returned a "
                        "zero scaling at station '" + sn.stations[i].name +
                        "', which holds jobs of class '" + sn.classes[r].name +
                        "'. A station that stops while it holds work has no completion left to "
                        "schedule; use Queue.setBreakdown for a server that genuinely stops");
                gd_cache[i][r] = f;
            }
    };

    auto rate_scaling = [&](std::size_t i, std::size_t r) -> double {
        StationState& s = S[i];
        double factor = lld_factor(i) * cd_factor(i, r);
        // A GLOBAL DEPENDENCE IS A FACTOR OF THE SAME RATE, read out of the
        // cache rather than the handle for the reason `gd_refresh` gives.
        if (has_gd) factor *= gd_cache[i][r];
        // A DOWN SERVER IS A ZERO FACTOR, not a skipped station: the job in
        // service keeps its residual and simply stops accruing, which is what
        // makes the outage an interruption rather than an eviction. A positive
        // `down_scale` is the degraded server of `downServiceRates`.
        if (s.has_breakdown && !s.up)
            factor *= (r < s.down_scale.size() ? s.down_scale[r] : 0.0);
        return factor;
    };

    /**
     * The effective server count of a SHARING station, which is where its
     * load-dependence table is read. Transcribes `getEffectivePSServerCount`:
     * with no jobs present the count is 1, not the table's first entry, so the
     * very first arrival gets a whole server.
     */
    auto ps_servers = [&](std::size_t i) -> double {
        StationState& s = S[i];
        if (s.lld.empty()) return static_cast<double>(s.nservers);
        double total = 0.0;
        for (std::size_t k = 0; k < K; ++k) total += acc.qlen[i][k];
        if (!(total > 0.0)) return 1.0;
        const std::size_t idx = std::min(static_cast<std::size_t>(total) - 1, s.lld.size() - 1);
        return s.lld[idx];
    };

    // ---- the sharing disciplines -------------------------------------------
    // Every population change at a PS station invalidates every departure it
    // has scheduled, so the pair below is always called together: integrate the
    // work delivered since the last change, then reschedule everything. A
    // stale event is not cancelled (the event list has no handle); it is
    // ignored on arrival by comparing its tag against the job's current one.
    auto ps_advance_one = [&](std::size_t i) {
        StationState& s = S[i];
        const double ps_t0 = s.ps_last_update;
        const double dt = now - ps_t0;
        s.ps_last_update = now;
        // THE BUSY TIME OF A SHARING STATION IS THE INTEGRAL OF THE SHARES, not
        // of the head count. Every job at a PS station is "in service", so
        // counting heads makes the busy time n*dt and reports a utilization of
        // n/c -- above one as soon as the station queues at all. The reference
        // accumulates `rate * elapsed` per job for exactly this reason, which
        // also makes U = T*E[S] hold automatically, since the shares sum to the
        // work actually delivered.
        for (std::size_t r = 0; r < K; ++r) acc.last_busy[i][r] = now;
        if (!(dt > 0.0) || s.ps_jobs.empty()) return;
        std::vector<double> rates = ps_shares(s.sched, s.ps_jobs, ps_servers(i), s.weight, K);
        if (s.has_cd)
            for (std::size_t j = 0; j < rates.size() && j < s.ps_jobs.size(); ++j)
                rates[j] *= s.ps_cd[s.ps_jobs[j].cls];
        if (has_gd)
            for (std::size_t j = 0; j < rates.size() && j < s.ps_jobs.size(); ++j)
                rates[j] *= gd_cache[i][s.ps_jobs[j].cls];
        if (s.has_breakdown && !s.up)
            for (std::size_t j = 0; j < rates.size() && j < s.ps_jobs.size(); ++j)
                rates[j] *= (s.ps_jobs[j].cls < s.down_scale.size() ? s.down_scale[s.ps_jobs[j].cls]
                                                                   : 0.0);
        for (std::size_t j = 0; j < s.ps_jobs.size(); ++j)
            if (rates[j] > 0.0) {
                acc.tot_busy[i][s.ps_jobs[j].cls] += rates[j] * dt;
                // The WORK delivered is in operational time (`svc_work`), the
                // busy share above in wall time; the two agree off an NHPP.
                s.ps_jobs[j].remaining = std::max(
                    0.0, s.ps_jobs[j].remaining -
                             rates[j] * svc_work(i, s.ps_jobs[j].cls, ps_t0, now));
            }
    };
    auto ps_reschedule_one = [&](std::size_t i) {
        StationState& s = S[i];
        // The new speed takes effect HERE, on the population the caller has just
        // written, and the departures re-timed below are what it applies to.
        if (s.has_cd)
            for (std::size_t r = 0; r < K; ++r) s.ps_cd[r] = cd_factor(i, r);
        if (s.ps_jobs.empty()) return;
        std::vector<double> rates = ps_shares(s.sched, s.ps_jobs, ps_servers(i), s.weight, K);
        if (s.has_cd)
            for (std::size_t j = 0; j < rates.size() && j < s.ps_jobs.size(); ++j)
                rates[j] *= s.ps_cd[s.ps_jobs[j].cls];
        if (has_gd)
            for (std::size_t j = 0; j < rates.size() && j < s.ps_jobs.size(); ++j)
                rates[j] *= gd_cache[i][s.ps_jobs[j].cls];
        if (s.has_breakdown && !s.up)
            for (std::size_t j = 0; j < rates.size() && j < s.ps_jobs.size(); ++j)
                rates[j] *= (s.ps_jobs[j].cls < s.down_scale.size() ? s.down_scale[s.ps_jobs[j].cls]
                                                                   : 0.0);
        // ONLY THE EARLIEST COMPLETION IS PUSHED. Whatever fires next at this
        // station -- that completion, an arrival, a removal, a rate change --
        // advances the shares and reschedules every job again, so no other
        // completion computed here can ever fire with its tag intact. Pushing
        // all n of them left n-1 stale events per population change, each of
        // which then cost a ps_advance and a tag scan when popped: O(n^2)
        // events of O(n) work, cubic in the queue length (an overloaded M/M/1
        // PS took 9.3 s at 500 completions and 81 s at 1000). The Java engine
        // cancels its superseded PSDeparture events instead, so it never
        // integrates the shares at a stale instant either. Ties keep the
        // FIRST job in list order, which is the one the old pushes' sequence
        // numbers made fire first.
        Event best;
        bool have = false;
        for (std::size_t j = 0; j < s.ps_jobs.size(); ++j) {
            PsJob& pj = s.ps_jobs[j];
            // Retag the STARVED jobs too: the tag is what invalidates a departure already in the list.
            pj.tag = ++ps_tag;
            const double rate = rates[j];
            if (!(rate > 0.0)) continue;
            const double t = now + ((pj.remaining <= 1e-12) ? 1e-12 : svc_delay(i, pj.cls, pj.remaining / rate));
            if (!std::isfinite(t)) continue;  // a non-cyclic rate ran out: never fires
            if (have && !(t < best.t)) continue;
            best.t = t;
            best.cls = pj.cls;
            best.tag = pj.tag;
            have = true;
        }
        if (have) {
            best.kind = EV_DEPARTURE;
            best.station = i;
            push(best);
        }
    };


    /**
     * Integrate the work delivered at a state-dependent station since its last
     * change, then re-time every completion it holds.
     *
     * `sd_advance` must run BEFORE the population is written and `sd_reschedule`
     * after, because the rate in force over the elapsed interval is the one the
     * OLD population implied. The stale departures are neutralised by the tag,
     * exactly as a preemption's are.
     */
    auto sd_advance_one = [&](std::size_t i) {
        StationState& s = S[i];
        if (!s.state_dependent || s.ps) return;
        const double sd_t0 = s.sd_last_update;
        const double dt = now - sd_t0;
        s.sd_last_update = now;
        if (!(dt > 0.0)) return;
        for (std::size_t sl = 0; sl < s.nservers; ++sl)
            if (s.server_busy[sl]) {
                const double scale = rate_scaling(i, s.server[sl].cls);
                const double w = svc_work(i, s.server[sl].cls, sd_t0, now) * scale;
                s.server[sl].remaining = std::max(0.0, s.server[sl].remaining - w);
                s.server[sl].elapsed += w;
                s.server_start[sl] = now;
            }
    };
    auto sd_reschedule_one = [&](std::size_t i) {
        StationState& s = S[i];
        if (!s.state_dependent || s.ps) return;
        // The population has just been written, so this is where the new speed
        // takes effect -- for the busy integral exactly as for the departures
        // re-timed below. `set_busy_scale` credits the interval that just ended
        // at the OLD speed before installing the new one.
        acc.set_busy_scale(i, lld_factor(i), now);
        for (std::size_t sl = 0; sl < s.nservers; ++sl)
            if (s.server_busy[sl]) {
                const double scale = rate_scaling(i, s.server[sl].cls);
                // RETAG BEFORE THE ZERO TEST, as ps_reschedule does. The tag is
                // the only thing that invalidates a departure already in the
                // list, so a slot whose rate has fallen to zero must be retagged
                // too -- otherwise the departure scheduled at the OLD rate stays
                // valid and the job leaves in the middle of the outage that was
                // supposed to stop it. Measured on M/M/1/8 with a failing
                // server: mean queue 1.486 against the exact chain's 1.922, with
                // throughput 1.6% HIGH, because the stalled work was delivered
                // anyway.
                s.server_tag[sl] = ++ps_tag;
                if (!(scale > 0.0)) continue;
                Event e;
                e.t = now + svc_delay(i, s.server[sl].cls, s.server[sl].remaining / scale);
                if (!std::isfinite(e.t)) continue;
                e.kind = EV_DEPARTURE;
                e.station = i;
                e.cls = s.server[sl].cls;
                e.slot = sl;
                e.tag = s.server_tag[sl];
                push(e);
            }
    };


    /**
     * A GLOBAL DEPENDENCE REACHES THE INFINITE SERVERS TOO.
     *
     * phi multiplies every station's rate, an INF station's included, so its
     * think times are integrated forward and re-timed along with everything
     * else. They are reached through the job registry because a Delay has no
     * slot to hang a residual or a generation off, which is why
     * `track_delay_jobs` keeps the registry for a global dependence as well.
     */
    auto gd_delay_advance = [&](std::size_t i) {
        StationState& s = S[i];
        const double gd_t0 = s.sd_last_update;
        const double dt = now - gd_t0;
        s.sd_last_update = now;
        if (!(dt > 0.0)) return;
        for (std::size_t j = 0; j < delay_live[i].size(); ++j) {
            Job& d = delay_live[i][j];
            const double scale = gd_cache[i][d.cls];
            const double w = svc_work(i, d.cls, gd_t0, now) * scale;
            d.remaining = std::max(0.0, d.remaining - w);
            d.elapsed += w;
        }
    };
    auto gd_delay_reschedule = [&](std::size_t i) {
        for (std::size_t j = 0; j < delay_live[i].size(); ++j) {
            Job& d = delay_live[i][j];
            // Retag before the zero test, as `sd_reschedule_one` does: the tag
            // is the only thing that invalidates the departure already listed.
            d.tag = ++ps_tag;
            const double scale = gd_cache[i][d.cls];
            if (!(scale > 0.0)) continue;
            Event e;
            e.t = now + ((d.remaining <= 1e-12) ? 1e-12 : svc_delay(i, d.cls, d.remaining / scale));
            if (!std::isfinite(e.t)) continue;
            e.kind = EV_DEPARTURE;
            e.station = i;
            e.cls = d.cls;
            e.slot = std::numeric_limits<std::size_t>::max();
            e.tag = d.tag;
            e.job = d;
            push(e);
        }
    };

    /**
     * The four calls above, fanned out over the whole network when a global
     * dependence couples the stations.
     *
     * A job moving anywhere changes every station's rate at once, so an advance
     * has to book the work EVERY station delivered over the interval that just
     * ended, and a reschedule has to re-time every completion in flight against
     * the refreshed phi. Repeating either is free: an advance over a zero
     * interval books nothing, and a reschedule rescales residual work rather
     * than resampling, so it consumes no variate and lands on the instant one
     * call would have produced. Without a global dependence each call touches
     * exactly the station it names, as before.
     */
    auto gd_advance_all = [&]() {
        for (std::size_t a = 0; a < M; ++a) {
            if (S[a].role == Role::Delay)
                gd_delay_advance(a);
            else if (S[a].role != Role::Queue)
                continue;
            else if (S[a].ps)
                ps_advance_one(a);
            else
                sd_advance_one(a);
        }
    };
    auto gd_reschedule_all = [&]() {
        gd_refresh();
        for (std::size_t a = 0; a < M; ++a) {
            if (S[a].role == Role::Delay)
                gd_delay_reschedule(a);
            else if (S[a].role != Role::Queue)
                continue;
            else if (S[a].ps)
                ps_reschedule_one(a);
            else
                sd_reschedule_one(a);
        }
    };
    auto ps_advance = [&](std::size_t i) {
        if (has_gd) gd_advance_all(); else ps_advance_one(i);
    };
    auto ps_reschedule = [&](std::size_t i) {
        if (has_gd) gd_reschedule_all(); else ps_reschedule_one(i);
    };
    auto sd_advance = [&](std::size_t i) {
        if (has_gd) gd_advance_all(); else sd_advance_one(i);
    };
    auto sd_reschedule = [&](std::size_t i) {
        if (has_gd) gd_reschedule_all(); else sd_reschedule_one(i);
    };

    /**
     * Whether station `j` can admit one more job of class `r` RIGHT NOW,
     * counting the jobs already blocked in front of it.
     *
     * THE CAPACITY TEST EXCLUDES THE BLOCKED JOBS, and reporting includes
     * them. `acc.qlen` carries both, because the reference's
     * effectiveQueueLength adds basBlockedAtDest/bbsBlockedAtDest for the
     * statistics, while `destinationHasCapacity` reads
     * getTotalCustomersAtStation -- the jobs actually AT the station. Testing
     * against the inclusive count DEADLOCKS a station of capacity one: the job
     * blocked in front of it occupies the very slot it is waiting for, so the
     * station can never make room and the upstream server is never released.
     */
    auto dest_has_room = [&](std::size_t j, std::size_t r) -> bool {
        StationState& d = S[j];
        if (d.role != Role::Queue) return true;
        double total = 0.0;
        for (std::size_t k = 0; k < K; ++k) total += acc.qlen[j][k] - d.blocked_at[k];
        return (total + 1.0 <= d.cap) &&
               (acc.qlen[j][r] - d.blocked_at[r] + 1.0 <= d.classcap[r]);
    };

    /** The blocking policy the DESTINATION declares for an arriving class. */
    auto dest_policy = [&](std::size_t j, std::size_t r) -> lang::DropStrategy {
        return (S[j].role == Role::Queue && r < S[j].droprule.size()) ? S[j].droprule[r]
                                                                     : lang::DropStrategy::DROP;
    };

    // ---- finite capacity regions --------------------------------------------
    // At most ONE region per station, which is the reference's own restriction:
    // `fcRegionIndices` is a single index per station, and overlapping regions
    // would need a join over their constraints that no codebase implements.
    std::vector<Region> regions;
    std::vector<int> region_of(M, -1);
    for (const auto& rg : sn.regions) {
        Region R;
        R.name = rg.name;
        R.members.assign(M, false);
        R.class_cap.assign(K, -1.0);
        R.class_size.assign(K, 1.0);
        R.class_weight.assign(K, 1.0);
        R.rule.assign(K, lang::DropStrategy::DROP);
        R.jobs.assign(K, 0.0);
        R.blocked.assign(K, 0.0);
        R.dropped.assign(K, 0.0);
        R.tot_jobs.assign(K, 0.0);
        R.tot_weight.assign(K, 0.0);
        R.tot_mem.assign(K, 0.0);
        R.completed.assign(K, 0.0);
        R.resp_sum.assign(K, 0.0);
        R.resp_cnt.assign(K, 0.0);
        for (std::size_t i = 0; i < M && i < rg.members.size(); ++i)
            if (rg.members[i]) {
                R.members[i] = true;
                if (region_of[i] >= 0)
                    throw UnsupportedError(ErrorKind{"Region"},
                        "SolverLDES (native engine): station '" + sn.stations[i].name +
                        "' belongs to more than one finite capacity region");
                region_of[i] = static_cast<int>(regions.size());
            }
        // `cap(i,r)` is the class-r bound at member i and `cap(i,K)` the global
        // one; -1 is the reference's unbounded sentinel and is kept, because it
        // is compared with != -1 to test MEMBERSHIP as well as boundedness.
        for (std::size_t i = 0; i < rg.cap.size(); ++i) {
            if (i >= M || !R.members[i]) continue;
            for (std::size_t r = 0; r < K && r < rg.cap[i].size(); ++r)
                if (rg.cap[i][r] >= 0.0)
                    R.class_cap[r] = (R.class_cap[r] < 0.0) ? rg.cap[i][r]
                                                            : std::min(R.class_cap[r], rg.cap[i][r]);
            if (rg.cap[i].size() > K && rg.cap[i][K] >= 0.0)
                R.global_cap = (R.global_cap < 0.0) ? rg.cap[i][K]
                                                    : std::min(R.global_cap, rg.cap[i][K]);
        }
        for (double mm : rg.maxmem)
            if (mm >= 0.0) R.max_mem = (R.max_mem < 0.0) ? mm : std::min(R.max_mem, mm);
        for (std::size_t r = 0; r < K && r < rg.rule.size(); ++r) R.rule[r] = rg.rule[r];
        for (std::size_t r = 0; r < K && r < rg.size.size(); ++r)
            R.class_size[r] = num_traits<T>::to_double(rg.size[r]);
        for (std::size_t r = 0; r < K && r < rg.weight.size(); ++r)
            R.class_weight[r] = num_traits<T>::to_double(rg.weight[r]);
        for (std::size_t c = 0; c < rg.lincon_A.rows(); ++c) {
            std::vector<double> row;
            for (std::size_t r = 0; r < rg.lincon_A.cols(); ++r)
                row.push_back(num_traits<T>::to_double(rg.lincon_A(c, r)));
            R.lincon_A.push_back(row);
            R.lincon_b.push_back(c < rg.lincon_b.size() ? num_traits<T>::to_double(rg.lincon_b[c])
                                                        : 0.0);
        }
        regions.push_back(R);
    }

    /**
     * Jobs parked by a WAITQ region: they have NOT entered the region, so they
     * are outside every station's buffer, but they are still in the system and
     * are charged to the station they were trying to enter.
     */
    struct RegionWaiter {
        std::size_t station = 0;
        Job job;
    };
    std::vector<std::vector<RegionWaiter>> region_wait(regions.size());

    /**
     * Whether the service requirement of (station, class) is drawn when the job
     * ARRIVES rather than when it reaches a server.
     *
     * Every time-invariant law is: the two instants give the same distribution,
     * and drawing once on arrival is what the reference engine does. A
     * TIME-INHOMOGENEOUS law is not, because its rate is a function of absolute
     * time and a job that queues is served under a later part of the schedule
     * than the one in force when it joined -- so it waits for `start_service`.
     * Three station kinds cannot wait: a Delay, where the two instants coincide
     * anyway; a processor-sharing station, which never calls `start_service` and
     * holds the requirement itself; and one whose waiting room is RANKED by the
     * sampled size, which must have a size to rank by. All three draw on arrival.
     */
    auto draw_at_arrival = [&](std::size_t i, std::size_t r) -> bool {
        const StationState& s = S[i];
        // A BULK SERVER has no per-job service time at all, only a station-level
        // firing clock, so nothing may be drawn from its process on arrival: one
        // draw per arrival would advance the batch sampler once per JOB instead of
        // once per FIRING and consume the stream the clock reads from.
        if (s.bmsp) return false;
        // Drawn at service start where the reference draws it there; see
        // `StationState::draw_at_start` (closed 2026-11-14).
        if (s.draw_at_start) return false;
        if (s.role != Role::Queue || s.ps || s.size_ordered) return true;
        // An NHPP budget is an Exp(1) in operational time, independent of the
        // instant it is drawn at, so it follows the ordinary rule; drawing it at
        // every entry into service would redraw a preempted job on resume.
        return !s.svc[r].time_varying() || s.svc[r].op_time();
    };

    /**
     * Arm a BULK SERVER's firing clock and record how many jobs the firing will
     * complete.
     *
     * The interval comes from the station's own process, drawn at `now` because a
     * BMMAPt clock is a wall-clock SCHEDULE and a BMAP one simply ignores the
     * instant. The size is whatever block fired, read off the sampler beside the
     * interval and at no extra draw; a MARK the walk may also have returned is
     * DISCARDED, because a completion drives no class switch.
     *
     * A non-cyclic schedule past its horizon yields no interval: the clock is left
     * UNARMED rather than re-armed at zero delay, which would spin at one instant.
     * The jobs present stay present, which is what "the process has stopped" means
     * for a bulk server.
     */
    auto bmsp_arm = [&](std::size_t i) {
        StationState& s = S[i];
        const std::size_t r = s.bmsp_cls;
        const double gap = slot_snap(s.svc[r].next_at(g_svc[i][r], now), "firing interval");
        const int b = s.svc[r].last_batch();
        s.bmsp_pending = (b > 0) ? static_cast<std::size_t>(b) : 1;
        if (!(gap > 0.0) && s.svc[r].time_varying()) return;
        Event e;
        e.t = now + gap;
        e.kind = EV_DEPARTURE;
        e.station = i;
        e.cls = r;
        e.slot = 0;
        e.tag = ++ps_tag;
        s.bmsp_tag = e.tag;
        push(e);
    };

    auto start_service = [&](std::size_t i, std::size_t slot, const Job& job_in) {
        StationState& s = S[i];
        Job job = job_in;
        // A TIME-INHOMOGENEOUS law is drawn HERE, at the instant service begins,
        // because its rate is a function of absolute time: a duration drawn when
        // the job ARRIVED would be governed by the schedule in force while the
        // job was still waiting, which is not the schedule that serves it. The
        // arrival path leaves the draw to this one (see `draw_at_arrival`), so
        // there is exactly one draw per service and the modulating phase a MAPt
        // carries is never advanced by a discarded sample.
        bool drew = false;
        // A ROUND-ROBIN job back from a quantum expiry RESUMES: it owes its
        // residual and is never redrawn, by a time-inhomogeneous law or a pool.
        const bool rr_resumed = s.rr && job.elapsed > 0.0;
        if (s.rr) job.order_time = -1.0;
        // A pool declaring its own law for the class draws below and nowhere
        // else, so the station-level law is not sampled as well: one service,
        // one variate, as `generateHeteroServiceTime` takes it.
        // An init_jobs residual is the work still owed and is never redrawn.
        const bool pool_law = s.has_pools && s.type_has_svc[s.server_type[slot]][job.cls];
        if (!draw_at_arrival(i, job.cls) && !rr_resumed && !pool_law && !job.preset) {
            job.service = sp_draw_svc(i, job.cls, s.svc[job.cls], g_svc[i][job.cls], now);
            job.remaining = job.service;
            job.elapsed = 0.0;
            drew = true;
        }
        // A RESUMED job owes its residual; a RESTARTED one draws afresh and
        // discards what it had done, which is the whole of the PR/PI split.
        if (!drew && s.preemptive && !s.resume && job.elapsed > 0.0) {
            job.service = sp_draw_svc(i, job.cls, s.svc[job.cls], g_svc[i][job.cls], now);
            job.remaining = job.service;
            job.elapsed = 0.0;
        }
        // A POOLED STATION DRAWS THE SERVICE FROM THE POOL, and it can only be
        // drawn here: the law depends on which server takes the job, and that
        // is not known until the slot is assigned. The draw made on arrival is
        // the station's class-level default and stands as the NOMINAL size the
        // size-based disciplines order the waiting room by; the duration
        // actually served is this one. A pool that declares no law of its own
        // for the class keeps that nominal draw, so it costs no extra variate.
        if (s.has_pools && !(s.preemptive && s.resume && job.elapsed > 0.0) && !rr_resumed &&
            !job.preset) {
            const std::size_t ty = s.server_type[slot];
            if (s.type_has_svc[ty][job.cls]) {
                job.service = slot_snap(
                    s.type_svc[ty][job.cls].next_at(g_hsvc[i][ty][job.cls], now),
                    "service time");
                job.remaining = job.service;
                job.elapsed = 0.0;
            }
        }
        s.server[slot] = job;
        s.server_busy[slot] = true;
        s.server_start[slot] = now;
        s.server_tag[slot] = ++ps_tag;
        // A JOB DECLARING SERVER PARALLELISM SEIZES ITS WHOLE SET HERE, and the
        // extras are recorded against the primary so that releasing that one
        // releases them together. `free_slot_for` has already refused a station
        // with fewer than n idle slots, so coming up short is an inconsistency
        // in this engine rather than a busy station, and is reported as one.
        double occupied = 1.0;
        if (s.has_parallelism && s.parallelism[job.cls] > 1) {
            const std::size_t need = s.parallelism[job.cls];
            std::vector<std::size_t> extras;
            for (std::size_t sl = 0; sl < s.nservers && extras.size() + 1 < need; ++sl) {
                if (sl == slot || s.server_busy[sl] || s.server_blocked[sl] || s.server_held[sl])
                    continue;
                s.server_busy[sl] = true;
                extras.push_back(sl);
            }
            if (extras.size() + 1 < need)
                throw InputError("SolverLDES (native engine): station '" + sn.stations[i].name +
                                 "' started a job holding " + std::to_string(need) +
                                 " servers with only " + std::to_string(extras.size() + 1) +
                                 " free");
            s.held_extra[slot] = extras;
            occupied = static_cast<double>(need);
        }
        acc.update_busy(i, job.cls, now);
        // SERVERS OCCUPIED, not jobs in service: a job holding n slots for the
        // whole of its service contributes n/c to the utilization, not 1/c.
        acc.busy[i][job.cls] += occupied;
        // ROUND ROBIN: a FRESH QUANTUM at every entry into service, armed in
        // wall-clock time and before the zero-rate test below, because the
        // slice runs out whether or not the server is up. Departure and expiry
        // are both in the list; whichever comes first invalidates the other
        // (the departure clears `rr_qtag`, the expiry retires `server_tag`).
        if (s.rr) {
            s.rr_qtag[slot] = ++ps_tag;
            Event qe;
            qe.t = now + slot_snap(s.rr_quantum[job.cls].next(g_rr[i][job.cls]), "quantum");
            qe.kind = EV_QUANTUM;
            qe.station = i;
            qe.cls = job.cls;
            qe.slot = slot;
            qe.tag = s.rr_qtag[slot];
            push(qe);
        }
        // A ZERO RATE SCHEDULES NOTHING, it does not schedule a departure at
        // t = infinity. A job that enters service while the server is down
        // holds the slot with its residual intact and gets its departure back
        // from the repair's reschedule; pushing `now + remaining/0` instead
        // puts an infinite timestamp in the event list, which the run then
        // pops and processes with now = inf.
        const double scale0 = rate_scaling(i, job.cls);
        if (!(scale0 > 0.0)) return;
        Event e;
        e.t = now + svc_delay(i, job.cls, job.remaining / scale0);
        if (!std::isfinite(e.t)) return;  // a non-cyclic rate ran out: the job holds the server
        e.kind = EV_DEPARTURE;
        e.station = i;
        e.cls = job.cls;
        e.slot = slot;
        e.tag = s.server_tag[slot];
        push(e);
    };

    /**
     * Free the slots a job held BESIDE its primary one, and answer how many
     * servers it occupied in all.
     *
     * One at a station that declares no parallelism, which is every caller's
     * previous behaviour; calling it twice on the same slot is harmless, which
     * matters because a blocked slot is released once at the completion that
     * blocked it and again when the handoff finally goes through.
     */
    auto release_slots = [&](std::size_t i, std::size_t slot) -> double {
        StationState& s = S[i];
        if (!s.has_parallelism || slot >= s.held_extra.size()) return 1.0;
        std::vector<std::size_t>& extras = s.held_extra[slot];
        if (extras.empty()) return 1.0;
        for (std::size_t j = 0; j < extras.size(); ++j) s.server_busy[extras[j]] = false;
        const double n = static_cast<double>(extras.size() + 1);
        extras.clear();
        return n;
    };

    /**
     * Start the next waiting job on the slot just freed, or leave the slot idle.
     *
     * SERVER PARALLELISM IS HEAD-OF-LINE: the job the station's own order takes
     * next needs n slots free at once, and when the station cannot offer them it
     * WAITS rather than serving whoever behind it would fit. Skipping ahead to a
     * job that fits is a different discipline, not the same one under load.
     */
    auto serve_next_on_slot = [&](std::size_t i, std::size_t sl) {
        if (!buffer_has_for_slot(i, sl)) return;
        Job nextjob = buffer_pop_for_slot(i, sl);
        if (S[i].has_parallelism && free_slot_count(i) < S[i].parallelism[nextjob.cls]) {
            buffer_push(i, nextjob);
            return;
        }
        start_service(i, sl, nextjob);
    };

    // ---- setup / delay-off, per server (see StationState::has_setup) ----------

    /** OFF -> SETUP under class `cls`'s law (`Solver_ssj.startServerSetup`). */
    auto power_setup = [&](std::size_t i, std::size_t sl, std::size_t cls) {
        StationState& s = S[i];
        s.power[sl] = PW_SETUP;
        Event e;
        // A class with no setup law of its own powers the server up in no time,
        // which is the reference's zero from `generateSetupTime`.
        e.t = now + (s.has_setup_law[cls] ? s.setup_law[cls].next(g_setup[i][cls]) : 0.0);
        e.kind = EV_SETUP;
        e.station = i;
        e.cls = cls;
        e.slot = sl;
        e.tag = ++s.power_tag[sl];
        push(e);
    };
    /** DELAYOFF -> ACTIVE: the pending power-down is dropped (`cancelDelayoff`). */
    auto power_cancel = [&](std::size_t i, std::size_t sl) {
        StationState& s = S[i];
        ++s.power_tag[sl];
        s.power[sl] = PW_ACTIVE;
    };
    /**
     * A server freed by class `cls` with nobody waiting: DELAYOFF under that
     * class's law (`startServerDelayoff`), or OFF at once under a zero one.
     */
    auto power_down = [&](std::size_t i, std::size_t sl, std::size_t cls) {
        StationState& s = S[i];
        if (!s.powers_down_after(cls)) return;
        ++s.power_tag[sl];
        if (!s.has_doff_law[cls]) {
            s.power[sl] = PW_OFF;
            return;
        }
        s.power[sl] = PW_DELAYOFF;
        Event e;
        e.t = now + s.doff_law[cls].next(g_doff[i][cls]);
        e.kind = EV_SETUP;
        e.station = i;
        e.cls = cls;
        e.slot = sl;
        e.tag = s.power_tag[sl];
        push(e);
    };
    /**
     * The server an arriving job of class `cls` claims at a setup station, or
     * `s.nservers` for none (`findFreeServerImpl` / `findFreeServerOfType`):
     * the first ACTIVE idle server, else the first DELAYOFF one, else the first
     * OFF one, inside the pool the station's policy picks over the pools that
     * hold any non-busy server.
     */
    auto setup_pick = [&](std::size_t i, std::size_t cls) -> std::size_t {
        StationState& s = S[i];
        std::size_t lo = 0, hi = s.nservers;
        if (s.has_pools) {
            power_blind = true;
            const std::size_t any = free_slot_for(i, cls);
            power_blind = false;
            if (any >= s.nservers) return s.nservers;
            const std::size_t t = s.server_type[any];
            lo = s.type_first[t];
            hi = lo + s.type_count[t];
        }
        for (std::size_t sl = lo; sl < hi; ++sl)
            if (slot_ok_for(s, sl, cls)) return sl;
        for (std::size_t sl = lo; sl < hi; ++sl)
            if (s.power[sl] == PW_DELAYOFF) return sl;
        for (std::size_t sl = lo; sl < hi; ++sl)
            if (s.power[sl] == PW_OFF) return sl;
        return s.nservers;
    };

    /**
     * Interrupt the job in `slot` and return it to the waiting room.
     *
     * Its residual work and attained service are carried on the job, so a
     * resume needs no side table; the tag is left stale, which is how the
     * departure event already in the list is neutralised.
     */
    auto preempt = [&](std::size_t i, std::size_t slot) {
        StationState& s = S[i];
        Job job = s.server[slot];
        const double served = svc_work(i, job.cls, s.server_start[slot], now);
        job.remaining = std::max(0.0, job.remaining - served);
        job.elapsed += served;
        s.server_busy[slot] = false;
        s.server_tag[slot] = 0;
        const double freed = release_slots(i, slot);
        acc.update_busy(i, job.cls, now);
        acc.busy[i][job.cls] -= freed;
        // The job stays in the system: its queue length is unchanged, and it
        // re-enters the waiting room under the station's own order.
        buffer_push(i, job);
    };

    /**
     * Advance a polling server one leg, or park it.
     *
     * `poll_serve` starts the next job at the buffer the server stands at;
     * `poll_advance` walks it to the next buffer, paying that leg's switchover.
     * The walk stops after a full lap of zero-time legs that found no work, or
     * the server would spin forever at the same simulated instant.
     */
    std::function<void(std::size_t)> poll_serve;
    std::function<void(std::size_t)> poll_advance;
    /** Next move of an extended polling server (`poll_ext`); see below. */
    std::function<void(std::size_t, bool)> poll_ext_advance;

    /**
     * The slot holding the polling server's one job, or `s.nservers` when it
     * holds none. A polling server serves ONE job at a time (Java
     * `customersInService == 0` gates every start), but at a station with
     * HETEROGENEOUS SERVER POOLS that job sits on the slot of the pool the
     * station's policy picked (`pollingStartService` ->
     * `findFreeServerForClass`), not necessarily on slot 0.
     */
    auto poll_slot = [&](const StationState& s) -> std::size_t {
        for (std::size_t sl = 0; sl < s.nservers; ++sl)
            if (s.server_busy[sl] || s.server_blocked[sl] || s.server_held[sl]) return sl;
        return s.nservers;
    };

    /**
     * Open a visit at the buffer the server has just polled.
     *
     * The budget is fixed AT THE POLLING INSTANT: EXHAUSTIVE serves until the
     * buffer empties, K-LIMITED at most K, GATED exactly the jobs found there
     * (later arrivals wait for the next visit), G-LIMITED at most K of the jobs
     * found there, and DECREMENTING until the
     * buffer is one shorter than it was found. GATED and DECREMENTING are NOT
     * one-job visits; serving one job per visit is 1-limited, a different and
     * slower discipline.
     */
    auto poll_open_visit = [&](StationState& s) {
        std::size_t found = 0;
        for (const Job& j : s.buffer)
            if (j.cls == s.poll_at) ++found;
        switch (s.poll_type) {
            case lang::PollingType::KLIMITED: s.poll_budget = s.poll_k; break;
            case lang::PollingType::GATED: s.poll_budget = found; break;
            case lang::PollingType::GLIMITED: s.poll_budget = std::min(s.poll_k, found); break;
            case lang::PollingType::DECREMENTING:
                s.poll_budget = std::numeric_limits<std::size_t>::max();
                s.poll_gate = found;
                break;
            case lang::PollingType::EXHAUSTIVE:
            default: s.poll_budget = std::numeric_limits<std::size_t>::max(); break;
        }
    };

    poll_serve = [&](std::size_t i) {
        StationState& s = S[i];
        if (poll_slot(s) < s.nservers) return;
        // Only the class the server currently stands at may be served.
        std::size_t at = s.buffer.size();
        std::size_t waiting = 0;
        for (std::size_t j = 0; j < s.buffer.size(); ++j)
            if (s.buffer[j].cls == s.poll_at) {
                ++waiting;
                if (at == s.buffer.size() || s.buffer[j].t_arr < s.buffer[at].t_arr) at = j;
            }
        // DECREMENTING ends the visit once the buffer has fallen to one below
        // the count found at the polling instant.
        const bool decremented =
            s.poll_type == lang::PollingType::DECREMENTING && waiting < s.poll_gate;
        // A non-preemptive visit timer that expired during the last service
        // ends the visit at that completion, whatever the discipline.
        const bool timed_out = s.poll_ext && s.poll_expired;
        if (at == s.buffer.size() || s.poll_budget == 0 || decremented || timed_out) {
            poll_advance(i);
            return;
        }
        Job job = s.buffer[at];
        jpq_remove_at(s.buffer, at, s.cmp);
        if (s.poll_type == lang::PollingType::GATED || s.poll_type == lang::PollingType::KLIMITED
            || s.poll_type == lang::PollingType::GLIMITED)
            --s.poll_budget;
        // A pooled station hands the job to the pool its policy picks and serves
        // it at that pool's law, as the reference's `pollingStartService` does;
        // `ldes_engine_reject` has refused a class no pool accepts.
        std::size_t slot = 0;
        if (s.has_pools) {
            slot = free_slot_for(i, job.cls);
            if (slot >= s.nservers)
                throw InputError("SolverLDES (native engine): polling station '" + sn.stations[i].name +
                                 "' found no free pool for class '" + sn.classes[job.cls].name +
                                 "' with its server idle");
        }
        start_service(i, slot, job);
    };

    poll_advance = [&](std::size_t i) {
        StationState& s = S[i];
        if (s.poll_ext) {
            // end of a visit under a table, an LD order or a visit timer
            s.poll_timer_tag = 0;
            s.poll_expired = false;
            poll_ext_advance(i, false);
            return;
        }
        for (std::size_t step = 0; step < K; ++step) {
            const std::size_t from = s.poll_at;
            const std::size_t next = (from + 1) % K;
            // Takagi's r_i: the leg OUT of `from` is charged the switchover
            // stored against `from`, not against the buffer being entered.
            if (s.has_switchover[from]) {
                s.poll_switching = true;
                Event e;
                e.t = now + s.switchover[from].next(g_aux[i]);
                e.kind = EV_SWITCHOVER;
                e.station = i;
                e.cls = next;
                push(e);
                return;
            }
            s.poll_at = next;
            poll_open_visit(s);
            bool has_work = false;
            for (const Job& j : s.buffer)
                if (j.cls == next) {
                    has_work = true;
                    break;
                }
            if (has_work) {
                poll_serve(i);
                return;
            }
        }
        // A whole lap of zero-time legs found nothing. Parking is the only
        // alternative to spinning at this instant, and it is unobservable: the
        // next arrival restarts the server.
        s.poll_parked = true;
    };

    // ---- polling extensions: tables, load-dependent orders, visit timers ----

    auto poll_has_work = [&](const StationState& s, std::size_t r) -> bool {
        for (const Job& j : s.buffer)
            if (j.cls == r) return true;
        return false;
    };
    auto poll_count = [&](const StationState& s, std::size_t r) -> long {
        long n = 0;
        for (const Job& j : s.buffer)
            if (j.cls == r) ++n;
        return n;
    };
    /** A draw of class c's visit timer law (0 for an Immediate law). */
    auto poll_sample_timer = [&](std::size_t i, std::size_t c) -> double {
        StationState& s = S[i];
        if (!s.poll_has_tlaw[c]) return 0.0;
        return std::max(0.0, s.poll_tlaw[c].next(g_aux[i]));
    };
    auto poll_park_at = [&](StationState& s, std::size_t pos) {
        s.poll_pos = pos;
        s.poll_at = s.poll_ring[pos];
        s.poll_parked = true;
    };

    /**
     * Open a visit at position p, whose buffer holds work. The visit timer is
     * `holding` under GLOBAL, a fresh draw of the class law under LOCAL, and
     * absent otherwise. The first service of a visit always starts: a zero
     * holding time lets the visit serve exactly one job.
     */
    auto poll_start_visit = [&](std::size_t i, std::size_t p, double holding) {
        StationState& s = S[i];
        const std::size_t r = s.poll_ring[p];
        s.poll_pos = p;
        s.poll_at = r;
        s.poll_parked = false;
        s.poll_timer_tag = 0;
        s.poll_expired = false;
        poll_open_visit(s);
        bool zero_hold = false;
        if (s.poll_timer != lang::PollingTimer::NONE) {
            if (s.poll_timer == lang::PollingTimer::LOCAL) holding = poll_sample_timer(i, r);
            if (holding > 0.0) {
                s.poll_timer_tag = ++ps_tag;
                Event e;
                e.t = now + holding;
                e.kind = EV_POLL_TIMER;
                e.station = i;
                e.cls = r;
                e.tag = s.poll_timer_tag;
                push(e);
            } else {
                zero_hold = true;
            }
        }
        poll_serve(i);
        if (zero_hold) s.poll_expired = true;
    };

    /**
     * The server (or token) reaches position p: opens a visit there, answering
     * true, or passes. Under GLOBAL the token rotation timer of the class
     * restarts at every arrival, and the visit holds the server only for what
     * was left of the previous rotation (timed token).
     */
    auto poll_arrive_at = [&](std::size_t i, std::size_t p) -> bool {
        StationState& s = S[i];
        const std::size_t r = s.poll_ring[p];
        const bool non_empty = poll_has_work(s, r);
        if (s.poll_timer == lang::PollingTimer::GLOBAL) {
            if (!s.poll_trt_ready) {
                // every rotation timer runs from t = 0
                for (std::size_t c = 0; c < K; ++c)
                    if (s.poll_polled[c]) s.poll_trt[c] = poll_sample_timer(i, c);
                s.poll_trt_ready = true;
            }
            const double remaining = s.poll_trt[r] - now;
            s.poll_trt[r] = now + poll_sample_timer(i, r);
            if (remaining > 0.0 && non_empty) {
                poll_start_visit(i, p, remaining);
                return true;
            }
            return false;
        }
        if (non_empty) {
            poll_start_visit(i, p, -1.0);
            return true;
        }
        return false;
    };

    /**
     * Load-dependent choice at the end of a visit at buffer i
     * (`State.pollingChoose`): the buffer to visit next, or K to park at i.
     */
    auto poll_ld_choose = [&](const StationState& s, std::size_t i0) -> std::size_t {
        if (s.poll_order == lang::PollingOrder::THRESHOLD &&
            poll_count(s, s.poll_thr_class) > s.poll_thr_l)
            return s.poll_thr_class;
        if (s.poll_order == lang::PollingOrder::LQF) {
            long best = 0;
            std::size_t j = K, p = i0;
            for (std::size_t step = 0; step < K; ++step) {
                p = (p + 1) % K;
                if (!s.poll_polled[p]) continue;
                const long n = poll_count(s, p);
                if (n > best) {
                    best = n;
                    j = p;
                }
            }
            return j;
        }
        // SKIPEMPTY, and THRESHOLD below the threshold
        std::size_t p = i0;
        for (std::size_t step = 0; step < K; ++step) {
            p = (p + 1) % K;
            if (s.poll_polled[p] && poll_has_work(s, p)) return p;
        }
        return K;
    };

    auto poll_schedule_leg = [&](std::size_t i, std::size_t dest, double t) {
        StationState& s = S[i];
        s.poll_switching = true;
        s.poll_parked = false;
        Event e;
        e.t = now + t;
        e.kind = EV_SWITCHOVER;
        e.station = i;
        e.cls = dest;  // the POSITION the server reaches
        push(e);
    };

    /**
     * Next move of an extended polling server (`State.pollingAdvance`). With
     * `arrived` the server stands at its current position (it has just
     * completed a leg into it, or it is parked there and a job arrived);
     * otherwise it has just ended a visit there.
     */
    poll_ext_advance = [&](std::size_t i, bool arrived) {
        StationState& s = S[i];
        if (s.poll_order != lang::PollingOrder::CYCLIC) {
            const std::size_t i0 = s.poll_pos;
            if (arrived && poll_has_work(s, i0)) {
                poll_start_visit(i, i0, -1.0);
                return;
            }
            const std::size_t j = poll_ld_choose(s, i0);
            if (j >= K) {
                poll_park_at(s, i0);  // wait at the buffer just left
                return;
            }
            // j == i0 is a new visit with no switchover; otherwise pay i0's leg
            const double t = (j == i0 || !s.poll_has_leg[i0]) ? 0.0 : s.poll_leg[i0].next(g_aux[i]);
            if (t > 0.0) {
                s.poll_at = i0;
                poll_schedule_leg(i, j, t);
            } else {
                poll_start_visit(i, j, -1.0);
            }
            return;
        }
        // Fixed order (table or cyclic ring): walk the positions
        const std::size_t m = s.poll_ring.size();
        const std::size_t start = s.poll_pos;
        std::size_t p = start;
        if (arrived && poll_arrive_at(i, p)) return;
        for (std::size_t step = 0; step < m; ++step) {
            const std::size_t p2 = (p + 1) % m;
            const double t = s.poll_has_leg[p] ? s.poll_leg[p].next(g_aux[i]) : 0.0;
            if (t > 0.0) {
                s.poll_pos = p;
                s.poll_at = s.poll_ring[p];
                poll_schedule_leg(i, p2, t);
                return;
            }
            p = p2;
            if (poll_arrive_at(i, p)) return;
        }
        // a full lap of zero-time legs found no work: park where the walk began
        poll_park_at(s, start);
    };

    /**
     * Expiry of a visit timer. Non-preemptive: the job in service completes
     * and the visit ends with it. Preemptive: the job returns to the head of
     * its buffer (its arrival stamp is unchanged, so the visit order serves it
     * first), to restart with a fresh service draw at a later visit, and the
     * server leaves at once.
     */
    auto poll_timer_expired = [&](std::size_t i, std::uint64_t tag) {
        StationState& s = S[i];
        if (!s.poll_ext || s.poll_timer_tag != tag || tag == 0) return;  // a cancelled timer
        s.poll_timer_tag = 0;
        const std::size_t ps0 = poll_slot(s);
        if (!s.poll_preempt || ps0 >= s.nservers || !s.server_busy[ps0] || s.server_blocked[ps0]) {
            s.poll_expired = true;
            return;
        }
        Job job = s.server[ps0];
        acc.update_busy(i, job.cls, now);
        acc.busy[i][job.cls] -= 1.0;
        // freeing the slot and clearing its tag neutralises the departure
        // already in the event list
        s.server_busy[ps0] = false;
        s.server_tag[ps0] = 0;
        if (draw_at_arrival(i, job.cls)) {
            job.service = sp_draw_svc(i, job.cls, s.svc[job.cls], g_svc[i][job.cls], now);
            job.remaining = job.service;
        }
        job.elapsed = 0.0;
        buffer_push(i, job);
        s.poll_expired = false;
        poll_ext_advance(i, false);
    };

    // ---- admission ---------------------------------------------------------

    /**
     * Reschedule the aggregate completion of a pass-and-swap station.
     *
     * ONE CLOCK FOR THE WHOLE STATION, at the total rate mu(c) of its ordered
     * list, and the position that completes is drawn from the per-position
     * INCREMENTS. Scheduling one clock per job instead would need each job's
     * marginal rate to be constant, which is exactly what an order-independent
     * station does not have: every arrival and departure changes every other
     * job's rate.
     */
    std::function<void(std::size_t)> pas_reschedule = [&](std::size_t i) {
        StationState& s = S[i];
        if (s.pas_list.empty()) return;
        std::vector<std::size_t> seq;
        for (const Job& j : s.pas_list) seq.push_back(j.cls);
        const double total = s.pas_rate(seq);
        if (!(total > 0.0)) return;
        s.pas_tag = ++ps_tag;
        Event e;
        e.t = now + (-std::log(uniform01(g_aux[i])) / total);
        e.kind = EV_DEPARTURE;
        e.station = i;
        e.cls = 0;
        e.tag = s.pas_tag;
        e.slot = std::numeric_limits<std::size_t>::max();
        push(e);
    };

    /**
     * The position that completes, drawn from the per-position rate increments,
     * and the job that actually departs after the swap chain.
     */
    auto pas_complete = [&](std::size_t i) -> Job {
        StationState& s = S[i];
        std::vector<std::size_t> seq;
        for (const Job& j : s.pas_list) seq.push_back(j.cls);
        std::vector<double> inc(seq.size(), 0.0);
        double prev = 0.0, total = 0.0;
        for (std::size_t p = 0; p < seq.size(); ++p) {
            std::vector<std::size_t> pre(seq.begin(),
                                         seq.begin() + static_cast<std::ptrdiff_t>(p + 1));
            const double cur = s.pas_rate(pre);
            inc[p] = std::max(0.0, cur - prev);
            prev = cur;
            total += inc[p];
        }
        std::size_t pos = 0;
        if (total > 0.0) {
            const double u = uniform01(g_routing) * total;
            double acc2 = 0.0;
            for (std::size_t p = 0; p < inc.size(); ++p) {
                acc2 += inc[p];
                if (u < acc2) {
                    pos = p;
                    break;
                }
            }
        }
        // The swap chain: from `pos`, walk forward to the last position the swap
        // graph can reach. That job departs and the chain shifts back into the
        // hole at `pos`. An empty graph makes the chain trivial, which is the
        // plain order-independent station.
        std::vector<std::size_t> chain(1, pos);
        std::size_t moving = seq[pos], cur = pos;
        while (true) {
            std::size_t nxt = seq.size();
            for (std::size_t j = cur + 1; j < seq.size(); ++j) {
                const bool swappable =
                    s.pas_swap.empty() ||
                    (moving < s.pas_swap.size() && seq[j] < s.pas_swap[moving].size() &&
                     s.pas_swap[moving][seq[j]]);
                if (swappable) {
                    nxt = j;
                    break;
                }
            }
            if (nxt >= seq.size()) break;
            chain.push_back(nxt);
            moving = seq[nxt];
            cur = nxt;
        }
        Job departing = s.pas_list[chain.back()];
        std::vector<Job> arr = s.pas_list;
        for (std::size_t k = 0; k + 1 < chain.size(); ++k)
            arr[chain[k + 1]] = s.pas_list[chain[k]];
        std::vector<Job> survivors;
        for (std::size_t k = 0; k < arr.size(); ++k)
            if (k != chain.front()) survivors.push_back(arr[k]);
        s.pas_list = survivors;
        return departing;
    };
    /**
     * Admit a job at station `i`, or drop it when the station is full.
     *
     * `from` is the station the job comes from, or M for an arrival that enters
     * from outside the network. IT IS NOT BOOKKEEPING: a hop BETWEEN TWO
     * MEMBERS of the same finite capacity region does not cross the region
     * boundary, so the job must neither be re-tested against the region's caps
     * nor counted into it again. Without that test an intra-region hop adds one
     * to the region on arrival and removes nothing on departure, so occupancy
     * grows by one per hop until every arrival is refused and the run never
     * completes another job.
     */
    // The main departure site leaves the region BEFORE routing and sets `hop_old_cls` to the departing class. A hop
    // into the same region is then re-gated like an arrival; one that also SWITCHES class crosses the border, as in
    // JMT and the Java engine (the ClassSwitch node sits outside the region), so it first completes and releases the
    // waiters, and a freed per-class or linear slot is never left idle.
    std::size_t hop_old_cls = K;
    std::function<void(std::size_t)> release_region;  ///< defined below, called by admit on a class-switching hop
    /// Region wait of the waiter release_region is re-admitting; admit takes it onto the job and clears it.
    double pending_region_wait = 0.0;
    // Set by the region release only: the parked job keeps the SIRO key it was given when it first tried
    // to enter, as `tryReleaseBlockedCustomers` re-admits the very Customer it parked.
    bool pending_keep_rank = false;
    bool hop_internal = false;  ///< set by admit when the hop stayed inside a region, read by the departure site
    /// Set by the retrial site for the next admit only: a job re-offering itself from the orbit decided to join
    /// already, so it is not asked to balk again (Java `arriveAtQueueFromRetrial` skips the test likewise).
    bool pending_retry = false;
    /// Set by the retrial site when an orbiting job takes a free server: it is already counted in the station
    /// population and keeps its first arrival time, so admit must neither count it again nor re-test its admission.
    bool pending_orbit_exit = false;
    /// Set by the init_jobs injection for the next admit only: the job is already present, so it keeps the arrival
    /// instants it was given and is not asked to balk.
    bool pending_preset = false;

    // ---- the retrial orbit (see StationState::retrial) ------------------------------------------------------
    auto retrial_server_free = [&](std::size_t i, std::size_t cls) -> bool {
        StationState& s = S[i];
        if (s.ps) return s.ps_jobs.size() < s.nservers;
        return free_slot_for(i, cls) < s.nservers;
    };
    auto orbit_tick = [&](std::size_t i) {
        StationState& s = S[i];
        const double dt = now - s.orbit_last;
        if (dt > 0.0)
            for (std::size_t r = 0; r < K; ++r) s.tot_orbit[r] += s.orbit_size[r] * dt;
        s.orbit_last = now;
    };
    // LINEAR: every orbiting job carries its own clock, tagged with its id. CONSTANT: one clock serves the whole
    // (station, class) orbit, tagged 0, and is given to the oldest member when it fires.
    auto arm_retrial = [&](std::size_t i, std::size_t c, std::uint64_t id) {
        StationState& s = S[i];
        if (s.retrial_policy[c] == 2) {
            if (s.const_pending[c] || s.orbit[c].empty()) return;
            s.const_pending[c] = true;
            id = 0;
        }
        Event e;
        e.t = now + s.retrial[c].next(g_retr[i][c]);
        e.kind = EV_RETRIAL;
        e.station = i;
        e.cls = c;
        e.tag = id;
        push(e);
    };
    auto orbit_join = [&](std::size_t i, Job job) {
        StationState& s = S[i];
        const std::size_t c = job.cls;
        orbit_tick(i);
        s.orbit_size[c] += 1.0;
        job.t_arr = now;
        job.id = ++job_id;
        job.attempts = 0;
        job.deadline = now + classdeadline[c];
        sd_advance(i);
        acc.update_qlen(i, c, now);
        acc.qlen[i][c] += 1.0;
        acc.arrived[i][c] += 1.0;
        bp.track(i, c, +1, now);
        s.orbit[c].push_back(job);
        if (s.has_orbit_abandon[c]) {
            Event e;
            e.t = now + s.orbit_abandon[c].next(g_svc[i][c]);
            e.kind = EV_ORBIT_ABANDON;
            e.station = i;
            e.cls = c;
            e.tag = job.id;
            push(e);
        }
        arm_retrial(i, c, job.id);
        sd_reschedule(i);
    };
    // Takes the orbit job at position `at` out of the orbit; `leaves` also takes it out of the station.
    auto orbit_leave = [&](std::size_t i, std::size_t c, std::size_t at, bool leaves) {
        StationState& s = S[i];
        orbit_tick(i);
        s.orbit_size[c] -= 1.0;
        s.orbit[c].erase(s.orbit[c].begin() + static_cast<std::ptrdiff_t>(at));
        if (leaves) {
            sd_advance(i);
            acc.update_qlen(i, c, now);
            acc.qlen[i][c] -= 1.0;
            bp.track(i, c, -1, now);
            sd_reschedule(i);
        }
    };

    std::function<bool(std::size_t, Job, std::size_t)> admit =
        [&](std::size_t i, Job job, std::size_t from) -> bool {
        StationState& s = S[i];
        const double rwait = pending_region_wait;
        pending_region_wait = 0.0;
        const bool is_retry = pending_retry;
        pending_retry = false;
        const bool from_orbit = pending_orbit_exit;
        pending_orbit_exit = false;
        const bool preset = pending_preset;
        pending_preset = false;
        const bool keep_rank = pending_keep_rank;
        pending_keep_rank = false;
        // THE SIRO KEY IS DRAWN HERE, BEFORE ANY TEST THAT CAN REFUSE THE JOB. The reference draws it in the
        // Customer constructor, which runs before `arriveAtQueue` decides anything, so a job dropped by a full
        // buffer, refused or parked by a region, balked or sent to the orbit has already consumed one. Drawing it
        // only on admission (as before 2026-11-14) left the siroRng band one draw behind per refusal.
        if (!keep_rank) job.rank = g_siro.aux.next_double();
        if (s.off[job.cls])
            throw InputError("SolverLDES (native engine): a job of class '" +
                             sn.classes[job.cls].name + "' reached station '" +
                             sn.stations[i].name + "', which does not serve it");
        // THE REGION IS CONSULTED FIRST. Its cap spans stations, so a job may
        // be refused entry to a station that has room of its own; testing the
        // station first and the region second would admit into the buffer and
        // then have to unwind it. The test is on MEMBERSHIP ALONE, exactly as
        // on the departure side: a Delay is capped by the region like any other
        // member, and gating entry on Role::Queue while the exit is ungated
        // drains the occupancy below zero, after which nothing is ever refused.
        int rgi = region_of[i];
        if (rgi >= 0 && from < M && region_of[from] == rgi) {
            const std::size_t oc = hop_old_cls;
            hop_old_cls = K;
            if (oc < K) {
                // The main departure site has already left the region: the job is gated like an arrival, and a
                // class-switching hop first completes and releases the waiters, the ClassSwitch being outside
                hop_internal = true;
                if (oc != job.cls) {
                    const std::size_t rg = static_cast<std::size_t>(rgi);
                    regions[rg].completed[oc] += 1.0;
                    release_region(rg);
                }
            } else {
                rgi = -1;  // any other departure site keeps the job counted inside: it stays inside
            }
        }
        if (rgi >= 0) {
            Region& R = regions[static_cast<std::size_t>(rgi)];
            if (R.would_exceed(job.cls)) {
                R.update(now);
                if (R.drops(job.cls)) {
                    R.dropped[job.cls] += 1.0;
                    dropped[i][job.cls] += 1.0;
                    return false;
                }
                // WAITQ: parked outside the region, still in the system.
                RegionWaiter w;
                w.station = i;
                w.job = job;
                w.job.t_arr = now;
                w.job.id = ++job_id;
                region_wait[static_cast<std::size_t>(rgi)].push_back(w);
                R.blocked[job.cls] += 1.0;
                return true;
            }
        }

        // Kendall's K counts the jobs HELD by the station, waiting and in
        // service alike; a per-class buffer caps its own class on top of that.
        // At a retrial station the orbit is held too (see StationState::retrial),
        // so a full station there is a full orbit and the job is lost.
        if (s.role == Role::Queue && !from_orbit) {
            double total = 0.0;
            for (std::size_t r = 0; r < K; ++r) total += acc.qlen[i][r] - s.blocked_at[r];
            if (total + 1.0 > s.cap ||
                acc.qlen[i][job.cls] - s.blocked_at[job.cls] + 1.0 > s.classcap[job.cls]) {
                if (s.has_retrial[job.cls]) s.retrial_lost[job.cls] += 1.0;
                dropped[i][job.cls] += 1.0;
                if (sp_on) spt.drop(i, job.cls);
                // A job lost to a full STATION buffer did arrive there: CTMC and JMT report the
                // offered rate as ArvR (M/M/1/2 at lambda 0.8: ArvR 0.8, Tput 0.59), as does the JAR
                // engine. A REGION drop above is not counted: the job never reaches the member.
                acc.arrived[i][job.cls] += 1.0;
                return false;
            }
            // A RETRIAL STATION HAS NO WAITING ROOM: a job of a retrial class
            // that finds every server busy joins the orbit at once.
            if (s.has_retrial[job.cls] && !retrial_server_free(i, job.cls)) {
                orbit_join(i, job);
                return true;
            }
        }
        // BALKING is a refusal to JOIN, decided on what the arrival sees.
        // It is not a drop for want of room: the station may have plenty,
        // and the job declines anyway. Counted separately for that reason.
        // The FIRST range holding the pre-arrival population decides, as in
        // MATLAB afterEventStation and Java Solver_ssj.shouldBalk, and a match
        // costs one routing draw even at probability 0, because Java's
        // `routingRng.nextDouble() < p` does. A Delay balks too: both
        // references apply the rule at any station that declares it.
        if (!is_retry && !preset && !s.balk[job.cls].empty()) {
            double total = 0.0;
            for (std::size_t r = 0; r < K; ++r)
                total += acc.qlen[i][r] - (s.blocked_at.empty() ? 0.0 : s.blocked_at[r]);
            for (const StationState::BalkRule& br : s.balk[job.cls])
                if (total >= br.min_jobs && (br.max_jobs < 0.0 || total <= br.max_jobs)) {
                    if (uniform01(g_routing) < br.probability) {
                        balked[i][job.cls] += 1.0;
                        acc.arrived[i][job.cls] += 1.0;  // offered, as CTMC and the JAR engine count it
                        if (sp_on) spt.drop(i, job.cls);
                        return false;
                    }
                    break;
                }
        }
        if (!from_orbit && !preset) job.t_arr = now;
        job.region_wait = rwait;
        job.priority = classprio[job.cls];
        // A TIME-INHOMOGENEOUS service is NOT drawn here: it is drawn when the
        // job reaches a server, because its rate depends on absolute time and
        // the job may wait first. The exception is a station that ranks its
        // waiting room by the sampled size, which has to have one now. Every
        // other family is time-invariant and is drawn once, here, as before.
        if (draw_at_arrival(i, job.cls) && !job.preset) {
            job.service = sp_draw_svc(i, job.cls, S[i].svc[job.cls], g_svc[i][job.cls], now);
            job.remaining = job.service;
            job.elapsed = 0.0;
        }
        if (!from_orbit) job.deadline = (preset ? job.t_sys : now) + classdeadline[job.cls];
        job.id = ++job_id;
        if (rgi >= 0) {
            Region& R = regions[static_cast<std::size_t>(rgi)];
            R.update(now);
            R.enter(job.cls);
        }
        sd_advance(i);
        if (!from_orbit) {
            // an orbiting job has been in the station population since it arrived
            acc.update_qlen(i, job.cls, now);
            acc.qlen[i][job.cls] += 1.0;
            // Counted where the job JOINS the station; a buffer drop and a balk are
            // counted where they are refused, above, so a drop, a balk or a reneging
            // leaves AN above TN, which is the difference AN exists to show.
            acc.arrived[i][job.cls] += 1.0;
            bp.track(i, job.cls, +1, now);
        }

        if (s.role == Role::Delay) {
            job.due = now + svc_delay(i, job.cls, job.service);
            if (track_delay_jobs) {
                job.tag = ++ps_tag;
                delay_live[i].push_back(job);
            }
            Event e;
            e.t = job.due;
            e.kind = EV_DEPARTURE;
            e.station = i;
            e.cls = job.cls;
            e.slot = std::numeric_limits<std::size_t>::max();
            e.tag = job.tag;
            e.job = job;
            push(e);
            // The scaling this think time actually runs at is installed by the
            // flush, which re-times the event just pushed along with every other
            // completion in flight. A model with no global dependence never gets
            // here, and the departure stands as scheduled.
            if (has_gd) sd_reschedule(i);
            return true;
        }
        if (s.ps) {
            ps_advance(i);
            // LPS admits at most `limit` jobs into the shared server; the rest
            // wait in the buffer under the same order a PS station would use.
            if (s.lps_limit > 0 && s.ps_jobs.size() >= s.lps_limit) {
                buffer_push(i, job);
                return true;
            }
            PsJob pj;
            pj.cls = job.cls;
            pj.priority = job.priority;
            pj.t_arr = job.t_arr;
            pj.region_wait = job.region_wait;
            pj.t_sys = job.t_sys;
            pj.sys_cls = job.sys_cls;
            pj.total = job.preset ? job.elapsed + job.service : job.service;
            pj.remaining = job.service;
            pj.parent = job.parent;
            pj.ext = job.ext;
            pj.id = job.id;
            s.ps_jobs.push_back(pj);
            ps_reschedule(i);
            return true;
        }
        // SERVERS THAT POWER DOWN. The arrival claims an ACTIVE idle server, or
        // one inside its delay-off window (which pays nothing, the server never
        // having shut down), or a cold one, which starts its setup under THIS
        // job's class while the job waits; with none of the three it waits.
        // Either way it waits through the ordinary tail below, reneging clock
        // included, as the reference's `waitQueues.add` + `scheduleRenegingEvent`.
        bool setup_wait = false;
        if (s.has_setup) {
            const std::size_t sl = setup_pick(i, job.cls);
            if (sl < s.nservers && s.power[sl] != PW_OFF) {
                if (s.power[sl] == PW_DELAYOFF) power_cancel(i, sl);
                start_service(i, sl, job);
                sd_reschedule(i);
                return true;
            }
            if (sl < s.nservers) power_setup(i, sl, job.cls);
            setup_wait = true;
        }
        if (s.pas) {
            s.pas_list.push_back(job);
            acc.update_busy(i, job.cls, now);
            acc.busy[i][job.cls] += 1.0;
            pas_reschedule(i);
            return true;
        }
        if (s.polling && s.poll_ext) {
            buffer_push(i, job);
            // An idle server that is not walking is parked: it advances as
            // State.pollingAdvance does with arrived = true.
            if (poll_slot(s) >= s.nservers && !s.poll_switching) {
                s.poll_parked = false;
                poll_ext_advance(i, true);
            }
            return true;
        }
        if (s.polling) {
            buffer_push(i, job);
            if (s.poll_parked && !s.poll_switching) {
                s.poll_parked = false;
                // A parked server stands at a polling instant: the arrival
                // opens a fresh visit if it joins the buffer the server is at.
                if (job.cls == s.poll_at) {
                    poll_open_visit(s);
                    poll_serve(i);
                } else {
                    poll_advance(i);
                }
            } else if (poll_slot(s) >= s.nservers && !s.poll_switching) {
                poll_serve(i);
            }
            return true;
        }
        // A BULK SERVER holds no per-job service time: the arrival joins the queue
        // and, if the station was EMPTY, arms the station-level firing clock. It is
        // never given a slot, so the ordinary free-slot path below must not see it.
        if (s.bmsp) {
            buffer_push(i, job);
            if (!s.server_busy[0]) {
                s.server_busy[0] = true;
                s.server_start[0] = now;
                acc.update_busy(i, job.cls, now);
                acc.busy[i][job.cls] += 1.0;
                bmsp_arm(i);
            }
            return true;
        }
        if (!setup_wait) {
            const std::size_t sl = free_slot_for(i, job.cls);
            if (sl < s.nservers) {
                start_service(i, sl, job);
                sd_reschedule(i);
                return true;
            }
        }
        // Every server is busy, or on a pooled station every server THIS CLASS
        // MAY USE is. A preemptive station now asks whether this arrival
        // displaces one of them; the freed slot is taken by the arrival itself,
        // not by the head of the queue, because the victim has just been pushed
        // there and could otherwise be picked straight back.
        // A job seizing n slots displaces ONE job and still needs n-1 idle, so
        // a station that cannot offer them gains nothing by preempting: the
        // victim would be sent back to the waiting room for a service that
        // still could not start.
        if (s.preemptive &&
            (!s.has_parallelism || free_slot_count(i) + 1 >= s.parallelism[job.cls])) {
            std::vector<Job> held;
            std::vector<std::size_t> slot_of;
            std::vector<double> started;
            for (std::size_t sl = 0; sl < s.nservers; ++sl)
                if (s.server_busy[sl] && !s.server_blocked[sl]) {
                    // ONLY A SLOT THE ARRIVAL COULD THEN OCCUPY is a candidate
                    // victim: preempting a job on a pool that does not accept
                    // this class frees a server the arrival cannot use, so the
                    // victim would be displaced for nothing.
                    if (s.has_pools && !s.type_compat[s.server_type[sl]][job.cls]) continue;
                    Job h = s.server[sl];
                    // The residual as of NOW, which is what every size-based
                    // rule compares against; the stored value is as of the
                    // instant service started.
                    const double hw = svc_work(i, h.cls, s.server_start[sl], now);
                    h.remaining = std::max(0.0, h.remaining - hw);
                    h.elapsed += hw;
                    held.push_back(h);
                    slot_of.push_back(sl);
                    started.push_back(s.server_start[sl]);
                }
            const std::size_t v = preemption_victim(s.sched, held, started, job,
                                                    static_cast<double>(s.nservers), now);
            if (v < held.size()) {
                const std::size_t sl = slot_of[v];
                preempt(i, sl);
                start_service(i, sl, job);
                sd_reschedule(i);
                return true;
            }
        }
        buffer_push(i, job);
        // RENEGING times out a job that is WAITING, not one in service: a job
        // that reached a server has been served and no longer abandons. The
        // timer is therefore armed here and nowhere else, and it is re-armed
        // if a preemption sends the job back to the waiting room.
        if (s.has_patience[job.cls]) {
            Event e;
            e.t = now + s.patience[job.cls].next(g_pat[i][job.cls]);
            e.kind = EV_RENEGE;
            e.station = i;
            e.cls = job.cls;
            e.tag = job.id;
            push(e);
        }
        sd_reschedule(i);
        return true;
    };

    const std::map<std::size_t, double> kNoWeights;
    /** Every index of `tab`, so JSQ can be told to consider all of them. */
    std::vector<std::size_t> tab_all;

    /**
     * PROB: one draw against the static row.
     *
     * The mass is NOT renormalized before the draw. The reference scales the
     * uniform by the row total instead, so a row summing to one only up to
     * rounding still lands, and the two engines consume the routing stream
     * identically.
     */
    auto draw_prob = [&](const std::vector<RouteDest>& tab) -> std::size_t {
        double total = 0.0;
        for (std::size_t k = 0; k < tab.size(); ++k) total += tab[k].mass;
        const double u = uniform01(g_routing) * total;
        double cum = 0.0;
        std::size_t pick = 0;
        for (pick = 0; pick + 1 < tab.size(); ++pick) {
            cum += tab[pick].mass;
            if (u <= cum) break;
        }
        return pick;
    };

    // ---- state-dependent routing (Krzesinski 1987) ----------------------------
    // The coefficients are derived ONCE: `pfqn_sdrcoeff` validates the
    // declaration and its population bounds, and repeating that at every
    // departure would make the validation the cost of the run.
    //
    // INDEX SPACE. The probabilities are read off the STATION-indexed structure
    // against station populations, and the destination split is mapped back
    // through the NODE-indexed twin, exactly as `state.h`'s `rt_state` does. The
    // two spaces must not be mixed: `pfqn_sdrprob` uses `sdr.branch[b][k]` as
    // indices into the population vector, so the structure and the vector have
    // to agree, while `entryOf`/`departure` are compared against node indices.
    const bool has_sdr = !sn.sdr.empty() && !sn.sdr_nodes.empty();
    pfqn::SdrCoeff sdr_coeff;
    if (has_sdr) sdr_coeff = pfqn::pfqn_sdrcoeff(sn.sdr);
    std::vector<double> sdr_pop, sdr_mass;

    /**
     * Eq. (10) of Krzesinski (1987) at the CURRENT marking: the split out of the
     * entry centre into the branch entries, plus the residual that returns the
     * customer to the departure centre.
     *
     * A Source is reported as zero rather than as the infinite reservoir its
     * encoding carries, which is the `station_populations` rule and the one the
     * enumerating solvers use, so the sample path here has an exact counterpart
     * in SolverNC rather than merely a similar one.
     */
    auto draw_sdr = [&](const std::vector<RouteDest>& tab) -> std::size_t {
        sdr_pop.assign(M, 0.0);
        for (std::size_t i = 0; i < M; ++i) {
            if (S[i].role == Role::Source) continue;
            double held = 0.0;
            for (std::size_t q = 0; q < K; ++q) held += acc.qlen[i][q];
            sdr_pop[i] = held;
        }
        const std::vector<double> Pb = pfqn::pfqn_sdrprob(sdr_coeff, sdr_pop);
        const double Ped = pfqn::pfqn_sdrped(Pb);

        sdr_mass.assign(tab.size(), 0.0);
        double total = 0.0;
        for (std::size_t i = 0; i < tab.size(); ++i) {
            const std::size_t dnode = tab[i].node - 1;  // 0-based, as sdr_nodes is
            double p = 0.0;
            for (std::size_t b = 1; b < sn.sdr_nodes.branch.size(); ++b)
                if (sn.sdr_nodes.entryOf[b] == dnode) p += Pb[b];
            if (sn.sdr_nodes.departure == dnode) p += Ped;
            // Eq. (10) returns zero at a branch closed to new arrivals; the
            // clamp only guards the residual against round-off.
            if (p < 0.0) p = 0.0;
            sdr_mass[i] = p;
            total += p;
        }
        // The branch probabilities and the residual sum to one over the branch
        // entries and the departure centre, so this normalization is an identity
        // whenever the declaration and the links agree. It is kept so the draw
        // stays a distribution if they do not, and the fallback below keeps a
        // model whose links reach neither from dividing by zero.
        if (!(total > 0.0)) return draw_prob(tab);
        const double u = uniform01(g_routing) * total;
        double cum = 0.0;
        std::size_t pick = 0;
        for (pick = 0; pick + 1 < tab.size(); ++pick) {
            cum += sdr_mass[pick];
            if (u <= cum) break;
        }
        return pick;
    };

    /**
     * The candidate holding the FEWEST jobs, ties broken uniformly.
     *
     * A destination that is not a service station holds nothing to compare, so
     * it is skipped rather than counted as empty -- a Sink would otherwise win
     * every comparison and absorb the whole stream. When no candidate is a
     * station the first one is taken, which is the reference's fallback.
     */
    auto shortest_queue = [&](const std::vector<RouteDest>& tab,
                              const std::vector<std::size_t>& cand) -> std::size_t {
        double best = std::numeric_limits<double>::infinity();
        std::vector<std::size_t> tied;
        for (std::size_t c = 0; c < cand.size(); ++c) {
            const std::size_t k = cand[c];
            if (tab[k].station >= M || S[tab[k].station].role == Role::Source) continue;
            double held = 0.0;
            for (std::size_t q = 0; q < K; ++q) held += acc.qlen[tab[k].station][q];
            if (held < best) {
                best = held;
                tied.clear();
                tied.push_back(k);
            } else if (held == best) {
                tied.push_back(k);
            }
        }
        if (tied.empty()) return cand.empty() ? 0 : cand[0];
        if (tied.size() == 1) return tied[0];
        std::size_t at = static_cast<std::size_t>(uniform01(g_routing) *
                                                  static_cast<double>(tied.size()));
        if (at >= tied.size()) at = tied.size() - 1;
        return tied[at];
    };

    /**
     * One hop out of node `inode` in class `r`: the DISPATCHER picks the node,
     * the class-switch row picks the class.
     *
     * NEITHER STAGE DRAWS WHEN ITS OUTCOME IS DETERMINED. A single destination
     * and a single arriving class each cost nothing, which is the reference's
     * rule and not an optimization: a routing stream that advanced on a forced
     * hop would put every subsequent draw out of step with the Java engine and
     * make a seeded run of a tandem irreproducible across the two.
     */
    auto draw_node_route = [&](std::size_t inode, std::size_t r) -> RouteEntry {
        const std::vector<RouteDest>& tab = nroute[inode][r];
        if (tab.empty())
            throw InputError("SolverLDES (native engine): node '" + sn.nodes[inode - 1].name +
                             "' has no routing for class '" + sn.classes[r].name + "'");
        std::size_t pick = 0;
        if (tab.size() > 1) {
            if (tab_all.size() != tab.size()) {
                tab_all.resize(tab.size());
                for (std::size_t k = 0; k < tab.size(); ++k) tab_all[k] = k;
            }
            switch (node_routing[inode][r]) {
                case lang::RoutingStrategy::RAND: {
                    pick = static_cast<std::size_t>(uniform01(g_routing) *
                                                    static_cast<double>(tab.size()));
                    if (pick >= tab.size()) pick = tab.size() - 1;
                    break;
                }
                case lang::RoutingStrategy::RROBIN: {
                    pick = rr_counter[inode][r] % tab.size();
                    ++rr_counter[inode][r];
                    break;
                }
                case lang::RoutingStrategy::WRROBIN: {
                    // The weights become an INTEGER schedule and the counter
                    // walks it, so a 3:1 split really is three then one and not
                    // a 0.75 coin. A fractional weight is scaled by 1000 and a
                    // positive weight never rounds to zero, or a link declared
                    // open would never be offered a job.
                    const std::map<std::size_t, double>& w =
                        (sn.nodes[inode - 1].routing_weights.size() > r)
                            ? sn.nodes[inode - 1].routing_weights[r]
                            : kNoWeights;
                    std::vector<double> raw(tab.size(), 0.0);
                    bool integral = true;
                    for (std::size_t k = 0; k < tab.size(); ++k) {
                        const std::map<std::size_t, double>::const_iterator it = w.find(tab[k].node);
                        raw[k] = (it == w.end()) ? 0.0 : it->second;
                        if (raw[k] < 0.0 || raw[k] != std::floor(raw[k])) integral = false;
                    }
                    std::vector<std::size_t> quota(tab.size(), 0);
                    std::size_t total = 0;
                    for (std::size_t k = 0; k < tab.size(); ++k) {
                        double v = integral ? raw[k] : raw[k] * 1000.0;
                        std::size_t q = (v > 0.0) ? static_cast<std::size_t>(v) : 0;
                        if (raw[k] > 0.0 && q < 1) q = 1;
                        quota[k] = q;
                        total += q;
                    }
                    if (total == 0) {
                        // No usable weights: the dispatcher degenerates to plain
                        // round robin, which is the reference's fallback.
                        pick = rr_counter[inode][r] % tab.size();
                        ++rr_counter[inode][r];
                        break;
                    }
                    std::size_t counter = rr_counter[inode][r] % total;
                    ++rr_counter[inode][r];
                    std::size_t cum = 0;
                    for (pick = 0; pick + 1 < tab.size(); ++pick) {
                        cum += quota[pick];
                        if (counter < cum) break;
                    }
                    break;
                }
                case lang::RoutingStrategy::SDR: {
                    // Unlike JSQ and SQ(d) this routing keeps a product form of
                    // its own, so this sample path has an exact counterpart in
                    // solver_nc_sdr. The two agree only if both read the same
                    // populations; see draw_sdr. A routing named SDR with no
                    // declaration behind it is a malformed model every reader
                    // refuses, and draw_prob is what it falls back to rather
                    // than dividing by an absent structure.
                    pick = has_sdr ? draw_sdr(tab) : draw_prob(tab);
                    break;
                }
                case lang::RoutingStrategy::JSQ: {
                    pick = shortest_queue(tab, tab_all);
                    break;
                }
                case lang::RoutingStrategy::SQ: {
                    // POWER OF d: sample d candidates WITH replacement (manual
                    // 3.2, SSA's NRM), then take the shortest among them. Two
                    // draws can hit the same queue, so it is not JSQ even when d
                    // covers every destination; sampling without replacement and
                    // short-cutting to JSQ made SQ bit-identical to JSQ there.
                    std::size_t d = (sn.nodes[inode - 1].routing_param.size() > r &&
                                     sn.nodes[inode - 1].routing_param[r] > 0)
                                        ? static_cast<std::size_t>(
                                              sn.nodes[inode - 1].routing_param[r])
                                        : 2;
                    std::vector<std::size_t> cand;
                    for (std::size_t k = 0; k < d; ++k) {
                        std::size_t at = static_cast<std::size_t>(
                            uniform01(g_routing) * static_cast<double>(tab.size()));
                        if (at >= tab.size()) at = tab.size() - 1;
                        cand.push_back(at);
                    }
                    pick = shortest_queue(tab, cand);
                    break;
                }
                default: {
                    pick = draw_prob(tab);
                    break;
                }
            }
        }
        const RouteDest& d = tab[pick];
        RouteEntry e;
        e.node = d.node;
        e.station = d.station;
        e.sink = d.sink;
        e.cls = d.cls[0].first;
        if (d.cls.size() > 1) {
            double total = 0.0;
            for (std::size_t k = 0; k < d.cls.size(); ++k) total += d.cls[k].second;
            const double u = uniform01(g_routing) * total;
            double cum = 0.0;
            for (std::size_t k = 0; k < d.cls.size(); ++k) {
                cum += d.cls[k].second;
                if (u <= cum || k + 1 == d.cls.size()) {
                    e.cls = d.cls[k].first;
                    break;
                }
            }
        }
        return e;
    };

    /**
     * The class a job routed out of `node` under `cls` will ARRIVE the true
     * destination station under, resolving through any ClassSwitch/Router/
     * Logger chain `draw_node_route` itself stops one hop short of.
     *
     * `draw_node_route(i, r).cls` names the class on the FIRST edge out of a
     * station, and when `link()` synthesized a ClassSwitch node for that edge
     * (any route whose class differs from station to station), that first
     * edge's class is the PRE-switch one -- the switch happens INSIDE the
     * synthesized node, one hop later. The synchronous-call park check below
     * needs the class the job actually lands under, or a callee's own reply
     * (its edge into the synthesized node still reads as the CALL class) is
     * misread as a brand-new call: the reply's `job.call` is then overwritten
     * with a fresh id, the caller's real call is never answered, and its
     * server stays held while the buffer behind it grows without bound.
     *
     * Consumes no extra draw when every hop is forced, which a link()-
     * synthesized pass-through node always is (`draw_node_route` never spends
     * a draw on a single-destination table), so the routing stream stays in
     * step with a caller that already resolved through this same node.
     */
    auto resolve_final_cls = [&](std::size_t node, std::size_t cls) -> std::size_t {
        std::size_t at_node = node, at_cls = cls;
        for (std::size_t hop = 0; hop <= nnodes && at_node != 0; ++hop) {
            const NodeType dt = sn.nodes[at_node - 1].nodetype;
            if (dt != NodeType::ClassSwitch && dt != NodeType::Router && dt != NodeType::Logger)
                break;
            const RouteEntry e = draw_node_route(at_node, at_cls);
            at_cls = e.cls;
            at_node = e.node;
        }
        return at_cls;
    };

    /**
     * The station and class a job routed onto `re` ACTUALLY lands at, walking
     * the ClassSwitch/Router/Logger chain `draw_node_route` stops one hop short
     * of, and only while every hop is FORCED.
     *
     * WHY IT EXISTS: `link()` synthesizes `CS_<i>_to_<j>` for any route whose
     * class changes, so a CLASS-SWITCHING SELF-LOOP leaves the station as an
     * edge into that synthesized node. `re.station` is then not the station at
     * all and `re.cls` is still the PRE-switch class, so an immediate-feedback
     * test written on the raw entry reads the self-loop as a departure to
     * elsewhere and the feature goes silently inert on exactly the models that
     * need it -- measured against the Java engine and SolverSSA, which both
     * move the held job between classes.
     *
     * WHY FORCED HOPS ONLY: this is a LOOK-AHEAD. A job that turns out not to
     * be fed back is handed to `deliver`, which makes the same hops again, so
     * the walk must not spend a routing draw or every ordinary departure would
     * consume the stream twice and put the run out of step with the Java
     * engine. A hop with one destination and one arriving class costs nothing
     * (`draw_node_route` draws only where the outcome is undetermined), and a
     * link()-synthesized pass-through is always of that shape. Anything else
     * stops the walk and leaves the entry as it was, which reads as "not a
     * self-loop". A Logger is walked with the other two; the Loggers crossed are
     * kept in `fb_loggers`, and a job that IS fed back writes its trace rows from
     * there, since it never reaches the `deliver` that would otherwise write them.
     */
    std::vector<std::pair<std::size_t, std::size_t>> fb_loggers;  // Loggers the last look-ahead crossed
    auto resolve_forced_dest = [&](const RouteEntry& re) -> RouteEntry {
        RouteEntry at = re;
        fb_loggers.clear();
        for (std::size_t hop = 0; hop <= nnodes; ++hop) {
            if (at.node == 0 || at.sink) break;
            const NodeType dt = sn.nodes[at.node - 1].nodetype;
            if (dt != NodeType::ClassSwitch && dt != NodeType::Router && dt != NodeType::Logger)
                break;
            if (dt == NodeType::Logger) fb_loggers.push_back(std::make_pair(at.node, at.cls));
            const std::vector<RouteDest>& tab = nroute[at.node][at.cls];
            if (tab.size() != 1 || tab[0].cls.size() != 1) break;
            RouteEntry nxt;
            nxt.node = tab[0].node;
            nxt.station = tab[0].station;
            nxt.sink = tab[0].sink;
            nxt.cls = tab[0].cls[0].first;
            at = nxt;
        }
        return at;
    };

    // ---- busy periods -------------------------------------------------------
    // Every station is a target set of its own, every declared subnetwork is a
    // set, and each is measured aggregated and then per class, which is the
    // order `initializeBusyPeriods` builds them in and the order the result
    // rows carry.
    if (o.busy_period_orders > 0) {
        std::vector<std::vector<std::size_t>> sets;
        std::vector<std::string> set_names;
        for (std::size_t i = 0; i < M; ++i) {
            if (S[i].role == Role::Source || S[i].role == Role::Synchronization) continue;
            sets.push_back(std::vector<std::size_t>(1, i));
            set_names.push_back(sn.stations[i].name);
        }
        for (const std::vector<std::size_t>& sub : o.busy_period_subnets) {
            std::string nm;
            for (std::size_t s2 : sub) {
                if (s2 >= M || S[s2].role == Role::Source)
                    throw InputError("SolverLDES (native engine): station " +
                                     std::to_string(s2) +
                                     " of a busy period subnetwork is not a service station");
                nm += (nm.empty() ? "" : "+") + sn.stations[s2].name;
            }
            sets.push_back(sub);
            set_names.push_back(nm);
        }
        std::vector<BpTarget> targets;
        for (std::size_t si = 0; si < sets.size(); ++si) {
            BpTarget t;
            t.stations = sets[si];
            t.job_class = -1;
            t.name = set_names[si];
            targets.push_back(t);
            for (std::size_t r = 0; r < K; ++r) {
                BpTarget tc;
                tc.stations = sets[si];
                tc.job_class = static_cast<int>(r);
                tc.name = set_names[si] + ":" + sn.classes[r].name;
                targets.push_back(tc);
            }
        }
        bp.init(targets, o.busy_period_orders, M);
    }


    /**
     * Hand on the jobs blocked in front of `j`, oldest first, now that it has
     * room.
     *
     * OLDEST FIRST is the reference's rule and it matters: releasing the newest
     * would starve a server that has been blocked longest, which no blocking
     * discipline does and which shows up as an unbounded blocked time at one
     * station while another cycles freely.
     */
    std::function<void(std::size_t)> release_blocked = [&](std::size_t j) {
        bool progress = true;
        while (progress) {
            progress = false;
            std::size_t best_i = M, best_sl = 0;
            double oldest = std::numeric_limits<double>::infinity();
            for (std::size_t a = 0; a < M; ++a) {
                // A SHARING station has no per-server slots at all, so it has
                // no slot to block and none of these vectors is allocated for
                // it. Indexing them by `nservers` reads off the end.
                if (S[a].role != Role::Queue || S[a].ps || S[a].server_blocked.empty()) continue;
                for (std::size_t sl = 0; sl < S[a].nservers; ++sl)
                    if (S[a].server_blocked[sl] && S[a].blocked_dest[sl] == j &&
                        S[a].blocked_job[sl].t_arr < oldest) {
                        oldest = S[a].blocked_job[sl].t_arr;
                        best_i = a;
                        best_sl = sl;
                    }
            }
            if (best_i >= M) break;
            const std::size_t dcls = S[best_i].blocked_dest_cls[best_sl];
            if (!dest_has_room(j, dcls)) break;

            StationState& src = S[best_i];
            Job moved = src.blocked_job[best_sl];
            src.server_blocked[best_sl] = false;
            src.server_busy[best_sl] = false;
            src.server_tag[best_sl] = 0;
            acc.update_qlen(j, dcls, now);
            acc.qlen[j][dcls] -= 1.0;
            S[j].blocked_at[dcls] -= 1.0;

            // The job now leaves the upstream station for good.
            acc.update_busy(best_i, moved.cls, now);
            if (acc.busy[best_i][moved.cls] > 0.0) acc.busy[best_i][moved.cls] -= 1.0;

            Job fresh;
            fresh.cls = dcls;
            fresh.t_sys = moved.t_sys;
            fresh.sys_cls = moved.sys_cls;
            fresh.parent = moved.parent;
            admit(j, fresh, best_i);

            // The freed server takes its own next waiting job -- on a pooled
            // station, the first one in service order that its pool accepts.
            serve_next_on_slot(best_i, best_sl);
            progress = true;
        }
    };


    /**
     * Let the jobs parked by region `rg` in, oldest first, now that it has
     * room.
     *
     * THE WAIT QUEUE IS STRICT FIFO: a head that still does not fit stops the release, and no younger waiter
     * overtakes it, as in JMT and the Java engine (`tryReleaseBlockedCustomers`). Letting a waiter of another class
     * jump the head starves the head whenever a per-class or linear cap keeps binding for it.
     *
     * A waiter re-enters through `admit`, which re-tests every constraint: the
     * region may have freed one slot while the waiter's own class cap or the
     * linear constraints still bind, and admitting on the global count alone
     * would breach them.
     */
    release_region = [&](std::size_t rg) {
        std::vector<RegionWaiter>& q = region_wait[rg];
        while (!q.empty()) {
            {
                const std::size_t w = 0;
                Region& R = regions[rg];
                if (R.would_exceed(q[w].job.cls)) break;
                RegionWaiter taken = q[w];
                R.update(now);
                R.blocked[taken.job.cls] -= 1.0;
                q.erase(q.begin() + static_cast<std::ptrdiff_t>(w));
                Job fresh;
                fresh.cls = taken.job.cls;
                fresh.t_sys = taken.job.t_sys;
                fresh.sys_cls = taken.job.sys_cls;
                // A parked job keeps its fork and call identities: without them a Join discards it as an orphan and
                // the reply to a parked call finds no pending call, so the caller's server is held forever
                fresh.parent = taken.job.parent;
                fresh.call = taken.job.call;
                fresh.rank = taken.job.rank;
                pending_keep_rank = true;
                // The wait outside the region is charged to the visit's response time, as JMT and
                // Solver_ssj charge it (the released customer keeps its queueArrivalTime); QLen
                // still counts the waiter nowhere, which is the JMT convention the reference keeps.
                pending_region_wait = now - taken.job.t_arr;
                admit(taken.station, fresh, M);
            }
        }
    };

    // ---- G-network signals --------------------------------------------------

    /** The jobs station `i` actually HOLDS matching `target_cls` (-1 = all classes). */
    auto signal_held = [&](std::size_t i, int target_cls) -> std::size_t {
        const StationState& s = S[i];
        auto match = [&](std::size_t cls) {
            return target_cls < 0 || cls == static_cast<std::size_t>(target_cls);
        };
        std::size_t n = 0;
        if (s.role == Role::Delay) {
            for (const Job& jb : delay_live[i])
                if (match(jb.cls)) ++n;
            return n;
        }
        if (s.pas) {
            for (const Job& jb : s.pas_list)
                if (match(jb.cls)) ++n;
            return n;
        }
        for (const Job& jb : s.buffer)
            if (match(jb.cls)) ++n;
        if (s.ps) {
            for (const PsJob& pj : s.ps_jobs)
                if (match(pj.cls)) ++n;
            return n;
        }
        for (std::size_t sl = 0; sl < s.nservers; ++sl)
            if (s.server_busy[sl] && match(s.server[sl].cls)) ++n;
        return n;
    };

    /**
     * Remove ONE eligible job from station `i` under `policy`, narrowing victims
     * to `target_cls` when `>= 0` (from `sn.signaltarget` for NEGATIVE signals).
     * Returns the removed class or `K` when no eligible job is held.
     */
    auto signal_remove_one = [&](std::size_t i, lang::RemovalPolicy policy, int target_cls) -> std::size_t {
        StationState& s = S[i];
        auto match = [&](std::size_t cls) {
            return target_cls < 0 || cls == static_cast<std::size_t>(target_cls);
        };

        // A DELAY holds every occupant in service, in the registry.
        if (s.role == Role::Delay) {
            std::vector<Job>& live = delay_live[i];
            std::vector<std::size_t> elig;
            for (std::size_t j = 0; j < live.size(); ++j)
                if (match(live[j].cls)) elig.push_back(j);
            if (elig.empty()) return K;
            std::size_t at = elig[0];
            if (policy == lang::RemovalPolicy::FCFS) {
                for (std::size_t k = 1; k < elig.size(); ++k)
                    if (live[elig[k]].t_arr < live[at].t_arr) at = elig[k];
            } else if (policy == lang::RemovalPolicy::LCFS) {
                for (std::size_t k = 1; k < elig.size(); ++k)
                    if (live[elig[k]].t_arr > live[at].t_arr) at = elig[k];
            } else {
                std::size_t pick = static_cast<std::size_t>(uniform01(g_routing) *
                                                            static_cast<double>(elig.size()));
                if (pick >= elig.size()) pick = elig.size() - 1;
                at = elig[pick];
            }
            const std::size_t rc = live[at].cls;
            live.erase(live.begin() + static_cast<std::ptrdiff_t>(at));
            return rc;
        }

        // A PASS-AND-SWAP list: one aggregate clock covers the whole station,
        // so the survivors must be re-timed rather than left on a rate the
        // list no longer has.
        if (s.pas) {
            std::vector<std::size_t> elig;
            for (std::size_t j = 0; j < s.pas_list.size(); ++j)
                if (match(s.pas_list[j].cls)) elig.push_back(j);
            if (elig.empty()) return K;
            std::size_t at = elig[0];
            if (policy == lang::RemovalPolicy::FCFS) {
                for (std::size_t k = 1; k < elig.size(); ++k)
                    if (s.pas_list[elig[k]].t_arr < s.pas_list[at].t_arr) at = elig[k];
            } else if (policy == lang::RemovalPolicy::LCFS) {
                for (std::size_t k = 1; k < elig.size(); ++k)
                    if (s.pas_list[elig[k]].t_arr > s.pas_list[at].t_arr) at = elig[k];
            } else {
                std::size_t pick = static_cast<std::size_t>(uniform01(g_routing) *
                                                            static_cast<double>(elig.size()));
                if (pick >= elig.size()) pick = elig.size() - 1;
                at = elig[pick];
            }
            const std::size_t rc = s.pas_list[at].cls;
            s.pas_list.erase(s.pas_list.begin() + static_cast<std::ptrdiff_t>(at));
            acc.update_busy(i, rc, now);
            if (acc.busy[i][rc] > 0.0) acc.busy[i][rc] -= 1.0;
            pas_reschedule(i);
            return rc;
        }

        std::vector<std::size_t> elig_wait;
        for (std::size_t j = 0; j < s.buffer.size(); ++j)
            if (match(s.buffer[j].cls)) elig_wait.push_back(j);
        const std::size_t waiting = elig_wait.size();

        // A SHARING station: `ps_jobs` are in service, `buffer` holds only the
        // jobs an LPS admission cap has left outside.
        if (s.ps) {
            std::vector<std::size_t> elig_ps;
            for (std::size_t j = 0; j < s.ps_jobs.size(); ++j)
                if (match(s.ps_jobs[j].cls)) elig_ps.push_back(j);
            const std::size_t inservice = elig_ps.size();
            if (waiting + inservice == 0) return K;
            bool from_wait;
            if (policy == lang::RemovalPolicy::RANDOM) {
                const std::size_t pick = static_cast<std::size_t>(
                    uniform01(g_routing) * static_cast<double>(waiting + inservice));
                from_wait = pick < waiting;
            } else {
                from_wait = waiting > 0;
            }
            if (from_wait) {
                std::size_t at = elig_wait[0];
                if (policy == lang::RemovalPolicy::FCFS) {
                    for (std::size_t k = 1; k < waiting; ++k)
                        if (s.buffer[elig_wait[k]].t_arr < s.buffer[at].t_arr) at = elig_wait[k];
                } else if (policy == lang::RemovalPolicy::LCFS) {
                    for (std::size_t k = 1; k < waiting; ++k)
                        if (s.buffer[elig_wait[k]].t_arr > s.buffer[at].t_arr) at = elig_wait[k];
                } else {
                    const std::size_t pick = std::min(waiting - 1,
                                                      static_cast<std::size_t>(uniform01(g_routing) *
                                                                               static_cast<double>(waiting)));
                    at = elig_wait[pick];
                }
                const std::size_t rc = s.buffer[at].cls;
                if (s.sched != SchedStrategy::FSP)
                    jpq_remove_at(s.buffer, at, s.cmp);
                else
                    s.buffer.erase(s.buffer.begin() + static_cast<std::ptrdiff_t>(at));
                return rc;
            }
            ps_advance(i);
            std::size_t at = elig_ps[0];
            if (policy == lang::RemovalPolicy::FCFS) {
                for (std::size_t k = 1; k < inservice; ++k)
                    if (s.ps_jobs[elig_ps[k]].t_arr < s.ps_jobs[at].t_arr) at = elig_ps[k];
            } else if (policy == lang::RemovalPolicy::LCFS) {
                for (std::size_t k = 1; k < inservice; ++k)
                    if (s.ps_jobs[elig_ps[k]].t_arr > s.ps_jobs[at].t_arr) at = elig_ps[k];
            } else {
                const std::size_t pick = std::min(inservice - 1,
                                                  static_cast<std::size_t>(uniform01(g_routing) *
                                                                           static_cast<double>(inservice)));
                at = elig_ps[pick];
            }
            const std::size_t rc = s.ps_jobs[at].cls;
            s.ps_jobs.erase(s.ps_jobs.begin() + static_cast<std::ptrdiff_t>(at));
            // The freed share is taken by whatever an LPS cap was holding out.
            if (s.lps_limit > 0 && !s.buffer.empty() && s.ps_jobs.size() < s.lps_limit) {
                Job nextjob = buffer_pop(i);
                PsJob pj;
                pj.cls = nextjob.cls;
                pj.priority = nextjob.priority;
                pj.t_arr = nextjob.t_arr;
                pj.region_wait = nextjob.region_wait;
                pj.t_sys = nextjob.t_sys;
                pj.sys_cls = nextjob.sys_cls;
                pj.total = nextjob.preset ? nextjob.elapsed + nextjob.service : nextjob.service;
                pj.remaining = nextjob.service;
                pj.parent = nextjob.parent;
                pj.ext = nextjob.ext;
                pj.id = nextjob.id;
                s.ps_jobs.push_back(pj);
            }
            ps_reschedule(i);
            return rc;
        }

        // A BUFFERED station. A blocked slot is NOT a candidate: the job it
        // holds has already completed here and is charged to the destination
        // it is queueing for, so removing it would decrement the wrong station.
        std::vector<std::size_t> elig_srv;
        for (std::size_t sl = 0; sl < s.nservers; ++sl)
            if (s.server_busy[sl] && match(s.server[sl].cls)) elig_srv.push_back(sl);
        const std::size_t inservice = elig_srv.size();
        if (waiting + inservice == 0) return K;
        bool from_wait;
        if (policy == lang::RemovalPolicy::RANDOM) {
            const std::size_t pick = static_cast<std::size_t>(
                uniform01(g_routing) * static_cast<double>(waiting + inservice));
            from_wait = pick < waiting;
        } else {
            from_wait = waiting > 0;
        }

        if (from_wait) {
            std::size_t at = elig_wait[0];
            if (policy == lang::RemovalPolicy::FCFS) {
                for (std::size_t k = 1; k < waiting; ++k)
                    if (s.buffer[elig_wait[k]].t_arr < s.buffer[at].t_arr) at = elig_wait[k];
            } else if (policy == lang::RemovalPolicy::LCFS) {
                for (std::size_t k = 1; k < waiting; ++k)
                    if (s.buffer[elig_wait[k]].t_arr > s.buffer[at].t_arr) at = elig_wait[k];
            } else {
                const std::size_t pick = std::min(waiting - 1,
                                                  static_cast<std::size_t>(uniform01(g_routing) *
                                                                           static_cast<double>(waiting)));
                at = elig_wait[pick];
            }
            const std::size_t rc = s.buffer[at].cls;
            if (s.sched != SchedStrategy::FSP)
                jpq_remove_at(s.buffer, at, s.cmp);
            else
                s.buffer.erase(s.buffer.begin() + static_cast<std::ptrdiff_t>(at));
            return rc;
        }

        std::size_t slot = elig_srv[0];
        if (policy == lang::RemovalPolicy::FCFS) {
            for (std::size_t k = 1; k < inservice; ++k)
                if (s.server[elig_srv[k]].t_arr < s.server[slot].t_arr) slot = elig_srv[k];
        } else if (policy == lang::RemovalPolicy::LCFS) {
            for (std::size_t k = 1; k < inservice; ++k)
                if (s.server[elig_srv[k]].t_arr > s.server[slot].t_arr) slot = elig_srv[k];
        } else {
            const std::size_t pick = std::min(inservice - 1,
                                              static_cast<std::size_t>(uniform01(g_routing) *
                                                                       static_cast<double>(inservice)));
            slot = elig_srv[pick];
        }
        sd_advance(i);
        const std::size_t rc = s.server[slot].cls;
        // Freeing the slot and clearing its tag is what neutralises the
        // departure already in the list; there is no handle to cancel it with.
        s.server_busy[slot] = false;
        s.server_tag[slot] = 0;
        if (s.rr) s.rr_qtag[slot] = 0;
        const double freed = release_slots(i, slot);
        acc.update_busy(i, rc, now);
        acc.busy[i][rc] -= freed;
        // The vacated server takes the next job, under the station's own order:
        // the polling controller decides for itself, everyone else pops.
        if (s.polling) {
            poll_serve(i);
        } else if (!s.server_blocked[slot] && !s.server_held[slot]) {
            serve_next_on_slot(i, slot);
        }
        sd_reschedule(i);
        return rc;
    };

    /**
     * A G-NETWORK REMOVAL SIGNAL arriving at station `i`, and annihilated there.
     *
     * The signal NEVER JOINS the station and never continues along its routing
     * chain: it removes a batch of the jobs it finds, and one that finds the
     * station empty is simply lost. That is Gelenbe's semantics and the one
     * `State.afterEventStationSignal` and the Java engine both implement;
     * routing the signal onward instead would make a single signal fire once
     * per downstream station, which is what the tandem regression measures.
     *
     * A CATASTROPHE removes EVERY job held, in-service ones included, and
     * ignores the batch-size law entirely -- removing all of them is what the
     * word means. A NEGATIVE signal draws its batch size from `signalremdist`
     * (absent: exactly one) and CLIPS it at what the station holds, so an
     * oversized batch drains the station instead of driving it negative.
     */
    // The class a system completion is credited to: the one the passage started
    // in, falling back to the current class for a job whose entry was not recorded.
    auto entry_class = [&](const Job& jb) -> std::size_t {
        return (jb.sys_cls >= 0 && static_cast<std::size_t>(jb.sys_cls) < K)
                   ? static_cast<std::size_t>(jb.sys_cls) : jb.cls;
    };
    auto apply_signal = [&](std::size_t i, const Job& sig) {
        StationState& s = S[i];
        const bool is_cat = sig.cls < sn.signaltype.size() &&
                            sn.signaltype[sig.cls] == lang::SignalType::CATASTROPHE;
        int target_cls = -1;
        if (!is_cat && sig.cls < sn.signaltarget.size() && sn.signaltarget[sig.cls] >= 1) {
            target_cls = static_cast<int>(sn.signaltarget[sig.cls] - 1);
        }
        const std::size_t held = signal_held(i, target_cls);
        if (held > 0) {
            std::size_t to_remove = 1;
            if (is_cat) {
                to_remove = held;
            } else if (sig.cls < sn.signalremdist.size() && !sn.signalremdist[sig.cls].empty()) {
                const std::vector<T>& pmf = sn.signalremdist[sig.cls];
                const double u = uniform01(g_routing);
                double cum = 0.0;
                std::size_t b = 0;
                for (; b + 1 < pmf.size(); ++b) {
                    cum += static_cast<double>(pmf[b]);
                    if (u < cum) break;
                }
                to_remove = std::min(b, held);
            } else {
                to_remove = std::min<std::size_t>(1, held);
            }
            lang::RemovalPolicy policy = lang::RemovalPolicy::RANDOM;
            if (sig.cls < sn.signalrempolicy.size()) policy = sn.signalrempolicy[sig.cls];
            for (std::size_t rep = 0; rep < to_remove; ++rep) {
                if (signal_held(i, target_cls) == 0) break;
                const std::size_t rc = signal_remove_one(i, policy, target_cls);
                if (rc >= K) break;
                last_lost[i][rc] = now;
                sd_advance(i);
                acc.update_qlen(i, rc, now);
                acc.qlen[i][rc] -= 1.0;
                bp.track(i, rc, -1, now);
                // A job destroyed inside a finite capacity region frees the
                // slot it occupied; leaving it charged would shrink the region
                // by one for the rest of the run.
                if (region_of[i] >= 0) {
                    const std::size_t rg = static_cast<std::size_t>(region_of[i]);
                    regions[rg].update(now);
                    regions[rg].leave(rc);
                    release_region(rg);
                }
            }
            release_blocked(i);
        }
        // The signal is annihilated here: it leaves the system without ever
        // having been at a station, so it is a system completion and nothing
        // else -- no arrival, no queue length and no station throughput.
        const std::size_t sc = entry_class(sig);
        sys_resp_sum[sc] += now - sig.t_sys;
        sys_resp_cnt[sc] += 1.0;
        sys_completed[sc] += 1.0;
    };


    /**
     * The completion budget, spent by anything the model actually DOES.
     *
     * Declared ahead of `deliver` because a service completion is not the only
     * thing that spends it: a Petri net has no services of its own and counts a
     * FIRING, and a cache-only model (Source -> Cache -> Sink) has none either
     * and counts the cache's delivery to the Sink. Without the latter the loop
     * at the bottom of this function never terminates on such a model, since
     * the Source keeps the event queue non-empty forever. `Solver_ssj` spends
     * the budget at the same point (`deliverCacheCompletion` calls
     * `checkEventCountStop` on the sink branch), so this is the reference's
     * rule and not a local convention.
     */
    std::uint64_t total_completions = 0;

    /**
     * Free every request parked while `item` was being fetched.
     *
     * Declared ahead of `deliver` and assigned after it because the two are
     * mutually recursive: a release routes each freed request onward, and a
     * delivery to a cache is what triggers a release. Each freed request reads
     * the now-cached item and completes at once, counted as a DELAYED HIT and
     * leaving under its own hit class; its original `t_sys` is preserved so the
     * response time still spans the wait it actually served.
     */
    std::function<void(CacheState&, std::size_t, std::size_t)> release_delayed_hits;

    /**
     * Hand a job to a NODE, replicating at a Fork and synchronizing at a Join.
     *
     * A FORK sends a sibling down EVERY outgoing edge, not one drawn from the
     * routing probabilities: the edges of a fork are branches taken together,
     * and drawing among them would turn a fork into a probabilistic split with
     * the same picture and a completely different response time. `tasksPerLink`
     * multiplies each branch.
     *
     * A JOIN releases ONE job once its strategy is satisfied and DISCARDS the
     * siblings that arrive afterwards -- under a quorum they are the losers of
     * the race, and counting them as completions would inflate the throughput
     * of everything downstream.
     */
    std::function<void()> spn_settle;  // defined with the net below; a token reaching a Place settles it
    std::function<void(std::size_t, Job, std::size_t)> deliver =
        [&](std::size_t node, Job job, std::size_t from) {
        const NodeType nt = sn.nodes[node - 1].nodetype;

        /**
         * A JOB REACHING A PLACE BECOMES A TOKEN of its own class, which is the
         * reference's `handlePlaceArrival`; one reaching a Transition is absorbed
         * and only re-evaluates the net. Before 2026-10-11 both fell through to
         * the station admission and drew a service time from the place's empty
         * process, so every open net died in `map_sample`.
         */
        if (nt == NodeType::Place) {
            place_deposit(place_of[node], job.cls, 1.0);
            spn_settle();
            return;
        }
        if (nt == NodeType::Transition) {
            spn_settle();
            return;
        }

        if (nt == NodeType::Sink) {
            // Credited to the class the passage STARTED in (Job::sys_cls), not the
            // class the job leaves in, so a chain switching A -> B reports XN/CN
            // under A and nothing under B, as MATLAB's XN at the reference
            // station (the Source) does.
            const std::size_t sc = entry_class(job);
            sys_resp_sum[sc] += now - job.t_sys;
            sys_resp_cnt[sc] += 1.0;
            sys_completed[sc] += 1.0;
            return;
        }

        if (nt == NodeType::Cache) {
            auto ci = caches.find(node);
            if (ci == caches.end())
                throw InputError("SolverLDES (native engine): Cache node '" +
                                 sn.nodes[node - 1].name + "' carries no parameters");
            CacheState& cs = ci->second;
            Job out = job;

            // A RETURNING FETCH, not a read. The job wearing a retrieval class
            // is the fetch this cache sent out on an earlier miss: it inserts
            // the item, clears the in-flight flag and frees everyone parked
            // behind it. The miss was counted when the fetch was TRIGGERED, so
            // counting it again here would double every miss.
            if (cs.has_retrieval) {
                const int fetched = cs.fetches_item(job.cls);
                if (fetched >= 0) {
                    const std::size_t fi = static_cast<std::size_t>(fetched);
                    cs.accumulate(now);
                    cache_miss(cs, fi, uniform01(g_routing), uniform01(g_routing));
                    cs.in_flight[fi] = 0;
                    cs.total_fetch_time += now - cs.fetch_start[fi];
                    cs.completed_fetches += 1.0;
                    release_delayed_hits(cs, fi, node);
                    if (cs.miss_class[job.cls] >= 0)
                        out.cls = static_cast<std::size_t>(cs.miss_class[job.cls]);
                    const RouteEntry re = draw_node_route(node, out.cls);
                    out.cls = re.cls;
                    if (re.node != 0 && sn.nodes[re.node - 1].nodetype == NodeType::Sink)
                        ++total_completions;
                    deliver(re.node, out, M);
                    return;
                }
            }

            const std::vector<double>& pop = cs.popularity[job.cls];
            if (pop.empty())
                throw InputError("SolverLDES (native engine): class '" +
                                 sn.classes[job.cls].name + "' reads cache '" +
                                 sn.nodes[node - 1].name + "' with no item popularity");
            const double u = uniform01(g_routing);
            std::size_t item = 0;
            while (item + 1 < pop.size() && u >= pop[item]) ++item;

            const int at = cs.find(item);
            if (at >= 0) {
                cs.hits[job.cls] += 1.0;
                cs.hits_per_list[job.cls][static_cast<std::size_t>(at)] += 1.0;
                cs.accumulate(now);
                cache_hit(cs, item, static_cast<std::size_t>(at), uniform01(g_routing));
                if (cs.hit_class[job.cls] >= 0)
                    out.cls = static_cast<std::size_t>(cs.hit_class[job.cls]);
            } else if (cs.has_retrieval && cs.retrieval_of(item, job.cls) > 0) {
                if (cs.in_flight[item]) {
                    // A fetch for this item is already out: PARK the request. It
                    // leaves the event stream entirely and is released when the
                    // fetch returns, so it is neither a hit nor a miss yet.
                    CacheState::HeldRequest hr;
                    hr.cls = job.cls;
                    hr.hold_time = now;
                    hr.t_sys = job.t_sys;
                    hr.sys_cls = job.sys_cls;
                    cs.held[item].push_back(hr);
                    return;
                }
                // Trigger the fetch: count the miss now and leave wearing the
                // per-item retrieval class, which the routing carries through
                // the retrieval stations and back to this cache.
                cs.misses[job.cls] += 1.0;
                cs.in_flight[item] = 1;
                cs.fetch_start[item] = now;
                out.cls = cs.retrieval_of(item, job.cls) - 1;
            } else {
                cs.misses[job.cls] += 1.0;
                cs.accumulate(now);
                cache_miss(cs, item, uniform01(g_routing), uniform01(g_routing));
                if (cs.miss_class[job.cls] >= 0)
                    out.cls = static_cast<std::size_t>(cs.miss_class[job.cls]);
            }
            // The hit and miss classes are what the POST_CACHE branch routes on,
            // so the job leaves the cache under its new class.
            const RouteEntry e = draw_node_route(node, out.cls);
            out.cls = e.cls;
            // A cache delivering to a Sink is this model's only completion when
            // it has no service station, so it spends the budget (see above).
            if (e.node != 0 && sn.nodes[e.node - 1].nodetype == NodeType::Sink)
                ++total_completions;
            deliver(e.node, out, M);
            return;
        }

        if (nt == NodeType::ClassSwitch || nt == NodeType::Router || nt == NodeType::Logger) {
            // A PASS-THROUGH NODE HOLDS NOTHING. It changes the class (a
            // ClassSwitch), picks a destination (a Router) or records the
            // crossing (a Logger) and the job continues in the SAME instant, so
            // there is no queue, no service and no row to fill.
            //
            // `link()` synthesizes `CS_<i>_to_<j>` for every link that switches
            // class, so this branch carries every class switch the routing
            // matrix used to hold as an edge attribute. Such a node has ONE
            // outgoing destination, so `draw_node_route` spends no draw on it
            // and the sample path stays in step with the Java engine.
            //
            // The walk is iterative, not recursive, and bounded: a routing that
            // sends a job round a cycle of pass-through nodes never reaches a
            // station and would otherwise hang the run.
            Job out = job;
            std::size_t at = node;
            const std::uint64_t walk = logger_traces.empty() ? 0 : log_walk_id++;
            if (nt == NodeType::Logger) log_passage(node, out.cls, walk);
            for (std::size_t hop = 0; hop <= nnodes; ++hop) {
                const RouteEntry e = draw_node_route(at, out.cls);
                out.cls = e.cls;
                if (e.node == 0) return;
                const NodeType dt = sn.nodes[e.node - 1].nodetype;
                if (dt == NodeType::ClassSwitch || dt == NodeType::Router ||
                    dt == NodeType::Logger) {
                    if (dt == NodeType::Logger) log_passage(e.node, out.cls, walk);
                    at = e.node;
                    continue;
                }
                deliver(e.node, out, from);
                return;
            }
            throw InputError("SolverLDES (native engine): the routing out of node '" +
                             sn.nodes[node - 1].name +
                             "' cycles through pass-through nodes without reaching a station");
        }

        if (nt == NodeType::Fork) {
            // A FORK TAKES EVERY EDGE, so it flattens the two-stage table back
            // into one sibling per (destination, arriving class): there is no
            // dispatcher decision to make and no draw to spend.
            const std::vector<RouteDest>& tab = nroute[node][job.cls];
            if (tab.empty()) return;
            std::vector<RouteEntry> links;
            for (std::size_t di = 0; di < tab.size(); ++di)
                for (std::size_t ci = 0; ci < tab[di].cls.size(); ++ci) {
                    RouteEntry e;
                    e.node = tab[di].node;
                    e.station = tab[di].station;
                    e.sink = tab[di].sink;
                    e.cls = tab[di].cls[ci].first;
                    links.push_back(e);
                }
            const qn::NodeDef& fk = sn.nodes[node - 1];
            const auto* fp = sn.fork_param_of(node);
            const int per_link = std::max(1, static_cast<int>(fk.tasks_per_link + 0.5));

            // How many tasks each branch emits on THIS firing. A plain fork
            // takes `per_link` on every link and draws NOTHING -- which is what
            // keeps every seeded golden and the bit-exact agreement with the
            // Java engine intact. A variable one draws the branch activation
            // and the degree per link, so the count the Join waits for is known
            // only after the draws.
            std::vector<int> per_branch(links.size(), per_link);
            int total = 0;
            const bool variable = fork_is_variable(node);
            for (std::size_t li = 0; li < links.size(); ++li) {
                if (variable) {
                    const std::size_t k0 = links[li].node - 1, r0 = job.cls;
                    const double p = static_cast<double>(fp->fan_out_prob(k0, r0));
                    if (p < 1.0 && g_fork.aux.next_double() >= p) {
                        per_branch[li] = 0;
                    } else if (!fp->fan_out_dist[k0][r0].disabled) {
                        per_branch[li] = sample_fork_degree(fp->fan_out_dist[k0][r0]);
                    } else {
                        per_branch[li] = static_cast<int>(static_cast<double>(fp->fan_out_link(k0, r0)) + 0.5);
                    }
                }
                total += per_branch[li];
            }
            if (total <= 0)
                throw InputError("SolverLDES (native engine): Fork '" + fk.name +
                                 "' emitted no sibling; at least one branch must be certain "
                                 "to emit at least one task");

            ForkSync fs;
            fs.cls = job.cls;
            fs.t_sys = job.t_sys;
            fs.sys_cls = job.sys_cls;
            fs.outer = job.parent;
            fs.t_fork = now;
            fs.pair = fj_pair_of_fork[node];
            fs.total = total;
            fs.required = fs.total;
            const int jn = join_of_fork[node];
            if (jn > 0) {
                auto jd = sn.joindecl.find(static_cast<std::size_t>(jn));
                if (jd != sn.joindecl.end() &&
                    jd->second.strategy != lang::JoinStrategy::STD && jd->second.quorum > 0.0) {
                    // The quorum is a count of THIS fork's siblings, fixed here
                    // rather than at the Join: a Join shared by two forks of
                    // different fan-out would otherwise apply one fork's count
                    // to the other's siblings.
                    fs.required = std::min(fs.total,
                                           std::max(1, static_cast<int>(jd->second.quorum + 0.5)));
                }
            }
            const std::uint64_t pid = ++next_parent;
            fork_sync[pid] = fs;
            for (std::size_t li = 0; li < links.size(); ++li)
                for (int t = 0; t < per_branch[li]; ++t) {
                    Job sib;
                    sib.cls = links[li].cls;
                    sib.t_sys = job.t_sys;
                    sib.sys_cls = job.sys_cls;
                    sib.parent = pid;
                    deliver(links[li].node, sib, M);
                }
            return;
        }

        if (nt == NodeType::Join) {
            auto it = fork_sync.find(job.parent);
            if (it == fork_sync.end()) {
                // Its parent already synchronized: this sibling lost the quorum
                // race and is discarded rather than released a second time. It
                // goes into the SAME accumulators every other station uses, so
                // it is warmup-truncated with them; see Accum::join_dropped.
                //
                // IT STILL ARRIVED. `arrived` is the OFFERED rate, and the whole
                // point of a quorum is that N siblings are offered and only K
                // consumed, so leaving the straggler out reports AN = K*TN and
                // hides the very loss the measurement exists for. The reference
                // counts it the same way: its AN at the join is exactly N times
                // the fork rate under a quorum, not K times.
                const std::size_t jd = node_to_station[node];
                if (jd < M) {
                    acc.arrived[jd][job.cls] += 1.0;
                    acc.join_dropped[jd][job.cls] += 1.0;
                }
                return;
            }
            ForkSync& fs = it->second;
            // A JOIN IS A STATION LIKE ANY OTHER. Its siblings are its queue
            // length and its synchronizations are its completions, so they go
            // into the same accumulators every other station uses and are
            // warmup-truncated with them rather than measured on a private
            // tally the result assembly never reads.
            // `js == M` is a Join the refresh registered as a node and not as a
            // station, which has no row to fill; `handleJoinArrival` gates on
            // the same bound. The synchronization itself runs either way.
            const std::size_t js = node_to_station[node];
            if (js < M) {
                acc.update_qlen(js, job.cls, now);
                acc.qlen[js][job.cls] += 1.0;
                acc.arrived[js][job.cls] += 1.0;
            }
            fs.siblings.push_back(std::make_pair(job.cls, now));
            if (static_cast<int>(fs.siblings.size()) < fs.required) return;

            // Satisfied: the siblings leave the Join together and one job goes on.
            if (js < M) {
                for (std::size_t si = 0; si < fs.siblings.size(); ++si) {
                    const std::size_t sc = fs.siblings[si].first;
                    acc.update_qlen(js, sc, now);
                    acc.qlen[js][sc] -= 1.0;
                    // Each sibling waited from ITS OWN arrival, not the first:
                    // the Join charges the delay it imposed on each.
                    acc.tally_resp(js, sc, now - fs.siblings[si].second);
                }
                acc.completed[js][fs.cls] += 1.0;
            }
            Job merged;
            merged.cls = fs.cls;
            merged.t_sys = fs.t_sys;
            merged.sys_cls = fs.sys_cls;
            merged.parent = fs.outer;
            if (fs.pair >= 0 && fs.cls < K) {
                const std::size_t p = static_cast<std::size_t>(fs.pair);
                fj_resp_sum[p][fs.cls] += now - fs.t_fork;
                fj_resp_cnt[p][fs.cls] += 1.0;
                fj_release[p][fs.cls].push_back(now);
            }
            fork_sync.erase(it);
            const RouteEntry e = draw_node_route(node, merged.cls);
            merged.cls = e.cls;
            deliver(e.node, merged, M);
            return;
        }

        // An ordinary station.
        const std::size_t j = node_to_station[node];
        // A REMOVAL SIGNAL acts on the station and is annihilated: it is
        // intercepted here, before any of the accounting an arrival gets,
        // because it never becomes one.
        if (has_removal_signal && j < M && is_removal_signal[job.cls]) {
            apply_signal(j, job);
            return;
        }
        /**
         * A REPLY ANSWERS ITS CALL AND TRAVELS ON. It releases the server the
         * caller has been holding, lets that station take its next waiting job,
         * and then CONTINUES along its own routing -- which is what separates it
         * from a removal signal, annihilated where it lands. It arrives and
         * leaves in the same instant, taking the released server for zero time
         * (MATLAB `afterEventStationReply` with the reply's service Immediate),
         * so it counts as an ARRIVAL and a COMPLETION here, as the reference
         * counts it.
         *
         * A reply with NO MATCHING CALL is an ORDINARY JOB of its class: it is
         * admitted, queued and served with the service this station declares
         * for it, as MATLAB `State.afterEventStation` treats a REPLY at a station
         * holding no block for it. It used to route straight on from every
         * station, so a Delay giving the reply a think time reported QLen 0
         * (closed 2026-11-17).
         */
        typename std::map<std::uint64_t, PendingCall>::iterator pc = pending_reply.end();
        if (has_sync_call && j < M && is_reply_signal[job.cls]) pc = pending_reply.find(job.call);
        if (pc != pending_reply.end()) {
            acc.completed[j][job.cls] += 1.0;
            acc.arrived[j][job.cls] += 1.0;
            reply_passed[j][job.cls] += 1.0;
            {
                const std::size_t bi = pc->second.station, bs = pc->second.slot;
                const std::size_t bc = pc->second.cls;
                pending_reply.erase(pc);
                StationState& bst = S[bi];
                bst.server_held[bs] = false;
                acc.update_busy(bi, bc, now);
                if (acc.busy[bi][bc] > 0.0) acc.busy[bi][bc] -= 1.0;
                acc.update_qlen(bi, bc, now);
                acc.held[bi][bc] -= 1.0;
                if (!bst.server_blocked[bs]) {
                    serve_next_on_slot(bi, bs);
                    sd_reschedule(bi);
                }
                release_blocked(bi);
            }
            const RouteEntry re2 = draw_node_route(node, job.cls);
            Job onward;
            onward.cls = re2.cls;
            onward.t_sys = job.t_sys;
            onward.sys_cls = job.sys_cls;
            onward.parent = job.parent;
            deliver(re2.node, onward, M);
            return;
        }
        Job moved = job;
        // A closed class completes its passage on reaching its reference
        // station: that crossing IS the system completion, and the elapsed time
        // is the cycle time.
        if (j < M && sn.classes[job.cls].type != lang::JobClassType::OPEN &&
            j + 1 == sn.classes[job.cls].refstat) {
            sys_resp_sum[job.cls] += now - job.t_sys;
            sys_resp_cnt[job.cls] += 1.0;
            sys_completed[job.cls] += 1.0;
            moved.t_sys = now;
            moved.sys_cls = static_cast<int>(moved.cls);
        }
        if (!admit(j, moved, from) && sn.classes[job.cls].type != lang::JobClassType::OPEN)
            throw InputError("SolverLDES (native engine): a closed job was dropped at "
                             "station '" + sn.stations[j].name +
                             "'; a closed class cannot lose population");
    };

    release_delayed_hits = [&](CacheState& cs, std::size_t item, std::size_t node) {
        if (item >= cs.held.size() || cs.held[item].empty()) return;
        std::vector<CacheState::HeldRequest> freed;
        freed.swap(cs.held[item]);
        for (std::size_t i = 0; i < freed.size(); ++i) {
            const CacheState::HeldRequest& hr = freed[i];
            cs.delayed[hr.cls] += 1.0;
            cs.delayed_wait += now - hr.hold_time;
            Job out;
            out.cls = (cs.hit_class[hr.cls] >= 0) ? static_cast<std::size_t>(cs.hit_class[hr.cls])
                                                  : hr.cls;
            out.t_sys = hr.t_sys;
            out.sys_cls = hr.sys_cls;
            const RouteEntry e = draw_node_route(node, out.cls);
            out.cls = e.cls;
            if (e.node != 0 && sn.nodes[e.node - 1].nodetype == NodeType::Sink)
                ++total_completions;
            deliver(e.node, out, M);
        }
    };


    /**
     * The marking as one flat vector over (place slot, class), `p * K + r`,
     * which is what a mode's arcs are indexed by.
     *
     * SUMMED OVER CLASSES UNTIL 2026-08-12, which made every arc colourless and
     * let a token of one class satisfy another's pre-arc.
     */
    auto flat_marking = [&]() {
        std::vector<double> tok(place_nodes.size() * K, 0.0);
        for (std::size_t p = 0; p < place_nodes.size(); ++p)
            for (std::size_t r = 0; r < K; ++r) tok[p * K + r] = marking[p][r];
        return tok;
    };

    /**
     * The tokens the ARCS can see, in the same layout.
     *
     * Identical to the marking at an ordinary place and the DEPOSITORY at a
     * queueing one, which is the whole difference between the two: enabling,
     * inhibiting and the immediate pick are decided on this vector, while a
     * MARKING-DEPENDENT FIRING RATE is still a function of the marking, because
     * `Transition.setFiringRateDependence` is declared over token counts and a
     * place's token count includes the ones it is still serving.
     */
    auto flat_avail = [&]() {
        std::vector<double> tok(place_nodes.size() * K, 0.0);
        for (std::size_t p = 0; p < place_nodes.size(); ++p)
            for (std::size_t r = 0; r < K; ++r) tok[p * K + r] = avail[p][r];
        return tok;
    };

    /**
     * Move the tokens of one firing of `m`.
     *
     * CONSUME FIRST AND DEPOSIT SECOND, which is what a self-loop arc needs: a
     * mode that takes a token from a queueing place and puts one back takes the
     * SERVED one out of the depository and queues the new one for service again.
     * Netting the two against each other would leave the token where it was and
     * the place would never serve anything.
     */
    auto spn_apply = [&](const SpnMode& m) {
        for (std::size_t p = 0; p < place_nodes.size(); ++p)
            for (std::size_t r = 0; r < K; ++r) {
                const double e = m.enabling[p * K + r];
                if (e > 0.0) place_take(p, r, e);
            }
        for (std::size_t p = 0; p < place_nodes.size(); ++p)
            for (std::size_t r = 0; r < K; ++r) {
                const double f = m.firing[p * K + r];
                if (f > 0.0) place_deposit(p, r, f);
            }
        // A token leaving the net to a Sink completes a passage with no response time to
        // charge; one sent to a station enters it as a fresh job, as `routeTokenFromTransition`.
        for (const auto& ex : m.exits) {
            const std::size_t nd = std::get<0>(ex), r = std::get<1>(ex);
            const double n = std::get<2>(ex);
            if (sn.nodes[nd - 1].nodetype == NodeType::Sink) {
                sys_completed[r] += n;
                continue;
            }
            for (double t = 0.0; t + 0.5 < n; t += 1.0) {
                Job job;
                job.cls = r;
                job.t_sys = now;
                job.sys_cls = static_cast<int>(r);
                deliver(nd, job, M);
            }
        }
    };

    /**
     * Fire every enabled IMMEDIATE mode, then arm the timed ones.
     *
     * The immediate modes are exhausted FIRST and to a fixed point: a marking
     * that enables one is not a marking the net rests in, so letting a timed
     * mode fire from it would visit a state the model does not have. The guard
     * bounds a net whose immediate modes form a cycle, which is a modelling
     * error rather than something to simulate forever.
     */
    std::uint64_t fire_tag = 0;
    // The tags of the clocks each (transition, mode) runs; an event whose tag is gone was cancelled.
    std::vector<std::vector<std::vector<std::uint64_t>>> spn_clocks(transitions.size());
    for (std::size_t t = 0; t < transitions.size(); ++t)
        spn_clocks[t].resize(transitions[t].modes.size());
    spn_settle = [&]() {
        if (transitions.empty()) return;
        for (int guard = 0; guard < 1000000; ++guard) {
            // ONE CONFLICT SET ACROSS ALL TRANSITIONS: scanning them in node
            // order and firing the first enabled one made an earlier transition
            // win every conflict with a later one (spn_open_sevenplaces: T2
            // always beat T3, so P4 and P7 starved and P1/P6 grew unbounded).
            const std::vector<double> tok = flat_avail();
            const std::pair<int, int> pick =
                spn_pick_immediate(transitions, tok, [&]() { return uniform01(g_routing); });
            if (pick.first < 0) break;
            const std::size_t t = static_cast<std::size_t>(pick.first);
            const std::size_t k = static_cast<std::size_t>(pick.second);
            // The tokens move in THEIR OWN CLASS: an arc names a (place,
            // class) pair, so a Class2 pre-arc consumes Class2 tokens.
            spn_apply(transitions[t].modes[k]);
            transitions[t].fired[k] += 1.0;
            ++total_completions;
        }
        // EVERY timed mode runs min(servers, enabling degree) clocks of its own law on the full
        // marking, as Solver_ssj's phase 2. A clock survives a marking change it does not lose its
        // enabling to, so a non-exponential law keeps its age; excess clocks are cancelled
        // uniformly at random. A marking-dependent mode is resampled on every change instead,
        // because its rate is a function of the marking (exact for an exponential law).
        const std::vector<double> tok = flat_avail();
        const std::vector<double> mk = flat_marking();
        for (std::size_t t = 0; t < transitions.size(); ++t)
            for (std::size_t k = 0; k < transitions[t].modes.size(); ++k) {
                const SpnMode& m = transitions[t].modes[k];
                if (m.immediate) continue;
                std::vector<std::uint64_t>& live = spn_clocks[t][k];
                const bool on = spn_enabled(m, tok) && !spn_law[t][k].disabled();
                double g = 1.0;
                if (on && m.dep) {
                    g = m.dep(mk);
                    live.clear();
                }
                const std::size_t target =
                    (on && g > 0.0) ? static_cast<std::size_t>(spn_active_servers(m, tok)) : 0;
                while (live.size() > target) {
                    const std::size_t pick = std::min(
                        live.size() - 1, static_cast<std::size_t>(uniform01(g_spn) * live.size()));
                    live.erase(live.begin() + static_cast<std::ptrdiff_t>(pick));
                }
                while (live.size() < target) {
                    Event e;
                    e.t = now + spn_law[t][k].next(g_spn) / g;
                    e.kind = EV_FIRING;
                    e.station = t;
                    e.cls = k;
                    e.tag = ++fire_tag;
                    live.push_back(e.tag);
                    push(e);
                }
            }
    };

    // ---- sample-path recorder (`spInit`) --------------------------------------
    /**
     * Configures the recorder BEFORE the initial placement, as the reference does,
     * so the service draws the placement takes are captured and bound like any
     * other. Decides per stateful node whether its detailed LINE State rows can be
     * encoded; a node that cannot still contributes its counts and its events.
     */
    if (sp_on) {
        for (std::size_t nd = 0; nd < sn.nodes.size(); ++nd) {
            const NodeType nt = sn.nodes[nd].nodetype;
            if (nt == NodeType::Fork || nt == NodeType::Join || nt == NodeType::Place ||
                nt == NodeType::Transition || nt == NodeType::Cache)
                throw UnsupportedError(ErrorKind{"SamplePath"},
                                       std::string("SolverLDES: the sample-path export does not support ") +
                                           lang::node_type_to_text(nt) + " node '" + sn.nodes[nd].name + "'.");
        }
        spt.M = M;
        spt.R = K;
        spt.node_of.assign(M, -1);
        spt.is_source.assign(M, false);
        spt.is_service.assign(M, false);
        spt.detail.assign(M, false);
        spt.fcfs_buffer.assign(M, false);
        spt.phases.assign(M, std::vector<int>(K, 1));
        spt.map_vars.assign(M, std::vector<int>(K, 0));
        spt.map_var_init.assign(M, std::vector<double>(K, 1.0));
        spt.src_script.assign(M, std::vector<sp::ScriptP>(K));
        spt.src_start.assign(M, std::vector<double>(K, 0.0));
        // The declared initial row of a node: the most probable row of its space.
        auto declared_row = [&](std::size_t ind) -> std::vector<double> {
            std::vector<double> row;
            typename std::map<std::size_t, Matrix<T>>::const_iterator it = sn.statespace.find(ind);
            if (it == sn.statespace.end() || it->second.rows() == 0) return row;
            std::size_t best = 0;
            typename std::map<std::size_t, std::vector<T>>::const_iterator pr = sn.stateprior.find(ind);
            if (pr != sn.stateprior.end())
                for (std::size_t r = 1; r < pr->second.size() && r < it->second.rows(); ++r)
                    if (num_traits<T>::to_double(pr->second[r]) > num_traits<T>::to_double(pr->second[best]))
                        best = r;
            for (std::size_t c = 0; c < it->second.cols(); ++c)
                row.push_back(num_traits<T>::to_double(it->second(best, c)));
            return row;
        };
        // Global, as the reference's hasLld/hasCd/hasGd: one dependent station
        // takes the detailed rows away from every station.
        bool sp_dependent = has_gd;
        for (std::size_t i = 0; i < M; ++i)
            if (!S[i].lld.empty() || S[i].has_cd) sp_dependent = true;
        std::vector<std::string> why(M);
        for (std::size_t i = 0; i < M; ++i) {
            const StationState& s = S[i];
            const std::size_t ind = sn.node_of_station(i + 1);
            spt.node_of[i] = static_cast<long long>(ind) - 1;
            if (s.role == Role::Source) {
                spt.is_source[i] = true;
                const std::vector<std::size_t>& mk = sn.stations[i].marked_classes;
                for (std::size_t k = 0; k < K; ++k) {
                    const lang::ProcessType pt = s.off[k] ? lang::ProcessType::DISABLED : s.svc[k].type();
                    int np = sp::phase_count(s.svc[k], s.off[k], true);
                    for (std::size_t m = 1; m < mk.size(); ++m)
                        if (mk[m] == k + 1 && mk[0] != k + 1) np = 1;  // the stream lives on the carrier
                    if (np < 0 || pt == lang::ProcessType::NHPP || pt == lang::ProcessType::NNPP) {
                        why[i] = "a time-inhomogeneous arrival process";
                        np = 1;
                    }
                    spt.phases[i][k] = np;
                }
                continue;
            }
            if (s.role != Role::Queue && s.role != Role::Delay) continue;
            spt.is_service[i] = true;
            const bool delay = s.role == Role::Delay;
            for (std::size_t k = 0; k < K; ++k) {
                int np = sp::phase_count(s.svc[k], s.off[k], false);
                if (!s.off[k] && lang::process_is_marked_stationary(s.svc[k].type()))
                    np = 1;  // marked service is drawn without a walk
                if (np < 0) {
                    why[i] = "a time-inhomogeneous service process";
                    np = 1;
                }
                spt.phases[i][k] = np;
            }
            std::string w = why[i];
            if (w.empty() && !delay && s.sched != SchedStrategy::FCFS &&
                !(s.ps && s.sched != SchedStrategy::LPS)) {
                std::string nm = lang::sched_to_text(s.sched);
                for (char& ch : nm) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
                w = "scheduling " + nm + " (supported: FCFS, the PS family but LPS, and Delay)";
            }
            if (w.empty() && sp_dependent) w = "load-, class-, state- or globally dependent service";
            if (w.empty() && (s.pas || s.polling || s.bmsp)) w = "pass-and-swap, polling or batch service";
            if (w.empty() && (s.has_setup || s.has_breakdown)) w = "setup, delay-off or breakdowns";
            if (w.empty() && s.has_pools) w = "heterogeneous server pools";
            if (w.empty() && !regions.empty()) w = "finite capacity regions";
            for (std::size_t k = 0; w.empty() && k < K; ++k) {
                if ((k < s.has_retrial.size() && s.has_retrial[k]) ||
                    (k < s.has_patience.size() && s.has_patience[k]) ||
                    (k < s.balk.size() && !s.balk[k].empty())) {
                    w = "retrial, reneging or balking";
                } else if (!s.off[k] && s.svc[k].type() == lang::ProcessType::NHPP) {
                    w = "a time-varying service rate";
                } else if (k < s.parallelism.size() && s.parallelism[k] > 1) {
                    w = "server parallelism";
                } else if (k < s.droprule.size() && s.droprule[k] != lang::DropStrategy::DROP &&
                           s.droprule[k] != lang::DropStrategy::WAITQ) {
                    w = "blocking after or before service";
                }
            }
            const std::vector<std::size_t>& nv = sn.nvars[ind - 1];
            for (std::size_t c = K; w.empty() && c < nv.size(); ++c)
                if (nv[c] != 0) w = "routing or cache local variables";
            for (std::size_t k = 0; w.empty() && k < K; ++k) {
                const int n = k < nv.size() ? static_cast<int>(nv[k]) : 0;
                const lang::ProcessType pt = s.svc[k].type();
                const bool map_like = !s.off[k] && (pt == lang::ProcessType::MAP || pt == lang::ProcessType::MMPP2);
                if (n > 0 && !(map_like && n == 1 && s.sched == SchedStrategy::FCFS && !delay && s.nservers == 1))
                    w = "a MAP service outside a single-server FCFS queue";
                spt.map_vars[i][k] = n;
            }
            spt.detail[i] = w.empty();
            spt.fcfs_buffer[i] = !delay && s.sched == SchedStrategy::FCFS;
            why[i] = w;
            if (spt.detail[i]) {
                // MAP local variables trail the declared row, one per MAP class, by class.
                const std::vector<double> init = declared_row(ind);
                std::size_t nv_tot = 0;
                for (std::size_t k = 0; k < K; ++k) nv_tot += static_cast<std::size_t>(spt.map_vars[i][k]);
                if (!init.empty() && init.size() >= nv_tot) {
                    std::size_t off = init.size() - nv_tot;
                    for (std::size_t k = 0; k < K; ++k)
                        if (spt.map_vars[i][k] > 0) spt.map_var_init[i][k] = init[off++];
                }
            }
        }
        // The recorded node list is the REFERENCE's stateful set, in node order.
        // MATLAB and the JAR make EVERY Router stateful (Router < StatefulNode),
        // and so does this struct (`refresh_router_stateful`), so the loop below
        // adds nothing on a refreshed struct; it is kept for a struct whose
        // Router flags were set by hand. A PROB/RAND Router holds no job, so it
        // records the constant row the reference records.
        std::vector<std::size_t> sp_sf(sn.stateful_nodes.begin(), sn.stateful_nodes.end());
        for (std::size_t ind = 1; ind <= sn.nodes.size(); ++ind)
            if (sn.nodes[ind - 1].nodetype == NodeType::Router &&
                std::find(sp_sf.begin(), sp_sf.end(), ind) == sp_sf.end())
                sp_sf.push_back(ind);
        std::sort(sp_sf.begin(), sp_sf.end());
        const std::size_t nsf = sp_sf.size();
        std::vector<std::size_t> sf_nodes(nsf);
        std::vector<std::string> refusal(nsf);
        std::vector<bool> refused(nsf, false);
        spt.station_of_sf.assign(nsf, -1);
        spt.const_row.assign(nsf, std::vector<double>());
        for (std::size_t isf = 0; isf < nsf; ++isf) {
            const std::size_t ind = sp_sf[isf];
            sf_nodes[isf] = ind - 1;
            std::size_t ist = 0;  // 1-based station, 0 = none
            for (std::size_t i = 0; i < M; ++i)
                if (sn.node_of_station(i + 1) == ind) ist = i + 1;
            if (ist >= 1 && ist <= M && (spt.is_service[ist - 1] || spt.is_source[ist - 1])) {
                spt.station_of_sf[isf] = static_cast<long long>(ist - 1);
                refusal[isf] = why[ist - 1];
            } else {
                const std::vector<std::size_t>& nv = sn.nvars[ind - 1];
                for (std::size_t c = K; refusal[isf].empty() && c < nv.size(); ++c)
                    if (nv[c] != 0) refusal[isf] = "routing or cache local variables";
                std::vector<double> init = declared_row(ind);
                spt.const_row[isf] = init.empty() ? std::vector<double>(K, 0.0) : init;
            }
            refused[isf] = !refusal[isf].empty();
        }
        spt.rec = sp::Recorder(static_cast<std::size_t>(o.sample_path_events), sf_nodes, K, refusal, refused);
        spt.seed(o.seed > 0 ? static_cast<long long>(o.seed) : 0LL);
    }

    // ---- initial state -----------------------------------------------------
    /**
     * WARM START, `--initsol`: the placement a companion solver's steady state
     * implies, as a STATION-MAJOR vector [st0_cl0, ..., stM-1_clK-1].
     *
     * It REPLACES the reference-station placement of the closed classes; the
     * open arrival streams are armed either way. A Petri net is exempt: its
     * tokens live in Places and not in the service queues this vector
     * describes, so a station-based placement would put nothing anywhere and
     * then fail the conservation check.
     *
     * CLASSES DESCEND WITHIN A STATION. Every initial job arrives at time 0, so
     * under an order-preserving discipline the LAST one injected holds the
     * server; ascending order puts the highest-index class in service, which is
     * the mirror of what `State.initDefault` encodes and selects the other
     * closed communicating class on a chain made reducible by non-overtaking
     * routing -- a different stationary distribution, not a different tie-break.
     */
    /**
     * The stations whose job-level state init_jobs and track_jobs can carry:
     * FCFS queues, the PS family and Delays, in a model with no feature that
     * keeps state outside the jobs' residual work. Refused by name otherwise,
     * as `ldes_engine_reject` does, because a restored run that silently lost
     * that state reports numbers nothing downstream can tell from correct ones.
     */
    auto job_state_check = [&](std::size_t i) {
        const StationState& s = S[i];
        std::string why;
        if (!place_nodes.empty() || !regions.empty() || !sn.fj.empty() || has_spawn)
            why = "Petri-net places, finite capacity regions, fork-join or spawning";
        else if (has_removal_signal || has_sync_call)
            why = "G-network removal signals or synchronous calls";
        else if (has_gd || slotted)
            why = "global state dependence or slotted time";
        else if (!s.lld.empty() || s.has_cd || s.state_dependent)
            why = "load-, class- or state-dependent service";
        else if (s.pas || s.polling || s.bmsp)
            why = "pass-and-swap, polling or batch service";
        else if (s.has_setup || s.has_breakdown || s.has_pools || s.has_parallelism)
            why = "setup, breakdowns, server pools or server parallelism";
        else if (s.role == Role::Queue && !s.ps && s.sched != SchedStrategy::FCFS)
            why = std::string("scheduling ") + lang::sched_to_text(s.sched) +
                  " (supported: FCFS, the PS family and Delay)";
        else
            for (std::size_t r = 0; r < K && why.empty(); ++r) {
                if (s.off[r]) continue;
                if ((r < s.has_retrial.size() && s.has_retrial[r]) ||
                    (r < s.has_patience.size() && s.has_patience[r]) || s.svc[r].time_varying())
                    why = "retrial, reneging or a time-varying service law";
            }
        if (!why.empty())
            throw UnsupportedError(ErrorKind{"InitJobs"},
                                   "SolverLDES (native engine): init_jobs/track_jobs do not support station '" +
                                       sn.stations[i].name + "': " + why);
    };

    /**
     * JOB-LEVEL INITIAL STATE, `options.init_jobs`, one row per job:
     * [station, class, remaining, elapsed, qage, sage, order, id].
     *
     * Each row carries the job's residual work, so a run continues exactly where
     * an earlier one stopped; `finalJobs` is the export in the same layout. A
     * positive `remaining` is used as given; -1 draws a full service time and -2
     * draws the residual given the attained `elapsed`, by rejection (S given
     * S > elapsed), which is exact for any law. qage and sage become arrival
     * instants in the past, so response times count the time already spent.
     * Rows are injected per station in increasing `order`: the first ones take
     * the free servers and the rest wait in that order, which the FCFS heap
     * honours only if the arrival instants increase strictly, so they are
     * nudged by one ulp where `qage` ties or disagrees with `order`.
     */
    if (init_jobs_on) {
        const Matrix<double>& J = o.init_jobs;
        if (J.cols() < 7)
            throw InputError("SolverLDES (native engine): init_jobs needs the columns [station, class, "
                             "remaining, elapsed, qage, sage, order(, id)], got " +
                             std::to_string(J.cols()) + " columns");
        std::vector<std::size_t> rows(J.rows());
        std::iota(rows.begin(), rows.end(), std::size_t(0));
        std::stable_sort(rows.begin(), rows.end(), [&](std::size_t a, std::size_t b) {
            if (J(a, 0) != J(b, 0)) return J(a, 0) < J(b, 0);
            return J(a, 6) < J(b, 6);
        });
        std::size_t last_station = M;
        double last_arrival = -std::numeric_limits<double>::infinity();
        for (std::size_t row : rows) {
            const double sv = J(row, 0), kv = J(row, 1);
            if (!(sv >= 0.0 && sv < static_cast<double>(M) && kv >= 0.0 && kv < static_cast<double>(K)))
                throw InputError("SolverLDES (native engine): init_jobs row " + std::to_string(row) +
                                 " names station " + std::to_string(sv) + ", class " + std::to_string(kv) +
                                 "; the model has " + std::to_string(M) + " stations and " +
                                 std::to_string(K) + " classes");
            const std::size_t i = static_cast<std::size_t>(sv), k = static_cast<std::size_t>(kv);
            if (S[i].role != Role::Queue && S[i].role != Role::Delay)
                throw InputError("SolverLDES (native engine): init_jobs row " + std::to_string(row) +
                                 " places a job at station '" + sn.stations[i].name +
                                 "', which is not a Queue or Delay");
            job_state_check(i);
            const double remaining = J(row, 2), el = J(row, 3), qage = J(row, 4), sage = J(row, 5);
            if (!(el >= 0.0 && qage >= 0.0 && sage >= qage))
                throw InputError("SolverLDES (native engine): init_jobs row " + std::to_string(row) +
                                 " needs elapsed >= 0 and sage >= qage >= 0");
            Job job;
            job.cls = k;
            job.t_sys = now - sage;
            job.sys_cls = static_cast<int>(k);
            if (i != last_station) {
                last_station = i;
                last_arrival = -std::numeric_limits<double>::infinity();
            }
            job.t_arr = std::max(now - qage,
                                 std::nextafter(last_arrival, std::numeric_limits<double>::infinity()));
            last_arrival = job.t_arr;
            job.ext = (J.cols() >= 8) ? static_cast<std::int64_t>(J(row, 7)) : -1;
            if (remaining > 0.0) {
                job.service = remaining;
            } else if (remaining == -2.0) {
                const int max_tries = 1000000;
                int t = 0;
                for (; t < max_tries; ++t) {
                    const double v = S[i].svc[k].next_at(g_svc[i][k], now);
                    if (v > el) {
                        job.service = v - el;
                        break;
                    }
                }
                if (t == max_tries)
                    throw InputError("SolverLDES (native engine): init_jobs could not draw a residual for "
                                     "class '" + sn.classes[k].name + "' with elapsed = " +
                                     std::to_string(el) + " (P(S > elapsed) is below 1e-6); give it explicitly");
            } else if (remaining != -1.0) {
                throw InputError("SolverLDES (native engine): init_jobs row " + std::to_string(row) +
                                 " has remaining = " + std::to_string(remaining) +
                                 "; use a positive residual, -1 (draw a full service) or -2 (draw given elapsed)");
            }
            if (job.service > 0.0) {
                job.preset = true;
                job.remaining = job.service;
                job.elapsed = el;
            }
            pending_preset = true;
            if (!admit(i, job, M))
                throw InputError("SolverLDES (native engine): init_jobs row " + std::to_string(row) +
                                 " does not fit station '" + sn.stations[i].name + "'");
        }
        for (std::size_t r = 0; r < K; ++r) {
            if (sn.classes[r].type == lang::JobClassType::OPEN) continue;
            double held = 0.0;
            for (std::size_t i = 0; i < M; ++i) held += acc.qlen[i][r];
            const double want = sn.classes[r].population;
            if (std::fabs(held - want) > 0.5)
                throw InputError("SolverLDES (native engine): init_jobs holds " +
                                 std::to_string(static_cast<long>(held + 0.5)) + " jobs of class '" +
                                 sn.classes[r].name + "' against a population of " +
                                 std::to_string(static_cast<long>(want + 0.5)));
        }
    }
    // The placement is `init_sol` when given, else the model's declared initial state.
    const std::vector<double> placement =
        init_jobs_on ? std::vector<double>()
                     : (!o.init_sol.empty() ? o.init_sol : ldes_declared_placement(sn));
    const bool warm_start = !init_jobs_on && !placement.empty() && place_nodes.empty();
    if (warm_start) {
        for (std::size_t i = 0; i < M; ++i) {
            if (S[i].role != Role::Queue && S[i].role != Role::Delay) continue;
            for (std::size_t k = K; k-- > 0;) {
                const std::size_t idx = i * K + k;
                if (idx >= placement.size()) continue;
                const double v = placement[idx];
                if (!(v > 0.0)) continue;
                const std::size_t count = static_cast<std::size_t>(v);
                for (std::size_t j = 0; j < count; ++j) {
                    Job job;
                    job.cls = k;
                    job.t_sys = 0.0;
                    job.sys_cls = static_cast<int>(k);
                    if (!admit(i, job, M))
                        throw InputError("SolverLDES (native engine): the warm-start placement "
                                         "of class '" + sn.classes[k].name + "' does not fit "
                                         "station '" + sn.stations[i].name + "'");
                }
            }
        }
        // A closed class must be placed in full: a warm start that loses jobs is
        // a different model, and the loss is invisible in every mean it reports.
        for (std::size_t r = 0; r < K; ++r) {
            if (sn.classes[r].type == lang::JobClassType::OPEN) continue;
            double held = 0.0;
            for (std::size_t i = 0; i < M; ++i) held += acc.qlen[i][r];
            const double want = sn.classes[r].population;
            if (std::fabs(held - want) > 0.5)
                throw InputError("SolverLDES (native engine): the warm-start placement holds " +
                                 std::to_string(static_cast<long>(held + 0.5)) + " jobs of class '" +
                                 sn.classes[r].name + "' against a population of " +
                                 std::to_string(static_cast<long>(want + 0.5)));
        }
    }
    // Every breakdown-carrying station starts UP with its first failure armed,
    // which is the reference's initial condition: a model that started down
    // would report a transient nobody asked for.
    for (std::size_t i = 0; i < M; ++i) {
        if (!S[i].has_breakdown) continue;
        Event e;
        e.t = S[i].failure_time.next_at(g_aux[i], 0.0);
        e.kind = EV_BREAKDOWN;
        e.station = i;
        push(e);
    }

    std::vector<Sampler> arrival(K);
    std::vector<double> lambda(K, 0.0);
    // `Source.setArrivalBatch`: a batch-size law bolted onto a renewal stream, drawn
    // alongside the interarrival time and consumed by the release loop below. It is
    // the SEPARATE mechanism from a process that carries its own sizes -- the two are
    // refused together above -- and it rides a stream of its own on the reference's
    // own `seed + 991*(srcIdx+1) + 97*(k+1)` band, so adding a batch law to a model
    // does not shift any other draw. The LAW matches the reference; the sample path
    // does not, because the reference inverts its discrete families off
    // java.util.Random and these invert off the MRG stream.
    std::vector<Sampler> arr_batch(K);
    std::vector<bool> has_arr_batch(K, false);
    std::vector<Rng> g_arr_batch;
    g_arr_batch.reserve(K);
    for (std::size_t k = 0; k < K; ++k)
        g_arr_batch.push_back(Rng(seed_ll, 991LL + 97LL * (static_cast<long long>(k) + 1LL)));
    if (source_st < M) {
        const auto& sb = sn.stations[source_st].arrival_batch;
        for (std::size_t r = 0; r < K && r < sb.size(); ++r) {
            if (sb[r].disabled) continue;
            arr_batch[r] = Sampler(sb[r], "the arrival batch of class '" + sn.classes[r].name +
                                              "' at station '" + sn.stations[source_st].name + "'");
            has_arr_batch[r] = true;
        }
    }

    // ---- the Source's mark -> class binding -------------------------------
    //
    // `marked_classes` is 1-based and ordered by mark, so mark k names class
    // `mark_class[k-1]` in the 0-based form used here. The FIRST marked class is the
    // CARRIER: only its stream is armed, and every arrival it produces is routed to
    // the class its mark names. The other marked classes share the one modulating
    // chain and must NOT arm streams of their own, or the model would run K
    // independent copies of the process instead of one marked process. This mirrors
    // `Solver_ssj`'s markedGroupClass / markedCarrierClass.
    //
    // Their SOURCE THROUGHPUT is the per-mark rate pie*D1k*e, not the aggregate: the
    // whole binding shares one Distrib, so `1/mean()` would report the total stream
    // K times over.
    std::vector<std::size_t> mark_class;
    std::vector<double> mark_rate;
    std::size_t mark_carrier = K;
    if (source_st < M) {
        for (std::size_t c : sn.stations[source_st].marked_classes)
            if (c >= 1 && c <= K) mark_class.push_back(c - 1);
    }
    /**
     * The width-weighted time average of one segment list, i.e. the nominal block.
     *
     * `sched_dist` builds the nominal D0/D1 this way and `mmapt` the nominal per-mark
     * blocks; this is the same average applied to a (mark, batch) list, which nothing
     * stores because `Dmark` carries the MARK reading for a BMMAPt.
     */
    auto nominal_of = [](const std::vector<T>& bp, const std::vector<Matrix<T>>& segs) {
        const T zero = num_traits<T>::from_int(0);
        Matrix<T> acc(segs[0].rows(), segs[0].cols(), zero);
        T total = zero;
        for (std::size_t k = 0; k + 1 < bp.size(); ++k) total += T(bp[k + 1] - bp[k]);
        for (std::size_t k = 0; k < segs.size(); ++k) {
            const T w = T(T(bp[k + 1] - bp[k]) / total);
            for (std::size_t a = 0; a < acc.rows(); ++a)
                for (std::size_t b = 0; b < acc.cols(); ++b) acc(a, b) += w * segs[k](a, b);
        }
        return acc;
    };
    /**
     * JOBS PER EPOCH of an arrival process that carries its own batch sizes, and 1.0
     * for one that does not.
     *
     * A batch epoch is ONE EVENT and `b` JOBS, so the Source row of TN -- which is
     * analytic here, not counted -- has to report the JOB rate or it will not balance
     * against the counted throughput of the stations downstream. Getting this wrong
     * reads an M[3]/M/2 as an M/M/2 at a third of the task rate, which is exactly the
     * failure the old `arrival_batch` refusal existed to prevent. An unbatched
     * process returns 1.0, so every existing model's Source row is untouched.
     */
    auto mean_batch_of = [&](const lang::Distrib<T>& cd) -> double {
        std::vector<Matrix<T>> blocks;
        std::vector<std::size_t> sizes;
        if (cd.type == lang::ProcessType::BMAP) {
            for (std::size_t b = 0; b < cd.Dmark.size(); ++b) {
                blocks.push_back(cd.Dmark[b]);
                sizes.push_back(b + 1);
            }
        } else if (cd.has_batch_schedule()) {
            for (std::size_t c = 0; c < cd.sched_Dbatch.size(); ++c)
                for (std::size_t b = 0; b < cd.sched_Dbatch[c].size(); ++b) {
                    blocks.push_back(nominal_of(cd.sched_bp, cd.sched_Dbatch[c][b]));
                    sizes.push_back(b + 1);
                }
        }
        if (blocks.empty()) return 1.0;
        mam::Mmap<T> mm;
        mm.D0 = cd.D0;
        mm.D1 = cd.D1;
        mm.Dc = blocks;
        const std::vector<T> lam = mam::mmap_lambda(mm);
        double epochs = 0.0, jobs = 0.0;
        for (std::size_t b = 0; b < blocks.size(); ++b) {
            const double v = num_traits<T>::to_double(lam[b]);
            epochs += v;
            jobs += static_cast<double>(sizes[b]) * v;
        }
        return (epochs > 0.0) ? (jobs / epochs) : 1.0;
    };
    if (!mark_class.empty()) {
        mark_carrier = mark_class[0];
        const lang::Distrib<T>& cd = sn.service[source_st][mark_carrier];
        if (cd.Dmark.size() < mark_class.size())
            throw InputError("SolverLDES (native engine): the Source binds " +
                             std::to_string(mark_class.size()) +
                             " marks but its arrival process carries only " +
                             std::to_string(cd.Dmark.size()) + " marked blocks");
        if (cd.has_batch_schedule()) {
            // A BMMAPt's per-mark JOB rate, sum_b b * theta * D_(c,b) * e. Through the
            // same `mmap_lambda` as the unbatched case, on the (mark, batch) nominals
            // flattened mark-major: the weighting is by the STATIONARY phase
            // distribution and must not be re-implemented per axis.
            const std::size_t B = cd.sched_Dbatch[0].size();
            std::vector<Matrix<T>> blocks;
            for (std::size_t c = 0; c < cd.sched_Dbatch.size(); ++c)
                for (std::size_t b = 0; b < B; ++b)
                    blocks.push_back(nominal_of(cd.sched_bp, cd.sched_Dbatch[c][b]));
            mam::Mmap<T> mm;
            mm.D0 = cd.D0;
            mm.D1 = cd.D1;
            mm.Dc = blocks;
            const std::vector<T> lam = mam::mmap_lambda(mm);
            for (std::size_t k = 0; k < mark_class.size(); ++k) {
                double jobs = 0.0;
                for (std::size_t b = 0; b < B; ++b)
                    jobs += static_cast<double>(b + 1) *
                            num_traits<T>::to_double(lam[k * B + b]);
                mark_rate.push_back(jobs);
            }
        } else {
            mam::Mmap<T> mm;
            mm.D0 = cd.D0;
            mm.D1 = cd.D1;
            mm.Dc = cd.Dmark;
            const std::vector<T> lam = mam::mmap_lambda(mm);
            for (std::size_t k = 0; k < mark_class.size(); ++k)
                mark_rate.push_back(num_traits<T>::to_double(lam[k]));
        }
    }
    // True for a marked class that is not the carrier.
    const std::vector<std::size_t>& mkc = mark_class;
    auto marked_non_carrier = [&mkc, &mark_carrier](std::size_t r) {
        if (mkc.empty() || r == mark_carrier) return false;
        for (std::size_t c : mkc)
            if (c == r) return true;
        return false;
    };

    for (std::size_t r = 0; r < K; ++r) {
        if (sn.classes[r].type == lang::JobClassType::OPEN) {
            if (source_st >= M)
                throw InputError("SolverLDES (native engine): an open class with no Source");
            if (S[source_st].off[r]) continue;
            arrival[r] = S[source_st].svc[r];
            // The EPOCH rate, scaled to a JOB rate by the mean batch each epoch
            // releases: its own, for a BMAP or BMMAPt, or the separate
            // `Source.setArrivalBatch` law. Both are 1 for an unbatched stream.
            lambda[r] = mean_batch_of(sn.service[source_st][r]) / arrival[r].mean();
            if (has_arr_batch[r]) lambda[r] = arr_batch[r].mean() / arrival[r].mean();
            for (std::size_t k = 0; k < mark_class.size(); ++k)
                if (mark_class[k] == r) lambda[r] = mark_rate[k];
            // A non-carrier receives its jobs through the carrier's arrivals.
            if (marked_non_carrier(r)) continue;
            Event e;
            e.t = sp_draw_arr(source_st, r, arrival[r], g_arr[r], 0.0);
            e.kind = EV_ARRIVAL;
            e.station = source_st;
            e.cls = r;
            push(e);
        }
    }
    // CLOSED CLASSES ARE INJECTED IN DESCENDING ORDER, as the warm-start path
    // above and the reference's `initClosedClassPopulations` do, so the job ids
    // and the job holding the server agree in sample paths and Logger traces.
    for (std::size_t r = K; r-- > 0;) {
        if (sn.classes[r].type != lang::JobClassType::OPEN) {
            if (warm_start || init_jobs_on) continue;  // already placed from the warm start
            const double n = sn.classes[r].population;
            if (!(n >= 0.0) || !std::isfinite(n))
                throw InputError("SolverLDES (native engine): class '" + sn.classes[r].name +
                                 "' has a population that is not a finite count");
            const std::size_t refst = sn.classes[r].refstat;
            if (refst == 0 || refst > M)
                throw InputError("SolverLDES (native engine): class '" + sn.classes[r].name +
                                 "' has no reference station");
            // A CLOSED CLASS OF A PETRI NET IS ALREADY PLACED: its jobs are
            // TOKENS and they live in the initial marking, which the SPN section
            // above widened by exactly this population. Admitting them here as
            // well would both double the population and fail outright, since a
            // place serves no job through `admit` -- which is how every Petri
            // net reaching this engine used to die, queueing or not, under a
            // message about a station that "does not serve" the class.
            // `initClosedClassPopulations` skips the injection on a Place for
            // the same reason.
            if (sn.stations[refst - 1].nodetype == NodeType::Place) continue;
            const std::size_t count = static_cast<std::size_t>(n + 0.5);
            for (std::size_t j = 0; j < count; ++j) {
                Job job;
                job.cls = r;
                job.t_sys = 0.0;
                job.sys_cls = static_cast<int>(r);
                if (!admit(refst - 1, job, M))
                    throw InputError("SolverLDES (native engine): the initial population of "
                                     "class '" + sn.classes[r].name +
                                     "' does not fit its reference station's capacity");
            }
        }
    }

    // ---- convergence-based stopping -----------------------------------------
    Convergence cnvg;
    cnvg.init(M, K, o, max_events);
    std::vector<std::size_t> servers_of(M, 1);
    std::vector<bool> delay_of(M, false);
    std::vector<std::vector<bool>> off_of(M, std::vector<bool>(K, true));
    std::vector<std::vector<bool>> cnvg_lost(M, std::vector<bool>(K, false));
    for (std::size_t i = 0; i < M; ++i) {
        servers_of[i] = S[i].nservers;
        delay_of[i] = S[i].role == Role::Delay;
        for (std::size_t r = 0; r < K; ++r)
            off_of[i][r] = S[i].off[r] || S[i].role == Role::Source ||
                           S[i].role == Role::Synchronization;
    }
    std::uint64_t last_cnvg_events = 0;
    bool converged = false;

    // The initial tokens of a queueing place are queued, not deposited, so the
    // embedded queues have to be started before the net can settle: until a
    // token has been served it is in no depository and no output arc sees it.
    for (std::size_t p = 0; p < place_nodes.size(); ++p)
        if (qplace[p]) place_try_start(p);
    // The immediate modes settle the initial marking before any clock runs.
    spn_settle();

    // PLACING THE INITIAL STATE IS NOT AN ARRIVAL. The closed populations, a warm
    // start and the settling firings above all go through `admit`, which counts
    // an arrival; the reference counts none of them (`arrivedCustomers` moves
    // only once `warmupDone`, which no filter sets before the initial state is
    // in place). MSER and the fixed reset hid the difference; under `--tranfilter
    // none` the reference station's AN read N/T above the JAR (closed 2026-11-14).
    for (std::size_t a = 0; a < M; ++a) std::fill(acc.arrived[a].begin(), acc.arrived[a].end(), 0.0);

    // ---- MSER-5 and batch-means bookkeeping --------------------------------
    Observations obs(M, K, o.tranfilter == "mser5", o.mserbatch > 0 ? o.mserbatch : 5);
    for (std::size_t i = 0; i < M; ++i)
        if (S[i].role == Role::Source || S[i].role == Role::Synchronization) obs.in_mser[i] = 0;
    std::uint64_t mser_interval = max_events / 1000ULL;
    if (mser_interval < 1) mser_interval = 1;
    std::uint64_t last_mser_events = 0;
    // The arrival counters as the current event found them, armed only when the
    // event may trigger an observation (see `Observations::collect`).
    std::vector<std::vector<double>> arrived_at_event = acc.arrived;


    // ---- transient sampling and the joint-state histogram ---------------------
    /**
     * A TRANSIENT run is bounded by SIMULATED TIME, not by completions.
     *
     * `options.timespan = [t0, t1]` sets the horizon and the completion budget
     * is then ignored, exactly as the reference does: a transient trajectory is
     * a function of time, so stopping on an event count would end it at a
     * different instant on every path and make the series incomparable across
     * seeds.
     */
    const bool transient_run = o.has_timespan && std::isfinite(o.t1) && o.t1 > o.t0;
    const double horizon = transient_run ? o.t1 : std::numeric_limits<double>::infinity();
    // o.tranobs points when given, else ~1000: enough to draw and few enough that
    // the series is not itself a memory problem on a long horizon. Same default as the JAR.
    const double tran_points = (o.tranobs > 0) ? static_cast<double>(o.tranobs) : 1000.0;
    const double tran_interval = transient_run ? (o.t1 - o.t0) / tran_points : 0.0;
    double next_tran_sample = transient_run ? o.t0 + tran_interval : 0.0;
    double last_tran_time = transient_run ? o.t0 : 0.0;
    std::vector<double> tran_times;
    std::vector<std::vector<std::vector<double>>> tran_q(M, std::vector<std::vector<double>>(K));
    std::vector<std::vector<std::vector<double>>> tran_u(M, std::vector<std::vector<double>>(K));
    std::vector<std::vector<std::vector<double>>> tran_t(M, std::vector<std::vector<double>>(K));
    std::vector<std::vector<double>> last_tran_q(M, std::vector<double>(K, 0.0));
    std::vector<std::vector<double>> last_tran_b(M, std::vector<double>(K, 0.0));
    std::vector<std::vector<double>> last_tran_c(M, std::vector<double>(K, 0.0));

    /**
     * The EXACT joint-state residence time, keyed by the aggregate state row.
     *
     * `histogram_space` plus `histogram_time` let a caller evaluate its own
     * reward on the empirical distribution, INCLUDING a nonlinear one:
     * E[r] = sum_s (t_s / sum t) r(state_s) is exact only because the residence
     * time of each distinct state is kept, which a trajectory of means cannot
     * reconstruct.
     */
    std::map<std::vector<int>, double> histogram;
    std::vector<std::pair<double, std::vector<int>>> trajectory;
    double hist_last = 0.0;
    // A transient run needs the state walk anyway; a steady-state one pays for
    // it only when asked.
    const bool want_traj = transient_run || o.export_trajectory;
    const bool want_hist = transient_run || o.export_histogram || want_traj;

    auto joint_state = [&]() {
        std::vector<int> row(M * K, 0);
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r)
                row[i * K + r] = static_cast<int>(acc.qlen[i][r] + acc.held[i][r] + 0.5);
        return row;
    };
    auto hist_accumulate = [&]() {
        if (!want_hist) return;
        const double dt = now - hist_last;
        if (dt > 0.0) {
            const std::vector<int> row = joint_state();
            histogram[row] += dt;
            if (want_traj) trajectory.push_back(std::make_pair(hist_last, row));
        }
        hist_last = now;
    };

    auto tran_sample = [&]() {
        const double dt = now - last_tran_time;
        tran_times.push_back(now);
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r) {
                if (dt > 0.0) {
                    tran_q[i][r].push_back((acc.tot_qlen[i][r] - last_tran_q[i][r]) / dt);
                    const double c = S[i].util_peak;
                    tran_u[i][r].push_back(
                        (S[i].role == Role::Delay)
                            ? (acc.tot_qlen[i][r] - last_tran_q[i][r]) / dt
                            : (acc.tot_busy[i][r] - last_tran_b[i][r]) / (dt * c));
                    tran_t[i][r].push_back((acc.completed[i][r] - last_tran_c[i][r]) / dt);
                } else {
                    tran_q[i][r].push_back(acc.qlen[i][r] + acc.held[i][r]);
                    tran_u[i][r].push_back(0.0);
                    tran_t[i][r].push_back(0.0);
                }
                last_tran_q[i][r] = acc.tot_qlen[i][r];
                last_tran_b[i][r] = acc.tot_busy[i][r];
                last_tran_c[i][r] = acc.completed[i][r];
            }
        last_tran_time = now;
    };

    // ---- sample-path snapshots (`spSnapshot`) --------------------------------
    /**
     * The jobs held at every detailed station NOW, with the phase segment each one
     * has reached; `prev` carries the segments already reached, so a phase never
     * runs backwards across two snapshots. A station that is not detailed reports
     * its counts only. Reads the stations and changes nothing.
     */
    auto sp_snapshot = [&](double t, const sp::Snap* prev) -> sp::Snap {
        sp::Snap snap;
        snap.jobs.assign(M, std::vector<sp::Job>());
        snap.counts.assign(M, std::vector<int>(K, 0));
        std::map<std::uint64_t, const sp::Job*> prev_jobs;
        if (prev)
            for (const std::vector<sp::Job>& l : prev->jobs)
                for (const sp::Job& j : l) prev_jobs[j.key] = &j;
        auto prev_of = [&](std::uint64_t key) -> const sp::Job* {
            std::map<std::uint64_t, const sp::Job*>::const_iterator it = prev_jobs.find(key);
            return it == prev_jobs.end() ? nullptr : it->second;
        };
        for (std::size_t i = 0; i < M; ++i) {
            if (!spt.is_service[i]) continue;
            StationState& s = S[i];
            if (!spt.detail[i]) {
                for (std::size_t k = 0; k < K; ++k)
                    snap.counts[i][k] = static_cast<int>(acc.qlen[i][k] + acc.held[i][k] + 0.5);
                continue;
            }
            std::vector<sp::Job>& jobs = snap.jobs[i];
            if (!s.buffer.empty()) {
                std::vector<Job> waiting(s.buffer);
                std::stable_sort(waiting.begin(), waiting.end(),
                                 [&s](const Job& a, const Job& b) { return s.cmp(b, a); });
                for (const Job& c : waiting) {
                    sp::Job j;
                    j.key = c.id;
                    j.cls = c.cls;
                    j.in_service = false;
                    j.t0 = t;
                    std::map<std::uint64_t, sp::ScriptP>::const_iterator it = spt.scripts.find(c.id);
                    if (it != spt.scripts.end()) {
                        j.script = it->second;
                    } else if (c.service > 0.0) {
                        j.script = spt.script_for(c.id, i, c.cls, c.service, t);
                    }
                    jobs.push_back(j);
                }
            }
            if (s.role == Role::Delay) {
                std::vector<const Job*> live;
                for (const Job& c : delay_live[i]) live.push_back(&c);
                std::stable_sort(live.begin(), live.end(), [](const Job* a, const Job* b) {
                    if (a->t_arr != b->t_arr) return a->t_arr < b->t_arr;
                    return a->t_sys < b->t_sys;
                });
                for (const Job* c : live) {
                    sp::Job j;
                    j.key = c->id;
                    j.cls = c->cls;
                    j.in_service = true;
                    j.t0 = c->t_arr;
                    j.att0 = 0.0;
                    j.rate = 1.0;
                    j.script = spt.script_for(c->id, i, c->cls, c->due - c->t_arr, t);
                    const sp::Job* pj = prev_of(c->id);
                    j.seg = j.script->seg_at(t - c->t_arr, (pj && pj->in_service) ? pj->seg : 0);
                    jobs.push_back(j);
                }
            } else if (s.ps) {
                const std::vector<double> rates =
                    s.ps_jobs.empty() ? std::vector<double>()
                                      : ps_shares(s.sched, s.ps_jobs, ps_servers(i), s.weight, K);
                const double dt = t - s.ps_last_update;
                for (std::size_t q = 0; q < s.ps_jobs.size(); ++q) {
                    const PsJob& pc = s.ps_jobs[q];
                    sp::Job j;
                    j.key = pc.id;
                    j.cls = pc.cls;
                    j.in_service = true;
                    j.script = spt.script_for(pc.id, i, pc.cls, pc.total, t);
                    const double att = pc.total - (pc.remaining - rates[q] * dt);
                    const sp::Job* pj = prev_of(pc.id);
                    j.seg = j.script->seg_at(att, pj ? pj->seg : 0);
                    j.t0 = t;
                    j.att0 = att;
                    j.rate = rates[q];
                    jobs.push_back(j);
                }
            } else {
                std::vector<std::size_t> slots;
                for (std::size_t c = 0; c < s.server.size(); ++c)
                    if (s.server_busy[c] && !(c < s.server_blocked.size() && s.server_blocked[c]))
                        slots.push_back(c);
                std::stable_sort(slots.begin(), slots.end(), [&s](std::size_t a, std::size_t b) {
                    if (s.server_start[a] != s.server_start[b]) return s.server_start[a] < s.server_start[b];
                    if (s.server[a].t_arr != s.server[b].t_arr) return s.server[a].t_arr < s.server[b].t_arr;
                    return s.server[a].t_sys < s.server[b].t_sys;
                });
                for (std::size_t c : slots) {
                    const Job& job = s.server[c];
                    const double start = s.server_start[c];
                    sp::Job j;
                    j.key = job.id;
                    j.cls = job.cls;
                    j.in_service = true;
                    j.t0 = start;
                    j.att0 = 0.0;
                    j.rate = 1.0;
                    j.script = spt.script_for(job.id, i, job.cls, (start + job.service) - start, t);
                    const sp::Job* pj = prev_of(job.id);
                    j.seg = j.script->seg_at(t - start, (pj && pj->in_service) ? pj->seg : 0);
                    jobs.push_back(j);
                }
            }
            for (const sp::Job& j : jobs) snap.counts[i][j.cls] += 1;
        }
        spt.snap_sources(snap, t, prev);
        return snap;
    };
    auto sp_sampler_phase = [&](std::size_t i, std::size_t k) -> int { return S[i].svc[k].sp_phase(); };

    /**
     * FIXED WARMUP, `--tranfilter fixed --warmupfrac f` (closed 2026-11-14).
     *
     * The reference's `resetStatistics`: once the counted completions reach
     * floor(maxEvents * f), every statistic restarts at that instant and the
     * run is measured from there (`getActualSimTime` = now - warmupEndTime).
     * The state (queues, jobs in service, cache contents, the marking) is kept;
     * the integrals, tallies and counters are zeroed, including the ones the
     * reference only starts counting once `warmupDone` holds (arrivals, drops,
     * balks, reneging, retrials, system completions, region and orbit
     * integrals), which is the same thing. An arrival the crossing completion
     * causes downstream belongs to the measured window, as in the reference,
     * whose check runs before the departing job is routed. The observation
     * series restarts too, so the confidence intervals read the post-warmup
     * run only. A transient run and the sample path take no warmup.
     */
    const bool fixed_warmup = !sp_on && !transient_run && o.tranfilter == "fixed";
    std::uint64_t warmup_threshold = [&]() -> std::uint64_t {
        const double th = static_cast<double>(max_events) * o.warmupfrac;
        return (th >= 1.0) ? static_cast<std::uint64_t>(th) : 1ULL;
    }();
    // The CLOCK arm of the same rule (2026-11-14), Solver_ssj's warmupDeadlineNanos:
    // with a wall-clock budget (--maxtime / options.timeout, whichever is smaller,
    // as armed above) warmup also ends at the first completion at which the same
    // fraction of THAT budget is spent, so a run its clock cuts short measures the
    // rest of what it simulated instead of keeping statistics from t = 0. Once the
    // deadline passes, the threshold drops to the next completion, which keeps the
    // pre-event arrival snapshot below exact. No budget leaves the event rule alone.
    const double warm_clock_budget = util::timeout_remaining();
    const bool has_warm_deadline = fixed_warmup && o.warmupfrac > 0.0 && std::isfinite(warm_clock_budget);
    const auto warm_deadline = std::chrono::steady_clock::now() +
        std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<double>(
            has_warm_deadline ? o.warmupfrac * std::max(warm_clock_budget, 0.0) : 0.0));
    std::uint64_t fixed_warmup_at = 0;  ///< total_completions at the reset: later ones are measured
    bool fixed_warmup_done = false;
    double fixed_warmup_end = 0.0;
    std::vector<std::vector<double>> arrived_at_warmup = acc.arrived;
    std::vector<std::vector<double>> reply_passed_at_warmup = reply_passed;
    // The same pre-event snapshot for every counter the crossing completion can
    // move DOWNSTREAM of its own station, i.e. after the reference's reset point:
    // the job's own sink departure (system XN and CN) and a drop, balk or block
    // at the next station. The reference resets before routing, so those belong
    // to the measured window; zeroing them here put system XN/CN about 1e-5 off
    // the JAR under `fixed` (closed 2026-11-14).
    std::vector<double> sys_completed_at_warmup = sys_completed, sys_resp_sum_at_warmup = sys_resp_sum,
                        sys_resp_cnt_at_warmup = sys_resp_cnt;
    std::vector<std::vector<double>> dropped_at_warmup = dropped, balked_at_warmup = balked,
                                     blocked_at_warmup = blocked_count;
    auto fixed_warmup_reset = [&]() {
        for (std::size_t a = 0; a < M; ++a) {
            if (S[a].ps) ps_advance(a);
            for (std::size_t r = 0; r < K; ++r) {
                acc.update_qlen(a, r, now);
                acc.update_busy(a, r, now);
                acc.tot_qlen[a][r] = 0.0;
                acc.tot_busy[a][r] = 0.0;
                acc.completed[a][r] = reply_passed[a][r] - reply_passed_at_warmup[a][r];
                acc.resp_sum[a][r] = 0.0;
                acc.resp_cnt[a][r] = 0.0;
                acc.resp_avg[a][r] = 0.0;
                acc.resp_m2[a][r] = 0.0;
                acc.join_dropped[a][r] = 0.0;
                acc.arrived[a][r] -= arrived_at_warmup[a][r];
                dropped[a][r] -= dropped_at_warmup[a][r];
                balked[a][r] -= balked_at_warmup[a][r];
                reneged[a][r] = 0.0;
                blocked_count[a][r] -= blocked_at_warmup[a][r];
                if (want_respt) resp_samples[a][r].clear();
            }
            StationState& sa = S[a];
            if (!sa.tot_orbit.empty()) {
                orbit_tick(a);
                std::fill(sa.tot_orbit.begin(), sa.tot_orbit.end(), 0.0);
            }
            std::fill(sa.retried.begin(), sa.retried.end(), 0.0);
            std::fill(sa.retrial_lost.begin(), sa.retrial_lost.end(), 0.0);
        }
        for (std::size_t r = 0; r < K; ++r) {
            sys_resp_sum[r] -= sys_resp_sum_at_warmup[r];
            sys_resp_cnt[r] -= sys_resp_cnt_at_warmup[r];
            sys_completed[r] -= sys_completed_at_warmup[r];
        }
        for (std::size_t p = 0; p < fj_pairs.size(); ++p)
            for (std::size_t r = 0; r < K; ++r) {
                fj_resp_sum[p][r] = 0.0;
                fj_resp_cnt[p][r] = 0.0;
                fj_release[p][r].clear();
            }
        for (Region& R : regions) {
            R.update(now);
            std::fill(R.tot_jobs.begin(), R.tot_jobs.end(), 0.0);
            std::fill(R.tot_weight.begin(), R.tot_weight.end(), 0.0);
            std::fill(R.tot_mem.begin(), R.tot_mem.end(), 0.0);
            std::fill(R.completed.begin(), R.completed.end(), 0.0);
            std::fill(R.resp_sum.begin(), R.resp_sum.end(), 0.0);
            std::fill(R.resp_cnt.begin(), R.resp_cnt.end(), 0.0);
            std::fill(R.dropped.begin(), R.dropped.end(), 0.0);
        }
        // Cache statistics restart; the contents are state and stay.
        for (auto& kv : caches) {
            CacheState& cs = kv.second;
            std::fill(cs.hits.begin(), cs.hits.end(), 0.0);
            std::fill(cs.misses.begin(), cs.misses.end(), 0.0);
            for (auto& row : cs.hits_per_list) std::fill(row.begin(), row.end(), 0.0);
            for (auto& row : cs.item_level_time) std::fill(row.begin(), row.end(), 0.0);
            cs.occ_last = now;
            std::fill(cs.delayed.begin(), cs.delayed.end(), 0.0);
            cs.delayed_wait = 0.0;
            cs.total_fetch_time = 0.0;
            cs.completed_fetches = 0.0;
        }
        bp.reset();
        // The observation series restarts at the reset, so the intervals read
        // the measured window only.
        obs.time.clear();
        for (std::size_t a = 0; a < M; ++a)
            for (std::size_t r = 0; r < K; ++r) {
                obs.qlen[a][r].clear();
                obs.qt[a][r].clear();
                obs.bt[a][r].clear();
                obs.cmp[a][r].clear();
                obs.drp[a][r].clear();
                obs.arv[a][r].clear();
                obs.last_qt[a][r] = 0.0;
            }
        for (std::size_t r = 0; r < K; ++r) obs.sys[r].clear();
        obs.last_time = now;
        last_mser_events = total_completions;
        fixed_warmup_end = now;
        fixed_warmup_done = true;
        fixed_warmup_at = total_completions;
    };

    // ---- the event loop ----------------------------------------------------
    // The MSER observation and then the convergence check owed to the
    // completion that just ran, in the order `checkEventCountStop` takes them.
    // Returns true when the run has converged.
    auto observe_completion = [&]() -> bool {
        if ((total_completions - last_mser_events) >= mser_interval) {
            for (std::size_t a = 0; a < M; ++a) {
                if (S[a].ps) ps_advance(a);
                for (std::size_t r = 0; r < K; ++r) {
                    acc.update_qlen(a, r, now);
                    acc.update_busy(a, r, now);
                }
            }
            obs.collect(acc, now, arrived_at_event);
            obs.collect_system(sys_completed);
            last_mser_events = total_completions;
        }
        if (cnvg.enabled() && (total_completions - last_cnvg_events) >= cnvg.interval()) {
            for (std::size_t a = 0; a < M; ++a) {
                if (S[a].ps) ps_advance(a);
                for (std::size_t r = 0; r < K; ++r) {
                    acc.update_qlen(a, r, now);
                    acc.update_busy(a, r, now);
                }
            }
            // A class has lost a job unserved since the statistics were last
            // reset: the reference's `lostUnserved` counters, read mid-run.
            for (std::size_t a = 0; a < M; ++a)
                for (std::size_t r = 0; r < K; ++r)
                    cnvg_lost[a][r] = last_lost[a][r] >= fixed_warmup_end;
            cnvg.observe(acc, servers_of, delay_of, cnvg_lost, now);
            last_cnvg_events = total_completions;
            if (cnvg.converged(off_of)) {
                converged = true;
                return true;
            }
        }
        return false;
    };
    while (!evq.empty() && (transient_run || total_completions < max_events)) {
        // THE OBSERVATIONS OF THE COMPLETION THAT JUST RAN, taken before the next
        // event is pulled. They used to sit at the foot of the loop, which every
        // `continue` after `++total_completions` jumped over (immediate feedback,
        // a parked synchronous call, a blocked hop ...), so those completions
        // were never observed and MSER truncated somewhere else. The reference
        // observes inside the completion (`checkEventCountStop`), and no
        // simulated time passes between there and here, so every integral reads
        // the same at either point (closed 2026-11-14).
        if (fixed_warmup && !fixed_warmup_done && total_completions >= warmup_threshold)
            fixed_warmup_reset();
        if (observe_completion()) break;
        // Between two events, so the state the loop leaves is a consistent one.
        if ((++wall_tick & 1023u) == 0 && util::timeout_exceeded()) {
            time_stopped = true;
            break;
        }
        if ((total_completions + 1 - last_mser_events) >= mser_interval) arrived_at_event = acc.arrived;
        if (has_warm_deadline && !fixed_warmup_done && warmup_threshold > total_completions + 1 &&
            std::chrono::steady_clock::now() >= warm_deadline)
            warmup_threshold = total_completions + 1;
        if (fixed_warmup && !fixed_warmup_done && total_completions + 1 >= warmup_threshold) {
            arrived_at_warmup = acc.arrived;
            reply_passed_at_warmup = reply_passed;
            sys_completed_at_warmup = sys_completed;
            sys_resp_sum_at_warmup = sys_resp_sum;
            sys_resp_cnt_at_warmup = sys_resp_cnt;
            dropped_at_warmup = dropped;
            balked_at_warmup = balked;
            blocked_at_warmup = blocked_count;
        }
        // Sample-path export (`spBoundary`): record what the event that just ran
        // changed, and the phase changes due before the next one, while the clock
        // still reads the epoch of the event that just ran.
        if (sp_on && !spt.done) {
            const int spr = spt.boundary(false, now, evq.top().t, sp_snapshot, sp_sampler_phase);
            if (spr == 1) break;
            if (spr == 2) {
                now = spt.stop_time;
                break;
            }
        }
        const Event ev = evq.top();
        if (transient_run && ev.t > horizon) break;
        evq.pop();
        now = ev.t;

        // THE STATE IS WALKED BEFORE THE EVENT IS APPLIED, so the interval just
        // ended is charged to the state that held during it. A steady-state run
        // asked for the histogram takes the same walk and nothing else.
        if (want_hist) hist_accumulate();
        if (transient_run) {
            while (now >= next_tran_sample && next_tran_sample <= horizon) {
                const double save = now;
                now = next_tran_sample;
                for (std::size_t a = 0; a < M; ++a) {
                    if (S[a].ps) ps_advance(a);
                    for (std::size_t r = 0; r < K; ++r) {
                        acc.update_qlen(a, r, now);
                        acc.update_busy(a, r, now);
                    }
                }
                tran_sample();
                next_tran_sample += tran_interval;
                now = save;
            }
        }

        if (ev.kind == EV_BREAKDOWN) {
            // FREEZE AT THE OLD RATE, FLIP, RE-TIME AT THE NEW, in that order,
            // for the same reason sd_advance runs before a population change:
            // the rate in force over the elapsed interval is the one the OLD
            // state implied. The stale departures are neutralised by the tag.
            StationState& s = S[ev.station];
            if (s.ps)
                ps_advance(ev.station);
            else
                sd_advance(ev.station);
            s.up = !s.up;
            if (s.ps)
                ps_reschedule(ev.station);
            else
                sd_reschedule(ev.station);
            // The next transition is drawn from the clock now in force. A job
            // stalled by the outage has no departure event at all; the repair's
            // reschedule is what gives it one back, with its residual intact.
            // `next_at` returns a DURATION, not an instant: it takes `from`
            // only so a time-inhomogeneous family can read its own schedule.
            // Assigning it straight to `nxt.t` puts the next flip in the PAST,
            // which the loop pops immediately and re-arms -- an infinite
            // cascade at one simulated instant.
            Event nxt;
            nxt.t = now + (s.up ? s.failure_time.next_at(g_aux[ev.station], now)
                                : s.repair_time.next_at(g_aux[ev.station], now));
            nxt.kind = EV_BREAKDOWN;
            nxt.station = ev.station;
            push(nxt);
            continue;
        }

        if (ev.kind == EV_FIRING) {
            // A cancelled clock: its mode lost the enabling degree that ran it, or was resampled.
            if (ev.station >= transitions.size()) continue;
            std::vector<std::uint64_t>& live = spn_clocks[ev.station][ev.cls];
            const auto it = std::find(live.begin(), live.end(), ev.tag);
            if (it == live.end()) continue;
            live.erase(it);
            SpnTransition& tr = transitions[ev.station];
            const SpnMode& m = tr.modes[ev.cls];
            if (spn_enabled(m, flat_avail())) {
                spn_apply(m);
                tr.fired[ev.cls] += 1.0;
                ++total_completions;
            }
            spn_settle();
            continue;
        }

        /**
         * A token finished its embedded service: it leaves the place's servers
         * for its depository, where the output arcs can take it.
         *
         * THE MARKING DOES NOT MOVE. The token is still at the place -- it has
         * only changed compartment -- so QN is untouched and only UN and the
         * arcs' view of the place change. The next waiting token is taken into
         * service before the net settles, which is `placeDepartureActions`.
         */
        if (ev.kind == EV_PLACE_SVC) {
            const std::size_t p = ev.station;
            const std::size_t r = ev.cls;
            const std::size_t ist = place_station[p];
            if (ist < M) {
                acc.update_busy(ist, r, now);
                place_insvc[p][r] -= 1.0;
                acc.busy[ist][r] = place_insvc[p][r];
            }
            --place_busy[p];
            avail[p][r] += 1.0;
            place_try_start(p);
            spn_settle();
            continue;
        }

        if (ev.kind == EV_POLL_TIMER) {
            poll_timer_expired(ev.station, ev.tag);
            continue;
        }

        if (ev.kind == EV_SWITCHOVER) {
            StationState& sp = S[ev.station];
            sp.poll_switching = false;
            if (sp.poll_ext) {
                // ev.cls is the POSITION the server reaches
                sp.poll_pos = ev.cls;
                sp.poll_at = sp.poll_ring[ev.cls];
                poll_ext_advance(ev.station, true);
                continue;
            }
            sp.poll_at = ev.cls;
            poll_open_visit(sp);
            bool work = false;
            for (const Job& j : sp.buffer)
                if (j.cls == sp.poll_at) {
                    work = true;
                    break;
                }
            if (work)
                poll_serve(ev.station);
            else
                poll_advance(ev.station);
            continue;
        }

        if (ev.kind == EV_RETRIAL) {
            StationState& sr = S[ev.station];
            const std::size_t c = ev.cls;
            if (ev.tag == 0) sr.const_pending[c] = false;  // the CONSTANT policy's shared clock
            std::deque<Job>& ob = sr.orbit[c];
            std::size_t at = ob.size();
            if (ev.tag == 0) {
                if (!ob.empty()) at = 0;
            } else {
                for (std::size_t j = 0; j < ob.size(); ++j)
                    if (ob[j].id == ev.tag) {
                        at = j;
                        break;
                    }
            }
            if (at == ob.size()) continue;  // the job abandoned the orbit meanwhile
            if (retrial_server_free(ev.station, c)) {
                const Job job = ob[at];
                orbit_leave(ev.station, c, at, false);
                sr.retried[c] += 1.0;
                // It decided to join long ago, so it does not balk; it is already
                // in the station population, so admit does not count it again.
                pending_retry = true;
                pending_orbit_exit = true;
                admit(ev.station, job, M);
            } else {
                ob[at].attempts += 1;
                if (sr.max_attempts[c] > 0 && ob[at].attempts >= sr.max_attempts[c]) {
                    orbit_leave(ev.station, c, at, true);
                    sr.retrial_lost[c] += 1.0;
                    dropped[ev.station][c] += 1.0;
                } else if (sr.retrial_policy[c] == 2) {
                    // the shared clock goes round the orbit, oldest first
                    const Job jb = ob[at];
                    ob.erase(ob.begin() + static_cast<std::ptrdiff_t>(at));
                    ob.push_back(jb);
                } else {
                    arm_retrial(ev.station, c, ob[at].id);
                }
            }
            if (sr.retrial_policy[c] == 2) arm_retrial(ev.station, c, 0);
            continue;
        }

        if (ev.kind == EV_ORBIT_ABANDON) {
            StationState& sr = S[ev.station];
            const std::size_t c = ev.cls;
            std::deque<Job>& ob = sr.orbit[c];
            std::size_t at = ob.size();
            for (std::size_t j = 0; j < ob.size(); ++j)
                if (ob[j].id == ev.tag) {
                    at = j;
                    break;
                }
            if (at == ob.size()) continue;  // it reached a server first
            orbit_leave(ev.station, c, at, true);
            dropped[ev.station][c] += 1.0;
            if (sr.retrial_policy[c] == 2) arm_retrial(ev.station, c, 0);
            continue;
        }

        if (ev.kind == EV_SETUP) {
            // The end of one server's power timer. A tag that no longer matches
            // belongs to a delay-off an arrival cancelled.
            StationState& ss = S[ev.station];
            const std::size_t sl = ev.slot;
            if (sl >= ss.power_tag.size() || ss.power_tag[sl] != ev.tag) continue;
            if (ss.power[sl] == PW_DELAYOFF) {
                // `DelayoffCompletion`: the server shuts down.
                ss.power[sl] = PW_OFF;
                continue;
            }
            if (ss.power[sl] != PW_SETUP) continue;
            // `SetupCompletion`: the server is up and takes the head of the
            // queue; with nobody left (another server took them) it idles
            // ACTIVE, with no delay-off timer until it next serves a job.
            ss.power[sl] = PW_ACTIVE;
            if (buffer_has_for_slot(ev.station, sl)) {
                Job nextjob = buffer_pop_for_slot(ev.station, sl);
                start_service(ev.station, sl, nextjob);
                sd_reschedule(ev.station);
            }
            continue;
        }

        if (ev.kind == EV_QUANTUM) {
            // ROUND ROBIN: the time slice of the job in `slot` has run out
            // (`Solver_ssj.rrQuantumExpiryActions`). A clock whose job has
            // departed, or whose slot has since started another job, finds a
            // different `rr_qtag` and is dropped. Otherwise the job is preempted
            // with its residual work (resume: the phase kept), rejoins the TAIL
            // of the waiting room, and the head enters service with a fresh
            // quantum -- the same job when it was alone. No switch overhead.
            const std::size_t qi = ev.station;
            StationState& sq = S[qi];
            if (!sq.rr || ev.slot >= sq.rr_qtag.size() || sq.rr_qtag[ev.slot] != ev.tag ||
                !sq.server_busy[ev.slot] || sq.server_blocked[ev.slot])
                continue;
            sq.rr_qtag[ev.slot] = 0;
            // Integrate the residuals at the rate in force first, as before any
            // preemption; at a station with no dependence the rate is 1 and
            // `preempt` reads the served time off the start instant.
            sd_advance(qi);
            sq.server[ev.slot].order_time = now;
            preempt(qi, ev.slot);
            serve_next_on_slot(qi, ev.slot);
            continue;
        }

        if (ev.kind == EV_RENEGE) {
            // The job abandons only if it is STILL WAITING. Having entered
            // service, departed, or been dropped all leave the timer with
            // nothing to find, which is the ordinary case and not an error.
            StationState& sr = S[ev.station];
            std::size_t at = sr.buffer.size();
            for (std::size_t j = 0; j < sr.buffer.size(); ++j)
                if (sr.buffer[j].id == ev.tag) {
                    at = j;
                    break;
                }
            if (at == sr.buffer.size()) continue;
            const std::size_t rc = sr.buffer[at].cls;
            sd_advance(ev.station);
            acc.update_qlen(ev.station, rc, now);
            acc.qlen[ev.station][rc] -= 1.0;
            bp.track(ev.station, rc, -1, now);
            if (sr.sched != SchedStrategy::FSP)
                jpq_remove_at(sr.buffer, at, sr.cmp);
            else
                sr.buffer.erase(sr.buffer.begin() + static_cast<std::ptrdiff_t>(at));
            reneged[ev.station][rc] += 1.0;
            last_lost[ev.station][rc] = now;
            sd_reschedule(ev.station);
            continue;
        }

        if (ev.kind == EV_ARRIVAL) {
            // The mark of THIS arrival, read BEFORE the draw below overwrites it with
            // the next one's. Same ordering as `Solver_ssj`'s arrivalPendingMark, and
            // it is not cosmetic: reading it after the draw would label every job with
            // its successor's mark.
            const int mark = arrival[ev.cls].last_mark();
            // ... and the BATCH SIZE of this arrival, for the same reason and from
            // the same two sources: a BMAP or BMMAPt carries its own sizes in the
            // blocks that fired, while `Source.setArrivalBatch` is a separate law
            // drawn on its own stream. They are mutually exclusive, checked above.
            std::size_t batch = 1;
            if (arrival[ev.cls].batched()) {
                const int b = arrival[ev.cls].last_batch();
                if (b > 0) batch = static_cast<std::size_t>(b);
            } else if (has_arr_batch[ev.cls]) {
                const double sampled = arr_batch[ev.cls].next(g_arr_batch[ev.cls]);
                const double rounded = std::floor(sampled + 0.5);
                if (!(rounded >= 1.0) || std::fabs(sampled - rounded) > 1e-9)
                    throw InputError(
                        "SolverLDES (native engine): the arrival batch of class '" +
                        sn.classes[ev.cls].name + "' sampled " + std::to_string(sampled) +
                        ", which is not a positive integer; a batch-size law must be "
                        "supported on {1,2,...}");
                batch = static_cast<std::size_t>(rounded);
            }
            Event nxt;
            const double gap = sp_draw_arr(ev.station, ev.cls, arrival[ev.cls], g_arr[ev.cls], now);
            // A non-cyclic schedule past its horizon yields NO further arrival:
            // the stream has ended, and re-arming it at rate zero would loop.
            if (!(gap > 0.0) && arrival[ev.cls].time_varying()) continue;
            nxt.t = now + gap;
            nxt.kind = EV_ARRIVAL;
            nxt.station = ev.station;
            nxt.cls = ev.cls;
            push(nxt);

            // A marked Source routes on the mark: the event stays on the carrier
            // class, and the job that arrives belongs to the class the mark names.
            std::size_t arv_cls = ev.cls;
            if (mark > 0 && static_cast<std::size_t>(mark) <= mark_class.size())
                arv_cls = mark_class[static_cast<std::size_t>(mark) - 1];

            // ONE EPOCH, `batch` JOBS, ALL OF THE SAME CLASS. The route is redrawn
            // per member, matching the reference's `selectDestination` inside its own
            // release loop: a batch that took one route for all of its members would
            // correlate their destinations, which is a different model wherever the
            // Source feeds more than one station.
            for (std::size_t b = 0; b < batch; ++b) {
                if (sp_on) spt.source_departure(ev.station, arv_cls);
                const RouteEntry e = draw_node_route(sn.station_to_node[ev.station], arv_cls);
                Job job;
                job.cls = e.cls;
                job.t_sys = now;
                job.sys_cls = static_cast<int>(arv_cls);
                deliver(e.node, job, M);
            }
            continue;
        }

        // ---- a service completion ------------------------------------------
        const std::size_t i = ev.station;
        StationState& s = S[i];
        Job job;

        /**
         * A BULK SERVER'S FIRING. One event, min(b, present) completions.
         *
         * TWO PHASES, and the order is load-bearing: every served job is removed
         * and recorded BEFORE any of them is routed, because a job routed back to
         * this same station would otherwise re-arm the clock while the remaining
         * count is still unsettled and the station would fire twice for one batch.
         * The Java engine's `batchServiceDepartureActions` has the same split for
         * the same reason.
         */
        if (s.bmsp) {
            if (s.bmsp_tag != ev.tag) continue;  // a superseded firing
            const std::size_t r = s.bmsp_cls;
            const std::size_t want = s.bmsp_pending;
            std::vector<Job> served;
            for (std::size_t d = 0; d < want && !s.buffer.empty(); ++d)
                served.push_back(buffer_pop(i));
            for (std::size_t d = 0; d < served.size(); ++d) {
                const Job& sj = served[d];
                acc.update_qlen(i, sj.cls, now);
                acc.qlen[i][sj.cls] -= 1.0;
                bp.track(i, sj.cls, -1, now);
                acc.completed[i][sj.cls] += 1.0;
                acc.tally_resp(i, sj.cls, now - sj.t_arr + sj.region_wait);
                if (want_respt) resp_samples[i][sj.cls].push_back(now - sj.t_arr + sj.region_wait);
                ++total_completions;
            }
            // Re-arm while work remains, or idle the single server. The clock is
            // armed from THIS instant, which is what makes the schedule walk of a
            // BMMAPt clock exact: a bulk server runs continuously while non-empty.
            if (!s.buffer.empty()) {
                bmsp_arm(i);
            } else {
                acc.update_busy(i, r, now);
                if (acc.busy[i][r] > 0.0) acc.busy[i][r] -= 1.0;
                s.server_busy[0] = false;
                s.bmsp_tag = 0;
            }
            // Phase B: route the served jobs, now that the station's own state is
            // settled.
            for (std::size_t d = 0; d < served.size(); ++d) {
                const Job& sj = served[d];
                const RouteEntry re2 = draw_node_route(sn.station_to_node[i], sj.cls);
                if (region_of[i] >= 0) {
                    const std::size_t rg = static_cast<std::size_t>(region_of[i]);
                    const bool inside = !re2.sink && re2.station < M &&
                                        region_of[re2.station] == region_of[i];
                    if (!inside) {
                        regions[rg].update(now);
                        regions[rg].leave(sj.cls);
                        regions[rg].completed[sj.cls] += 1.0;
                        release_region(rg);
                    }
                }
                Job moved;
                moved.cls = re2.cls;
                moved.t_sys = sj.t_sys;
                moved.sys_cls = sj.sys_cls;
                moved.parent = sj.parent;
                moved.call = sj.call;
                deliver(re2.node, moved, i);
            }
            if (total_completions >= max_events) break;
            continue;
        }

        if (s.role == Role::Delay) {
            job = ev.job;
            if (track_delay_jobs) {
                // The registry is the Delay's cancellation handle: no entry
                // means a signal already destroyed this job, and a generation
                // that no longer matches means a global dependence has re-timed
                // it. Serving the departure in either case would put a job back
                // into circulation that has already left, or left twice.
                std::size_t at = delay_live[i].size();
                for (std::size_t j = 0; j < delay_live[i].size(); ++j)
                    if (delay_live[i][j].id == job.id) {
                        at = j;
                        break;
                    }
                if (at == delay_live[i].size()) continue;
                if (delay_live[i][at].tag != ev.tag) continue;
                delay_live[i].erase(delay_live[i].begin() + static_cast<std::ptrdiff_t>(at));
            }
        } else if (s.ps) {
            ps_advance(i);
            std::size_t idx = s.ps_jobs.size();
            for (std::size_t j = 0; j < s.ps_jobs.size(); ++j)
                if (s.ps_jobs[j].tag == ev.tag) {
                    idx = j;
                    break;
                }
            // A superseded departure: the job it named has since been
            // rescheduled by a population change. Dropping it here is the
            // engine's substitute for cancelling the event.
            if (idx == s.ps_jobs.size()) continue;
            const PsJob& pj = s.ps_jobs[idx];
            job.cls = pj.cls;
            job.t_arr = pj.t_arr;
            job.region_wait = pj.region_wait;
            job.t_sys = pj.t_sys;
            job.sys_cls = pj.sys_cls;
            job.parent = pj.parent;
            job.ext = pj.ext;
            s.ps_jobs.erase(s.ps_jobs.begin() + static_cast<std::ptrdiff_t>(idx));
        } else if (s.pas) {
            // A stale aggregate clock: the list changed after it was armed, so
            // its total rate no longer describes the station.
            if (s.pas_tag != ev.tag || s.pas_list.empty()) continue;
            job = pas_complete(i);
            acc.update_busy(i, job.cls, now);
            if (acc.busy[i][job.cls] > 0.0) acc.busy[i][job.cls] -= 1.0;
            pas_reschedule(i);
        } else {
            // A preemption leaves its victim's departure in the list with no
            // way to cancel it; the tag mismatch is what neutralises it.
            if (!s.server_busy[ev.slot] || s.server_tag[ev.slot] != ev.tag) continue;
            // Round robin: the service ended first, so its quantum is cancelled.
            if (s.rr) s.rr_qtag[ev.slot] = 0;
            sd_advance(i);
            job = s.server[ev.slot];
            s.server_busy[ev.slot] = false;
            s.server_tag[ev.slot] = 0;
            const double freed = release_slots(i, ev.slot);
            acc.update_busy(i, job.cls, now);
            acc.busy[i][job.cls] -= freed;
        }

        sd_advance(i);
        acc.update_qlen(i, job.cls, now);
        acc.qlen[i][job.cls] -= 1.0;
        bp.track(i, job.cls, -1, now);
        acc.completed[i][job.cls] += 1.0;
        acc.tally_resp(i, job.cls, now - job.t_arr + job.region_wait);
        if (want_respt) resp_samples[i][job.cls].push_back(now - job.t_arr + job.region_wait);
        ++total_completions;
        if (track_jobs && job.ext >= 0)
            job_departure_log.push_back({static_cast<double>(job.ext), static_cast<double>(i),
                                         static_cast<double>(job.cls), now});

        if (s.ps) {
            if (s.lps_limit > 0 && !s.buffer.empty() && s.ps_jobs.size() < s.lps_limit) {
                Job nextjob = buffer_pop(i);
                PsJob pj;
                pj.cls = nextjob.cls;
                pj.priority = nextjob.priority;
                pj.t_arr = nextjob.t_arr;
                pj.region_wait = nextjob.region_wait;
                pj.t_sys = nextjob.t_sys;
                pj.sys_cls = nextjob.sys_cls;
                pj.total = nextjob.preset ? nextjob.elapsed + nextjob.service : nextjob.service;
                pj.remaining = nextjob.service;
                pj.parent = nextjob.parent;
                pj.ext = nextjob.ext;
                pj.id = nextjob.id;
                s.ps_jobs.push_back(pj);
            }
            ps_reschedule(i);
        }

        const RouteEntry re = draw_node_route(sn.station_to_node[i], job.cls);
        const bool to_sink = re.sink;
        const std::size_t dst = re.station, dcls = re.cls;

        /**
         * IMMEDIATE FEEDBACK: the completing job goes straight back into THE
         * SAME SERVER under the destination class, holding the slot instead of
         * re-queueing behind whoever is waiting.
         *
         * That is the whole content of the feature and it is not the same model
         * as a self-loop: a self-loop puts the job at the tail and lets the head
         * of the queue in, while feedback lets one job hold the server for as
         * many services as its routing keeps returning it. It also never leaves
         * the station, so it exits no region, releases no blocked upstream
         * server and is not a system completion.
         */
        const RouteEntry fb = has_immfeed ? resolve_forced_dest(re) : re;
        const std::size_t fcls = fb.cls;
        if (has_immfeed && !fb.sink && fb.station == i && s.role == Role::Queue && !s.ps &&
            !s.pas && ev.slot < s.nservers && fcls < sn.immfeed[i].size() && sn.immfeed[i][fcls]) {
            // The fed-back job never reaches `deliver`, so the Loggers it crossed record it here.
            if (!fb_loggers.empty()) {
                const std::uint64_t walk = log_walk_id++;
                for (std::size_t q = 0; q < fb_loggers.size(); ++q)
                    log_passage(fb_loggers[q].first, fb_loggers[q].second, walk);
            }
            Job fed;
            fed.cls = fcls;
            fed.t_sys = job.t_sys;
            fed.sys_cls = job.sys_cls;
            fed.parent = job.parent;
            fed.t_arr = now;
            fed.priority = classprio[fcls];
            if (draw_at_arrival(i, fcls)) {
                fed.service = sp_draw_svc(i, fcls, s.svc[fcls], g_svc[i][fcls], now);
                fed.remaining = fed.service;
                fed.elapsed = 0.0;
            }
            fed.rank = g_siro.aux.next_double();
            fed.deadline = now + classdeadline[fcls];
            fed.id = ++job_id;
            sd_advance(i);
            acc.update_qlen(i, fcls, now);
            acc.qlen[i][fcls] += 1.0;
            // THE FED-BACK JOB IS AN ARRIVAL. It joins the station under its new
            // class, which is where `station_arrival` counts one, and both the
            // Java engine and SolverSSA report it: leaving it out halved AN on a
            // 50% self-loop (0.8036 -> 0.4006 against a reference 0.8001) and
            // turned AN < TN, which no station can do.
            acc.arrived[i][fcls] += 1.0;
            bp.track(i, fcls, +1, now);
            start_service(i, ev.slot, fed);
            sd_reschedule(i);
            if (total_completions >= max_events) break;
            continue;
        }

        /**
         * A SYNCHRONOUS CALL PARKS THE SERVER. The completing job leaves for the
         * callee and its slot stays held until the matching reply comes back:
         * no waiter is promoted into it, and the time it spends held counts as
         * BUSY, because the server is unavailable and reporting it idle would
         * credit the station with capacity it does not have. That is the same
         * rule the BAS branch below applies for the same reason.
         *
         * A hop that ALREADY switched into the reply class is not a call: it is
         * the answer, and parking on it would wait for a reply to a reply.
         * That switch may not show on `dcls` yet -- see `resolve_final_cls` --
         * when the routing matrix moves this edge through a synthesized
         * ClassSwitch node, so the check resolves through it rather than
         * reading `dcls` directly.
         */
        if (has_sync_call && sync_reply[job.cls] < K &&
            !is_reply_signal[resolve_final_cls(re.node, dcls)] &&
            s.role == Role::Queue && !s.ps && !s.pas && ev.slot < s.nservers) {
            const std::uint64_t call = ++next_call;
            PendingCall pc;
            pc.station = i;
            pc.slot = ev.slot;
            pc.cls = job.cls;
            pc.since = now;
            pending_reply[call] = pc;
            s.server_held[ev.slot] = true;
            s.held_cls[ev.slot] = job.cls;
            acc.update_busy(i, job.cls, now);
            acc.busy[i][job.cls] += 1.0;
            // The parked caller is still a job AT THIS STATION for QLen (the reference's
            // currentBlockedServers), but not in `qlen`, which the admission and rate logic reads.
            acc.update_qlen(i, job.cls, now);
            acc.held[i][job.cls] += 1.0;
            Job moved;
            moved.cls = re.cls;
            moved.t_sys = job.t_sys;
            moved.sys_cls = job.sys_cls;
            moved.parent = job.parent;
            moved.call = call;
            deliver(re.node, moved, i);
            if (total_completions >= max_events) break;
            continue;
        }

        // BLOCKING IS DECIDED BEFORE THE SLOT IS REUSED. If the destination is
        // full and declares BAS or BBS, this server keeps the completed job and
        // stops serving (under RSRD it serves the same job again, below); taking
        // the next waiting job first would let the station run at full rate while
        // its output is stopped, which is precisely the behaviour blocking removes.
        if (!to_sink && dst < M && s.role == Role::Queue && !s.ps && ev.slot < s.nservers &&
            !dest_has_room(dst, dcls)) {
            const lang::DropStrategy rule = dest_policy(dst, dcls);
            if (rule == lang::DropStrategy::BAS || rule == lang::DropStrategy::BBS) {
                Job held = job;
                held.cls = dcls;
                s.server_blocked[ev.slot] = true;
                s.blocked_job[ev.slot] = held;
                s.blocked_dest[ev.slot] = dst;
                s.blocked_dest_cls[ev.slot] = dcls;
                // Charged to the DESTINATION it is queueing for, not to the
                // station whose server it occupies.
                // The blocked job IS part of the destination's queue length --
                // the reference's effectiveQueueLength adds basBlockedAtDest and
                // bbsBlockedAtDest to it -- so it is carried in `qlen` and the
                // counter beside it is bookkeeping, not a second population.
                acc.update_qlen(dst, dcls, now);
                acc.qlen[dst][dcls] += 1.0;
                S[dst].blocked_at[dcls] += 1.0;
                // The upstream server is BLOCKED, not idle. Utilization counts
                // blocking time as busy time (the reference divides
                // busy + blocking by the horizon), because the server is
                // unavailable either way and reporting it idle would credit the
                // station with capacity it does not have.
                acc.update_busy(i, job.cls, now);
                acc.busy[i][job.cls] += 1.0;
                blocked_count[i][job.cls] += 1.0;
                continue;
            }
            /**
             * RSRD, REPETITIVE SERVICE WITH A RANDOM DESTINATION. The job the full
             * destination refuses is not released: it is served AGAIN on the slot it
             * just completed on, and the completion of that fresh service draws its
             * destination anew from the routing probabilities. That is MATLAB's State
             * semantics (`arrivalIsLost` is false under RSRD, so the edge towards the
             * full station is disabled while every other edge out of this station stays
             * live, which for an exponential server is exactly a re-service followed by
             * a fresh routing draw) and the Java engine's re-service branch in
             * `departureActions`, transcribed here draw for draw: one service draw on
             * this station's (class) stream and one SIRO key, nothing else.
             *
             * The completion recorded above is UNDONE, because the job never left: it
             * is no throughput, no departure-log row and no per-visit sample, and the
             * queue length is restored. The Welford tally cannot take the attempt back,
             * so the station's RN is read by Little's law (`last_lost`, the switch the
             * reneging path already uses), as the Java engine does through
             * `lostUnserved`; otherwise RN would average partial visits with whole ones
             * and read short. The arrival instant is kept, so the visit that finally
             * leaves spans every re-service.
             *
             * Only a non-preemptive slot server re-serves, which is the station set the
             * Java engine routes through `departureActions`; a sharing, PAS, polling,
             * round-robin or preemptive station completes through its own path there,
             * where the Java engine does not block under BAS or BBS either.
             */
            if (rule == lang::DropStrategy::RSRD && !s.pas && !s.polling && !s.preemptive &&
                !s.rr) {
                acc.completed[i][job.cls] -= 1.0;
                if (want_respt && !resp_samples[i][job.cls].empty())
                    resp_samples[i][job.cls].pop_back();
                if (track_jobs && job.ext >= 0 && !job_departure_log.empty())
                    job_departure_log.pop_back();
                last_lost[i][job.cls] = now;
                rsrd_reserved[i] = true;
                Job rs = job;
                rs.preset = false;
                rs.elapsed = 0.0;
                if (draw_at_arrival(i, rs.cls)) {
                    rs.service = sp_draw_svc(i, rs.cls, s.svc[rs.cls], g_svc[i][rs.cls], now);
                    rs.remaining = rs.service;
                }
                rs.rank = g_siro.aux.next_double();
                sd_advance(i);
                acc.update_qlen(i, rs.cls, now);
                acc.qlen[i][rs.cls] += 1.0;
                bp.track(i, rs.cls, +1, now);
                start_service(i, ev.slot, rs);
                sd_reschedule(i);
                if (total_completions >= max_events) break;
                continue;
            }
        }

        // ONLY NOW may the freed slot take the next waiting job: a slot that
        // blocked above must not also start serving, or the station holds two
        // jobs in one server and the blocked one is duplicated on release.
        if (s.polling) {
            // The controller decides what happens next, not the buffer order:
            // it may keep serving this buffer, or walk on under its budget.
            poll_serve(i);
        } else if (s.role == Role::Queue && !s.ps && !s.pas && !s.server_blocked.empty() &&
                   ev.slot < s.nservers && !s.server_blocked[ev.slot] &&
                   !s.server_held[ev.slot]) {
            serve_next_on_slot(i, ev.slot);
            sd_reschedule(i);
        }
        // THE FORK IDENTITY IS HANDED OVER, NOT COPIED. A continuation that
        // stands in for the trigger at a Join must take its sibling slot; if
        // the trigger kept it too, one fork would present two siblings and the
        // Join would release early and discard the second.
        std::uint64_t spawn_parent = 0;
        if (has_spawn && spawn_of[job.cls] < K && spawn_joins_at[spawn_of[job.cls]]) {
            spawn_parent = job.parent;
            job.parent = 0;
        }
        // THE REGION IS LEFT FIRST, AS IN THE JAVA ENGINE: the completing job gives up its slot, the phase-2
        // continuation (if any) is admitted into it, and only then is the job routed. A hop to another member of the
        // same region under the SAME class completes nothing and releases no waiter: admit re-gates it into the
        // slot it just freed. Any other hop completes, and the waiters parked on the region are released.
        const int dep_rg = region_of[i];
        if (dep_rg >= 0) {
            regions[static_cast<std::size_t>(dep_rg)].update(now);
            regions[static_cast<std::size_t>(dep_rg)].leave(job.cls);
        }
        // THE PHASE-2 CONTINUATION IS INJECTED HERE, after the completing job's release of its region slot and
        // before the job is routed or anything parked on the region is released: the continuation takes over the
        // slot the trigger just freed, ahead of the blocked queue, which is the order `maybeSpawnOnCompletion` is
        // called in.
        if (has_spawn && spawn_of[job.cls] < K) {
            const std::size_t scls = spawn_of[job.cls];
            Job spawned;
            spawned.cls = scls;
            spawned.t_sys = now;
            spawned.sys_cls = static_cast<int>(scls);
            // A continuation aimed at a Join stands in for the trigger at the
            // fork it belongs to (phase 2 at an AND-join branch tail), so it
            // inherits the fork identity rather than arriving as an orphan the
            // Join would discard.
            spawned.parent = spawn_parent;
            admit(i, spawned, M);
        }
        {
            Job moved;
            moved.cls = re.cls;
            moved.t_sys = job.t_sys;
            moved.sys_cls = job.sys_cls;
            moved.parent = job.parent;
            // The identity travels WITH the job, through the callee and back on
            // the reply: a call answered two stations downstream is still this
            // caller's call, and dropping the tag here would strand its server.
            moved.call = job.call;
            hop_old_cls = job.cls;
            hop_internal = false;
            deliver(re.node, moved, i);
            hop_old_cls = K;
        }
        // The verdict on the hop is admit's, which sees the station it really reaches: `re.station` is M when the
        // edge runs through a ClassSwitch node. A Fork, Join, Sink or signal destination has no region: a crossing.
        if (dep_rg >= 0) {
            const bool stays_inside = hop_internal;
            hop_internal = false;
            if (!stays_inside) {
                regions[static_cast<std::size_t>(dep_rg)].completed[job.cls] += 1.0;
                release_region(static_cast<std::size_t>(dep_rg));
            }
        }
        // THE FREED SERVER FOUND NOBODY WAITING: it enters its delay-off under
        // the DEPARTING class's law, as `departureActions` does when
        // `waitQueues` is empty. Decided after the job was routed, so a job
        // routed straight back here finds the server ACTIVE and idle, which is
        // where the reference's ordering (route, then free) leaves it too.
        if (s.has_setup && ev.slot < s.nservers && s.buffer.empty() &&
            s.power[ev.slot] == PW_ACTIVE && !s.server_busy[ev.slot] &&
            !s.server_blocked[ev.slot] && !s.server_held[ev.slot])
            power_down(i, ev.slot, job.cls);
        release_blocked(i);

        if (total_completions >= max_events) break;
    }
    // THE COMPLETION THAT REACHED max_events IS OBSERVED TOO. The reference
    // takes the observation inside that completion before its stop test, so its
    // series holds max_events/interval entries; this loop leaves before the
    // observation at its head, and before 2026-11-14 every series was one entry
    // short, which showed as QNSamples/TNSamples one below the reference's.
    if (!transient_run && !converged && !time_stopped && total_completions >= max_events)
        (void)observe_completion();

    // A fixed-warmup run its wall-clock budget stopped before any completion was
    // measured past the reset has nothing to report: its statistics are still the
    // warmup's or all zero, and both read as an answer. Solver_ssj.assertMeasuredSpan
    // raises the same error (the layered engines' rule, _kb/17).
    if (time_stopped && fixed_warmup &&
        (!fixed_warmup_done || total_completions <= fixed_warmup_at || !(now - fixed_warmup_end > 0.0)))
        throw NumericError(ErrorKind{"Timeout"},
            "SolverLDES: the wall-clock budget ran out after " + std::to_string(total_completions) +
            " completions, before any were measured past the fixed warmup; no valid partial result "
            "exists. Raise the budget (--maxtime / options.timeout).");

    // The run ran dry (or stopped) before the recorder filled: one last boundary,
    // which on an empty event list also plays out the phases still scripted.
    if (sp_on && !spt.done) {
        const int spr = spt.boundary(!evq.empty(), now, std::numeric_limits<double>::infinity(), sp_snapshot,
                                     sp_sampler_phase);
        if (spr == 2) now = spt.stop_time;
    }
    // A TRANSIENT RUN IS READ TO ITS HORIZON (2026-12-14). The loop samples the grid only as events pass it,
    // so the points between the last event before the horizon and the horizon itself were never taken: the
    // series ended at a path-dependent instant, and paths could not be averaged row by row. The remaining
    // points are read here with the state frozen since that event; half a bucket of slack absorbs the
    // drift of the summed grid, and the clock is left at the last point read (the horizon).
    if (transient_run && tran_interval > 0.0 && !time_stopped) {
        while (next_tran_sample <= horizon + 0.5 * tran_interval) {
            now = std::max(now, std::min(next_tran_sample, horizon));
            for (std::size_t a = 0; a < M; ++a) {
                if (S[a].ps) ps_advance(a);
                for (std::size_t r = 0; r < K; ++r) {
                    acc.update_qlen(a, r, now);
                    acc.update_busy(a, r, now);
                }
            }
            tran_sample();
            next_tran_sample += tran_interval;
        }
    }
    // Close every open integral at the final instant.
    for (std::size_t i = 0; i < M; ++i) {
        if (S[i].ps) ps_advance(i);
        for (std::size_t r = 0; r < K; ++r) {
            acc.update_qlen(i, r, now);
            acc.update_busy(i, r, now);
        }
    }

    bp.commit();
    // A fixed warmup has already restarted every statistic at its end, so the
    // window runs from there with nothing left to difference.
    Truncation tr = obs.truncate();
    if (fixed_warmup_done) {
        tr = Truncation();
        tr.warmup_end = fixed_warmup_end;
    }
    const double sim_time = now - tr.warmup_end;
    const double elapsed = tr.applied ? (now - obs.time[tr.index]) : sim_time;
    // Classes that lost jobs unserved INSIDE the measured window (post-truncation), as the JAR counts them post-warmup.
    const double t_meas = tr.applied ? obs.time[tr.index] : tr.warmup_end;
    std::vector<std::vector<bool>> lost_unserved(M, std::vector<bool>(K, false));
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t r = 0; r < K; ++r) lost_unserved[i][r] = last_lost[i][r] >= t_meas;

    // ---- result -------------------------------------------------------------
    LdesResult res;
    res.nstations = M;
    res.nclasses = K;
    res.nchains = sn.nchains;
    for (std::size_t i = 0; i < M; ++i) res.station_names.push_back(sn.stations[i].name);
    for (std::size_t r = 0; r < K; ++r) res.class_names.push_back(sn.classes[r].name);
    res.QN = Matrix<double>(M, K, 0.0);
    res.UN = Matrix<double>(M, K, 0.0);
    res.RN = Matrix<double>(M, K, 0.0);
    res.TN = Matrix<double>(M, K, 0.0);
    res.CN = Matrix<double>(1, K, 0.0);
    res.XN = Matrix<double>(1, K, 0.0);
    res.AN = Matrix<double>(M, K, 0.0);
    res.WN = Matrix<double>(M, K, 0.0);
    // U per unit of T under the utilization law each row of UN is read against (S/c, S/peak, S/gd_peak at a delay),
    // which carries TNCI into UNCI as MATLAB's U = T*S/c does; 0 where no law applies.
    Matrix<double> u_law(M, K, 0.0);

    for (std::size_t i = 0; i < M; ++i) {
        for (std::size_t r = 0; r < K; ++r) {
            if (S[i].role == Role::Source) {
                res.TN(i, r) = lambda[r];
                continue;
            }
            if (S[i].off[r]) continue;
            if (elapsed > 0.0) {
                const double q0 = tr.applied ? obs.qt[i][r][tr.index] : 0.0;
                const double b0 = tr.applied ? obs.bt[i][r][tr.index] : 0.0;
                const double c0 = tr.applied ? obs.cmp[i][r][tr.index] : 0.0;
                res.QN(i, r) = (acc.tot_qlen[i][r] - q0) / elapsed;
                res.TN(i, r) = (acc.completed[i][r] - c0) / elapsed;
                if (S[i].role == Role::Delay) {
                    // An infinite server has no capacity to be busy against: the
                    // reference reports the traffic intensity T/mu, which is what
                    // SolverNC and SolverMVA return for a Delay. A GLOBAL
                    // DEPENDENCE RE-TIMES THE THINK TIME TOO, so its declared
                    // peak normalizes this row as well -- `solver_ctmc_analyzer`
                    // runs the T/(mu*peak) division over EVERY station once a
                    // handle is present, and there is no other peak a delay can
                    // carry.
                    res.UN(i, r) = res.TN(i, r) * S[i].class_mean[r] / S[i].gd_peak[r];
                    u_law(i, r) = S[i].class_mean[r] / S[i].gd_peak[r];
                } else if (sn.stations[i].nodetype == NodeType::Place && !sn.is_queueing_place(i)) {
                    // An ordinary Place is an INF station: U == Q, as SolverCTMC, SolverSSA and SolverNC report.
                    res.UN(i, r) = res.QN(i, r);
                    if (res.TN(i, r) > 0.0) u_law(i, r) = res.QN(i, r) / res.TN(i, r);
                } else if (S[i].has_cd || has_gd ||
                           std::any_of(S[i].lld.begin(), S[i].lld.end(),
                                       [](double a) { return a != 1.0 && a > 0.0; })) {
                    // A CLASS-, JOINT- OR GLOBALLY DEPENDENT STATION IS READ
                    // THROUGH THE LAW, not the busy integral, which is what the
                    // Java engine does (`getUtilization` returns
                    // T/(mu*peakScaling) here). beta_r(n) and phi(n) scale the
                    // RATE, so a busy server delivers beta*phi times the work;
                    // the head-count integral would report the fraction of TIME
                    // occupied and divide it by a peak that counts work, mixing
                    // the two conventions in one number. A LOAD-DEPENDENT
                    // station is read the same way (closed 2026-11-14): the
                    // reference's `getUtilization` takes T/(mu*peak) whenever
                    // `isLoadDependent` holds (some alpha(n) != 1). Under
                    // residual rescaling no draw is discarded, so the
                    // alpha-weighted busy integral and T*E[S]/peak agree in
                    // expectation; the law is kept because it is the JAR's
                    // reading and so matches it on one seed.
                    //
                    // THE PEAKS MULTIPLY, and the server count drops out as soon
                    // as any of them is declared: that is `getPeakScaling` and
                    // `solver_ssa_analyzer_serial`, which take the product of
                    // whichever peaks the model declares. With only a global
                    // dependence the peak is phi's alone; with a class or load
                    // dependence beside it, `util_peak` already holds that
                    // factor.
                    const double base =
                        (S[i].has_cd && r < S[i].cd_peak_class.size()) ? S[i].cd_peak_class[r]
                        : (S[i].has_cd || !S[i].lld.empty()) ? S[i].util_peak : 1.0;
                    const double peak = base * S[i].gd_peak[r];
                    res.UN(i, r) =
                        (peak > 0.0) ? res.TN(i, r) * S[i].class_mean[r] / peak : 0.0;
                    if (peak > 0.0) u_law(i, r) = S[i].class_mean[r] / peak;
                } else if (rsrd_reserved[i]) {
                    // A RE-SERVING (RSRD) STATION IS READ THROUGH THE LAW T*E[S]/c,
                    // as SolverCTMC reads it (closed tandem Q1 0.7852463, open
                    // 0.5): the time its server spends re-serving a refused job
                    // delivers no throughput, so the busy integral (the hand
                    // chain's P(busy), 0.845739 and 0.592632 there) would charge
                    // the station for work the destination turned away.
                    res.UN(i, r) = (S[i].util_peak > 0.0)
                                       ? res.TN(i, r) * S[i].class_mean[r] / S[i].util_peak
                                       : 0.0;
                    if (S[i].util_peak > 0.0) u_law(i, r) = S[i].class_mean[r] / S[i].util_peak;
                } else {
                    res.UN(i, r) = (acc.tot_busy[i][r] - b0) / (elapsed * S[i].util_peak);
                    if (S[i].util_peak > 0.0) u_law(i, r) = S[i].class_mean[r] / S[i].util_peak;
                }
            }
            if (lost_unserved[i][r]) {
                // JOBS LEFT UNSERVED (reneging, G-network removal): the sojourn tally sees only the survivors, a biased
                // subset (G-queue lambda+ 0.5, lambda- 0.2, mu 1: ~1.476 against QN/TN = 1.7143), so RN is read by
                // Little's law on the completion throughput, the CTMC/SSA/MATLAB convention, as the JAR does (F87).
                res.RN(i, r) = (res.TN(i, r) > 0.0) ? res.QN(i, r) / res.TN(i, r) : 0.0;
            } else if (acc.resp_cnt[i][r] > 0.0) {
                // The Welford running mean, `Tally.average()`'s `curAverage`, not sum/count.
                res.RN(i, r) = acc.resp_avg[i][r];
            } else if (sn.stations[i].nodetype == NodeType::Place && res.TN(i, r) > 0.0) {
                // A PLACE MEASURES NO PER-TOKEN SOJOURN, so its response time is
                // read off Little's law, E[N]/X, which is what the reference
                // engine reports for a place and what JMT calls a place's
                // residence time. There is no per-token stamp to average: a
                // token is not a job passing through a service station, and at a
                // queueing place it may sit in the depository for as long as the
                // output transitions leave it there.
                res.RN(i, r) = res.QN(i, r) / res.TN(i, r);
            }
            // AN is the OFFERED rate, as `getArrivalRate` measures it: the
            // arrivals since the truncation point over the same window as TN; WN is the residence time, which for
            // this engine's single-visit accounting is the response time. Both
            // are part of the result contract every client reads, and leaving
            // them at zero reads as "no arrivals" rather than "not measured".
            const double a0 = tr.applied ? obs.arv[i][r][tr.index] : 0.0;
            if (elapsed > 0.0) res.AN(i, r) = (acc.arrived[i][r] - a0) / elapsed;
            res.WN(i, r) = res.RN(i, r);
        }
    }
    // Sample counts, on the reference's serviceStations (Queue and Delay rows
    // only) and by its getLDESResultTail rule: QN counts the observations past
    // the truncation index, TN and UN the rates differenced from them (one
    // fewer, none below two), RN the response-time observations. Before
    // 2026-11-14 the four matrices were never filled and the JSON reported zero
    // samples for every station.
    res.QNSamples = Matrix<double>(M, K, 0.0);
    res.UNSamples = Matrix<double>(M, K, 0.0);
    res.RNSamples = Matrix<double>(M, K, 0.0);
    res.TNSamples = Matrix<double>(M, K, 0.0);
    {
        const std::size_t tidx = tr.applied ? tr.index : 0;
        for (std::size_t i = 0; i < M; ++i) {
            const NodeType nt = sn.stations[i].nodetype;
            if (nt != NodeType::Queue && nt != NodeType::Delay) continue;
            for (std::size_t r = 0; r < K; ++r) {
                const std::size_t nq = obs.qlen[i][r].size();
                res.QNSamples(i, r) = static_cast<double>(nq > tidx ? nq - tidx : 0);
                const std::size_t nc = obs.cmp[i][r].size();
                const std::size_t post = nc > tidx ? nc - tidx : 0;
                const double rates = static_cast<double>(post >= 2 ? post - 1 : 0);
                res.TNSamples(i, r) = rates;
                res.UNSamples(i, r) = rates;
                res.RNSamples(i, r) = acc.resp_cnt[i][r];
            }
        }
    }
    // Sibling drops at a Join, on the Join rows only. Emitted whenever the model
    // HAS a fork-join, drops or none: a MEASURED zero is what a standard join
    // loses, and it is a better answer than the client's derived AN - K*TN,
    // which carries the finite-sample gap between the two rates. An absent
    // matrix means "this engine does not count", not "nothing was lost".
    if (!sn.fj.empty()) {
        res.DropRateJoin = Matrix<double>(M, K, 0.0);
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r) {
                const double d0 = tr.applied ? obs.drp[i][r][tr.index] : 0.0;
                if (elapsed > 0.0)
                    res.DropRateJoin(i, r) = (acc.join_dropped[i][r] - d0) / elapsed;
            }
    }
    // The "forkJoin" block: FJRespT is the full sojourn tally (as RN), FJTput the releases after the truncation
    // point over the same window as TN, and FJQLen = FJTput * FJRespT by Little's law.
    if (!fj_pairs.empty()) {
        const std::size_t P = fj_pairs.size();
        res.FJQLen = Matrix<double>(P, K, 0.0);
        res.FJRespT = Matrix<double>(P, K, 0.0);
        res.FJTput = Matrix<double>(P, K, 0.0);
        const double t_trunc = tr.applied ? obs.time[tr.index] : -1.0;
        for (std::size_t p = 0; p < P; ++p) {
            res.fj_forks.push_back(sn.nodes[fj_pairs[p].first - 1].name);
            res.fj_joins.push_back(sn.nodes[fj_pairs[p].second - 1].name);
            for (std::size_t r = 0; r < K; ++r) {
                if (fj_resp_cnt[p][r] > 0.0) res.FJRespT(p, r) = fj_resp_sum[p][r] / fj_resp_cnt[p][r];
                double nrel = 0.0;
                for (double tr_k : fj_release[p][r])
                    if (tr_k > t_trunc) nrel += 1.0;
                if (elapsed > 0.0) res.FJTput(p, r) = nrel / elapsed;
                res.FJQLen(p, r) = res.FJTput(p, r) * res.FJRespT(p, r);
            }
        }
    }
    for (std::size_t r = 0; r < K; ++r) {
        // AN OPEN CLASS THE SOURCE NEVER EMITS HAS NO SYSTEM METRICS: a class
        // reached only by class switching (a REPLY, a post-switch class) leaves
        // XN and CN at 0. MATLAB defines a class's XN as its rate through its
        // reference station, which for an open class is the Source, and the JAR
        // fills XN/CN only when that class's Source rate is positive. Completions
        // are credited to the ENTRY class (Job::sys_cls), so such a class gathers
        // none anyway; the guard also covers an init_jobs job seeded in it. The
        // engine used to credit the class a job LEAVES in. The threshold is
        // GlobalConstants::Zero, not 0: an Exp(0) Source stream is stored as
        // Exp.fitRate(0), i.e. at the rate Zero itself, which is the sentinel for
        // "no stream" (the JAR reads the raw sn.rates and sees 0 there).
        if (sn.classes[r].type == lang::JobClassType::OPEN &&
            !(lambda[r] > lang::GlobalConstants::Zero))
            continue;
        // The crossing count is differenced against the truncation point, so
        // numerator and denominator span the same MSER window, as Java's
        // mserWindowRate does for the same series (closed 2026-11-14: the count
        // used to run from time zero over a window that ran from the cut).
        if (tr.applied && tr.index < obs.sys[r].size()) {
            if (elapsed > 0.0) res.XN(0, r) = (sys_completed[r] - obs.sys[r][tr.index]) / elapsed;
        } else if (sim_time > 0.0) {
            res.XN(0, r) = sys_completed[r] / sim_time;
        }
        if (sys_resp_cnt[r] > 0.0) res.CN(0, r) = sys_resp_sum[r] / sys_resp_cnt[r];
        // A CLOSED class's system throughput is the TN row of its reference
        // station, so it is measured over the same MSER window as every other
        // rate. The crossing count above runs from time zero while sim_time runs
        // from the truncation point, which put closed2's XN 0.6% above the
        // reference station's own TN (closed 2026-11-14). The reference engine
        // reads the FIRST service station with a positive TN instead, which is
        // the same number whenever the reference station comes first (and not
        // otherwise, which is a defect on the JAR side).
        {
            const std::size_t rsq = sn.classes[r].refstat;
            if (std::isfinite(sn.classes[r].population) && rsq != 0 && rsq <= M &&
                (sn.stations[rsq - 1].nodetype == NodeType::Queue ||
                 sn.stations[rsq - 1].nodetype == NodeType::Delay) &&
                res.TN(rsq - 1, r) > 0.0)
                res.XN(0, r) = res.TN(rsq - 1, r);
        }
        // A PETRI NET COMPLETES NOTHING AT A SINK AND CROSSES NO REFERENCE
        // STATION, because its tokens move by the firing rules and never pass
        // through `deliver`, so `sys_completed` stays at zero and the system
        // throughput of a closed net would be reported as none at all. It is the
        // token rate out of the class's reference PLACE, which is that row of TN
        // and is what the reference engine reports. CN is left alone: a token
        // carries no arrival stamp -- the marking is a count, not a queue of
        // identified jobs -- so there is no cycle time to average, and the
        // reference reports none either.
        const std::size_t rs = sn.classes[r].refstat;
        if (res.XN(0, r) == 0.0 && rs != 0 && rs <= M &&
            sn.stations[rs - 1].nodetype == NodeType::Place)
            res.XN(0, r) = res.TN(rs - 1, r);
    }

    // ---- busy periods --------------------------------------------------------
    for (std::size_t ti = 0; ti < bp.targets().size(); ++ti) {
        LdesResult::BusyPeriodTarget out;
        out.name = bp.targets()[ti].name;
        out.stations = bp.targets()[ti].stations;
        out.job_class = bp.targets()[ti].job_class;
        for (std::size_t oi = 0; oi < static_cast<std::size_t>(bp.orders()); ++oi) {
            out.mean.push_back(bp.mean(ti, oi));
            out.count.push_back(bp.count(ti, oi));
        }
        res.busy_periods.push_back(out);
    }

    // ---- transient trajectory and histogram -----------------------------------
    if (transient_run) {
        now = std::min(now, horizon);
        hist_accumulate();
        res.t = tran_times;
        res.QNt.assign(M, std::vector<Matrix<double>>(K));
        res.UNt.assign(M, std::vector<Matrix<double>>(K));
        res.TNt.assign(M, std::vector<Matrix<double>>(K));
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r) {
                const std::size_t n = tran_times.size();
                // Columns are [value, time], which is the layout the reference
                // emits and the clients read.
                Matrix<double> q(n, 2, 0.0), u(n, 2, 0.0), t(n, 2, 0.0);
                for (std::size_t k = 0; k < n; ++k) {
                    q(k, 0) = tran_q[i][r][k];
                    q(k, 1) = tran_times[k];
                    u(k, 0) = tran_u[i][r][k];
                    u(k, 1) = tran_times[k];
                    t(k, 0) = tran_t[i][r][k];
                    t(k, 1) = tran_times[k];
                }
                res.QNt[i][r] = q;
                res.UNt[i][r] = u;
                res.TNt[i][r] = t;
            }
    }

    if (want_respt) {
        res.respTimeSamples.assign(M, std::vector<std::vector<double>>(K));
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r) res.respTimeSamples[i][r] = resp_samples[i][r];
    }

    // ---- the joint-state histogram and the state path -------------------------
    // OUTSIDE the transient branch: a steady-state run that asked for either
    // fills it too, which is what `--export-histogram` and `--trajectory` mean.
    // The last interval is closed here, or the state the run ended in would
    // carry no residence time at all.
    if (want_hist && !transient_run) hist_accumulate();
    if (!histogram.empty()) {
        res.histogram_space = Matrix<double>(histogram.size(), M * K, 0.0);
        res.histogram_time = Matrix<double>(histogram.size(), 1, 0.0);
        std::size_t row = 0;
        for (const auto& kv : histogram) {
            for (std::size_t c = 0; c < kv.first.size(); ++c)
                res.histogram_space(row, c) = kv.first[c];
            res.histogram_time(row, 0) = kv.second;
            ++row;
        }
    }
    if (!trajectory.empty()) {
        res.traj_space = Matrix<double>(trajectory.size(), M * K, 0.0);
        res.traj_time = Matrix<double>(trajectory.size(), 1, 0.0);
        for (std::size_t k = 0; k < trajectory.size(); ++k) {
            for (std::size_t c = 0; c < trajectory[k].second.size(); ++c)
                res.traj_space(k, c) = trajectory[k].second[c];
            res.traj_time(k, 0) = trajectory[k].first;
        }
    }

    // ---- cache metrics --------------------------------------------------------
    for (auto& kv : caches) {
        CacheState& cs = kv.second;
        LdesCacheMetrics cm;
        cm.hit = Matrix<double>(1, K, 0.0);
        cm.miss = Matrix<double>(1, K, 0.0);
        // A DELAYED HIT IS ITS OWN OUTCOME, so it enters the denominator beside
        // the other two: with a retrieval system the three fractions partition
        // the reads, and dividing by hits + misses alone would report fractions
        // that sum above one.
        if (cs.has_retrieval) cm.delayed = Matrix<double>(1, K, 0.0);
        for (std::size_t r = 0; r < K; ++r) {
            const double dl = cs.has_retrieval ? cs.delayed[r] : 0.0;
            const double tot = cs.hits[r] + cs.misses[r] + dl;
            if (tot > 0.0) {
                cm.hit(0, r) = cs.hits[r] / tot;
                cm.miss(0, r) = cs.misses[r] / tot;
                if (cs.has_retrieval) cm.delayed(0, r) = dl / tot;
            }
        }
        // The measured retrieval latency: the total time requests WAITED on the
        // retrieval system, summed over BOTH populations that wait -- the one
        // that triggered the fetch and every request parked behind it -- and
        // averaged over ALL read requests, a hit waiting zero. A parked request
        // waits the RESIDUAL of the fetch period, not the whole of it, so
        // summing the fetch sojourns alone would read high where the fetch
        // period is not memoryless (6.5% on `retrieval_chain`, hypoexponential).
        //
        // ALL READS IS WHAT MAKES THE PAIR (ArvR, ResidT) MEAN ANYTHING.
        // `getAvgCacheTable` reports ArvR = lambda (hits + delayed + misses),
        // the read rate AT THE CACHE, so the residence time beside it must be
        // Little-consistent with that rate: E[N] = sum_i (phi_i + d_i) =
        // lambda * Z. That is the paper's eq. (latency tot), what the analytic
        // reference computes -- `retrieval_fpi_latency`'s
        // Z = sum(phi + d) / sum(lambda) -- and what `Solver_ssj.exportCacheResults`
        // measures. Reported only where measured.
        double reads = 0.0;
        if (cs.has_retrieval)
            for (std::size_t r = 0; r < K; ++r) reads += cs.hits[r] + cs.misses[r] + cs.delayed[r];
        if (reads > 0.0) {
            cm.latency = Matrix<double>(1, K, 0.0);
            const double mean_wait = (cs.total_fetch_time + cs.delayed_wait) / reads;
            for (std::size_t r = 0; r < K; ++r)
                cm.latency(0, r) = (cs.hits[r] + cs.misses[r] + cs.delayed[r] > 0.0)
                                       ? mean_wait
                                       : std::numeric_limits<double>::quiet_NaN();
        }
        // Per-list hits [classes x lists], over the same reads as `hit` (NaN on classes that never read),
        // the item position law [items x (lists+1)] as a time average with column 0 the not-cached share,
        // and the mean storage cost held per list, sum_i size_i * itemProb(i, l), when sizes are declared.
        // Transcribed from Solver_ssj.exportCacheResults.
        const std::size_t H = cs.lists.size();
        const double nan = std::numeric_limits<double>::quiet_NaN();
        cm.hitList = Matrix<double>(K, H, nan);
        for (std::size_t r = 0; r < K; ++r) {
            const double tot = cs.hits[r] + cs.misses[r] + (cs.has_retrieval ? cs.delayed[r] : 0.0);
            if (tot > 0.0)
                for (std::size_t l = 0; l < H; ++l) cm.hitList(r, l) = cs.hits_per_list[r][l] / tot;
        }
        cs.accumulate(now);
        cm.itemProb = Matrix<double>(cs.nitems, H + 1, nan);
        if (now > fixed_warmup_end) {
            for (std::size_t it = 0; it < cs.nitems; ++it) {
                double in_cache = 0.0;
                for (std::size_t l = 0; l < H; ++l) {
                    const double p = cs.item_level_time[it][l] / (now - fixed_warmup_end);
                    cm.itemProb(it, l + 1) = p;
                    in_cache += p;
                }
                cm.itemProb(it, 0) = std::max(0.0, 1.0 - in_cache);
            }
            if (!cs.item_size.empty()) {
                cm.listCost = Matrix<double>(1, H, 0.0);
                for (std::size_t l = 0; l < H; ++l)
                    for (std::size_t it = 0; it < cs.nitems; ++it)
                        cm.listCost(0, l) += cs.size_of(it) * cm.itemProb(it, l + 1);
            }
        }
        res.cache_metrics[sn.nodes[cs.node - 1].name] = cm;
    }

    // ---- finite capacity regions ---------------------------------------------
    if (!regions.empty()) {
        const std::size_t NR = regions.size();
        res.nregions = NR;
        res.QNfcr = Matrix<double>(NR, K, 0.0);
        res.TNfcr = Matrix<double>(NR, K, 0.0);
        res.WeightNfcr = Matrix<double>(NR, K, 0.0);
        res.MemOccNfcr = Matrix<double>(NR, K, 0.0);
        res.DropRateNfcr = Matrix<double>(NR, K, 0.0);
        for (std::size_t g = 0; g < NR; ++g) {
            regions[g].update(now);
            for (std::size_t r = 0; r < K; ++r) {
                if (sim_time > 0.0) {
                    // JMT's convention: the region's queue length counts only
                    // the jobs INSIDE it. A WAITQ job parked outside has not
                    // entered and is not part of the region's occupancy.
                    res.QNfcr(g, r) = regions[g].tot_jobs[r] / sim_time;
                    res.WeightNfcr(g, r) = regions[g].tot_weight[r] / sim_time;
                    res.MemOccNfcr(g, r) = regions[g].tot_mem[r] / sim_time;
                    res.TNfcr(g, r) = regions[g].completed[r] / sim_time;
                    res.DropRateNfcr(g, r) = regions[g].dropped[r] / sim_time;
                }
            }
        }
    }

    // ---- confidence intervals ------------------------------------------------
    // The event count is set BEFORE the intervals, not after: `batch_means_ci`
    // plans a run length from it when the caller asked for one, and reading a
    // zero there would silently fall back to the BUDGET, which an early
    // convergence stop never spent.
    res.total_simulated_events = static_cast<long long>(total_completions);
    batch_means_ci(obs, tr, acc, o, res, u_law, &lost_unserved);

    // The impatience block is reported only when the model declares one: an
    // all-zero matrix would read as "measured, and none happened".
    double any_balk = 0.0, any_renege = 0.0;
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t r = 0; r < K; ++r) {
            any_balk += balked[i][r];
            any_renege += reneged[i][r];
        }
    // The orbit block follows the DECLARATION, not the traffic: a retrial station whose orbit stayed empty (a capacity
    // pinned to the server count loses every blocked job) still reports its drops, and an absent block read as 0x0.
    bool any_orbit = false;
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t r = 0; r < K; ++r) any_orbit = any_orbit || S[i].has_retrial[r];
    if (any_orbit) {
        res.retriedCustomers = Matrix<double>(M, K, 0.0);
        res.retrialDropped = Matrix<double>(M, K, 0.0);
        res.avgOrbitSize = Matrix<double>(M, K, 0.0);
        for (std::size_t i = 0; i < M; ++i) {
            const double dt = now - S[i].orbit_last;
            for (std::size_t r = 0; r < K; ++r) {
                double tot = S[i].tot_orbit[r];
                if (dt > 0.0) tot += S[i].orbit_size[r] * dt;
                res.retriedCustomers(i, r) = S[i].retried[r];
                res.retrialDropped(i, r) = S[i].retrial_lost[r];
                if (sim_time > 0.0) res.avgOrbitSize(i, r) = tot / sim_time;
            }
        }
    }

    if (any_balk > 0.0 || any_renege > 0.0) {
        res.balkedCustomers = Matrix<double>(M, K, 0.0);
        res.renegedCustomers = Matrix<double>(M, K, 0.0);
        res.renegingRate = Matrix<double>(M, K, 0.0);
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r) {
                res.balkedCustomers(i, r) = balked[i][r];
                res.renegedCustomers(i, r) = reneged[i][r];
                if (sim_time > 0.0) res.renegingRate(i, r) = reneged[i][r] / sim_time;
            }
    }

    /**
     * THE JOB-LEVEL END STATE, `finalJobs`, in the init_jobs layout, and the
     * departure log of tagged jobs. A transient run is read at its horizon, not
     * at its last event; untagged jobs get fresh ids above every tag in use. It
     * runs last, once every other block is filled, because it advances the
     * sharing stations to that instant.
     */
    if (track_jobs) {
        if (transient_run) now = horizon;
        std::int64_t next_id = 0;
        for (std::size_t r = 0; r < o.init_jobs.rows() && o.init_jobs.cols() >= 8; ++r)
            next_id = std::max(next_id, static_cast<std::int64_t>(o.init_jobs(r, 7)) + 1);
        std::vector<std::array<double, 8>> out;
        auto emit = [&](std::size_t i, const Job& j, double remaining, double el, double& order) {
            out.push_back({static_cast<double>(i), static_cast<double>(j.cls),
                           std::max(remaining, std::numeric_limits<double>::min()), el, now - j.t_arr,
                           now - j.t_sys, order, static_cast<double>(j.ext)});
            order += 1.0;
        };
        for (std::size_t i = 0; i < M; ++i) {
            StationState& s = S[i];
            if (s.role != Role::Queue && s.role != Role::Delay) continue;
            const std::size_t before = out.size();
            double order = 0.0;
            if (s.role == Role::Delay) {
                for (const Job& d : delay_live[i]) emit(i, d, d.due - now, d.elapsed + d.service - (d.due - now), order);
            } else if (s.ps) {
                ps_advance(i);
                for (const PsJob& pj : s.ps_jobs) {
                    Job j;
                    j.cls = pj.cls;
                    j.t_arr = pj.t_arr;
                    j.t_sys = pj.t_sys;
                    j.sys_cls = pj.sys_cls;
                    j.ext = pj.ext;
                    emit(i, j, pj.remaining, pj.total - pj.remaining, order);
                }
            } else {
                std::vector<std::size_t> busy;
                for (std::size_t sl = 0; sl < s.nservers; ++sl) {
                    if (s.server_blocked[sl] || s.server_held[sl])
                        throw UnsupportedError(ErrorKind{"InitJobs"},
                                               "SolverLDES (native engine): track_jobs cannot export station '" +
                                                   sn.stations[i].name + "', whose server is blocked or held");
                    if (s.server_busy[sl]) busy.push_back(sl);
                }
                std::sort(busy.begin(), busy.end(), [&](std::size_t a, std::size_t b) {
                    return s.server[a].t_arr < s.server[b].t_arr;
                });
                for (std::size_t sl : busy) {
                    const Job& j = s.server[sl];
                    const double done = svc_work(i, j.cls, s.server_start[sl], now);
                    emit(i, j, j.remaining - done, j.elapsed + done, order);
                }
            }
            // The waiting room, in the order the station would serve it.
            std::vector<Job> waiting = s.buffer;
            while (!waiting.empty()) {
                const Job j = jpq_poll(waiting, s.cmp);
                emit(i, j, j.remaining, j.elapsed, order);
            }
            if (out.size() > before) job_state_check(i);
        }
        for (const auto& row : out) next_id = std::max(next_id, static_cast<std::int64_t>(row[7]) + 1);
        res.finalJobs = Matrix<double>(out.size(), 8, 0.0);
        for (std::size_t r = 0; r < out.size(); ++r) {
            if (out[r][7] < 0.0) out[r][7] = static_cast<double>(next_id++);
            for (std::size_t c = 0; c < 8; ++c) res.finalJobs(r, c) = out[r][c];
        }
        res.jobDepartures = Matrix<double>(job_departure_log.size(), 4, 0.0);
        for (std::size_t r = 0; r < job_departure_log.size(); ++r)
            for (std::size_t c = 0; c < 4; ++c) res.jobDepartures(r, c) = job_departure_log[r][c];
    }
    res.converged = converged;
    res.convergence_batches = cnvg.batches();
    // A transient run that reached its horizon stopped on its event schedule,
    // not on the wall clock: it is labelled as the JAR labels it, max_events.
    // Only a run the budget actually cut short is max_time.
    res.stopping_reason = time_stopped ? "max_time" : (converged ? "convergence" : "max_events");
    if (sp_on) {
        if (spt.stopped_run) res.stopping_reason = "sample_path";
        LdesSamplePath& out = res.sample_path;
        const sp::Recorder& rc = spt.rec;
        out.t = rc.times();
        out.events = rc.events();
        out.unbound_scripts = rc.unbound_scripts();
        out.sim_time = now;
        out.phases = spt.phases;
        for (std::size_t isf = 0; isf < rc.num_stateful(); ++isf) {
            out.stateful_nodes.push_back(static_cast<int>(rc.stateful_node(isf)));
            out.refusals.push_back(rc.refused(isf) ? rc.refusal(isf) : std::string());
            const std::vector<std::vector<double>> st = rc.state(isf);
            const std::vector<std::vector<double>> ag = rc.aggr(isf);
            Matrix<double> sm(st.size(), st.empty() ? 0 : st[0].size());
            for (std::size_t r = 0; r < st.size(); ++r)
                for (std::size_t c = 0; c < st[r].size(); ++c) sm(r, c) = st[r][c];
            Matrix<double> am(ag.size(), K);
            for (std::size_t r = 0; r < ag.size(); ++r)
                for (std::size_t c = 0; c < ag[r].size() && c < K; ++c) am(r, c) = ag[r][c];
            out.state.push_back(rc.refused(isf) ? Matrix<double>() : sm);
            out.aggr.push_back(am);
        }
        res.has_sample_path = true;
    }
    res.engine = "native";
    res.method = o.method;
    return res;
}

/**
 * Simulate `sn`, over independent REPLICATIONS when `options.replications > 1`.
 *
 * Each replication is one path with its OWN seed, `seed + r`, exactly as
 * `Solver_ldes_analyzer_parallel` derives them. That is what makes the paths
 * independent while keeping the whole run reproducible; sharing a seed would
 * make every replication identical and collapse the interval to zero, and
 * drawing them randomly would make the run irreproducible.
 *
 * THE INTERVAL COMES FROM THE SPREAD BETWEEN REPLICATIONS, not from within a
 * path, and it is the honest one: independent paths need no assumption about
 * the correlation structure that batch means has to model. The cost is that
 * `replications - 1` degrees of freedom is few, so the t critical value is
 * large and the interval wide -- which is the estimate, not a defect of it.
 *
 * A single replication yields NO interval rather than a zero-width one: with
 * one path there is no spread to measure, and reporting zero would read as
 * perfect precision.
 */
template <class T>
LdesResult ldes_engine_solve(const qn::NetworkStruct<T>& sn, const LdesOptions& o) {
    using namespace engine;
    const int R = o.replications;
    if (R <= 1) return ldes_engine_solve_one(sn, o);

    // THE BUDGET IS SPLIT ACROSS THE PATHS, as `Solver_ldes_analyzer_parallel` does: each replication runs
    // ceil(budget / R) completions with a floor of 1000, so --replications buys an interval at the cost of
    // the single path's work rather than R times it. `events` is the same budget as `samples` here and is
    // split the same way.
    const std::size_t budget = o.events > 0 ? o.events : o.samples;
    const std::size_t rep_budget =
        std::max<std::size_t>(1000, (budget + static_cast<std::size_t>(R) - 1) / static_cast<std::size_t>(R));
    std::vector<LdesResult> reps(static_cast<std::size_t>(R));
    // ONE wall-clock budget for the whole ensemble. A pool worker starts with an
    // empty deadline stack, so each replication is handed what is left of it.
    util::TimeoutScope wall_budget = util::timeout_arm(o.timeout);
    const double wall_rem0 = util::timeout_remaining();
    const std::chrono::steady_clock::time_point wall_t0 = std::chrono::steady_clock::now();
    auto run_rep = [&](int r) {
        LdesOptions ro = o;
        ro.replications = 0;
        if (std::isfinite(wall_rem0)) {
            const double used =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - wall_t0).count();
            ro.timeout = std::max(1e-9, wall_rem0 - used);
        }
        ro.samples = rep_budget;
        if (o.events > 0) ro.events = rep_budget;
        // A replication measures its OWN interval nowhere: the spread across
        // paths is the estimate, so the within-path machinery is switched off.
        ro.cimethod = "none";
        ro.seed = (o.seed >= 0) ? (o.seed + r) : o.seed;
        reps[static_cast<std::size_t>(r)] = ldes_engine_solve_one(sn, ro);
    };

    // THE POOL. Each replication owns its seed and writes only its own slot, so the result is
    // the serial one bit for bit, whatever the interleaving. An unset --numthreads takes half
    // the cores, the JAR's LDESOptions.numThreads default. A Logger node forces one thread:
    // every path truncates and rewrites the same trace file, and serially the last one wins.
    bool has_logger = false;
    for (std::size_t nd = 0; nd < sn.nof_nodes(); ++nd)
        if (sn.nodes[nd].nodetype == lang::NodeType::Logger) has_logger = true;
    unsigned hw = std::thread::hardware_concurrency();
    if (hw == 0) hw = 1;
    const unsigned want = o.numthreads > 0 ? static_cast<unsigned>(o.numthreads) : (hw + 1) / 2;
    const int nthreads = has_logger ? 1 : static_cast<int>(std::min<unsigned>(want, static_cast<unsigned>(R)));
    if (nthreads <= 1) {
        for (int r = 0; r < R; ++r) run_rep(r);
    } else {
        // A failing replication is rethrown after the join, the LOWEST index first, so the error
        // a caller sees is the one the serial loop would have raised.
        std::vector<std::exception_ptr> errs(static_cast<std::size_t>(R));
        std::vector<std::thread> pool;
        pool.reserve(static_cast<std::size_t>(nthreads));
        for (int t = 0; t < nthreads; ++t) {
            pool.emplace_back([&, t]() {
                for (int r = t; r < R; r += nthreads) {
                    try {
                        run_rep(r);
                    } catch (...) {
                        errs[static_cast<std::size_t>(r)] = std::current_exception();
                    }
                }
            });
        }
        for (std::size_t t = 0; t < pool.size(); ++t) pool[t].join();
        for (int r = 0; r < R; ++r)
            if (errs[static_cast<std::size_t>(r)]) std::rethrow_exception(errs[static_cast<std::size_t>(r)]);
    }

    LdesResult res = reps[0];
    // THE PER-JOB RESPONSE TIMES ARE KEPT PER REPLICATION and pooled in replication order, as the JAR's
    // parallel analyzer does: a quantile procedure over independent replications (FIRQUEST) needs each path
    // apart, and every reader of the pooled block (getCdfRespT) sees all R paths rather than path 0 alone.
    // Steady state only: a transient run's samples are tied to the one path its trajectory came from.
    res.respTimeSamplesRep.clear();
    if (!o.has_timespan && !res.respTimeSamples.empty()) {
        res.respTimeSamplesRep.resize(static_cast<std::size_t>(R));
        for (int r = 0; r < R; ++r)
            res.respTimeSamplesRep[static_cast<std::size_t>(r)] =
                std::move(reps[static_cast<std::size_t>(r)].respTimeSamples);
        for (std::size_t i = 0; i < res.respTimeSamples.size(); ++i)
            for (std::size_t k = 0; k < res.respTimeSamples[i].size(); ++k) {
                std::vector<double>& pooled = res.respTimeSamples[i][k];
                pooled.clear();
                for (int r = 0; r < R; ++r) {
                    const std::vector<double>& x = res.respTimeSamplesRep[static_cast<std::size_t>(r)][i][k];
                    pooled.insert(pooled.end(), x.begin(), x.end());
                }
            }
    }
    // THE TRANSIENT IS AN ENSEMBLE MEAN TOO (fixed 2026-12-14). Until then the series were path 0's alone,
    // so `--replications 200 --timespan` returned one realisation (throughputs of 0 or 1/dt, integer queue
    // lengths) while the JAR's parallel analyzer averaged them (Solver_ssj.averageTransientResults). The grid
    // is the same deterministic sequence on every path and each path now runs it to the horizon, so row k is
    // the same instant everywhere; each cell is averaged over the paths that reached it.
    if (!res.t.empty()) {
        for (std::size_t i = 0; i < res.QNt.size(); ++i)
            for (std::size_t k = 0; k < res.QNt[i].size(); ++k) {
                std::vector<std::vector<Matrix<double>>> LdesResult::*series[3] = {
                    &LdesResult::QNt, &LdesResult::UNt, &LdesResult::TNt};
                for (int q = 0; q < 3; ++q) {
                    Matrix<double>& dst = (res.*series[q])[i][k];
                    const std::size_t rows = dst.rows();
                    if (rows == 0 || dst.cols() == 0) continue;
                    std::vector<double> sum(rows, 0.0);
                    std::vector<int> cnt(rows, 0);
                    for (int r = 0; r < R; ++r) {
                        const std::vector<std::vector<Matrix<double>>>& src =
                            reps[static_cast<std::size_t>(r)].*series[q];
                        if (i >= src.size() || k >= src[i].size()) continue;
                        const Matrix<double>& m = src[i][k];
                        for (std::size_t t = 0; t < rows && t < m.rows(); ++t) {
                            sum[t] += m(t, 0);
                            ++cnt[t];
                        }
                    }
                    for (std::size_t t = 0; t < rows; ++t)
                        if (cnt[t] > 0) dst(t, 0) = sum[t] / cnt[t];
                }
            }
    }
    // finalJobs and jobDepartures describe ONE path; the mean over paths has no end state.
    res.finalJobs = Matrix<double>();
    res.jobDepartures = Matrix<double>();
    res.QNCI = Matrix<double>();
    res.UNCI = Matrix<double>();
    res.RNCI = Matrix<double>();
    res.TNCI = Matrix<double>();

    const std::size_t M = res.nstations, K = res.nclasses;
    Matrix<double>* means[4] = {&res.QN, &res.UN, &res.RN, &res.TN};
    Matrix<double>* cis[4] = {&res.QNCI, &res.UNCI, &res.RNCI, &res.TNCI};
    const Matrix<double>* per_rep[4];

    for (int q = 0; q < 4; ++q) {
        *means[q] = Matrix<double>(M, K, 0.0);
        *cis[q] = Matrix<double>(M, K, 0.0);
    }
    const double tcrit = t_critical(o.confint > 0.0 ? o.confint : 0.95, R - 1);

    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k)
            for (int q = 0; q < 4; ++q) {
                double sum = 0.0;
                for (int r = 0; r < R; ++r) {
                    per_rep[q] = (q == 0)   ? &reps[static_cast<std::size_t>(r)].QN
                                 : (q == 1) ? &reps[static_cast<std::size_t>(r)].UN
                                 : (q == 2) ? &reps[static_cast<std::size_t>(r)].RN
                                            : &reps[static_cast<std::size_t>(r)].TN;
                    sum += (*per_rep[q])(i, k);
                }
                const double mean = sum / R;
                (*means[q])(i, k) = mean;
                double ss = 0.0;
                for (int r = 0; r < R; ++r) {
                    per_rep[q] = (q == 0)   ? &reps[static_cast<std::size_t>(r)].QN
                                 : (q == 1) ? &reps[static_cast<std::size_t>(r)].UN
                                 : (q == 2) ? &reps[static_cast<std::size_t>(r)].RN
                                            : &reps[static_cast<std::size_t>(r)].TN;
                    const double d = (*per_rep[q])(i, k) - mean;
                    ss += d * d;
                }
                (*cis[q])(i, k) = tcrit * std::sqrt((ss / (R - 1)) / R);
            }

    // The system-level rows average the same way; they carry no interval,
    // matching what the single-path engine reports for them.
    res.XN = Matrix<double>(1, K, 0.0);
    res.CN = Matrix<double>(1, K, 0.0);
    for (std::size_t k = 0; k < K; ++k) {
        double sx = 0.0, sc = 0.0;
        for (int r = 0; r < R; ++r) {
            sx += reps[static_cast<std::size_t>(r)].XN(0, k);
            sc += reps[static_cast<std::size_t>(r)].CN(0, k);
        }
        res.XN(0, k) = sx / R;
        res.CN(0, k) = sc / R;
    }

    // The fork-join sections average across replications like the station means; FJQLen is re-formed from the
    // averaged pair so that Little's law still holds exactly on the reported numbers.
    if (!res.FJTput.empty()) {
        Matrix<double> x(res.FJTput.rows(), res.FJTput.cols(), 0.0), w = x;
        for (int r = 0; r < R; ++r) {
            const LdesResult& rp = reps[static_cast<std::size_t>(r)];
            for (std::size_t p = 0; p < x.rows() && p < rp.FJTput.rows(); ++p)
                for (std::size_t k = 0; k < x.cols() && k < rp.FJTput.cols(); ++k) {
                    x(p, k) += rp.FJTput(p, k) / R;
                    w(p, k) += rp.FJRespT(p, k) / R;
                }
        }
        res.FJTput = x;
        res.FJRespT = w;
        for (std::size_t p = 0; p < x.rows(); ++p)
            for (std::size_t k = 0; k < x.cols(); ++k) res.FJQLen(p, k) = x(p, k) * w(p, k);
    }

    long long total = 0;
    for (int r = 0; r < R; ++r) total += reps[static_cast<std::size_t>(r)].total_simulated_events;
    res.total_simulated_events = total;
    // Any path the budget cut short makes the ensemble an interim one.
    for (int r = 0; r < R; ++r)
        if (reps[static_cast<std::size_t>(r)].stopping_reason == "max_time") {
            res.stopping_reason = "max_time";
            util::timeout_trip();
        }
    return res;
}

}  // namespace ldes
}  // namespace line

#endif  // LINE_SOLVERS_LDES_LDES_ENGINE_H
