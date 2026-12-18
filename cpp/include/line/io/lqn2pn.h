/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_IO_LQN2PN_H
#define LINE_IO_LQN2PN_H

/**
 * @file
 * @ingroup line_io
 * LQN2PN: LayeredNetwork to Petri net (GSPN) translator.
 *
 * Port of `python/line_solver/io/lqn2pn.py` and `matlab/src/io/LQN2PN.m`; the
 * three must stay in step and produce the same net: the same node list, class
 * list, populations and transition modes, in the same order. See
 * `_kb/06-solver-catalog.md` (LQN2PN) for the construction and its caveats.
 *
 * Construction, in brief:
 *
 * - Every request travels as a token. A reference task replica is a closed
 *   class whose population is the task multiplicity, waiting in `<T>_think` and
 *   leaving it through a timed, infinite-server transition with the think-time
 *   law. An entry with an open arrival is an open class fed by a Source and
 *   absorbed by a Sink at the reply.
 * - A finite thread pool is a closed class of thread tokens held in
 *   `<T>_free`; an immediate mode `<E>_acq` takes one with the request and parks
 *   it in `<T>_busy`, and the reply returns it.
 * - An FCFS or SIRO processor is a closed class of processor tokens in
 *   `<P>_free`, taken by an immediate `<A>_get` and returned by the timed,
 *   infinite-server `<A>_run`. A PS processor has no tokens: its run modes have
 *   the marking-dependent rate `g = min(1, c/n)`, n the jobs at the processor,
 *   read through never-binding inhibitor arcs. An infinite-server processor is
 *   the timed run mode alone.
 * - Sequence and OR precedences are place merges and weighted immediate modes,
 *   an AND-fork is one immediate mode putting a token on every branch, an
 *   AND-join one immediate mode taking one token from every branch.
 * - A synchronous call moves the caller's token into a per-call-site copy of
 *   the callee, unrolled into floor(m) stages plus one Bernoulli stage. An
 *   asynchronous call mints a token of a class of its own (population 0). A
 *   forwarding hands the request, with its continuation, to the target entry.
 * - Phase 2: at the reply the request returns to the caller and the thread
 *   token (or a minted `<T>_ph2` token) walks the phase-2 activities.
 * - Replication is materialised (one copy per replica, with the fan-out block
 *   rule of LQN2QN) or pooled (r times the tokens).
 *
 * Refused by name, as `LINE:unsupported:<kind>`: cache tasks (CacheTask), setup
 * tasks (SetupTask), admission constraints (AdmissionConstraint), load, class
 * and joint dependence (LoadDependence), server pools (ServerPools), scheduling
 * other than FCFS, SIRO, PS and INF, plus REF on tasks (SchedStrategy), an
 * AND-join quorum below its branch count (AndJoinQuorum), a host demand on a
 * PS processor that is not a renewal phase-type law (PSNonPhaseType: MAP, ME,
 * RAP, Det, Uniform, Gamma, ...) and the unrepresentable fork/join shapes
 * (Structure). A phase-type demand (alpha, S) on a PS processor is expanded
 * into one place `<A>_ph<k>` per phase, entered by alpha through `<A>_start`
 * and left through exponential modes `<A>_run<k>` (rates S(k,j) and the exit
 * rates) scaled by min(1, c/n): exact PS with phase-type service.
 */

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "line/io/lqn2qn.h"
#include "line/lang/lqn/lqn_reader.h"
#include "line/lang/lqn/lqn_struct.h"
#include "line/lang/qn/network_builder.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace io {

/** A (place, class) pair of the Petri net, by node and class NAME. */
struct Lqn2PnCell {
    std::string place;
    std::string cls;
};

/**
 * Where to read a processor replica. An FCFS or SIRO processor is a token
 * pool: its utilisation is `QLen(busy)/mult`, and `busy` holds the single
 * (busy place, cpu class) pair while `run` is empty. A PS or INF processor has
 * no tokens: its utilisation is the sum of `QLen` over the `run` cells divided
 * by `mult` (Inf for an infinite-server processor), and `busy` is empty.
 */
struct Lqn2PnProcessor {
    std::string name;   ///< processor name, `_r<k>` suffixed for replica k >= 2
    std::string sched;  ///< scheduling, as the Python enum name (FCFS, SIRO, PS, INF)
    double mult = 0.0;
    std::vector<Lqn2PnCell> busy;
    std::vector<Lqn2PnCell> run;
};

/**
 * Where to read a task replica. A thread pool (`has_pool`) has `mult - QLen`
 * of `free` busy threads; a reference task (`is_ref`) has its idle population
 * at `think`.
 */
struct Lqn2PnTask {
    std::string name;
    double mult = 0.0;
    bool has_pool = false;
    Lqn2PnCell free, busy;
    bool is_ref = false;
    Lqn2PnCell think;
};

/** The (place, class) copies of an entry or activity whose Tput sums to its throughput. */
struct Lqn2PnElement {
    std::string name;
    std::vector<Lqn2PnCell> cells;
};

/** The result map of LQN2PN, the twin of the Python `return_map` dictionary, insertion-ordered. */
struct Lqn2PnMap {
    std::vector<Lqn2PnProcessor> processors;
    std::vector<Lqn2PnTask> tasks;
    std::vector<Lqn2PnElement> entries;
    std::vector<Lqn2PnElement> activities;
};

namespace detail {

template <class T>
class Lqn2Pn {
  public:
    typedef lang::Distrib<T> Dist;
    typedef std::pair<std::size_t, std::size_t> Key;

    Lqn2Pn(const lqn::LqnStruct<T>& lsn, const std::set<Key>& replies, const std::string& replication,
           const std::string& name, std::vector<std::string>* warnings, Lqn2PnMap* map)
        : l_(lsn), replies_(replies), replication_(replication), name_(name), warnings_(warnings),
          map_(map) {}

    qn::Network<T> run() {
        if (replication_ != "auto" && replication_ != "materialize" && replication_ != "pool")
            throw InputError(ErrorKind{"Argument"},
                             "LQN2PN: replication must be 'auto', 'materialize' or 'pool'.");
        refusals();
        replication();
        build();
        return emit();
    }

  private:
    static constexpr std::size_t NOPL = static_cast<std::size_t>(-1);  // Python None
    static constexpr std::size_t SINK = static_cast<std::size_t>(-2);  // Python 'sink'
    static constexpr std::size_t MAXCALLSTAGES = 20;
    static constexpr std::size_t MAXREPLINSTANCES = 128;

    struct PlaceRec {
        std::string name;
        bool pinned;
    };
    struct ClassRec {
        std::string name;
        bool open;
        double pop;
        std::size_t ref;
        Dist arrival;
    };
    struct Arc {
        std::size_t place, cls;
        double n;
        Arc(std::size_t p, std::size_t c, double k = 1.0) : place(p), cls(c), n(k) {}
    };
    struct Mode {
        std::string name;
        std::vector<Arc> ins, outs, inh;
        bool immediate;
        Dist dist;
        T weight;
        bool hasPs;
        Key ps;
        std::size_t k;
    };
    struct TransRec {
        std::string name;
        std::vector<Mode> modes;
    };
    struct Opt {
        T w;
        std::vector<Arc> outs;
    };
    struct Res {
        std::size_t cls, free, busy;
        double mult;
    };
    struct Marking {
        std::size_t place, cls;
        double v;
    };
    struct Stage {
        std::size_t target;
        T prob;
        bool isasync;
    };
    struct Seg {
        int kind;  // 0 demand, 1 think, 2 call
        Dist d;
        std::size_t k;
        Stage st;
    };
    struct JoinIn {
        std::size_t aidx, place, cls;
        int phase;
    };
    struct JoinRec {
        std::size_t j, owner;
        std::vector<JoinIn> inputs;
        bool done;
    };
    /** State of one expand_entry call, the closure of the Python walk. */
    struct Ctx {
        std::size_t eidx, trep, tok, ret, tidx;
        Key tkey;
        std::string ename;
        bool pool;
        Res poolRes;
        std::vector<std::size_t> localActs;
        std::map<std::pair<std::size_t, int>, std::size_t> visited;
        std::vector<JoinRec> joins;
        std::vector<std::size_t> forkStack;
        bool fwdDone;
        std::vector<std::pair<T, std::size_t> > fwd;
    };
    struct Ordered {
        std::vector<std::pair<std::string, std::vector<std::pair<std::size_t, std::size_t> > > > rows;
        std::map<std::string, std::size_t> at;
        void add(const std::string& k, std::size_t p, std::size_t c) {
            std::map<std::string, std::size_t>::iterator it = at.find(k);
            if (it == at.end()) {
                at[k] = rows.size();
                rows.push_back(std::make_pair(k, std::vector<std::pair<std::size_t, std::size_t> >()));
                rows.back().second.push_back(std::make_pair(p, c));
            } else {
                rows[it->second].second.push_back(std::make_pair(p, c));
            }
        }
    };

    const lqn::LqnStruct<T>& l_;
    const std::set<Key>& replies_;
    std::string replication_;
    std::string name_;
    std::vector<std::string>* warnings_;
    Lqn2PnMap* map_;

    std::vector<double> replRaw_;
    bool materialize_ = false;
    std::vector<std::size_t> refTasks_, openEntries_;

    std::vector<PlaceRec> places_;
    std::vector<std::size_t> uf_;
    std::vector<ClassRec> classes_;
    std::vector<TransRec> trans_;
    std::vector<Marking> marking_;
    std::map<std::string, int> usedNode_, usedClass_;

    std::map<Key, Res> cpu_;
    std::map<Key, std::vector<std::pair<std::size_t, std::size_t> > > psPos_, runPos_;
    std::map<Key, std::vector<std::size_t> > psModes_;
    std::vector<std::pair<Key, Res> > thr_;
    std::map<Key, std::size_t> thrIdx_;
    std::map<Key, std::size_t> ph2cls_;
    Ordered actMap_, entryMap_;
    std::vector<Key> entryStack_;
    std::vector<std::pair<Key, std::size_t> > thinkPlace_;
    std::vector<std::pair<std::size_t, std::size_t> > openSrc_;

    // ------------------------------------------------------------ small helpers

    static T tnum(double v) { return num_traits<T>::from_double(v); }
    static double dbl(const T& v) { return num_traits<T>::to_double(v); }
    /** Renewal phase-type laws a PS processor expands into one place per phase. */
    static bool psPhaseType(lang::ProcessType t) {
        return t == lang::ProcessType::EXP || t == lang::ProcessType::ERLANG || t == lang::ProcessType::HYPEREXP ||
               t == lang::ProcessType::PH || t == lang::ProcessType::APH || t == lang::ProcessType::COXIAN ||
               t == lang::ProcessType::COX2;
    }
    static double tol() { return lang::GlobalConstants::FineTol; }

    void warn(const std::string& msg) {
        if (warnings_ != nullptr)
            warnings_->push_back("LQN2PN: " + msg);
        else
            std::cerr << "[LINE] Warning: LQN2PN: " << msg << std::endl;
    }

    [[noreturn]] static void refuse(const std::string& kind, const std::string& msg) {
        throw UnsupportedError(ErrorKind{kind}, "LQN2PN: " + msg);
    }

    static std::string fmtG(double v) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%g", v);
        return std::string(buf);
    }

    /** The Python enum name of a discipline, e.g. FCFS, PS, LCFSPR. */
    static std::string schedName(lang::SchedStrategy s) {
        std::string out = lang::sched_to_text(s);
        for (std::size_t i = 0; i < out.size(); ++i)
            out[i] = static_cast<char>(std::toupper(static_cast<unsigned char>(out[i])));
        return out;
    }

    /** A distribution that is declared, not Immediate and above tolerance. */
    static bool timed(const Dist& d) { return !d.disabled && !d.is_immediate() && dbl(d.mean) > tol(); }

    const std::string& nm(std::size_t idx) const { return l_.names[idx]; }
    std::size_t parent(std::size_t idx) const { return l_.parent[idx]; }
    lang::SchedStrategy sched(std::size_t idx) const { return l_.sched[idx]; }
    double mult(std::size_t idx) const { return l_.mult[idx]; }
    double imult(std::size_t idx) const { return std::trunc(l_.mult[idx]); }  // Python int()

    bool isAndJoinPre(std::size_t aidx) const {
        return aidx < l_.actpretype.size() && l_.actpretype[aidx] == lang::PrecedenceType::PRE_AND;
    }
    bool isAndFork(const std::vector<std::size_t>& succ) const {
        if (succ.size() < 2) return false;
        for (std::size_t s : succ)
            if (!(s < l_.actposttype.size() && l_.actposttype[s] == lang::PrecedenceType::POST_AND))
                return false;
        return true;
    }
    /** Branch tails feeding an AND-join, i.e. its PRE_AND predecessors. */
    std::size_t countAndJoinBranches(std::size_t j) const {
        std::size_t n = 0;
        for (std::size_t p : l_.graph.pred(j))
            if (p != j && isAndJoinPre(p)) ++n;
        return n;
    }

    static std::string suffixed(const std::string& name, std::size_t rep) {
        return rep == 0 ? name : name + "_r" + std::to_string(rep + 1);
    }

    static std::string unique(std::map<std::string, int>& used, const std::string& base) {
        const int n = ++used[base];
        return n == 1 ? base : base + "_d" + std::to_string(n);
    }

    // -------------------------------------------------------------- refusals

    void refusals() {
        const lqn::LqnStruct<T>& l = l_;
        for (std::size_t t = l.tshift + 1; t <= l.tshift + l.ntasks; ++t) {
            if (t < l.iscache.size() && l.iscache[t])
                refuse("CacheTask", "cache task " + nm(t) + " has no Petri net image.");
            if (t < l.hassetup.size() && l.hassetup[t])
                refuse("SetupTask", "setup or function task " + nm(t) + " is not represented.");
        }
        for (std::size_t i = 0; i < l.lincon_A.size(); ++i)
            if (l.lincon_A[i].rows() > 0) refuse("AdmissionConstraint", "admission constraints are not represented.");
        bool ld = false;
        for (std::size_t i = 0; i < l.lldscaling.size(); ++i)
            if (!l.lldscaling[i].empty()) ld = true;
        for (std::size_t i = 0; i < l.cdscaling.size(); ++i)
            if (l.cdscaling[i]) ld = true;
        for (std::size_t i = 0; i < l.jdscaling.size(); ++i)
            if (l.jdscaling[i]) ld = true;
        if (ld) refuse("LoadDependence", "load, class or joint dependence is not represented.");
        for (std::size_t i = 0; i < l.pools.size(); ++i)
            if (!l.pools[i].empty()) refuse("ServerPools", "heterogeneous server pools are not represented.");
        for (std::size_t h = 1; h <= l.nhosts; ++h) {
            const lang::SchedStrategy s = sched(h);
            if (s != lang::SchedStrategy::FCFS && s != lang::SchedStrategy::SIRO && s != lang::SchedStrategy::PS &&
                s != lang::SchedStrategy::INF)
                refuse("SchedStrategy", "processor " + nm(h) + " has scheduling " + schedName(s) +
                                            "; only FCFS, SIRO, PS and INF are represented.");
        }
        for (std::size_t t = l.tshift + 1; t <= l.tshift + l.ntasks; ++t) {
            const lang::SchedStrategy s = sched(t);
            if (s != lang::SchedStrategy::FCFS && s != lang::SchedStrategy::SIRO && s != lang::SchedStrategy::PS &&
                s != lang::SchedStrategy::INF && s != lang::SchedStrategy::REF)
                refuse("SchedStrategy", "task " + nm(t) + " has scheduling " + schedName(s) +
                                            "; only FCFS, SIRO, PS, INF and REF are represented.");
        }
        for (std::size_t j = l.ashift + 1; j <= l.ashift + l.nacts; ++j) {
            if (j >= l.actquorum.size()) continue;
            const std::size_t q = l.actquorum[j];
            const std::size_t nb = countAndJoinBranches(j);
            if (q >= 1 && q < nb)
                refuse("AndJoinQuorum", "AND-join " + nm(j) + " has quorum " + std::to_string(q) + " of " +
                                            std::to_string(nb) + " branches.");
        }

        for (std::size_t t = l.tshift + 1; t <= l.tshift + l.ntasks; ++t)
            if (t < l.isref.size() && l.isref[t]) refTasks_.push_back(t);
        for (std::size_t e = l.eshift + 1; e <= l.eshift + l.nentries; ++e) {
            if (e >= l.arrival.size() || e >= l.has_arrival.size() || !l.has_arrival[e] || l.arrival[e].disabled)
                continue;
            const double m = dbl(l.arrival[e].mean);
            if (m > tol() && m != std::numeric_limits<double>::infinity()) openEntries_.push_back(e);
        }
        if (refTasks_.empty() && openEntries_.empty())
            throw InputError(ErrorKind{"Model"}, "LQN2PN: the LQN has no reference task and no open arrival.");
    }

    // ------------------------------------------------------------- call rows

    std::vector<Stage> callStages(std::size_t aidx) {
        std::vector<Stage> stages;
        if (aidx >= l_.callsof.size()) return stages;
        const T one = num_traits<T>::from_int(1);
        for (std::size_t cidx : l_.callsof[aidx]) {
            const lang::CallType ct = l_.calltype[cidx];
            if (ct != lang::CallType::SYNC && ct != lang::CallType::ASYNC) continue;
            const T m = l_.callproc_mean[cidx];
            double nfull = std::floor(dbl(m) + tol());
            T frac = T(m - tnum(nfull));
            if (nfull > double(MAXCALLSTAGES)) {
                warn("call multiplicity " + fmtG(dbl(m)) + " truncated to " + std::to_string(MAXCALLSTAGES) +
                     " stages.");
                nfull = double(MAXCALLSTAGES);
                frac = num_traits<T>::from_int(0);
            }
            const std::size_t target = l_.callpair_dst[cidx];
            const bool isasync = ct == lang::CallType::ASYNC;
            for (std::size_t k = 0; k < static_cast<std::size_t>(nfull); ++k) stages.push_back(Stage{target, one, isasync});
            if (dbl(frac) > tol()) stages.push_back(Stage{target, frac, isasync});
        }
        return stages;
    }

    /** Rows (target entry, probability) of the forwarding calls of an entry. */
    std::vector<std::pair<std::size_t, T> > forwardingOf(std::size_t eidx) const {
        std::vector<std::pair<std::size_t, T> > fwd;
        const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
        for (std::size_t c = 1; c <= l_.ncalls; ++c) {
            if (l_.calltype[c] != lang::CallType::FWD || l_.callpair_src[c] != eidx) continue;
            T p = l_.callproc_mean[c];
            if (dbl(p) < 0.0) p = zero;
            if (dbl(p) > 1.0) p = one;
            if (dbl(p) > tol()) fwd.push_back(std::make_pair(l_.callpair_dst[c], p));
        }
        return fwd;
    }

    // ----------------------------------------------------------- replication

    std::size_t fanOutOf(std::size_t a, std::size_t b, std::size_t rb) const {
        if (rb <= 1) return 1;
        double f = std::trunc(l_.fanout_at(a, b));
        if (!(f > 0.0)) {
            const double ra = replRaw_[a];
            f = double(rb) > ra ? std::max(1.0, std::floor(double(rb) / ra)) : 1.0;
        }
        f = std::min(std::max(1.0, f), double(rb));
        return static_cast<std::size_t>(f);
    }

    double taskCost(std::size_t tidx, const std::set<std::size_t>& stack, std::map<std::size_t, double>& memo) const {
        if (stack.count(tidx)) return 1.0;
        std::map<std::size_t, double>::const_iterator it = memo.find(tidx);
        if (it != memo.end()) return it->second;
        std::set<std::size_t> deeper = stack;
        deeper.insert(tidx);
        double total = 1.0;
        if (tidx < l_.entriesof.size())
            for (std::size_t eidx : l_.entriesof[tidx]) {
                std::vector<std::size_t> targets;
                if (eidx < l_.actsof.size())
                    for (std::size_t a : l_.actsof[eidx])
                        if (a < l_.callsof.size())
                            for (std::size_t c : l_.callsof[a])
                                if (l_.calltype[c] == lang::CallType::SYNC || l_.calltype[c] == lang::CallType::ASYNC)
                                    targets.push_back(l_.callpair_dst[c]);
                const std::vector<std::pair<std::size_t, T> > fwd = forwardingOf(eidx);
                for (std::size_t f = 0; f < fwd.size(); ++f) targets.push_back(fwd[f].first);
                for (std::size_t te : targets) {
                    const std::size_t b = parent(te);
                    total += double(fanOutOf(tidx, b, static_cast<std::size_t>(replRaw_[b]))) *
                             taskCost(b, deeper, memo);
                }
            }
        memo[tidx] = total;
        return total;
    }

    double instantiations() const {
        std::map<std::size_t, double> memo;
        std::set<std::size_t> seeds(refTasks_.begin(), refTasks_.end());
        for (std::size_t e : openEntries_) seeds.insert(parent(e));
        double n = 0.0;
        for (std::size_t t : seeds) n += replRaw_[t] * taskCost(t, std::set<std::size_t>(), memo);
        return n;
    }

    void replication() {
        const std::size_t NT = l_.nhosts + l_.ntasks;
        replRaw_.assign(NT + 1, 1.0);
        std::vector<std::size_t> replicated;
        for (std::size_t i = 1; i <= NT && i < l_.repl.size(); ++i) {
            replRaw_[i] = std::max(1.0, std::trunc(l_.repl[i]));
            if (replRaw_[i] > 1.0) replicated.push_back(i);
        }
        materialize_ = !replicated.empty() &&
                       (replication_ == "materialize" ||
                        (replication_ == "auto" && instantiations() <= double(MAXREPLINSTANCES)));
        if (!replicated.empty() && !materialize_)
            warn("replication of " + nm(replicated[0]) +
                 " is pooled: its replicas become r times the tokens of one processor, thread pool or "
                 "reference population.");
    }

    std::size_t nrep(std::size_t idx) const {
        return materialize_ ? static_cast<std::size_t>(replRaw_[idx]) : 1;
    }
    double poolFactor(std::size_t idx) const { return materialize_ ? 1.0 : replRaw_[idx]; }

    std::vector<std::size_t> targetReplicas(std::size_t a, std::size_t arep, std::size_t b) const {
        const std::size_t rb = nrep(b);
        if (rb <= 1) return std::vector<std::size_t>(1, 0);
        const std::size_t f = fanOutOf(a, b, rb);
        std::vector<std::size_t> out;
        for (std::size_t k = 0; k < f; ++k) out.push_back((arep * f + k) % rb);
        return out;
    }

    Key hostKey(std::size_t tidx, std::size_t trep) const {
        const std::size_t h = parent(tidx);
        return Key(h, trep % nrep(h));
    }

    // ----------------------------------------------------------- net records

    std::size_t newPlace(const std::string& base, bool pinned = false) {
        places_.push_back(PlaceRec{unique(usedNode_, base), pinned});
        uf_.push_back(uf_.size());
        return places_.size() - 1;
    }

    std::size_t find(std::size_t p) {
        while (uf_[p] != p) {
            uf_[p] = uf_[uf_[p]];
            p = uf_[p];
        }
        return p;
    }

    /** The two places are one position: keep the pinned (named resource) one, else the one created first. */
    void alias(std::size_t a, std::size_t b) {
        const std::size_t ra = find(a), rb = find(b);
        if (ra == rb) return;
        if (places_[ra].pinned && places_[rb].pinned)
            throw InternalError(ErrorKind{"Invariant"}, "LQN2PN: internal error, two resource places merged (" +
                                                           places_[ra].name + ", " + places_[rb].name + ").");
        const bool keepA = places_[ra].pinned || (!places_[rb].pinned && ra < rb);
        if (keepA)
            uf_[rb] = ra;
        else
            uf_[ra] = rb;
    }

    std::size_t newClass(const std::string& base, bool open, double pop, std::size_t ref,
                         const Dist& arrival = Dist::disabled_dist()) {
        classes_.push_back(ClassRec{unique(usedClass_, base), open, pop, ref, arrival});
        return classes_.size() - 1;
    }

    std::size_t newTransition(const std::string& base) {
        trans_.push_back(TransRec{unique(usedNode_, base), std::vector<Mode>()});
        return trans_.size() - 1;
    }

    /** dist == nullptr is an immediate mode; a timed mode is infinite-server. */
    void addMode(std::size_t ti, const std::vector<Arc>& ins, const std::vector<Arc>& outs, const Dist* dist,
                 const T& weight, bool hasPs = false, Key ps = Key(0, 0)) {
        TransRec& tr = trans_[ti];
        Mode md;
        md.name = tr.modes.empty() ? tr.name : tr.name + "_" + std::to_string(tr.modes.size() + 1);
        md.ins = ins;
        md.outs = outs;
        md.immediate = dist == nullptr;
        md.dist = dist == nullptr ? Dist::disabled_dist() : *dist;
        md.weight = weight;
        md.hasPs = hasPs;
        md.ps = ps;
        md.k = 0;
        tr.modes.push_back(md);
    }

    /** Token tok at src takes one of the options; a single certain option without side outputs is a merge. */
    void choice(const std::string& tbase, std::size_t src, std::size_t tok, const std::vector<Opt>& options) {
        std::vector<Opt> opts;
        for (const Opt& o : options)
            if (dbl(o.w) > tol()) opts.push_back(o);
        if (opts.empty()) return;
        if (opts.size() == 1 && opts[0].outs.size() == 1 && opts[0].outs[0].cls == tok &&
            opts[0].outs[0].place != SINK) {
            alias(src, opts[0].outs[0].place);
            return;
        }
        const std::size_t ti = newTransition(tbase);
        for (const Opt& o : opts) addMode(ti, std::vector<Arc>(1, Arc(src, tok)), o.outs, nullptr, o.w);
    }

    // ------------------------------------------------------------- resources

    Res cpuOf(const Key& hkey) {
        typename std::map<Key, Res>::const_iterator it = cpu_.find(hkey);
        if (it != cpu_.end()) return it->second;
        const std::size_t h = hkey.first, m = hkey.second;
        const double c = imult(h) * poolFactor(h);
        const std::size_t fr = newPlace(suffixed(nm(h) + "_free", m), true);
        const std::size_t bz = newPlace(suffixed(nm(h) + "_busy", m), true);
        const std::size_t cls = newClass(suffixed(nm(h) + "_cpu", m), false, c, fr);
        marking_.push_back(Marking{fr, cls, c});
        const Res r{cls, fr, bz, c};
        cpu_[hkey] = r;
        return r;
    }

    bool hasPool(std::size_t tidx) const {
        return !(tidx < l_.isref.size() && l_.isref[tidx]) && mult(tidx) < 1e9 &&
               sched(tidx) != lang::SchedStrategy::INF;
    }

    Res thrOf(const Key& tkey) {
        std::map<Key, std::size_t>::const_iterator it = thrIdx_.find(tkey);
        if (it != thrIdx_.end()) return thr_[it->second].second;
        const std::size_t t = tkey.first, m = tkey.second;
        const double c = imult(t) * poolFactor(t);
        const std::size_t fr = newPlace(suffixed(nm(t) + "_free", m), true);
        const std::size_t bz = newPlace(suffixed(nm(t) + "_busy", m), true);
        const std::size_t cls = newClass(suffixed(nm(t) + "_thread", m), false, c, fr);
        marking_.push_back(Marking{fr, cls, c});
        const Res r{cls, fr, bz, c};
        thrIdx_[tkey] = thr_.size();
        thr_.push_back(std::make_pair(tkey, r));
        return r;
    }

    std::size_t ph2Of(const Key& tkey, std::size_t refPlace) {
        std::map<Key, std::size_t>::const_iterator it = ph2cls_.find(tkey);
        if (it != ph2cls_.end()) return it->second;
        const std::size_t c = newClass(suffixed(nm(tkey.first) + "_ph2", tkey.second), false, 0.0, refPlace);
        ph2cls_[tkey] = c;
        return c;
    }

    void demandSeg(std::size_t aidx, std::size_t tidx, std::size_t trep, std::size_t tok, std::size_t cur,
                   std::size_t nxt, const Dist& dist) {
        const T one = num_traits<T>::from_int(1);
        const Key hkey = hostKey(tidx, trep);
        const std::size_t h = hkey.first;
        const lang::SchedStrategy s = sched(h);
        const std::string aname = suffixed(nm(aidx), trep);
        if (mult(h) >= 1e9 || s == lang::SchedStrategy::INF) {
            const std::size_t ti = newTransition(aname + "_run");
            addMode(ti, std::vector<Arc>(1, Arc(cur, tok)), std::vector<Arc>(1, Arc(nxt, tok)), &dist, one);
            runPos_[hkey].push_back(std::make_pair(cur, tok));
        } else if (s == lang::SchedStrategy::PS) {
            if (!psPhaseType(dist.type) || dist.D0.rows() == 0 || dist.D1.rows() != dist.D0.rows())
                refuse("PSNonPhaseType", "activity " + nm(aidx) + " has a " + lang::process_to_text(dist.type) +
                                             " host demand on PS processor " + nm(h) +
                                             "; only phase-type demands (Exp, Erlang, HyperExp, PH, APH, Coxian, "
                                             "Cox2) have an exact image in the net, fit one first (e.g. "
                                             "APH.fitMeanAndSCV).");
            const Matrix<T>& S = dist.D0;
            const Matrix<T>& D1 = dist.D1;
            const std::size_t K = S.rows();
            std::vector<std::size_t>& pm = psModes_[hkey];
            psPos_[hkey];
            if (K == 1) {
                // One phase: the run mode itself, scaled by min(1, c/n).
                const Dist d1 = dist.type == lang::ProcessType::EXP ? dist : Dist::exp_rate(-S(0, 0));
                const std::size_t ti = newTransition(aname + "_run");
                addMode(ti, std::vector<Arc>(1, Arc(cur, tok)), std::vector<Arc>(1, Arc(nxt, tok)), &d1, one, true,
                        hkey);
                psPos_[hkey].push_back(std::make_pair(cur, tok));
                pm.push_back(ti);
                runPos_[hkey].push_back(std::make_pair(cur, tok));
                return;
            }
            // Phase-type demand (alpha, S): one place per phase, entered by alpha
            // through immediate modes, and one exponential mode per phase move and
            // per exit, each scaled by min(1, c/n) with n counted over every phase
            // place of the processor. Each job's phase then advances at rate
            // S(j,k)*min(1,c/n), which is the PS queue with phase-type service.
            // A renewal PH has D1 = s alpha, so alpha is the row of D1 with the
            // largest exit rate s_j, divided by s_j.
            std::vector<T> ext(K, num_traits<T>::from_int(0));
            std::size_t jmax = 0;
            for (std::size_t j = 0; j < K; ++j) {
                for (std::size_t k = 0; k < K; ++k) ext[j] = ext[j] - S(j, k);
                if (dbl(ext[j]) > dbl(ext[jmax])) jmax = j;
            }
            std::vector<std::size_t> ph(K);
            for (std::size_t k = 0; k < K; ++k) ph[k] = newPlace(aname + "_ph" + std::to_string(k + 1));
            std::vector<Opt> opts;
            double asum = 0.0;
            for (std::size_t k = 0; k < K; ++k) {
                const T a = D1(jmax, k) / ext[jmax];
                asum += dbl(a);
                opts.push_back(Opt{a, std::vector<Arc>(1, Arc(ph[k], tok))});
            }
            if (1.0 - asum > tol())
                opts.push_back(Opt{one - num_traits<T>::from_double(asum), std::vector<Arc>(1, Arc(nxt, tok))});
            choice(aname + "_start", cur, tok, opts);
            for (std::size_t j = 0; j < K; ++j) {
                const std::size_t ti = newTransition(aname + "_run" + std::to_string(j + 1));
                for (std::size_t k = 0; k < K; ++k) {
                    if (k != j && dbl(S(j, k)) > tol()) {
                        const Dist dk = Dist::exp_rate(S(j, k));
                        addMode(ti, std::vector<Arc>(1, Arc(ph[j], tok)), std::vector<Arc>(1, Arc(ph[k], tok)), &dk,
                                one, true, hkey);
                    }
                }
                if (dbl(ext[j]) > tol()) {
                    const Dist dx = Dist::exp_rate(ext[j]);
                    addMode(ti, std::vector<Arc>(1, Arc(ph[j], tok)), std::vector<Arc>(1, Arc(nxt, tok)), &dx, one,
                            true, hkey);
                }
                pm.push_back(ti);
            }
            for (std::size_t k = 0; k < K; ++k) {
                psPos_[hkey].push_back(std::make_pair(ph[k], tok));
                runPos_[hkey].push_back(std::make_pair(ph[k], tok));
            }
        } else {
            const Res r = cpuOf(hkey);
            const std::size_t srv = newPlace(aname + "_srv");
            const std::size_t tg = newTransition(aname + "_get");
            std::vector<Arc> gi, go;
            gi.push_back(Arc(cur, tok));
            gi.push_back(Arc(r.free, r.cls));
            go.push_back(Arc(srv, tok));
            go.push_back(Arc(r.busy, r.cls));
            addMode(tg, gi, go, nullptr, one);
            const std::size_t tr = newTransition(aname + "_run");
            std::vector<Arc> ri, ro;
            ri.push_back(Arc(srv, tok));
            ri.push_back(Arc(r.busy, r.cls));
            ro.push_back(Arc(nxt, tok));
            ro.push_back(Arc(r.free, r.cls));
            addMode(tr, ri, ro, &dist, one);
        }
    }

    // ---------------------------------------------------------- entry copies

    /**
     * Copy of the subgraph of entry eidx (replica trep of its task) walked by token class tok, which goes to
     * ret at the reply: a place, SINK, or NOPL to destroy it. Returns the request place, or NOPL.
     */
    std::size_t expandEntry(std::size_t eidx, std::size_t trep, std::size_t tok, std::size_t ret) {
        const Key key(eidx, trep);
        if (std::find(entryStack_.begin(), entryStack_.end(), key) != entryStack_.end()) {
            warn("recursive call cycle at entry " + nm(eidx) + " truncated.");
            return NOPL;
        }
        Ctx c;
        if (eidx < l_.actsof.size()) c.localActs = l_.actsof[eidx];
        std::size_t bound = NOPL;
        for (std::size_t a : c.localActs)
            if (dbl(l_.graph.get(eidx, a)) != 0.0) {
                bound = a;
                break;
            }
        if (bound == NOPL) return NOPL;
        entryStack_.push_back(key);
        c.eidx = eidx;
        c.trep = trep;
        c.tok = tok;
        c.ret = ret;
        c.tidx = parent(eidx);
        c.tkey = Key(c.tidx, trep);
        c.ename = suffixed(nm(eidx), trep);
        c.fwdDone = false;
        const std::size_t req = newPlace(c.ename + "_req");
        entryMap_.add(trep == 0 ? nm(eidx) : c.ename, req, tok);
        c.pool = hasPool(c.tidx);
        if (c.pool) c.poolRes = thrOf(c.tkey);
        const std::size_t start = walk(c, bound, 1, NOPL);
        if (c.pool) {
            const std::size_t ti = newTransition(c.ename + "_acq");
            std::vector<Arc> ins, outs;
            ins.push_back(Arc(req, tok));
            ins.push_back(Arc(c.poolRes.free, c.poolRes.cls));
            outs.push_back(Arc(start, tok));
            outs.push_back(Arc(c.poolRes.busy, c.poolRes.cls));
            addMode(ti, ins, outs, nullptr, num_traits<T>::from_int(1));
        } else {
            alias(req, start);
        }
        entryStack_.pop_back();
        return req;
    }

    bool repliesHere(const Ctx& c, std::size_t aidx) const { return replies_.count(Key(aidx, c.eidx)) > 0; }

    std::size_t tokOf(Ctx& c, int phase, std::size_t refPlace) {
        if (phase == 1) return c.tok;
        return c.pool ? c.poolRes.cls : ph2Of(c.tkey, refPlace);
    }

    const std::vector<std::pair<T, std::size_t> >& forwards(Ctx& c) {
        if (!c.fwdDone) {
            std::vector<std::pair<T, std::size_t> > opts;
            const std::vector<std::pair<std::size_t, T> > rows = forwardingOf(c.eidx);
            for (std::size_t i = 0; i < rows.size(); ++i) {
                const std::size_t target = rows[i].first;
                const std::vector<std::size_t> reps = targetReplicas(c.tidx, c.trep, parent(target));
                for (std::size_t m : reps) {
                    const std::size_t r2 = expandEntry(target, m, c.tok, c.ret);
                    if (r2 != NOPL) opts.push_back(std::make_pair(T(rows[i].second / tnum(double(reps.size()))), r2));
                }
            }
            c.fwd = opts;
            c.fwdDone = true;
        }
        return c.fwd;
    }

    /** Reply of the token at x; d2 is the phase-2 place, or NOPL. */
    void emitReply(Ctx& c, const std::string& aname, std::size_t x, std::size_t d2) {
        const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
        std::vector<Arc> ins(1, Arc(x, c.tok));
        std::vector<Arc> tail;
        if (c.pool) {
            ins.push_back(Arc(c.poolRes.busy, c.poolRes.cls));
            tail.push_back(Arc(d2 != NOPL ? d2 : c.poolRes.free, c.poolRes.cls));
        } else if (d2 != NOPL) {
            tail.push_back(Arc(d2, ph2Of(c.tkey, d2)));
        }
        const std::vector<std::pair<T, std::size_t> > fw = forwards(c);
        T pf = zero;
        for (std::size_t i = 0; i < fw.size(); ++i) pf = T(pf + fw[i].first);
        std::vector<Opt> own;
        {
            T w0 = T(one - pf);
            if (dbl(w0) < 0.0) w0 = zero;
            Opt o;
            o.w = w0;
            if (c.ret != NOPL) o.outs.push_back(Arc(c.ret, c.tok));
            o.outs.insert(o.outs.end(), tail.begin(), tail.end());
            own.push_back(o);
        }
        for (std::size_t i = 0; i < fw.size(); ++i) {
            Opt o;
            o.w = fw[i].first;
            o.outs.push_back(Arc(fw[i].second, c.tok));
            o.outs.insert(o.outs.end(), tail.begin(), tail.end());
            own.push_back(o);
        }
        std::vector<Opt> kept;
        for (const Opt& o : own)
            if (dbl(o.w) > tol()) kept.push_back(o);
        if (kept.size() == 1 && ins.size() == 1 && c.ret != NOPL && c.ret != SINK && tail.empty()) {
            alias(x, c.ret);
            return;
        }
        const std::size_t ti = newTransition(aname + "_reply");
        for (const Opt& o : kept) addMode(ti, ins, o.outs, nullptr, o.w);
    }

    void emitEnd(Ctx& c, const std::string& aname, std::size_t x, std::size_t phaseTok) {
        if (c.pool) {
            alias(x, c.poolRes.free);
        } else {
            const std::size_t ti = newTransition(aname + "_end");
            addMode(ti, std::vector<Arc>(1, Arc(x, phaseTok)), std::vector<Arc>(), nullptr,
                    num_traits<T>::from_int(1));
        }
    }

    void body(Ctx& c, std::size_t aidx, std::size_t t, std::size_t cur, std::size_t out) {
        const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
        const std::string aname = suffixed(nm(aidx), c.trep);
        std::vector<Seg> segs;
        if (aidx < l_.hostdem.size() && timed(l_.hostdem[aidx])) {
            Seg s;
            s.kind = 0;
            s.d = l_.hostdem[aidx];
            s.k = 0;
            segs.push_back(s);
        }
        if (aidx < l_.actthink.size() && timed(l_.actthink[aidx])) {
            Seg s;
            s.kind = 1;
            s.d = l_.actthink[aidx];
            s.k = 0;
            segs.push_back(s);
        }
        const std::vector<Stage> stages = callStages(aidx);
        for (std::size_t k = 0; k < stages.size(); ++k) {
            Seg s;
            s.kind = 2;
            s.k = k + 1;
            s.st = stages[k];
            segs.push_back(s);
        }
        if (segs.empty()) {
            alias(cur, out);
            return;
        }
        for (std::size_t i = 0; i < segs.size(); ++i) {
            const Seg& sg = segs[i];
            const std::size_t nxt = i + 1 == segs.size() ? out : newPlace(aname + "_s" + std::to_string(i + 1));
            if (sg.kind == 0) {
                demandSeg(aidx, c.tidx, c.trep, t, cur, nxt, sg.d);
            } else if (sg.kind == 1) {
                const std::size_t ti = newTransition(aname + "_think");
                addMode(ti, std::vector<Arc>(1, Arc(cur, t)), std::vector<Arc>(1, Arc(nxt, t)), &sg.d, one);
            } else {
                const std::string ks = std::to_string(sg.k);
                const std::size_t target = sg.st.target;
                const std::vector<std::size_t> reps = targetReplicas(c.tidx, c.trep, parent(target));
                const T share = T(sg.st.prob / tnum(double(reps.size())));
                std::vector<Opt> opts;
                for (std::size_t m : reps) {
                    if (sg.st.isasync) {
                        const std::size_t acls = newClass(aname + "_async" + ks, false, 0.0, NOPL);
                        const std::size_t r2 = expandEntry(target, m, acls, NOPL);
                        if (r2 == NOPL) {
                            classes_[acls].ref = nxt;
                            continue;
                        }
                        classes_[acls].ref = r2;
                        Opt o;
                        o.w = share;
                        o.outs.push_back(Arc(nxt, t));
                        o.outs.push_back(Arc(r2, acls));
                        opts.push_back(o);
                    } else {
                        const std::size_t r2 = expandEntry(target, m, t, nxt);
                        if (r2 == NOPL) continue;
                        Opt o;
                        o.w = share;
                        o.outs.push_back(Arc(r2, t));
                        opts.push_back(o);
                    }
                }
                if (opts.empty()) {
                    alias(cur, nxt);
                } else {
                    T sum = zero;
                    for (const Opt& o : opts) sum = T(sum + o.w);
                    const T pin = T(one - sum);
                    if (dbl(pin) > tol()) {
                        Opt o;
                        o.w = pin;
                        o.outs.push_back(Arc(nxt, t));
                        opts.push_back(o);
                    }
                    choice(aname + "_call" + ks, cur, t, opts);
                }
            }
            cur = nxt;
        }
    }

    std::vector<std::size_t> localSucc(const Ctx& c, std::size_t aidx) const {
        std::vector<std::size_t> out;
        for (std::size_t s : c.localActs)
            if (dbl(l_.graph.get(aidx, s)) != 0.0) out.push_back(s);
        return out;
    }

    std::size_t walk(Ctx& c, std::size_t aidx, int phase, std::size_t refPlace) {
        const std::pair<std::size_t, int> k(aidx, phase);
        std::map<std::pair<std::size_t, int>, std::size_t>::const_iterator vit = c.visited.find(k);
        if (vit != c.visited.end()) return vit->second;
        const std::string aname = suffixed(nm(aidx), c.trep);
        const std::size_t inP = newPlace(aname);
        c.visited[k] = inP;
        const std::size_t t = tokOf(c, phase, refPlace == NOPL ? inP : refPlace);
        actMap_.add(c.trep == 0 ? nm(aidx) : aname, inP, t);
        const std::size_t out = newPlace(aname + "_out");
        body(c, aidx, t, inP, out);
        const std::vector<std::size_t> succ = localSucc(c, aidx);
        if (phase == 1 && (repliesHere(c, aidx) || succ.empty())) {
            if (!c.forkStack.empty() && succ.empty())
                refuse("Structure", "activity " + nm(aidx) + " ends an AND-fork branch without an AND-join.");
            if (!succ.empty()) {
                const std::size_t d2 = newPlace(aname + "_ph2");
                emitReply(c, aname, out, d2);
                dispatch(c, aidx, succ, d2, 2);
            } else {
                emitReply(c, aname, out, NOPL);
            }
            return inP;
        }
        if (succ.empty()) {
            if (!c.forkStack.empty())
                refuse("Structure", "activity " + nm(aidx) + " ends an AND-fork branch without an AND-join.");
            emitEnd(c, aname, out, t);
            return inP;
        }
        dispatch(c, aidx, succ, out, phase);
        return inP;
    }

    std::size_t joinIndex(const Ctx& c, std::size_t j) const {
        for (std::size_t i = 0; i < c.joins.size(); ++i)
            if (c.joins[i].j == j) return i;
        return NOPL;
    }

    void dispatch(Ctx& c, std::size_t aidx, const std::vector<std::size_t>& succ, std::size_t d, int phase) {
        const T one = num_traits<T>::from_int(1);
        const std::string aname = suffixed(nm(aidx), c.trep);
        const std::size_t t = tokOf(c, phase, d);
        if (isAndJoinPre(aidx)) {
            const std::size_t j = succ[0];
            if (c.forkStack.empty()) {
                warn("AND-join at " + nm(j) + " has no enclosing AND-fork; branches are serialised.");
                alias(d, walk(c, j, phase, NOPL));
                return;
            }
            std::size_t ri = joinIndex(c, j);
            if (ri == NOPL) {
                c.joins.push_back(JoinRec{j, c.forkStack.back(), std::vector<JoinIn>(), false});
                ri = c.joins.size() - 1;
            } else if (c.joins[ri].owner != c.forkStack.back()) {
                refuse("Structure", "AND-join at " + nm(j) + " merges branches of different AND-forks.");
            }
            std::size_t place = NOPL;
            for (const JoinIn& in : c.joins[ri].inputs)
                if (in.aidx == aidx) place = in.place;
            if (place == NOPL) {
                place = newPlace(suffixed(nm(j), c.trep) + "_join" + std::to_string(c.joins[ri].inputs.size() + 1));
                c.joins[ri].inputs.push_back(JoinIn{aidx, place, t, phase});
            }
            alias(d, place);
            return;
        }
        if (isAndFork(succ)) {
            c.forkStack.push_back(aidx);
            std::vector<Arc> outs;
            for (std::size_t s : succ) outs.push_back(Arc(walk(c, s, phase, d), t));
            c.forkStack.pop_back();
            const std::size_t ti = newTransition(aname + "_fork");
            addMode(ti, std::vector<Arc>(1, Arc(d, t)), outs, nullptr, one);
            std::vector<std::size_t> owned;
            for (const JoinRec& r : c.joins)
                if (r.owner == aidx && !r.done) owned.push_back(r.j);
            for (std::size_t j : owned) finishJoin(c, j);
            return;
        }
        std::vector<std::pair<T, std::size_t> > opts;
        for (std::size_t s : succ) {
            const T w = l_.graph.get(aidx, s);
            if (dbl(w) > 0.0) opts.push_back(std::make_pair(w, s));
        }
        if (opts.size() == 1) {
            alias(d, walk(c, opts[0].second, phase, d));
            return;
        }
        const std::size_t ti = newTransition(aname + "_or");
        for (std::size_t i = 0; i < opts.size(); ++i) {
            const std::size_t p = walk(c, opts[i].second, phase, d);
            addMode(ti, std::vector<Arc>(1, Arc(d, t)), std::vector<Arc>(1, Arc(p, t)), nullptr, opts[i].first);
        }
    }

    void finishJoin(Ctx& c, std::size_t j) {
        const std::size_t ri = joinIndex(c, j);
        c.joins[ri].done = true;
        const std::size_t nb = countAndJoinBranches(j);
        const std::vector<JoinIn> inputs = c.joins[ri].inputs;
        if (inputs.size() != nb)
            refuse("Structure", "AND-join at " + nm(j) + " is reached by " + std::to_string(inputs.size()) +
                                    " of its " + std::to_string(nb) + " branches.");
        std::vector<Arc> ins;
        std::size_t n2 = 0;
        for (const JoinIn& in : inputs) {
            ins.push_back(Arc(in.place, in.cls));
            if (in.phase == 2) ++n2;
        }
        if (n2 > 1)
            refuse("Structure", "more than one branch of the AND-fork closed at " + nm(j) + " replies.");
        const int phase = n2 > 0 ? 2 : 1;
        std::size_t ref = NOPL;
        for (const JoinIn& in : inputs)
            if (in.phase == phase) {
                ref = in.place;
                break;
            }
        const std::size_t inJ = walk(c, j, phase, ref);
        const std::size_t ti = newTransition(suffixed(nm(j), c.trep) + "_join");
        const std::size_t tk = tokOf(c, phase, ref);
        addMode(ti, ins, std::vector<Arc>(1, Arc(inJ, tk)), nullptr, num_traits<T>::from_int(1));
    }

    // ------------------------------------------------- reference tasks, open

    void build() {
        const T one = num_traits<T>::from_int(1);
        for (std::size_t refT : refTasks_) {
            for (std::size_t rep = 0; rep < nrep(refT); ++rep) {
                const std::string tn = suffixed(nm(refT), rep);
                const std::size_t tp = newPlace(tn + "_think", true);
                const double pop = imult(refT) * poolFactor(refT);
                const std::size_t cls = newClass(tn, false, pop, tp);
                marking_.push_back(Marking{tp, cls, pop});
                thinkPlace_.push_back(std::make_pair(Key(refT, rep), tp));
                std::vector<std::size_t> reqs;
                if (refT < l_.entriesof.size())
                    for (std::size_t eidx : l_.entriesof[refT]) {
                        const std::size_t r = expandEntry(eidx, rep, cls, tp);
                        if (r != NOPL) reqs.push_back(r);
                    }
                if (reqs.empty()) continue;
                std::size_t post = tp;
                if (refT < l_.think.size() && timed(l_.think[refT])) {
                    post = newPlace(tn + "_ready");
                    const std::size_t tt = newTransition(tn + "_thinking");
                    addMode(tt, std::vector<Arc>(1, Arc(tp, cls)), std::vector<Arc>(1, Arc(post, cls)), &l_.think[refT],
                            one);
                }
                if (reqs.size() == 1) {
                    alias(post, reqs[0]);
                } else {
                    const std::size_t tc = newTransition(tn + "_entry");
                    for (std::size_t r : reqs)
                        addMode(tc, std::vector<Arc>(1, Arc(post, cls)), std::vector<Arc>(1, Arc(r, cls)), nullptr, one);
                }
            }
        }

        for (std::size_t eidx : openEntries_) {
            for (std::size_t rep = 0; rep < nrep(parent(eidx)); ++rep) {
                const std::size_t cls = newClass(suffixed(nm(eidx) + "_arrival", rep), true, 0.0, NOPL, l_.arrival[eidx]);
                const std::size_t r = expandEntry(eidx, rep, cls, SINK);
                if (r == NOPL) {
                    warn("open arrival entry " + nm(eidx) + " has no bound activity; ignored.");
                    continue;
                }
                classes_[cls].ref = r;
                openSrc_.push_back(std::make_pair(cls, r));
            }
        }

        // PS run modes read the jobs at every run place of their processor through never-binding inhibitor arcs,
        // so the rate function sees them in all codebases.
        // 1e9, not MaxInt: the JAR's Matrix.set(int) reads Integer.MAX_VALUE as +Inf, so a MaxInt threshold is
        // "no arc" there and the net reloaded from JSON loses its reads.
        const double big = 1e9;
        for (std::size_t ti = 0; ti < trans_.size(); ++ti)
            for (std::size_t mi = 0; mi < trans_[ti].modes.size(); ++mi) {
                Mode& md = trans_[ti].modes[mi];
                if (!md.hasPs) continue;
                const std::size_t ownP = find(md.ins[0].place), ownC = md.ins[0].cls;
                md.inh.clear();
                const std::vector<std::pair<std::size_t, std::size_t> >& cells = psPos_[md.ps];
                for (std::size_t q = 0; q < cells.size(); ++q)
                    if (!(find(cells[q].first) == ownP && cells[q].second == ownC))
                        md.inh.push_back(Arc(cells[q].first, cells[q].second, big));
            }
    }

    // -------------------------------------------------------------- emission

    std::string placeName(std::size_t p) { return p == SINK ? std::string("Sink") : places_[find(p)].name; }

    std::vector<Lqn2PnCell> cellsOf(const std::vector<std::pair<std::size_t, std::size_t> >& lst) {
        std::vector<Lqn2PnCell> out;
        for (std::size_t i = 0; i < lst.size(); ++i) {
            Lqn2PnCell cell{placeName(lst[i].first), classes_[lst[i].second].name};
            bool seen = false;
            for (const Lqn2PnCell& o : out)
                if (o.place == cell.place && o.cls == cell.cls) seen = true;
            if (!seen) out.push_back(cell);
        }
        return out;
    }

    qn::Network<T> emit() {
        const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
        qn::Network<T> net(name_ + "-PN");
        std::set<std::size_t> used;
        bool needsSink = false;
        for (std::size_t ti = 0; ti < trans_.size(); ++ti)
            for (const Mode& md : trans_[ti].modes) {
                for (const Arc& a : md.ins)
                    if (a.place != SINK) used.insert(find(a.place));
                for (const Arc& a : md.outs) {
                    if (a.place != SINK)
                        used.insert(find(a.place));
                    else
                        needsSink = true;
                }
                for (const Arc& a : md.inh)
                    if (a.place != SINK) used.insert(find(a.place));
            }
        for (const ClassRec& c : classes_)
            if (c.ref != NOPL) used.insert(find(c.ref));
        for (const Marking& m : marking_) used.insert(find(m.place));

        const std::size_t src = openSrc_.empty() ? 0 : net.add_source("Source");
        const std::size_t snk = (needsSink || !openSrc_.empty()) ? net.add_sink("Sink") : 0;
        std::map<std::size_t, std::size_t> pnode;
        for (std::size_t p : used) pnode[p] = net.add_place(places_[p].name);
        std::vector<std::size_t> tnode(trans_.size(), 0);
        for (std::size_t ti = 0; ti < trans_.size(); ++ti)
            if (!trans_[ti].modes.empty()) tnode[ti] = net.add_transition(trans_[ti].name);

        std::vector<std::size_t> cobj;
        for (const ClassRec& c : classes_) {
            if (c.open) {
                const std::size_t k = net.add_open_class(c.name, 0);
                net.set_arrival(src, k, c.arrival);
                cobj.push_back(k);
            } else {
                if (c.ref == NOPL)
                    throw InternalError(ErrorKind{"Invariant"},
                                        "LQN2PN: internal error, closed class " + c.name + " has no reference place.");
                cobj.push_back(net.add_closed_class(c.name, std::trunc(c.pop), nodeOf(pnode, snk, c.ref), 0));
            }
        }

        qn::RoutingMatrix<T> R = net.init_routing_matrix();
        for (std::size_t ti = 0; ti < trans_.size(); ++ti) {
            if (trans_[ti].modes.empty()) continue;
            const std::size_t tr = tnode[ti];
            for (Mode& md : trans_[ti].modes) {
                const std::size_t k = net.add_mode(tr, md.name);
                if (md.immediate) {
                    net.set_mode_timing(tr, k, lang::TimingStrategy::IMMEDIATE);
                    net.set_firing_weight(tr, k, md.weight);
                } else {
                    net.set_mode_distribution(tr, k, md.dist);
                    net.set_mode_servers(tr, k, lang::GlobalConstants::MaxInt);
                }
                for (const Arc& a : md.ins) {
                    const std::size_t pn = nodeOf(pnode, snk, a.place);
                    net.set_enabling_conditions(tr, k, cobj[a.cls], pn, tnum(a.n));
                    R.set(cobj[a.cls], cobj[a.cls], pn, tr, one);
                }
                for (const Arc& a : md.outs) {
                    const std::size_t pn = nodeOf(pnode, snk, a.place);
                    net.set_firing_outcome(tr, k, cobj[a.cls], pn, tnum(a.n));
                    R.set(cobj[a.cls], cobj[a.cls], tr, pn, one);
                }
                for (const Arc& a : md.inh)
                    net.set_inhibiting_conditions(tr, k, cobj[a.cls], nodeOf(pnode, snk, a.place), tnum(a.n));
                md.k = k;
            }
        }
        for (std::size_t i = 0; i < openSrc_.size(); ++i)
            R.set(cobj[openSrc_[i].first], cobj[openSrc_[i].first], src, nodeOf(pnode, snk, openSrc_[i].second), one);
        net.link(R);

        // Rate functions need node and class indices, fixed once the net is linked.
        const std::size_t K = net.raw_struct().classes.size();
        for (typename std::map<Key, std::vector<std::size_t> >::const_iterator it = psModes_.begin();
             it != psModes_.end(); ++it) {
            if (cpu_.count(it->first)) continue;
            const std::size_t h = it->first.first;
            const double cap = imult(h) * poolFactor(h);
            std::set<std::pair<std::size_t, std::size_t> > cells;
            const std::vector<std::pair<std::size_t, std::size_t> >& pos = psPos_[it->first];
            for (std::size_t q = 0; q < pos.size(); ++q)
                cells.insert(std::make_pair(nodeOf(pnode, snk, pos[q].first), cobj[pos[q].second]));
            std::vector<std::size_t> flat;
            for (const std::pair<std::size_t, std::size_t>& ce : cells) flat.push_back((ce.first - 1) * K + (ce.second - 1));
            const std::function<T(const std::vector<T>&)> g = [flat, cap](const std::vector<T>& mk) -> T {
                T n = num_traits<T>::from_int(0);
                for (std::size_t q = 0; q < flat.size(); ++q) n = T(n + mk[flat[q]]);
                if (num_traits<T>::to_double(n) <= cap) return num_traits<T>::from_int(1);
                return T(num_traits<T>::from_double(cap) / n);
            };
            for (std::size_t ti : it->second)
                for (const Mode& md : trans_[ti].modes) net.set_mode_firing_dependence(tnode[ti], md.k, g);
        }

        for (std::map<std::size_t, std::size_t>::const_iterator it = pnode.begin(); it != pnode.end(); ++it) {
            std::vector<T> st(K, zero);
            for (const Marking& m : marking_)
                if (find(m.place) == it->first) st[cobj[m.cls] - 1] = T(st[cobj[m.cls] - 1] + tnum(std::trunc(m.v)));
            net.set_initial_marking(it->second, st);
        }

        if (map_ != nullptr) fillMap();
        return net;
    }

    std::size_t nodeOf(const std::map<std::size_t, std::size_t>& pnode, std::size_t snk, std::size_t p) {
        if (p == SINK) return snk;
        return pnode.at(find(p));
    }

    void fillMap() {
        Lqn2PnMap& mp = *map_;
        mp = Lqn2PnMap();
        for (std::size_t h = 1; h <= l_.nhosts; ++h)
            for (std::size_t m = 0; m < nrep(h); ++m) {
                const Key hkey(h, m);
                Lqn2PnProcessor pr;
                pr.name = suffixed(nm(h), m);
                pr.sched = schedName(sched(h));
                typename std::map<Key, Res>::const_iterator ci = cpu_.find(hkey);
                if (ci != cpu_.end()) {
                    pr.mult = ci->second.mult;
                    pr.busy.push_back(Lqn2PnCell{placeName(ci->second.busy), classes_[ci->second.cls].name});
                    mp.processors.push_back(pr);
                } else if (runPos_.count(hkey)) {
                    const double mm = mult(h) * poolFactor(h);
                    pr.mult = mm >= 1e9 ? std::numeric_limits<double>::infinity() : mm;
                    pr.run = cellsOf(runPos_[hkey]);
                    mp.processors.push_back(pr);
                }
            }
        std::map<std::string, std::size_t> tpos;
        for (std::size_t i = 0; i < thr_.size(); ++i) {
            const Key& tk = thr_[i].first;
            const Res& r = thr_[i].second;
            Lqn2PnTask tsk;
            tsk.name = suffixed(nm(tk.first), tk.second);
            tsk.mult = r.mult;
            tsk.has_pool = true;
            tsk.free = Lqn2PnCell{placeName(r.free), classes_[r.cls].name};
            tsk.busy = Lqn2PnCell{placeName(r.busy), classes_[r.cls].name};
            upsertTask(mp, tpos, tsk);
        }
        for (std::size_t i = 0; i < thinkPlace_.size(); ++i) {
            const std::size_t t = thinkPlace_[i].first.first, m = thinkPlace_[i].first.second;
            Lqn2PnTask tsk;
            tsk.name = suffixed(nm(t), m);
            tsk.mult = imult(t) * poolFactor(t);
            tsk.is_ref = true;
            tsk.think = Lqn2PnCell{placeName(thinkPlace_[i].second), suffixed(nm(t), m)};
            upsertTask(mp, tpos, tsk);
        }
        for (std::size_t i = 0; i < entryMap_.rows.size(); ++i)
            mp.entries.push_back(Lqn2PnElement{entryMap_.rows[i].first, cellsOf(entryMap_.rows[i].second)});
        for (std::size_t i = 0; i < actMap_.rows.size(); ++i)
            mp.activities.push_back(Lqn2PnElement{actMap_.rows[i].first, cellsOf(actMap_.rows[i].second)});
    }

    /** A dict assignment: a repeated key keeps its position and takes the new value. */
    static void upsertTask(Lqn2PnMap& mp, std::map<std::string, std::size_t>& tpos, const Lqn2PnTask& tsk) {
        std::map<std::string, std::size_t>::const_iterator it = tpos.find(tsk.name);
        if (it == tpos.end()) {
            tpos[tsk.name] = mp.tasks.size();
            mp.tasks.push_back(tsk);
        } else {
            mp.tasks[it->second] = tsk;
        }
    }
};

}  // namespace detail

/**
 * Port of Python `LQN2PN(lqn, replication, return_map)` and MATLAB `LQN2PN`: convert a layered network into a
 * Petri net (Place and Transition nodes, a GSPN) that keeps every layer at once.
 *
 * @param lqn          the layered model, from lqn::LqnBuilder::model() or lqn::read_lqnx_model
 * @param replication  'auto' (default), 'materialize' or 'pool', as in LQN2QN
 * @param name         the layered model's name; the network is called `<name>-PN`
 * @param warnings     when non-null, the warnings are appended here instead of being printed to stderr
 * @param map          when non-null, filled with the places and classes to read each LQN element from
 * @return             the Petri net, routed, with its initial marking set
 */
template <class T>
qn::Network<T> lqn2pn(const lqn::LqnModel<T>& lqn, const std::string& replication = "auto",
                      const std::string& name = "model", std::vector<std::string>* warnings = nullptr,
                      Lqn2PnMap* map = nullptr) {
    const lqn::LqnStruct<T> l = lqn::lqn_finalize(lqn);
    const std::set<std::pair<std::size_t, std::size_t> > replies = detail::lqn2qn_replies(lqn, l);
    detail::Lqn2Pn<T> conv(l, replies, replication, name, warnings, map);
    return conv.run();
}

/**
 * LQN2PN over an already flattened LqnStruct.
 *
 * The struct carries no replygraph, so only the IMPLICIT replies (leaf activities) are known here; a model with
 * an explicit reply on a non-leaf activity (phase 2) must use the LqnModel overload.
 */
template <class T>
qn::Network<T> lqn2pn(const lqn::LqnStruct<T>& lsn, const std::string& replication = "auto",
                      const std::string& name = "model", std::vector<std::string>* warnings = nullptr,
                      Lqn2PnMap* map = nullptr) {
    const std::set<std::pair<std::size_t, std::size_t> > replies = detail::lqn2qn_replies(lqn::LqnModel<T>(), lsn);
    detail::Lqn2Pn<T> conv(lsn, replies, replication, name, warnings, map);
    return conv.run();
}

}  // namespace io
}  // namespace line

#endif  // LINE_IO_LQN2PN_H
