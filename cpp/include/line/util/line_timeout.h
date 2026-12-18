/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_UTIL_LINE_TIMEOUT_H
#define LINE_UTIL_LINE_TIMEOUT_H

/**
 * @file
 * @ingroup line_util
 * `options.timeout`: one wall-clock budget per top-level solve, on a per-THREAD
 * deadline stack.
 *
 * The C++ twin of MATLAB's `lineTimeoutArm` / `lineTimeoutRemaining` /
 * `lineTimeoutExceeded` / `lineTimeoutTripped` / `lineTimeoutTrip`, the JAR's
 * `jline.util.LineTimeout` and Python's `line_solver._timeutil`. The contract:
 *
 *   - `timeout_arm(budget)` pushes a frame whose budget is
 *     min(budget, the outer frame's remaining time) and returns an RAII scope
 *     that pops it. A non-finite or non-positive budget pushes NOTHING, so an
 *     unbudgeted inner solve keeps reading its caller's frame and never
 *     restarts the clock.
 *   - `timeout_exceeded()` is the CHECKPOINT: true when the top frame's budget
 *     has run out, and it marks that frame TRIPPED as it says so.
 *   - The result flag (`AvgTable::timed_out`, `"timedOut"` on the CLI wire) is
 *     read from the TRIPPED LATCH, never from "elapsed > budget": a run that
 *     finished its loop and then overran in post-processing returned its full
 *     answer and is not flagged.
 *   - Popping a tripped frame trips its parent, so the latch reaches the
 *     outermost scope that reports it.
 *
 * THREAD-LOCAL, NOT GLOBAL: two solves on two threads with different budgets
 * never read each other's deadline (the JAR's static deadline did). A worker
 * thread a solver spawns starts with an EMPTY stack, so a solver that fans out
 * hands each worker the remaining budget explicitly (see `ldes_engine_solve`).
 *
 * The clock is `steady_clock`, compared as an elapsed double against a double
 * budget, so neither a clock step nor a huge budget can overflow it.
 *
 * `timeout_check(where)` is the raising form, for the computations that have
 * NO valid partial result -- a state space cut short, an exact recursion
 * stopped mid-population -- and it raises `LINE:numerical:Timeout`.
 */

#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "line/util/error.h"

namespace line {
namespace util {

namespace timeout_detail {

struct Frame {
    std::chrono::steady_clock::time_point start;
    double budget;  ///< seconds, finite and positive
    bool tripped;
};

inline std::vector<Frame>& stack() {
    thread_local std::vector<Frame> s;
    return s;
}

inline double elapsed(const Frame& f) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - f.start).count();
}

}  // namespace timeout_detail

/** Seconds left on the innermost armed budget; +Inf when none is armed. */
inline double timeout_remaining() {
    const std::vector<timeout_detail::Frame>& s = timeout_detail::stack();
    if (s.empty()) return std::numeric_limits<double>::infinity();
    const double r = s.back().budget - timeout_detail::elapsed(s.back());
    return r > 0.0 ? r : 0.0;
}

/** Whether any budget is armed on this thread. */
inline bool timeout_armed() { return !timeout_detail::stack().empty(); }

/**
 * The checkpoint: true when the innermost budget has run out, marking it
 * tripped. Cheap (one `steady_clock::now()`), but a tight loop should still
 * call it on a stride (1024 iterations is the convention here).
 */
inline bool timeout_exceeded() {
    std::vector<timeout_detail::Frame>& s = timeout_detail::stack();
    if (s.empty()) return false;
    timeout_detail::Frame& top = s.back();
    if (top.tripped) return true;
    if (timeout_detail::elapsed(top) > top.budget) {
        top.tripped = true;
        return true;
    }
    return false;
}

/** Whether the innermost budget was tripped by a checkpoint or by `timeout_trip`. */
inline bool timeout_tripped() {
    const std::vector<timeout_detail::Frame>& s = timeout_detail::stack();
    return !s.empty() && s.back().tripped;
}

/**
 * Mark the innermost budget tripped without reading the clock: for an external
 * engine that REPORTS it stopped on the budget (LDES `stoppingReason ==
 * "max_time"`, a JSIM run given `-maxtime`). A no-op when nothing is armed.
 */
inline void timeout_trip() {
    std::vector<timeout_detail::Frame>& s = timeout_detail::stack();
    if (!s.empty()) s.back().tripped = true;
}

/**
 * The raising checkpoint, for a computation with no valid partial result:
 * throws `LINE:numerical:Timeout` naming `where` when the budget has run out.
 */
inline void timeout_check(const char* where) {
    if (!timeout_exceeded()) return;
    throw NumericError(ErrorKind{"Timeout"},
                       std::string(where) +
                           ": the wall-clock time budget (options.timeout) ran out before the "
                           "computation finished, and it has no valid partial result");
}

/**
 * The hard kill bound of a child process under the armed budget: the remaining
 * seconds plus `grace`, rounded up, as MATLAB's `lineTimeoutKillPrefix` builds
 * `timeout -k 5 ceil(remaining+30)`. 0 (wait indefinitely) when nothing is armed.
 */
inline int timeout_kill_seconds(double grace = 30.0) {
    const double r = timeout_remaining();
    if (!std::isfinite(r)) return 0;
    const double s = std::ceil(r + grace);
    return s < 1.0 ? 1 : (s > 2.0e9 ? 2000000000 : static_cast<int>(s));
}

/**
 * The kill bound of a child that also has a bound of its OWN (`explicit_seconds`,
 * not positive = none): the tighter of the two, 0 when neither is set.
 */
inline int timeout_kill_bound(int explicit_seconds, double grace = 30.0) {
    const int b = timeout_kill_seconds(grace);
    if (explicit_seconds <= 0) return b;
    return (b > 0 && b < explicit_seconds) ? b : explicit_seconds;
}

/**
 * A child process was killed on its bound: raise `LINE:numerical:Timeout` when
 * the armed budget is what ran out (a killed child wrote no result, so there is
 * no partial one), and return otherwise so the caller reports its own bound.
 */
inline void timeout_raise_if_killed_on_budget(const std::string& who) {
    if (!timeout_exceeded()) return;
    throw NumericError(ErrorKind{"Timeout"},
                       who + " was killed on the wall-clock time budget (options.timeout) "
                             "before it wrote a result, so there is no partial solution to return");
}

/**
 * The RAII frame `timeout_arm` returns. Movable, not copyable; an inert scope
 * (nothing was pushed) pops nothing.
 */
class TimeoutScope {
  public:
    TimeoutScope() : depth_(0) {}
    explicit TimeoutScope(std::size_t depth) : depth_(depth) {}
    TimeoutScope(TimeoutScope&& o) noexcept : depth_(o.depth_) { o.depth_ = 0; }
    TimeoutScope& operator=(TimeoutScope&& o) noexcept {
        if (this != &o) {
            pop();
            depth_ = o.depth_;
            o.depth_ = 0;
        }
        return *this;
    }
    TimeoutScope(const TimeoutScope&) = delete;
    TimeoutScope& operator=(const TimeoutScope&) = delete;
    ~TimeoutScope() { pop(); }

    /** Whether this scope pushed a frame. */
    bool active() const { return depth_ > 0; }

    /**
     * Pop the frame now (idempotent). A tripped frame, or any tripped frame
     * above it that an outer pop is unwinding, trips the parent.
     */
    void pop() {
        if (depth_ == 0) return;
        std::vector<timeout_detail::Frame>& s = timeout_detail::stack();
        if (s.size() >= depth_) {
            bool tripped = false;
            for (std::size_t k = depth_ - 1; k < s.size(); ++k) tripped = tripped || s[k].tripped;
            s.resize(depth_ - 1);
            if (tripped && !s.empty()) s.back().tripped = true;
        }
        depth_ = 0;
    }

  private:
    std::size_t depth_;  ///< 1-based stack depth of the frame pushed, 0 = inert
};

/**
 * Arm `budget` seconds for the scope's lifetime, capped by the outer frame's
 * remaining time. A non-finite or non-positive budget arms nothing.
 */
inline TimeoutScope timeout_arm(double budget) {
    if (!(budget > 0.0) || !std::isfinite(budget)) return TimeoutScope();
    std::vector<timeout_detail::Frame>& s = timeout_detail::stack();
    const double outer = timeout_remaining();
    timeout_detail::Frame f;
    f.start = std::chrono::steady_clock::now();
    f.budget = budget < outer ? budget : outer;
    f.tripped = timeout_tripped();
    s.push_back(f);
    return TimeoutScope(s.size());
}

/**
 * The one warning a solve that stopped on its budget prints, MATLAB's
 * `flagTimeout` text, on stderr as every other `[LINE] Warning` here.
 */
inline void timeout_warn(const std::string& solver, double budget) {
    std::fprintf(stderr,
                 "[LINE] Warning: %s stopped early on the wall-clock time budget "
                 "(options.timeout=%gs); the returned metrics are the interim solution.\n",
                 solver.c_str(), budget);
}

}  // namespace util
}  // namespace line

#endif  // LINE_UTIL_LINE_TIMEOUT_H
