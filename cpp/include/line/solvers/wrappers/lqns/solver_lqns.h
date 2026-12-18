/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_WRAPPERS_LQNS_SOLVER_LQNS_H
#define LINE_SOLVERS_WRAPPERS_LQNS_SOLVER_LQNS_H

/**
 * @file
 * @ingroup line_solvers
 * SolverLQNS: the layered model solved by the external lqns / lqsim binaries.
 *
 * Port of matlab/src/solvers/wrappers/LQNS/@@SolverLQNS (SolverLQNS.m,
 * runAnalyzer.m, parseXMLResults.m, getEnsembleAvg.m, runRemoteLQNS.m), of
 * jline.solvers.wrappers.lqns.SolverLQNS and of the native-Python twin. It is a
 * WRAPPER, not an engine: nothing here computes a queueing result. The model is
 * written as .lqnx (lqn_writer.h), a binary is run over it, and the .lqxo it
 * leaves behind is read back.
 *
 * LINE SHIPS NO LQNS BINARY. Its licence is an evaluation agreement that
 * forbids redistribution, so the binary is one the user installed; a missing
 * one is reported by name, with the two ways to obtain an answer anyway (an
 * install, or a host already running the REST service), rather than as a failed
 * exec.
 *
 * WHAT THE COLUMNS MEAN, and why they are not the ones lqns prints. The
 * reference's getEnsembleAvg permutes them so that a layered result reads the
 * same whichever solver produced it:
 *
 *   QLen  <- the element's UTILIZATION      (a task's utilization IS its
 *                                            mean number in service)
 *   Util  <- its PROCESSOR utilization: lqns and SolverLN both sum it over
 *            the host's servers, so no rescaling applies. Verbatim for hosts,
 *            tasks and activities; for an entry it is aggregated over the
 *            activity graph, which lqns itself reports as 0 in the
 *            activity-graph form
 *   RespT <- its PHASE 1 SERVICE TIME
 *   Tput  <- its throughput
 *   ResidT, ArvR: lqns computes neither, so they stay undefined rather than
 *            being filled with a zero that would read as a computed value
 *
 * THE .lqxo IS THE ONLY OUTPUT READ. lqns also prints a human-readable report;
 * parsing that instead would tie the port to a print format that changes
 * between releases, and it carries fewer digits than the XML.
 */

#include "line/util/line_console.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "json.hpp"
#include "line/io/line_ports.h"
#include "line/lang/lqn/lqn_reader.h"
#include "line/lang/lqn/lqn_writer.h"
#include "line/solvers/wrappers/lqns/lqns_probe.h"
#include "line/util/error.h"
#include "line/util/http.h"
#include "line/util/line_timeout.h"
#include "line/util/matrix.h"
#include "line/util/platform.h"
#include "line/util/subprocess.h"
#include "line/util/tempdir.h"
#include "line/util/xml.h"
#include "line/solvers/method_registry.h"

namespace line {
namespace lqns {

/** Knobs of the wrapper, the subset of SolverOptions that reaches lqns. */
struct LqnsOptions {
    /**
     * default | lqns | srvn | exactmva | srvn.exactmva | sim | lqsim | lqns.default
     *
     * `sim` and `lqsim` run the SIMULATOR and are the only stochastic ones;
     * `lqns.default` is lqns with no pragma at all, which is a different fixed
     * point from `default` and not a synonym for it.
     */
    std::string method = "default";
    /** conway | rolia | zhou | suri | reiser | schmidt | default (= rolia). */
    std::string multiserver = "default";
    /** lqsim run length, `-A`; not positive leaves lqsim's own default. */
    double samples = 10000.0;
    bool verbose = false;
    /** Keep the working directory, model and result file after the run. */
    bool keep = false;
    /** Deadline for the child, in seconds; not positive waits indefinitely. */
    int timeout_seconds = 0;
    /** Solve on a host running lqns-rest instead of on this machine. */
    bool remote = false;
    /** lqns-rest at its allocated host port (line/io/line_ports.h); a verified
     *  lqns-rest on the legacy 8080 is used when nothing answers there. */
    std::string remote_url = ports::lqns_default_url();
};

/**
 * Everything the .lqxo carries, indexed as the struct is.
 *
 * The element vectors are (nidx+1) with slot 0 unused and `callwaiting` is
 * (ncalls+1); an entry lqns did not report stays NaN, which is how the
 * reference leaves it and is what tells a caller "not reported" apart from
 * "reported as zero".
 */
struct LqnsRawAvg {
    std::vector<double> util, phase1util, phase2util;
    std::vector<double> phase1svct, phase2svct;
    std::vector<double> tput, procwaiting, procutil;
    std::vector<double> residvisit;  ///< host residence of ONE execution of an activity
    std::vector<double> residt;      ///< ResidT on SolverLN's definition, see compute_residt
    std::vector<double> callwaiting;
    int iterations = 0;
};

/** The six measures, on the element index space, with a defined mask each. */
template <class T>
struct LqnsSolution {
    std::vector<T> QN, UN, RN, TN, AN, WN;
    std::vector<bool> defined_Q, defined_U, defined_R, defined_T, defined_A, defined_W;
    int iterations = 0;
};

namespace detail {

/** NaN as the .lqxo reader uses it: "lqns did not report this". */
inline double nan_value() { return std::numeric_limits<double>::quiet_NaN(); }

/** An attribute as a double, NaN when absent or unparsable (str2double). */
inline double attr_num(const xml::Element* e, const char* key) {
    const std::string s = e->attr(key);
    if (s.empty()) return nan_value();
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str()) return nan_value();
    return v;
}

/**
 * Snap a value within CoarseTol of an exact tenth onto it.
 *
 * lqns reports a quantity that is analytically a multiple of 0.1 with a few
 * digits of iteration noise, and the reference removes that noise in
 * getAvgTable before tabulating. It belongs to the TABLE and not to getAvg: the
 * raw fixed point is what a parity comparison should see.
 */
inline double snap_to_tenth(double v) {
    if (!std::isfinite(v)) return v;
    const double scaled = v * 10.0;
    const double snapped = std::floor(scaled + 0.5);
    if (std::fabs(scaled - snapped) < lang::GlobalConstants::CoarseTol * scaled)
        return snapped / 10.0;
    return v;
}

/**
 * A private working directory, the C++ lineTempName.
 *
 * Delegated rather than rolled again here: LINE_WORKSPACE_ROOT has to relocate
 * the staged .lqnx, since a containerized lqns bind-mounts that root alone and
 * sees nothing left under TMPDIR.
 */
inline std::string make_temp_dir(const std::string& tag) { return util::make_temp_dir(tag); }

/** Remove a directory this wrapper created, with every file it holds. */
inline void remove_temp_dir(const std::string& dir) { platform::remove_tree(dir); }

}  // namespace detail

/**
 * Whether lqns or lqsim can serve this layered model under `method`: empty when it can, else the reason.
 *
 * The constructs neither binary models are named one by one, since the .lqnx carries setup/delay-off in the LINE
 * dialect and lqns would otherwise stop at its own parse error ("Unexpected element <setup>") for a modelling limit
 * of the binary. Mirrors MATLAB lqns_method_refusal / SolverLQNS.unsupportedLNConstructs, the JAR
 * SolverLQNS.lqnsMethodRefusal and python lqns_method_refusal; the scheduling rule stays with sched_to_lqnx.
 */
template <class T>
std::string lqns_method_refusal(const lqn::LqnModel<T>& m, const std::string& method) {
    std::vector<std::string> reasons;
    const auto fmt_g = [](double v) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%g", v);
        return std::string(buf);
    };
    for (std::size_t t = 0; t < m.tasks.size(); ++t) {
        const auto& tk = m.tasks[t];
        if (tk.nitems > 0)
            reasons.push_back("task '" + tk.name + "' is a CacheTask, and neither lqns nor lqsim models a cache");
        for (std::size_t e = 0; e < m.entries.size(); ++e)
            if (m.entries[e].task_slot == t && m.entries[e].cardinality > 0)
                reasons.push_back("entry '" + m.entries[e].name + "' on task '" + tk.name + "' is an ItemEntry, and "
                                  "neither lqns nor lqsim models an item reference stream");
        const double su = tk.setuptime.disabled ? 0.0 : num_traits<T>::to_double(tk.setuptime.mean);
        if (su > lang::GlobalConstants::FineTol)
            reasons.push_back("task '" + tk.name + "' declares a setup time (" + fmt_g(su) +
                              "), which neither lqns nor lqsim charges");
        const double off = tk.delayofftime.disabled ? 0.0 : num_traits<T>::to_double(tk.delayofftime.mean);
        if (off > lang::GlobalConstants::FineTol)
            reasons.push_back("task '" + tk.name + "' declares a delay-off time (" + fmt_g(off) +
                              "), which neither lqns nor lqsim charges");
        // the schema takes think-time on reference tasks only, so write_lqnx drops it (reported in LqnWriteReport)
        const double tt = tk.thinktime.disabled ? 0.0 : num_traits<T>::to_double(tk.thinktime.mean);
        if (tk.sched != lang::SchedStrategy::REF && tt > lang::GlobalConstants::FineTol)
            reasons.push_back("task '" + tk.name + "' is not a reference task and declares a think time (" +
                              fmt_g(tt) + "), which the LQN XML schema accepts on reference tasks only");
    }
    const auto server_rules = [&](const std::string& name, bool pools, bool lld, bool lcd, bool ljd) {
        if (pools)
            reasons.push_back("'" + name + "' declares heterogeneous server pools with a class-compatibility graph, "
                              "which neither lqns nor lqsim models: their multiserver is homogeneous");
        if (lld) reasons.push_back("'" + name + "' declares a load-dependent service rate, which neither lqns nor lqsim models");
        if (lcd) reasons.push_back("'" + name + "' declares a class-dependent service rate, which neither lqns nor lqsim models");
        if (ljd) reasons.push_back("'" + name + "' declares a joint-dependent service rate, which neither lqns nor lqsim models");
    };
    for (std::size_t p = 0; p < m.procs.size(); ++p) {
        const auto pl = m.proc_pools.find(p);
        const auto ll = m.proc_lldscaling.find(p);
        const auto cd = m.proc_cdscaling.find(p);
        const auto jd = m.proc_jdscaling.find(p);
        server_rules(m.procs[p].name, pl != m.proc_pools.end() && !pl->second.empty(),
                     ll != m.proc_lldscaling.end() && !ll->second.empty(),
                     cd != m.proc_cdscaling.end() && static_cast<bool>(cd->second),
                     jd != m.proc_jdscaling.end() && static_cast<bool>(jd->second));
    }
    for (std::size_t t = 0; t < m.tasks.size(); ++t) {
        const auto& tk = m.tasks[t];
        server_rules(tk.name, !tk.pools.empty(), !tk.lldscaling.empty(), static_cast<bool>(tk.cdscaling), static_cast<bool>(tk.jdscaling));
    }
    if (!reasons.empty()) {
        std::string joined;
        for (std::size_t i = 0; i < reasons.size(); ++i) joined += (i ? "; " : "") + reasons[i];
        return "SolverLQNS cannot serve this model: " + joined +
               ". Use SolverLN (the native layered solver), which models these constructs.";
    }
    const bool sim_method = method == "sim" || method == "lqsim";
    if (!sim_method) {
        // lqns stops at "The quorum feature is not supported in this version"; lqsim honours the quorum
        for (std::size_t t = 0; t < m.tasks.size(); ++t)
            for (const auto& pc : m.tasks[t].precedences)
                if (pc.pretype == lang::PrecedenceType::PRE_AND && pc.has_quorum && pc.quorum >= 1 &&
                    pc.quorum < pc.preacts.size())
                    return "task '" + m.tasks[t].name + "' declares a quorum AND-join (" + std::to_string(pc.quorum) +
                           " of " + std::to_string(pc.preacts.size()) +
                           "), which lqns does not support. Use method sim (lqsim), SolverLN or SolverLDES.";
    }
    if (sim_method) {
        for (std::size_t p = 0; p < m.procs.size(); ++p)
            if (m.procs[p].repl > 1.0)
                return "'" + m.procs[p].name + "' is replicated " + fmt_g(m.procs[p].repl) +
                       " times, which lqsim refuses to simulate. Use an lqns method, SolverLN or SolverLDES, "
                       "which materialise the replicas.";
        for (std::size_t t = 0; t < m.tasks.size(); ++t)
            if (m.tasks[t].repl > 1.0)
                return "'" + m.tasks[t].name + "' is replicated " + fmt_g(m.tasks[t].repl) +
                       " times, which lqsim refuses to simulate. Use an lqns method, SolverLN or SolverLDES, "
                       "which materialise the replicas.";
    }
    return std::string();
}

/**
 * The layered model solved by lqns or lqsim.
 *
 * Constructed over the INTERMEDIATE model (lqn_reader.h), not over the struct,
 * because the document handed to the binary has to carry the precedence blocks
 * and reply entries that getStruct flattens away.
 */
template <class T>
class SolverLQNS {
public:
    SolverLQNS(const lqn::LqnModel<T>& model, const LqnsOptions& options = LqnsOptions())
        : model_(model), opt_(options), sn_(lqn::lqn_finalize(model)) {
        if (!is_available() && !opt_.remote)
            throw UnsupportedError(ErrorKind{"LQNS"},
                "SolverLQNS requires the lqns and lqsim commands on the system path.\n"
                "Obtain them from their authors at: http://www.sce.carleton.ca/rads/lqns/\n"
                "LINE ships no LQNS binary and does not redistribute one.\n\n"
                "Alternatively, point LINE at a host that already runs LQNS by setting\n"
                "LqnsOptions::remote and LqnsOptions::remote_url.");
        const std::string m = opt_.method.empty() ? std::string("default") : opt_.method;
        const std::vector<std::string> valid = list_valid_methods();
        if (std::find(valid.begin(), valid.end(), m) == valid.end())
            throw InputError("SolverLQNS: '" + m +
                             "' is not a method of this solver; it takes default, lqns, srvn, "
                             "exactmva, srvn.exactmva, sim, lqsim and lqns.default");
        opt_.method = m;
        multiserver_pragma(opt_.multiserver);  // refuses an unknown policy here, not mid-run
        // LINE's own sentence before any .lqnx is written, not the binary's parse error
        const std::string refusal = lqns_method_refusal(model_, opt_.method);
        if (!refusal.empty()) throw UnsupportedError(ErrorKind{"Structure"}, refusal);
    }

    /** True when the native lqns command answers on this machine, any release. */
    static bool has_local_binary() { return !lqns_version().empty(); }

    /** True when a local binary is installed AND is 6.0 or greater. */
    static bool is_available() { return lqns_is_available(); }

    /** The version banner of the local binary, empty when there is none. */
    static std::string version() { return lqns_version(); }

    static std::vector<std::string> list_valid_methods() {
        // the names and their order are this solver's row of the method registry (doc/line-methods.json); a LayeredNetwork
        // takes every name but the flat-Network qnsolver ones
        std::vector<std::string> m;
        for (const std::string& name : ::line::method_registry::methods("LQNS")) {
            if (name != "qns" && name.rfind("qns.", 0) != 0) {
                m.push_back(name);
            }
        }
        return m;
    }

    /** Only the lqsim methods draw random numbers. */
    static bool is_stochastic_method(const std::string& method) {
        return method == "sim" || method == "lqsim";
    }

    /**
     * The per-layer feature set, as SolverLQNS.supports declares it.
     *
     * A layered model reaches lqns as a whole, so this is the set each LAYER
     * must fall inside: the product-form station kinds and the four service
     * distributions the LQN schema can carry.
     */
    static std::vector<std::string> feature_set() {
        const char* names[] = {"Sink",          "Source",        "Queue",
                               "Coxian",        "Erlang",        "Exp",
                               "HyperExp",      "Buffer",        "Server",
                               "JobSink",       "RandomSource",  "ServiceTunnel",
                               "SchedStrategy_PS", "SchedStrategy_FCFS", "ClosedClass"};
        return std::vector<std::string>(names, names + sizeof(names) / sizeof(names[0]));
    }

    const lqn::LqnStruct<T>& get_struct() const { return sn_; }
    const LqnsOptions& options() const { return opt_; }
    /** Wall-clock seconds of the last run, the reference's `runtime`. */
    double runtime() const { return runtime_; }
    int iterations() const { return raw_.iterations; }
    /** Everything the .lqxo carried, before the column permutation. */
    const LqnsRawAvg& raw_avg() {
        run_analyzer_once();
        return raw_;
    }

    /**
     * Run the binary and read its result back.
     *
     * Re-running is what the reference does on every getEnsembleAvg call, but
     * repeating a lqsim run would silently change the answer between two reads
     * of the same solver object, so the result is computed once and kept.
     */
    void run_analyzer() {
        const std::clock_t t0 = std::clock();
        const std::string dir = detail::make_temp_dir("lqns");
        const std::string stem = dir + "/model";
        const std::string modelfile = stem + ".lqnx";
        const std::string resultfile = stem + ".lqxo";
        try {
            line::util::LineConsole::step("writing the LQN model to %s", modelfile.c_str());
            const lqn::LqnWriteReport rep = lqn::write_lqnx(model_, modelfile, "LQN");
            if (opt_.verbose)
                for (std::size_t i = 0; i < rep.dropped.size(); ++i)
                    std::fprintf(stderr, "SolverLQNS: %s\n", rep.dropped[i].c_str());

            if (opt_.remote) run_remote(modelfile, resultfile);
            else run_local(modelfile, resultfile);

            line::util::LineConsole::step("parsing the lqns XML results");
            parse_lqxo(resultfile);
        } catch (...) {
            if (!opt_.keep) detail::remove_temp_dir(dir);
            throw;
        }
        if (!opt_.keep) detail::remove_temp_dir(dir);
        else if (opt_.verbose) std::fprintf(stderr, "SolverLQNS: files kept in %s\n", dir.c_str());
        runtime_ = double(std::clock() - t0) / double(CLOCKS_PER_SEC);
        solved_ = true;
    }

    /**
     * The six measures on the element index space.
     *
     * Port of getEnsembleAvg.m, including the reachable-multiplicity rescaling
     * of the utilization column.
     */
    LqnsSolution<T> get_ensemble_avg() {
        run_analyzer_once();
        const std::size_t n = sn_.nidx;
        LqnsSolution<T> s;
        s.iterations = raw_.iterations;
        auto fill = [&](std::vector<T>& v, std::vector<bool>& d, const std::vector<double>& src) {
            v.assign(n + 1, num_traits<T>::from_int(0));
            d.assign(n + 1, false);
            for (std::size_t i = 1; i <= n; ++i) {
                if (std::isnan(src[i])) continue;
                v[i] = num_traits<T>::from_double(src[i]);
                d[i] = true;
            }
        };
        // lqns sums the processor utilization over the host's busy servers; it is
        // divided by the servers the work can reach (host_reach_mult), the divisor
        // of SolverLN and SolverLDES, so the three Util columns agree (P150). The
        // entry rows were aggregated over the activity graph by aggregate_entry_procutil.
        fill(s.QN, s.defined_Q, raw_.util);
        fill(s.UN, s.defined_U, raw_.procutil);
        for (std::size_t i = 1; i <= n; ++i)
            if (s.defined_U[i]) s.UN[i] = s.UN[i] / num_traits<T>::from_double(sn_.host_reach_mult(i));
        fill(s.RN, s.defined_R, raw_.phase1svct);
        fill(s.TN, s.defined_T, raw_.tput);
        // ResidT is derived from the .lqxo by compute_residt; lqns computes no
        // arrival rate per element, so that column stays undefined.
        fill(s.WN, s.defined_W, raw_.residt);
        s.AN.assign(n + 1, num_traits<T>::from_int(0));
        s.defined_A.assign(n + 1, false);
        return s;
    }

    /**
     * `getAvgTard()`, inherited by the reference from NetworkSolver: mean class
     * tardiness against the JobClass deadlines, as {Tard, SysTard}. The method
     * solves first when no result is held, as `getAvgTard.m` calls `getAvg`, and
     * then returns what the result carries. Neither lqns nor lqsim reports a
     * tardiness (parseXMLResults.m fills no `Avg.Tard` or `Avg.SysTard`), so
     * both matrices are empty, exactly as the reference returns `[]` for them.
     */
    std::vector<Matrix<T>> get_avg_tard() {
        run_analyzer_once();
        return {Matrix<T>(), Matrix<T>()};
    }

private:
    void run_analyzer_once() {
        if (!solved_) run_analyzer();
    }

    /** The `-Pmultiserver=` argument of a policy name, empty when there is none. */
    static std::string multiserver_pragma(const std::string& policy) {
        if (policy.empty() || policy == "none") return std::string();
        if (policy == "default") return "-Pmultiserver=rolia";
        if (policy == "conway" || policy == "rolia" || policy == "zhou" || policy == "suri" ||
            policy == "reiser" || policy == "schmidt")
            return "-Pmultiserver=" + policy;
        throw InputError("SolverLQNS: '" + policy +
                         "' is not a multiserver policy of lqns; it takes conway, rolia, zhou, "
                         "suri, reiser, schmidt and default");
    }

    /**
     * The command line, as an argv vector.
     *
     * NO SHELL SEES THESE ARGUMENTS. The reference builds one string and hands
     * it to system(); a model path holding a space would be word-split there,
     * and this port's working directory comes from TMPDIR, which the caller
     * controls.
     *
     * `env -u LD_LIBRARY_PATH`, which the MATLAB wrapper prefixes, is NOT
     * reproduced: it exists because MATLAB injects its own libstdc++ ahead of
     * the system one and lqns then fails to find a GLIBCXX symbol. A plain C++
     * process has no such injection, and stripping the variable here would
     * instead break a user who set it to reach their own lqns.
     */
    std::vector<std::string> build_argv(const std::string& modelfile) const {
        const bool sim = is_stochastic_method(opt_.method);
        std::vector<std::string> a;
        a.push_back(sim ? "lqsim" : "lqns");
        if (!opt_.verbose) {
            a.push_back("-a");  // no advisories
            a.push_back("-w");  // no warnings
        }
        // The simulator has no MVA to configure, so the multiserver pragma is
        // not passed to it, exactly as the reference declines to.
        if (!sim) {
            const std::string ms = multiserver_pragma(opt_.multiserver);
            if (!ms.empty()) a.push_back(ms);
        }
        if (opt_.method == "srvn" || opt_.method == "srvn.exactmva") a.push_back("-Playering=srvn");
        if (opt_.method == "exactmva" || opt_.method == "srvn.exactmva") a.push_back("-Pmva=exact-mva");  // lqns 6.2 rejects "exact"
        if (sim && opt_.samples > 0) {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%.0f", opt_.samples);
            a.push_back("-A");
            a.push_back(buf);
        }
        // `lqns.default` is lqns with NO pragma: a model that loses messages
        // stops the run there, which is the binary's own default and a
        // different answer from the one the other methods ask for.
        if (opt_.method != "lqns.default") a.push_back("-Pstop-on-message-loss=false");
        a.push_back("-x");  // XML result, the .lqxo this wrapper reads
        a.push_back(modelfile);
        return a;
    }

    void run_local(const std::string& modelfile, const std::string& resultfile) const {
        const std::vector<std::string> argv = build_argv(modelfile);
        if (opt_.verbose) {
            std::string cmd;
            for (std::size_t i = 0; i < argv.size(); ++i) cmd += (i ? " " : "") + argv[i];
            std::fprintf(stderr, "SolverLQNS command: %s\n", cmd.c_str());
        }
        line::util::LineConsole::step("running the lqns binary as a subprocess");
        const util::ProcResult r =
            util::capture(argv, util::timeout_kill_bound(opt_.timeout_seconds), true);
        if (r.timedOut) util::timeout_raise_if_killed_on_budget("SolverLQNS: " + argv[0]);
        if (r.timedOut)
            throw ExternalError(ErrorKind{"LQNS"}, "SolverLQNS: " + argv[0] + " did not finish within " +
                        std::to_string(opt_.timeout_seconds) + "s and was killed");
        // A negative code is not "not installed": an exec that cannot find the
        // binary exits 127 (below). It is a child ended by a signal, which on a
        // shared host is usually a memory guard, or a fork that failed; saying
        // the binary is missing sent a run on picard06 (2026-12-13) looking for
        // an install that was there.
        if (r.exitCode < 0 && r.termSignal != 0)
            throw ExternalError(ErrorKind{"LQNS"}, "SolverLQNS: " + argv[0] + " was killed by signal " +
                                std::to_string(r.termSignal));
        if (r.exitCode < 0 && r.spawnErrno != 0)
            throw ExternalError(ErrorKind{"LQNS"}, "SolverLQNS: could not start " + argv[0] + ": " +
                                std::string(std::strerror(r.spawnErrno)));
        if (r.exitCode < 0 || r.exitCode == 127)
            throw UnsupportedError(ErrorKind{"LQNS"}, "SolverLQNS: could not run '" + argv[0] +
                                   "'; LINE ships no LQNS binary, so it must be installed and on "
                                   "the system path");
        if (opt_.verbose && !r.out.empty()) std::fprintf(stderr, "%s", r.out.c_str());
        // a model lqns rejects leaves no .lqxo; carry its own message instead of the reader's missing-file one
        platform::FileStat st;
        if (r.exitCode != 0 || !platform::stat_file(resultfile, st)) {
            std::string out = r.out;
            while (!out.empty() && (out.back() == '\n' || out.back() == ' ')) out.pop_back();
            throw ExternalError(ErrorKind{"LQNS"}, "SolverLQNS: the LQNS binary (exit status " + std::to_string(r.exitCode) +
                                ") produced no results for this model. Its output was:\n" + out);
        }
    }

    /**
     * The lqns-rest protocol: one POST carrying the whole document.
     *
     * Twin of runRemoteLQNS.m and of the native-Python `_run_remote_lqns`. The
     * service answers with the .lqxo text, which is written where the local run
     * would have left it so that ONE parser serves both paths.
     */
    void run_remote(const std::string& modelfile, const std::string& resultfile) const {
        std::string content;
        {
            std::ifstream in(modelfile.c_str());
            if (!in) throw ExternalError(ErrorKind{"LQNS"}, "SolverLQNS: cannot read the model it just wrote: " + modelfile);
            content.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
        }
        const bool sim = is_stochastic_method(opt_.method);
        // The default URL resolves to the allocated host port, or to a verified
        // lqns-rest on the legacy 8080; an explicit URL is kept as given.
        std::string base = ports::resolve_lqns_url(opt_.remote_url);
        while (!base.empty() && base[base.size() - 1] == '/') base.erase(base.size() - 1);
        const std::string url = base + (sim ? "/api/v1/solve/lqsim" : "/api/v1/solve/lqns");

        nlohmann::json req;
        req["model"]["content"] = content;
        req["model"]["base64"] = false;
        req["options"]["include_raw_output"] = true;
        if (sim) {
            req["options"]["blocks"] = 30;
            if (opt_.samples > 0) req["options"]["run_time"] = opt_.samples;
        } else {
            std::string ms = opt_.multiserver.empty() || opt_.multiserver == "default"
                                 ? std::string("rolia")
                                 : opt_.multiserver;
            req["options"]["pragmas"]["multiserver"] = ms;
            req["options"]["pragmas"]["stop_on_message_loss"] = false;
            if (opt_.method == "srvn" || opt_.method == "srvn.exactmva")
                req["options"]["pragmas"]["layering"] = "srvn";
            if (opt_.method == "exactmva" || opt_.method == "srvn.exactmva")
                req["options"]["pragmas"]["mva"] = "exact";
        }

        // Read timeout: the explicit bound, else the armed budget plus grace,
        // else none (an unbudgeted remote solve waits as a local one does).
        const int timeout_s = util::timeout_kill_bound(opt_.timeout_seconds);
        const int timeout_ms = timeout_s > 0 && timeout_s < 2000000 ? timeout_s * 1000 : 0;
        http::Response resp;
        try {
            resp = http::post_json(url, req.dump(), timeout_ms);
        } catch (const http::HttpError&) {
            util::timeout_raise_if_killed_on_budget("SolverLQNS: remote LQNS at " + url);
            throw;
        }
        if (resp.status < 200 || resp.status >= 300)
            throw ExternalError(ErrorKind{"LQNS"}, "SolverLQNS: remote LQNS at " + url + " returned HTTP " +
                        std::to_string(resp.status) + ": " + resp.body);
        nlohmann::json out;
        try {
            out = nlohmann::json::parse(resp.body);
        } catch (const std::exception& e) {
            throw ExternalError(ErrorKind{"LQNS"}, std::string("SolverLQNS: remote LQNS returned a body that is not JSON: ") +
                        e.what());
        }
        const std::string status = out.value("status", std::string());
        if (status == "error" || status == "failed")
            throw ExternalError(ErrorKind{"LQNS"}, "SolverLQNS: remote solver returned an error: " +
                        out.value("error", std::string("unknown error")));
        std::string lqxo;
        if (out.contains("raw_output") && out["raw_output"].is_object())
            lqxo = out["raw_output"].value("lqxo", std::string());
        if (lqxo.empty())
            throw ExternalError(ErrorKind{"LQNS"}, "SolverLQNS: remote solver did not return an LQXO document");
        std::ofstream f(resultfile.c_str());
        if (!f) throw ExternalError(ErrorKind{"LQNS"}, "SolverLQNS: cannot write the remote result to " + resultfile);
        f << lqxo;
    }

    /**
     * Element index of a name OF A GIVEN KIND, 0 when we hold no such element.
     *
     * THE KIND IS PART OF THE KEY, and has to be. A LINE-generated layered model
     * routinely gives a processor, its task and that task's entry the SAME name
     * (`c0` in the randomLQN corpus, and throughout lqn_ofbiz), and `lqn.names`
     * holds all three. The reference looks the name up in that flat list with
     * `findstring`, which returns EVERY match, and then assigns the result to
     * all of them -- so a processor row ends up carrying its entry's numbers,
     * whichever element was written last. The .lqxo says which kind it is
     * describing, in the tag being read, so the ambiguity does not have to exist
     * here and this port does not reproduce it. On a model whose names are
     * unique the two agree element for element.
     */
    std::size_t index_of(const std::string& name, lang::LqnElement kind) const {
        const std::map<std::pair<int, std::string>, std::size_t>::const_iterator it =
            byname_.find(std::make_pair(static_cast<int>(kind), name));
        return it == byname_.end() ? 0 : it->second;
    }

    std::size_t call_index_of(const std::string& name) const {
        const std::map<std::string, std::size_t>::const_iterator it = bycallname_.find(name);
        return it == bycallname_.end() ? 0 : it->second;
    }

    void init_name_index() {
        if (!byname_.empty()) return;
        // First declaration wins within a kind, as `find(strcmp(...))(1)` would.
        for (std::size_t i = 1; i <= sn_.nidx; ++i)
            byname_.insert(std::make_pair(
                std::make_pair(static_cast<int>(sn_.type[i]), sn_.names[i]), i));
        for (std::size_t c = 1; c <= sn_.ncalls; ++c)
            bycallname_.insert(std::make_pair(sn_.callnames[c], c));
    }

    /**
     * Read the .lqxo, a port of parseXMLResults.m.
     *
     * The walk is processor -> task -> entry -> phase activities, then the task
     * activity graph. It is keyed on NAMES throughout, so an activity ordering
     * that differs between the document and the struct cannot mis-assign a row.
     */
    void parse_lqxo(const std::string& resultfile) {
        init_name_index();
        const std::size_t n = sn_.nidx;
        const double nan = detail::nan_value();
        raw_ = LqnsRawAvg();
        raw_.util.assign(n + 1, nan);
        raw_.phase1util.assign(n + 1, nan);
        raw_.phase2util.assign(n + 1, nan);
        raw_.phase1svct.assign(n + 1, nan);
        raw_.phase2svct.assign(n + 1, nan);
        raw_.tput.assign(n + 1, nan);
        raw_.procwaiting.assign(n + 1, nan);
        raw_.procutil.assign(n + 1, nan);
        raw_.residvisit.assign(n + 1, nan);
        raw_.residt.assign(n + 1, nan);
        raw_.callwaiting.assign(sn_.ncalls + 1, nan);

        std::unique_ptr<xml::Element> doc;
        try {
            doc = xml::parse_file(resultfile);
        } catch (const Error&) {
            throw ExternalError(ErrorKind{"LQNS"},
                "SolverLQNS: no readable result at " + resultfile +
                "; the binary ran but wrote no .lqxo, which is what it does when it rejects the "
                "model (run with verbose to see its diagnostics)");
        }

        for (const xml::Element* sp : doc->by_tag("solver-params")) {
            const std::vector<const xml::Element*> g = sp->by_tag("result-general");
            if (!g.empty()) raw_.iterations = static_cast<int>(detail::attr_num(g[0], "iterations"));
        }

        for (const xml::Element* pe : doc->by_tag("processor")) {
            const std::size_t pidx = index_of(pe->attr("name"), lang::LqnElement::HOST);
            const std::vector<const xml::Element*> pr = pe->by_tag("result-processor");
            if (pidx && !pr.empty()) raw_.procutil[pidx] = detail::attr_num(pr[0], "utilization");

            for (const xml::Element* te : pe->by_tag("task")) {
                const std::size_t tidx = index_of(te->attr("name"), lang::LqnElement::TASK);
                const std::vector<const xml::Element*> tr = te->by_tag("result-task");
                double task_tput = nan;
                if (!tr.empty()) {
                    task_tput = detail::attr_num(tr[0], "throughput");
                    if (tidx) {
                        raw_.util[tidx] = detail::attr_num(tr[0], "utilization");
                        raw_.phase1util[tidx] = detail::attr_num(tr[0], "phase1-utilization");
                        raw_.phase2util[tidx] = detail::attr_num(tr[0], "phase2-utilization");
                        raw_.tput[tidx] = task_tput;
                        raw_.procutil[tidx] = detail::attr_num(tr[0], "proc-utilization");
                    }
                }

                for (const xml::Element* ee : te->by_tag("entry")) {
                    const std::size_t eidx = index_of(ee->attr("name"), lang::LqnElement::ENTRY);
                    const std::vector<const xml::Element*> er = ee->by_tag("result-entry");
                    double entry_tput = nan;
                    if (!er.empty()) {
                        entry_tput = detail::attr_num(er[0], "throughput");
                        if (eidx) {
                            raw_.util[eidx] = detail::attr_num(er[0], "utilization");
                            raw_.phase1util[eidx] = detail::attr_num(er[0], "phase1-utilization");
                            raw_.phase2util[eidx] = detail::attr_num(er[0], "phase2-utilization");
                            raw_.phase1svct[eidx] = detail::attr_num(er[0], "phase1-service-time");
                            raw_.phase2svct[eidx] = detail::attr_num(er[0], "phase2-service-time");
                            raw_.tput[eidx] = entry_tput;
                            raw_.procutil[eidx] = detail::attr_num(er[0], "proc-utilization");
                        }
                    }

                    // PH1PH2 form: the phase activities carry their own results
                    const std::vector<const xml::Element*> epa =
                        ee->by_tag("entry-phase-activities");
                    if (epa.empty()) continue;
                    for (const xml::Element* ae : epa[0]->by_tag("activity")) {
                        read_activity(ae, entry_tput, true);
                    }
                }

                const std::vector<const xml::Element*> tal = te->by_tag("task-activities");
                if (tal.empty()) continue;
                for (const xml::Element* ae : tal[0]->by_tag("activity")) {
                    // A synch-call of a phase activity is nested inside the same
                    // subtree in some documents; only direct children of
                    // task-activities are the graph's own activities.
                    if (ae->parent != tal[0]) continue;
                    read_activity(ae, task_tput, false);
                }
            }
        }

        aggregate_entry_procutil();
        aggregate_entry_svct();
        compute_residt();
    }

    /**
     * Residence time, on SolverLN's definition (its residt).
     *
     * The time an activity holds its host per cycle of its task: one
     * execution's host-demand-mean + proc-waiting (no think time, as in
     * SolverLN) weighted by the executions per task cycle X_a/X_t, and for a task the sum over its
     * activities. lqns reports no such column, but the .lqxo carries every term
     * of it. A task lqns never invoked (X_t = 0) holds its host for no time.
     * Entries and processors have no ResidT in any solver and stay NaN, as does
     * any row with a term unreported.
     */
    void compute_residt() {
        const std::size_t n = sn_.nidx;
        for (std::size_t a = 1; a <= sn_.nacts; ++a) {
            const std::size_t aidx = sn_.ashift + a;
            if (aidx > n || aidx >= sn_.parent.size()) continue;
            const std::size_t tidx = sn_.parent[aidx];
            if (tidx == 0 || tidx > n) continue;
            const double xa = raw_.tput[aidx];
            const double xt = raw_.tput[tidx];
            const double rv = raw_.residvisit[aidx];
            if (std::isnan(rv) || std::isnan(xa) || std::isnan(xt)) continue;
            raw_.residt[aidx] = xt > lang::GlobalConstants::FineTol ? xa / xt * rv : 0.0;
        }
        for (std::size_t t = 1; t <= sn_.ntasks; ++t) {
            const std::size_t tidx = sn_.tshift + t;
            double sum = 0.0;
            bool any = false;
            bool complete = true;
            for (std::size_t a = 1; a <= sn_.nacts; ++a) {
                const std::size_t aidx = sn_.ashift + a;
                if (aidx >= sn_.parent.size() || sn_.parent[aidx] != tidx) continue;
                any = true;
                if (std::isnan(raw_.residt[aidx])) {
                    complete = false;
                    break;
                }
                sum += raw_.residt[aidx];
            }
            if (any && complete) raw_.residt[tidx] = sum;
        }
    }

    /**
     * Phase-1 service time of an entry lqns never invoked.
     *
     * lqns omits `phase1-service-time` from `result-entry` exactly when the
     * entry's throughput is zero: nothing was served, so there is no
     * per-invocation mean to report. LINE then carried a NaN where the table
     * says an entry HAS a response time and every other solver reports one,
     * breaking the NaN mask -- see `_kb/06-solver-catalog.md`. The value is
     * taken from the activity rows, and ONLY where they are unanimous: if every
     * activity reachable from the entry reports a zero service time then every
     * aggregation law agrees on zero -- the serial sum, the branch-weighted mean
     * of an OrFork, the order statistic of an AndFork -- so the derivation does
     * not depend on which one applies.
     *
     * It is deliberately NOT generalised the way `aggregate_entry_procutil` is.
     * Utilizations add over an activity graph; response times do not. Measured
     * over the example corpus, the sum over actsof reproduces
     * `phase1-service-time` on serial chains only and misses it wherever the
     * graph branches (`lqn_workflows` `Entry`: 12.5667 reported against 8.5667
     * summed, `lqn_fork_open_arrival` `SE`: 0.841667 against 1.0), so a summed
     * fallback would answer with a number lqns contradicts. An entry whose
     * activities are unreported, absent, or not all zero keeps NaN.
     */
    void aggregate_entry_svct() {
        for (std::size_t e = 1; e <= sn_.nentries; ++e) {
            const std::size_t eidx = sn_.eshift + e;
            if (eidx >= sn_.actsof.size() || eidx >= raw_.phase1svct.size()) continue;
            if (!std::isnan(raw_.phase1svct[eidx])) continue;
            const std::vector<std::size_t>& acts = sn_.actsof[eidx];
            if (acts.empty()) continue;
            bool all_zero = true;
            for (std::size_t aidx : acts) {
                if (aidx >= raw_.phase1svct.size() || std::isnan(raw_.phase1svct[aidx]) ||
                    raw_.phase1svct[aidx] != 0.0) {
                    all_zero = false;
                    break;
                }
            }
            if (all_zero) raw_.phase1svct[eidx] = 0.0;
        }
    }

    /**
     * Processor utilization of an entry, aggregated from its activity graph.
     *
     * lqns credits host work to whichever level carries the host demand. In the
     * activity-graph form an entry declares none, so lqns reports its
     * result-entry proc-utilization as a literal 0 and the work sits on the
     * result-activity rows; the entry's value is then the sum over the
     * activities reachable from the entry within its own task, which is what
     * actsof holds. In PH1PH2 form the same sum runs over the phase activities
     * and reproduces the value lqns reports there, so no form test is needed. An
     * entry with no activities, or any activity lqns left unreported, keeps the
     * raw attribute rather than a partial sum.
     */
    void aggregate_entry_procutil() {
        for (std::size_t e = 1; e <= sn_.nentries; ++e) {
            const std::size_t eidx = sn_.eshift + e;
            if (eidx >= sn_.actsof.size()) continue;
            const std::vector<std::size_t>& acts = sn_.actsof[eidx];
            if (acts.empty()) continue;
            double sum = 0.0;
            bool complete = true;
            for (std::size_t aidx : acts) {
                if (aidx >= raw_.procutil.size() || std::isnan(raw_.procutil[aidx])) {
                    complete = false;
                    break;
                }
                sum += raw_.procutil[aidx];
            }
            if (complete) raw_.procutil[eidx] = sum;
        }
    }

    /**
     * One `<activity>` and the calls it issues.
     *
     * @param ae          the element
     * @param owner_tput  throughput of the entry (phase form) or task, used
     *                    where lqns omits the activity's own
     * @param phase_form  true inside entry-phase-activities, where lqns omits
     *                    both throughput and proc-utilization
     */
    void read_activity(const xml::Element* ae, double owner_tput, bool phase_form) {
        const std::string aname = ae->attr("name");
        const std::size_t aidx = index_of(aname, lang::LqnElement::ACTIVITY);
        const std::vector<const xml::Element*> ar = ae->by_tag("result-activity");
        if (aidx && !ar.empty()) {
            const xml::Element* r = ar[0];
            raw_.util[aidx] = detail::attr_num(r, "utilization");
            raw_.phase1svct[aidx] = detail::attr_num(r, "service-time");
            raw_.procwaiting[aidx] = detail::attr_num(r, "proc-waiting");
            // Host residence of one execution: its demand plus the wait for the
            // host. proc-waiting is a part of service-time, so one that is
            // negative or exceeds it is not a measurement: lqns 6.2.31 writes
            // uninitialised values there for some phase activities (6.96e+252 in
            // its own 76-distributions model, 1.44e+161 in 94-5101-a2-q2b1) while
            // service-time stays sane. Such a row reports NaN.
            const double pw = raw_.procwaiting[aidx];
            const double st = raw_.phase1svct[aidx];
            raw_.residvisit[aidx] = (pw < 0 || (!std::isnan(st) && pw > st))
                                        ? detail::nan_value()
                                        : detail::attr_num(ae, "host-demand-mean") + pw;
            const double t = detail::attr_num(r, "throughput");
            // Each phase executes once per entry invocation, so an omitted
            // throughput there IS the entry's; filling it with zero would say
            // the activity never runs.
            raw_.tput[aidx] = std::isnan(t) && phase_form ? owner_tput : t;
            const double pu = detail::attr_num(r, "proc-utilization");
            if (!std::isnan(pu)) {
                raw_.procutil[aidx] = pu;
            } else if (phase_form) {
                const double hd = detail::attr_num(ae, "host-demand-mean");
                if (!std::isnan(owner_tput) && !std::isnan(hd)) raw_.procutil[aidx] = owner_tput * hd;
            }
        }
        if (!aidx) return;
        read_calls(ae, aname, "synch-call", "=>");
        read_calls(ae, aname, "asynch-call", "->");
    }

    void read_calls(const xml::Element* ae, const std::string& aname, const char* tag,
                    const char* arrow) {
        for (const xml::Element* ce : ae->by_tag(tag)) {
            const std::size_t cidx = call_index_of(aname + arrow + ce->attr("dest"));
            const std::vector<const xml::Element*> cr = ce->by_tag("result-call");
            if (cidx && !cr.empty()) raw_.callwaiting[cidx] = detail::attr_num(cr[0], "waiting");
        }
    }

    lqn::LqnModel<T> model_;
    LqnsOptions opt_;
    lqn::LqnStruct<T> sn_;
    LqnsRawAvg raw_;
    std::map<std::pair<int, std::string>, std::size_t> byname_;
    std::map<std::string, std::size_t> bycallname_;
    double runtime_ = 0.0;
    bool solved_ = false;
};

}  // namespace lqns
}  // namespace line

#endif  // LINE_SOLVERS_WRAPPERS_LQNS_SOLVER_LQNS_H
