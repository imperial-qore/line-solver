/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * @file
 * `ldes`: the native LDES engine behind the interface of `jline.cli.LdesCLI`.
 *
 * WHAT THIS BINARY IS FOR. `common/ldes` has been a GraalVM image of the JAVA
 * engine; this program is its replacement, built from
 * `cpp/include/line/solvers/ldes/`. Every client of that binary -- MATLAB's
 * `@SolverLDES/solveCli.m`, native Python's `wrappers/solver_ldes`, and the C++
 * client `wrappers/ldes/solver_ldes.h` -- speaks to it through exactly two
 * artefacts: the ARGUMENT VECTOR and the `ldes-result` DOCUMENT. Neither may
 * drift. A client is not recompiled when the engine changes hands, so an
 * argument this program rejects and the Java one accepted, or a key it spells
 * differently, is a silent breakage in three codebases at once.
 *
 * THE INTERFACE IS THEREFORE COPIED, not designed:
 *
 *   ldes solve <model.json> -o <result.json> [flags]
 *
 * with the flag set of `LdesCLI.handleSolveCommand` and the document shape of
 * `LDESResultIO.write`. Flags this engine cannot honour are REFUSED BY NAME
 * rather than ignored, which is the one deliberate difference from the AOT
 * image it replaces: that image ignored flags it predated, and an ignored
 * `--slotlength` silently ran a continuous-time simulation under a slotted
 * model's name. A refusal is visible; a silent default is not.
 *
 * A LAYEREDNETWORK document (`modelType: LayeredNetwork`) is dispatched to the
 * native LN engine, `ldes_ln_engine_solve`, and answered with the layered
 * document of `LDESResultIO.saveLN` (see `ln_result_json`). Flags that engine
 * has no counterpart for (transient, histograms, busy periods, warm starts,
 * slotted time, replications) are refused by name.
 *
 * WHAT IS NOT HERE. `--rest`/server mode belongs to `line_cli` and is refused
 * with the reason rather than accepted and dropped.
 */

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "line/io/lqn_json_reader.h"
#include "line/io/network_reader.h"
#include "line/solvers/ldes/ldes_engine.h"
#include "line/solvers/ldes/ldes_ln_engine.h"
#include "line/api/sn/sn_arvr_state_dependent_balance.h"
#include "line/solvers/wrappers/ldes/ldes_options.h"
#include "line/util/error.h"

namespace {

using line::ldes::LdesOptions;
using line::ldes::LdesResult;

void print_help() {
    std::cout
        << "LDES: discrete-event simulation engine for LINE models.\n\n"
        << "Usage: ldes solve <model.json> [-o <result.json>] [options]\n\n"
        << "Options:\n"
        << "  -s, --samples N          service completions to simulate (default 200000)\n"
        << "  -e, --maxevents N        event budget; overrides --samples\n"
        << "      --maxtime SECONDS    wall-clock budget\n"
        << "      --seed N             run seed (default 23000; -1 draws one)\n"
        << "      --method NAME        engine method (default 'default')\n"
        << "      --cnvgon             stop on the convergence check\n"
        << "      --cnvgtol X          relative tolerance of that check\n"
        << "      --cnvgbatch N        batches before the first check\n"
        << "      --cnvgchk N          events between checks\n"
        << "      --tranfilter NAME    mser5 | fixed | none\n"
        << "      --mserbatch N        MSER batch size\n"
        << "      --warmupfrac X       warmup fraction, for --tranfilter fixed\n"
        << "      --tranobs N          transient observation points over --timespan\n"
        << "      --cimethod NAME      obm | bm | spectral | none\n"
        << "      --obmoverlap X       overlap of the batch means\n"
        << "      --ciminbatch N       batches below which no CI is reported\n"
        << "      --ciminobs N         observations below which no CI is reported\n"
        << "      --spectrallowfreqfrac X   low-frequency fraction of the spectral CI\n"
        << "      --slotted            run on the slot lattice\n"
        << "      --slotlength X       slot length (implies --slotted)\n"
        << "      --replications N     independent replications\n"
        << "      --numthreads N       threads across replications\n"
        << "      --timespan T0,T1     transient run over [T0,T1]\n"
        << "      --busyperiod K       busy-period orders 1..K\n"
        << "      --busyperiod-subnet i,j,...   an extra busy-period target\n"
        << "      --initsol V          initial state, station-major, comma separated\n"
        << "      --initjobs J         job-level initial state, one row per job, rows ';'\n"
        << "                           separated: station,class,remaining,elapsed,qage,sage,order[,id]\n"
        << "      --trackjobs          export the final job-level state and tagged departures\n"
        << "      --export-histogram   fill the state histogram block\n"
        << "      --trajectory         fill the state trajectory block\n"
        << "      --respt-samples      record every per-visit response time\n"
        << "      --sample-path <N>    Export the exact sample path: N rows of events and LINE State\n"
        << "                           (one replication, no warmup removal)\n"
        << "  -h, --help               this text\n";
}

[[noreturn]] void fail(const std::string& msg) {
    std::cerr << "Error: " << msg << "\n";
    std::exit(1);
}

/** A flag the reference accepts and this engine cannot honour: say so. */
[[noreturn]] void refuse(const std::string& flag, const std::string& why) {
    std::cerr << "Error: " << flag << " is accepted by the Java engine but not by this one: "
              << why << ".\nRun the model through common/ldes.jar for it, rather than "
                        "taking a silently different simulation.\n";
    std::exit(1);
}

std::string need_value(int argc, char** argv, int& i, const std::string& flag) {
    if (i + 1 >= argc) fail(flag + " requires a value.");
    return std::string(argv[++i]);
}

std::vector<double> parse_doubles(const std::string& csv) {
    std::vector<double> out;
    std::stringstream ss(csv);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        if (!tok.empty()) out.push_back(std::atof(tok.c_str()));
    }
    return out;
}

std::vector<std::size_t> parse_indices(const std::string& csv) {
    std::vector<std::size_t> out;
    std::stringstream ss(csv);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        if (!tok.empty()) out.push_back(static_cast<std::size_t>(std::atol(tok.c_str())));
    }
    return out;
}

/** A JSON number the way the reference writes it: full round-trip precision. */
std::string num(double v) {
    if (std::isnan(v)) return "null";
    if (std::isinf(v)) return v > 0 ? "1e999" : "-1e999";
    char buf[40];
    std::snprintf(buf, sizeof(buf), "%.17g", v);
    return std::string(buf);
}

/** A (rows x cols) matrix as the nested array `LDESResultIO` emits. */
std::string mat_json(const line::Matrix<double>& m, std::size_t rows, std::size_t cols) {
    std::string s = "[";
    for (std::size_t i = 0; i < rows; ++i) {
        if (i) s += ", ";
        s += "[";
        for (std::size_t j = 0; j < cols; ++j) {
            if (j) s += ", ";
            const bool inside = (i < m.rows() && j < m.cols());
            s += num(inside ? m(i, j) : 0.0);
        }
        s += "]";
    }
    s += "]";
    return s;
}

/** One `[station][class][sample]` block of per-visit response times. */
std::string respt_block_json(const std::vector<std::vector<std::vector<double>>>& b) {
    std::string s = "[";
    for (std::size_t i = 0; i < b.size(); ++i) {
        if (i) s += ", ";
        s += "[";
        for (std::size_t k = 0; k < b[i].size(); ++k) {
            if (k) s += ", ";
            s += "[";
            for (std::size_t j = 0; j < b[i][k].size(); ++j) {
                if (j) s += ", ";
                s += num(b[i][k][j]);
            }
            s += "]";
        }
        s += "]";
    }
    s += "]";
    return s;
}

/** The per-visit response times as the nested `[station][class][sample]` array. */
std::string respt_samples_json(const LdesResult& r) {
    if (r.respTimeSamples.empty()) return std::string();
    return respt_block_json(r.respTimeSamples);
}

/**
 * The per-replication response times as the nested `[rep][station][class][sample]`
 * array, or empty when the run kept none (one path, or a transient run): the
 * engine fills `respTimeSamplesRep` only for replications >= 2.
 */
std::string respt_samples_rep_json(const LdesResult& r) {
    if (r.respTimeSamplesRep.size() < 2) return std::string();
    std::string s = "[";
    for (std::size_t q = 0; q < r.respTimeSamplesRep.size(); ++q) {
        if (q) s += ", ";
        s += respt_block_json(r.respTimeSamplesRep[q]);
    }
    s += "]";
    return s;
}

std::string str_json(const std::string& s) {
    std::string out = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') {
            out += '\\';
            out += c;
        } else if (c == '\n') {
            out += "\\n";
        } else {
            out += c;
        }
    }
    out += "\"";
    return out;
}

/**
 * The `ldes-result` document, key for key with `LDESResultIO.write`.
 *
 * The order of the keys is the reference's, and the blocks a run did not fill
 * are still emitted with their zero matrices: every client indexes this
 * document by key and by station row, and a missing block reads as a parse
 * failure rather than as an absent measurement.
 */

std::string sp_mat(const line::Matrix<double>& m) {
    std::string s = "[";
    for (std::size_t i = 0; i < m.rows(); ++i) {
        if (i) s += ", ";
        s += "[";
        for (std::size_t j = 0; j < m.cols(); ++j) {
            if (j) s += ", ";
            s += num(m(i, j));
        }
        s += "]";
    }
    return s + "]";
}

/** The `samplePath` block: t, events, statefulNodes, state, aggr, refusals, phases, unboundScripts, simTime. */
std::string sample_path_json(const line::ldes::LdesSamplePath& sp) {
    std::string s = "{\"t\": [";
    for (std::size_t k = 0; k < sp.t.size(); ++k) s += (k ? ", " : "") + num(sp.t[k]);
    s += "], \"events\": [";
    for (std::size_t k = 0; k < sp.events.size(); ++k) {
        s += k ? ", [" : "[";
        for (std::size_t c = 0; c < sp.events[k].size(); ++c) s += (c ? ", " : "") + num(sp.events[k][c]);
        s += "]";
    }
    s += "], \"statefulNodes\": [";
    for (std::size_t k = 0; k < sp.stateful_nodes.size(); ++k)
        s += (k ? ", " : "") + std::to_string(sp.stateful_nodes[k]);
    s += "], \"state\": [";
    for (std::size_t k = 0; k < sp.state.size(); ++k)
        s += (k ? ", " : "") + (sp.refusals[k].empty() ? sp_mat(sp.state[k]) : std::string("null"));
    s += "], \"aggr\": [";
    for (std::size_t k = 0; k < sp.aggr.size(); ++k) s += (k ? ", " : "") + sp_mat(sp.aggr[k]);
    s += "], \"refusals\": [";
    for (std::size_t k = 0; k < sp.refusals.size(); ++k)
        s += (k ? ", " : "") + (sp.refusals[k].empty() ? std::string("null") : str_json(sp.refusals[k]));
    s += "], \"phases\": [";
    for (std::size_t i = 0; i < sp.phases.size(); ++i) {
        s += i ? ", [" : "[";
        for (std::size_t k = 0; k < sp.phases[i].size(); ++k)
            s += (k ? ", " : "") + num(static_cast<double>(sp.phases[i][k]));
        s += "]";
    }
    s += "], \"unboundScripts\": " + std::to_string(sp.unbound_scripts);
    s += ", \"simTime\": " + num(sp.sim_time) + "}";
    return s;
}

std::string result_json(const LdesResult& r, const LdesOptions& o, double runtime,
                        std::size_t events) {
    const std::size_t S = r.nstations, C = r.nclasses;
    std::string s;
    s += "{\n";
    s += "  \"format\": \"ldes-result\",\n";
    s += "  \"version\": \"1.0\",\n";
    s += "  \"solver\": \"SolverLDES\",\n";
    s += "  \"method\": " + str_json(o.method) + ",\n";
    s += "  \"runtime\": " + num(runtime) + ",\n";
    // The engine's own verdict: these were written as constants, so a run that
    // stopped on `--cnvgon` reported `max_events` and 0 batches (closed 2026-11-14).
    s += std::string("  \"converged\": ") + (r.converged ? "true" : "false") + ",\n";
    s += std::string("  \"stoppingReason\": \"") +
         (r.stopping_reason == "sample_path" || r.stopping_reason == "max_time" ||
                  r.stopping_reason == "convergence"
              ? r.stopping_reason
              : std::string("max_events")) +
         "\",\n";
    s += "  \"convergenceBatches\": " + std::to_string(r.convergence_batches) + ",\n";
    s += "  \"totalSimulatedEvents\": " + std::to_string(events) + ",\n";

    s += "  \"dimensions\": {\"nstations\": " + std::to_string(S) +
         ", \"nclasses\": " + std::to_string(C) + ", \"nchains\": " + std::to_string(r.nchains) +
         ", \"stationNames\": [";
    for (std::size_t i = 0; i < r.station_names.size(); ++i) {
        if (i) s += ", ";
        s += str_json(r.station_names[i]);
    }
    s += "], \"classNames\": [";
    for (std::size_t i = 0; i < r.class_names.size(); ++i) {
        if (i) s += ", ";
        s += str_json(r.class_names[i]);
    }
    s += "]},\n";

    s += "  \"metrics\": {";
    s += "\"QN\": " + mat_json(r.QN, S, C);
    s += ", \"UN\": " + mat_json(r.UN, S, C);
    s += ", \"RN\": " + mat_json(r.RN, S, C);
    s += ", \"TN\": " + mat_json(r.TN, S, C);
    s += ", \"AN\": " + mat_json(r.AN, S, C);
    s += ", \"WN\": " + mat_json(r.WN, S, C);
    s += ", \"CN\": " + mat_json(r.CN, 1, C);
    s += ", \"XN\": " + mat_json(r.XN, 1, C);
    // The sibling-drop rate at a Join, where LossRate = ArvR - Tput does NOT
    // hold: ArvR counts the SIBLINGS offered and Tput the PARENT jobs released.
    // `LDESResultIO.write` puts it inside `metrics`, so it goes here and not in
    // an optional block of its own.
    if (!r.DropRateJoin.empty()) s += ", \"DropRateJoin\": " + mat_json(r.DropRateJoin, S, C);
    s += "},\n";

    // THE OPTIONAL BLOCKS, each written ONLY when the run measured it, exactly
    // as `LDESResultIO.write` gates them. A block emitted empty is not the same
    // as an absent one: `ldes_prob_from_histogram` and `getAvgBusyPeriod` both
    // treat presence as the claim that the measurement was taken.
    // GATED ON THE FLAG, not on the measurement. A transient run computes the
    // histogram whether or not anyone asked for it, and `LDESResultIO` writes
    // the block only when the flag was given; emitting it anyway would make
    // this engine's document differ from the reference's on every transient run.
    if (o.export_histogram && r.histogram_space.rows() > 0 && r.histogram_time.rows() > 0) {
        s += "  \"stateHistogram\": {";
        s += "\"space\": " + mat_json(r.histogram_space, r.histogram_space.rows(),
                                      r.histogram_space.cols());
        s += ", \"time\": " + mat_json(r.histogram_time, r.histogram_time.rows(), 1);
        if (r.traj_space.rows() > 0 && r.traj_time.rows() > 0) {
            s += ", \"trajSpace\": " +
                 mat_json(r.traj_space, r.traj_space.rows(), r.traj_space.cols());
            s += ", \"trajTime\": " + mat_json(r.traj_time, r.traj_time.rows(), 1);
        }
        s += "},\n";
    }

    if (!r.busy_periods.empty()) {
        s += "  \"busyPeriods\": {\"orders\": " +
             std::to_string(r.busy_periods[0].mean.size()) + ", \"targets\": [";
        for (std::size_t ti = 0; ti < r.busy_periods.size(); ++ti) {
            const LdesResult::BusyPeriodTarget& t = r.busy_periods[ti];
            if (ti) s += ", ";
            s += "{\"name\": " + str_json(t.name) + ", \"stations\": [";
            for (std::size_t k = 0; k < t.stations.size(); ++k) {
                if (k) s += ", ";
                s += std::to_string(t.stations[k]);
            }
            s += "], \"class\": " + std::to_string(t.job_class) + ", \"mean\": [";
            for (std::size_t k = 0; k < t.mean.size(); ++k) {
                if (k) s += ", ";
                s += num(t.mean[k]);
            }
            s += "], \"count\": [";
            for (std::size_t k = 0; k < t.count.size(); ++k) {
                if (k) s += ", ";
                s += num(t.count[k]);
            }
            s += "]}";
        }
        s += "]},\n";
    }

    // The job-level end state, in the --initjobs layout, so a run can be continued from it.
    if (o.track_jobs || o.init_jobs.rows() > 0) {
        s += "  \"jobState\": {\"finalJobs\": " +
             mat_json(r.finalJobs, r.finalJobs.rows(), r.finalJobs.cols());
        s += ", \"jobDepartures\": " +
             mat_json(r.jobDepartures, r.jobDepartures.rows(), r.jobDepartures.cols()) + "},\n";
    }

    // --sample-path: the recorded path, in the layout LDESResultIO writes.
    if (r.has_sample_path) s += "  \"samplePath\": " + sample_path_json(r.sample_path) + ",\n";

    if (!r.cache_metrics.empty()) {
        s += "  \"cacheMetrics\": {";
        bool first = true;
        for (std::map<std::string, line::ldes::LdesCacheMetrics>::const_iterator it =
                 r.cache_metrics.begin();
             it != r.cache_metrics.end(); ++it) {
            if (!first) s += ", ";
            first = false;
            const line::ldes::LdesCacheMetrics& cm = it->second;
            s += str_json(it->first) + ": {";
            s += "\"hit\": " + mat_json(cm.hit, cm.hit.rows(), cm.hit.cols());
            s += ", \"delayed\": " + mat_json(cm.delayed, cm.delayed.rows(), cm.delayed.cols());
            s += ", \"miss\": " + mat_json(cm.miss, cm.miss.rows(), cm.miss.cols());
            s += ", \"latency\": " + mat_json(cm.latency, cm.latency.rows(), cm.latency.cols());
            s += ", \"hitList\": " + mat_json(cm.hitList, cm.hitList.rows(), cm.hitList.cols());
            s += ", \"itemProb\": " + mat_json(cm.itemProb, cm.itemProb.rows(), cm.itemProb.cols());
            s += ", \"listCost\": " + mat_json(cm.listCost, cm.listCost.rows(), cm.listCost.cols());
            s += "}";
        }
        s += "},\n";
    }

    if (r.QNfcr.rows() > 0) {
        const std::size_t G = r.QNfcr.rows();
        s += "  \"fcr\": {\"nregions\": " + std::to_string(G);
        s += ", \"QNfcr\": " + mat_json(r.QNfcr, G, C);
        s += ", \"UNfcr\": " + mat_json(r.UNfcr, G, C);
        s += ", \"RNfcr\": " + mat_json(r.RNfcr, G, C);
        s += ", \"TNfcr\": " + mat_json(r.TNfcr, G, C);
        s += ", \"ANfcr\": " + mat_json(r.ANfcr, G, C);
        s += ", \"WNfcr\": " + mat_json(r.WNfcr, G, C);
        s += ", \"WeightNfcr\": " + mat_json(r.WeightNfcr, G, C);
        s += ", \"MemOccNfcr\": " + mat_json(r.MemOccNfcr, G, C);
        s += ", \"DropRateNfcr\": " + mat_json(r.DropRateNfcr, G, C);
        s += "},\n";
    }

    // Fork-join section metrics (getAvgFJ), TOP-LEVEL as the Java engine writes them: one row per Fork/Join pair,
    // named by "forks"/"joins", in fork-then-join node order. Steady state only, and only on a model with a pair.
    if (r.t.empty() && !r.fj_forks.empty() && r.FJTput.rows() == r.fj_forks.size()) {
        const std::size_t P = r.fj_forks.size();
        s += "  \"forkJoin\": {\"forks\": [";
        for (std::size_t p = 0; p < P; ++p) s += (p ? ", " : "") + str_json(r.fj_forks[p]);
        s += "], \"joins\": [";
        for (std::size_t p = 0; p < P; ++p) s += (p ? ", " : "") + str_json(r.fj_joins[p]);
        s += "]";
        s += ", \"FJQLen\": " + mat_json(r.FJQLen, P, C);
        s += ", \"FJRespT\": " + mat_json(r.FJRespT, P, C);
        s += ", \"FJTput\": " + mat_json(r.FJTput, P, C);
        s += "},\n";
    }

    // The reference gates the whole transient block on `--trajectory`, not on
    // the run being transient.
    // The samples appear at TOP LEVEL under --respt-samples and INSIDE the
    // transient block under --trajectory. Both spellings are the reference's,
    // and both are read: the C++ client takes whichever is present, MATLAB's
    // `sample()` and `sampleSys()` read the nested one and returned nothing
    // while only the top-level spelling existed.
    const std::string respt_json = respt_samples_json(r);
    if (o.export_trajectory && !r.t.empty()) {
        s += "  \"transient\": {\"t\": [";
        for (std::size_t k = 0; k < r.t.size(); ++k) {
            if (k) s += ", ";
            s += num(r.t[k]);
        }
        s += "]";
        const char* keys[3] = {"QNt", "UNt", "TNt"};
        const std::vector<std::vector<line::Matrix<double>>>* src[3] = {&r.QNt, &r.UNt, &r.TNt};
        for (int q = 0; q < 3; ++q) {
            s += std::string(", \"") + keys[q] + "\": [";
            for (std::size_t i = 0; i < src[q]->size(); ++i) {
                if (i) s += ", ";
                s += "[";
                for (std::size_t k = 0; k < (*src[q])[i].size(); ++k) {
                    if (k) s += ", ";
                    const line::Matrix<double>& mm = (*src[q])[i][k];
                    s += mat_json(mm, mm.rows(), mm.cols());
                }
                s += "]";
            }
            s += "]";
        }
        if (!respt_json.empty()) s += ", \"respTimeSamples\": " + respt_json;
        s += "},\n";
    }

    if (o.export_respt && !respt_json.empty())
        s += "  \"respTimeSamples\": " + respt_json + ",\n";
    // [rep][station][class][sample], right after the pooled block and only under --respt-samples with R >= 2.
    if (o.export_respt && o.replications >= 2) {
        const std::string rep_json = respt_samples_rep_json(r);
        if (!rep_json.empty()) s += "  \"respTimeSamplesRep\": " + rep_json + ",\n";
    }
    s += "  \"sampleCounts\": {";
    s += "\"QNSamples\": " + mat_json(r.QNSamples, S, C);
    s += ", \"UNSamples\": " + mat_json(r.UNSamples, S, C);
    s += ", \"RNSamples\": " + mat_json(r.RNSamples, S, C);
    s += ", \"TNSamples\": " + mat_json(r.TNSamples, S, C);
    s += "},\n";

    s += "  \"confidenceIntervals\": {";
    s += "\"QNCI\": " + mat_json(r.QNCI, S, C);
    s += ", \"UNCI\": " + mat_json(r.UNCI, S, C);
    s += ", \"RNCI\": " + mat_json(r.RNCI, S, C);
    s += ", \"TNCI\": " + mat_json(r.TNCI, S, C);
    s += ", \"ANCI\": " + mat_json(r.ANCI, S, C);
    s += ", \"WNCI\": " + mat_json(r.WNCI, S, C);
    s += "},\n";

    s += "  \"relativePrecision\": {";
    s += "\"QNRelPrec\": " + mat_json(r.QNRelPrec, S, C);
    s += ", \"UNRelPrec\": " + mat_json(r.UNRelPrec, S, C);
    s += ", \"RNRelPrec\": " + mat_json(r.RNRelPrec, S, C);
    s += ", \"TNRelPrec\": " + mat_json(r.TNRelPrec, S, C);
    s += "},\n";

    s += "  \"impatience\": {";
    s += "\"renegedCustomers\": " + mat_json(r.renegedCustomers, S, C);
    s += ", \"avgRenegingWaitTime\": " + mat_json(r.avgRenegingWaitTime, S, C);
    s += ", \"renegingRate\": " + mat_json(r.renegingRate, S, C);
    s += ", \"balkedCustomers\": " + mat_json(r.balkedCustomers, S, C);
    s += ", \"balkingProbability\": " + mat_json(r.balkingProbability, S, C);
    s += ", \"retriedCustomers\": " + mat_json(r.retriedCustomers, S, C);
    s += ", \"retrialDropped\": " + mat_json(r.retrialDropped, S, C);
    s += ", \"avgOrbitSize\": " + mat_json(r.avgOrbitSize, S, C);
    s += "}\n";
    s += "}\n";
    return s;
}

/** A 1-based (nidx+1) x 1 element column as the 1 x nidx row `LDESResultIO.saveLN` emits. */
/**
 * The instability cap the reference document carries: `LdesCLI` writes after `solver.getAvg()`, and
 * `NetworkSolver.getAvg` caps every finite-server open station whose offered load
 * rho = sum_r TN(i,r) / (c * lldpeak * rate(i,r)) reaches 1. Its UN becomes rho_r / rho_tot (station total 1)
 * and QN, RN of its open classes become Inf; WN, TN and AN are left alone, since WN was derived before the cap.
 * Exempt, as there: delays and the Source, a binding buffer (cap, classcap or a region), reneging, and a bulk
 * (batch-service) station, whose `rates` is per firing rather than per job. It restates the Java rule rather than
 * calling `mva::cap_unstable_open_stations`, which differs in the bulk exemption and would pull the MVA runner
 * into this CLI. Before 2026-11-14 the engine reported the raw simulated backlog of a saturated station (he_arr:
 * QN 222.9 against the reference's Inf).
 */
void ldes_cap_unstable_open_stations(const line::qn::NetworkStruct<double>& L, LdesResult& r) {
    const std::size_t M = L.nstations, K = L.nclasses;
    if (r.UN.rows() != M || r.TN.rows() != M || r.UN.cols() != K || r.TN.cols() != K) return;
    bool any_open = false;
    for (std::size_t k = 0; k < K; ++k)
        if (std::isinf(L.classes[k].population)) any_open = true;
    if (!any_open) return;
    const double dinf = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < M; ++i) {
        const double c = L.stations[i].nservers;
        if (std::isinf(c) || c <= 0.0) continue;
        if (L.stations[i].nodetype == line::qn::NodeType::Source) continue;
        bool exempt = (i < L.cap.size() && std::isfinite(L.cap[i]) && L.cap[i] >= 0.0);
        if (!exempt && i < L.classcap.size())
            for (double cc : L.classcap[i])
                if (std::isfinite(cc) && cc >= 0.0) { exempt = true; break; }
        if (!exempt)
            for (const auto& rg : L.regions)
                if (i < rg.members.size() && rg.members[i]) { exempt = true; break; }
        if (!exempt)
            for (line::lang::ImpatienceType it : L.stations[i].impatience)
                if (it == line::lang::ImpatienceType::RENEGING) { exempt = true; break; }
        if (!exempt)
            for (std::size_t k = 0; k < K; ++k)
                if (line::lang::process_is_batch(L.procid(i + 1, k + 1))) { exempt = true; break; }
        if (exempt) continue;
        double lldpeak = 1.0;
        for (double v : L.stations[i].lldscaling)
            if (!std::isnan(v) && !std::isinf(v) && v > lldpeak) lldpeak = v;
        std::vector<double> rho(K, 0.0);
        double rho_open = 0.0, rho_tot = 0.0;
        bool has_open = false;
        for (std::size_t k = 0; k < K; ++k) {
            const double rate = L.rates(i, k), t = r.TN(i, k);
            if (rate > 0.0 && t > 0.0) {
                rho[k] = t / (c * lldpeak * rate);
                rho_tot += rho[k];
                if (std::isinf(L.classes[k].population)) {
                    rho_open += rho[k];
                    has_open = true;
                }
            }
        }
        if (!(has_open && rho_open >= 1.0 && rho_tot > 0.0)) continue;
        for (std::size_t k = 0; k < K; ++k) {
            r.UN(i, k) = rho[k] / rho_tot;
            if (std::isinf(L.classes[k].population)) {
                if (r.RN.rows() == M && r.RN.cols() == K) r.RN(i, k) = dinf;
                if (r.QN.rows() == M && r.QN.cols() == K) r.QN(i, k) = dinf;
            }
        }
    }
}

/**
 * The per-JOB residence time the reference document carries as WN: `snGetResidTFromRespT`, which `LdesCLI` applies
 * through `solver.getAvg()` before writing. RN is per visit, so it is scaled by this station's visits over the
 * reference station's visits of the chain's reference class (or of every class in the chain when the chain names
 * none); an Immediate class (RN below FineTol) passes through and values below 10*FineTol read as zero. It restates
 * `mva::sn_get_residt_from_respt` rule for rule, because that header pulls the whole MVA runner into a CLI that
 * otherwise compiles the engine alone (the build went past ten minutes with it), and must change with it.
 */
line::Matrix<double> ldes_residt_from_respt(const line::qn::NetworkStruct<double>& L, const line::Matrix<double>& RN) {
    const std::size_t M = L.nstations, K = L.nclasses;
    line::Matrix<double> V(M, K, 0.0);
    for (std::size_t c = 0; c < L.nchains; ++c)
        for (std::size_t i = 0; i < M; ++i) {
            const std::size_t sf = L.stateful_of_station(i + 1);
            for (std::size_t k = 0; k < K; ++k) V(i, k) += L.visits[c](sf - 1, k);
        }
    const double fine = line::lang::GlobalConstants::FineTol;
    line::Matrix<double> WN(M, K, 0.0);
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k) {
            const bool is_place = L.stations[i].nodetype == line::qn::NodeType::Place;
            if ((L.disabled[i][k] && !is_place) || !(RN(i, k) > 0.0)) continue;
            if (RN(i, k) < fine) {
                WN(i, k) = RN(i, k);
                continue;
            }
            std::size_t c = L.nchains;
            for (std::size_t cc = 0; cc < L.nchains; ++cc)
                if (L.chains[cc][k]) c = cc;
            if (c == L.nchains) continue;
            const std::size_t rs = L.classes[k].refstat;
            double den = 0.0;
            if (L.refclass[c] > 0) {
                den = V(rs - 1, L.refclass[c] - 1);
            } else {
                for (std::size_t r : L.inchain[c]) den += V(rs - 1, r - 1);
            }
            if (den > 0.0) WN(i, k) = RN(i, k) * V(i, k) / den;
        }
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k)
            if (WN(i, k) < 10.0 * fine) WN(i, k) = 0.0;
    return WN;
}

std::string ln_row_json(const line::Matrix<double>& m, std::size_t nidx) {
    std::string s = "[[";
    for (std::size_t k = 1; k <= nidx; ++k) {
        if (k > 1) s += ", ";
        s += num(k < m.rows() ? m(k, 0) : 0.0);
    }
    return s + "]]";
}

/** A 1 x n row of a per-call or per-entry-stream measure, as `addMatrix` writes it. */
std::string ln_vec_json(const std::vector<double>& v) {
    std::string s = "[[";
    for (std::size_t k = 0; k < v.size(); ++k) {
        if (k) s += ", ";
        s += num(v[k]);
    }
    return s + "]]";
}

/**
 * The LAYERED `ldes-result` document, key for key with `LDESResultIO.saveLN`, in the JAR's
 * 0-based element index space (C++ element k is entry k-1 of every row and of `cacheMetrics`).
 *
 * UCallLN and TCallLN are per CALL (0-based call index, 1 x max(1, ncalls)) and UEntryClassLN per
 * entry stream (local entry index, 1 x max(1, nentries)), as Solver_ssj_ln sizes them. The CI
 * block is all null, as the JAR's layered engine leaves it.
 */
std::string ln_result_json(const line::lqn::LqnStruct<double>& lsn,
                           const line::ldes::engine::LnResult& r, const LdesOptions& o,
                           double runtime, bool respt) {
    const std::size_t n = lsn.nidx;
    // THE DOCUMENT CARRIES THE JAR ENGINE'S RAW CONVENTIONS, which differ from the LnResult table:
    // ULN is MEAN BUSY SERVERS, undivided, because every client divides it by hostReachMult itself
    // (Python getLNAvgTable); emitting the per-server figure would divide twice. QLN at a processor
    // and RLN at a task are 0, as Solver_ssj_ln writes them; the native engine measures both, and
    // LnResult keeps them for an in-process caller.
    line::Matrix<double> QLN = r.QLN, ULN = r.ULN, RLN = r.RLN;
    for (std::size_t k = 1; k <= n; ++k) {
        ULN(k, 0) *= lsn.host_reach_mult(k);
        if (k > lsn.hshift && k <= lsn.hshift + lsn.nhosts) QLN(k, 0) = 0.0;
        if (k > lsn.tshift && k <= lsn.tshift + lsn.ntasks) RLN(k, 0) = 0.0;
    }
    std::string s = "{\"format\": \"ldes-result\", \"version\": \"1.0\", "
                    "\"modelType\": \"LayeredNetwork\", \"solver\": \"LDES\", ";
    s += "\"method\": " + str_json(o.method) + ", \"runtime\": " + num(runtime) + ", ";
    // Why the run stopped, LDESResultIO.saveLN's key: a client flags timedOut on "max_time".
    s += std::string("\"stoppingReason\": \"") + (r.timed_out ? "max_time" : "max_events") + "\", ";
    s += "\"dimensions\": {\"nidx\": " + std::to_string(n) +
         ", \"nhosts\": " + std::to_string(lsn.nhosts) +
         ", \"ntasks\": " + std::to_string(lsn.ntasks) +
         ", \"nentries\": " + std::to_string(lsn.nentries) +
         ", \"nacts\": " + std::to_string(lsn.nacts) +
         ", \"ncalls\": " + std::to_string(lsn.ncalls) +
         ", \"tshift\": " + std::to_string(lsn.tshift) +
         ", \"eshift\": " + std::to_string(lsn.eshift) +
         ", \"ashift\": " + std::to_string(lsn.ashift) + ", \"names\": [";
    for (std::size_t k = 1; k <= n; ++k) {
        if (k > 1) s += ", ";
        s += str_json(k < lsn.names.size() ? lsn.names[k] : "Element" + std::to_string(k - 1));
    }
    s += "]}, \"metrics\": {";
    s += "\"QLN\": " + ln_row_json(QLN, n) + ", \"ULN\": " + ln_row_json(ULN, n);
    s += ", \"RLN\": " + ln_row_json(RLN, n) + ", \"WLN\": " + ln_row_json(r.WLN, n);
    s += ", \"TLN\": " + ln_row_json(r.TLN, n) + ", \"ALN\": " + ln_row_json(r.ALN, n);
    s += ", \"ZLN\": " + ln_row_json(r.ZLN, n);
    s += ", \"UCallLN\": " + ln_vec_json(r.UCallLN) + ", \"TCallLN\": " + ln_vec_json(r.TCallLN);
    s += ", \"UEntryClassLN\": " + ln_vec_json(r.UEntryClassLN) + "}, ";
    s += "\"confidenceIntervals\": {\"QLNCI\": null, \"ULNCI\": null, \"RLNCI\": null, "
         "\"TLNCI\": null}";
    if (!r.cache_task.empty()) {
        s += ", \"cacheMetrics\": [";
        for (std::size_t i = 0; i < r.cache_task.size(); ++i) {
            if (i) s += ", ";
            s += "{\"cacheTaskIdx\": " + std::to_string(r.cache_task[i] - 1) +
                 ", \"itemEntryIdx\": " + std::to_string(r.cache_entry[i] - 1) +
                 ", \"hitProb\": " + num(r.cache_hit[i]) + ", \"missProb\": " +
                 num(r.cache_miss[i]) + ", \"delayedProb\": " + num(r.cache_delayed[i]) +
                 ", \"readRate\": " + num(r.cache_read_rate[i]) + "}";
        }
        s += "]";
    }
    if (respt) {
        s += ", \"entryRespTimeSamples\": [";
        for (std::size_t e = 0; e < r.entry_resp_samples.size(); ++e) {
            if (e) s += ", ";
            s += "[";
            for (std::size_t j = 0; j < r.entry_resp_samples[e].size(); ++j) {
                if (j) s += ", ";
                s += num(r.entry_resp_samples[e][j]);
            }
            s += "]";
        }
        s += "]";
    }
    return s + "}\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        print_help();
        return 1;
    }
    const std::string cmd = argv[1];
    if (cmd == "-h" || cmd == "--help") {
        print_help();
        return 0;
    }
    if (cmd != "solve") {
        std::cerr << "Error: unknown command '" << cmd << "'. The only command is 'solve'.\n";
        return 1;
    }
    if (argc < 3) fail("solve requires a model file.");

    const std::string model_path = argv[2];
    std::string output_path;
    LdesOptions o;
    bool have_samples = false, have_events = false;
    std::vector<std::string> given;  // every flag passed, for the layered path's refusals

    for (int i = 3; i < argc; ++i) {
        const std::string a = argv[i];
        given.push_back(a);
        if (a == "-o") {
            output_path = need_value(argc, argv, i, a);
        } else if (a == "-s" || a == "--samples") {
            o.samples = static_cast<std::size_t>(std::atol(need_value(argc, argv, i, a).c_str()));
            have_samples = true;
        } else if (a == "-e" || a == "--maxevents") {
            o.events = static_cast<std::size_t>(std::atol(need_value(argc, argv, i, a).c_str()));
            have_events = true;
        } else if (a == "--maxtime") {
            o.timeout = std::atof(need_value(argc, argv, i, a).c_str());
        } else if (a == "--seed") {
            o.seed = std::atol(need_value(argc, argv, i, a).c_str());
        } else if (a == "--method") {
            o.method = need_value(argc, argv, i, a);
        } else if (a == "--cnvgon") {
            o.cnvgon = true;
        } else if (a == "--cnvgtol") {
            o.cnvgtol = std::atof(need_value(argc, argv, i, a).c_str());
        } else if (a == "--cnvgbatch") {
            o.cnvgbatch = std::atoi(need_value(argc, argv, i, a).c_str());
        } else if (a == "--cnvgchk") {
            o.cnvgchk = std::atoi(need_value(argc, argv, i, a).c_str());
        } else if (a == "--tranfilter") {
            o.tranfilter = need_value(argc, argv, i, a);
        } else if (a == "--mserbatch") {
            o.mserbatch = std::atoi(need_value(argc, argv, i, a).c_str());
        } else if (a == "--tranobs") {
            o.tranobs = std::atoi(need_value(argc, argv, i, a).c_str());
            if (o.tranobs <= 0) fail("--tranobs must be positive.");
        } else if (a == "--warmupfrac") {
            o.warmupfrac = std::atof(need_value(argc, argv, i, a).c_str());
        } else if (a == "--cimethod") {
            o.cimethod = need_value(argc, argv, i, a);
        } else if (a == "--obmoverlap") {
            o.obmoverlap = std::atof(need_value(argc, argv, i, a).c_str());
        } else if (a == "--ciminbatch") {
            o.ciminbatch = std::atoi(need_value(argc, argv, i, a).c_str());
        } else if (a == "--ciminobs") {
            o.ciminobs = std::atoi(need_value(argc, argv, i, a).c_str());
        } else if (a == "--spectrallowfreqfrac") {
            o.spectral_low_freq_frac = std::atof(need_value(argc, argv, i, a).c_str());
        } else if (a == "--slotted") {
            o.slotted = true;
        } else if (a == "--slotlength") {
            o.slot_length = std::atof(need_value(argc, argv, i, a).c_str());
            o.slotted = true;  // the reference lets --slotlength imply --slotted
        } else if (a == "--replications") {
            o.replications = std::atoi(need_value(argc, argv, i, a).c_str());
        } else if (a == "--numthreads") {
            o.numthreads = std::atoi(need_value(argc, argv, i, a).c_str());
        } else if (a == "--timespan") {
            const std::vector<double> t = parse_doubles(need_value(argc, argv, i, a));
            if (t.size() != 2) fail("--timespan takes T0,T1.");
            o.has_timespan = true;
            o.t0 = t[0];
            o.t1 = t[1];
        } else if (a == "--busyperiod") {
            o.busy_period_orders = std::atoi(need_value(argc, argv, i, a).c_str());
        } else if (a == "--busyperiod-subnet") {
            o.busy_period_subnets.push_back(parse_indices(need_value(argc, argv, i, a)));
        } else if (a == "--initsol") {
            o.init_sol = parse_doubles(need_value(argc, argv, i, a));
        } else if (a == "--initjobs") {
            const std::string v = need_value(argc, argv, i, a);
            std::vector<std::vector<double>> rows;
            std::size_t at = 0;
            while (at <= v.size()) {
                const std::size_t semi = std::min(v.find(';', at), v.size());
                if (semi > at) rows.push_back(parse_doubles(v.substr(at, semi - at)));
                at = semi + 1;
            }
            const std::size_t ncols = rows.empty() ? 0 : rows[0].size();
            for (std::size_t r = 0; r < rows.size(); ++r)
                if (rows[r].size() != ncols) fail("--initjobs rows must have the same length.");
            o.init_jobs = line::Matrix<double>(rows.size(), ncols, 0.0);
            for (std::size_t r = 0; r < rows.size(); ++r)
                for (std::size_t c = 0; c < ncols; ++c) o.init_jobs(r, c) = rows[r][c];
        } else if (a == "--trackjobs") {
            o.track_jobs = true;
        } else if (a == "--export-histogram") {
            o.export_histogram = true;
        } else if (a == "--trajectory") {
            o.export_trajectory = true;
        } else if (a == "--respt-samples") {
            o.export_respt = true;
        } else if (a == "--sample-path") {
            // The reference's messages, verbatim (LdesCLI): Integer.parseInt is strict.
            if (i + 1 >= argc) fail("--sample-path requires the number of rows.");
            const std::string v(argv[++i]);
            char* end = nullptr;
            errno = 0;
            const long n = std::strtol(v.c_str(), &end, 10);
            if (v.empty() || *end != '\0' || errno == ERANGE || n > 2147483647L || n < -2147483648L ||
                std::isspace(static_cast<unsigned char>(v[0])))
                fail("Invalid sample-path value.");
            if (n <= 0) fail("--sample-path requires a positive number of rows.");
            o.sample_path_events = static_cast<int>(n);
        } else if (a == "--rest") {
            refuse(a, "server mode belongs to line-cli, not to this binary");
        } else if (a == "-h" || a == "--help") {
            print_help();
            return 0;
        } else {
            fail("unknown option '" + a + "'.");
        }
    }
    if (have_events && !have_samples) o.samples = o.events;

    try {
        // A LayeredNetwork takes the native LN engine (the twin of Solver_ssj_ln) and the layered
        // document, as LdesCLI routes it to its own. That engine reads --samples/--maxevents,
        // --seed and the wall-clock --maxtime (Solver_ssj_ln's options.timeout); the flags that
        // change WHAT is simulated or reported are refused by name, where the JAR refuses
        // --timespan/--trajectory/--sample-path and silently ignores the rest, and the estimation
        // knobs (--cimethod, --warmup*, ...) are ignored exactly as the JAR's layered engine ignores
        // them. Method 'ssj' is the JAR layered analyzer's alias of 'default'.
        if (line::io::is_layered_json(model_path)) {
            if (o.sample_path_events > 0)
                fail("--sample-path is a Network-path option; the layered engine has no LINE State "
                     "layout to record.");
            static const char* const network_only[] = {
                "--timespan", "--tranobs", "--trajectory", "--export-histogram", "--busyperiod",
                "--busyperiod-subnet", "--initsol", "--initjobs", "--trackjobs", "--slotted",
                "--slotlength", "--replications"};
            for (const std::string& g : given)
                for (const char* f : network_only)
                    if (g == f)
                        fail(g + " is a Network-path option; the layered engine reports the steady "
                                 "state of one replication only.");
            if (o.method != "default" && o.method != "ssj")
                fail("method '" + o.method + "' is not a layered LDES method; use 'default' or 'ssj'.");
            const line::lqn::LqnStruct<double> lsn =
                line::io::read_layered_model<double>(model_path);
            const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
            const line::ldes::engine::LnResult r = line::ldes::ldes_ln_engine_solve(lsn, o);
            const double runtime =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            const std::string doc = ln_result_json(lsn, r, o, runtime, o.export_respt);
            if (output_path.empty()) {
                std::cout << doc;
            } else {
                std::ofstream out(output_path.c_str());
                if (!out) fail("cannot write '" + output_path + "'.");
                out << doc;
            }
            std::cerr << "LDES analysis [method: default; type: approximate, randomized; lang: cpp; "
                         "native LN engine] completed in " << runtime << "s. Iterations: "
                      << r.events << ".\n";
            return 0;
        }
        // A sample path is one realisation: never an average of replications.
        if (o.sample_path_events > 0) o.replications = 1;
        line::qn::Network<double> model = line::io::read_network_json<double>(model_path);
        const line::qn::NetworkStruct<double>& sn = model.get_struct();

        // WALL time, not std::clock(): the replications run on a thread pool, and CPU time summed over the
        // threads would report the serial cost of a run that took a fraction of it.
        const std::chrono::steady_clock::time_point t_start = std::chrono::steady_clock::now();
        LdesResult r = line::ldes::ldes_engine_solve(sn, o);
        const double runtime =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        // WN IS THE PER-JOB RESIDENCE TIME, not the per-visit response time: the reference's `LdesCLI` writes the
        // document after `solver.getAvg()`, whose `snGetResidTFromRespT` scales RN by V(i,r)/V(ref) and whose
        // `SnArvRStateDependentBalance` then re-derives AN and WN at the stations a JSQ/SQ dispatcher feeds. The
        // engine's single-visit WN = RN reported half the reference on a Bernoulli feedback loop with V = 2
        // (imf_off: 4.90676 against 9.81351 at seed 23000; closed 2026-11-14).
        if (r.RN.rows() == sn.nstations && r.RN.cols() == sn.nclasses) {
            r.WN = ldes_residt_from_respt(sn, r.RN);
            if (r.AN.rows() == sn.nstations && r.TN.rows() == sn.nstations)
                line::sn::sn_arvr_state_dependent_balance(sn, r.AN, r.TN, &r.WN);
        }
        // WNCI: WN is RN times the visit ratio, so its half-width scales by the same
        // WN/RN. It used to be left at 0; the JAR copies RNCI, which is the same
        // number at a single-visit station and too narrow under feedback (closed 2026-11-14).
        if (r.RNCI.rows() == r.RN.rows() && r.RNCI.cols() == r.RN.cols() &&
            r.WN.rows() == r.RN.rows() && r.WN.cols() == r.RN.cols()) {
            r.WNCI = r.RNCI;
            for (std::size_t i = 0; i < r.RN.rows(); ++i)
                for (std::size_t k = 0; k < r.RN.cols(); ++k) {
                    const double rn = r.RN(i, k), wn = r.WN(i, k);
                    if (rn > 0.0 && std::isfinite(rn) && std::isfinite(wn)) r.WNCI(i, k) = r.RNCI(i, k) * (wn / rn);
                }
        }
        ldes_cap_unstable_open_stations(sn, r);

        // The events the run SIMULATED, as the reference's `totalEventCount` counts them, not the budget: a run
        // that converges, times out or ends its sample path early spent fewer, and a client planning a run
        // length from the budget overstates N (closed 2026-11-14).
        const std::string doc = result_json(r, o, runtime,
                                            static_cast<std::size_t>(std::max<long long>(0, r.total_simulated_events)));
        if (output_path.empty()) {
            std::cout << doc;
        } else {
            std::ofstream out(output_path.c_str());
            if (!out) fail("cannot write '" + output_path + "'.");
            out << doc;
        }
        std::cerr << "LDES analysis [method: " << o.method
                  << "; type: approximate, randomized; lang: cpp] completed in " << runtime
                  << "s. Iterations: " << o.samples << ".\n";
        return 0;
    } catch (const line::UnsupportedError& e) {
        std::cerr << "Error: [" << e.id() << "] " << e.what() << "\n";
        return 2;
    } catch (const line::Error& e) {
        // Same exit status as before; only the vocabulary id is added to the line.
        std::cerr << "Error: [" << e.id() << "] " << e.what() << "\n";
        return 1;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}
