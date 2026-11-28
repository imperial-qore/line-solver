/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_COVERAGE_H
#define LINE_LANG_LAL_COVERAGE_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): the coverage matrix of LAL against the model
 * features LINE can declare. Port of python/line_solver/lal/coverage.py.
 *
 * LAL captures ALL and ONLY the Markovian models LINE declares. This is the
 * checked-in record of that claim, one row per feature, so that a feature
 * LINE gains and LAL does not cover shows up as a missing row rather than as
 * a silent gap. Columns: `family` and `feature` (what LINE declares),
 * `status` (`accepted`, `refused` or `gap`), `hand` (expressible by
 * hand-declared agents), `embedded` (expressible by embedding the LINE
 * object), `solvers` (LAL solver paths that interpret it) and `reason`.
 */

#include <string>
#include <vector>

namespace line {
namespace lal {

/** One row of the coverage matrix. */
struct CoverageRow {
    std::string family, feature, status, hand, embedded, solvers, reason;
};

/** The coverage matrix (`coverage_table`), one row per feature, in the reference order. */
inline std::vector<CoverageRow> coverage_table() {
    const std::string ALL = "CTMC, SSA(serial)";
    std::vector<CoverageRow> rows;
    auto row = [&](const std::string& family, const std::string& feature, const std::string& status,
                   const std::string& hand, const std::string& embedded, const std::string& solvers,
                   const std::string& reason = std::string()) {
        rows.push_back(CoverageRow{family, feature, status, hand, embedded, solvers, reason});
    };
    // --- laws
    // MMPP is the MAP (Q - diag(lambda), diag(lambda)) and MarkedMMPP the MMAP
    // with diagonal marked blocks; both are stored under those process types
    // (Distrib::mmpp, Distrib::marked_mmpp), as in every codebase.
    for (const char* law : {"Exp", "Erlang", "HyperExp", "PH", "APH", "Coxian", "Cox2", "MAP", "MMPP2", "MMPP",
                            "MarkedMAP (MMAP)", "MarkedMMPP", "MPH"})
        row("Law", law, "accepted", "yes (phases as states)", "yes", ALL + ", MAM where recognized");
    row("Law", "BMAP (arrivals)", "accepted", "yes (phases as states)", "yes", ALL,
        "a batch arc departs the Source once per job and lands each job where it is routed; a BMAP "
        "service (bulk server) is refused by SolverCTMC");
    row("Law", "Immediate", "accepted", "yes (immediate action)", "yes", ALL,
        "zero-time: vanishing states are eliminated");
    row("Law", "Disabled", "accepted", "yes (no transition)", "yes", ALL);
    for (const char* law : {"Det", "Uniform", "Gamma", "Pareto", "Weibull", "Lognormal", "LogLogistic", "Normal",
                            "Expolynomial", "MassAtOrigin", "Defective", "Prior", "MultivariateNormal"})
        row("Law", law, "refused", "no", "no", "", "non-Markovian holding time");
    for (const char* law : {"ME", "CME", "RAP"})
        row("Law", law, "refused", "no", "no", "", "matrix-exponential law with no CTMC representation in general");
    for (const char* law : {"DMAP", "MMDP", "MMDP2"}) row("Law", law, "refused", "no", "no", "", "discrete-time process");
    for (const char* law : {"NHPP", "NNPP", "MAPt", "PHt", "MMAPt", "MPHt", "BMMAPt"})
        row("Law", law, "refused", "no", "no", "", "time-inhomogeneous process");
    for (const char* law : {"Geometric", "Binomial", "NegBinomial", "Poisson", "Zipf", "Empirical", "Bernoulli",
                            "DiscreteUniform", "DiscreteSampler", "EmpiricalCdf"})
        row("Law", std::string(law) + " (holding time or batch size)", "refused", "no", "no", "",
            "discrete law; accepted only as a cache popularity or fork task count");
    row("Law", "Replayer, Trace", "refused", "no", "no", "", "trace-driven");
    // --- network nodes and features
    for (const char* node : {"Source", "Sink", "Queue", "Delay", "Router", "ClassSwitch", "Fork", "Join", "Cache",
                             "Place", "Transition", "Logger"})
        row("Node", node, "accepted", "yes (agents with typed state)", "yes, one agent per node", ALL,
            "non-stateful nodes are agents on the routing paths they lie on (sn.rtnodes)");
    for (const char* sched : {"FCFS", "LCFS", "LCFSPR", "LCFSPI", "PS", "DPS", "GPS", "INF", "RAND/SIRO", "HOL",
                              "SEPT", "LEPT", "POLLING", "LPS", "PSPRIO/DPSPRIO/GPSPRIO",
                              "FCFS/LCFS priority and preemptive variants", "PAS/OI", "RR", "EXT (at a Source)"})
        row("Scheduling", sched, "accepted", "yes", "yes", ALL);
    for (const char* sched : {"EDD", "EDF", "SETF", "FSP"})
        row("Scheduling", sched, "refused", "no", "no", "",
            "deadline/elapsed-time policies need a per-job clock outside a memoryless CTMC");
    for (const char* sched : {"SJF", "LJF", "SRPT", "SRPTPRIO", "PSJF", "LRPT", "FB/LAS"})
        row("Scheduling", sched, "refused", "no", "no", "",
            "size-based policies order jobs by their size, remaining or attained service, a per-job "
            "quantity outside a memoryless CTMC; SolverCTMC refuses them in every codebase");
    for (const char* routing : {"PROB", "RAND", "RROBIN", "WRROBIN", "JSQ", "SQ", "SDR", "FIRING", "DISABLED"})
        row("Routing", routing, "accepted", "yes (functional weights for state-dependent rules)", "yes", ALL);
    for (const char* feature : {"finite capacity, drop rules (DROP, BAS, BBS, RSRD, WAITQ)",
                                "multiserver, heterogeneous servers", "load/class/joint/global dependence",
                                "class priorities", "reneging (Exp patience)", "retrial (Exp, unlimited)", "balking",
                                "breakdown and repair", "polling (switchover)", "switchover times",
                                "negative signals and catastrophes", "immediate feedback", "marked arrivals (MMAP)",
                                "cache replacement RR/FIFO/SFIFO/LRU/HLRU/CLIMB/QLRU, item sizes, retrieval",
                                "fork-join (closed classes)",
                                "Petri-net modes, inhibitors, priorities, weights, firing-rate dependence"})
        row("Network feature", feature, "accepted", "yes", "yes", ALL);
    // A DROP region is a filter on this port's enumerated space
    // (`ctmc_filter_regions`) and a WAITQ region is read from the augmented
    // region walk (`solver_ctmc_waitq`), which fills the LAL collect itself.
    row("Network feature", "finite capacity regions (DROP or WAITQ)", "accepted", "yes", "yes", ALL,
        "read from SolverCTMC's augmented region generator: a refused job's arc carries its departure but "
        "no arrival, and a release carries the arrival of each job it lets in");
    row("Network feature", "fork-join with open classes, quorum or partial joins", "accepted", "yes", "yes", ALL,
        "a partial join fires on its quorum; an open chain through a Fork is truncated at the cutoff, "
        "which is how many fork-join jobs may be in progress at once");
    row("Network feature", "server parallelism (FCFS)", "accepted", "yes", "yes", ALL,
        "a class-r job holds n_r servers for its whole service; head-of-line jobs start while they fit");
    row("Network feature", "setup and delay-off (FCFS)", "accepted", "yes", "yes", ALL,
        "servers are OFF, in SETUP, ACTIVE or in DELAYOFF, with SETUP and DELAYOFF clock actions; "
        "SolverCTMC serves it at FCFS stations");
    row("Network feature", "retrial with an attempt limit (open class, LINEAR policy)", "accepted", "yes", "yes",
        ALL, "the orbit is split by the retries each job has failed; a job failing its last allowed retry is lost");
    row("Network feature", "batch arrivals (Source.set_arrival_batch)", "refused", "no", "no", "",
        "discrete batch-size law (a BMAP expresses Markovian batches)");
    row("Network feature", "fluid places and transitions", "refused", "no", "no", "", "fluid, not a CTMC");
    row("Network feature", "Markovian features SolverCTMC refuses", "gap", "case by case", "no", "",
        "the embedding reads SolverCTMC's generator, so its refusal is the embedding's");
    // --- other families
    row("Family", "Environment (competing PH clocks, kernel arcs)", "accepted", "yes", "yes", ALL,
        // resetStateFun is carried per arc by env::Environment
        // (set_state_reset), the same field SolverEnv statevec reads
        "reset: keep, queue-length maps (clear, callables), resetStateFun");
    row("Family", "Environment with a non-Markovian holding law", "refused", "no", "no", "", "semi-Markov");
    row("Family", "LayeredNetwork (infinite-server tasks)", "accepted", "yes", "yes, through LQN2QN", ALL,
        "LINE's own LQN2QN translation; what it refuses, LAL refuses");
    row("Family", "LayeredNetwork with a finite task multiplicity", "accepted", "yes", "yes, through LQN2QN", ALL,
        "LQN2QN admits a finite-multiplicity task through a WAITQ finite capacity region, which embeds "
        "(see the finite capacity regions row)");
    row("Family", "MarkovProcess", "accepted", "yes", "yes, one agent", ALL);
    row("Family", "MarkovChain", "accepted", "yes (discrete-time agent)", "yes, one agent", "CTMC",
        "one part only; throughputs are per-step frequencies; SSA refuses it");
    row("Family", "Workflow (series-parallel)", "accepted", "yes", "yes, labelled by activity", ALL);
    row("Family", "Workflow (not series-parallel)", "accepted", "yes", "yes, completion events only", ALL,
        "LINE's block reduction does not attribute phases to activities");
    return rows;
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_COVERAGE_H
