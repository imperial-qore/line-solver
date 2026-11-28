package jline.lang.lal;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

/**
 * Coverage matrix of LAL against the model features LINE can declare (Python
 * {@code lal/coverage.py}).
 *
 * <p>LAL captures all and only the Markovian models LINE declares. This class
 * is the checked-in record of that claim, one row per feature, so that a
 * feature LINE gains and LAL does not cover shows up as a missing row rather
 * than as a silent gap. Columns: {@code Family} and {@code Feature} (what LINE
 * declares), {@code Status} ({@code accepted}, {@code refused} or {@code gap}),
 * {@code Hand} (expressible by hand-declared agents), {@code Embedded}
 * (expressible by embedding the LINE object), {@code Solvers} (LAL solver
 * paths that interpret it) and {@code Reason}.
 */
public final class LalCoverage {
    private LalCoverage() {}

    private static final String ALL = "CTMC, SSA(serial)";
    private static final List<String[]> ROWS = build();

    private static void row(List<String[]> rows, String family, String feature, String status, String hand,
                            String embedded, String solvers, String reason) {
        rows.add(new String[]{family, feature, status, hand, embedded, solvers, reason});
    }

    private static List<String[]> build() {
        List<String[]> r = new ArrayList<String[]>();
        // --- laws
        // MMPP is the MAP (Q - diag(lambda), diag(lambda)) and MarkedMMPP the MMAP with
        // diagonal marked blocks; each is stored, gated and solved as that process.
        for (String law : new String[]{"Exp", "Erlang", "HyperExp", "PH", "APH", "Coxian", "Cox2", "MAP", "MMPP2",
                "MMPP", "MarkedMAP (MMAP)", "MarkedMMPP", "MPH"}) {
            row(r, "Law", law, "accepted", "yes (phases as states)", "yes", ALL + ", MAM where recognized", "");
        }
        row(r, "Law", "BMAP (arrivals)", "accepted", "yes (phases as states)", "yes", ALL,
                "a batch arc departs the Source once per job and lands each job where it is routed; a BMAP "
                        + "service (bulk server) is refused by SolverCTMC");
        row(r, "Law", "Immediate", "accepted", "yes (immediate action)", "yes", ALL,
                "zero-time: vanishing states are eliminated");
        row(r, "Law", "Disabled", "accepted", "yes (no transition)", "yes", ALL, "");
        for (String law : new String[]{"Det", "Uniform", "Gamma", "Pareto", "Weibull", "Lognormal", "LogLogistic", "Normal",
                "Expolynomial", "MassAtOrigin", "Defective", "Prior", "MultivariateNormal"}) {
            row(r, "Law", law, "refused", "no", "no", "", "non-Markovian holding time");
        }
        for (String law : new String[]{"ME", "CME", "RAP"}) {
            row(r, "Law", law, "refused", "no", "no", "", "matrix-exponential law with no CTMC representation in general");
        }
        for (String law : new String[]{"DMAP", "MMDP", "MMDP2"}) {
            row(r, "Law", law, "refused", "no", "no", "", "discrete-time process");
        }
        for (String law : new String[]{"NHPP", "NNPP", "MAPt", "PHt", "MMAPt", "MPHt", "BMMAPt"}) {
            row(r, "Law", law, "refused", "no", "no", "", "time-inhomogeneous process");
        }
        for (String law : new String[]{"Geometric", "Binomial", "NegBinomial", "Poisson", "Zipf", "Empirical", "Bernoulli",
                "DiscreteUniform", "DiscreteSampler", "EmpiricalCdf"}) {
            row(r, "Law", law + " (holding time or batch size)", "refused", "no", "no", "",
                    "discrete law; accepted only as a cache popularity or fork task count");
        }
        row(r, "Law", "Replayer, Trace", "refused", "no", "no", "", "trace-driven");
        // --- network nodes and features
        for (String node : new String[]{"Source", "Sink", "Queue", "Delay", "Router", "ClassSwitch", "Fork", "Join", "Cache",
                "Place", "Transition", "Logger"}) {
            row(r, "Node", node, "accepted", "yes (agents with typed state)", "yes, one agent per node", ALL,
                    "non-stateful nodes are agents on the routing paths they lie on (sn.rtnodes)");
        }
        for (String sched : new String[]{"FCFS", "LCFS", "LCFSPR", "LCFSPI", "PS", "DPS", "GPS", "INF", "RAND/SIRO", "HOL",
                "SEPT", "LEPT", "POLLING", "LPS", "PSPRIO/DPSPRIO/GPSPRIO",
                "FCFS/LCFS priority and preemptive variants", "PAS/OI", "RR", "EXT (at a Source)"}) {
            row(r, "Scheduling", sched, "accepted", "yes", "yes", ALL, "");
        }
        for (String sched : new String[]{"EDD", "EDF", "SETF", "FSP"}) {
            row(r, "Scheduling", sched, "refused", "no", "no", "",
                    "deadline/elapsed-time policies need a per-job clock outside a memoryless CTMC");
        }
        for (String sched : new String[]{"SJF", "LJF", "SRPT", "SRPTPRIO", "PSJF", "LRPT", "FB/LAS"}) {
            row(r, "Scheduling", sched, "refused", "no", "no", "",
                    "size-based policies order jobs by their size, remaining or attained service, a per-job "
                            + "quantity outside a memoryless CTMC; SolverCTMC refuses them in every codebase");
        }
        for (String routing : new String[]{"PROB", "RAND", "RROBIN", "WRROBIN", "JSQ", "SQ", "SDR", "FIRING", "DISABLED"}) {
            row(r, "Routing", routing, "accepted", "yes (functional weights for state-dependent rules)", "yes", ALL, "");
        }
        for (String feature : new String[]{"finite capacity, drop rules (DROP, BAS, BBS, RSRD, WAITQ)",
                "multiserver, heterogeneous servers", "load/class/joint/global dependence",
                "class priorities", "reneging (Exp patience)", "retrial (Exp, unlimited)", "balking",
                "breakdown and repair", "polling (switchover)", "switchover times",
                "negative signals and catastrophes", "immediate feedback", "marked arrivals (MMAP)",
                "cache replacement RR/FIFO/SFIFO/LRU/HLRU/CLIMB/QLRU, item sizes, retrieval",
                "fork-join (closed classes)", "Petri-net modes, inhibitors, priorities, weights, firing-rate dependence"}) {
            row(r, "Network feature", feature, "accepted", "yes", "yes", ALL, "");
        }
        row(r, "Network feature", "finite capacity regions (DROP or WAITQ)", "accepted", "yes", "yes", ALL,
                "read from SolverCTMC's augmented region generator: a refused job's arc carries its departure but "
                        + "no arrival, and a release carries the arrival of each job it lets in");
        row(r, "Network feature", "fork-join with open classes, quorum or partial joins", "accepted", "yes", "yes", ALL,
                "a partial join fires on its quorum; an open chain through a Fork is truncated at the cutoff, "
                        + "which is how many fork-join jobs may be in progress at once");
        row(r, "Network feature", "server parallelism (FCFS)", "accepted", "yes", "yes", ALL,
                "a class-r job holds n_r servers for its whole service; head-of-line jobs start while they fit");
        row(r, "Network feature", "setup and delay-off (FCFS)", "accepted", "yes", "yes", ALL,
                "servers are OFF, in SETUP, ACTIVE or in DELAYOFF, with SETUP and DELAYOFF clock actions; "
                        + "SolverCTMC serves it at FCFS stations");
        row(r, "Network feature", "retrial with an attempt limit (open class, LINEAR policy)", "accepted", "yes", "yes",
                ALL, "the orbit is split by the retries each job has failed; a job failing its last allowed retry is lost");
        row(r, "Network feature", "batch arrivals (Source.set_arrival_batch)", "refused", "no", "no", "",
                "discrete batch-size law (a BMAP expresses Markovian batches)");
        row(r, "Network feature", "fluid places and transitions", "refused", "no", "no", "", "fluid, not a CTMC");
        row(r, "Network feature", "Markovian features SolverCTMC refuses", "gap", "case by case", "no", "",
                "the embedding reads SolverCTMC's generator, so its refusal is the embedding's");
        // --- other families
        row(r, "Family", "Environment (competing PH clocks, kernel arcs)", "accepted", "yes", "yes", ALL,
                "reset: keep, queue-length maps (clear, callables), resetStateFun");
        row(r, "Family", "Environment with a non-Markovian holding law", "refused", "no", "no", "", "semi-Markov");
        row(r, "Family", "LayeredNetwork (infinite-server tasks)", "accepted", "yes", "yes, through LQN2QN", ALL,
                "LINE's own LQN2QN translation; what it refuses, LAL refuses");
        row(r, "Family", "LayeredNetwork with a finite task multiplicity", "accepted", "yes", "yes, through LQN2QN", ALL,
                "LQN2QN admits a finite-multiplicity task through a WAITQ finite capacity region, which embeds "
                        + "(see the finite capacity regions row)");
        row(r, "Family", "MarkovProcess", "accepted", "yes", "yes, one agent", ALL, "");
        row(r, "Family", "MarkovChain", "accepted", "yes (discrete-time agent)", "yes, one agent", "CTMC",
                "one part only; throughputs are per-step frequencies; SSA refuses it");
        row(r, "Family", "Workflow (series-parallel)", "accepted", "yes", "yes, labelled by activity", ALL, "");
        row(r, "Family", "Workflow (not series-parallel)", "accepted", "yes", "yes, completion events only", ALL,
                "LINE's block reduction does not attribute phases to activities");
        return Collections.unmodifiableList(r);
    }

    /** The coverage matrix as a table (one row per feature). */
    public static LalTable coverageTable() {
        LalTable t = new LalTable("Family", "Feature", "Status", "Hand", "Embedded", "Solvers", "Reason");
        for (String[] row : ROWS) t.addRow((Object[]) row);
        return t;
    }
}
