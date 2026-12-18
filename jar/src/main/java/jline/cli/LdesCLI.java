/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.cli;

import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.layered.LayeredNetwork;
import jline.solvers.ldes.SolverLDES;
import jline.solvers.ldes.LDESOptions;
import jline.solvers.ldes.LDESResult;
import jline.solvers.ldes.LNLDESResult;
import jline.io.LineModelIO;
import jline.io.LDESResultIO;

/**
 * CLI for the standalone ldes.jar (LDES simulation engine).
 *
 * <p>Usage: {@code java -jar ldes.jar solve model.json -o result.json [OPTIONS]}
 */
public class LdesCLI {

    /**
     * Prints help for the solve subcommand.
     */
    static void printHelp() {
        System.out.println("LDES - discrete-event simulation engine for LINE models");
        System.out.println();
        System.out.println("USAGE:");
        System.out.println("  java -jar ldes.jar solve <model.json> -o <result.json> [OPTIONS]");
        System.out.println();
        System.out.println("OPTIONS:");
        System.out.println("  -o <path>              Output result JSON file (required)");
        System.out.println("  -s, --samples <N>      Number of service completion events (default: 200000)");
        System.out.println("  -e, --maxevents <N>    Maximum number of simulation events (default: no limit)");
        System.out.println("      --maxtime <S>      Wall-clock time budget in seconds (default: no limit)");
        System.out.println("  --seed <N>             Random seed (default: auto)");
        System.out.println("  --method <M>           Solution method (default: default)");
        System.out.println("  --cnvgon               Enable convergence-based stopping");
        System.out.println("  --cnvgtol <V>          Convergence tolerance (default: 0.05)");
        System.out.println("  --tranfilter <F>       Transient filter: mser5, fixed, none (default: mser5)");
        System.out.println("  --warmupfrac <V>       Warmup fraction for fixed filter (default: 0.2)");
        System.out.println("  --tranobs <N>          Equally spaced transient observation points over --timespan (default: 1000)");
        System.out.println("  --cimethod <M>         CI method: obm, bm, spectral, none (default: obm)");
        System.out.println("  --mserbatch <N>        MSER batch size, used when tranfilter=mser5 (default: 5)");
        System.out.println("  --obmoverlap <V>       OBM overlap fraction, used when cimethod=obm (default: 0.5)");
        System.out.println("  --ciminbatch <N>       Minimum batch size for CI computation (default: 10)");
        System.out.println("  --ciminobs <N>         Minimum post-warmup observations for a CI (default: 100)");
        System.out.println("  --spectrallowfreqfrac <V>  Low-frequency fraction for spectral CI (default: 0.25)");
        System.out.println("  --cnvgbatch <N>        Minimum batches before the first convergence check (default: 20)");
        System.out.println("  --cnvgchk <N>          Events between convergence checks, 0=auto (default: 0)");
        System.out.println("  --replications <N>     Number of independent replications (default: 1)");
        System.out.println("  --numthreads <N>       Parallel threads for replications (default: auto)");
        System.out.println("  --timespan <T0,T1>     Transient analysis time span");
        System.out.println("  --initsol <v1,v2,...>  Initial placement, station-major [st0_cl0, st0_cl1, ...]");
        System.out.println("  --initjobs <rows>      Job-level initial state, one row per job, rows ';' separated:");
        System.out.println("                         station,class,remaining,elapsed,qage,sage,order[,id]");
        System.out.println("  --trackjobs            Export the final job-level state and tagged departures");
        System.out.println("  --trajectory           Request trajectory data");
        System.out.println("                         (a LayeredNetwork writes its transient block under --timespan)");
        System.out.println("  --sample-path <N>      Export the exact sample path: N rows of events and LINE State");
        System.out.println("                         (one replication, no warmup removal)");
        System.out.println("  --respt-samples        Export per-job response time samples (empirical CDF input);");
        System.out.println("                         per (station, class) for a Network, per ENTRY for an LQN");
        System.out.println("  --busyperiod <K>       Measure busy periods of orders 1..K per station and class");
        System.out.println("  --busyperiod-subnet <i,j,...>  Also measure the joint busy period of these stations");
        System.out.println("  --slotted              Discrete-time mode: all intervals must fall on the slot lattice");
        System.out.println("  --slotlength <V>       Slot length in model time units, implies --slotted (default: 1)");
        System.out.println("  -h, --help             Show this help");
        System.out.println();
        System.out.println("EXAMPLES:");
        System.out.println("  java -jar ldes.jar solve model.json -o result.json");
        System.out.println("  java -jar ldes.jar solve model.json -o result.json -e 500000 --seed 42");
        System.out.println("  java -jar ldes.jar solve model.json -o result.json --cnvgon --cnvgtol 0.01");
        System.out.println("  java -jar ldes.jar solve model.json -o result.json --timespan 0,100 --trajectory");
        System.out.println("  java -jar ldes.jar solve model.json -o result.json --replications 5 --numthreads 4");
    }

    /**
     * Handles the 'solve' command for LDES simulation.
     *
     * @param args command-line arguments after "solve"
     * @return 0 on success, non-zero on error
     */
    public static int handleSolveCommand(String[] args) {
        if (args.length == 0) {
            printHelp();
            return 1;
        }

        String modelPath = null;
        String outputPath = null;
        LDESOptions opts = new LDESOptions();
        int seed = -1;
        double[] timespan = null;
        boolean trajectory = false;
        boolean resptSamples = false;
        // --initsol places counts on a station x class layout, which a layered model does
        // not have: the layered branch refuses it by name, as the native engine does.
        boolean initSolGiven = false;
        // The other flags that change WHAT is simulated or reported and have no layered
        // counterpart, in the order given: the layered branch refuses the first of them by
        // name, with the native engine's wording (ldes_cli.cpp), rather than ignoring it.
        java.util.List<String> networkOnlyGiven = new java.util.ArrayList<String>();
        boolean hasSamples = false;
        boolean hasMaxEvents = false;

        for (int i = 0; i < args.length; i++) {
            switch (args[i]) {
                case "-h":
                case "--help":
                    printHelp();
                    return 0;
                case "-o":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: -o requires a file path.");
                        return 1;
                    }
                    outputPath = args[++i];
                    break;
                case "-s":
                case "--samples":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: -s/--samples requires a number.");
                        return 1;
                    }
                    try {
                        opts.samples = Integer.parseInt(args[++i]);
                        hasSamples = true;
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid samples value.");
                        return 1;
                    }
                    break;
                case "-e":
                case "--maxevents":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: -e/--maxevents requires a number.");
                        return 1;
                    }
                    try {
                        opts.maxSimEvents = Integer.parseInt(args[++i]);
                        hasMaxEvents = true;
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid maxevents value.");
                        return 1;
                    }
                    break;
                case "--maxtime":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --maxtime requires a number (seconds).");
                        return 1;
                    }
                    try {
                        opts.maxTime = Double.parseDouble(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid maxtime value.");
                        return 1;
                    }
                    break;
                case "--seed":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --seed requires a number.");
                        return 1;
                    }
                    try {
                        seed = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid seed value.");
                        return 1;
                    }
                    break;
                case "--method":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --method requires a value.");
                        return 1;
                    }
                    opts.method(args[++i]);
                    break;
                case "--cnvgon":
                    opts.cnvgon = true;
                    break;
                case "--slotted":
                    opts.slotted = true;
                    break;
                case "--slotlength":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --slotlength requires a value.");
                        return 1;
                    }
                    try {
                        opts.setSlotLength(Double.parseDouble(args[++i]));
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid slotlength value.");
                        return 1;
                    } catch (IllegalArgumentException e) {
                        System.err.println("Error: " + e.getMessage());
                        return 1;
                    }
                    break;
                case "--cnvgtol":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --cnvgtol requires a value.");
                        return 1;
                    }
                    try {
                        opts.cnvgtol = Double.parseDouble(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid cnvgtol value.");
                        return 1;
                    }
                    break;
                case "--tranfilter":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --tranfilter requires a value.");
                        return 1;
                    }
                    opts.tranfilter = args[++i];
                    break;
                case "--tranobs":
                    networkOnlyGiven.add("--tranobs");
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --tranobs requires a value.");
                        return 1;
                    }
                    try {
                        opts.tranobs = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid tranobs value.");
                        return 1;
                    }
                    if (opts.tranobs <= 0) {
                        System.err.println("Error: --tranobs must be positive.");
                        return 1;
                    }
                    break;
                case "--warmupfrac":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --warmupfrac requires a value.");
                        return 1;
                    }
                    try {
                        opts.warmupfrac = Double.parseDouble(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid warmupfrac value.");
                        return 1;
                    }
                    break;
                case "--cimethod":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --cimethod requires a value.");
                        return 1;
                    }
                    opts.cimethod = args[++i];
                    break;
                case "--mserbatch":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --mserbatch requires a number.");
                        return 1;
                    }
                    try {
                        opts.mserbatch = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid mserbatch value.");
                        return 1;
                    }
                    break;
                case "--obmoverlap":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --obmoverlap requires a value.");
                        return 1;
                    }
                    try {
                        opts.obmoverlap = Double.parseDouble(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid obmoverlap value.");
                        return 1;
                    }
                    break;
                case "--ciminbatch":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --ciminbatch requires a number.");
                        return 1;
                    }
                    try {
                        opts.ciminbatch = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid ciminbatch value.");
                        return 1;
                    }
                    break;
                case "--ciminobs":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --ciminobs requires a number.");
                        return 1;
                    }
                    try {
                        opts.ciminobs = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid ciminobs value.");
                        return 1;
                    }
                    break;
                case "--spectrallowfreqfrac":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --spectrallowfreqfrac requires a value.");
                        return 1;
                    }
                    try {
                        opts.spectralLowFreqFrac = Double.parseDouble(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid spectrallowfreqfrac value.");
                        return 1;
                    }
                    break;
                case "--cnvgbatch":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --cnvgbatch requires a number.");
                        return 1;
                    }
                    try {
                        opts.cnvgbatch = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid cnvgbatch value.");
                        return 1;
                    }
                    break;
                case "--cnvgchk":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --cnvgchk requires a number.");
                        return 1;
                    }
                    try {
                        opts.cnvgchk = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid cnvgchk value.");
                        return 1;
                    }
                    break;
                case "--replications":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --replications requires a number.");
                        return 1;
                    }
                    try {
                        opts.replications = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid replications value.");
                        return 1;
                    }
                    break;
                case "--numthreads":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --numthreads requires a number.");
                        return 1;
                    }
                    try {
                        opts.numThreads = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid numthreads value.");
                        return 1;
                    }
                    break;
                case "--timespan":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --timespan requires T0,T1 values.");
                        return 1;
                    }
                    try {
                        String[] parts = args[++i].split(",");
                        if (parts.length != 2) {
                            System.err.println("Error: --timespan requires exactly two comma-separated values (T0,T1).");
                            return 1;
                        }
                        timespan = new double[]{Double.parseDouble(parts[0]), Double.parseDouble(parts[1])};
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid timespan values.");
                        return 1;
                    }
                    break;
                case "--respt-samples":
                    resptSamples = true;
                    break;
                case "--trajectory":
                    trajectory = true;
                    break;
                case "--export-histogram":
                    networkOnlyGiven.add("--export-histogram");
                    opts.exportStateHistogram = true;
                    break;
                case "--busyperiod":
                    networkOnlyGiven.add("--busyperiod");
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --busyperiod requires the highest order.");
                        return 1;
                    }
                    try {
                        opts.busyPeriodOrders = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid busyperiod value.");
                        return 1;
                    }
                    break;
                case "--busyperiod-subnet":
                    networkOnlyGiven.add("--busyperiod-subnet");
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --busyperiod-subnet requires comma-separated station indexes.");
                        return 1;
                    }
                    try {
                        String[] stationIdx = args[++i].split(",");
                        int[] subnet = new int[stationIdx.length];
                        for (int v = 0; v < stationIdx.length; v++) {
                            subnet[v] = Integer.parseInt(stationIdx[v].trim());
                        }
                        opts.busyPeriodSubnets.add(subnet);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid busyperiod-subnet values.");
                        return 1;
                    }
                    break;
                case "--initsol":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --initsol requires comma-separated values.");
                        return 1;
                    }
                    try {
                        String[] vals = args[++i].split(",");
                        jline.util.matrix.Matrix initSol = new jline.util.matrix.Matrix(1, vals.length);
                        for (int v = 0; v < vals.length; v++) {
                            initSol.set(0, v, Double.parseDouble(vals[v]));
                        }
                        opts.init_sol = initSol;
                        initSolGiven = true;
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid initsol values.");
                        return 1;
                    }
                    break;
                case "--initjobs":
                    networkOnlyGiven.add("--initjobs");
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --initjobs requires ';'-separated rows.");
                        return 1;
                    }
                    try {
                        String[] rows = args[++i].split(";");
                        int ncols = rows[0].split(",").length;
                        jline.util.matrix.Matrix initJobs = new jline.util.matrix.Matrix(rows.length, ncols);
                        for (int r = 0; r < rows.length; r++) {
                            String[] vals = rows[r].split(",");
                            if (vals.length != ncols) {
                                System.err.println("Error: --initjobs rows must have the same length.");
                                return 1;
                            }
                            for (int v = 0; v < ncols; v++) {
                                initJobs.set(r, v, Double.parseDouble(vals[v]));
                            }
                        }
                        opts.init_jobs = initJobs;
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid initjobs values.");
                        return 1;
                    }
                    break;
                case "--trackjobs":
                    networkOnlyGiven.add("--trackjobs");
                    opts.track_jobs = true;
                    break;
                case "--sample-path":
                    if (i + 1 >= args.length) {
                        System.err.println("Error: --sample-path requires the number of rows.");
                        return 1;
                    }
                    try {
                        opts.samplePathEvents = Integer.parseInt(args[++i]);
                    } catch (NumberFormatException e) {
                        System.err.println("Error: Invalid sample-path value.");
                        return 1;
                    }
                    if (opts.samplePathEvents <= 0) {
                        System.err.println("Error: --sample-path requires a positive number of rows.");
                        return 1;
                    }
                    break;
                default:
                    if (args[i].startsWith("-")) {
                        System.err.println("Error: Unknown option: " + args[i]);
                        printHelp();
                        return 1;
                    }
                    if (modelPath == null) {
                        modelPath = args[i];
                    } else {
                        System.err.println("Error: Unexpected argument: " + args[i]);
                        return 1;
                    }
                    break;
            }
        }

        if (modelPath == null) {
            System.err.println("Error: Model file path is required.");
            printHelp();
            return 1;
        }
        if (outputPath == null) {
            System.err.println("Error: Output file path (-o) is required.");
            printHelp();
            return 1;
        }

        if (hasSamples && hasMaxEvents) {
            System.err.println("Warning: Both -s/--samples and -e/--maxevents specified. "
                    + "Simulation will stop when either limit is reached first.");
        }

        if (seed >= 0) {
            opts.seed(seed);
        }

        try {
            Object loaded = LineModelIO.load(modelPath);

            // A LayeredNetwork takes its own engine, its own result container and
            // its own document: its metrics are indexed by LQN element, not by
            // (station, class), so nothing downstream of here is shared.
            if (loaded instanceof LayeredNetwork) {
                // --timespan runs the layered TRANSIENT (2026-12-14): the series ride in the
                // document's `transient` block. --tranobs sets its grid, and --trajectory,
                // which the clients send with every transient request, is accepted with it
                // (the series are written either way). Without --timespan both still refuse.
                if (timespan != null) {
                    networkOnlyGiven.remove("--tranobs");
                }
                if (trajectory && timespan == null) {
                    System.err.println("Error: --trajectory is a Network-path option; the layered "
                            + "engine records no station-level sample path (use --timespan for the "
                            + "layered transient series).");
                    return 1;
                }
                if (opts.samplePathEvents > 0) {
                    System.err.println("Error: --sample-path is a Network-path option; the layered "
                            + "engine has no LINE State layout to record.");
                    return 1;
                }
                if (initSolGiven) {
                    System.err.println("Error: --initsol is a Network-path option; the layered engine "
                            + "reports the steady state and has no station x class state to place or record.");
                    return 1;
                }
                if (!networkOnlyGiven.isEmpty()) {
                    System.err.println("Error: " + networkOnlyGiven.get(0) + " is a Network-path option; "
                            + "the layered engine reports the steady state and has no station x class "
                            + "state to place or record.");
                    return 1;
                }
                LayeredNetwork lnModel = (LayeredNetwork) loaded;
                if (timespan != null) {
                    opts.timespan = timespan;  // before the constructor snapshots opts
                }
                SolverLDES lnSolver = new SolverLDES(lnModel, opts);
                if (timespan != null) {
                    lnSolver.getTranAvg();
                } else {
                    lnSolver.getAvg();
                }
                LNLDESResult lnResult = (LNLDESResult) lnSolver.result;
                LDESResultIO.saveLN(lnResult, lnModel.getStruct(), outputPath, resptSamples);
                return 0;
            }

            if (!(loaded instanceof Network)) {
                System.err.println("Error: LDES supports Network and LayeredNetwork models; got "
                        + loaded.getClass().getSimpleName() + ".");
                return 1;
            }
            Network model = (Network) loaded;

            // Set the transient horizon on `opts` BEFORE constructing the solver:
            // the SolverLDES constructor snapshots options, so a timespan assigned
            // afterwards would not reach solver.options. Ensemble averaging of the
            // transient is driven by --replications (opts.replications), parsed
            // above; replications > 1 routes through the parallel analyzer, which
            // now averages the per-bucket transient series across replications.
            if (timespan != null) {
                opts.timespan = timespan;
            }
            if (opts.samplePathEvents > 0) {
                // A sample path is one realisation: never an average of replications.
                opts.replications = 1;
            }
            SolverLDES solver = new SolverLDES(model, opts);
            if (timespan != null) {
                solver.getTranAvg();
            } else {
                solver.getAvg();
            }

            LDESResult ldesResult = (LDESResult) solver.result;
            NetworkStruct sn = model.getStruct(false);
            LDESResultIO.save(ldesResult, sn, outputPath, trajectory, resptSamples);

            return 0;
        } catch (Exception e) {
            // [<id>] between the prefix and the message: see _kb/17-error-vocabulary.md
            System.err.println("Error: [" + jline.io.LineException.errorIdOf(e) + "] " + e.getMessage());
            e.printStackTrace(System.err);
            return 1;
        }
    }

    /**
     * Wire protocol level, printed by {@code ldes --protocol}. Kept equal to
     * {@code kLdesProtocol} in cpp/src/cli/ldes_cli.cpp, where level 1 marks the
     * native reader that refuses a key it does not consume. The MATLAB and
     * Python clients probe the NATIVE binary with it and fall back to ldes.jar
     * when it answers below the level they require.
     */
    public static final int PROTOCOL = 1;

    /**
     * Main entry point for the LDES standalone JAR.
     * @param args Command line arguments
     */
    public static void main(String[] args) {
        if (args.length == 1 && "--protocol".equals(args[0])) {
            System.out.println("ldes-protocol " + PROTOCOL);
            System.exit(0);
        }
        // Accept both "solve model.json ..." and "model.json ..." (implicit solve)
        if (args.length > 0 && "solve".equals(args[0])) {
            String[] solveArgs = new String[args.length - 1];
            System.arraycopy(args, 1, solveArgs, 0, solveArgs.length);
            System.exit(handleSolveCommand(solveArgs));
        } else {
            System.exit(handleSolveCommand(args));
        }
    }
}
