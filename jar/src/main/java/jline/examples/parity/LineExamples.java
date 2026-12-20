/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import jline.GlobalConstants;
import jline.VerboseLevel;

/**
 * {@code LineExamples}: run one reference example by name, out of the JAR.
 *
 * <pre>
 *   java -cp jline.jar jline.examples.parity.LineExamples --list
 *   java -cp jline.jar jline.examples.parity.LineExamples statepr_aggr
 *   java -cp jline.jar jline.examples.parity.LineExamples --group advanced/rewardModel
 *   java -cp jline.jar jline.examples.parity.LineExamples --all
 * </pre>
 *
 * <p>WHY THIS EXISTS BESIDE {@code jline.cli.LineCLI}. The CLI answers an
 * {@code -a} VIEW of a model, and 24 of the 175 parity baselines are goldened
 * on a quantity no view carries -- a state probability, a reward, a CDF-derived
 * mean and SCV, a cache hit rate. Those quantities are DERIVED BY THE EXAMPLE
 * SCRIPT, not returned by a solver, so the honest way for the JAR to answer
 * them is the same contract every other row keeps: one codebase EXECUTING the
 * example. Before this existed those 24 rows went out as a named SKIP, and the
 * name was accurate while the consequence was that the jar was never asked
 * anything at all about a sixth of the gallery.
 *
 * <p>It is the Java counterpart of the C++ {@code line-examples} binary
 * ({@code cpp/examples/main.cpp}) and takes the same argument vector, so
 * parity-static drives both through one code path.
 *
 * <p>The exit status is the number of examples that threw, so a sweep is usable
 * from a shell without parsing the output; an unknown name exits 2, which is
 * how the harness tells "no twin under that name" from "the twin ran".
 */
public class LineExamples {

    /** Registration order is the order {@code --all} runs in. */
    private static Map<String, ParityExample> registry() {
        Map<String, ParityExample> reg = new LinkedHashMap<String, ParityExample>();
        RewardTwins.register(reg);
        StateProbTwins.register(reg);
        CdfRespTTwins.register(reg);
        InitStateTwins.register(reg);
        CacheTwins.register(reg);
        WorkflowTwins.register(reg);
        NetworkTwins.register(reg);
        GettingStartedTwins.register(reg);
        MultichainTwins.register(reg);
        EnvironmentTwins.register(reg);
        RemainingTwins.register(reg);
        // LAST, so a hand-written twin above keeps a name it also carries: those
        // exist for the goldens no result table can answer, and they record the
        // derivation itself rather than only the tables around it.
        JavaExampleTwins.register(reg);
        GalleryTwins.register(reg);
        return reg;
    }

    private static List<ParityExample> sorted(Map<String, ParityExample> reg) {
        List<ParityExample> all = new ArrayList<ParityExample>(reg.values());
        all.sort(new Comparator<ParityExample>() {
            @Override
            public int compare(ParityExample a, ParityExample b) {
                int c = a.group.compareTo(b.group);
                return c != 0 ? c : a.name.compareTo(b.name);
            }
        });
        return all;
    }

    private static void listAll(Map<String, ParityExample> reg) {
        String group = "";
        for (ParityExample e : sorted(reg)) {
            if (!e.group.equals(group)) {
                group = e.group;
                System.out.printf("%n%s%n", group);
            }
            System.out.printf("  %s%n", e.name);
        }
        System.out.printf("%n%d examples%n", reg.size());
    }

    /** Run one twin, reporting a throw as that twin's own failure line. */
    private static int runOne(ParityExample e) {
        System.out.printf("=== %s (%s)%n", e.name, e.group);
        try {
            e.body.run();
        } catch (Exception ex) {
            System.out.flush();
            System.err.printf("FAILED %s: %s%n", e.name, String.valueOf(ex.getMessage()));
            return 1;
        }
        return 0;
    }

    private static int usage() {
        System.out.println("usage: LineExamples [--record <file>] [--list] [--all] [--group <dir>] [<name> ...]");
        System.out.println("  --record <file>  write what the run COMPUTED to <file> as JSON,");
        System.out.println("                   solver by solver, at full precision");
        System.out.println("  --list           print every twin grouped by reference directory");
        System.out.println("  --all            run every twin");
        System.out.println("  --group <dir>    run one reference directory, e.g. advanced/rewardModel");
        System.out.println("  <name>           run the twin of that name, e.g. statepr_aggr");
        return 2;
    }

    public static void main(String[] args) {
        // The reference scripts run at STD; a solver that chattered at DEBUG
        // would interleave bare numbers with the twin's own output, and
        // parse_optimization_scalar keeps the FIRST bare float it sees.
        GlobalConstants.setVerbose(VerboseLevel.STD);

        // A TWIN THAT IS KILLED STILL LEAVES ITS TABLES. Without this, a run that
        // exceeded its caller's budget produced no document at all, which reads
        // downstream as "the twin wrote nothing" rather than as "it ran out of
        // time after N solvers". The hook runs on SIGTERM, so a caller must ask
        // politely before forcing.
        Runtime.getRuntime().addShutdownHook(new Thread(new Runnable() {
            @Override
            public void run() {
                System.out.flush();
                jline.io.LineResultRecorder.dump();
            }
        }));

        Map<String, ParityExample> reg = registry();
        if (args.length < 1) {
            System.exit(usage());
        }
        int failures = 0;
        for (int i = 0; i < args.length; i++) {
            String a = args[i];
            if ("--record".equals(a)) {
                if (++i >= args.length) {
                    System.exit(usage());
                }
                jline.io.LineResultRecorder.enable(args[i]);
            } else if ("--list".equals(a)) {
                listAll(reg);
            } else if ("--all".equals(a)) {
                for (ParityExample e : sorted(reg)) {
                    failures += runOne(e);
                }
            } else if ("--group".equals(a)) {
                if (++i >= args.length) {
                    System.exit(usage());
                }
                boolean any = false;
                for (ParityExample e : sorted(reg)) {
                    if (e.group.equals(args[i])) {
                        failures += runOne(e);
                        any = true;
                    }
                }
                if (!any) {
                    System.err.printf("no such group: %s%n", args[i]);
                    System.exit(2);
                }
            } else if (a.startsWith("-")) {
                System.exit(usage());
            } else {
                ParityExample e = reg.get(a);
                if (e == null) {
                    System.err.printf("no such example: %s (try --list)%n", a);
                    System.exit(2);
                }
                failures += runOne(e);
            }
        }
        System.out.flush();
        // THE DUMP IS WRITTEN EVEN WHEN A TWIN THREW. A run that produced some
        // tables and then died is exactly the case a caller must be able to tell
        // apart from one that produced none.
        if (!jline.io.LineResultRecorder.dump()) {
            failures++;
        }
        System.exit(failures);
    }
}
