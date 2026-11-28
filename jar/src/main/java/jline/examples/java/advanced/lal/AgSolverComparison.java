package jline.examples.java.advanced.lal;

import jline.lang.lal.Agent;
import jline.lang.lal.Composition;
import jline.lang.lal.LalTable;
import jline.solvers.ag.SolverAG;
import jline.solvers.ag.lal.LalAGResult;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.ssa.SolverSSA;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/**
 * Compare LAL AG methods with the exact finite CTMC (twin of
 * {@code python/examples/advanced/lal/ag_solver_comparison.py}) and with
 * seeded serial and NRM simulation.
 */
public class AgSolverComparison {

    /** Active/passive pair with an exact rational RCAT certificate. */
    public static Composition certified() {
        Agent a = new Agent("A", new String[]{"a", "b"}, "a");
        a.active("a", "local", 1, "b").active("b", "local", 1, "a");
        a.active("a", "send", 2, "b").active("b", "send", 2, "a");
        Agent b = new Agent("B", new String[]{"x", "y"}, "x");
        b.active("x", "local", 3, "y").active("y", "local", 3, "x");
        b.passive("x", "receive", "y").passive("y", "receive", "x");
        return new Composition(a, b).synchronize(a.action("send"), b.action("receive"));
    }

    /** Producer/server handshake where both sides block. */
    public static Composition blocking() {
        Agent producer = new Agent("Producer", new String[]{"ready", "waiting"}, "ready");
        producer.active("ready", "send", 2, "waiting");
        producer.passive("waiting", "done", "ready");
        Agent server = new Agent("Server", new String[]{"idle", "busy"}, "idle");
        server.passive("idle", "receive", "busy");
        server.active("busy", "complete", 3, "idle");
        Composition model = new Composition(producer, server);
        model.synchronize(producer.action("send"), server.action("receive"));
        return model.synchronize(server.action("complete"), producer.action("done"));
    }

    /** Two-phase MMAP agent: {@code _phase} for the off-diagonal of D0, one marked action. */
    public static Agent mmapAgent(String name, double[][] d0, double[][] mark) {
        Agent agent = new Agent(name, new String[]{"phase_0", "phase_1"}, "phase_0");
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 2; j++) {
                if (i != j && d0[i][j] > 0) agent.active("phase_" + i, "_phase", d0[i][j], "phase_" + j);
            }
        }
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 2; j++) {
                if (mark[i][j] > 0) agent.active("phase_" + i, "mark", mark[i][j], "phase_" + j);
            }
        }
        return agent;
    }

    /** Two MMAP agents whose marks fire together at the minimum rate. */
    public static Composition minimum() {
        Agent a = mmapAgent("A", new double[][]{{-4, 1}, {2, -6}}, new double[][]{{0, 3}, {4, 0}});
        Agent b = mmapAgent("B", new double[][]{{-4, 2}, {1, -4}}, new double[][]{{0, 2}, {3, 0}});
        return new Composition(a, b).synchronizeMin(a.action("mark"), b.action("mark"));
    }

    /** Column labels of the comparison tables, in the order of the Python twin. */
    public static final String[] COLUMNS = {"CTMC", "AG", "SSA serial", "SSA NRM"};

    /** State and action tables of {@link #compare(Composition, String, int, int)}. */
    public static final class Comparison {
        /** Columns Agent, State, then one probability column per entry of {@link #COLUMNS}. */
        public final LalTable states;
        /** Columns Action, then one throughput column per entry of {@link #COLUMNS}. */
        public final LalTable actions;
        /** The AG result of the compared method. */
        public final LalAGResult agResult;

        Comparison(LalTable states, LalTable actions, LalAGResult agResult) {
            this.states = states;
            this.actions = actions;
            this.agResult = agResult;
        }
    }

    /**
     * Solve {@code model} with the exact CTMC, SolverAG({@code method}) and
     * seeded serial and NRM simulation, and align their results by
     * (Agent, State) and by Action. Rows follow the CTMC order, then any row
     * only another solver reports; a row a solver does not report is NaN.
     */
    public static Comparison compare(Composition model, String method, int events, int seed) {
        SolverCTMC ctmc = new SolverCTMC(model);
        SolverAG ag = new SolverAG(model, "method", method, "tol", 1e-10);
        SolverSSA serial = new SolverSSA(model, "method", "serial", "events", events,
                "seed", seed, "warmupfrac", .1);
        SolverSSA nrm = new SolverSSA(model, "method", "nrm", "events", events,
                "seed", seed, "warmupfrac", .1);
        LalTable[] stateTables = {ctmc.getLALAvgTable(), ag.getLALAvgTable(),
                serial.getLALAvgTable(), nrm.getLALAvgTable()};
        LalTable[] actionTables = {ctmc.getActTable(), ag.getActTable(),
                serial.getActTable(), nrm.getActTable()};

        List<String[]> stateKeys = new ArrayList<String[]>();
        Set<String> seenStates = new HashSet<String>();
        for (LalTable t : stateTables) {
            for (int i = 0; i < t.size(); i++) {
                String agent = t.getString(i, "Agent");
                String state = t.getString(i, "State");
                if (seenStates.add(agent + "\u0000" + state)) {
                    stateKeys.add(new String[]{agent, state});
                }
            }
        }
        List<String> stateCols = new ArrayList<String>(Arrays.asList("Agent", "State"));
        stateCols.addAll(Arrays.asList(COLUMNS));
        LalTable states = new LalTable(stateCols);
        for (String[] key : stateKeys) {
            Object[] row = new Object[2 + COLUMNS.length];
            row[0] = key[0];
            row[1] = key[1];
            for (int c = 0; c < COLUMNS.length; c++) {
                int r = stateTables[c].findRow("Agent", key[0], "State", key[1]);
                row[2 + c] = r < 0 ? Double.NaN : stateTables[c].getDouble(r, "Probability");
            }
            states.addRow(row);
        }

        List<String> actionKeys = new ArrayList<String>();
        Set<String> seenActions = new HashSet<String>();
        for (LalTable t : actionTables) {
            for (int i = 0; i < t.size(); i++) {
                String action = t.getString(i, "Action");
                if (seenActions.add(action)) {
                    actionKeys.add(action);
                }
            }
        }
        List<String> actionCols = new ArrayList<String>();
        actionCols.add("Action");
        actionCols.addAll(Arrays.asList(COLUMNS));
        LalTable actions = new LalTable(actionCols);
        for (String action : actionKeys) {
            Object[] row = new Object[1 + COLUMNS.length];
            row[0] = action;
            for (int c = 0; c < COLUMNS.length; c++) {
                int r = actionTables[c].findRow("Action", action);
                row[1 + c] = r < 0 ? Double.NaN : actionTables[c].getDouble(r, "Throughput");
            }
            actions.addRow(row);
        }
        return new Comparison(states, actions, ag.getLALResult());
    }

    /** {@link #compare(Composition, String, int, int)} with 30000 events and seed 42. */
    public static Comparison compare(Composition model, String method) {
        return compare(model, method, 30000, 42);
    }

    private static void print(String title, Comparison cmp) {
        System.out.printf("%n%s (AG %s, exact=%s)%n", title, cmp.agResult.method, cmp.agResult.exact);
        System.out.println("Agent-state probabilities:");
        System.out.printf("%-10s %-8s", "Agent", "State");
        for (String c : COLUMNS) {
            System.out.printf(" %10s", c);
        }
        System.out.println();
        for (int i = 0; i < cmp.states.size(); i++) {
            System.out.printf("%-10s %-8s", cmp.states.getString(i, "Agent"), cmp.states.getString(i, "State"));
            for (String c : COLUMNS) {
                System.out.printf(" %10.6f", cmp.states.getDouble(i, c));
            }
            System.out.println();
        }
        System.out.println("Action throughputs:");
        System.out.printf("%-18s", "Action");
        for (String c : COLUMNS) {
            System.out.printf(" %10s", c);
        }
        System.out.println();
        for (int i = 0; i < cmp.actions.size(); i++) {
            System.out.printf("%-18s", cmp.actions.getString(i, "Action"));
            for (String c : COLUMNS) {
                System.out.printf(" %10.6f", cmp.actions.getDouble(i, c));
            }
            System.out.println();
        }
    }

    public static void main(String[] args) {
        print("Certified active-passive", compare(certified(), "rcat"));
        print("Blocking handshake", compare(blocking(), "meanfield"));
        print("Minimum with phase changes", compare(minimum(), "meanfield"));
    }
}
