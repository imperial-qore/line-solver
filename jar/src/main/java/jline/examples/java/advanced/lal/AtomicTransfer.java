package jline.examples.java.advanced.lal;

import jline.lang.lal.Agent;
import jline.lang.lal.Composition;
import jline.solvers.ag.SolverAG;
import jline.solvers.ag.lal.LalAGResult;

/**
 * Two input agents and two output agents change in one timed event (twin of
 * {@code python/examples/advanced/lal/atomic_transfer.py}).
 */
public class AtomicTransfer {
    public static Composition atomicTransfer() {
        return atomicTransfer(2.0);
    }

    public static Composition atomicTransfer(double rate) {
        Agent first = new Agent("First", new String[]{"full", "empty"}, "full");
        first.active("full", "move", rate, "empty");
        Agent second = new Agent("Second", new String[]{"full", "empty"}, "full");
        second.passive("full", "take", "empty");
        Agent left = new Agent("Left", new String[]{"empty", "full"}, "empty");
        left.passive("empty", "put", "full");
        Agent right = new Agent("Right", new String[]{"empty", "full"}, "empty");
        right.passive("empty", "put", "full");
        Composition model = new Composition(first, second, left, right);
        model.synchronize(first.action("move"), second.action("take"),
                left.action("put"), right.action("put"));
        return model;
    }

    public static void main(String[] args) {
        LalAGResult result = new SolverAG(atomicTransfer()).getLALResult();
        System.out.println(result.stateTable);
        System.out.println(result.actionTable);
    }
}
