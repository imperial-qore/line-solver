package jline.examples.java.advanced.lal;

import jline.api.mc.Ctmc_solve;
import jline.lang.lal.LalCompiled;
import jline.lang.lal.LalCore;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * A producer sends work to a server; the server releases it after service
 * (twin of {@code python/examples/advanced/lal/handshake.py}). The full product
 * has unreachable states, so the reachable two-state class is solved. The
 * stationary probabilities are 0.6/0.4 and the throughput 1.2.
 */
public class Handshake {
    /** Contents of {@code python/examples/advanced/lal/handshake.lal}. */
    public static final String SOURCE = String.join("\n",
            "# A producer sends work to a server; the server releases it after service.",
            "param lambda = 2;",
            "param mu = 3;",
            "agent Producer {",
            "    state ready, waiting;",
            "    initial ready;",
            "    ready: (send, rate = lambda) -> waiting;",
            "    waiting: (done, passive) -> ready;",
            "}",
            "agent Server {",
            "    state idle, busy;",
            "    initial idle;",
            "    idle: (receive, passive) -> busy;",
            "    busy: (complete, rate = mu) -> idle;",
            "}",
            "system {",
            "    synchronize Producer.send -> Server.receive;",
            "    synchronize Server.complete -> Producer.done;",
            "}",
            "");

    /** Reachable states (BFS order from the initial state) of the compiled handshake. */
    public static List<Integer> reachable(LalCompiled compiled) {
        double[][] q = compiled.generatorArray();
        List<Integer> reachable = new ArrayList<Integer>();
        reachable.add(compiled.getInitial());
        for (int k = 0; k < reachable.size(); k++) {
            int state = reachable.get(k);
            for (int nxt = 0; nxt < q.length; nxt++) {
                if (q[state][nxt] > 0 && !reachable.contains(nxt)) reachable.add(nxt);
            }
        }
        return reachable;
    }

    public static void main(String[] args) {
        LalCompiled compiled = LalCore.compileModel(LalCore.parse(SOURCE));
        List<Integer> reachable = reachable(compiled);
        double[][] full = compiled.generatorArray();
        Matrix q = new Matrix(reachable.size(), reachable.size());
        for (int i = 0; i < reachable.size(); i++) {
            for (int j = 0; j < reachable.size(); j++) q.set(i, j, full[reachable.get(i)][reachable.get(j)]);
        }
        Matrix pi = Ctmc_solve.ctmc_solve(q);
        List<String> names = new ArrayList<String>();
        for (int i : reachable) names.add(Arrays.toString(compiled.getStates().get(i)));
        System.out.println("Reachable states: " + names);
        System.out.println("Generator:");
        q.print();
        System.out.println("Stationary probabilities:");
        pi.print();
        System.out.println("Throughput: " + pi.get(0) * 2.0);
    }
}
