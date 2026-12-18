package jline.solvers;

import jline.api.qsys.Qsys_mginf;
import jline.api.qsys.Qsys_mmck;
import jline.io.Ret.DistributionResult;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Det;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.lang.processes.HyperExp;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.mva.SolverMVA;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class ScientificQueueingTest {
    private Network singleQueue(Distribution law, SchedStrategy sched, double lambda) {
        Network model = new Network("open queue");
        Source source = new Source(model, "Source");
        Queue queue = new Queue(model, "Queue", sched);
        Sink sink = new Sink(model, "Sink");
        OpenClass jobs = new OpenClass(model, "C");
        source.setArrival(jobs, new Exp(lambda));
        queue.setService(jobs, law);
        model.link(Network.serialRouting(source, queue, sink));
        return model;
    }

    @Test void largeOfferedLoads() {
        assertEquals(0.01605872343477647, Qsys_mmck.qsys_mmck(135, 1, 150, 150).lossProbability, 1e-12);
        assertEquals(0.028197727685921, (Double) Qsys_mginf.qsys_mginf(200, 1, 1, 200).get("pk"), 1e-12);
    }

    @Test void sjfUsesServiceBranches() {
        Distribution[] laws = {new Det(1), new HyperExp(.8, 2, 1.0 / 3),
                               new HyperExp(100.0 / 101, 1.0 / .9, 1.0 / 11)};
        double[] means = {3, 3.8005648209, 4.2496147519};
        for (int i = 0; i < laws.length; ++i) {
            SolverMVA solver = new SolverMVA(singleQueue(laws[i], SchedStrategy.SJF, .8));
            assertEquals(means[i], solver.getAvgTable().getRespT().get(1), 1e-6);
        }
    }

    @Test void delayQuantiles() {
        Network model = new Network("delay");
        Source source = new Source(model, "Source");
        Delay delay = new Delay(model, "Delay");
        Sink sink = new Sink(model, "Sink");
        OpenClass jobs = new OpenClass(model, "C");
        source.setArrival(jobs, new Exp(.8));
        delay.setService(jobs, new Det(1));
        model.link(Network.serialRouting(source, delay, sink));
        DistributionResult result = new SolverMVA(model).getPerctRespT(new double[]{99, 99.9, 99.99});
        assertEquals("service-law", result.methods[1][0]);
        for (int i = 0; i < 3; ++i) assertEquals(1.0, result.cdfData.get(1).get(0).get(i, 1), 0.0);
    }

    @Test void stationaryBoundaryMass() {
        Network model = singleQueue(new Exp(1), SchedStrategy.FCFS, .9);
        NetworkAvgTable result = new SolverCTMC(model, "cutoff", 10).getAvgTable();
        assertEquals(10, result.truncationCutoff.get(1, 0), 0.0);
        assertEquals(.1 * Math.pow(.9, 10) / (1 - Math.pow(.9, 11)), result.boundaryMass, 1e-10);
    }
}
