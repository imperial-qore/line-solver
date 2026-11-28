package jline.solvers.nc;

import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.Region;
import jline.lang.RoutingMatrix;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Node;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Exp;
import jline.solvers.NetworkAvgLinkTable;
import jline.solvers.SolverOptions;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.Collections;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * SolverNC on a loss network (getting started tutorial 15): the 'asy' method,
 * getAvgLinkTable, and the refusal of a method name the loss-network analyzer
 * has no branch for (MATLAB nc_method_refusal).
 */
public class NcLossnMethodTest {

    private static Network lossNetwork() {
        Network model = new Network("LossNetwork");
        Source source = new Source(model, "Source");
        Delay delay = new Delay(model, "Delay");
        Sink sink = new Sink(model, "Sink");
        OpenClass class1 = new OpenClass(model, "Class1");
        OpenClass class2 = new OpenClass(model, "Class2");
        source.setArrival(class1, new Exp(0.3));
        source.setArrival(class2, new Exp(0.2));
        delay.setService(class1, new Exp(1.0));
        delay.setService(class2, new Exp(0.8));
        RoutingMatrix P = model.initRoutingMatrix();
        P.set(class1, class1, source, delay, 1.0);
        P.set(class1, class1, delay, sink, 1.0);
        P.set(class2, class2, source, delay, 1.0);
        P.set(class2, class2, delay, sink, 1.0);
        model.link(P);
        Region region = model.addRegion(Collections.<Node>singletonList(delay));
        region.setGlobalMaxJobs(5);
        region.setClassMaxJobs(class1, 3);
        region.setClassMaxJobs(class2, 3);
        region.setDropRule(class1, true);
        region.setDropRule(class2, true);
        return model;
    }

    @Test
    public void testUnknownMethodRefusedOnLossNetwork() {
        Network model = lossNetwork();
        SolverOptions options = new SolverOptions();
        String reason = SolverNC.ncMethodRefusal(model.getStruct(), "comom", options);
        assertTrue(reason.contains("has no route on a loss network"), reason);
        for (String m : Arrays.asList("default", "exact", "ms", "erlangfp", "asy", "rec", "mci")) {
            assertEquals("", SolverNC.ncMethodRefusal(model.getStruct(), m, options), m);
        }
    }

    @Test
    public void testLinkTableExactAndAsy() {
        for (String m : Arrays.asList("exact", "asy")) {
            NC solver = new NC(lossNetwork(), "method", m);
            solver.getAvgTable();
            NetworkAvgLinkTable T = solver.getAvgLinkTable();
            assertEquals(4, T.getNumRows(), m);
            assertEquals(Arrays.asList("GlobalMaxJobs", "GlobalMaxJobs",
                    "ClassMaxJobs:Class1", "ClassMaxJobs:Class2"), T.getLinkNames(), m);
            for (int i = 0; i < 4; i++) {
                double e = T.getLinkBlocking().get(i);
                double loss = T.getRouteLoss().get(i);
                assertTrue(e >= 0 && e <= loss + 1e-12 && loss <= 1, m + " row " + i);
            }
        }
        // MATLAB reference values under 'exact'
        NC solver = new NC(lossNetwork(), "method", "exact");
        solver.getAvgTable();
        NetworkAvgLinkTable T = solver.getAvgLinkTable();
        assertEquals(0.00014881, T.getLinkBlocking().get(0), 1e-8);
        assertEquals(0.00014881, T.getLinkBlocking().get(1), 1e-8);
        assertEquals(0.0033278, T.getLinkBlocking().get(2), 1e-7);
        assertEquals(0.0020216, T.getLinkBlocking().get(3), 1e-7);
        assertEquals(0.0033955, T.getRouteLoss().get(0), 1e-7);
        assertEquals(0.0021028, T.getRouteLoss().get(1), 1e-7);
    }
}
