package jline.solvers.ln;

import jline.GlobalConstants;
import jline.VerboseLevel;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.SolverType;
import jline.lang.layered.Activity;
import jline.lang.layered.Entry;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.Processor;
import jline.lang.layered.Task;
import jline.lang.processes.Erlang;
import jline.lang.processes.Exp;
import jline.lang.processes.Immediate;
import jline.solvers.LayeredNetworkAvgTable;
import jline.solvers.ldes.SolverLDES;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;

import java.io.File;
import java.util.List;

import javax.xml.parsers.DocumentBuilderFactory;
import org.w3c.dom.Element;
import org.w3c.dom.NodeList;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * Processor speed factors (Processor speedFactor, lqnx speed-factor).
 *
 * <p>A processor of speed factor s serves its activities' host demands s times
 * faster, as lqns reads the attribute. getStruct applies it to the host demands, so
 * every solver of the struct sees it: a model whose processor has speed s and demand
 * d must solve as the same model at speed 1 with demand d/s. SolverLN must agree to
 * its own tolerance; LDES draws the rate-scaled demands from the same streams, so
 * its sample path is the same one up to rounding.</p>
 */
public class LayeredSpeedFactorTest {

    @BeforeAll
    public static void setUp() {
        GlobalConstants.setVerbose(VerboseLevel.SILENT);
    }

    private static LayeredNetwork model(double demand, double speed, boolean erlang) {
        LayeredNetwork model = new LayeredNetwork("speed");
        Processor PC = new Processor(model, "PC", 1, SchedStrategy.INF);
        Processor P = new Processor(model, "P", 2, SchedStrategy.PS);
        if (speed != 1.0) {
            P.setSpeedFactor(speed);
        }
        Task TC = new Task(model, "C", 4, SchedStrategy.REF).on(PC).setThinkTime(Exp.fitMean(1.0));
        Task T = new Task(model, "T", 4, SchedStrategy.FCFS).on(P);
        Entry EC = new Entry(model, "EC").on(TC);
        Entry E = new Entry(model, "E").on(T);
        Activity AC = new Activity(model, "AC", Immediate.getInstance()).on(TC);
        AC.boundTo(EC);
        AC.synchCall(E, 1);
        Activity A = new Activity(model, "A", erlang ? Erlang.fitMeanAndSCV(demand, 0.25) : Exp.fitMean(demand)).on(T);
        A.boundTo(E);
        A.repliesTo(E);
        return model;
    }

    private static void same(LayeredNetworkAvgTable ref, LayeredNetworkAvgTable t, double tol, String what) {
        List<String> names = ref.getNodeNames();
        for (String n : new String[]{"T", "EC"}) {
            int i = names.indexOf(n);
            assertEquals(ref.getTput().get(i), t.getTput().get(i), tol * ref.getTput().get(i), what + " Tput of " + n);
        }
        int ec = names.indexOf("EC"), p = names.indexOf("P");
        assertEquals(ref.getRespT().get(ec), t.getRespT().get(ec), tol * ref.getRespT().get(ec), what + " RespT of EC");
        assertEquals(ref.getUtil().get(p), t.getUtil().get(p), tol * ref.getUtil().get(p), what + " Util of P");
    }

    @Test
    public void testStructDividesTheDemandBySpeed() {
        LayeredNetwork model = model(1.0, 2.0, true);
        int a = model.getStruct().names.entrySet().stream()
                .filter(e -> e.getValue().equals("A")).findFirst().get().getKey();
        assertEquals(0.5, model.getStruct().hostdem.get(a).getMean(), 1e-12);
        assertEquals(0.25, model.getStruct().hostdem.get(a).getSCV(), 1e-12);
    }

    @Test
    public void testSolverLNHonoursSpeedFactor() {
        LayeredNetworkAvgTable ref = (LayeredNetworkAvgTable) new SolverLN(model(0.5, 1.0, false), SolverType.MVA).getAvgTable();
        for (double speed : new double[]{2.0, 0.5}) {
            LayeredNetworkAvgTable t = (LayeredNetworkAvgTable) new SolverLN(model(0.5 * speed, speed, false), SolverType.MVA).getAvgTable();
            same(ref, t, 1e-6, "LN speed " + speed);
        }
    }

    @Test
    public void testLDESHonoursSpeedFactor() {
        LayeredNetworkAvgTable ref = new SolverLDES(model(0.5, 1.0, true), "seed", 23000, "samples", 20000).getLNAvgTable();
        for (double speed : new double[]{2.0, 0.5}) {
            LayeredNetworkAvgTable t = new SolverLDES(model(0.5 * speed, speed, true), "seed", 23000, "samples", 20000).getLNAvgTable();
            same(ref, t, 1e-6, "LDES speed " + speed);
        }
    }

    @Test
    public void testWriteJLQNCarriesSpeedFactorAndQuantum() throws Exception {
        File f = File.createTempFile("speed", ".jlqn");
        f.deleteOnExit();
        model(1.0, 2.0, false).writeJLQN(f.getAbsolutePath());
        NodeList procs = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(f).getElementsByTagName("processor");
        int found = 0;
        for (int k = 0; k < procs.getLength(); k++) {
            Element e = (Element) procs.item(k);
            if (e.getAttribute("name").equals("P")) {
                assertEquals(2.0, Double.parseDouble(e.getAttribute("speed_factor")), 0.0);
                assertEquals(0.001, Double.parseDouble(e.getAttribute("quantum")), 0.0);
                found++;
            } else if (e.getAttribute("name").equals("PC")) {
                assertEquals(1.0, Double.parseDouble(e.getAttribute("speed_factor")), 0.0);
                found++;
            }
        }
        assertEquals(2, found);
    }
}
