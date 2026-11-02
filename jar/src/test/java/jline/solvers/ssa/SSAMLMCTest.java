package jline.solvers.ssa;

import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.nodes.Source;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Delay;
import jline.lang.processes.Exp;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

public class SSAMLMCTest {
    @Test public void exactCorrection() {
        MLMC.Problem p=new MLMC.Problem(new double[]{0},new double[][]{{1,-1}},
            x->new double[]{5,2*Math.max(x[0],0)},x->x.clone());
        MLMC.Options o=new MLMC.Options();o.absTol=new double[]{.25};o.pilotPaths=128;o.minPaths=256;o.levels=2;o.baseSteps=2;o.seed=734;
        MLMC.Result e=MLMC.estimate(p,1,o);
        assertTrue(Math.abs(e.estimate[0]-2.5*(1-Math.exp(-2)))<5*e.standardError[0]);
        assertTrue(e.exactCorrectionIncluded);assertEquals(4,e.pathsPerLevel.length);
        assertEquals("zero-discretization-bias",e.biasStatus);
        System.out.println("immigration-death estimate="+e.estimate[0]+" stderr="+e.standardError[0]);
    }
    @Test public void coarseBiasCorrection() {
        MLMC.Problem p=new MLMC.Problem(new double[]{0},new double[][]{{1,-1}},
            x->new double[]{5,2*Math.max(x[0],0)},x->x.clone());
        MLMC.Options o=new MLMC.Options();o.absTol=new double[]{.2};o.pilotPaths=128;o.minPaths=256;
        o.levels=0;o.baseSteps=1;o.seed=28;
        MLMC.Result exact=MLMC.estimate(p,1,o);
        double truth=2.5*(1-Math.exp(-2));
        assertTrue(Math.abs(exact.estimate[0]-truth)<5*exact.standardError[0]);
        assertTrue(exact.levelMeans[0][exact.levelMeans[0].length-1]<-2);
    }
    @Test public void constantRates() {
        MLMC.Problem p=new MLMC.Problem(new double[]{0},new double[][]{{1}},x->new double[]{4},x->x.clone());
        MLMC.Options o=new MLMC.Options();o.absTol=new double[]{.5};o.pilotPaths=32;o.minPaths=64;
        MLMC.Result e=MLMC.estimate(p,1,o);
        for(int l=1;l<e.pathsPerLevel.length;l++) {assertEquals(0,e.levelMeans[0][l]);assertEquals(0,e.levelVariances[0][l]);}
        assertArrayEquals(e.estimate,MLMC.estimate(p,1,o).estimate);
        o.refinementFactor=1;assertThrows(IllegalArgumentException.class,()->MLMC.estimate(p,1,o));
    }
    @Test public void conservation() {
        MLMC.Problem p=new MLMC.Problem(new double[]{10,0},new double[][]{{-1,1},{1,-1}},
            x->new double[]{8*Math.max(x[0],0),3*Math.max(x[1],0)},x->new double[]{x[0]+x[1]});
        MLMC.Options o=new MLMC.Options();o.pilotPaths=16;o.minPaths=16;
        MLMC.Result e=MLMC.estimate(p,.2,o);assertEquals(10,e.estimate[0]);assertEquals(0,e.standardError[0]);
        e=MLMC.estimate(p,0,o);assertEquals(10,e.estimate[0]);assertEquals(0,e.standardError[0]);
    }
    @Test public void networkGetter() {
        Network m=new Network("MLMC");Source source=new Source(m,"source");Delay delay=new Delay(m,"delay");Sink sink=new Sink(m,"sink");
        OpenClass c=new OpenClass(m,"jobs");source.setArrival(c,new Exp(5));delay.setService(c,new Exp(2));
        m.link(Network.serialRouting(source,delay,sink));m.setReward("jobs",(state,sn)->state.get(1));
        SolverSSA s=new SolverSSA(m,"mlmc");MLMC.Options o=new MLMC.Options();o.absTol=new double[]{.4};o.pilotPaths=64;o.minPaths=128;o.levels=1;
        MLMC.Result e=s.getTranReward("jobs",new double[]{1},o).get(0);
        assertTrue(Math.abs(e.estimate[0]-2.5*(1-Math.exp(-2)))<5*e.standardError[0]);
        assertEquals("jobs",e.names[0]);assertThrows(IllegalArgumentException.class,()->s.getTranReward("absent",new double[]{1},o));
        assertTrue(s.listValidMethods().contains("mlmc"));
        assertThrows(IllegalArgumentException.class,()->s.sampleSys(1));
    }
    @Test public void closedClassSwitching() {
        Network m=new Network("closed MLMC");Delay a=new Delay(m,"a");
        jline.lang.nodes.Queue b=new jline.lang.nodes.Queue(m,"b",jline.lang.constant.SchedStrategy.PS);
        jline.lang.ClosedClass c=new jline.lang.ClosedClass(m,"c",6,a);
        jline.lang.ClosedClass d=new jline.lang.ClosedClass(m,"d",0,a);
        a.setService(c,new Exp(1));a.setService(d,new Exp(2));b.setService(c,new Exp(1));b.setService(d,new Exp(2));
        jline.lang.RoutingMatrix routing=m.initRoutingMatrix();
        routing.set(c,d,a,b,1);routing.set(d,c,b,a,1);routing.set(d,d,a,b,1);routing.set(c,c,b,a,1);
        m.link(routing);m.setReward("total",(state,sn)->state.get(0)+state.get(1)+state.get(2)+state.get(3));
        SolverSSA solver=new SolverSSA(m,"mlmc");MLMC.Options o=new MLMC.Options();o.pilotPaths=8;o.minPaths=8;o.levels=1;
        MLMC.Result e=solver.getTranReward("total",new double[]{.5},o).get(0);
        assertEquals(6,e.estimate[0]);assertEquals(0,e.standardError[0]);
    }
    /** Focused runner without a full Maven build; the same cases are JUnit tests. */
    public static void main(String[] args) {
        SSAMLMCTest t=new SSAMLMCTest();t.exactCorrection();t.coarseBiasCorrection();t.constantRates();t.conservation();t.networkGetter();t.closedClassSwitching();
        System.out.println("SSA MLMC Java: six tests passed");
    }
}
