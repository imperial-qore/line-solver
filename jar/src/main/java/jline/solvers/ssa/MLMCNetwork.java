package jline.solvers.ssa;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import jline.lang.FeatureSet;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.StatefulNode;
import jline.lang.reward.RewardFunction;
import jline.util.matrix.Matrix;
import jline.api.sn.SnGetStateAggr;

/** Exponential population-network adapter for SSA MLMC. */
public final class MLMCNetwork {
    private MLMCNetwork() {}
    public static final String[] ALLOWED={"Source","Sink","JobSink","Queue","Delay","DelayStation",
        "ClassSwitch","StatelessClassSwitcher","Router","Exp","Disabled","InfiniteServer","SharedServer","Server","Buffer","Dispatcher","RandomSource",
        "ServiceTunnel","SchedStrategy_EXT","SchedStrategy_INF","SchedStrategy_PS","SchedStrategy_FCFS",
        "RoutingStrategy_PROB","RoutingStrategy_RAND","OpenClass","ClosedClass","SelfLoopingClass","MultiServer"};
    public static final class Compiled {
        public MLMC.Problem problem;
        public String[] names;
    }
    public static Compiled compile(Network model,String rewardName) {
        FeatureSet allowed=new FeatureSet(); allowed.setTrue(ALLOWED);
        String reason=FeatureSet.supportsReason(allowed,model.getUsedLangFeatures());
        if(!reason.isEmpty()) throw new IllegalArgumentException("SSA MLMC: "+reason);
        final NetworkStruct sn=model.getStruct(true);
        for(StatefulNode node:sn.stateful) {
            Matrix prior=node.getStatePrior();
            if(prior!=null && prior.length()>1) throw new IllegalArgumentException("MLMC requires a deterministic initial state");
        }
        final int m=sn.nstations,r=sn.nclasses;
        final int[] nodes=new int[m]; final SchedStrategy[] sched=new SchedStrategy[m];
        final double[][] mu=new double[m][r]; final double[] servers=new double[m],x0=new double[m*r];
        Map<StatefulNode,Matrix> aggr=SnGetStateAggr.snGetStateAggr(sn);
        List<Integer> retained=new ArrayList<Integer>(), keep=new ArrayList<Integer>();
        int[] routeIndex=new int[sn.nnodes];
        for(int node=0;node<sn.nnodes;node++) if(sn.nodeToStation.get(node)>=0 || sn.nodetype.get(node)==NodeType.Sink) {
            routeIndex[node]=retained.size(); retained.add(node);
            for(int c=0;c<r;c++) keep.add(node*r+c);
        }
        Matrix routing=jline.api.mc.Dtmc_stochcomp.dtmc_stochcomp(sn.rtnodes,keep);
        List<double[]> columns=new ArrayList<double[]>();
        List<Integer> origins=new ArrayList<Integer>(); List<Double> weights=new ArrayList<Double>();
        for(int i=0;i<m;i++) {
            int node=(int)sn.stationToNode.get(i); nodes[i]=node; sched[i]=sn.sched.get(sn.stations.get(i));
            servers[i]=sn.nservers.get(i);
            if(r>1 && sched[i]==SchedStrategy.FCFS)
                throw new IllegalArgumentException("SSA MLMC requires a population state; multiclass FCFS needs queue order");
            if(sn.nodetype.get(node)!=NodeType.Source) {
                Matrix a=aggr.get(sn.stateful.get((int)sn.nodeToStateful.get(node)));
                if(a.getNumRows()!=1) throw new IllegalArgumentException("MLMC requires a deterministic initial state");
                for(int c=0;c<r;c++) x0[i*r+c]=a.get(c);
            }
            for(int c=0;c<r;c++) {
                double rate=sn.rates.get(i,c); mu[i][c]=Double.isNaN(rate)?0:rate;
                if(mu[i][c]==0) continue;
                if(!Double.isFinite(rate)||rate<0) throw new IllegalArgumentException("MLMC requires finite exponential rates");
                double total=0;
                for(int dest=0;dest<retained.size()*r;dest++) {
                    double w=routing.get(routeIndex[node]*r+c,dest);
                    if(!Double.isFinite(w)||w<0) throw new IllegalArgumentException("Invalid MLMC routing probability");
                    total+=w; if(w==0) continue;
                    int j=retained.get(dest/r),s=dest%r; double[] change=new double[m*r];
                    if(sn.nodetype.get(node)!=NodeType.Source) change[i*r+c]--;
                    if(sn.nodetype.get(j)!=NodeType.Sink) {
                        if(sn.nodetype.get(j)==NodeType.Source || sn.nodeToStation.get(j)<0)
                            throw new IllegalArgumentException("MLMC routes directly to queues, delays or sinks");
                        change[(int)sn.nodeToStation.get(j)*r+s]++;
                    }
                    columns.add(change); origins.add(i*r+c); weights.add(w);
                }
                if(Math.abs(total-1)>1e-10) throw new IllegalArgumentException("Active station/class routing must sum to one");
            }
        }
        final List<RewardFunction> rewards=new ArrayList<RewardFunction>(); List<String> names=new ArrayList<String>();
        if(sn.reward!=null) for(Map.Entry<String,RewardFunction> e:sn.reward.entrySet()) {
            if(rewardName==null || rewardName.equals(e.getKey())) { names.add(e.getKey()); rewards.add(e.getValue()); }
        }
        if(rewardName!=null && rewards.isEmpty()) throw new IllegalArgumentException("Unknown reward: "+rewardName);
        double[][] nu=new double[m*r][columns.size()];
        for(int j=0;j<columns.size();j++) for(int i=0;i<m*r;i++) nu[i][j]=columns.get(j)[i];
        Compiled out=new Compiled(); out.names=names.toArray(new String[0]);
        out.problem=new MLMC.Problem(x0,nu,x->{
            double[] d=new double[m*r];
            for(int i=0;i<m;i++) {
                double n=0; for(int c=0;c<r;c++) n+=Math.max(x[i*r+c],0);
                for(int c=0;c<r;c++) {
                    if(sn.nodetype.get(nodes[i])==NodeType.Source) d[i*r+c]=mu[i][c];
                    else if(sched[i]==SchedStrategy.INF) d[i*r+c]=mu[i][c]*Math.max(x[i*r+c],0);
                    else if(n>0) d[i*r+c]=mu[i][c]*Math.max(x[i*r+c],0)*Math.min(n,servers[i])/n;
                }
            }
            double[] a=new double[origins.size()];
            for(int j=0;j<a.length;j++) a[j]=d[origins.get(j)]*weights.get(j);
            return a;
        },x->{
            Matrix state=new Matrix(1,x.length); for(int i=0;i<x.length;i++) state.set(i,x[i]);
            double[] f=new double[rewards.size()]; for(int i=0;i<f.length;i++) f[i]=rewards.get(i).compute(state,sn);
            return f;
        });
        return out;
    }
}
