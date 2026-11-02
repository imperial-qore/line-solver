package jline.solvers.ssa;

import jline.io.LineNumericalException;
import jline.io.ErrorId;
import java.util.Arrays;
import java.util.function.Function;
import org.apache.commons.math3.distribution.NormalDistribution;
import org.apache.commons.math3.distribution.PoissonDistribution;
import org.apache.commons.math3.random.Well19937c;

/** Terminal vector-reward MLMC with split coupling (Anderson--Higham 1107.2181).
 * Pilots are discarded; production counts are fixed independently of production.
 * The auxiliary process and rewards must be defined on signed leap states.
 */
public final class MLMC {
    private MLMC() {}
    public static final class Problem {
        public final double[] x0;
        /** One increment per COLUMN (state dimension by channel count). */
        public final double[][] nu;
        public final Function<double[], double[]> rates, observe;
        public Problem(double[] x0, double[][] nu, Function<double[], double[]> rates,
                       Function<double[], double[]> observe) {
            this.x0=x0.clone(); this.nu=Arrays.stream(nu).map(double[]::clone).toArray(double[][]::new);
            this.rates=rates; this.observe=observe;
        }
    }
    public static final class Options {
        public double[] absTol={0.1};
        public double confidenceLevel=0.95;
        public int levels=3, baseSteps=4, refinementFactor=2, pilotPaths=64, minPaths=64;
        public int maxPaths=1000000, maxEvents=1000000;
        public long seed=23000;
    }
    public static final class Result {
        public double[] estimate, standardError, steps, costsPerSample;
        public double[][] confidenceInterval, levelMeans, levelVariances, pilotVariances;
        public boolean[] samplingToleranceMet;
        public boolean exactCorrectionIncluded;
        public int[] pathsPerLevel;
        public double time, confidenceLevel;
        public String biasStatus, method;
        public String[] names;
    }
    public static Result estimate(Problem p, double time, Options options) {
        return new Engine(p,time,options).run();
    }
    private static final class Engine {
        final Problem p; final Options o; final double time, z;
        final int d,k,q,nl; final int[] nsteps; final double[] steps,tol,initial;
        final Well19937c rng;
        long work;
        Engine(Problem p,double time,Options o) {
            this.p=p; this.time=time; this.o=o;
            if (!Double.isFinite(time) || time<0 || o.levels<0 || o.levels>20 || o.baseSteps<1
                    || o.refinementFactor<2 || o.pilotPaths<2 || o.minPaths<2 || o.maxPaths<2
                    || o.maxEvents<1 || !(o.confidenceLevel>0 && o.confidenceLevel<1))
                throw new IllegalArgumentException("Invalid MLMC time, hierarchy or sampling options");
            d=p.x0.length;
            if (d==0 || p.nu.length!=d) throw new IllegalArgumentException("Invalid MLMC state dimension");
            k=p.nu[0].length;
            for(int i=0;i<d;i++) {
                if(!Double.isFinite(p.x0[i]) || p.x0[i]<0 || p.x0[i]!=Math.floor(p.x0[i]) || p.nu[i].length!=k)
                    throw new IllegalArgumentException("MLMC needs nonnegative integer initial counts");
                for(double v:p.nu[i]) if(!Double.isFinite(v) || v!=Math.floor(v))
                    throw new IllegalArgumentException("MLMC needs finite integer increments");
            }
            initial=observe(p.x0); q=initial.length;
            if(o.absTol.length!=1 && o.absTol.length!=q) throw new IllegalArgumentException("absTol must be scalar or one per reward");
            tol=new double[q];
            for(int i=0;i<q;i++) {
                tol[i]=o.absTol[o.absTol.length==1?0:i];
                if(!Double.isFinite(tol[i]) || tol[i]<=0) throw new IllegalArgumentException("absTol must be positive");
            }
            nl=o.levels+2; nsteps=new int[o.levels+1]; steps=new double[nsteps.length];
            long n=o.baseSteps;
            for(int l=0;l<nsteps.length;l++) {
                if(n>o.maxEvents) throw new IllegalArgumentException("MLMC hierarchy exceeds maxEvents");
                nsteps[l]=(int)n; steps[l]=time/n;
                if(time>0 && steps[l]==0) throw new IllegalArgumentException("MLMC time steps underflow; use a coarser grid"); n*=o.refinementFactor;
            }
            z=-new NormalDistribution().inverseCumulativeProbability((1-o.confidenceLevel)/2);
            rng=new Well19937c(o.seed);
        }
        double[] rates(double[] x) {
            double[] a=p.rates.apply(x).clone(); double sum=0;
            if(a.length!=k) throw new IllegalArgumentException("MLMC rate dimension changed");
            for(double v:a) { if(!Double.isFinite(v)||v<0) throw new IllegalArgumentException("MLMC rates must be finite and nonnegative on auxiliary states"); sum+=v; }
            if(!Double.isFinite(sum)) throw new LineNumericalException(ErrorId.numerical("Overflow"), "MLMC total rate overflow");
            return a;
        }
        double[] observe(double[] x) {
            double[] f=p.observe.apply(x);
            if(f.length==0) throw new IllegalArgumentException("Define at least one MLMC reward");
            for(double v:f) if(!Double.isFinite(v)) throw new IllegalArgumentException("MLMC rewards must be finite on auxiliary states");
            return f;
        }
        int poisson(double mean) {
            if(mean==0) return 0;
            if(!Double.isFinite(mean) || mean>Integer.MAX_VALUE/4.0)
                throw new IllegalArgumentException("MLMC Poisson mean exceeds supported range; refine the grid");
            return new PoissonDistribution(rng,mean,PoissonDistribution.DEFAULT_EPSILON,
                    PoissonDistribution.DEFAULT_MAX_ITERATIONS).sample();
        }
        void jump(double[] x,int channel,double count) {
            for(int i=0;i<d;i++) x[i]+=p.nu[i][channel]*count;
        }
        double[] difference(double[] x,double[] c) {
            double[] a=observe(x).clone(),b=observe(c);
            if(a.length!=q || b.length!=q) throw new IllegalArgumentException("MLMC reward dimension changed");
            for(int i=0;i<q;i++) a[i]-=b[i]; return a;
        }
        double[] sample(int level) {
            double[] x=p.x0.clone(),c=p.x0.clone(); work=0;
            if(level==0) {
                for(int j=0;j<nsteps[0];j++) {
                    double[] a=rates(x);
                    for(int r=0;r<k;r++) jump(x,r,poisson(a[r]*steps[0]));
                    work+=Math.max(k,1);
                }
                return observe(x);
            }
            if(level<=o.levels) {
                double[] ac=null; double h=steps[level];
                for(int j=0;j<nsteps[level];j++) {
                    if(j%o.refinementFactor==0) ac=rates(c);
                    double[] af=rates(x);
                    for(int r=0;r<k;r++) {
                        double shared=Math.min(af[r],ac[r]); int common=poisson(shared*h);
                        jump(x,r,(double)common+poisson((af[r]-shared)*h));
                        jump(c,r,(double)common+poisson((ac[r]-shared)*h));
                    }
                    work+=3L*Math.max(k,1);
                }
                return difference(x,c);
            }
            double t=0,h=steps[o.levels]; int events=0;
            for(int j=1;j<=nsteps[o.levels];j++) {
                double[] ac=rates(c); double boundary=j*h;
                while(t<boundary) {
                    double[] ax=rates(x),a=new double[3*k]; double total=0;
                    for(int r=0;r<k;r++) {
                        a[r]=Math.min(ax[r],ac[r]); a[k+r]=ax[r]-a[r]; a[2*k+r]=ac[r]-a[r];
                        total+=ax[r]+ac[r]-a[r];
                    }
                    work+=3L*Math.max(k,1);
                    if(!Double.isFinite(total)) throw new LineNumericalException(ErrorId.numerical("Overflow"), "MLMC split rate overflow");
                    if(total==0) { t=boundary; break; }
                    double dt=-Math.log(Math.max(Double.MIN_NORMAL,rng.nextDouble()))/total;
                    if(t+dt>=boundary) { t=boundary; break; }
                    if(t+dt==t) throw new IllegalArgumentException("MLMC event time cannot advance");
                    double u=rng.nextDouble()*total,cs=0; int channel=0;
                    for(;channel<a.length-1;channel++) { cs+=a[channel]; if(u<cs) break; }
                    if(channel<2*k) jump(x,channel%k,1);
                    if(channel<k || channel>=2*k) jump(c,channel%k,1);
                    for(double v:x) if(v<0) throw new IllegalArgumentException("MLMC exact process left nonnegative domain");
                    t+=dt;
                    if(++events>o.maxEvents) throw new IllegalArgumentException("MLMC exact correction exceeds maxEvents");
                }
            }
            return difference(x,c);
        }
        double[][] batch(int level,int n) {
            double[] mean=new double[q],m2=new double[q]; double cost=0;
            for(int i=1;i<=n;i++) {
                double[] y=sample(level); cost+=work;
                for(double v:y) if(!Double.isFinite(v)) throw new LineNumericalException(ErrorId.numerical("Overflow"), "MLMC reward difference overflow");
                if(y.length!=q) throw new IllegalArgumentException("MLMC reward dimension changed");
                for(int r=0;r<q;r++) { double delta=y[r]-mean[r]; mean[r]+=delta/i; m2[r]+=delta*(y[r]-mean[r]); }
            }
            for(int r=0;r<q;r++) {
                if(!Double.isFinite(mean[r]) || !Double.isFinite(m2[r])) throw new LineNumericalException(ErrorId.numerical("Overflow"), "MLMC moment overflow");
                m2[r]=Math.max(0,m2[r]/(n-1));
            }
            return new double[][]{mean,m2,new double[]{Math.max(1,cost/n)}};
        }
        Result run() {
            Result e=new Result(); e.time=time; e.confidenceLevel=o.confidenceLevel;
            e.exactCorrectionIncluded=true; e.steps=steps.clone();
            e.levelMeans=new double[q][nl]; e.levelVariances=new double[q][nl]; e.pilotVariances=new double[q][nl];
            e.pathsPerLevel=new int[nl]; e.costsPerSample=new double[nl];
            e.estimate=new double[q]; e.standardError=new double[q]; e.confidenceInterval=new double[q][2];
            e.samplingToleranceMet=new boolean[q];
            if(time>0) {
                if((long)nl*((long)o.pilotPaths+o.minPaths)>o.maxPaths)
                    throw new IllegalArgumentException("MLMC minimum sampling allocation exceeds maxPaths");
                for(int l=0;l<nl;l++) { double[][] b=batch(l,o.pilotPaths); e.costsPerSample[l]=b[2][0];
                    for(int r=0;r<q;r++) e.pilotVariances[r][l]=b[1][r]; }
                Arrays.fill(e.pathsPerLevel,o.minPaths);
                for(int r=0;r<q;r++) {
                    double sum=0; for(int l=0;l<nl;l++) sum+=Math.sqrt(e.pilotVariances[r][l]*e.costsPerSample[l]);
                    for(int l=0;l<nl;l++) {
                        double n=Math.ceil(sum/Math.pow(tol[r]/z,2)*Math.sqrt(e.pilotVariances[r][l]/e.costsPerSample[l]));
                        if(!Double.isFinite(n)||n>o.maxPaths) throw new IllegalArgumentException("MLMC pilot allocation exceeds maxPaths");
                        e.pathsPerLevel[l]=Math.max(e.pathsPerLevel[l],(int)n);
                    }
                }
                long total=(long)nl*o.pilotPaths; for(int n:e.pathsPerLevel) total+=n;
                if(total>o.maxPaths) throw new IllegalArgumentException("MLMC pilot allocation exceeds maxPaths");
                for(int l=0;l<nl;l++) { double[][] b=batch(l,e.pathsPerLevel[l]);
                    for(int r=0;r<q;r++) { e.levelMeans[r][l]=b[0][r]; e.levelVariances[r][l]=b[1][r];
                        e.estimate[r]+=b[0][r]; e.standardError[r]+=b[1][r]/e.pathsPerLevel[l]; } }
            } else e.estimate=initial.clone();
            for(int r=0;r<q;r++) { e.standardError[r]=Math.sqrt(e.standardError[r]);
                e.confidenceInterval[r][0]=e.estimate[r]-z*e.standardError[r];
                e.confidenceInterval[r][1]=e.estimate[r]+z*e.standardError[r];
                e.samplingToleranceMet[r]=z*e.standardError[r]<=tol[r]; }
            e.biasStatus=time==0?"zero":"zero-discretization-bias";
            return e;
        }
    }
}
