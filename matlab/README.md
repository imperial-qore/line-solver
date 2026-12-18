## LINE Solver for MATLAB

This repository includes the MATLAB version of the [LINE solver](https://line-solver.sourceforge.net/). A MATLAB version of the [manual](https://line-solver.sourceforge.net/doc/LINE-user-matlab.pdf) includes getting started information.

LDES, the discrete-event simulation engine of LINE, is built to span the entire feature space of the package, so that every approximation LINE publishes can be validated against a sample path of the same model, expressed once. Several analytical solvers are included alongside it to accelerate the evaluation of specific classes of models, and their solutions can in turn warm-start an LDES run, placing it near steady state already at the start of the simulation.

### Getting started

To install LINE, first expand the archive (or clone the repository) in the chosen installation folder. Then start MATLAB, change the active directory to the installation folder and run:
```
lineInstall
```
To begin using LINE, add all LINE folders to the path using the following command:
```
lineStart
```
The lineStart command will be required at the beginning of every MATLAB session. You can now use LINE. 

For example, to solve a basic M/M/1 queue, type:
```
model = Network('M/M/1');
source = Source(model, 'mySource');
queue = Queue(model, 'myQueue', SchedStrategy.FCFS);
sink = Sink(model, 'mySink');

oclass = OpenClass(model, 'myClass');
source.setArrival(oclass, Exp(1));
queue.setService(oclass, Exp(1.25));

model.link(Network.serialRouting(source,queue,sink));

AvgTable = SolverMVA(model).getAvgTable
```
This will provide the following output, showing for example an 80% utilization:
```
MVA analysis (method: default) completed. Runtime: 0.002546 seconds. Iterations: 1.
AvgTable =
  2×8 table
    Station     JobClass    QLen    Util    RespT    ResidT    ArvR    Tput
    ________    ________    ____    ____    _____    ______    ____    ____
    mySource    myClass      0        0       0        0        0       1  
    myQueue     myClass      4      0.8       4        4        1       1  
```    
Additional examples are available in the manual.

### Building MEX functions from MATLAB source

From the `matlab` directory, use `run_all_mexify('inventory')` to see coverage, `run_all_mexify('build','pfqn_mva')` to rebuild one function, or `run_all_mexify` to build all configured functions. MATLAB Coder generates separately named `*_mex` entry points. Editing a `.m` file takes effect on the ordinary MATLAB path immediately. The build commands, parity check and staged rollout are in the [MEX coverage plan](MEX-PLAN.md).

### License
LINE is released as open source under the [BSD-3 license](http://opensource.org/licenses/BSD-3-Clause).

### Acknowledgement
The development of LINE has been partially funded by the European Commission grants FP7-318484 ([MODAClouds](http://multiclouddevops.com/)), H2020-644869 ([DICE](http://www.dice-h2020.eu/)), H2020-825040 ([RADON](http://radon-h2020.eu)), the Horizon Europe grants 101299128 ([EuroFMX](https://cordis.europa.eu/project/id/101299128)) and 101298393 ([f-inference](https://cordis.europa.eu/project/id/101298393)), and by the EPSRC grant EP/M009211/1 ([OptiMAM](https://wp.doc.ic.ac.uk/optimam/)).

