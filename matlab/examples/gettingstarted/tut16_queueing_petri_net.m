% Tutorial 16: closed queueing Petri net

population = 4;
model = Network('QueueingPetriNet');
cpu = Place(model, 'CPU', SchedStrategy.FCFS);
think = Place(model, 'Think', SchedStrategy.INF);
jobs = ClosedClass(model, 'Jobs', population, think, 0);
cpu.setService(jobs, Exp(1.5));
think.setService(jobs, Exp(0.5));

toCPU = Transition(model, 'toCPU');
mode1 = toCPU.addMode('m1');
toCPU.setTimingStrategy(mode1, TimingStrategy.IMMEDIATE);
toCPU.setEnablingConditions(mode1, jobs, think, 1);
toCPU.setFiringOutcome(mode1, jobs, cpu, 1);

toThink = Transition(model, 'toThink');
mode2 = toThink.addMode('m2');
toThink.setTimingStrategy(mode2, TimingStrategy.IMMEDIATE);
toThink.setEnablingConditions(mode2, jobs, cpu, 1);
toThink.setFiringOutcome(mode2, jobs, think, 1);

P = model.initRoutingMatrix();
P{jobs, jobs}(think, toCPU) = 1.0;
P{jobs, jobs}(toCPU, cpu) = 1.0;
P{jobs, jobs}(cpu, toThink) = 1.0;
P{jobs, jobs}(toThink, think) = 1.0;
model.link(P);
think.setState(population);
cpu.setState(0);

qpnTable = LDES(model, 'seed', 23000, 'samples', 2e5).getAvgTable()

% Product-form reference: the same closed network without the transitions
reference = Network('Reference');
refDelay = Delay(reference, 'Think');
refQueue = Queue(reference, 'CPU', SchedStrategy.FCFS);
refJobs = ClosedClass(reference, 'Jobs', population, refDelay, 0);
refDelay.setService(refJobs, Exp(0.5));
refQueue.setService(refJobs, Exp(1.5));
reference.link(Network.serialRouting(refDelay, refQueue));
mvaTable = MVA(reference).getAvgTable()
