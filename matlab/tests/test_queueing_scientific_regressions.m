function test_queueing_scientific_regressions
% Independent birth-death, delay and nonpreemptive SJF reference values.
r = qsys_mmck(135,1,150,150);
assert(abs(r.lossProbability - 0.01605872343477647) < 1e-12);
[~,~,~,~,~,pk] = qsys_mginf(200,1,200);
assert(abs(pk - 0.028197727685921) < 1e-12);
laws = {Det(1), HyperExp(0.8,2,1/3), HyperExp(100/101,1/0.9,1/11)};
means = [3,3.8005648209,4.2496147519];
for k = 1:numel(laws)
    model = openStation(laws{k},SchedStrategy.SJF,0.8);
    table = SolverMVA(model).getAvgTable();
    assert(abs(table.RespT(end) - means(k)) < 1e-6);
end
model = openStation(Det(1),SchedStrategy.INF,0.8);
[~,table] = SolverMVA(model).getPerctRespT([99,99.9,99.99]);
assert(isequal(table.ResponseTime,ones(3,1)));
assert(all(strcmp(table.Method,'service-law')));
model = openStation(Exp(1),SchedStrategy.FCFS,0.9);
table = SolverCTMC(model,'cutoff',10).getAvgTable();
diagnostic = table.Properties.UserData.truncation;
assert(diagnostic.cutoff(2,1) == 10);
assert(abs(diagnostic.boundaryMass - 0.1*0.9^10/(1-0.9^11)) < 1e-10);
end

function model = openStation(service,sched,lambda)
model = Network('one-station');
src = Source(model,'Source');
if sched == SchedStrategy.INF
    station = Delay(model,'Delay');
else
    station = Queue(model,'Queue',sched);
end
sink = Sink(model,'Sink');
jobs = OpenClass(model,'Jobs');
src.setArrival(jobs,Exp(lambda));
station.setService(jobs,service);
model.link(Network.serialRouting(src,station,sink));
end
