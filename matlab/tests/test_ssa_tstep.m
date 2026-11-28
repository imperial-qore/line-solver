function test_ssa_tstep
% Seeded checks of SSA 'tstep' (fixed-increment time-stepped simulation,
% Wang-Song-Hong WSC 2023) against exact solutions.
%
% Tolerances. tstep is biased: pushing arrivals to the end of the step adds
% about h/2 to each visit, so the bias on a mean queue length is O(mu*h) and
% is about +2-3% at mu*h = 0.05 (measured in all ports). The 2e5-step runs
% below observe 1e4 time units, so the sampling error on QN is about 1% at
% these loads. QN is checked at 8% relative, TN and UN (unbiased to first
% order, flow balance) at 5%. Closed populations are conserved exactly.
GlobalConstants.setVerbose(VerboseLevel.SILENT);

% open tandem: M/M/2 FCFS (lambda 1.5, mu 1) -> M/M/1 PS (mu 2.5)
model = Network('tstep open'); src = Source(model,'S');
q1 = Queue(model,'Q1',SchedStrategy.FCFS); q1.setNumberOfServers(2);
q2 = Queue(model,'Q2',SchedStrategy.PS); snk = Sink(model,'K');
oc = OpenClass(model,'C');
src.setArrival(oc,Exp(1.5)); q1.setService(oc,Exp(1)); q2.setService(oc,Exp(2.5));
model.link(Network.serialRouting(src,q1,q2,snk));
s = SolverSSA(model,'method','tstep','timestep',0.05,'samples',2e5,'seed',1);
[Q,U,~,T] = s.getAvg();
assert(abs(Q(2,1)/(24/7)-1) < 0.08 && abs(Q(3,1)/1.5-1) < 0.08);
assert(all(abs(T(2:3,1)/1.5-1) < 0.05));
assert(abs(U(2,1)/0.75-1) < 0.05 && abs(U(3,1)/0.6-1) < 0.05);

% closed Delay (rate 1) + FCFS c=3 (rate 0.5), N=10, vs exact MVA
model = Network('tstep closed'); d = Delay(model,'D');
q = Queue(model,'Q',SchedStrategy.FCFS); q.setNumberOfServers(3);
cc = ClosedClass(model,'C',10,d); d.setService(cc,Exp(1)); q.setService(cc,Exp(0.5));
model.link(Network.serialRouting(d,q));
[Qe,~,~,Te] = SolverMVA(model,'method','exact').getAvg();
s = SolverSSA(model,'method','tstep','timestep',0.05,'samples',2e5,'seed',2);
[Q,~,~,T] = s.getAvg();
assert(abs(sum(Q(:,1))-10) < 1e-9);
assert(all(abs(Q(:,1)./Qe(:,1)-1) < 0.08));
assert(all(abs(T(:,1)./Te(:,1)-1) < 0.05));

% two-class closed PS (multiclass PS extension), vs exact MVA
model = Network('tstep mcps'); d = Delay(model,'D'); q = Queue(model,'Q',SchedStrategy.PS);
c1 = ClosedClass(model,'A',4,d); c2 = ClosedClass(model,'B',3,d);
d.setService(c1,Exp(1)); d.setService(c2,Exp(0.5)); q.setService(c1,Exp(2)); q.setService(c2,Exp(1.5));
P = model.initRoutingMatrix; P{c1,c1} = Network.serialRouting(d,q); P{c2,c2} = Network.serialRouting(d,q);
model.link(P);
[Qe,~,~,Te] = SolverMVA(model,'method','exact').getAvg();
s = SolverSSA(model,'method','tstep','timestep',0.025,'samples',4e5,'seed',3);
[Q,~,~,T] = s.getAvg();
assert(all(abs(Q(:)./Qe(:)-1) < 0.08));
assert(all(abs(T(:)./Te(:)-1) < 0.05));

% class switching: A -> B at the queue, B -> A at the delay, vs exact MVA
model = Network('tstep cs'); d = Delay(model,'D'); q = Queue(model,'Q',SchedStrategy.PS);
c1 = ClosedClass(model,'A',5,d); c2 = ClosedClass(model,'B',0,d);
d.setService(c1,Exp(1)); d.setService(c2,Exp(2)); q.setService(c1,Exp(1.5)); q.setService(c2,Exp(3));
P = model.initRoutingMatrix;
P{c1,c1}(d,q) = 1; P{c1,c2}(q,d) = 1; P{c2,c2}(d,q) = 1; P{c2,c1}(q,d) = 1;
model.link(P);
[Qe,~,~,Te] = SolverMVA(model,'method','exact').getAvg();
s = SolverSSA(model,'method','tstep','timestep',0.025,'samples',4e5,'seed',4);
[Q,~,~,T] = s.getAvg();
assert(abs(sum(Q(:))-5) < 1e-9);
assert(all(abs(Q(:)./Qe(:)-1) < 0.08));
assert(all(abs(T(:)./Te(:)-1) < 0.05));

% refusals: multiclass FCFS, LCFS station, sample path
model = Network('tstep refuse'); d = Delay(model,'D'); q = Queue(model,'Q',SchedStrategy.FCFS);
c1 = ClosedClass(model,'A',2,d); c2 = ClosedClass(model,'B',2,d);
d.setService(c1,Exp(1)); d.setService(c2,Exp(1)); q.setService(c1,Exp(2)); q.setService(c2,Exp(2));
P = model.initRoutingMatrix; P{c1,c1} = Network.serialRouting(d,q); P{c2,c2} = Network.serialRouting(d,q);
model.link(P);
[ok, why] = SolverSSA(model,'method','tstep').supportsModelMethod('tstep');
assert(~ok && contains(why,'single class'));
model = Network('tstep lcfs'); d = Delay(model,'D'); q = Queue(model,'Q',SchedStrategy.LCFSPR);
cc = ClosedClass(model,'C',3,d); d.setService(cc,Exp(1)); q.setService(cc,Exp(2));
model.link(Network.serialRouting(d,q));
ok = SolverSSA(model,'method','tstep').supportsModelMethod('tstep');
assert(~ok);
threw = false;
try
    SolverSSA(model,'method','tstep').sampleSysAggr(100);
catch
    threw = true;
end
assert(threw);
fprintf('test_ssa_tstep passed\n');
end
