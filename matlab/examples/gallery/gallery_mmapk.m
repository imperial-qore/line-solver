function model = gallery_mmapk(map,k,seed)
% With no MAP given, a random one is drawn from a FIXED seed (default 23000,
% as in gallery_cqn and gallery_qn_random), so repeated calls build the same
% model; an unseeded draw returned a different model, and a different answer,
% on every call.
if nargin < 3
    seed = 23000;
end
if nargin < 1 || isempty(map)
    rng(seed);
    map = MAP.rand;
end
if nargin<2
    k = 2;
end
model = Network('M/MAP/k');
%% Block 1: nodes
source = Source(model, 'mySource');
queue = Queue(model, 'myQueue', SchedStrategy.FCFS);
sink = Sink(model, 'mySink');
%% Block 2: classes
oclass = OpenClass(model, 'myClass');
source.setArrival(oclass, Exp(1));
queue.setService(oclass, map);
queue.setNumberOfServers(k);
%% Block 3: topology
model.link(Network.serialRouting(source,queue,sink));
end