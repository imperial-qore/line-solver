function model = gallery_mmap1(map,seed)
% With no MAP given, a random one is drawn from a FIXED seed (default 23000,
% as in gallery_mapmk and the Python and C++ twins), so repeated calls build
% the same model; it is then rescaled to mean 0.5 (MAP.setMean keeps the SCV
% and the autocorrelations), giving utilization 0.5 under the rate-1 arrivals.
if nargin < 2
    seed = 23000;
end
if nargin < 1 || isempty(map)
    rng(seed);
    map = MAP.rand;
    map.setMean(0.5);
end
model = Network('M/MAP/1');
%% Block 1: nodes
source = Source(model, 'mySource');
queue = Queue(model, 'myQueue', SchedStrategy.FCFS);
sink = Sink(model, 'mySink');
%% Block 2: classes
oclass = OpenClass(model, 'myClass');
source.setArrival(oclass, Exp(1));
queue.setService(oclass, map);
%% Block 3: topology
model.link(Network.serialRouting(source,queue,sink));
end