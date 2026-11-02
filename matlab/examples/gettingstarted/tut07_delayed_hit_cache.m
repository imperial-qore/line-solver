% Tutorial 7: delayed-hit cache with a processor-sharing retrieval queue

accessProb = [49, 49, 49, 49, 7, 1, 1] / 205;
model = Network('Retrieval');
source = Source(model, 'Source');
cacheNode = Cache(model, 'Cache', numel(accessProb), 6, ReplacementStrategy.RR);
queue = Queue(model, 'Queue', SchedStrategy.PS);
sink = Sink(model, 'Sink');

request = OpenClass(model, 'InitClass', 0);
hit = OpenClass(model, 'HitClass', 0);
miss = OpenClass(model, 'MissClass', 0);
source.setArrival(request, Exp(1));
cacheNode.setRead(request, DiscreteSampler(accessProb));
cacheNode.setHitClass(request, hit);
cacheNode.setMissClass(request, miss);
queue.setService(request, Exp(1));
cacheNode.setRetrievalSystem(request, miss, queue);

P = model.initRoutingMatrix();
P{request, request}(source, cacheNode) = 1.0;
P{request, request}(cacheNode, queue) = 1.0;
P{request, request}(queue, cacheNode) = 1.0;
P{hit, hit}(cacheNode, sink) = 1.0;
P{miss, miss}(cacheNode, sink) = 1.0;
model.link(P);

NC(model).getAvgTable();
% The cache getters return one entry per class; entry 1 is the read class
hitNC = cacheNode.getHitRatio(); missNC = cacheNode.getMissRatio();
fprintf('NC cache results: hit %.6f, miss %.6f\n', hitNC(1), missNC(1));

MVA(model).getAvgTable();
hitMVA = cacheNode.getHitRatio(); missMVA = cacheNode.getMissRatio(); residtMVA = cacheNode.getResidT();
fprintf('MVA cache results: hit %.6f, miss %.6f, retrieval latency %.6f\n', hitMVA(1), missMVA(1), residtMVA(1));
