% The paw graph of Comte (2022, Fig. 1): a triangle on classes 1, 2, 3 and a
% pendant class 4 compatible only with class 3. Arrival rates are
% alpha = (1/4, 1/4, 3/8, 1/8). The maximal independent sets are {1,4} and
% {2,4}. The example solves the model without a capacity and with a buffer of
% at most 3 waiting jobs, where arrivals finding it full and unmatched are lost.
clear node jobclass

alpha = [0.25 0.25 0.375 0.125];
G = [0 1 1 0;
     1 0 1 0;
     1 1 0 1;
     0 0 1 0];

model  = Network('PawMatching');
source = Source(model, 'Source');
match  = Matching(model, 'Match');
sink   = Sink(model, 'Sink');

jobclass = cell(1, 4);
for i = 1:4
    jobclass{i} = OpenClass(model, sprintf('C%d', i));
    source.setArrival(jobclass{i}, Exp(alpha(i)));
end
match.setCompatibility(G);

P = model.initRoutingMatrix;
for i = 1:4
    P{jobclass{i}} = Network.serialRouting(source, match, sink);
end
model.link(P);

solver = NC(model);
AvgTable = solver.getAvgTable
Z = exp(solver.result.Prob.logNormConstAggr)   % 6
pairRates = solver.result.Match.rmatch         % rate of matched {i,j} pairs

% finite buffer: at most 3 jobs wait, unmatched arrivals to a full buffer are lost
match.setCap(3);
model.reset();
solver = NC(model);
AvgTableCap3 = solver.getAvgTable
lossProb = solver.result.Match.pblock
