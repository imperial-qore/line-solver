% Stochastic matching on the complete graph K3 (Comte 2022, FCFM).
% Three open classes arrive as Poisson processes of rate 1. Any two distinct
% classes are compatible: an arrival is matched with the oldest waiting job of
% another class, otherwise it waits. The waiting jobs are always of a single
% class, and by the product form each class has L_i = 1/2 jobs waiting.
clear node jobclass

model  = Network('K3matching');
source = Source(model, 'Source');
match  = Matching(model, 'Match');
sink   = Sink(model, 'Sink');

lambda = [1 1 1];
jobclass = cell(1, 3);
for i = 1:3
    jobclass{i} = OpenClass(model, sprintf('C%d', i));
    source.setArrival(jobclass{i}, Exp(lambda(i)));
end

match.setCompatibility(jobclass{1}, jobclass{2});
match.setCompatibility(jobclass{1}, jobclass{3});
match.setCompatibility(jobclass{2}, jobclass{3});
% equivalently: match.setCompatibility([0 1 1; 1 0 1; 1 1 0]);

P = model.initRoutingMatrix;
for i = 1:3
    P{jobclass{i}} = Network.serialRouting(source, match, sink);
end
model.link(P);

AvgTable = NC(model).getAvgTable
