% Stochastic matching on the 5-cycle C5 (Comte 2022, FCFM).
% Five open classes arrive at rate 1 and class i is compatible with classes
% i-1 and i+1 (mod 5). The waiting jobs form an independent set of the cycle,
% so at most two classes wait at once. The product form gives Z = 16 and
% L_i = 3/4 jobs waiting per class.
clear node jobclass

model  = Network('C5matching');
source = Source(model, 'Source');
match  = Matching(model, 'Match');
sink   = Sink(model, 'Sink');

R = 5;
jobclass = cell(1, R);
for i = 1:R
    jobclass{i} = OpenClass(model, sprintf('C%d', i));
    source.setArrival(jobclass{i}, Exp(1));
end
for i = 1:R
    match.setCompatibility(jobclass{i}, jobclass{mod(i, R) + 1});
end

P = model.initRoutingMatrix;
for i = 1:R
    P{jobclass{i}} = Network.serialRouting(source, match, sink);
end
model.link(P);

solver = NC(model);
AvgTable = solver.getAvgTable
Z = exp(solver.result.Prob.logNormConstAggr)   % 16
