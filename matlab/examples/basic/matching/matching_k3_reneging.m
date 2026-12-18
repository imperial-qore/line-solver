% Stochastic matching on K3 with impatient jobs (Kempton 2026, Table 6.1).
% Three open classes arrive as Poisson processes of rate 1 at a Matching node
% with capacity 10. A waiting job reneges after a patience time of mean 2:
% Erlang-2 for class C1, exponential for C2 and C3. Patience breaks the
% product form, so the model is solved by SolverCTMC on the ordered word of
% (class, patience phase) pairs, and checked against SolverSSA.
% Thesis values: QLen = (0.365779, 0.291260, 0.291260), reneging rates
% (0.107629, 0.145630, 0.145630), so Tput = 1 - reneging rate.
clear node jobclass

model  = Network('K3reneging');
source = Source(model, 'Source');
match  = Matching(model, 'Match');
sink   = Sink(model, 'Sink');

jobclass = cell(1, 3);
for i = 1:3
    jobclass{i} = OpenClass(model, sprintf('C%d', i));
    source.setArrival(jobclass{i}, Exp(1));
end
match.setCompatibility([0 1 1; 1 0 1; 1 1 0]);
match.setCap(10);
match.setPatience(jobclass{1}, Erlang.fitMeanAndOrder(2, 2));
match.setPatience(jobclass{2}, Exp(0.5));
match.setPatience(jobclass{3}, Exp(0.5));

P = model.initRoutingMatrix;
for i = 1:3
    P{jobclass{i}} = Network.serialRouting(source, match, sink);
end
model.link(P);

AvgTableCTMC = CTMC(model).getAvgTable
model.reset();
AvgTableSSA = SSA(model, 'samples', 5e4, 'seed', 23000).getAvgTable
