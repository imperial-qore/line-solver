% Tutorial 17: colored generalized stochastic Petri net

model = Network('ColoredGSPN');
buffer = Place(model, 'Buffer');
server = Place(model, 'Server');
admit = Transition(model, 'admit');
serve = Transition(model, 'serve');
gold = ClosedClass(model, 'Gold', 2, buffer, 0);
silver = ClosedClass(model, 'Silver', 2, buffer, 0);

% Immediate admission: gold is chosen twice as often as silver, and only one token is in service
tokenClasses = {gold, silver};
names = {'gold', 'silver'};
weights = [2.0, 1.0];
rates = [3.0, 1.5];
for k = 1:2
    mode = admit.addMode(names{k});
    admit.setTimingStrategy(mode, TimingStrategy.IMMEDIATE);
    admit.setEnablingConditions(mode, tokenClasses{k}, buffer, 1);
    admit.setInhibitingConditions(mode, gold, server, 1);
    admit.setInhibitingConditions(mode, silver, server, 1);
    admit.setFiringOutcome(mode, tokenClasses{k}, server, 1);
    admit.setFiringWeights(mode, weights(k));
end

% Timed service, one exponential mode per color
for k = 1:2
    mode = serve.addMode(names{k});
    serve.setDistribution(mode, Exp(rates(k)));
    serve.setEnablingConditions(mode, tokenClasses{k}, server, 1);
    serve.setFiringOutcome(mode, tokenClasses{k}, buffer, 1);
end

P = model.initRoutingMatrix();
for k = 1:2
    P{tokenClasses{k}, tokenClasses{k}}(buffer, admit) = 1.0;
    P{tokenClasses{k}, tokenClasses{k}}(admit, server) = 1.0;
    P{tokenClasses{k}, tokenClasses{k}}(server, serve) = 1.0;
    P{tokenClasses{k}, tokenClasses{k}}(serve, buffer) = 1.0;
end
model.link(P);
buffer.setState([2, 2]);
server.setState([0, 0]);

ctmcTable = CTMC(model, 'cutoff', 4).getAvgTable()
ssaTable = SSA(model, 'seed', 23000, 'samples', 2e5).getAvgTable()
