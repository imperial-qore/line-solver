function passage_attackgraph()
% PASSAGE_ATTACKGRAPH
%
% Security questions asked as first passages with a TABOO set: the passage into
% a target set B counts only if the chain does not enter the taboo set C first.
% In the CSL notation of Baier, Haverkort, Hermanns and Katoen (IEEE TSE 2003)
% this is the time-bounded until P=?[ !C U<=t B ].
%
% Part 1 is a timed attack graph. Its state is the set of security conditions
% the attacker holds; the attacker starts with a foothold on the web server.
% Two exploits race to a database account (an OR), phishing yields a
% credential, and privilege escalation needs BOTH the account and the
% credential (an AND) to reach root. An intrusion detection system (IDS) raises
% the alarm at a constant rate. Conditions are never lost, so the reachable
% state space is the lattice of condition sets and is built here directly.
%
% Part 2 asks the same kind of question of a queueing model: a flooding attack
% leaves a backlog in a finite buffer, and the question is whether the buffer
% overflows before the server clears the backlog. Here the state sets are named
% by predicates over the model's state, and SolverCTMC answers directly.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

%% 1. Timed attack graph
% condition bits: 1 = cred, 2 = dbuser, 3 = root, 4 = detected
% each exploit: {name, preconditions, postcondition, rate [1/h]}
for idsRate = [0.05, 0.10]
    exploits = {
        'phish',   [],    1, 0.30;
        'sqli',    [],    2, 0.50;
        'rce',     [],    2, 0.20;
        'privesc', [1 2], 3, 0.40;
        'ids',     [],    4, idsRate};
    [Q, S] = attack_chain(exploits, 4);
    pi0 = double(sum(S,2) == 0)';          % nothing held but the foothold
    root = find(S(:,3))';                  % target: root obtained
    detected = find(S(:,4) & ~S(:,3))';    % taboo: alarm raised before root

    tset = [1 6 24 Inf];
    Fu = ctmc_passage_taboo(Q, pi0, root, detected, tset);
    Fa = ctmc_passage_taboo(Q, pi0, root, [], tset);
    [~, mu] = ctmc_passage_taboo_moments(Q, pi0, root, detected, 2);
    [~, mttsf] = ctmc_passage_moments(Q, pi0, root, 1);

    fprintf('Attack graph, %d states, IDS alarm rate %.2f/h\n', size(S,1), idsRate);
    fprintf('  t [h]   P(root before alarm by t)   P(root by t)\n');
    for i = 1:numel(tset)
        fprintf('  %-7g %-27.6f %.6f\n', tset(i), Fu(i), Fa(i));
    end
    fprintf('  mean time to root, given no alarm first = %.4f h (st.dev. %.4f h)\n', mu(1), sqrt(mu(2)-mu(1)^2));
    fprintf('  mean time to root (MTTSF)               = %.4f h\n\n', mttsf);
end

%% 2. Flooding a finite buffer
% M/M/1/K web server; a flood has left 3 requests queued. Does the buffer fill
% (requests start being dropped) before the backlog is cleared?
lambda = 1.2; mu = 1.0; K = 8; n0 = 3;
model = Network('flood');
source = Source(model, 'Attacker');
server = Queue(model, 'WebServer', SchedStrategy.FCFS);
sink = Sink(model, 'Sink');
req = OpenClass(model, 'Request');
source.setArrival(req, Exp(lambda));
server.setService(req, Exp(mu));
server.setNumberOfServers(1);
server.setCapacity(K);
model.link(Network.serialRouting(source, server, sink));

solver = SolverCTMC(model, 'cutoff', K, 'verbose', 0);
backlog = @(s) s.at(server).total() == n0;
full = @(s) s.at(server).total() == K;
cleared = @(s) s.at(server).total() == 0;

[RD, out] = solver.getCdfFirstPassT(backlog, full, cleared, [5 20 Inf]);
[m, ~, p] = solver.getFirstPassTMoments(backlog, full, 1, cleared);
% gambler's ruin: probability of hitting K before 0 from n0
r = mu/lambda;
pExact = (1 - r^n0) / (1 - r^K);
fprintf('Flooded M/M/1/%d, lambda=%g, mu=%g, backlog %d\n', K, lambda, mu, n0);
fprintf('  P(buffer full before backlog cleared, by t=5)  = %.6f\n', RD(1,1));
fprintf('  P(buffer full before backlog cleared, by t=20) = %.6f\n', RD(2,1));
fprintf('  P(buffer full before backlog cleared, ever)    = %.6f (gambler''s ruin %.6f)\n', out.reachprob, pExact);
fprintf('  mean time to fill, given it fills first        = %.4f\n', m(1));
fprintf('  same probability from every backlog level      = %s\n', mat2str(round(p(:)',4)));
end

function [Q, S] = attack_chain(exploits, ncond)
% Generator of a monotone attack graph over the condition sets reachable from
% the empty set: an exploit fires when its preconditions are held and its
% postcondition is not. S(i,:) is the 0/1 condition vector of state i.
S = zeros(1, ncond);
rows = []; cols = []; vals = [];
i = 1;
while i <= size(S,1)
    for e = 1:size(exploits,1)
        pre = exploits{e,2}; post = exploits{e,3}; rate = exploits{e,4};
        if all(S(i,pre)) && ~S(i,post)
            s = S(i,:); s(post) = 1;
            [found, j] = ismember(s, S, 'rows');
            if ~found
                S(end+1,:) = s; %#ok<AGROW>
                j = size(S,1);
            end
            rows(end+1) = i; cols(end+1) = j; vals(end+1) = rate; %#ok<AGROW>
        end
    end
    i = i + 1;
end
n = size(S,1);
Q = full(sparse(rows, cols, vals, n, n));
Q = ctmc_makeinfgen(Q);
end
