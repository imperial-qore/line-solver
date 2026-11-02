function renv_lqn_attackgraph()
% RENV_LQN_ATTACKGRAPH
%
% An attack graph driving a layered queueing network, inspired by J. Soikkeli,
% G. Casale, L. Munoz-Gonzalez, E. C. Lupu, "Redundancy Planning for Cost
% Efficient Resilience to Cyber Attacks", IEEE TDSC 2023.
%
% The attack model is the one of passage_attackgraph_redundancy: each scenario
% is a plan of exploits, step k takes an exponential time of mean tau and is
% detected with probability pd, and every end state of the chain is an outcome
% in which the attacker disrupts the servers it holds. Here the chain becomes a
% random ENVIRONMENT. Every state of the chain is a stage; while the attack is
% in progress the service runs at full capacity, an outcome takes the disrupted
% servers out for an exponential repair time of mean tr, and the restored and
% contained stages are ABSORBING. The environment is therefore an absorbing
% chain, which SolverENV method 'occupation' solves: each distinct stage LQN is
% solved once in steady state, and the stages are weighted by the time the
% environment is expected to spend in them over the horizon [0,T], starting
% from the scenario weights given in options.config.env_init.
%
% The service is a three-tier LQN: 260 clients call an application tier whose
% processor multiplicity is the number of available application servers
% (regular plus alternative), which calls a database-server tier, which calls
% the database. A tier with no server left has multiplicity 0 and stops the
% service. As in the paper, a stage counts as DOWNTIME when its throughput falls
% below 90% of the undisrupted one.
%
% Allocation x = [SA, SAA, SD, DB]: regular and alternative application servers,
% database servers, databases. See passage_attackgraph_redundancy for the
% privileges and vulnerabilities.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

pd = 0.3;      % detection probability of a detectable step
T = 720;       % horizon [h]: one month
caseNo = 1;    % repeats on identical servers are not detectable
Xcache = containers.Map();
Xref = stage_tput([2 0 3 1], Xcache);
fprintf('Undisrupted throughput Xref = %.4f req/s, downtime when X < %.4f\n\n', Xref, 0.9*Xref);
fprintf('%-14s %-6s %-8s %-14s %-12s %s\n', 'allocation', 'tr[h]', 'stages', 'E[X]/Xref', 'E[down] [h]', 'P(in repair at T)');
for x = {[2 0 3 1], [2 2 3 1]}
    for tr = [10 72]
        [env, pi0, avail] = attack_environment(x{1}, pd, caseNo, tr);
        options = SolverENV.defaultOptions;
        options.method = 'occupation';
        options.timespan = [0, T];
        options.config.env_init = pi0;
        options.verbose = VerboseLevel.SILENT;
        lnSolvers = containers.Map(); % stages sharing an LQN share its solver
        solver = SolverENV(env, @(m) ln_solver(m, lnSolvers), options);
        solver.getAvg();
        [occ, w] = solver.getStageOccupation();
        X = zeros(1, numel(occ));
        for e = 1:numel(occ)
            X(e) = stage_tput(avail(e,:), Xcache);
        end
        down = X < 0.9 * Xref;
        Q = expm_final(env, pi0, T);
        fprintf('%-14s %-6g %-8d %-14.4f %-12.2f %.4f\n', mat2str(x{1}), tr, numel(occ), ...
            sum(w .* X) / Xref, sum(occ(down)), sum(Q(any(avail < x{1}, 2))));
    end
end
end

function [env, pi0, avail] = attack_environment(x, pd, caseNo, tr)
% Stages 1..n are the states of the attack chain; an outcome state that took
% servers out runs the disrupted LQN until repair, then moves to the absorbing
% restored stage n+1. Stages with the same availability share one LQN object.
[Q, pi0, outc] = attack_chain(x, pd, caseNo);
n = size(Q, 1);
avail = repmat(x, n+1, 1);
for o = 1:numel(outc)
    avail(outc(o).state, :) = x - outc(o).down';
end
models = containers.Map();
env = Environment('AttackGraph');
for e = 1:n+1
    key = mat2str(avail(e,:));
    if ~isKey(models, key)
        models(key) = three_tier_lqn(avail(e,:));
    end
    env.addStage(sprintf('S%d', e), key, models(key));
end
for i = 1:n
    for j = find(Q(i,:) > 0 & (1:n) ~= i)
        env.addTransition(sprintf('S%d', i), sprintf('S%d', j), Exp(Q(i,j)));
    end
end
for o = 1:numel(outc)
    if any(outc(o).down)
        env.addTransition(sprintf('S%d', outc(o).state), sprintf('S%d', n+1), Exp(1/tr));
    end
end
pi0 = [pi0, 0];
end

function p = expm_final(env, pi0, T)
% Probability of each stage at time T, from the same exponential arcs.
E = numel(pi0);
A = zeros(E);
for e = 1:E
    for h = setdiff(1:E, e)
        if ~isa(env.env{e,h}, 'Disabled')
            A(e,h) = env.env{e,h}.getRate();
        end
    end
end
A = A - diag(sum(A, 2));
p = pi0 * expm(A * T);
end

function s = ln_solver(model, lnSolvers)
if ~isKey(lnSolvers, model.getName())
    lnSolvers(model.getName()) = SolverLN(model, @(layer) SolverMVA(layer, 'verbose', false), 'verbose', false);
end
s = lnSolvers(model.getName());
end

function X = stage_tput(a, Xcache)
% Client throughput of the LQN with availability a, solved once per vector.
key = mat2str(a);
if ~isKey(Xcache, key)
    model = three_tier_lqn(a);
    [~, ~, ~, TN] = SolverLN(model, @(layer) SolverMVA(layer, 'verbose', false), 'verbose', false).getAvg();
    lsn = model.getStruct();
    Xcache(key) = TN(lsn.tshift + 1); % the reference task Clients
end
X = Xcache(key);
end

function model = three_tier_lqn(a)
% Clients -> application tier (SA + SAA servers) -> database servers -> database.
model = LayeredNetwork(sprintf('Service%s', mat2str(a)));
PC = Processor(model, 'ClientHost', Inf, SchedStrategy.INF);
PA = Processor(model, 'AppServers', a(1) + a(2), SchedStrategy.PS);
PS = Processor(model, 'DBServers', a(3), SchedStrategy.PS);
PD = Processor(model, 'Databases', a(4), SchedStrategy.PS);
TC = Task(model, 'Clients', 260, SchedStrategy.REF).on(PC);
TC.setThinkTime(Exp.fitMean(7));
TA = Task(model, 'App', Inf, SchedStrategy.INF).on(PA);
TS = Task(model, 'DBServer', Inf, SchedStrategy.INF).on(PS);
TD = Task(model, 'DB', Inf, SchedStrategy.INF).on(PD);
EC = Entry(model, 'Browse').on(TC);
EA = Entry(model, 'Serve').on(TA);
ES = Entry(model, 'Query').on(TS);
ED = Entry(model, 'Access').on(TD);
AC = Activity(model, 'Request', Immediate()).on(TC);
AC.boundTo(EC).synchCall(EA, 1);
AA = Activity(model, 'Render', Exp.fitMean(0.05)).on(TA);
AA.boundTo(EA).synchCall(ES, 1);
AA.repliesTo(EA);
AS = Activity(model, 'Plan', Exp.fitMean(0.04)).on(TS);
AS.boundTo(ES).synchCall(ED, 1);
AS.repliesTo(ES);
AD = Activity(model, 'Read', Exp.fitMean(0.02)).on(TD);
AD.boundTo(ED).repliesTo(ED);
end

function [Q, pi0, outc] = attack_chain(x, pd, caseNo)
% One path per (scenario, capability) plan, with a detection exit after every
% detectable step; the paths share nothing, so Q is block diagonal.
plans = attack_plans(x);
n = 0; rows = []; cols = []; vals = []; start = []; wplan = [];
outc = struct('state', {}, 'down', {});
for p = 1:numel(plans)
    steps = plans(p).steps;
    s = n + 1; n = n + 1;                 % state before the first step
    start(end+1) = s; wplan(end+1) = plans(p).weight; %#ok<AGROW>
    for k = 1:numel(steps)
        rate = 1/steps(k).tau;
        detectable = k > 1 && (~steps(k).rep || caseNo == 2);
        n = n + 1; nxt = n;
        if detectable
            n = n + 1; det = n;
            rows = [rows s s]; cols = [cols nxt det]; vals = [vals (1-pd)*rate pd*rate]; %#ok<AGROW>
            outc(end+1) = struct('state', det, 'down', disrupted({steps(1:k-1).atom}, x)); %#ok<AGROW>
        else
            rows = [rows s]; cols = [cols nxt]; vals = [vals rate]; %#ok<AGROW>
        end
        s = nxt;
    end
    outc(end+1) = struct('state', s, 'down', disrupted({steps.atom}, x)); %#ok<AGROW>
end
Q = ctmc_makeinfgen(full(sparse(rows, cols, vals, n, n)));
pi0 = zeros(1, n);
pi0(start) = wplan;
end

function plans = attack_plans(x)
% Scenario 1: WebLogic exploits on the application servers. Scenario 2: the
% database through the admin LAN. Scenario 3: the application servers through
% their OS, then the database, reusing V4-V6.
if x(2) > 0
    caps = {'reg', 'alt', 'both'};
else
    caps = {'reg'};
end
plans = struct('weight', {}, 'steps', {});
for c = 1:numel(caps)
    wc = 1/3 / numel(caps);
    [st, used] = step([], {}, 'P3', 'V3', 'net', 1);
    st1 = sa_part([], {}, x, caps{c}, {'P1','P2'}, {'V1','V2'}, {'P1A','P2A'}, {'V1A','V2A'});
    plans(end+1) = struct('weight', wc, 'steps', st1); %#ok<AGROW>
    [st3, used3] = step(st, used, 'P4', 'V4', 'net', 1);
    [st3, used3] = sa_part(st3, used3, x, caps{c}, {'P5','P6'}, {'V5','V6'}, {'P5A','P6A'}, {'V5A','V6A'});
    st3 = db_part(st3, used3, x);
    plans(end+1) = struct('weight', wc, 'steps', st3); %#ok<AGROW>
end
plans(end+1) = struct('weight', 1/3, 'steps', db_part(st, used, x));   % no diversified server on this path
end

function [st, used] = sa_part(st, used, x, cap, preg, vreg, palt, valt)
if any(strcmp(cap, {'reg', 'both'}))
    [st, used] = step(st, used, preg, vreg, 'SA', x(1));
end
if any(strcmp(cap, {'alt', 'both'}))
    [st, used] = step(st, used, palt, valt, 'SAA', x(2));
end
end

function st = db_part(st, used, x)
[st, used] = step(st, used, 'P7', 'V4', 'net', 1);
[st, used] = step(st, used, {'P8','P9'}, {'V5','V6'}, 'SD', 1);   % one database server is a stepping stone
st = step(st, used, 'P11', 'V9', 'DB', x(4));
end

function [st, used] = step(st, used, privs, vulns, type, copies)
% Obtain PRIVS on COPIES servers of TYPE, one server after the other.
privs = cellstr(privs); vulns = cellstr(vulns);
for j = 1:copies
    for q = 1:numel(privs)
        if j > 1
            tau = 4;                       % same exploit on an identical server
        elseif any(strcmp(vulns{q}, used))
            tau = 6;                       % vulnerability already exploited elsewhere
        else
            tau = 24;
        end
        s = struct('atom', sprintf('%s@%s%d', privs{q}, type, j), 'tau', tau, 'rep', j > 1);
        if isempty(st), st = s; else, st(end+1) = s; end %#ok<AGROW>
        used{end+1} = vulns{q}; %#ok<AGROW>
    end
end
end

function down = disrupted(atoms, x)
% Servers made unavailable by the disruptive privileges held: [SA SAA SD DB].
down = zeros(4, 1);
tgt = {{'P2','P6'}, 'SA'; {'P2A','P6A'}, 'SAA'; {'P9'}, 'SD'; {'P11'}, 'DB'};
for t = 1:size(tgt,1)
    hit = false(1, x(t));
    for a = 1:numel(atoms)
        tok = regexp(atoms{a}, '^(\w+)@([A-Za-z]+)(\d+)$', 'tokens', 'once');
        if any(strcmp(tok{1}, tgt{t,1})) && strcmp(tok{2}, tgt{t,2})
            hit(str2double(tok{3})) = true;
        end
    end
    down(t) = sum(hit);
end
end
