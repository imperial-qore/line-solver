function passage_attackgraph_redundancy()
% PASSAGE_ATTACKGRAPH_REDUNDANCY
%
% The attack model of J. Soikkeli, G. Casale, L. Munoz-Gonzalez, E. C. Lupu,
% "Redundancy Planning for Cost Efficient Resilience to Cyber Attacks", IEEE
% TDSC 2023, Sec. 5.2-5.4, solved as first passages with a TABOO set.
%
% Each attack scenario is a fixed plan of exploits. Step k takes an exponential
% time of mean tau (24 h for a first exploit, 6 h when the vulnerability was
% already used elsewhere, 4 h to repeat a privilege on another server of the
% same type) and is detected with probability pd, which SPLITS its rate:
% (1-pd)/tau onward, pd/tau into "contained after k-1 steps". The first step,
% launched from outside, is never detected; in Case 1 neither are the repeats on
% identical servers. Scenarios have weight 1/3, and on a diversified allocation
% the attacker can exploit the regular servers, the alternative ones or both,
% again 1/3 each. Both enter through the initial distribution.
%
% Every end state of the chain is an attack OUTCOME. Its weight w_M is the
% probability of reaching it before any other end state (the others are the
% taboo set), and the conditional mean passage time is the time at which the
% attacker launches the disruption. The weights do not depend on tau, so they
% must equal the paper's (1-pd)^(m-1)*pd products, which is checked below.
%
% Allocation x = [SA, SAA, SD, DB]: regular and alternative application servers,
% database servers, databases. Privileges: P1/P2 user/admin WebLogic, P3 user
% LAN, P4 server admin, P5/P6 user/admin OS of an application server, P7 DB
% admin, P8/P9 user/admin OS of a database server, P11 admin Oracle; an A suffix
% marks the alternative server type. Disruptive privileges: P2, P6 (SA), P2A,
% P6A (SAA), P9 (SD), P11 (DB).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

pd = 0.3;
for x = {[2 0 3 1], [2 2 3 1]}
    for caseNo = [1 2]
        report(x{1}, pd, caseNo);
    end
end
end

function report(x, pd, caseNo)
[Q, pi0, outc] = attack_chain(x, pd, caseNo);
ends = [outc.state];
w = zeros(1, numel(outc)); tm = NaN(1, numel(outc));
for o = 1:numel(outc)
    others = setdiff(ends, outc(o).state);
    [~, ~, out] = ctmc_passage_taboo(Q, pi0, outc(o).state, others, []);
    w(o) = out.reachprob;
    [~, m] = ctmc_passage_taboo_moments(Q, pi0, outc(o).state, others, 1);
    tm(o) = m(1);
end
err = max(abs(w - [outc.wexact]));
avail = repmat(x, numel(outc), 1) - reshape([outc.down], 4, [])';
fprintf('Allocation %s, Case %d, pd = %.1f: %d outcomes, sum w = %.6f, max |w - (1-pd)^(m-1)*pd| = %.1e\n', ...
    mat2str(x), caseNo, pd, numel(outc), sum(w), err);
fprintf('  available [SA SAA SD DB]   probability   mean time to disruption [h]\n');
[rows, ~, g] = unique(avail, 'rows');
for r = size(rows,1):-1:1
    in = g == r;
    pw = sum(w(in));
    if isequal(rows(r,:), x)
        fprintf('  %-26s %-13.4f (no disruption)\n', mat2str(rows(r,:)), pw);
    else
        fprintf('  %-26s %-13.4f %.1f\n', mat2str(rows(r,:)), pw, sum(w(in).*tm(in))/pw);
    end
end
fprintf('  P(application tier fully down) = %.4f, P(database down) = %.4f\n\n', ...
    sum(w(avail(:,1)+avail(:,2) == 0)), sum(w(avail(:,4) == 0)));
end

function [Q, pi0, outc] = attack_chain(x, pd, caseNo)
% One path per (scenario, capability) plan, with a detection exit after every
% detectable step; the paths share nothing, so Q is block diagonal.
plans = attack_plans(x);
n = 0; rows = []; cols = []; vals = []; start = []; wplan = [];
outc = struct('state', {}, 'wexact', {}, 'down', {});
for p = 1:numel(plans)
    steps = plans(p).steps;
    s = n + 1; n = n + 1;                 % state before the first step
    start(end+1) = s; wplan(end+1) = plans(p).weight; %#ok<AGROW>
    wsurv = plans(p).weight;
    for k = 1:numel(steps)
        rate = 1/steps(k).tau;
        detectable = k > 1 && (~steps(k).rep || caseNo == 2);
        n = n + 1; nxt = n;
        if detectable
            n = n + 1; det = n;
            rows = [rows s s]; cols = [cols nxt det]; vals = [vals (1-pd)*rate pd*rate]; %#ok<AGROW>
            outc(end+1) = struct('state', det, 'wexact', wsurv*pd, 'down', disrupted({steps(1:k-1).atom}, x)); %#ok<AGROW>
            wsurv = wsurv * (1-pd);
        else
            rows = [rows s]; cols = [cols nxt]; vals = [vals rate]; %#ok<AGROW>
        end
        s = nxt;
    end
    outc(end+1) = struct('state', s, 'wexact', wsurv, 'down', disrupted({steps.atom}, x)); %#ok<AGROW>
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
    [st, used] = step([], {}, 'P3', 'V3', 'net', 1);               % never used by scenario 1
    st1 = []; used1 = {};
    st1 = sa_part(st1, used1, x, caps{c}, {'P1','P2'}, {'V1','V2'}, {'P1A','P2A'}, {'V1A','V2A'});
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
