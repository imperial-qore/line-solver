function bg = mam_bgchain_ctmc_phased(Nb, STb, Pb, sched, nservers, cshare, supp, options, phb, phs)
% BG = MAM_BGCHAIN_CTMC_PHASED(NB, STB, PB, SCHED, NSERVERS, CSHARE, SUPP, OPTIONS, PHB, PHS)
%
% The background chain of MAM_BGCHAIN_CTMC with a SERVICE-PHASE AXIS at the
% stations PHS (indices into the chain's support), the FCFS stations where
% some background class is served under a law of order above one
% (MAM_BGCHAIN_PHASED). Everywhere else the chain is the one
% MAM_BGCHAIN_CTMC builds, rate for rate.
%
% WHY. The mean-only chain is exact at an INF or PS station, which is
% insensitive to the service law beyond its mean, and under any discipline when
% the law IS exponential. At a FCFS station with, say, Erlang-3 service it is
% the M/M surrogate of an M/E3 server: on a closed Delay+FCFS cycle it returned
% the exponential answer to every digit, 1.3% off SolverCTMC on the queue length
% at N = 4. Carrying the phases of the jobs in service closes that gap.
%
% STATE. The population vector n(i,b) of MAM_BGCHAIN_CTMC plus, at each phased
% station i, the multiset of (class, phase) pairs of its min(e,c) jobs in
% service, with e = sum_b n(i,b). Jobs are exchangeable, so the multiset is a
% vector of counts over the phases of every class at i.
%
% DYNAMICS at a phased station i holding e closed jobs, with held =
% CSHARE(i,e+1) the mean number of servers they hold against the open work
% (min(e,c) when there is none) and f = held/min(e,c) the speed of each:
%   - a job of class b in phase p moves to phase q at rate f*T_b(p,q);
%   - it completes at rate f*t_b(p), t_b = -T_b*1, and routes as PB{b};
%   - on a completion with jobs waiting, the job that enters service is drawn
%     in RANDOM ORDER among the waiting ones, class b' with probability
%     (waiting of class b')/(total waiting), and starts in phase p' with
%     probability alpha_b'(p');
%   - an arriving job enters service, in phase p with probability alpha_b(p),
%     when a server is free, and waits otherwise.
% With a single closed class this is EXACT under FCFS. With several classes the
% random-order draw is the surrogate the mean-only chain already makes
% (MAM_BGCHAIN_CTMC).
% A completion that routes back to its own station leaves and re-enters, which
% for a phase-type law is NOT a no-op, unlike in the mean-only chain.
%
% PHB{b}{i} is [] or a struct with fields alpha (1 x P), T (P x P) and nonexp,
% the service law of background class b at support station i as built by
% MAM_BGCHAIN_CLASSPH, with mean STB(i,b). A class with PHB{b}{i} empty at a
% phased station is served there under the exponential of mean STB(i,b).
%
% The states are those reachable from one initial configuration, enumerated
% breadth first. Their number is MAM_BGCHAIN_PHASECOUNT, checked against
% options.config.bgstates_max BEFORE the enumeration, so the refusal is the
% one MAM_BGCHAIN_STATES predicts.
%
% Outputs: the struct of MAM_BGCHAIN_CTMC, with the same fields and meanings.
%
% See also MAM_BGCHAIN_CTMC, MAM_BGCHAIN_PHASED, MAM_BGCHAIN_CLASSPH,
% MAM_BGCHAIN_PHASECOUNT.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

Mc = size(STb, 1);
B  = numel(Nb);

if isfield(options, 'config') && isfield(options.config, 'bgstates_max')
    bgstates_max = options.config.bgstates_max;
else
    bgstates_max = 20000;
end

isph = false(1, Mc);
isph(phs) = true;

mu = zeros(Mc, B);
for b = 1:B
    for i = 1:Mc
        if isfinite(STb(i,b)) && STb(i,b) > 0
            mu(i,b) = 1 / STb(i,b);
        end
    end
end

%% Phase-type law of every class at every phased station
pa = cell(Mc, B); pT = cell(Mc, B); pt = cell(Mc, B);
nph = zeros(Mc, B);     % phases of class b at station i
off = zeros(Mc, B);     % offset of class b in the in-service vector of station i
nphs = zeros(1, Mc);    % length of the in-service vector of station i
for i = phs
    o = 0;
    for b = 1:B
        if ~isempty(phb{b}{i})
            a = phb{b}{i}.alpha(:)';
            T = phb{b}{i}.T;
        else
            a = 1;
            if mu(i,b) > 0
                T = -mu(i,b);
            else
                T = -1;
            end
        end
        pa{i,b} = a;
        pT{i,b} = T;
        pt{i,b} = -sum(T, 2)';
        nph(i,b) = numel(a);
        off(i,b) = o;
        o = o + numel(a);
    end
    nphs(i) = o;
end
cint = zeros(1, Mc);
cint(phs) = round(nservers(phs));

nbound = mam_bgchain_phasecount(Nb, supp, phs, nph, nservers);
if nbound > bgstates_max
    line_error('LINE:numerical:StateSpace', mfilename, sprintf(['The background chain of this model has %d states, above the ' ...
        'limit of %d. The chain enumerates the closed-class population vector over the %d stations ' ...
        'the closed classes visit, together with the service phases of the jobs in service at its ' ...
        'FCFS stations, and it carries %d classes. Lower options.config.bgaggr to ' ...
        'aggregate more of the closed chains into fewer classes, raise options.config.bgstates_max to ' ...
        'solve it anyway, or reduce the closed populations or the order of the service processes.'], ...
        nbound, bgstates_max, Mc, B));
end

% State vector layout: the population n(i,b) column-major (Mc*B entries), then
% the in-service vector of each phased station in the order of PHS.
insOff = zeros(1, Mc);
pos = Mc * B;
for i = phs
    insOff(i) = pos;
    pos = pos + nphs(i);
end
L = pos;

%% Initial state: every class at the first station of its support
v0 = zeros(1, L);
for b = 1:B
    idx = find(supp(:, b), 1);
    if isempty(idx)
        idx = 1;
    end
    v0((b-1)*Mc + idx) = round(Nb(b));
end
for i = phs
    free = min(sum(v0((0:B-1)*Mc + i)), cint(i));
    for b = 1:B
        take = min(free, v0((b-1)*Mc + i));
        if take > 0
            p0 = find(pa{i,b} > 0, 1);
            v0(insOff(i) + off(i,b) + p0) = v0(insOff(i) + off(i,b) + p0) + take;
            free = free - take;
        end
    end
end

%% Breadth-first enumeration of the reachable states and of the generator
cap0 = max(16, ceil(nbound));
states = zeros(cap0, L);
states(1, :) = v0;
index = containers.Map('KeyType', 'char', 'ValueType', 'double');
index(bgph_key(v0)) = 1;
nst = 1;
nnzmax = 16 * cap0;
rowsI = zeros(nnzmax, 1); rowsJ = zeros(nnzmax, 1); rowsV = zeros(nnzmax, 1);
nrec = 0;
tputs = zeros(cap0, Mc, B);
caps = zeros(cap0, Mc);
ushare = zeros(cap0, Mc, B);

h = 0;
while h < nst
    h = h + 1;
    v = states(h, :);
    pop = reshape(v(1:Mc*B), Mc, B);
    dest = zeros(0, L);
    drate = zeros(0, 1);
    for i = 1:Mc
        e = sum(pop(i, :));
        if e == 0
            continue;
        end
        if sched(i) == SchedStrategy.INF
            held = e;
        else
            held = cshare(i, min(e, size(cshare, 2) - 1) + 1);
        end
        if held <= 0
            continue;
        end
        caps(h, i) = held;
        if ~isph(i)
            for b = 1:B
                if pop(i, b) == 0 || mu(i, b) == 0
                    continue;
                end
                r = held * (pop(i, b) / e) * mu(i, b);
                tputs(h, i, b) = r;
                ushare(h, i, b) = pop(i, b) / e;
                for j = 1:Mc
                    if j == i || Pb{b}(i, j) <= 0
                        continue;
                    end
                    v2 = v;
                    v2((b-1)*Mc + i) = v2((b-1)*Mc + i) - 1;
                    [D, W] = bgph_arrive(v2, j, b, 1);
                    dest = [dest; D]; %#ok<AGROW>
                    drate = [drate; r * Pb{b}(i, j) * W]; %#ok<AGROW>
                end
            end
            continue;
        end
        nsv = min(e, cint(i));
        f = held / nsv;
        for b = 1:B
            base = insOff(i) + off(i,b);
            ushare(h, i, b) = sum(v(base + (1:nph(i,b)))) / nsv;
            for p = 1:nph(i,b)
                mcount = v(base + p);
                if mcount == 0
                    continue;
                end
                for q = 1:nph(i,b)
                    if q == p || pT{i,b}(p, q) <= 0
                        continue;
                    end
                    v2 = v;
                    v2(base + p) = v2(base + p) - 1;
                    v2(base + q) = v2(base + q) + 1;
                    dest = [dest; v2]; %#ok<AGROW>
                    drate = [drate; f * mcount * pT{i,b}(p, q)]; %#ok<AGROW>
                end
                rc = f * mcount * pt{i,b}(p);
                if rc <= 0
                    continue;
                end
                tputs(h, i, b) = tputs(h, i, b) + rc;
                v2 = v;
                v2((b-1)*Mc + i) = v2((b-1)*Mc + i) - 1;
                v2(base + p) = v2(base + p) - 1;
                [D1, W1] = bgph_start(v2, i, 1);
                for d1 = 1:size(D1, 1)
                    for j = 1:Mc
                        pij = Pb{b}(i, j);
                        if pij <= 0
                            continue;
                        end
                        [D2, W2] = bgph_arrive(D1(d1, :), j, b, W1(d1));
                        dest = [dest; D2]; %#ok<AGROW>
                        drate = [drate; rc * pij * W2]; %#ok<AGROW>
                    end
                end
            end
        end
    end
    for d = 1:size(dest, 1)
        k = bgph_key(dest(d, :));
        if isKey(index, k)
            t = index(k);
        else
            nst = nst + 1;
            if nst > size(states, 1)
                states(2*nst, L) = 0;
                tputs(2*nst, Mc, B) = 0;
                caps(2*nst, Mc) = 0;
                ushare(2*nst, Mc, B) = 0;
            end
            states(nst, :) = dest(d, :);
            index(k) = nst;
            t = nst;
        end
        if t == h
            continue;
        end
        nrec = nrec + 1;
        if nrec > numel(rowsI)
            rowsI(2*nrec) = 0; rowsJ(2*nrec) = 0; rowsV(2*nrec) = 0;
        end
        rowsI(nrec) = h; rowsJ(nrec) = t; rowsV(nrec) = drate(d);
    end
end

nstates = nst;
states = states(1:nstates, :);
tputs = tputs(1:nstates, :, :);
caps = caps(1:nstates, :);
ushare = ushare(1:nstates, :, :);
Q = sparse(rowsI(1:nrec), rowsJ(1:nrec), rowsV(1:nrec), nstates, nstates);
Q = ctmc_makeinfgen(Q);
if nstates == 1
    pi = 1;
else
    pi = ctmc_solve(Q, options);
end
pi = max(pi, 0);
pi = pi / sum(pi);

space = zeros(nstates, Mc, B);
for b = 1:B
    space(:, :, b) = states(:, (b-1)*Mc + (1:Mc));
end
QLen  = zeros(Mc, B);
Tput  = zeros(Mc, B);
Ubusy = zeros(Mc, B);
for b = 1:B
    QLen(:, b) = (pi * space(:, :, b))';
    Tput(:, b) = (pi * tputs(:, :, b))';
end
totClosed = sum(space, 3);
for i = 1:Mc
    if sched(i) == SchedStrategy.INF
        Ubusy(i, :) = QLen(i, :);
    else
        for b = 1:B
            Ubusy(i, b) = (pi * (caps(:, i) .* ushare(:, i, b))) / nservers(i);
        end
    end
end

bg = struct('space', space, 'pi', pi, 'Q', Q, 'QLen', QLen, 'Tput', Tput, ...
    'Ubusy', Ubusy, 'totocc', totClosed, 'nstates', nstates);

    function [D, W] = bgph_arrive(v, j, b, w)
        % States after a class-b arrival at station j, with their weights.
        v((b-1)*Mc + j) = v((b-1)*Mc + j) + 1;
        ej = sum(v((0:B-1)*Mc + j));
        if ~isph(j) || ej - 1 >= cint(j)
            D = v; W = w;
            return;
        end
        np = nph(j, b);
        D = zeros(0, L); W = zeros(0, 1);
        for pp = 1:np
            ap = pa{j, b}(pp);
            if ap <= 0
                continue;
            end
            v3 = v;
            v3(insOff(j) + off(j,b) + pp) = v3(insOff(j) + off(j,b) + pp) + 1;
            D = [D; v3]; %#ok<AGROW>
            W = [W; w * ap]; %#ok<AGROW>
        end
    end

    function [D, W] = bgph_start(v, i, w)
        % After a departure at phased station i (already removed from v), a
        % waiting job enters service in random order if one waits.
        ei = sum(v((0:B-1)*Mc + i));
        if ei < cint(i)
            D = v; W = w;
            return;
        end
        wait = zeros(1, B);
        for bb = 1:B
            wait(bb) = v((bb-1)*Mc + i) - sum(v(insOff(i) + off(i,bb) + (1:nph(i,bb))));
        end
        tot = sum(wait);
        if tot <= 0
            D = v; W = w;
            return;
        end
        D = zeros(0, L); W = zeros(0, 1);
        for bb = 1:B
            if wait(bb) <= 0
                continue;
            end
            for pp = 1:nph(i, bb)
                ap = pa{i, bb}(pp);
                if ap <= 0
                    continue;
                end
                v3 = v;
                v3(insOff(i) + off(i,bb) + pp) = v3(insOff(i) + off(i,bb) + pp) + 1;
                D = [D; v3]; %#ok<AGROW>
                W = [W; w * (wait(bb) / tot) * ap]; %#ok<AGROW>
            end
        end
    end
end

function k = bgph_key(v)
k = sprintf('%d,', v);
end
