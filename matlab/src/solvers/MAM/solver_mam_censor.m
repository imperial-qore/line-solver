function [QN,UN,RN,TN,CN,XN,totiter,info] = solver_mam_censor(sn, options)
% [QN,UN,RN,TN,CN,XN,TOTITER,INFO] = SOLVER_MAM_CENSOR(SN, OPTIONS)
%
% The 'censor' method of SolverMAM: the network CTMC read as a system of
% connected level-dependent QBDs and solved by the successive censoring
% algorithm of Baer, Al Hanbali, Boucherie and van Ommeren (Ann. Oper. Res.
% 310:389-410, 2022), LDQBD_CENSOR.
%
% THE CHAIN. The generator and state space are those SolverCTMC builds
% (SOLVER_CTMC, so open classes are truncated at options.cutoff exactly as
% there), and the metrics are SolverCTMC's own extraction: only the
% stationary solve is replaced, through the stationary-solver argument of
% SOLVER_CTMC_ANALYZER.
%
% THE LEVEL is the total job count at one station, the LEVEL STATION:
% options.config.censor_level (a station name or index) or, by default, each
% station in decreasing order of the range of its job count until one works.
% The PHASE of a state is its local state at the level station.
%
% THE SETS are the classes of a partition keyed by the local states of a
% subset of the other stateful nodes. Every subset is a candidate, down to the
% empty key, a single set, which is plain linear level reduction and applies
% whenever every transition moves the level station by at most one job. Among
% the candidates that admit an order (below) the one with the least estimated
% work is solved, see MAM_CENSOR_SOLVE. Inside a set the levels present are
% renumbered by rank.
%
% THE ORDER. Censoring a set k adds, between the remaining states i and j, the
% paths i -> k -> ... -> k -> j, and this fill depends on WHICH sets have been
% censored, not on the order: so the pattern each set has when its turn comes
% is fixed by the sets before it, and it only grows. A set must be block
% tridiagonal by level when censored (and the last one when solved), so an
% elimination that breaks any remaining set is never part of a valid order.
% The order is built greedily on the sparsity pattern: at each step a set is
% censored whose fill keeps every remaining set block tridiagonal, the one
% with the least fill. The values never cancel (the update is nonnegative), so
% the structural verdict is LDQBD_CENSOR's numeric one.
%
% A reducible chain is solved on its recurrent class when it has exactly one;
% with several the answer depends on the initial state and the method refuses.
%
% INFO reports the level station, the set key (stateful node indices), the
% number of sets, the order found, the phase counts, the estimated work and
% how many candidate partitions were ordered.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

info = struct('levelStation', NaN, 'keyNodes', [], 'nsets', 0, 'order', [], 'nstates', 0);
% An open model with an infinite cutoff (the SolverMAM default) takes
% SolverCTMC's own fallback from @SolverCTMC/runAnalyzer, which this path
% bypasses by calling solver_ctmc_analyzer directly: the untruncated chain
% cannot be generated.
if any(isinf(sn.njobs)) && isinf(options.cutoff)
    options.cutoff = ceil(6000^(1/(sn.nstations*sn.nclasses)));
    line_warning(mfilename, sprintf('The model has open chains and no finite cutoff, setting cutoff=%d.\n', options.cutoff));
end
stat = @(Q, SS, SSa, snx) censor_stationary(Q, SS, SSa, snx, options);
[QN,UN,RN,TN,CN,XN] = solver_ctmc_analyzer(sn, options, stat);
totiter = 1;

    function pi = censor_stationary(Q, SS, SSa, snx, opt)
        [pi, info] = mam_censor_solve(Q, SS, SSa, snx, opt);
    end
end

function [pi, info] = mam_censor_solve(Q, SS, SSa, sn, options)
n = size(Q,1);
info = struct('levelStation', NaN, 'keyNodes', [], 'nsets', 0, 'order', [], 'nstates', n);

% SIZE. The level blocks are dense (and the C++ port densifies the whole
% permuted chain), so the method stops at options.config.censor_states_max
% states. The bound is on the generated chain, so it is the same in every
% codebase; SolverMAM.supportsModelMethod screens with the worst-case estimate
% of CTMC_STATE_SPACE_LOGSIZE, which is never below it.
statesMax = 10000;
if isfield(options.config, 'censor_states_max') && ~isempty(options.config.censor_states_max)
    statesMax = options.config.censor_states_max;
end
if n > statesMax
    line_error('LINE:unsupported:StateSpace', mfilename, sprintf(['the censor method ' ...
        'solves chains of at most options.config.censor_states_max = %d states, and this ' ...
        'one has %d. Raise the cap, lower options.cutoff, or use SolverCTMC.'], statesMax, n));
end

% recurrent class
A = Q; A(1:n+1:end) = 0;
[I, recurrent] = stronglyconncomp(A > 0);
if sum(recurrent) ~= 1
    line_error('LINE:unsupported:Structure', mfilename, sprintf(['the censor method needs a ' ...
        'chain with one recurrent class; this one has %d, so its stationary distribution ' ...
        'depends on the initial state'], sum(recurrent)));
end
keep = find(recurrent(I));
Qr = Q(keep, keep);
SS = SS(keep,:);
SSa = SSa(keep,:);
nr = numel(keep);

% job count of each station in each state; SSa holds per-class counts by
% STATION, (ist-1)*K+k, as solver_ctmc_analyzer reads it
K = sn.nclasses;
M = sn.nstations;
cnt = zeros(nr, M);
for ist = 1:M
    cnt(:,ist) = sum(SSa(:, (ist-1)*K + (1:K)), 2);
end
% column span of each stateful node in a StateSpace row
w = cellfun(@(s) size(s,2), sn.space(:)');
sfShift = [0, cumsum(w(1:end-1))];

% candidate level stations
if isfield(options.config, 'censor_level') && ~isempty(options.config.censor_level)
    cand = censor_level_station(sn, options.config.censor_level);
else
    rng = max(cnt,[],1) - min(cnt,[],1);
    % a Source holds Inf jobs in every state: no level, range 0 (Inf-Inf is NaN)
    rng(~isfinite(rng)) = 0;
    [~, cand] = sort(rng, 'descend');
    cand = cand(rng(cand) > 0);
    if isempty(cand)
        cand = 1;
    end
end

P = Qr ~= 0;
P(1:nr+1:end) = false;
[pr, pc] = find(P);
% Every feasible (level station, key) pair is a candidate partition. The one
% with the least estimated work is solved: the block LU of each set costs
% sum_l p_l^3, and the update of the remaining sets n_k*|cols|*(max p + |rows|).
% The factor term alone is a lower bound, so a candidate whose bound already
% exceeds the best cost is not ordered at all; the single set (plain level
% reduction) is ordered first and bounds the rest. Partitions into more than
% MAXSETS sets, or into singletons, are skipped: the greedy order is quadratic
% in the number of sets and a singleton partition is Gaussian elimination.
MAXSETS = 64;
best = struct('cost', Inf);
ncand = 0;
for L = cand
    lev = cnt(:,L);
    % a single set needs every transition to move the level by at most one
    if any(abs(lev(pr) - lev(pc)) > 1)
        continue
    end
    lsf = sn.stationToStateful(L);
    others = setdiff(1:sn.nstateful, lsf);
    for sz = 0:numel(others)
        subsets = nchoosek_rows(others, sz);
        for t = 1:size(subsets,1)
            keyNodes = subsets(t,:);
            cols = [];
            for isf = keyNodes
                cols = [cols, sfShift(isf) + (1:w(isf))]; %#ok<AGROW>
            end
            if isempty(cols)
                setid = ones(nr,1);
            else
                [~,~,setid] = unique(SS(:,cols), 'rows');
            end
            S = max(setid);
            if S > MAXSETS || (S > 1 && S == nr)
                continue
            end
            lvl = zeros(nr,1);
            pcnt = cell(1,S);
            for s = 1:S
                ix = find(setid == s);
                [~,~,lvl(ix)] = unique(lev(ix));
                pcnt{s} = accumarray(lvl(ix), 1)';
            end
            if sum(cellfun(@(x) sum(x.^3), pcnt)) >= best.cost
                continue
            end
            [ord, cost] = censor_order(P, setid, lvl, S, pcnt);
            ncand = ncand + 1;
            if ~isempty(ord) && cost < best.cost
                best = struct('cost', cost, 'L', L, 'keyNodes', keyNodes, 'setid', setid, ...
                    'lvl', lvl, 'S', S, 'ord', ord);
            end
        end
    end
end
if ~isfinite(best.cost)
    line_error('LINE:unsupported:Structure', mfilename, ['the censor method found no level ' ...
        'station whose job count changes by at most one job per transition; the chain is not ' ...
        'a system of connected LDQBDs in any station''s queue length']);
end

% permute to (set, level, phase) and solve
S = best.S; setid = best.setid; lvl = best.lvl; ord = best.ord;
perm = zeros(nr,1);
phases = cell(1,S);
pos = 0;
for j = 1:S
    ix = find(setid == ord(j));
    [~, o] = sortrows([lvl(ix), ix]);
    ix = ix(o);
    perm(pos + (1:numel(ix))) = ix;
    pos = pos + numel(ix);
    phases{j} = accumarray(lvl(ix), 1)';
end
piPerm = ldqbd_censor(Qr(perm,perm), phases);
pir = zeros(nr,1);
pir(perm) = piPerm(:);
pi = zeros(1,n);
pi(keep) = pir;
info.levelStation = best.L;
info.keyNodes = best.keyNodes;
info.nsets = S;
info.order = ord;
info.phases = phases;
info.cost = best.cost;
info.ncandidates = ncand;
line_debug(['censor: level station %d, key on %d stateful node(s), %d set(s), %d states, ' ...
    '%d candidate partition(s) ordered'], best.L, numel(best.keyNodes), S, nr, ncand);
end

function [ord, cost] = censor_order(P, setid, lvl, S, pcnt)
% Greedy structural elimination order and its estimated work; [] if none.
nr = numel(setid);
alive = true(nr,1);
% every set must start block tridiagonal by level
[r,c] = find(P);
same = setid(r) == setid(c);
if any(same & abs(lvl(r) - lvl(c)) > 1)
    ord = [];
    cost = Inf;
    return
end
cost = 0;
remaining = 1:S;
ord = zeros(1,S);
for step = 1:S-1
    best = 0; bestFill = Inf; bestF = []; bestWork = 0;
    for k = remaining
        kix = find(setid == k);
        B = find(alive & setid ~= k);
        [F, ncols] = censor_fill(P, kix, B);
        [fr, fc] = find(F);
        gr = B(fr); gc = B(fc);
        if any(setid(gr) == setid(gc) & abs(lvl(gr) - lvl(gc)) > 1)
            continue
        end
        nf = nnz(F & ~P(B,B));
        if nf < bestFill
            best = k; bestFill = nf; bestF = {gr, gc};
            bestWork = sum(pcnt{k}.^3) + numel(kix) * ncols * ...
                (max(pcnt{k}) + nnz(any(P(B,kix),2)));
        end
    end
    if best == 0
        ord = [];
        cost = Inf;
        return
    end
    cost = cost + bestWork;
    P = P | sparse(bestF{1}, bestF{2}, true, nr, nr);
    kix = setid == best;
    P(kix,:) = false;
    P(:,kix) = false;
    alive(kix) = false;
    ord(step) = best;
    remaining(remaining == best) = [];
end
ord(S) = remaining;
cost = cost + sum(pcnt{remaining}.^3);
end

function [F, ncols] = censor_fill(P, kix, B)
% Pattern of P_Bk * (paths inside k) * P_kB, and the number of columns of B it touches.
X = P(kix, B);
cols = find(any(X,1));
ncols = numel(cols);
F = sparse(numel(B), numel(B)) > 0;
if isempty(cols)
    return
end
X = X(:, cols);
Pkk = P(kix, kix);
while true
    Xn = X | (Pkk * X > 0);
    if nnz(Xn) == nnz(X)
        break
    end
    X = Xn;
end
F = sparse(numel(B), numel(B)) > 0;
F(:, cols) = (P(B, kix) * X) > 0;
end

function L = censor_level_station(sn, spec)
if ischar(spec) || isstring(spec)
    L = find(strcmp(sn.nodenames(sn.stationToNode), char(spec)), 1);
    if isempty(L)
        line_error('LINE:input:Argument', mfilename, sprintf(['options.config.censor_level ' ...
            'names no station: %s'], char(spec)));
    end
elseif isnumeric(spec) && isscalar(spec) && spec >= 1 && spec <= sn.nstations && spec == round(spec)
    L = spec;
else
    line_error('LINE:input:Argument', mfilename, ['options.config.censor_level must be a ' ...
        'station name or index']);
end
end

function C = nchoosek_rows(v, k)
if k == 0
    C = zeros(1,0);
elseif k == numel(v)
    C = v(:)';
else
    C = nchoosek(v, k);
end
end
