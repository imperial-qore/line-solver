function [outspace, outrate, outprob, eventCache, outstart, outpreempt] = afterEventStationMatching(sn, ind, ist, inspace, event, class, isSimulation, eventCache, R, V, key)
% [OUTSPACE, OUTRATE, OUTPROB, EVENTCACHE, OUTSTART, OUTPREEMPT] = AFTEREVENTSTATIONMATCHING(...)
%
% Event handler for a Matching (SchedStrategy.FCFM) station.
%
% State layout (State.matchingSpace): the ordered word of waiting jobs, oldest
% first, as (class, patience phase) pairs zero-padded to the capacity W,
%   [c_1 k_1 ... c_W k_W | routing vars (V)].
% The waiting classes always form an independent set of the compatibility
% graph G = sn.nodeparam{ind}.compatibility.
%
% - ARV (passive): a class-r arrival is matched with the OLDEST waiting job of
%   a class s with G(r,s) = 1, which is removed from the word; the arrival
%   itself never enters. Both leave the node at once, in a single transition,
%   so no vanishing state is created. With no compatible job waiting the
%   arrival is appended in a patience phase drawn from the initial vector of
%   its patience law, or lost when the word already holds W jobs.
% - PHASE: a waiting class-r job moves between the transient phases of its
%   phase-type patience (D0 off-diagonal).
% - RENEGE: a waiting class-r job in phase k abandons at the exit rate of
%   that phase, D1(k,:) * 1.
% - DEP: none. Matched jobs leave inside the ARV transition, and their
%   throughput is recovered from the stationary distribution by
%   SOLVER_CTMC_MATCHING_TPUT.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

outspace = [];
outrate = [];
outprob = [];

cap = sn.cap(ist);
if isinf(cap)
    line_error(mfilename, 'A Matching node requires a finite capacity (setCap) for state-space generation.');
end
G = sn.nodeparam{ind}.compatibility;
W2 = size(inspace, 2) - V;
varcols = inspace(:, (W2+1):end);
nrows = size(inspace, 1);

for row = 1:nrows
    w = reshape(inspace(row, 1:W2), 2, [])';    % one row per position: [class phase]
    m = nnz(w(:, 1));
    w = w(1:m, :);
    switch event
        case EventType.ARV
            nb = find(G(class, w(:, 1)), 1, 'first');
            if ~isempty(nb)
                neww = w;
                neww(nb, :) = [];
                outspace = [outspace; sub_pack(neww, W2), varcols(row, :)]; %#ok<AGROW>
                outrate = [outrate; -1]; %#ok<AGROW>
                outprob = [outprob; 1]; %#ok<AGROW>
            elseif m < cap
                [ph, pr] = sub_entry(sn, ist, class);
                for j = 1:numel(ph)
                    outspace = [outspace; sub_pack([w; class ph(j)], W2), varcols(row, :)]; %#ok<AGROW>
                    outrate = [outrate; -1]; %#ok<AGROW>
                    outprob = [outprob; pr(j)]; %#ok<AGROW>
                end
            end
        case EventType.PHASE
            if ~sub_has_patience(sn, ist, class)
                continue
            end
            D0 = sn.impatienceProc{ist, class}{1};
            for p = find(w(:, 1) == class)'
                k = w(p, 2);
                for j = find(D0(k, :) > 0)
                    if j == k
                        continue
                    end
                    neww = w;
                    neww(p, 2) = j;
                    outspace = [outspace; sub_pack(neww, W2), varcols(row, :)]; %#ok<AGROW>
                    outrate = [outrate; D0(k, j)]; %#ok<AGROW>
                    outprob = [outprob; 1]; %#ok<AGROW>
                end
            end
        case EventType.RENEGE
            if ~sub_has_patience(sn, ist, class)
                continue
            end
            D1 = sn.impatienceProc{ist, class}{2};
            for p = find(w(:, 1) == class)'
                a = sum(D1(w(p, 2), :));
                if a <= 0
                    continue
                end
                neww = w;
                neww(p, :) = [];
                outspace = [outspace; sub_pack(neww, W2), varcols(row, :)]; %#ok<AGROW>
                outrate = [outrate; a]; %#ok<AGROW>
                outprob = [outprob; 1]; %#ok<AGROW>
            end
    end
end

outstart = State.tagPad([], size(outspace, 1), R);
outpreempt = State.tagPad([], size(outspace, 1), R);

if isSimulation
    if ~isnan(key) && isobject(eventCache)
        eventCache{key} = {outprob, outspace, outrate, outstart, outpreempt};
    end
    if size(outspace, 1) > 1
        if event == EventType.ARV
            cum = cumsum(outprob) / sum(outprob);
            ctr = 1 + max([0, find(rand > cum')]);
            outspace = outspace(ctr, :);
            outrate = -1;
            outprob = 1;
        else
            cum = cumsum(outrate) / sum(outrate);
            ctr = 1 + max([0, find(rand > cum')]);
            outspace = outspace(ctr, :);
            outrate = sum(outrate);
            outprob = 1;
        end
        outstart = outstart(ctr, :);
        outpreempt = outpreempt(ctr, :);
    end
end
end

function s = sub_pack(w, W2)
s = reshape(w', 1, []);
s = [s, zeros(1, W2 - numel(s))];
end

function tf = sub_has_patience(sn, ist, r)
tf = isfield(sn, 'impatienceClass') && sn.impatienceClass(ist, r) == ImpatienceType.RENEGING;
end

function [ph, pr] = sub_entry(sn, ist, r)
if ~sub_has_patience(sn, ist, r)
    ph = 1; pr = 1;
    return
end
alpha = map_pie(sn.impatienceProc{ist, r});
ph = find(alpha > 0);
pr = alpha(ph) / sum(alpha(ph));
end
