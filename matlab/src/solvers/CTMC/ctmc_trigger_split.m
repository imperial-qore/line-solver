function [keepFrac, moves] = ctmc_trigger_split(sn, node_p, class_p, state, new_state, stateSpaceHashed)
% [KEEPFRAC, MOVES] = CTMC_TRIGGER_SPLIT(SN, NODE_P, CLASS_P, STATE, NEW_STATE, STATESPACEHASHED)
%
% Third leg of a TRIGGER signal (Gelenbe's triggered customer movement) for
% one arc of the CTMC generator loop in solver_ctmc.
%
% The loop builds the two-party arc STATE -> NEW_STATE: the signal leaves its
% source and arrives at station i = NODE_P, where State.afterEventStationSignal
% removes one job as a NEGATIVE signal would. For a TRIGGER signal that job is
% not destroyed: with probability SN.SIGNALTRIGGER{CLASS_P}(i,k) it joins
% station k with its class c unchanged, and with the row deficit it leaves the
% network. This function returns how to split the arc:
%
%   KEEPFRAC  fraction of the arc weight that stays on STATE -> NEW_STATE
%             (job destroyed); 1 when the signal found station i empty
%   MOVES     struct array, one entry per reachable outcome of the arrival
%             at k: ns (target row of STATESPACEHASHED), frac (fraction of the
%             arc weight), node/isf (receiving node and its stateful index),
%             class (c), start/preempt (1 x K START/PREEMPT tags of the
%             arrival at k, for the derived filtrations).
%
% KEEPFRAC + sum([MOVES.frac]) = 1 except for arrivals that fall outside the
% truncated state space: those are losses (the job leaves), the same rule the
% rest of the CTMC applies to an arrival at a full station, so their share is
% kept on the original arc.
%
% STATE and NEW_STATE are rows of hashed local states (one per stateful node).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

keepFrac = 1;
moves = struct('ns', {}, 'frac', {}, 'node', {}, 'isf', {}, 'class', {}, 'start', {}, 'preempt', {});
ist = sn.nodeToStation(node_p);
trig = sn.signaltrigger{class_p}(ist, :);
if ~any(trig > 0)
    return
end
isf_p = sn.nodeToStateful(node_p);
[~, nirBefore] = State.toMarginal(sn, node_p, sn.space{isf_p}(state(isf_p), :));
[~, nirAfter] = State.toMarginal(sn, node_p, sn.space{isf_p}(new_state(isf_p), :));
dif = nirBefore(:)' - nirAfter(:)';
c = find(dif == 1);
if numel(c) ~= 1 || sum(dif) ~= 1
    return % the signal found no victim
end
for k = find(trig > 0)
    node_k = sn.stationToNode(k);
    isf_k = sn.nodeToStateful(node_k);
    [outh, ~, outp, outstart, outpreempt] = State.afterEventHashed(sn, node_k, new_state(isf_k), EventType.ARV, c);
    for o = 1:numel(outh)
        if outh(o) == -1
            continue
        end
        row = new_state;
        row(isf_k) = outh(o);
        ns = matchrow(stateSpaceHashed, row);
        if ns <= 0
            continue
        end
        m.ns = ns;
        m.frac = trig(k) * outp(o);
        m.node = node_k;
        m.isf = isf_k;
        m.class = c;
        m.start = tagRow(outstart, o, sn.nclasses);
        m.preempt = tagRow(outpreempt, o, sn.nclasses);
        moves(end+1) = m; %#ok<AGROW>
        keepFrac = keepFrac - m.frac;
    end
end
end

function t = tagRow(tags, o, K)
if ~isempty(tags) && o <= size(tags, 1)
    t = tags(o, :);
else
    t = zeros(1, K);
end
end
