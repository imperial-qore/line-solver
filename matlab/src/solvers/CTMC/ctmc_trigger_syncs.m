function [trigSync, trigArvD] = ctmc_trigger_syncs(sn, sync, nstates)
% [TRIGSYNC, TRIGARVD] = CTMC_TRIGGER_SYNCS(SN, SYNC, NSTATES)
%
% Flags the syncs that carry a TRIGGER signal (triggered customer movement)
% into a station with a nonzero row of SN.SIGNALTRIGGER, and allocates the
% sparse accumulators TRIGARVD{isf,r} (NSTATES x NSTATES) for the arrivals of
% moved class-r jobs at stateful node isf. Accumulators are allocated only for
% destination stations, all other cells stay empty. See ctmc_trigger_split.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

A = numel(sync);
trigSync = false(1, A);
trigArvD = cell(sn.nstateful, sn.nclasses);
if ~isfield(sn, 'signaltrigger') || isempty(sn.signaltrigger) || all(cellfun(@isempty, sn.signaltrigger))
    return
end
for a = 1:A
    if sync{a}.passive{1}.event ~= EventType.ARV
        continue
    end
    node_p = sync{a}.passive{1}.node;
    class_p = sync{a}.passive{1}.class;
    if class_p > numel(sn.signaltrigger) || isempty(sn.signaltrigger{class_p}) || node_p > sn.nnodes || ~sn.isstation(node_p)
        continue
    end
    trig = sn.signaltrigger{class_p}(sn.nodeToStation(node_p), :);
    if ~any(trig > 0)
        continue
    end
    trigSync(a) = true;
    for k = find(trig > 0)
        isf_k = sn.nodeToStateful(sn.stationToNode(k));
        for r = 1:sn.nclasses
            if isempty(trigArvD{isf_k, r})
                trigArvD{isf_k, r} = sparse(nstates, nstates);
            end
        end
    end
end
end
