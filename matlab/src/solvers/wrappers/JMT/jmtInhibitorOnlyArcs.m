function arcs = jmtInhibitorOnlyArcs(sn)
% ARCS = JMTINHIBITORONLYARCS(SN) place->transition pairs that carry a finite inhibitor
% threshold but no connection, as [place, transition] rows (node indices).
%
% An inhibitor arc is itself a place -> transition connection in JMT. A place that only
% inhibits a transition (no token flows along the arc) had no <connection> and no inhibiting
% vector, so JMT threw a NullPointerException in TransitionMatrix.getTotal. saveLinks writes
% these connections and saveInhibitingConditions lists the places among the inputs.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
arcs = zeros(0, 2);
for t = 1:sn.nnodes
    if sn.nodetype(t) ~= NodeType.Transition || isempty(sn.nodeparam{t}) ...
            || ~isfield(sn.nodeparam{t}, 'inhibiting') || isempty(sn.nodeparam{t}.inhibiting)
        continue
    end
    inh = sn.nodeparam{t}.inhibiting;
    for p = 1:sn.nnodes
        if sn.nodetype(p) ~= NodeType.Place || sn.connmatrix(p, t) > 0
            continue
        end
        for m = 1:numel(inh)
            if p <= size(inh{m}, 1) && any(isfinite(inh{m}(p, :)))
                arcs(end+1, :) = [p, t]; %#ok<AGROW>
                break
            end
        end
    end
end
end
