function closedRenegingRefusal(classname, where)
% CLOSEDRENEGINGREFUSAL(CLASSNAME, WHERE)
%
% Refuses RENEGING on a CLOSED class (LINE:input:Model). A renege in LINE removes
% the waiting job from the network (State.afterEventStation, EventType.RENEGE),
% which a closed class cannot do: its population is fixed. Before this was
% refused, solvers disagreed with no warning on Delay -> FCFS Queue, N=4,
% Exp(0.5) patience: CTMC dropped the transition and returned the no-patience
% answer (QLen 1.17/2.83), while SSA, JMT and LDES destroyed jobs until the one
% in service was left (QLen summing to 1.0). JMT's own GUI offers impatience to
% open classes only. One sentence for Queue.setPatience, JobClass.setPatience
% and refreshStruct, which catches a model built any other way (e.g. JSON).

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

line_error('LINE:input:Model', mfilename, sprintf(['Class "%s" is closed, but reneging%s removes a ' ...
    'waiting job from the network, which would change a closed population. Reneging is defined for ' ...
    'open classes only; model the abandonment as a routing (e.g. a probabilistic exit back to the ' ...
    'reference station) or use an open class.'], classname, where));
end
