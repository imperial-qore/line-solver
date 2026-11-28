function bool = ispnPreferred(self)
% BOOL = ISPNPREFERRED()
%
% True for a pure stochastic Petri net with an open class: every node is a
% Place, a Transition, a Source or a Sink, at least one is a Place, and some
% class is open, so some place may grow without bound. That is the shape the
% 'ispn' method of SolverMAM solves exactly (Haverkort 1998, ch. 17), so the
% mean-metric chooser hands such a model to SolverMAM with method 'ispn'. The
% iSPN requirements (one unbounded place, level-independent rates) are checked
% by SPN_ISPN when it runs; a net that breaks one is refused as unsupported and
% the delegate moves to the next candidate. Java SolverAUTO.ispnPreferred,
% Python SolverAUTO._ispn_preferred and C++ autosolver::auto_ispn_preferred
% apply the same rule.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

bool = false;
if ~isa(self.model, 'Network')
    return
end
sn = self.model.getStruct(false);
nt = sn.nodetype(:)';
if ~any(nt == NodeType.Place)
    return
end
if any(nt ~= NodeType.Place & nt ~= NodeType.Transition & nt ~= NodeType.Source & nt ~= NodeType.Sink)
    return
end
bool = any(isinf(sn.njobs));
end
