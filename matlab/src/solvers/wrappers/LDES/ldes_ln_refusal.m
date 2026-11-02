function [why, whyId] = ldes_ln_refusal(model)
% [WHY, WHYID] = LDES_LN_REFUSAL(MODEL)
%
% Why the LDES layered engine cannot simulate this LayeredNetwork, or ''.
%
% The layered engine (JAR Solver_ssj_ln) serves a processor or task at its
% nominal rate: it has no load-, class- or joint-dependent rate. Simulated
% anyway, the model answered as if none were declared, and the JLINE mirror the
% engine runs on does not even carry them, so they are refused by name here, as
% the JAR analyzer and the Python client refuse them. Routed call groups are
% dispatched by the engine and carried by the mirror.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

why = '';
whyId = '';
els = [model.hosts(:); model.tasks(:)];
for i = 1:numel(els)
    el = els{i};
    if isprop(el, 'lldScaling') && ~isempty(el.lldScaling)
        why = sprintf(['SolverLDES does not simulate the load-dependent rate of ''%s'' ' ...
            '(setLoadDependence): the layered engine serves it at its nominal rate. Use SolverLN.'], el.name);
        whyId = 'LINE:unsupported:LoadDependence';
        return
    end
    if (isprop(el, 'lcdScaling') && ~isempty(el.lcdScaling)) || (isprop(el, 'ljdScaling') && ~isempty(el.ljdScaling))
        why = sprintf(['SolverLDES does not simulate the class- or joint-dependent rate of ''%s'' ' ...
            '(setClassDependence/setJointDependence): the layered engine serves it at its nominal rate. ' ...
            'Use SolverLN.'], el.name);
        whyId = 'LINE:unsupported:ClassDependence';
        return
    end
end
end
