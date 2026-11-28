function [ok, reason] = lal_ag_supports(snapshot, method, options)
% [OK, REASON] = LAL_AG_SUPPORTS(SNAPSHOT, METHOD, OPTIONS)
%
% Support gate of SolverAG for a finite LAL composition (port of the
% Composition branch of SolverAG.supportsModelMethod). Every method needs
% finite agents; a composition with immediate, functional, embedded or
% multi-label actions (lal_model_features) takes only 'default' and 'ctmc',
% the exact CTMC path; inap/inaprc/rcat need the RCAT structural conditions, rcat
% also the certificate's prerequisites; grouped needs a valid partition in
% OPTIONS.groups / OPTIONS.group_max_states.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
methods = SolverAG.listLALMethods();
if ~any(strcmp(methods, method))
    ok = false;
    reason = sprintf('Finite LAL compositions support %s; other RCAT methods are not implemented.', ...
        strjoin(methods, ', '));
    return
end
try
    % A support query answers lal_validate_model's refusal (e.g. an
    % unbounded queue) instead of raising it.
    lal_validate_model(snapshot, false);
catch err
    ok = false;
    reason = lal_ag_message(err);
    return
end
features = lal_model_features(snapshot);
if ~isempty(features) && ~any(strcmp(method, {'default', 'ctmc'}))
    % the RCAT, mean-field and grouped paths read the timed finite kernel;
    % the exact CTMC path interprets every extension
    ok = false;
    reason = sprintf(['SolverAG method %s supports timed hand-declared agents only; the composition ' ...
        'uses %s actions (use ctmc).'], method, strjoin(features, ', '));
    return
end
ok = true;
reason = '';
if ~isempty(features) && strcmp(method, 'default')
    return
end
switch method
    case {'inap', 'inaprc', 'rcat'}
        [ok, reason] = lal_rcat_structural_support(snapshot, method);
        if ok && strcmp(method, 'rcat')
            [ok, reason] = lal_rcat_certificate_support(snapshot);
        end
    case 'grouped'
        try
            lal_grouped_partition(snapshot, options.groups, options.group_max_states);
        catch err
            if ~strcmp(err.identifier, 'LINE:input:Argument')
                rethrow(err);
            end
            ok = false;
            reason = lal_ag_message(err);
        end
end
end
