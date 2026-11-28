function t = lal_transition(source, action, role, value, target, priority, label)
% T = LAL_TRANSITION(SOURCE, ACTION, ROLE, VALUE, TARGET, PRIORITY, LABEL)
%
% One LAL transition record with the field order of lal_empty_transitions.
% PRIORITY defaults to 0 and LABEL to [] (the default 'Agent.action').
if nargin < 6 || isempty(priority), priority = 0; end
if nargin < 7, label = []; end
t = struct('source', source, 'action', action, 'role', role, 'value', {value}, ...
    'target', target, 'priority', double(priority), 'label', {label});
end
