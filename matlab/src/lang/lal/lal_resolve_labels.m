function [label, family] = lal_resolve_labels(composition, args, mode)
% [LABEL, FAMILY] = LAL_RESOLVE_LABELS(COMPOSITION, ARGS, MODE) name of a LAL action
%
% MATLAB port of line_solver.lal.tables.resolve_labels. ARGS is a cell
% naming one action in one of four ways:
%   {'Label'}              a label exactly as in getActTable (a trailing
%                          '[*]' sums an index family, e.g. 'Queue1.DEP[*]');
%   {agent.action('x')}    an action of a hand-declared agent (LALActionRef);
%   {comp.action(...)}     a node action of an embedded model (LALNodeRef),
%                          whose open class sums the family over classes;
%   {node, event[, cls]}   resolved through COMPOSITION.action, with MODE a
%                          Petri-net mode name ([] for none).
% LABEL is the label (or the prefix of the family) and FAMILY is true when
% the rows LABEL[...] are summed.
if nargin < 3, mode = []; end
if numel(args) == 1 && (ischar(args{1}) || (isstring(args{1}) && isscalar(args{1})))
    label = char(args{1});
    family = numel(label) >= 3 && strcmp(label(end-2:end), '[*]');
    if family
        label = label(1:end-3);
    end
    return
end
if numel(args) == 1 && isa(args{1}, 'LALActionRef')
    % the labels of the agent's transitions named by the reference, as
    % Python resolve_labels collects them (t.label or 'agent.action'); a
    % typed-variable agent declares commands, not transitions
    ref = args{1};
    labels = {};
    t = ref.agent.getTransitions();
    for k = 1:numel(t)
        if strcmp(t(k).action, ref.name)
            labels{end+1} = label_of(t(k).label, ref.agent.name, ref.name); %#ok<AGROW>
        end
    end
    labels = unique(labels);
    if numel(labels) ~= 1
        error('LINE:input:Argument', '%s.%s has no single event label.', ref.agent.name, ref.name);
    end
    label = labels{1};
    family = false;
    return
end
if numel(args) == 1 && isa(args{1}, 'LALNodeRef')
    key = args{1}.key;
elseif numel(args) == 2 || numel(args) == 3
    if isempty(mode)
        ref = composition.action(args{:});
    else
        ref = composition.action(args{:}, 'mode', mode);
    end
    key = ref.key;
else
    error('LINE:input:Argument', 'name an action by label, agent action, node action, or (node, EventType[, class]).');
end
label = key.label();
family = isempty(key.index);
end

function l = label_of(label, agentName, action)
% Python's t.label or f'{agent}.{action}'; a multi-label transition carries a
% tuple, which names no table row, so its rendering is kept as the label.
if iscell(label)
    l = ['(' strjoin(cellfun(@(x) ['''' x ''''], label, 'UniformOutput', false), ', ')];
    if isscalar(label)
        l = [l ','];
    end
    l = [l ')'];
elseif ~isempty(label)
    l = label;
else
    l = [agentName '.' action];
end
end
