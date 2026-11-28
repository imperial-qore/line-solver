function t = lal_empty_transitions()
% T = LAL_EMPTY_TRANSITIONS() empty LAL transition struct array
%
% Fields: source, action, role ('active', 'passive' or 'immediate'), value
% (rate or weight: a number, or a function handle of the joint-state view
% LALStateView), target, priority (immediate actions, and timed actions of
% one agent: higher fires first) and label ([] for the default
% 'Agent.action', a char alias, or a cellstr crediting one firing to
% several labels). Build entries with lal_transition so that the field order
% always matches.
t = struct('source', {}, 'action', {}, 'role', {}, 'value', {}, 'target', {}, ...
    'priority', {}, 'label', {});
end
