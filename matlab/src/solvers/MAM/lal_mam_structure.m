function [level, reason] = lal_mam_structure(snapshot, maxPhases, maxStates, levelName)
% [LEVEL, REASON] = LAL_MAM_STRUCTURE(SNAPSHOT, MAXPHASES, MAXSTATES, LEVELNAME)
%
% MATLAB port of solver_mam.lal_qbd.structure. LEVEL is the 1-based index of
% the level agent in SNAPSHOT.agents, or [] with REASON when the finite QBD
% structure does not apply. LEVELNAME = [] selects the unique agent whose
% states are n_0..n_K. Limits may be Inf (no limit).
if nargin < 4, levelName = []; end
level = [];
agents = snapshot.agents;
cand = [];
for a = 1:numel(agents)
    st = agents(a).states;
    if numel(st) < 2, continue; end
    if ~isempty(levelName)
        ok = strcmp(agents(a).name, levelName);
    else
        ok = isequal(reshape(st, 1, []), arrayfun(@(i) sprintf('n_%d', i), 0:numel(st)-1, 'UniformOutput', false));
    end
    if ok, cand(end+1) = a; end %#ok<AGROW>
end
if numel(cand) ~= 1
    reason = ['Finite QBD requires one level agent with states n_0,...,n_K (K >= 1); ', ...
        'set lal_level_agent when several agents qualify.'];
    return
end
if ~lal_mam_poslimit(maxPhases) || ~lal_mam_poslimit(maxStates)
    reason = 'lal_max_phases and lal_max_states must be positive integers.';
    return
end
others = setdiff(1:numel(agents), cand);
phases = prod(arrayfun(@(a) numel(agents(a).states), others));
states = phases * numel(agents(cand).states);
if phases > maxPhases || states > maxStates
    reason = sprintf('Finite QBD needs %s phases and %s states; limits are %s and %s.', ...
        lal_mam_int2str(phases), lal_mam_int2str(states), lal_mam_int2str(maxPhases), lal_mam_int2str(maxStates));
    return
end
level = cand;
reason = '';
end

function tf = lal_mam_poslimit(x)
tf = isnumeric(x) && isscalar(x) && ~islogical(x) && x > 0 && (isinf(x) || x == round(x));
end
