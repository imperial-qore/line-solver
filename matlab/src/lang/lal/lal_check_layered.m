function lal_check_layered(lqn)
% LAL_CHECK_LAYERED(LQN) refuse a LayeredNetwork with a non-Markovian demand, think time or arrival
%
% MATLAB port of line_solver.lal.markov.check_layered: every host, task,
% entry and activity of LQN is walked (lal_object_laws) and each law it
% holds is classified with lal_markov_check (LINE:unsupported:NonMarkovian).
% An ItemEntry's discrete popularity law is exempt, as a Cache's is in
% lal_check_network; a Replayer is still refused.
label = lqn.getName();
groups = {lqn.hosts, lqn.tasks, lqn.entries, lqn.activities};
for g = 1:numel(groups)
    items = groups{g};
    if ~iscell(items)
        items = num2cell(items);
    end
    for k = 1:numel(items)
        element = items{k};
        if isempty(element) || isa(element, 'Distribution')
            continue
        end
        laws = lal_object_laws(element, [label '.' element.name]);
        % an ItemEntry draws the item a cache access reads from a discrete
        % popularity law, as a network Cache does (lal_check_network): it is
        % not a holding time; a trace is still refused
        itemEntry = isa(element, 'ItemEntry');
        for j = 1:size(laws, 1)
            dist = laws{j, 2};
            if itemEntry && strcmp(laws{j, 1}, [label '.' element.name '.popularity']) && ...
                    isa(dist, 'DiscreteDistribution') && ~isa(dist, 'Replayer')
                continue
            end
            lal_markov_check(dist, laws{j, 1});
        end
    end
end
end
