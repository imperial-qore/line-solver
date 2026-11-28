function lal_check_network(network, where)
% LAL_CHECK_NETWORK(NETWORK, WHERE) refuse a Network holding a non-Markovian specification
%
% MATLAB port of line_solver.lal.markov.check_network. Walks every node
% and job class (lal_object_laws), so that service, arrival, setup,
% delay-off, patience, retrial, switchover, breakdown, heterogeneous-server
% and Petri-net mode laws are all covered without naming each property,
% and classifies each law with lal_markov_check. A Cache draws its item
% popularity, and a Fork its tasks per link, from discrete laws that are not
% holding times, so those are skipped there (a Replayer is still refused).
% Batch arrivals (a discrete batch-size law) and fluid Petri-net places are
% refused as well. Errors are LINE:unsupported:NonMarkovian.
if nargin < 2 || isempty(where)
    where = network.getName();
end
nodes = network.getNodes();
for n = 1:numel(nodes)
    node = nodes{n};
    name = node.getName();
    countLaws = isa(node, 'Cache') || isa(node, 'Fork');
    if isa(node, 'Place') && ~isempty(node.fluid) && logical(node.fluid)
        error('LINE:unsupported:NonMarkovian', ...
            'LAL admits only Markovian specifications; place %s of %s is a fluid place.', name, where);
    end
    if isa(node, 'Source') && ~isempty(node.arrivalBatch) && ...
            any(cellfun(@(b) ~isempty(b), node.arrivalBatch))
        error('LINE:unsupported:NonMarkovian', ['LAL admits only Markovian specifications; source %s of %s ' ...
            'declares batch arrivals with a discrete batch-size law (use a BMAP for Markovian batches).'], name, where);
    end
    laws = lal_object_laws(node, [where '.' name]);
    for k = 1:size(laws, 1)
        dist = laws{k, 2};
        if countLaws && isa(dist, 'DiscreteDistribution') && ~isa(dist, 'Replayer') && ...
                ~isa(dist, 'Disabled') && ~isa(dist, 'Det')
            continue
        end
        lal_markov_check(dist, laws{k, 1});
    end
end
classes = network.getClasses();
for r = 1:numel(classes)
    laws = lal_object_laws(classes{r}, [where '.' classes{r}.getName()]);
    for k = 1:size(laws, 1)
        lal_markov_check(laws{k, 2}, laws{k, 1});
    end
end
end
