function lal_check_environment(env)
% LAL_CHECK_ENVIRONMENT(ENV) refuse an Environment with a non-Markovian holding law or stage model
%
% MATLAB port of line_solver.lal.markov.check_environment: every stage
% transition law of ENV and every stage model (lal_check_network) must be
% Markovian (LINE:unsupported:NonMarkovian).
label = env.name;
if isempty(label), label = 'Environment'; end
E = size(env.env, 1);
for e = 1:E
    for h = 1:size(env.env, 2)
        d = env.env{e, h};
        if ~isempty(d) && isa(d, 'Distribution')
            lal_markov_check(d, sprintf('%s.env[%d][%d]', label, e, h));
        end
    end
end
ensemble = env.getEnsemble();
for e = 1:numel(ensemble)
    lal_check_network(ensemble{e});
end
end
