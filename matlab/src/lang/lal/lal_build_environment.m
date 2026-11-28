function env = lal_build_environment(text, base)
% ENV = LAL_BUILD_ENVIRONMENT(TEXT, BASE) build a random Environment over a LAL network
%
% MATLAB port of line_solver.lal.environment.build_environment. BASE is the
% text of a 'network' declaration (see lal_build_network); TEXT starts with
% 'environment NAME' followed by
%   stage NAME CATEGORY NODE CLASS RATE   (a fresh copy of BASE with the
%                                          service of CLASS at NODE set to Exp(RATE))
%   switch FROM TO RATE                   (exponential stage transition)
% Errors are LINE:input:Model prefixed with the offending line number.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
rows = lal_decl_rows(text);
if isempty(rows) || numel(rows(1).words) ~= 2 || ~strcmp(rows(1).words{1}, 'environment')
    error('LINE:input:Model', 'expected environment NAME');
end
nstages = sum(arrayfun(@(x) strcmp(x.words{1}, 'stage'), rows(2:end)));
env = Environment(rows(1).words{2}, nstages);
stages = {};
for r = 2:numel(rows)
    w = rows(r).words; nw = numel(w);
    try
        if strcmp(w{1}, 'stage') && nw == 6
            if any(strcmp(stages, w{2})), error('LINE:input:Model', 'duplicate stage'); end
            model = lal_build_network(lal_parse_network(base));
            station = model.getNodeByName(w{4});
            if ~isa(station, 'Node')
                error('LINE:input:Model', 'unknown node ''%s''', w{4});
            end
            match = find(cellfun(@(c) strcmp(c.name, w{5}), model.classes), 1);
            if isempty(match), error('LINE:input:Model', 'unknown class ''%s''', w{5}); end
            station.setService(model.classes{match}, Exp(lal_number(w{6})));
            stages{end+1} = w{2}; %#ok<AGROW>
            env.addStage(w{2}, w{3}, model);
        elseif strcmp(w{1}, 'switch') && nw == 4
            if ~any(strcmp(stages, w{2})), error('LINE:input:Model', '''%s''', w{2}); end
            if ~any(strcmp(stages, w{3})), error('LINE:input:Model', '''%s''', w{3}); end
            env.addTransition(w{2}, w{3}, Exp(lal_number(w{4})));
        else
            error('LINE:input:Model', 'invalid declaration');
        end
    catch err
        error('LINE:input:Model', 'line %d: %s', rows(r).line, err.message);
    end
end
% LAL admits Markovian specifications only (LINE:unsupported:NonMarkovian)
lal_check_environment(env);
end
