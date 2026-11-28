function model = lal_parse(source)
% MODEL = LAL_PARSE(SOURCE) parse LAL text into a model record
%
% MATLAB port of line_solver.lal.core.Parser/parse. Grammar (see the Python
% README): 'param N = v;',
% 'agent A { state s0, s1; initial s0; s0: (a, rate=r) -> s1; ... }', with
% transitions '(a, rate = r)', '(a, passive[, weight = w])' and
% '(a, immediate[, weight = w][, priority = p])', and an initial state or an
% initial distribution 'initial [p0, p1, ...];' over the declared states,
% and 'system { synchronize A.a -> B.b, C.c; synchronize_min A.a, B.b -> C.c; }'.
% The 'queue { ... }' and 'mmap phases { ... }' blocks were removed on
% 2026-11-15: LAL agents are declared action by action, or obtained by
% embedding LINE models (Composition.add).
% Errors are LINE:input:Model with the Python ValueError message.
if isstring(source), source = char(source); end
pat = '\s+|#[^\n]*|->|-?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|[A-Za-z_][A-Za-z_0-9]*|[{}\[\]():;,=.<>]';
[mt, st, en] = regexp(source, pat, 'match', 'start', 'end');
toks = {}; lines = [];
pos = 1;
for k = 1:numel(mt)
    if st(k) ~= pos, break; end
    s = mt{k};
    if ~all(isspace(s)) && s(1) ~= '#'
        toks{end+1} = s; lines(end+1) = sum(source(1:pos-1) == newline) + 1; %#ok<AGROW>
    end
    pos = en(k) + 1;
end
if pos <= numel(source)
    error('LINE:input:Model', 'Unexpected character at line %d: ''%s''', sum(source(1:pos-1) == newline) + 1, source(pos));
end
P.i = 1; params = struct('name', {}, 'value', {});

    function t = peek()
        if P.i <= numel(toks), t = toks{P.i}; else, t = ''; end
    end
    function tf = atEnd()
        tf = P.i > numel(toks);
    end
    function t = take(expected)
        if nargin < 1, expected = ''; end
        if atEnd()
            if isempty(expected), e = 'token'; else, e = expected; end
            error('LINE:input:Model', 'Unexpected end of input; expected %s', e);
        end
        t = toks{P.i};
        if ~isempty(expected) && ~strcmp(t, expected)
            error('LINE:input:Model', 'Line %d: expected ''%s'', got ''%s''', lines(P.i), expected, t);
        end
        P.i = P.i + 1;
    end
    function v = name()
        v = take();
        if isempty(regexp(v, '^[A-Za-z_][A-Za-z_0-9]*$', 'once'))
            error('LINE:input:Model', 'Expected identifier, got ''%s''', v);
        end
    end
    function [found, v] = param(t)
        idx = find(strcmp({params.name}, t), 1);
        found = ~isempty(idx); v = NaN;
        if found, v = params(idx).value; end
    end
    function n = number()
        v = take();
        [ok, n] = lal_pyfloat(v);
        if ~ok
            [found, n] = param(v);
            if ~found, error('LINE:input:Model', 'Unknown parameter ''%s''', v); end
        end
        if ~isfinite(n) || n <= 0
            error('LINE:input:Model', 'Rates and weights must be finite and positive');
        end
    end
    function ep = endpoint()
        % Only the output is assigned: a nested function shares every other
        % variable with lal_parse, which keeps its own 'a' for the active end.
        ep = name(); take('.'); ep = [ep '.' name()];
    end

agents = struct('name', {}, 'states', {}, 'initial', {}, 'transitions', {}, 'initial_distribution', {}, ...
    'unbounded_queue', {}, 'unbounded_initial', {}, 'queue_info', {}, 'embedded', {}, 'discrete', {}, 'vars', {});
syncs = struct('active', {}, 'passives', {}, 'nodes', {});
minSyncs = struct('active', {}, 'passives', {});
while ~atEnd()
    kind = take();
    switch kind
        case 'param'
            nm = name(); take('='); value = number(); take(';');
            if param(nm), error('LINE:input:Model', 'Duplicate parameter %s', nm); end
            params(end+1) = struct('name', nm, 'value', value); %#ok<AGROW>
        case 'agent'
            nm = name(); take('{');
            take('state');
            states = {name()};
            while strcmp(peek(), ','), take(','); states{end+1} = name(); end %#ok<AGROW>
            take(';'); take('initial');
            distribution = [];
            if strcmp(peek(), '[')
                % initial [p_0, ..., p_n]: a distribution over the declared states, in order
                take('[');
                while true
                    t = take(); [ok, v] = lal_pyfloat(t);
                    if ~ok, error('LINE:input:Model', 'could not convert string to float: ''%s''', t); end
                    distribution(end+1) = v; %#ok<AGROW>
                    if ~strcmp(peek(), ','), break; end
                    take(',');
                end
                take(']');
                if numel(distribution) ~= numel(states)
                    error('LINE:input:Model', 'initial distribution of %s needs one probability per state', nm);
                end
                first = find(distribution > 0, 1);
                if isempty(first), first = 1; end
                initial = states{first};
            else
                initial = name();
            end
            take(';');
            trans = lal_empty_transitions();
            while ~strcmp(peek(), '}')
                src = name(); take(':'); take('('); action = name(); take(',');
                role = take();
                priority = 0;
                if strcmp(role, 'rate')
                    take('='); value = number(); role = 'active';
                elseif strcmp(role, 'passive')
                    value = 1.0;
                    if strcmp(peek(), ','), take(','); take('weight'); take('='); value = number(); end
                elseif strcmp(role, 'immediate')
                    % s: (a, immediate[, weight = w][, priority = p]) -> t;
                    value = 1.0;
                    while strcmp(peek(), ',')
                        take(',');
                        attr = take();
                        take('=');
                        if strcmp(attr, 'weight')
                            value = number();
                        elseif strcmp(attr, 'priority')
                            raw = take();
                            if isempty(regexp(raw, '^-?\d+$', 'once'))
                                error('LINE:input:Model', 'priority must be an integer');
                            end
                            priority = str2double(raw);
                        else
                            error('LINE:input:Model', 'Unknown immediate attribute ''%s''', attr);
                        end
                    end
                else
                    error('LINE:input:Model', 'Unknown action role ''%s''', role);
                end
                take(')'); take('->'); tgt = name(); take(';');
                trans(end+1) = lal_transition(src, action, role, value, tgt, priority, []); %#ok<AGROW>
            end
            take('}');
            if any(strcmp({agents.name}, nm)), error('LINE:input:Model', 'Duplicate agent %s', nm); end
            if numel(unique(states)) ~= numel(states) || ~any(strcmp(states, initial))
                error('LINE:input:Model', 'Invalid states or initial state in %s', nm);
            end
            if any(~ismember({trans.source}, states)) || any(~ismember({trans.target}, states))
                error('LINE:input:Model', 'Unknown state in %s', nm);
            end
            agents(end+1) = lal_agent_record(nm, states, initial, trans, distribution); %#ok<AGROW>
        case 'system'
            take('{');
            while ~strcmp(peek(), '}')
                k2 = take();
                if strcmp(k2, 'synchronize_min')
                    act = {endpoint()};
                    while strcmp(peek(), ','), take(','); act{end+1} = endpoint(); end %#ok<AGROW>
                    partners = {};
                    if strcmp(peek(), '->')
                        take('->'); partners = {endpoint()};
                        while strcmp(peek(), ','), take(','); partners{end+1} = endpoint(); end %#ok<AGROW>
                    end
                    take(';');
                    minSyncs(end+1) = struct('active', {act}, 'passives', {partners}); %#ok<AGROW>
                    continue
                end
                if ~strcmp(k2, 'synchronize')
                    error('LINE:input:Model', 'Unknown synchronization ''%s''', k2);
                end
                a = endpoint(); take('->');
                partners = {endpoint()};
                while strcmp(peek(), ','), take(','); partners{end+1} = endpoint(); end %#ok<AGROW>
                take(';');
                syncs(end+1) = struct('active', a, 'passives', {partners}, 'nodes', {{}}); %#ok<AGROW>
            end
            take('}');
        otherwise
            error('LINE:input:Model', 'Unknown declaration ''%s''', kind);
    end
end
model = struct('agents', {agents}, 'syncs', {syncs}, 'min_syncs', {minSyncs});
lal_validate_model(model, true);
end

