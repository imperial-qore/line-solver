function model = lal_build_network(spec, parameters)
% MODEL = LAL_BUILD_NETWORK(SPEC, PARAMETERS) build a LINE Network from a parsed spec
%
% MATLAB port of line_solver.lal.network.build_network. SPEC comes from
% lal_parse_network (a text is also accepted and parsed first). PARAMETERS
% is an optional struct overriding 'param NAME VALUE' declarations; naming a
% parameter the file does not declare is an error. Declarations:
%   param NAME VALUE
%   node NAME source|sink|delay|router|transition
%   node NAME queue SCHED [SERVERS] | place [SCHED] | cache NITEMS CAP REPL
%   class NAME open | class NAME closed POPULATION REFNODE
%   arrival|service NODE CLASS LAW, LAW one of the Markovian forms of
%       lal_markovian_distribution (exp, erlang, erlang_mean_order, hyperexp,
%       ph, aph, coxian, map, mmpp2, mmap, bmap, mph, immediate now,
%       disabled; matrices as JSON), or replayer PATH | replayer_aph PATH |
%       prior_gaussian LO HI COUNT MEAN SD, of which replayer and
%       prior_gaussian are refused as non-Markovian once the network is built
%   route CLASS1 CLASS2 NODE1 NODE2 PROB   (PROB may be a parameter or 1-param)
%   link NODE1 NODE2 | dispatch NODE CLASS STRATEGY | region NODE CAP CLASSCAP
%   completes CLASS true|false
%   cache_read_zipf NODE CLASS S N | cache_read_discrete NODE CLASS W1 W2 ...
%   cache_hit|cache_miss NODE CLASS OUTCLASS | cache_retrieval NODE CLASS MISSCLASS QUEUE
%   mode NODE NAME immediate | mode NODE NAME LAW (a Markovian form, as above)
%   enable|inhibit|fire NODE MODE CLASS PLACE VALUE | weight NODE MODE W
%   state NODE V1 [V2 ...]
% SCHED, STRATEGY and REPL name members of SchedStrategy, RoutingStrategy and
% ReplacementStrategy. route and link cannot be mixed. Errors are
% LINE:input:Model prefixed with the offending line number. The built
% network must be Markovian (lal_check_network), otherwise
% LINE:unsupported:NonMarkovian names the offending law.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if ischar(spec) || isstring(spec)
    spec = lal_parse_network(spec);
end
if nargin < 2 || isempty(parameters), parameters = struct(); end
values = containers.Map('KeyType', 'char', 'ValueType', 'double');
given = fieldnames(parameters);
for k = 1:numel(given)
    values(given{k}) = double(parameters.(given{k}));
end
declared = {};
model = Network(spec.name);
nodes = containers.Map('KeyType', 'char', 'ValueType', 'any');
classes = containers.Map('KeyType', 'char', 'ValueType', 'any');
classOrder = {};
modes = containers.Map('KeyType', 'char', 'ValueType', 'any');
routes = {}; links = {}; dispatches = {}; regions = {};
for d = 1:numel(spec.declarations)
    line = spec.declarations(d).line;
    w = spec.declarations(d).words;
    try
        kind = w{1};
        nw = numel(w);
        if strcmp(kind, 'param') && nw == 3
            if any(strcmp(declared, w{2})), error('LINE:input:Model', 'duplicate parameter'); end
            declared{end+1} = w{2}; %#ok<AGROW>
            if ~isKey(values, w{2}), values(w{2}) = lal_number(w{3}); end
        elseif strcmp(kind, 'node') && nw >= 3
            name = w{2}; typ = w{3}; options = w(4:end);
            if isKey(nodes, name), error('LINE:input:Model', 'duplicate node %s', name); end
            no = numel(options);
            if strcmp(typ, 'source') && no == 0, obj = Source(model, name);
            elseif strcmp(typ, 'sink') && no == 0, obj = Sink(model, name);
            elseif strcmp(typ, 'delay') && no == 0, obj = Delay(model, name);
            elseif strcmp(typ, 'router') && no == 0, obj = Router(model, name);
            elseif strcmp(typ, 'place') && no <= 1
                if no == 1, obj = Place(model, name, lal_constant('SchedStrategy', options{1}));
                else, obj = Place(model, name); end
            elseif strcmp(typ, 'transition') && no == 0, obj = Transition(model, name);
            elseif strcmp(typ, 'cache') && no == 3
                obj = Cache(model, name, lal_number(options{1}, true), lal_number(options{2}, true), ...
                    lal_constant('ReplacementStrategy', options{3}));
            elseif strcmp(typ, 'queue') && (no == 1 || no == 2)
                obj = Queue(model, name, lal_constant('SchedStrategy', options{1}));
                if no == 2, obj.setNumberOfServers(lal_number(options{2}, true)); end
            else
                error('LINE:input:Model', 'invalid node declaration');
            end
            nodes(name) = obj;
        elseif strcmp(kind, 'class') && (nw == 3 || nw == 5)
            name = w{2}; typ = w{3};
            if isKey(classes, name), error('LINE:input:Model', 'duplicate class %s', name); end
            if strcmp(typ, 'open') && nw == 3, obj = OpenClass(model, name);
            elseif strcmp(typ, 'closed') && nw == 5
                obj = ClosedClass(model, name, lal_number(w{4}, true), getkey(nodes, w{5}));
            else
                error('LINE:input:Model', 'invalid class declaration');
            end
            classes(name) = obj; classOrder{end+1} = name; %#ok<AGROW>
        elseif any(strcmp(kind, {'arrival', 'service'})) && nw >= 5
            node = getkey(nodes, w{2}); cls = getkey(classes, w{3}); dist = w{4}; args = w(5:end);
            na = numel(args);
            D = lal_markovian_distribution(dist, args);
            if ~isempty(D)
                % one of the Markovian laws LAL admits
            elseif strcmp(dist, 'prior_gaussian') && na == 5
                rates = linspace(lal_number(args{1}), lal_number(args{2}), lal_number(args{3}, true));
                probs = exp(-0.5 * ((rates - lal_number(args{4})) / lal_number(args{5})).^2);
                probs = probs / sum(probs);
                alts = arrayfun(@(r) Exp(r), rates, 'UniformOutput', false);
                D = Prior(alts, probs);
            elseif strcmp(dist, 'replayer_aph') && na == 1, D = Replayer(lal_trace_path(args{1})).fitAPH();
            elseif strcmp(dist, 'replayer') && na == 1, D = Replayer(lal_trace_path(args{1}));
            else
                error('LINE:input:Model', 'unsupported distribution');
            end
            if strcmp(kind, 'arrival'), node.setArrival(cls, D); else, node.setService(cls, D); end
        elseif strcmp(kind, 'route') && nw == 6
            routes(end+1, :) = {w{2}, w{3}, w{4}, w{5}, numeric(w{6})}; %#ok<AGROW>
        elseif strcmp(kind, 'completes') && nw == 3
            if ~any(strcmp(w{3}, {'true', 'false'}))
                error('LINE:input:Model', 'completes requires true or false');
            end
            cls = getkey(classes, w{2});
            cls.completes = strcmp(w{3}, 'true');
        elseif strcmp(kind, 'cache_read_zipf') && nw == 5
            getkey(nodes, w{2}).setRead(getkey(classes, w{3}), Zipf(lal_number(w{4}), lal_number(w{5}, true)));
        elseif strcmp(kind, 'cache_read_discrete') && nw > 3
            weights = cellfun(@(x) lal_number(x), w(4:end));
            getkey(nodes, w{2}).setRead(getkey(classes, w{3}), DiscreteSampler(weights / sum(weights)));
        elseif any(strcmp(kind, {'cache_hit', 'cache_miss'})) && nw == 4
            if strcmp(kind, 'cache_hit')
                getkey(nodes, w{2}).setHitClass(getkey(classes, w{3}), getkey(classes, w{4}));
            else
                getkey(nodes, w{2}).setMissClass(getkey(classes, w{3}), getkey(classes, w{4}));
            end
        elseif strcmp(kind, 'cache_retrieval') && nw == 5
            getkey(nodes, w{2}).setRetrievalSystem(getkey(classes, w{3}), getkey(classes, w{4}), getkey(nodes, w{5}));
        elseif strcmp(kind, 'mode') && (nw == 4 || nw == 5)
            node = getkey(nodes, w{2}); timing = w{4};
            mode = node.addMode(w{3});
            modes([w{2} char(0) w{3}]) = mode;
            law = [];
            if ~strcmp(timing, 'immediate')
                law = lal_markovian_distribution(timing, w(5:end));
            end
            if strcmp(timing, 'immediate') && nw == 4
                node.setTimingStrategy(mode, lal_constant('TimingStrategy', 'IMMEDIATE'));
            elseif ~isempty(law)
                node.setDistribution(mode, law);
            else
                error('LINE:input:Model', 'invalid mode timing');
            end
        elseif any(strcmp(kind, {'enable', 'inhibit', 'fire'})) && nw == 6
            node = getkey(nodes, w{2}); mode = getkey(modes, [w{2} char(0) w{3}]);
            cls = getkey(classes, w{4}); place = getkey(nodes, w{5}); value = lal_number(w{6}, true);
            switch kind
                case 'enable', node.setEnablingConditions(mode, cls, place, value);
                case 'inhibit', node.setInhibitingConditions(mode, cls, place, value);
                case 'fire', node.setFiringOutcome(mode, cls, place, value);
            end
        elseif strcmp(kind, 'weight') && nw == 4
            getkey(nodes, w{2}).setFiringWeights(getkey(modes, [w{2} char(0) w{3}]), lal_number(w{4}));
        elseif strcmp(kind, 'state') && nw >= 3
            counts = cellfun(@(x) lal_number(x, true), w(3:end));
            getkey(nodes, w{2}).setState(counts);
        elseif strcmp(kind, 'link') && nw == 3
            links(end+1, :) = {w{2}, w{3}}; %#ok<AGROW>
        elseif strcmp(kind, 'dispatch') && nw == 4
            dispatches(end+1, :) = {w{2}, w{3}, w{4}}; %#ok<AGROW>
        elseif strcmp(kind, 'region') && nw == 4
            regions(end+1, :) = {w{2}, lal_number(w{3}, true), lal_number(w{4}, true)}; %#ok<AGROW>
        else
            error('LINE:input:Model', 'unknown or invalid declaration ''%s''', kind);
        end
    catch err
        error('LINE:input:Model', 'line %d: %s', line, err.message);
    end
end
unknown = setdiff(given, declared);
if ~isempty(unknown)
    error('LINE:input:Model', 'unknown parameters: %s', strjoin(sort(unknown), ', '));
end
if ~isempty(routes) && ~isempty(links)
    error('LINE:input:Model', 'route and link declarations cannot be mixed');
end
if ~isempty(routes)
    P = model.initRoutingMatrix();
    for r = 1:size(routes, 1)
        prob = routes{r, 5};
        if ~(prob >= 0 && prob <= 1)
            error('LINE:input:Model', 'routing probability must be in [0, 1]');
        end
        P.set(getkey(classes, routes{r, 1}), getkey(classes, routes{r, 2}), ...
            getkey(nodes, routes{r, 3}), getkey(nodes, routes{r, 4}), prob);
    end
    model.link(P);
end
for r = 1:size(links, 1)
    model.addLink(getkey(nodes, links{r, 1}), getkey(nodes, links{r, 2}));
end
for r = 1:size(dispatches, 1)
    getkey(nodes, dispatches{r, 1}).setRouting(getkey(classes, dispatches{r, 2}), ...
        lal_constant('RoutingStrategy', dispatches{r, 3}));
end
for r = 1:size(regions, 1)
    region = model.addRegion({getkey(nodes, regions{r, 1})});
    region.setGlobalMaxJobs(regions{r, 2});
    for c = 1:numel(classOrder)
        cls = classes(classOrder{c});
        region.setClassMaxJobs(cls, regions{r, 3});
        region.setDropRule(cls, true);
    end
end
% LAL admits Markovian specifications only (LINE:unsupported:NonMarkovian)
lal_check_network(model);

    function v = numeric(token)
        if isKey(values, token)
            v = values(token);
        elseif numel(token) > 2 && strcmp(token(1:2), '1-') && isKey(values, token(3:end))
            v = 1 - values(token(3:end));
        else
            v = lal_number(token);
        end
    end
end

function v = getkey(map, key)
if ~isKey(map, key)
    error('LINE:input:Model', '''%s''', key);
end
v = map(key);
end
