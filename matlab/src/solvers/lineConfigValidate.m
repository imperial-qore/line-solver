function lineConfigValidate(options, defaultOptions, solverName)
% LINECONFIGVALIDATE(OPTIONS, DEFAULTOPTIONS, SOLVERNAME)
%
% @brief Refuses an options.config key that the target codebase would silently ignore
% @param options Solver options struct; its config field is checked against options.lang
% @param defaultOptions Default options of the solver (supplies the defaults of rule 4), a handle returning them, or []
% @param solverName Solver name ('SolverMVA', 'MVA', 'Fluid', ...) or '' when unknown
%
% The key NAMES of options.config are checked against doc/line-config.schema.json
% (read through the generated lineConfigSchema) for the codebase that options.lang
% selects. The same contract holds in MATLAB, the JAR, Python and C++:
%   1. a key the schema does not know, by name or alias, is LINE:input:ConfigUnknown,
%      with a did-you-mean suggestion;
%   2. a key the target places anywhere ('config', 'option:<f>', a line-cli flag)
%      is accepted: MATLAB always spells it under options.config and the bridge
%      to that codebase moves it where the codebase reads it;
%   3. a key the target does not implement (placement '') is accepted only at
%      its default value (the solver's own or the schema's generic one), and is
%      otherwise LINE:unsupported:ConfigKey naming the codebases that implement it.
% Keys flagged internal in the schema (interlock, transform_depth, lsoda_retry,
% ...) are written by LINE itself on a struct copy and recomputed by whichever
% codebase solves, so rule 3 does not apply to them; their names still must be
% known. See _kb/05-solvers-overview.md.

if nargin < 2
    defaultOptions = [];
end
if nargin < 3
    solverName = '';
end
if ~isstruct(options) || ~isscalar(options) || ~isfield(options, 'config') || ...
        ~isstruct(options.config) || ~isscalar(options.config)
    return
end
keys = fieldnames(options.config);
if isempty(keys)
    return
end
target = 'matlab';
if isfield(options, 'lang') && ~isempty(options.lang)
    target = lower(char(options.lang));
end
if ~any(strcmp(target, {'matlab', 'java', 'python', 'cpp'}))
    return % LineBackend.forLang names an unknown lang when the solver dispatches
end
% DEFAULTOPTIONS may be a function handle, resolved only when a key needs its default: building a
% solver's defaults runs SolverOptions, whose default seed is a randi draw, and a validation must not
% advance the caller's seeded stream (it moved tut10's sampleSysAggr SCV from 0.819 to 0.918).
defaultConfig = [];
defaultsResolved = ~isa(defaultOptions, 'function_handle');
if defaultsResolved && isstruct(defaultOptions) && isfield(defaultOptions, 'config') && isstruct(defaultOptions.config)
    defaultConfig = defaultOptions.config;
end
T = lineConfigSchema();
for i = 1:numel(keys)
    key = keys{i};
    if ~isKey(T, key)
        % a top-level option spelled under config is misplaced, not unknown (manual 4.3.5)
        if any(strcmp(key, {'cache','confint','cutoff','force','init_sol','iter_max','iter_tol','keep','lang', ...
                'method','samples','seed','timeout','timespan','tol','tranfilter','verbose'}))
            line_error('LINE:input:ConfigMisplaced', mfilename, ...
                'options.config.%s is not a config key: ''%s'' is a top-level option; set options.%s instead.', key, key, key);
        end
        line_error('LINE:input:ConfigUnknown', mfilename, ...
            'options.config.%s is not a LINE configuration key.%s', key, didYouMean(key, T));
    end
    e = T(key);
    if isfield(e, 'type') && ~lineConfigTypeOk(options.config.(key), e.type)
        line_error('LINE:input:ConfigInvalid', mfilename, ...
            'options.config.%s expects a %s.', key, e.type);
    end
    if lineConfigPlaced(e.(target)) && ~isempty(e.values) && ~lineConfigValueOk(options.config.(key), e.values)
        line_error('LINE:input:ConfigInvalid', mfilename, ...
            'options.config.%s expects one of ''%s'', got ''%s''.', key, strjoin(e.values, ''', '''), ...
            char(options.config.(key)));
    end
    if e.internal || lineConfigPlaced(e.(target))
        continue
    end
    value = options.config.(key);
    if ~defaultsResolved && ~isempty(value) && ~isequal(value, e.default)
        rngState = rng;
        resolved = defaultOptions();
        rng(rngState);
        defaultsResolved = true;
        if isstruct(resolved) && isfield(resolved, 'config') && isstruct(resolved.config)
            defaultConfig = resolved.config;
        end
    end
    % The schema's GENERIC default is accepted as well as the solver's own: Solver.defaultOptions
    % carries it for every solver, so NC(model, Solver.defaultOptions) never chose highvar='default'.
    % The JAR's ConfigValidator compares against the generic default for the same reason.
    if isempty(value) || isequal(value, lineConfigDefault(key, solverName, defaultConfig)) || ...
            isequal(value, e.default)
        continue
    end
    impl = {};
    langs = {'matlab', 'java', 'python', 'cpp'};
    for j = 1:numel(langs)
        if lineConfigPlaced(e.(langs{j}))
            impl{end+1} = langs{j}; %#ok<AGROW>
        end
    end
    if isempty(impl)
        hint = 'No codebase implements it.';
    else
        hint = sprintf('it is implemented in: %s. Use %s.', strjoin(impl, ', '), ...
            strjoin(strcat('lang=''', impl, ''''), ' or '));
    end
    line_error('LINE:unsupported:ConfigKey', mfilename, ...
        'options.config.%s is not implemented in %s; %s', key, displayName(target), hint);
end
end

function s = displayName(lang)
switch lang
    case 'matlab', s = 'MATLAB';
    case 'java',   s = 'Java';
    case 'python', s = 'Python';
    case 'cpp',    s = 'C++';
end
end

function s = didYouMean(key, T)
% Case-insensitive exact match first, else the closest name within edit distance 2.
names = T.keys();
s = '';
hit = names(strcmpi(names, key));
if ~isempty(hit)
    s = sprintf(' Did you mean ''%s''?', hit{1});
    return
end
best = 3;
for i = 1:numel(names)
    d = levenshtein(lower(key), lower(names{i}));
    if d < best
        best = d;
        s = sprintf(' Did you mean ''%s''?', names{i});
    end
end
end

function d = levenshtein(a, b)
m = numel(a); n = numel(b);
prev = 0:n;
for i = 1:m
    cur = [i, zeros(1, n)];
    for j = 1:n
        cur(j+1) = min([prev(j+1) + 1, cur(j) + 1, prev(j) + (a(i) ~= b(j))]);
    end
    prev = cur;
end
d = prev(n+1);
end

function ok = lineConfigTypeOk(value, jtype)
% OK = LINECONFIGTYPEOK(VALUE, JTYPE) whether VALUE has the JSON-schema type JTYPE ('' or [] unchecked)
ok = true;
if isempty(jtype) || isempty(value)
    return
end
switch jtype
    case 'string'
        ok = ischar(value) || isstring(value);
    case 'boolean'
        ok = islogical(value) || (isnumeric(value) && all(value(:) == 0 | value(:) == 1));
    case 'integer'
        ok = (isnumeric(value) || islogical(value)) && all(isinf(value(:)) | value(:) == round(value(:)));
    case 'number'
        ok = isnumeric(value);
end
end

function ok = lineConfigValueOk(value, values)
% OK = LINECONFIGVALUEOK(VALUE, VALUES) whether a string VALUE is one of VALUES (case-insensitive; non-strings pass)
ok = true;
if isempty(value) || ~(ischar(value) || (isstring(value) && isscalar(value)))
    return
end
ok = any(strcmpi(char(value), values));
end
