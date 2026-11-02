function [d, known, defaultConfig] = lineConfigDefault(key, solverName, defaultConfig)
% [D, KNOWN, DEFAULTCONFIG] = LINECONFIGDEFAULT(KEY, SOLVERNAME, DEFAULTCONFIG)
%
% @brief Default value of an options.config key, as lineConfigValidate and the bridges compare it
% @param key Config key name or alias
% @param solverName Solver name ('SolverMVA', 'MVA', 'Fluid', ...) or '' when unknown
% @param defaultConfig The solver's default options.config struct, or [] to use SolverOptions(solverName)
% @return d The solver's own default when it sets the key, else the schema's per-solver default, else the schema default
% @return known False when the schema does not know KEY (D is then [])
% @return defaultConfig The default config struct used, to pass back in on the next call and skip rebuilding it
d = [];
if nargin < 3
    defaultConfig = [];
end
T = lineConfigSchema();
known = isKey(T, key);
if ~known
    return
end
e = T(key);
short = lineConfigSolverName(solverName);
if ~isstruct(defaultConfig)
    defaultConfig = [];
    if ~isempty(short)
        % SolverOptions draws its default seed with randi; restore the caller's stream afterwards
        rngState = rng;
        dopt = SolverOptions(short);
        rng(rngState);
        defaultConfig = dopt.config;
    end
end
if isstruct(defaultConfig) && isfield(defaultConfig, key)
    d = defaultConfig.(key);
elseif isstruct(defaultConfig) && isfield(defaultConfig, e.name)
    d = defaultConfig.(e.name);
elseif ~isempty(short) && isfield(e.solverDefaults, short)
    d = e.solverDefaults.(short);
else
    d = e.default;
end
end

function short = lineConfigSolverName(solverName)
% Schema spelling of a solver name: 'SolverFluid' -> 'FLD', 'SolverMVA' -> 'MVA'.
short = char(solverName);
if strncmpi(short, 'Solver', 6)
    short = short(7:end);
end
switch upper(short)
    case {'FLUID', 'FLD'}, short = 'FLD';
    case '', short = '';
    otherwise, short = upper(short);
end
end
