function [SensTable, sens] = getSensitivityTable(self, varargin)
% GETSENSITIVITYTABLE Layer-wise performance sensitivities of a layered network.
%
% [SENSTABLE, SENS] = GETSENSITIVITYTABLE(SELF) solves the layered model and
% then delegates to each layer solver, returning the concatenation of the layer
% tables with a leading Layer column. Every row is therefore a (Layer, Station,
% JobClass) triple carrying the derivative of that row's mean measures with
% respect to that station-class service RATE in that layer:
%   dTput_dRate, dRespT_dRate, dQLen_dRate, dUtil_dRate.
%
% [...] = GETSENSITIVITYTABLE(SELF, 'method', M, 'step', H, 'scheme', S) passes
% the options through to the layer solvers unchanged, with the same meaning as
% in NetworkSolver/getSensitivityTable: each layer independently takes the
% analytic branch where its own solver supports it and the model is in scope,
% and finite differences otherwise. SENS is a cell array of the layer second
% outputs, indexed by layer.
%
% IMPORTANT, on what these derivatives mean. Each entry is a derivative WITHIN
% ITS LAYER, taken with the layer parameters that the fixed point produced held
% fixed. It is a partial derivative of the layer submodel, not the total
% derivative of the layered model: perturbing a host demand in one layer moves
% the think times, populations and service rates of the other layers through
% the fixed-point map, and that indirect term is not included here. The layer
% table is the right object for attributing a bottleneck inside a layer, and
% the wrong one for predicting the effect of a parameter change on the solved
% layered model. For the latter, finite-difference the LayeredNetwork itself.

if (GlobalConstants.DummyMode)
    SensTable = [];
    sens = {};
    return
end

% see _kb/06-solver-catalog.md (LN section) for rationale. The JAR and python
% engines own the layer ensemble in their modes and answer for it; cpp refuses.
[served, SensTable, sens] = LineBackend.serve(self, 'lnGetSensitivityTable', varargin{:});
if served
    return
end

if strcmp(self.lnmethod, 'nlp')
    line_error('LINE:unsupported:Analysis', mfilename, ['method=''nlp'' states the model as ' ...
        'one program and builds no layers, so there are no per-layer sensitivities to ' ...
        'report. Use a layered method (''srvn'', ''srvn.ph'', ''flat.cs'') for getSensitivityTable.']);
end

% see _kb/06-solver-catalog.md (LN section) for rationale
if isempty(self.results)
    self.iterate();
end

E = self.getNumberOfModels();
Layer = {}; Station = {}; JobClass = {};
dTput = []; dRespT = []; dQLen = []; dUtil = [];
sens = cell(1, E);
methods = cell(1, E);

for e = 1:E
    solver = self.solvers{e};
    if isempty(solver)
        continue
    end
    [T, sens{e}] = solver.getSensitivityTable(varargin{:});
    methods{e} = T.Properties.UserData.method;
    layerName = self.ensemble{e}.getName();
    for r = 1:height(T)
        Layer{end+1, 1}    = layerName;      %#ok<AGROW>
        Station{end+1, 1}  = T.Station{r};   %#ok<AGROW>
        JobClass{end+1, 1} = T.JobClass{r};  %#ok<AGROW>
        dTput(end+1, 1)  = T.dTput_dRate(r);  %#ok<AGROW>
        dRespT(end+1, 1) = T.dRespT_dRate(r); %#ok<AGROW>
        dQLen(end+1, 1)  = T.dQLen_dRate(r);  %#ok<AGROW>
        dUtil(end+1, 1)  = T.dUtil_dRate(r);  %#ok<AGROW>
    end
end

SensTable = table(Layer, Station, JobClass, dTput, dRespT, dQLen, dUtil, ...
    'VariableNames', {'Layer', 'Station', 'JobClass', 'dTput_dRate', ...
    'dRespT_dRate', 'dQLen_dRate', 'dUtil_dRate'});

% One branch label per layer, plus a summary that is 'mixed' when the layers
% did not all take the same branch.
present = methods(~cellfun(@isempty, methods));
if isempty(present)
    summary = '';
elseif all(strcmp(present, present{1}))
    summary = present{1};
else
    summary = 'mixed';
end
SensTable.Properties.UserData = struct('method', summary, 'layerMethods', {methods});
end

