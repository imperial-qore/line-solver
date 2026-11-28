function [fesModel, fesStation, deaggInfo] = aggregateFES(model, stationSubset, options)
% AGGREGATEFES Replace a station subset with a Flow-Equivalent Server (FES)
%
% [fesModel, fesStation, deaggInfo] = AGGREGATEFES(model, stationSubset)
% [fesModel, fesStation, deaggInfo] = AGGREGATEFES(model, stationSubset, options)
%
% Replaces a subset of stations in a closed queueing network with a single
% Flow-Equivalent Server (FES). The FES has Limited Joint Dependence (LJD)
% service rates where the rate for class-c in state (n1,...,nK) equals the
% throughput of class-c in an isolated subnetwork consisting only of the
% subset stations. The aggregation is exact when that subnetwork is
% product-form; when it is not (priority or FCFS with non-exponential service,
% for instance) the FES rates must come from a solver that does not assume
% product form (options.solver) or from measurements (options.throughputTable),
% and the decomposition is then an approximation (Lazowska et al. 1984, 8.5).
%
% Parameters:
%   model         - Closed product-form Network model
%   stationSubset - Cell array of Station objects to aggregate
%   options       - Optional struct with fields:
%       .solver   - Solver for the isolated subnetwork: 'mva' (default,
%                   product-form recursion on the demands), or 'ctmc', 'ssa',
%                   'jmt', 'ldes', which rebuild the subset as a closed
%                   Network with the original scheduling, servers, service
%                   distributions and priorities and solve it at every
%                   population state
%       .solverOptions - Options struct passed to that solver (e.g. seed,
%                   samples); ignored by 'mva'
%       .throughputTable - Measured FES rates, a 1xK cell of vectors of
%                   length prod(cutoffs+1) indexed by ljd_linearize: entry
%                   {r}(idx) is the rate at which class-r jobs leave the
%                   subnetwork when it holds population
%                   ljd_delinearize(idx, cutoffs) and the rest of the network
%                   is short-circuited. Used as given (it is the FES rate, the
%                   same quantity deaggInfo.throughputTable returns), and
%                   overrides .solver.
%       .cutoffs  - Per-class population cutoffs (default: njobs per class)
%       .verbose  - Enable verbose output (default: false)
%
% Returns:
%   fesModel   - New Network with FES replacing the subset
%   fesStation - Reference to the FES Queue station
%   deaggInfo  - Struct containing:
%       .originalModel    - Original model reference
%       .stationSubset    - Original subset stations
%       .subsetIndices    - Original station indices
%       .throughputTable  - Computed throughputs for all states
%       .cutoffs          - Per-class cutoffs used
%       .stochCompSubset  - Stochastic complement for subset
%       .stochCompComplement - Stochastic complement for complement
%       .solver           - Source of the rates: solver name or 'measured'
%       .isolatedQtable   - {idx} M_sub x K mean queue lengths of the isolated
%                           subnetwork per population state (non-'mva' solvers
%                           only; empty otherwise)
%       .isolatedUtable   - {idx} M_sub x K utilizations, as isolatedQtable
%
% Example:
%   model = Network('Example');
%   % ... create stations and classes ...
%   [fesModel, fesStation, info] = ModelAdapter.aggregateFES(model, {queue2, queue3});
%   solver = SolverMVA(fesModel);
%   avgTable = solver.getAvgTable();
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

%% Input validation and defaults
if nargin < 3
    options = struct();
end
if ~isfield(options, 'solver')
    options.solver = 'mva';
end
if ~isfield(options, 'cutoffs')
    options.cutoffs = [];
end
if ~isfield(options, 'verbose')
    options.verbose = false;
end
if ~isfield(options, 'solverOptions') || isempty(options.solverOptions)
    options.solverOptions = struct();
end
if ~isfield(options.solverOptions, 'verbose')
    options.solverOptions.verbose = false; % one solve per population state
end
if ~isfield(options, 'throughputTable')
    options.throughputTable = [];
end

%% Get network structure
sn = model.getStruct();
M = sn.nstations;
K = sn.nclasses;

% Get station indices for subset
modelNodes = model.getNodes();
origStationIdxs = model.getStationIndexes();
modelStations = modelNodes(origStationIdxs);
subsetIndices = zeros(1, length(stationSubset));
for i = 1:length(stationSubset)
    for j = 1:M
        if stationSubset{i} == modelStations{j}
            subsetIndices(i) = j;
            break;
        end
    end
end

% Validate inputs using sn struct and indices
[isValid, errorMsg] = fes_validate(sn, subsetIndices);
if ~isValid
    line_error('LINE:unsupported:Structure', mfilename, errorMsg);
end

% Get complement indices (stations not in subset)
allIndices = 1:M;
complementIndices = setdiff(allIndices, subsetIndices);

% Set cutoffs if not provided
if isempty(options.cutoffs)
    % Default: use total jobs per class
    options.cutoffs = sn.njobs';
end
cutoffs = options.cutoffs(:)';
options.solver = lower(char(options.solver));
if isempty(options.throughputTable) && ~any(strcmp(options.solver, {'mva','ctmc','ssa','jmt','ldes'}))
    line_error('LINE:input:Option', mfilename, sprintf(['options.solver ''%s'' is not supported: use ' ...
        '''mva'', ''ctmc'', ''ssa'', ''jmt'' or ''ldes''.'], options.solver));
end

if options.verbose
    fprintf('FES Aggregation: %d subset stations, %d complement stations, %d classes\n', ...
        length(subsetIndices), length(complementIndices), K);
end

%% Compute stochastic complement routing matrices
% The routing matrix sn.rt is indexed by (stateful_node-1)*K + class
% We need to partition it by stations

% Build index sets for rt matrix
subsetRtIndices = [];
for i = subsetIndices
    isf = sn.stationToStateful(i);
    subsetRtIndices = [subsetRtIndices, ((isf-1)*K + 1):(isf*K)];
end

complementRtIndices = [];
for i = complementIndices
    isf = sn.stationToStateful(i);
    complementRtIndices = [complementRtIndices, ((isf-1)*K + 1):(isf*K)];
end

% Compute stochastic complement for subset (routing within subset only)
% S = P11 + P12 * inv(I - P22) * P21
rt = sn.rt;
stochCompSubset = dtmc_stochcomp(rt, subsetRtIndices);

% Compute stochastic complement for complement
stochCompComplement = dtmc_stochcomp(rt, complementRtIndices);

if options.verbose
    fprintf('Stochastic complements computed: subset (%dx%d), complement (%dx%d)\n', ...
        size(stochCompSubset, 1), size(stochCompSubset, 2), ...
        size(stochCompComplement, 1), size(stochCompComplement, 2));
end

%% Build isolated subnetwork data and compute throughputs
[L_iso, mi_iso, visits_iso, isDelay_iso, P_iso] = fes_build_isolated(sn, subsetIndices, stochCompSubset);

if options.verbose
    fprintf('Isolated subnetwork data extracted for %d stations.\n', length(subsetIndices));
end

% Compute throughputs for all population states. Three sources, in order of
% precedence: a measured table, a non-product-form solve of the isolated
% subnetwork, or the product-form recursion on its demands.
Qtab_iso = {};
Utab_iso = {};
if ~isempty(options.throughputTable)
    scalingTable = fes_measured_table(options.throughputTable, cutoffs, K);
    fesSource = 'measured';
elseif strcmp(options.solver, 'mva')
    scalingTable = fes_compute_throughputs(L_iso, mi_iso, isDelay_iso, cutoffs, options);
    fesSource = 'mva';
else
    [scalingTable, Qtab_iso, Utab_iso] = fes_solved_tables(model, subsetIndices, P_iso, ...
        visits_iso, cutoffs, options);
    fesSource = options.solver;
end

% see _kb/12-interfaces-and-docs.md (@ModelAdapter: JMT export helpers) for rationale
escape = zeros(1, K);
for r = 1:K
    for a = 1:length(subsetIndices)
        j = subsetIndices(a);
        Vjr = L_iso(a, r) * sn.rates(j, r);   % visit ratio used in the demand
        isf_j = sn.stationToStateful(j);
        pexit = 0;
        for i = complementIndices
            isf_i = sn.stationToStateful(i);
            pexit = pexit + rt((isf_j-1)*K + r, (isf_i-1)*K + r);
        end
        if isfinite(Vjr)
            escape(r) = escape(r) + Vjr * pexit;
        end
    end
    % a measured table is already an exit rate: scaling it again would count
    % the escape twice
    if escape(r) > GlobalConstants.FineTol && ~strcmp(fesSource, 'measured')
        scalingTable{r} = scalingTable{r} * escape(r);
    end
end

if options.verbose
    fprintf('Throughput table computed for %d states.\n', prod(cutoffs + 1));
    fprintf('Norton escape factors per class: %s\n', mat2str(escape, 4));
end

%% Create the FES model
fesModel = Network(sprintf('%s_FES', model.getName()));

% Copy complement stations to new model
nodeMap = cell(sn.nnodes, 1);
stationMap = cell(M, 1);

for i = complementIndices
    origStation = modelStations{i};
    nodeIdx = sn.stationToNode(i);

    switch class(origStation)
        case 'Queue'
            newStation = Queue(fesModel, origStation.name, origStation.schedStrategy);
            if ~isinf(origStation.numberOfServers)
                newStation.setNumberOfServers(origStation.numberOfServers);
            end
            if ~isempty(origStation.cap) && isfinite(origStation.cap)
                newStation.setCapacity(origStation.cap);
            end
        case 'Delay'
            newStation = Delay(fesModel, origStation.name);
        otherwise
            line_error('LINE:unsupported:Node', mfilename, sprintf('Unsupported station type %s.', class(origStation)));
    end

    nodeMap{nodeIdx} = newStation;
    stationMap{i} = newStation;
end

% Create the FES station (single Queue with PS scheduling)
fesStation = Queue(fesModel, 'FES', SchedStrategy.PS);
fesStation.setNumberOfServers(1);

% Create job classes
newClasses = cell(1, K);
modelClasses = model.classes;

% Choose reference station (FES or first complement station)
if ~isempty(complementIndices)
    refStation = stationMap{complementIndices(1)};
else
    refStation = fesStation;
end

for k = 1:K
    origClass = modelClasses{k};
    population = sn.njobs(k);
    newClass = ClosedClass(fesModel, origClass.name, population, refStation);
    newClasses{k} = newClass;
end

% Set service distributions for complement stations
for i = complementIndices
    newStation = stationMap{i};

    for k = 1:K
        origPH = sn.proc{i}{k};

        if isempty(origPH) || (iscell(origPH) && isempty(origPH{1})) || ...
           (iscell(origPH) && all(isnan(origPH{1}(:))))
            newStation.setService(newClasses{k}, Disabled.getInstance());
        else
            if iscell(origPH)
                T_matrix = origPH{1};  % Sub-generator (diagonal is -rate)
                t0_vector = origPH{2}; % Exit rate vector
                nPhases = size(T_matrix, 1);

                if nPhases == 1
                    rate = -T_matrix(1,1);
                    newStation.setService(newClasses{k}, Exp(rate));
                else
                    alpha = ones(1, nPhases) / nPhases;
                    dist = APH(alpha, T_matrix);
                    newStation.setService(newClasses{k}, dist);
                end
            else
                newStation.setService(newClasses{k}, Exp(sn.rates(i, k)));
            end
        end
    end
end

% Set the class dependence on the FES from per-class throughput scaling tables
% The scalingTable{k} contains throughputs for class k at each population state
%
% For multi-class FES, we use a class-dependence handle (cdscaling) which allows
% each class to have its own state-dependent scaling factor.
% The FES service rate for class c in state (n1,...,nK) equals throughput_c(n).

% Set base service rate (will be scaled by the class dependence)
% Use Exp(1.0) as base; the class-dependent scaling provides the actual throughput rate
for k = 1:K
    fesStation.setService(newClasses{k}, Exp(1.0));
end

% Handle zeros in scaling tables (replace with small positive value)
for k = 1:K
    scalingTable{k}(scalingTable{k} < GlobalConstants.FineTol) = GlobalConstants.FineTol;
end

if options.verbose
    fprintf('Per-class scaling tables:\n');
    for k = 1:K
        fprintf('  Class %d: Max = %.6f, Min = %.6f\n', k, ...
            max(scalingTable{k}), min(scalingTable{k}(scalingTable{k} > GlobalConstants.FineTol)));
    end
end

% see _kb/12-interfaces-and-docs.md (@ModelAdapter: JMT export helpers) for rationale
fesBetaHandle = fes_beta_handle(scalingTable, cutoffs);
% Peak per-class FES rate = normalizer for Util = T*S/peak (the FES rates are
% Sauer's chain-dependent service rates; their lattice peak plays the role of
% the effective server count).
fesPeak = cd_peak_scaling(fesBetaHandle, cutoffs, numel(cutoffs));
fesStation.setLimitedClassDependence(fesBetaHandle, fesPeak);

%% Build routing matrix for FES model
I_fes = length(fesModel.nodes);
P = fesModel.initRoutingMatrix();

% Get FES node index
fesNodeIdx = 0;
for n = 1:I_fes
    if fesModel.nodes{n} == fesStation
        fesNodeIdx = n;
        break;
    end
end

% Build node index mapping for complement stations
complementNodeMap = configureDictionary('double', 'double');
for i = complementIndices
    nodeIdx = sn.stationToNode(i);
    if ~isempty(nodeMap{nodeIdx})
        for n = 1:I_fes
            if fesModel.nodes{n} == nodeMap{nodeIdx}
                complementNodeMap(i) = n;
                break;
            end
        end
    end
end

% Set routing probabilities
% Routes within complement use stochastic complement
% Routes to/from subset go through FES
if options.verbose
    fprintf('Setting up routing for FES model:\n');
    fprintf('  FES node index: %d\n', fesNodeIdx);
    fprintf('  Complement station indices: %s\n', mat2str(complementIndices));
    fprintf('  Subset station indices: %s\n', mat2str(subsetIndices));
end

for k = 1:K
    P_k = zeros(I_fes, I_fes);

    % see _kb/12-interfaces-and-docs.md (@ModelAdapter: JMT export helpers) for rationale
    nSub = length(subsetIndices);
    visitRatios = visits_iso(:, k)';  % 1 x nSub, class-k visit ratios

    % Routes within complement (DIRECT paths only, not through subset)
    for i = complementIndices
        if ~isKey(complementNodeMap, i)
            continue;
        end
        iNode = complementNodeMap(i);
        isf_i = sn.stationToStateful(i);

        for j = complementIndices
            if ~isKey(complementNodeMap, j)
                continue;
            end
            jNode = complementNodeMap(j);
            isf_j = sn.stationToStateful(j);

            % Use ORIGINAL routing for direct complement-to-complement paths
            rtIdx_i = (isf_i - 1) * K + k;
            rtIdx_j = (isf_j - 1) * K + k;

            if rtIdx_i <= size(rt, 1) && rtIdx_j <= size(rt, 2)
                prob = rt(rtIdx_i, rtIdx_j);
                if prob > GlobalConstants.FineTol
                    P_k(iNode, jNode) = prob;
                end
            end
        end

        % Routes from complement to subset -> FES
        for j = subsetIndices
            isf_j = sn.stationToStateful(j);
            rtIdx_i = (isf_i - 1) * K + k;
            rtIdx_j = (isf_j - 1) * K + k;

            if rtIdx_i <= size(rt, 1) && rtIdx_j <= size(rt, 2)
                prob = rt(rtIdx_i, rtIdx_j);
                if prob > GlobalConstants.FineTol
                    P_k(iNode, fesNodeIdx) = P_k(iNode, fesNodeIdx) + prob;
                end
            end
        end
    end

    % Routes from FES to complement
    % Weight by visit ratios within subset
    for j = complementIndices
        if ~isKey(complementNodeMap, j)
            continue;
        end
        jNode = complementNodeMap(j);
        isf_j = sn.stationToStateful(j);

        probSum = 0;
        for idx = 1:nSub
            i = subsetIndices(idx);
            isf_i = sn.stationToStateful(i);
            rtIdx_i = (isf_i - 1) * K + k;
            rtIdx_j = (isf_j - 1) * K + k;

            if rtIdx_i <= size(rt, 1) && rtIdx_j <= size(rt, 2)
                prob = rt(rtIdx_i, rtIdx_j);
                % Weight by visit ratio
                probSum = probSum + visitRatios(idx) * prob;
            end
        end

        if probSum > GlobalConstants.FineTol
            P_k(fesNodeIdx, jNode) = probSum;
        end
    end

    % No explicit self-loop on FES - internal routing is captured by LJD rates
    % (the state-dependent throughput already accounts for internal circulation)

    % Normalize rows
    for n = 1:I_fes
        rowSum = sum(P_k(n, :));
        if rowSum > GlobalConstants.FineTol
            P_k(n, :) = P_k(n, :) / rowSum;
        end
    end

    P{k, k} = P_k;

    if options.verbose
        fprintf('Routing matrix for class %d:\n', k);
        nodeNames = cell(1, I_fes);
        for n = 1:I_fes
            nodeNames{n} = fesModel.nodes{n}.name;
        end
        fprintf('  Nodes: %s\n', strjoin(nodeNames, ', '));
        for i = 1:I_fes
            fprintf('  %s: %s\n', nodeNames{i}, mat2str(P_k(i,:), 4));
        end
    end
end

% Link the model
fesModel.link(P);

%% Build deaggregation info
deaggInfo = struct();
deaggInfo.originalModel = model;
deaggInfo.stationSubset = stationSubset;
deaggInfo.subsetIndices = subsetIndices;
deaggInfo.complementIndices = complementIndices;
deaggInfo.throughputTable = scalingTable;
deaggInfo.cutoffs = cutoffs;
deaggInfo.stochCompSubset = stochCompSubset;
deaggInfo.stochCompComplement = stochCompComplement;
deaggInfo.isolatedDemands = L_iso;
deaggInfo.isolatedServers = mi_iso;
deaggInfo.isolatedVisits = visits_iso;
deaggInfo.isolatedIsDelay = isDelay_iso;
deaggInfo.fesNodeIdx = fesNodeIdx;
deaggInfo.solver = fesSource;
deaggInfo.isolatedQtable = Qtab_iso;
deaggInfo.isolatedUtable = Utab_iso;

if options.verbose
    fprintf('FES model created with %d stations (1 FES + %d complement).\n', ...
        I_fes, length(complementIndices));
end

end

function scalingTable = fes_measured_table(tab, cutoffs, K)
% FES_MEASURED_TABLE Validate a user-supplied (measured) FES rate table.
% Lazowska et al. (1984, 8.3) allow the FESC rates to come from measurement,
% simulation or a special-purpose model as well as from a queueing solve; this
% is that entry point. A wrong-sized or non-finite table is refused rather than
% padded, since every beta_r(n) downstream reads it as a service rate.
tableSize = prod(cutoffs + 1);
if ~iscell(tab) || numel(tab) ~= K
    line_error('LINE:input:Option', mfilename, sprintf(['options.throughputTable must be a cell array ' ...
        'with one vector per class (%d).'], K));
end
scalingTable = cell(1, K);
for r = 1:K
    v = tab{r}(:)';
    if numel(v) ~= tableSize
        line_error('LINE:input:Option', mfilename, sprintf(['options.throughputTable{%d} has %d entries; ' ...
            'the cutoffs %s need prod(cutoffs+1) = %d, indexed by ljd_linearize.'], ...
            r, numel(v), mat2str(cutoffs), tableSize));
    end
    if any(~isfinite(v)) || any(v < 0)
        line_error('LINE:input:Option', mfilename, sprintf(['options.throughputTable{%d} must hold finite ' ...
            'non-negative throughputs.'], r));
    end
    % a class with no job in the subnetwork has no throughput there,
    % whatever the measurement recorded
    for idx = 1:tableSize
        nvec = ljd_delinearize(idx, cutoffs);
        if nvec(r) == 0
            v(idx) = 0;
        end
    end
    scalingTable{r} = v;
end
end

function [scalingTable, Qtab, Utab] = fes_solved_tables(model, subsetIndices, Pk, visits, cutoffs, options)
% FES_SOLVED_TABLES FES rates from a non-product-form solve of the subnetwork.
% The subset is rebuilt as a closed Network with its original stations (so a
% priority or a non-exponential FCFS station keeps the behaviour that breaks
% product form) and the stochastic-complement routing, and solved once per
% population state. The rate is reported per unit visit with the normalisation
% fes_build_isolated applies to the demands (visits relative to the first
% subset station), so it is interchangeable with the 'mva' table and the
% Norton escape factor applies to it unchanged.
K = numel(cutoffs);
M_sub = numel(subsetIndices);
tableSize = prod(cutoffs + 1);
vnorm = visits;
for k = 1:K
    if visits(1, k) > 0
        vnorm(:, k) = visits(:, k) / visits(1, k);
    end
end
scalingTable = cell(1, K);
for k = 1:K
    scalingTable{k} = zeros(1, tableSize);
end
Qtab = cell(1, tableSize);
Utab = cell(1, tableSize);
for idx = 1:tableSize
    Qtab{idx} = zeros(M_sub, K);
    Utab{idx} = zeros(M_sub, K);
    nvec = ljd_delinearize(idx, cutoffs);
    if sum(nvec) == 0
        continue % an empty subnetwork holds nothing and serves nothing
    end
    iso = fes_isolated_network(model, subsetIndices, Pk, visits, nvec);
    switch options.solver
        case 'ctmc'
            solver = SolverCTMC(iso, options.solverOptions);
        case 'ssa'
            solver = SolverSSA(iso, options.solverOptions);
        case 'jmt'
            solver = SolverJMT(iso, options.solverOptions);
        case 'ldes'
            solver = SolverLDES(iso, options.solverOptions);
    end
    [Q, U, ~, T] = solver.getAvg();
    Q(~isfinite(Q)) = 0;
    U(~isfinite(U)) = 0;
    T(~isfinite(T)) = 0;
    Qtab{idx} = Q;
    Utab{idx} = U;
    for k = 1:K
        if nvec(k) > 0 && sum(vnorm(:, k)) > 0
            scalingTable{k}(idx) = sum(T(:, k)) / sum(vnorm(:, k));
        end
    end
    if options.verbose
        fprintf('FES %s solve at population %s: X = %s\n', options.solver, mat2str(nvec), ...
            mat2str(cellfun(@(t) t(idx), scalingTable), 4));
    end
end
end

function iso = fes_isolated_network(model, subsetIndices, Pk, visits, nvec)
% FES_ISOLATED_NETWORK The subset as a closed Network holding population nvec.
% Every class is kept (a class with no job here has population zero), so class
% indices, and with them any class- or joint-dependent rate handle, carry over
% unchanged. A station feature that is not copied here is refused, not dropped:
% dropping it would give the FES the rates of a different subnetwork.
stations = model.stations;
classes = model.getClasses();
K = numel(classes);
M_sub = numel(subsetIndices);
iso = Network(sprintf('%s_FESsub', model.getName()));
nodes = cell(1, M_sub);
for a = 1:M_sub
    st = stations{subsetIndices(a)};
    fes_check_copyable(st, classes);
    switch class(st)
        case 'Delay'
            nodes{a} = Delay(iso, st.name);
        case 'Queue'
            nodes{a} = Queue(iso, st.name, st.schedStrategy);
            if ~isinf(st.numberOfServers)
                nodes{a}.setNumberOfServers(st.numberOfServers);
            end
            if ~isempty(st.cap) && isfinite(st.cap)
                nodes{a}.setCapacity(st.cap);
            end
        otherwise
            line_error('LINE:unsupported:Node', mfilename, sprintf('Unsupported station type %s.', class(st)));
    end
end
isoClasses = cell(1, K);
for k = 1:K
    [~, ref] = max(visits(:, k));
    isoClasses{k} = ClosedClass(iso, classes{k}.name, nvec(k), nodes{ref}, classes{k}.priority);
end
for a = 1:M_sub
    st = stations{subsetIndices(a)};
    for k = 1:K
        dist = st.getService(classes{k});
        if isempty(dist) || isa(dist, 'Disabled')
            nodes{a}.setService(isoClasses{k}, Disabled.getInstance());
        elseif isa(st, 'Delay')
            nodes{a}.setService(isoClasses{k}, dist);
        else
            w = 1;
            if numel(st.schedStrategyPar) >= k && st.schedStrategyPar(k) > 0
                w = st.schedStrategyPar(k);
            end
            nodes{a}.setService(isoClasses{k}, dist, w);
        end
    end
    if ~isempty(st.lldScaling)
        nodes{a}.setLimitedLoadDependence(st.lldScaling);
    end
    if ~isempty(st.lcdScaling)
        nodes{a}.setLimitedClassDependence(st.lcdScaling, st.lcdScalingPeak);
    end
    if ~isempty(st.ljdScaling)
        nodes{a}.setLimitedJointDependence(st.ljdScaling, st.ljdScalingPeak);
    end
end
P = iso.initRoutingMatrix();
for k = 1:K
    P{k, k} = Pk{k};
end
iso.link(P);
end

function fes_check_copyable(st, classes)
% FES_CHECK_COPYABLE Refuse a station whose behaviour the isolated rebuild
% would not reproduce.
bad = '';
schedId = SchedStrategy.toId(st.schedStrategy);
if schedId == SchedStrategy.POLLING
    bad = 'polling';
elseif ~isempty(st.svcRateFun)
    bad = 'a pass-and-swap service rate function';
elseif st.isHeterogeneous()
    bad = 'heterogeneous servers';
elseif st.hasServerParallelism()
    bad = 'server parallelism';
elseif st.hasImmediateFeedback()
    bad = 'immediate feedback';
elseif ~isempty(st.breakdownFailure)
    bad = 'breakdowns';
else
    for k = 1:numel(classes)
        if st.hasPatience(classes{k}) || st.hasBalking(classes{k}) || st.hasRetrial(classes{k})
            bad = 'impatience, balking or retrial';
        elseif ~isempty(st.getSetupTime(classes{k}))
            bad = 'setup times';
        end
        if ~isempty(bad)
            break
        end
    end
end
if ~isempty(bad)
    line_error('LINE:unsupported:Structure', mfilename, sprintf(['Station %s has %s, which the isolated ' ...
        'subnetwork rebuilt for options.solver does not carry; aggregate it with a measured ' ...
        'options.throughputTable instead.'], st.name, bad));
end
end
