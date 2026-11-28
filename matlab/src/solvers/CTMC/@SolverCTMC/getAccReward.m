function [Rt, t, names] = getAccReward(self, rewardName)
% GETACCREWARD Get expected accumulated reward metrics over time
%
% [RT, T, NAMES] = GETACCREWARD(SELF) returns, for all defined rewards, the
% expected reward accumulated from the start of the timespan
%
% [RT, T, NAMES] = GETACCREWARD(SELF, REWARDNAME) returns it for a specific
% named reward
%
% With the timespan [t0, t1] and a rate reward r(s) defined through
% model.setReward, this computes at each time point t in [t0, t1]
%
%   E[ \int_{t0}^{t} r(X(s)) ds ] = L(t-t0) * r,
%   L(h) = \int_0^h pi0*exp(Q*s) ds,
%
% where X starts at t0 from the model's initial state, as in GETTRANREWARD.
% L is computed by uniformisation with horizon splitting (CTMC_ACCUMULATED;
% Haverkort 1998, sec. 15.2.4), not by integrating transient probabilities
% numerically. The time average E[...]/(t-t0) is returned alongside it; for
% the indicator reward of the up states it is the interval availability. At
% t = t0 the time average is its limit E[r(X(t0))].
%
% Time points: t0 + k*options.timestep for k = 0, 1, ... while not above t1
% when options.timestep > 0, otherwise 51 equally spaced points; t1 is always
% the last point.
%
% OUTPUTS:
%   Rt    - Cell array {nRewards x 1} where each Rt{r} is a struct with:
%           .t      - Time vector [nTimePoints x 1]
%           .metric - Expected accumulated reward at each time [nTimePoints x 1]
%           .avg    - Time-averaged reward metric./(t-t0) [nTimePoints x 1]
%           .name   - Reward name string
%           Or a single struct if rewardName is specified
%   t     - Time vector [nTimePoints x 1]
%   names - Cell array of reward names, or single string if rewardName specified
%
% Example:
%   model.setReward('Up', @(state) state.at(queue, class1) < 2);
%   solver = SolverCTMC(model, 'timespan', [0, 100]);
%   [Rt, t] = solver.getAccReward('Up');
%   plot(t, Rt.avg);   % interval availability
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2
    rewardName = [];
end

[served, Rt, t, names] = LineBackend.serve(self, 'ctmcGetAccReward', rewardName);
if served
    return
end

options = self.getOptions;

if ~isfield(options, 'timespan') || ~all(isfinite(options.timespan))
    line_error('LINE:input:Option', mfilename, 'getAccReward requires a finite timespan. Use SolverCTMC(model, ''timespan'', [0, T]).');
end

sn = self.model.getStruct(true);

if isempty(sn.reward)
    line_error('LINE:input:Argument', mfilename, 'No rewards defined. Use model.setReward(name, @(state) ...) before calling getAccReward.');
end

nRewards = length(sn.reward);

[InfGen, StateSpace, StateSpaceAggr, ~, ~, ~, sn] = solver_ctmc(sn, options);

state = [];
for ist = 1:sn.nnodes
    if sn.isstateful(ist)
        isf = sn.nodeToStateful(ist);
        state = [state, zeros(1, size(sn.space{isf}, 2) - length(sn.state{isf})), sn.state{isf}];
    end
end

nstates = size(InfGen, 1);
pi0 = zeros(1, nstates);
state0 = matchrow(StateSpace, state);
if state0 == -1
    line_error('LINE:input:Model', mfilename, 'Initial state not contained in the state space.');
end
pi0(state0) = 1;

% Time grid
t0 = options.timespan(1);
t1 = options.timespan(2);
if isfield(options, 'timestep') && ~isempty(options.timestep) && options.timestep > 0
    ts = options.timestep;
    K = floor((t1 - t0)/ts + 1e-9);
    t = t0 + ts*(0:K)';
    t = t(t <= t1);
    if t(end) < t1
        t = [t; t1];
    end
else
    t = linspace(t0, t1, 51)';
end

L = ctmc_accumulated(pi0, InfGen, t - t0);

nodeToStationMap = configureDictionary('int32', 'int32');
classToIndexMap = configureDictionary('int32', 'int32');
for ind = 1:sn.nnodes
    if sn.isstation(ind)
        nodeToStationMap(int32(ind)) = sn.nodeToStation(ind);
    end
end
for r = 1:sn.nclasses
    classToIndexMap(int32(r)) = r;
end

R = zeros(nRewards, nstates);
names = cell(nRewards, 1);
for r = 1:nRewards
    names{r} = sn.reward{r}.name;
    rewardFn = sn.reward{r}.fn;
    for s = 1:nstates
        stateRow = StateSpaceAggr(s, :);
        rewardState = RewardState(stateRow, sn, nodeToStationMap, classToIndexMap);
        try
            R(r, s) = rewardFn(rewardState);
        catch ME
            try
                R(r, s) = rewardFn(StateSpaceAggr(s, :), sn);
            catch
                rethrow(ME);
            end
        end
    end
end

h = t - t0;
Rt = cell(nRewards, 1);
for r = 1:nRewards
    acc = L * R(r, :)';
    avg = zeros(size(acc));
    pos = h > 0;
    avg(pos) = acc(pos) ./ h(pos);
    avg(~pos) = pi0 * R(r, :)';
    metricVal = struct();
    metricVal.t = t;
    metricVal.metric = acc;
    metricVal.avg = avg;
    metricVal.name = names{r};
    Rt{r} = metricVal;
end

if ~isempty(rewardName)
    rewardName = char(rewardName);
    idx = find(strcmp(names, rewardName));
    if isempty(idx)
        line_error('LINE:input:Argument', mfilename, 'Reward "%s" not found. Available rewards: %s', ...
            rewardName, strjoin(names, ', '));
    end
    Rt = Rt{idx};
    names = names{idx};
end

end
