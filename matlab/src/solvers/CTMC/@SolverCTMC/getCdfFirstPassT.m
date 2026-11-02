function [RD, out] = getCdfFirstPassT(self, A, B, C, tset)
% [RD, OUT] = GETCDFFIRSTPASST(A, B)
% [RD, OUT] = GETCDFFIRSTPASST(A, B, C, TSET)
%
% Distribution of the FIRST PASSAGE TIME from the state set A into the state
% set B, on the CTMC underlying this model. RD is an [n x 2] matrix whose
% first column is F(t) and whose second is t, the column order every other
% CDF getter in LINE uses.
%
% A, B and C name states either as 1-based ROW INDICES into the state space
% returned by getStateSpace, as matrices of state rows, which are resolved
% against that space, or as a PREDICATE: a function handle taking the
% RewardState view used by setReward and returning true for the states in the
% set, e.g. @(s) s.at(queue1).total() >= 5. An empty A starts from the
% conditional stationary law on the complement of B.
%
% C is an optional TABOO set: a passage that enters C before B is lost, so F
% becomes the DEFECTIVE law Pr{B entered by t, and C not entered before B},
% which tends to OUT.reachprob < 1. An empty C is the plain first passage.
%
% TSET is an optional time grid replacing the default horizon. It may be short
% and non-uniform; an Inf entry returns the probability of ever entering B
% (before C), which is also OUT.reachprob.
%
% OUT additionally carries .reachprob and .tabooprob, the probabilities of
% entering B, resp. C, first, and .taboo, the resolved taboo indices.
%
% THIS IS NOT getCdfRespT. That getter times a tagged job between an arrival
% at a station and its departure, through the event filtration; this one times
% the chain between two sets of states the caller names, and answers questions
% the filtration cannot express -- the writer cycle time of a readers-writers
% model, the time to fill a buffer, the time to leave a degraded region.
%
% References: P. G. Harrison and W. J. Knottenbelt, "Passage Time Distributions
% in Large Markov Chains", 2002. C. Baier, B. Haverkort, H. Hermanns, J.-P.
% Katoen, "Model-checking algorithms for continuous-time Markov chains", IEEE
% TSE 29(6), 2003, for the taboo set (time-bounded until).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 4
    C = [];
end
if nargin < 5
    tset = [];
end
% A backend that serves this getter takes the state sets as rows resolved here.
[served, RD, out] = LineBackend.serve(self, 'ctmcGetCdfFirstPassT', @(n) local_resolve(self, A, B, C, n), tset);
if served
    return
end

T0 = tic;
sn = self.getStruct;
Q = self.getGenerator();
n = size(Q,1);

[Aidx, Bidx, Cidx] = local_resolve(self, A, B, C, n);

config = self.getOptions.config;
if isfield(config,'passage_method') && ~isempty(config.passage_method)
    method = config.passage_method;
else
    method = 'expm';
end

if isempty(Aidx)
    pi0 = [];
else
    pi0 = zeros(1,n);
    pi0(Aidx) = 1/numel(Aidx);
end

if isempty(tset)
    % The horizon is chosen the way the response-time getter chooses it: 100
    % events at the slowest rate in the chain.
    nonZeroRates = abs(Q(Q~=0));
    nonZeroRates = nonZeroRates(nonZeroRates > GlobalConstants.FineTol);
    Thor = abs(100/min(nonZeroRates));
    tset = linspace(0, Thor, 1000);
end
tset = reshape(tset, 1, []);

opt = struct('method', method);
if isempty(Cidx)
    % The plain passage keeps its own route, so the result is unchanged to the
    % last bit for every caller that names no taboo set; the taboo route only
    % supplies the Inf entries and the reach probability.
    isFin = ~isinf(tset);
    [Fp, ~, outp] = ctmc_passage_taboo(Q, pi0, Bidx, Cidx, tset(~isFin), opt);
    [Ff, ff, out] = ctmc_passage_time(Q, pi0, Bidx, tset(isFin), opt);
    F = zeros(size(tset)); f = zeros(size(tset));
    F(isFin) = Ff; f(isFin) = ff;
    F(~isFin) = Fp;
else
    [F, f, out] = ctmc_passage_taboo(Q, pi0, Bidx, Cidx, tset, opt);
    outp = out;
end
RD = [F(:), tset(:)];
out.tset = tset;
out.density = f;
out.source = Aidx;
out.target = Bidx;
out.taboo = outp.taboo;
out.reachprob = outp.reachprob;
out.tabooprob = outp.tabooprob;
out.runtime = toc(T0);
end

function [Aidx, Bidx, Cidx] = local_resolve(self, A, B, C, n)
% A state set may be given as row indices, as state rows or as a predicate;
% all resolve to row indices here, and an unrecognised row is an error rather
% than a silent drop, since a passage into a state that is not in the space is
% not a slow passage but an undefined one.
Aidx = local_one(self, A, n, 'A');
Bidx = local_one(self, B, n, 'B');
Cidx = local_one(self, C, n, 'C');
if isempty(Bidx)
    line_error('LINE:input:Argument', mfilename, 'The target state set B is empty: a first passage time into no state is undefined.');
end
end

function idx = local_one(self, S, n, name)
if isa(S, 'function_handle')
    idx = ctmc_predicate_states(self, S, n, name);
    return
end
if isempty(S)
    idx = [];
    return
end
if isvector(S) && all(S == round(S)) && all(S >= 1) && all(S <= n)
    idx = unique(reshape(S,1,[]));
    return
end
space = self.getStateSpace();
idx = zeros(1, size(S,1));
for i = 1:size(S,1)
    r = matchrow(space, reshape(S(i,:),1,[]));
    if r <= 0
        line_error('LINE:input:Argument', mfilename, sprintf('A state given in set %s is not in the state space.', name));
    end
    idx(i) = r;
end
idx = unique(idx);
end
