function [alpha, ci, info] = ctmc_cosimla(A, K, trans, reward, options)
% [ALPHA, CI, INFO] = CTMC_COSIMLA(A, K, TRANS, REWARD, OPTIONS)
%
% Stationary expectation of a continuous-time Markov chain with a large or
% infinite state space by COSIMLA (COmbined SIMulation and Linear Algebra)
% with a general finite regeneration set (Glynn and Zheng, WSC 2023,
% extending Zheng, Infanger and Glynn, WSC 2022).
%
% The chain is analysed through its embedded jump chain: with q(x) the total
% outgoing rate, pi*r = E[sum r(X_j)/q(X_j)] / E[sum 1/q(X_j)] over one
% regenerative cycle of the jump chain, so the DTMC estimator of the paper
% applies with the reward r/q and the holding weight 1/q in place of the
% constant e. The confidence interval accounts for both.
%
% Input:
%   A       - nA-by-d matrix, one state of the center set per row
%   K       - row indices (or a logical mask over the rows) of A forming the
%             regeneration set; non-empty
%   TRANS   - function handle [Y, RATES] = TRANS(x): for a 1-by-d state x,
%             the m-by-d successor states Y and the transition rates RATES
%             (non-negative; a row equal to x is ignored). It must accept any
%             state the chain can reach, inside or outside A.
%   REWARD  - function handle r = REWARD(x) returning a 1-by-R row of rewards
%   OPTIONS - struct, see DTMC_COSIMLA (nsamples, seed, maxsteps, conflevel)
%
% Output:
%   ALPHA, CI, INFO - as in DTMC_COSIMLA. INFO.alphaTrunc is the stationary
%   expectation of the generator truncated to A (arcs leaving A dropped),
%   which is what SolverCTMC computes under a cutoff.
%
% Example (M/M/1, lambda = 0.8, mu = 1, E[N] = 4):
%   trans = @(x) deal([x+1; max(x-1,0)], [0.8; 1*(x>0)]);
%   [a, ci] = ctmc_cosimla((0:20)', 1:5, trans, @(x) x);
%
% See also DTMC_COSIMLA.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 5
    options = struct();
end
[alpha, ci, info] = cosimla_core(A, K, trans, reward, options, true, mfilename);
end
