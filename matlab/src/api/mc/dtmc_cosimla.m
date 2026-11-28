function [alpha, ci, info] = dtmc_cosimla(A, K, trans, reward, options)
% [ALPHA, CI, INFO] = DTMC_COSIMLA(A, K, TRANS, REWARD, OPTIONS)
%
% Stationary expectation of a discrete-time Markov chain with a large or
% infinite state space by COSIMLA (COmbined SIMulation and Linear Algebra)
% with a general finite regeneration set (Glynn and Zheng, WSC 2023,
% extending Zheng, Infanger and Glynn, WSC 2022). Linear algebra solves the
% finite center A exactly; simulation estimates the excursions that leave A,
% each run from a boundary state until it returns to the regeneration set
% K, a subset of A. Unlike truncation, the estimate targets the stationary
% expectation of the UNTRUNCATED chain.
%
% Input:
%   A       - nA-by-d matrix, one state of the center set per row
%   K       - row indices (or a logical mask over the rows) of A forming the
%             regeneration set; non-empty
%   TRANS   - function handle [Y, P] = TRANS(x): for a 1-by-d state x, the
%             m-by-d successor states Y and their transition probabilities P
%             (summing to 1; a self-loop is a row equal to x). It must accept
%             any state the chain can reach, inside or outside A.
%   REWARD  - function handle r = REWARD(x) returning a 1-by-R row of rewards
%   OPTIONS - struct, all fields optional:
%             .nsamples  paths simulated from each boundary state (1000)
%             .seed      seed of the mt19937ar stream (23000); the global
%                        random stream is not touched
%             .maxsteps  cap on the length of one excursion (1e7); reaching
%                        it is an error, never a silent truncation
%             .conflevel confidence level of CI (0.95)
%
% Output:
%   ALPHA - 1-by-R estimate of pi*r for each reward
%   CI    - R-by-2 [lower upper] delta-method confidence interval
%   INFO  - struct: halfwidth, stderr, conflevel, piK (stationary law of the
%           chain watched on K), PK, D (boundary states), nA, nK, nD,
%           nsamples, steps (simulated transitions), alphaTrunc (plain
%           truncation estimate on the same center, mass leaving A kept in
%           place), latime, simtime
%
% Example (slotted queue of Section 4.1 of the paper):
%   p = 0.8/1.8; q = 1/1.8;
%   trans = @(x) deal([x+1; x; max(x-1,0)], [p; 1-p-q; q]);
%   [a, ci] = dtmc_cosimla((0:20)', 1:5, trans, @(x) x);  % ~ p/(q-p) = 4
%
% See also CTMC_COSIMLA.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 5
    options = struct();
end
[alpha, ci, info] = cosimla_core(A, K, trans, reward, options, false, mfilename);
end
