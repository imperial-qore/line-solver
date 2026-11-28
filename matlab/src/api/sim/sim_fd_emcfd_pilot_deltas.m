function d = sim_fd_emcfd_pilot_deltas(n1, pilotScale, maxStep)
% SIM_FD_EMCFD_PILOT_DELTAS E-stage perturbation sizes of SIM_FD_EMCFD.
%
% D = SIM_FD_EMCFD_PILOT_DELTAS(N1, S) returns the N1 x 1 pilot steps
%   d_i = S * N1^(-1/10) * Phi^{-1}(1/2 + (i - 1/2)/(2 N1)),  i = 1..N1.
% D = SIM_FD_EMCFD_PILOT_DELTAS(N1, S, B) also clips every step to B.
%
% Li and Lam (2020) draw the pilot perturbations i.i.d. as alpha_i N1^(-1/10)
% with alpha_i normal. Only the even moments of that law enter the estimators
% (the central difference is odd in d), so the draw is replaced by stratified
% half-normal quantiles: the same moments, no random-number stream to keep in
% step across the four codebases, and a bitwise reproducible estimate.
%
% See also SIM_FD_EMCFD
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 3 || isempty(maxStep)
    maxStep = Inf;
end
i = (1:n1).';
q = sim_norminv(0.5 + 0.5 * (i - 0.5) / n1);
d = pilotScale * n1^(-0.1) * q;
d = min(d, maxStep);
end
