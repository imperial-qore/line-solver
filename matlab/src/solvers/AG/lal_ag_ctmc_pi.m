function p = lal_ag_ctmc_pi(Q)
% P = LAL_AG_CTMC_PI(Q) stationary row vector of an irreducible generator Q
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if size(Q, 1) == 1
    p = 1;
    return
end
p = reshape(double(ctmc_solve(Q)), 1, []);
end
