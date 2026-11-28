function [L, lam] = oi_open_traffic(sn)
% [L, LAM] = OI_OPEN_TRAFFIC(SN)
%
% Station traffic of an OPEN network: LAM(r) is the class-r arrival rate at
% its Source and L(i,r) = LAM(r) * V(i,r) the class-r traffic offered to
% station i, with the visits normalized to the Source. Shared by
% SOLVER_OI_OPEN_ANALYZER and SOLVER_OI_OPEN_CDFRESPT.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
M = sn.nstations;
K = sn.nclasses;
lam = zeros(1, K);
V = zeros(M, K);
for r = 1:K
    ref = sn.refstat(r);
    lam(r) = sn.rates(ref, r);
    if ~isfinite(lam(r)) || lam(r) < 0
        lam(r) = 0;
    end
    c = find(sn.chains(:, r));
    vis = sn.visits{c};
    for ist = 1:M
        V(ist, r) = vis(sn.stationToStateful(ist), r);
    end
    vref = V(ref, r);
    if vref > 0
        V(:, r) = V(:, r) / vref;
    end
end
L = V .* repmat(lam, M, 1);
end
