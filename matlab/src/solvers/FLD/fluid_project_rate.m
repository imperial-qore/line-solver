function r = fluid_project_rate(r, xb, lldrow, tot)
% R = FLUID_PROJECT_RATE(R, XB, LLDROW, TOT) project a jointly-closed
% per-coordinate service share onto the set it has to live in: R >= 0, R <= XB
% where that bound applies, and sum(R) = TOT.
%
% THE JOINT CLOSURE IS AN EXPANSION AND CAN LEAVE THAT SET. R = S*psi +
% psi'*Cov(S,N) adds a term that sums to ZERO over the coordinates, so it moves
% mass between them and its entries can push one past either bound; the
% first-order share X_j/n_i*psi cannot, being X_j scaled by psi/n_i <= 1.
% Either breach ends the same way, because SOLVER_FLUID_ITERATION integrates
% with NonNegative set on every coordinate: R_j > X_j drains coordinate j
% faster than it holds, the state goes negative, and the integrator CLAMPS it
% to zero -- which INJECTS mass. On cqn_twoclass_hyperl (Delay + PS, closed
% population 4) the total queue length came back 4.6719, with Queue1/Class2 at
% 3.4161 against the exact 2.7857, and on cqn_scheduling_dps (DPS) 3.1273
% against a population of 3. 'closing' and 'matrix', which carry no covariance
% and so no Cov(S,N) term, conserve exactly on both.
%
% THE UPPER BOUND HOLDS ONLY WITHOUT LOAD DEPENDENCE, which is what LLDROW
% selects. R is an expected NUMBER in service, so R_j <= X_j; but psi(n) =
% min(n,c)*alpha(n) folds the load-dependent scaling into the same variable, and
% with alpha > 1 the first-order share itself exceeds X_j. Capping there would
% move the load-dependent models that are already correct.
%
% Clip, then move the residual onto the coordinates that still have slack, in
% proportion to it, so sum(R) = TOT survives and the station still clears what
% its capacity closure says it clears. This is the rule FLUID_SHARE_CLOSURE
% applies to the shares one level up -- clip and renormalise the survivors,
% falling back to the first-order share when nothing survives -- and it is a
% NO-OP whenever the expansion stayed inside the set, which is why the methods
% and models already inside it are bit-identical.
%
% See also FLUID_SHARE_CLOSURE, FLUID_CAPACITY_CLOSURE, SOLVER_FLUID_ITERATION.

% Copyright (c) 2012-2026, QORE Lab, Imperial College London
% All rights reserved.

r = r(:);
xb = xb(:);
zt = GlobalConstants.Zero;
capped = isempty(lldrow);
if all(r >= -zt) && (~capped || all(r <= xb + zt))
    return
end
r = max(r, 0);
if capped
    r = min(r, xb);
end
for it = 1:(numel(r)+1)
    d = tot - sum(r);
    if abs(d) <= zt
        break
    end
    if d > 0
        if capped
            slack = xb - r;   % room to grow
        else
            slack = ones(numel(r),1);
        end
    else
        slack = r;            % room to shrink
    end
    tsl = sum(slack);
    if tsl <= zt
        break
    end
    r = max(r + d*slack/tsl, 0);
    if capped
        r = min(r, xb);
    end
end
if abs(sum(r) - tot) > zt
    % nothing had slack: fall back to the first-order share, which satisfies
    % every bound by construction
    sx = sum(xb);
    if sx > zt
        r = xb * (tot / sx);
    end
end
end
