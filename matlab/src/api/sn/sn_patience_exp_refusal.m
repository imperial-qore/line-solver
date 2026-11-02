function msg = sn_patience_exp_refusal(sn, ist, r)
% MSG = SN_PATIENCE_EXP_REFUSAL(SN, IST, R)
% MSG = SN_PATIENCE_EXP_REFUSAL(SN)
%
% The by-name refusal of a reneging patience that is not EXPONENTIAL, or ''
% when station IST, class R (or, with SN alone, every station-class pair) has
% none. It is the stricter twin of SN_PATIENCE_REFUSAL, worded in the same
% shape, for the analyses that read the patience as one memoryless rate
% (sn.impatienceMu) rather than through its (D0,D1) pair:
% - SolverCTMC and SolverSSA, whose RENEGE event (State.afterEventStation)
%   fires at (waiting jobs) * impatienceMu and keeps no patience phase per
%   waiting job, so an Erlang, HyperExp or PH patience is not representable;
% - SolverMVA method 'erlanga', the M/M/s/r+M chain, which is defined for an
%   exponential patience only ('mgisrgi' takes any Markovian one).
% Callers append their own redirect.
%
% See also: sn_patience_refusal, solver_ctmc_state_supports,
% jline.api.sn.SnPatienceHandles.expRefusal, python api/sn/patience.py
% sn_patience_exp_refusal, cpp sn_patience_exp_refusal.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

msg = '';
if ~isfield(sn, 'impatienceClass') || isempty(sn.impatienceClass) ...
        || ~isfield(sn, 'impatienceType') || isempty(sn.impatienceType)
    return
end
if nargin < 3
    for i = 1:size(sn.impatienceClass, 1)
        for k = 1:size(sn.impatienceClass, 2)
            msg = sn_patience_exp_refusal(sn, i, k);
            if ~isempty(msg)
                return
            end
        end
    end
    return
end
if size(sn.impatienceClass,1) < ist || size(sn.impatienceClass,2) < r ...
        || sn.impatienceClass(ist, r) ~= ImpatienceType.RENEGING ...
        || sn.impatienceType(ist, r) == ProcessType.EXP
    return
end
msg = sprintf(['The patience of this class is %s, not an exponential law (the patience must be an ' ...
    'exponential law: Exp).'], ProcessType.toText(sn.impatienceType(ist, r)));
end
