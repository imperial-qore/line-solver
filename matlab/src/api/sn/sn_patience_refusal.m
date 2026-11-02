function msg = sn_patience_refusal(sn, ist, r)
% MSG = SN_PATIENCE_REFUSAL(SN, IST, R)
% MSG = SN_PATIENCE_REFUSAL(SN)
%
% The by-name refusal of a reneging patience that is not a Markovian law, or ''
% when station IST, class R (or, with SN alone, every station-class pair) has
% none. The analytical solvers read the patience through its (D0,D1) pair in
% sn.impatienceProc, which refreshStruct writes for a Markovian law only; a Det,
% Gamma, Lognormal, Pareto, Uniform or Weibull patience leaves it empty and is
% REFUSED, never replaced by an exponential of the same mean. SolverMAM,
% SolverMVA and SolverFLD raise this sentence in the gate and in the run.
%
% See also: sn_patience_handles, mam_reneging_applicable,
% jline.api.sn.SnPatienceHandles.refusal, python api/sn/patience.py
% patience_refusal, cpp sn_patience_refusal.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

msg = '';
if ~isfield(sn, 'impatienceClass') || isempty(sn.impatienceClass)
    return
end
if nargin < 3
    for i = 1:size(sn.impatienceClass, 1)
        for k = 1:size(sn.impatienceClass, 2)
            msg = sn_patience_refusal(sn, i, k);
            if ~isempty(msg)
                return
            end
        end
    end
    return
end
if size(sn.impatienceClass,1) < ist || size(sn.impatienceClass,2) < r ...
        || sn.impatienceClass(ist, r) ~= ImpatienceType.RENEGING
    return
end
if isfield(sn, 'impatienceProc') && size(sn.impatienceProc,1) >= ist && size(sn.impatienceProc,2) >= r ...
        && ~isempty(sn.impatienceProc{ist, r})
    return
end
if ~isfield(sn, 'impatienceMu') || isempty(sn.impatienceMu) || ~(sn.impatienceMu(ist, r) > 0)
    return  % reneging declared with no law at all: nothing to name
end
msg = sprintf(['The patience of this class is %s, not a Markovian law (the patience must be a ' ...
    'Markovian law: Exp, Erlang, HyperExp, Coxian, APH or PH).'], ProcessType.toText(sn.impatienceType(ist, r)));
end
