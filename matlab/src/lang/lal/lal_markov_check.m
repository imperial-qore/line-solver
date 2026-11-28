function kind = lal_markov_check(dist, where)
% KIND = LAL_MARKOV_CHECK(DIST, WHERE) classify one law for LAL
%
% MATLAB port of line_solver.lal.markov.classify / check_markovian. LAL
% captures the MARKOVIAN models LINE can declare, and nothing else. KIND is
% 'timed' (Exp, Erlang, HyperExp, PH, APH, Coxian, Cox2, MAP, MMPP2,
% MarkedMAP with its MPH and BMAP subclasses, MarkedMMPP), 'immediate'
% (Immediate) or 'disabled' (Disabled). Any other law raises
% LINE:unsupported:NonMarkovian naming the law and, when given, the place
% WHERE it was declared.
%
% The accepted set is EXPLICIT and deliberately narrower than
% ProcessType.isMarkovian, which also admits ME/CME and RAP
% (matrix-exponential laws with no CTMC representation in general), DMAP
% and MMDP (discrete time) and the time-inhomogeneous marked schedules; all
% of them are refused here even though ME, RAP and MMDP subclass Markovian.
% Classification reads the DECLARED distribution object, never sn.proc,
% which stores an Erlang fit of Gamma, Weibull, Lognormal, Pareto and
% Uniform that a matrix-based test would wrongly pass.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2, where = ''; end
if isa(dist, 'Immediate')
    kind = 'immediate';
    return
end
if isa(dist, 'Disabled')
    kind = 'disabled';
    return
end
refusedMarkovian = {'ME', 'RAP', 'DMAP', 'MMDP'};
accepted = {'Exp', 'Erlang', 'HyperExp', 'PH', 'APH', 'Coxian', 'Cox2', 'MAP', 'MMPP2', ...
    'MarkedMAP', 'MarkedMMPP'};
if ~any(cellfun(@(c) isa(dist, c), refusedMarkovian)) && any(cellfun(@(c) isa(dist, c), accepted))
    kind = 'timed';
    return
end
place = '';
if ~isempty(where)
    place = [' at ' where];
end
error('LINE:unsupported:NonMarkovian', ['LAL admits only Markovian specifications; %s%s is not Markovian ' ...
    '(accepted: Exp, Erlang, HyperExp, PH, APH, Coxian, Cox2, MAP, MMPP, MMPP2, BMAP, ' ...
    'MMAP, MarkedMMPP, MPH, Immediate, Disabled).'], class(dist), place);
end
