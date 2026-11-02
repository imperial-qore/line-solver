function na = infer_smp_nelson_aalen(from, to, dur, varargin)
% NA = INFER_SMP_NELSON_AALEN(FROM, TO, DUR, ...)
%
% Nelson-Aalen estimate of the cumulative transition intensity
% A~_ij(t) = int_0^t a~_ij(s) ds of every observed transition, on the clock
% reset at each jump, from the sojourn data of INFER_SMP (TO = 0 for a censored
% sojourn). The risk set at t of transition i->j is the number of sojourns in i
% of duration at least t, so this is the nonparametric benchmark of the
% 'intensity' approach (Asanjarani et al., Sec. 4).
%
% OPTION 'nstates' sets E (default max(FROM, TO)).
%
% NA is a struct array, one entry per observed transition, with fields
%   from, to   the transition
%   time       the distinct event times of i->j, ascending
%   A          the estimate at those times (a right-continuous step function)
%   var        its Greenwood-type variance sum d/Y^2
%
% See also INFER_SMP, INFER_SMP_HAZARD.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

E = [];
for k = 1:2:numel(varargin)
    if strcmpi(varargin{k}, 'nstates') && k + 1 <= numel(varargin)
        E = varargin{k+1};
    else
        line_error(mfilename, sprintf('unknown or valueless option %s', char(varargin{k})));
    end
end
from = from(:); to = to(:); dur = dur(:);
if numel(to) ~= numel(from) || numel(dur) ~= numel(from) || isempty(from)
    line_error(mfilename, 'FROM, TO and DUR must be nonempty and of equal length.');
end
if any(~isfinite(dur) | dur <= 0) || any(from < 1) || any(to < 0) || any(to == from)
    line_error(mfilename, 'Invalid sojourn data: see INFER_SMP for the coding.');
end
if isempty(E)
    E = max([from; to]);
end
na = struct('from', {}, 'to', {}, 'time', {}, 'A', {}, 'var', {});
for i = 1:E
    rows = from == i;
    ti = dur(rows);
    di = to(rows);
    for j = unique(di(di > 0)).'
        tev = unique(ti(di == j));
        A = zeros(numel(tev), 1);
        V = zeros(numel(tev), 1);
        a = 0; v = 0;
        for k = 1:numel(tev)
            d = nnz(ti == tev(k) & di == j);
            Y = nnz(ti >= tev(k));
            a = a + d / Y;
            v = v + d / Y^2;
            A(k) = a; V(k) = v;
        end
        n = numel(na) + 1;
        na(n).from = i; na(n).to = j;
        na(n).time = tev; na(n).A = A; na(n).var = V;
    end
end
end
