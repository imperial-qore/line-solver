function [W, Wq, U, Q] = qsys_mg1_vacation(lambda, mu, cs, EV, varargin)
% QSYS_MG1_VACATION - M/G/1 (and M^X/G/1) exhaustive service with server vacations
%
% [W, Wq, U, Q] = QSYS_MG1_VACATION(LAMBDA, MU, CS, EV, EV2)
% [W, Wq, U, Q] = QSYS_MG1_VACATION(LAMBDA, MU, CS, VDIST)
% [W, Wq, U, Q] = QSYS_MG1_VACATION(..., 'policy', 'single', 'lst', VLST)
% [W, Wq, U, Q] = QSYS_MG1_VACATION(..., 'E_X', E_X, 'E_X2', E_X2)
%
% FCFS single-server queue with Poisson arrivals, general service (rate MU,
% coefficient of variation CS, as in QSYS_MG1) and exhaustive service: the
% server works until the system is empty and then leaves for a vacation V.
%
% Vacation policy ('policy'):
%   'multiple' (default) - a server returning to an empty system takes another
%                          vacation (Haverkort 1998, eq. 5.38 and 5.41):
%       Wq = E[V^2]/(2E[V]) + Wq(M^X/G/1)
%   'single'             - a server returning to an empty system idles until
%                          the next arrival (Haverkort 1998, eq. 5.39):
%       Wq = lambda E[V^2] / (2 (V*(lambda) + lambda E[V])) + Wq(M^X/G/1)
%     where V*(lambda) = E[exp(-lambda V)] is the vacation LST at the BATCH
%     arrival rate. Give it with 'lst', or pass the vacation as a Distribution
%     VDIST, whose evalLST supplies it.
%
% Batch arrivals ('E_X', 'E_X2'): LAMBDA is then the BATCH rate and each batch
% brings X jobs with mean E_X and second raw moment E_X2 (default 1, 1: single
% arrivals). Wq(M^X/G/1) is the arbitrary-job wait of QSYS_MXG1, which includes
% the delay behind earlier members of the job's own batch. The single-vacation
% batch result follows by treating each batch as one customer whose service is
% the batch work, since the server's vacation and idle decisions only see batch
% epochs, and adding the within-batch delay.
%
% Inputs:
%   LAMBDA - (batch) arrival rate
%   MU     - service rate of a job, E[S] = 1/MU
%   CS     - coefficient of variation of the service time, E[S^2] = (1+CS^2)/MU^2
%   EV,EV2 - first two raw moments of the vacation time (EV > 0)
%   VDIST  - vacation Distribution, in place of EV and EV2
%
% Outputs:
%   W  - mean response time of an arbitrary job (Wq + 1/MU)
%   Wq - mean waiting time of an arbitrary job, residual vacation included
%   U  - fraction of time the server is serving, rho = LAMBDA*E_X/MU
%   Q  - mean number of jobs in the system (Little's law)
%
% Reference: B. R. Haverkort, Performance of Computer Communication Systems:
% A Model-Based Approach, Wiley, 1998, Section 5.5.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

Vdist = [];
if isa(EV, 'Distribution')
    Vdist = EV;
    EV = Vdist.getMean();
    EV2 = Vdist.getVar() + EV^2;
    opts = varargin;
else
    if isempty(varargin) || ~isnumeric(varargin{1})
        line_error('LINE:input:Argument', mfilename, 'qsys_mg1_vacation needs the second moment EV2 of the vacation time after EV, or a vacation Distribution in place of EV');
    end
    EV2 = varargin{1};
    opts = varargin(2:end);
end

policy = 'multiple';
vlst = [];
E_X = 1;
E_X2 = 1;
if mod(numel(opts), 2) ~= 0
    line_error('LINE:input:Argument', mfilename, 'options must be name-value pairs');
end
for i = 1:2:numel(opts)
    switch lower(opts{i})
        case 'policy'
            policy = lower(opts{i+1});
        case 'lst'
            vlst = opts{i+1};
        case 'e_x'
            E_X = opts{i+1};
        case 'e_x2'
            E_X2 = opts{i+1};
        otherwise
            line_error('LINE:input:Argument', mfilename, sprintf('unknown option ''%s''; use ''policy'', ''lst'', ''E_X'' or ''E_X2''', opts{i}));
    end
end

if ~(EV > 0) || ~isfinite(EV) || ~(EV2 >= EV^2 * (1 - 1e-12)) || ~isfinite(EV2)
    line_error('LINE:input:Argument', mfilename, 'qsys_mg1_vacation needs a vacation with 0 < E[V] < Inf and E[V]^2 <= E[V^2] < Inf');
end

% M^X/G/1 part (validates lambda, mu, cs and the batch moments, and stability)
[~, WqBase] = qsys_mxg1(lambda, mu, cs, E_X, E_X2);

switch policy
    case 'multiple'
        Wvac = EV2 / (2 * EV);
    case 'single'
        if isempty(vlst)
            if isempty(Vdist)
                line_error('LINE:input:Argument', mfilename, ['the single-vacation policy needs the vacation LST at the arrival rate, ' ...
                    'V*(lambda) = E[exp(-lambda V)]: pass ''lst'', or the vacation as a Distribution']);
            end
            vlst = Vdist.evalLST(lambda);
        elseif isa(vlst, 'function_handle')
            vlst = vlst(lambda);
        end
        if ~(vlst >= 0 && vlst < 1)
            line_error('LINE:input:Argument', mfilename, 'the vacation LST at lambda must lie in [0,1) for a vacation with E[V] > 0');
        end
        Wvac = lambda * EV2 / (2 * (vlst + lambda * EV));
    otherwise
        line_error('LINE:input:Argument', mfilename, sprintf('unknown vacation policy ''%s''; use ''multiple'' or ''single''', policy));
end

Wq = WqBase + Wvac;
W = Wq + 1 / mu;
U = lambda * E_X / mu;
Q = lambda * E_X * W;
end
