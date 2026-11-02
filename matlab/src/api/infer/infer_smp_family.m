function varargout = infer_smp_family(family, mode, varargin)
% VARARGOUT = INFER_SMP_FAMILY(FAMILY, MODE, ...)
%
% The parametric families INFER_SMP fits, in one place so that the estimator,
% the hazard conversions and the Environment builder read one parameterization.
% Every family is fitted in UNCONSTRAINED coordinates THETA:
%   'exp'        THETA = log(rate)                    Exp(rate)
%   'weibull'    THETA = [log(shape), log(scale)]     Weibull(shape, scale)
%   'gamma'      THETA = [log(shape), log(scale)]     Gamma(shape, scale)
%   'lognormal'  THETA = [mu, log(sigma)]             Lognormal(mu, sigma)
%
% Modes:
%   N = INFER_SMP_FAMILY(F, 'npar')                number of parameters
%   [LOGF, LOGS] = INFER_SMP_FAMILY(F, 'logfs', THETA, T, ETA)
%        log density and log survival at T under the proportional-hazards
%        factor exp(ETA) (ETA a scalar or one per instant, 0 for the baseline):
%        H(t) = H0(t) exp(ETA), log h = log h0 + ETA, log f = log h - H. The
%        survival of 'gamma' and 'lognormal' is floored at 1e-300 before the
%        log, so a censored time far in the tail costs a large finite penalty.
%   P = INFER_SMP_FAMILY(F, 'natural', THETA)      natural parameters
%   THETA = INFER_SMP_FAMILY(F, 'theta0', TEV, TEXP)
%        starting point from the event times TEV and the total exposure TEXP
%   D = INFER_SMP_FAMILY(F, 'dist', THETA, ETA)
%        the LINE distribution of the law with hazard h0(t) exp(ETA). Only
%        'exp' and 'weibull' are closed under a proportional-hazards factor;
%        the other two are refused for ETA ~= 0.
%
% See also INFER_SMP.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

family = lower(char(family));
switch mode
    case 'npar'
        switch family
            case 'exp'
                varargout{1} = 1;
            case {'weibull', 'gamma', 'lognormal'}
                varargout{1} = 2;
            otherwise
                line_error(mfilename, sprintf(['Unknown family ''%s'': use ''exp'', ''weibull'', ' ...
                    '''gamma'' or ''lognormal''.'], family));
        end
    case 'logfs'
        [varargout{1}, varargout{2}] = logfs(family, varargin{:});
    case 'natural'
        th = varargin{1};
        switch family
            case 'exp'
                varargout{1} = exp(th(1));
            case {'weibull', 'gamma'}
                varargout{1} = [exp(th(1)), exp(th(2))];
            case 'lognormal'
                varargout{1} = [th(1), exp(th(2))];
        end
    case 'theta0'
        tev = varargin{1}(:);
        texp = varargin{2};
        d = numel(tev);
        switch family
            case 'exp'
                varargout{1} = log(d / texp);
            case {'weibull', 'gamma'}
                varargout{1} = [0; log(texp / d)];
            case 'lognormal'
                lt = log(tev);
                sg = 1;
                if d >= 2 && std(lt) > 0
                    sg = std(lt);
                end
                varargout{1} = [mean(lt); log(sg)];
        end
    case 'dist'
        th = varargin{1};
        eta = varargin{2};
        p = infer_smp_family(family, 'natural', th);
        switch family
            case 'exp'
                varargout{1} = Exp(p(1) * exp(eta));
            case 'weibull'
                varargout{1} = Weibull(p(1), p(2) * exp(-eta / p(1)));
            otherwise
                if eta ~= 0
                    line_error(mfilename, sprintf(['A ''%s'' law scaled by a proportional-hazards ' ...
                        'factor is not a ''%s'' law, so it has no LINE distribution: build the ' ...
                        'environment at the baseline (z = 0), or fit ''exp'' or ''weibull''.'], family, family));
                end
                if strcmp(family, 'gamma')
                    varargout{1} = Gamma(p(1), p(2));
                else
                    varargout{1} = Lognormal(p(1), p(2));
                end
        end
    otherwise
        line_error(mfilename, sprintf('Unknown mode ''%s''.', mode));
end
end

function [logf, logS] = logfs(family, th, t, eta)
t = t(:);
if nargin < 4 || isempty(eta)
    eta = 0;
end
eta = eta(:);
switch family
    case 'exp'
        lam = exp(th(1));
        logh0 = log(lam) * ones(size(t));
        H0 = lam * t;
    case 'weibull'
        k = exp(th(1)); s = exp(th(2));
        H0 = (t / s).^k;
        logh0 = log(k) - log(s) + (k - 1) * (log(t) - log(s));
    case 'gamma'
        a = exp(th(1)); b = exp(th(2));
        lf0 = (a - 1) * log(t) - t / b - gammaln(a) - a * log(b);
        lS0 = log(max(gammainc(t / b, a, 'upper'), 1e-300));
        H0 = -lS0;
        logh0 = lf0 - lS0;
    case 'lognormal'
        mu = th(1); sg = exp(th(2));
        z = (log(t) - mu) / sg;
        lf0 = -log(t) - log(sg) - 0.5 * log(2 * pi) - z.^2 / 2;
        lS0 = log(max(0.5 * erfc(z / sqrt(2)), 1e-300));
        H0 = -lS0;
        logh0 = lf0 - lS0;
end
H = H0 .* exp(eta);
logS = -H;
logf = logh0 + eta - H;
end
