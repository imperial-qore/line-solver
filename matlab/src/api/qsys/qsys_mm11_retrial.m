function [P0, P1, N, Norb] = qsys_mm11_retrial(lambda, mu, nu, policy, nmax)
% [P0, P1, N, NORB] = QSYS_MM11_RETRIAL(LAMBDA, MU, NU, POLICY, NMAX)
%
% Exact stationary distribution of the M/M/1/1 retrial queue: Poisson
% arrivals of rate LAMBDA, one exponential server of rate MU, no waiting
% room, and exponential retrials from an unbounded orbit.
%
% P0(n+1) is the probability that the server is idle with n customers in
% orbit, P1(n+1) that it is busy with n in orbit, for n = 0..NMAX (default:
% the smallest NMAX leaving a tail mass below 1e-12). N and NORB are the
% exact means (not truncated).
%
% POLICY = RetrialPolicy.LINEAR (default): the orbit retries at rate n*NU.
% With rho = LAMBDA/MU and a = LAMBDA/NU (Falin and Templeton 1997, Sec. 1.2),
%   sum_n P0(n+1) z^n = (1-rho)^(a+1) (1-rho*z)^(-a),
%   sum_n P1(n+1) z^n = rho (1-rho)^(a+1) (1-rho*z)^(-a-1),
% so given the server state the orbit size is negative binomial.
%
% POLICY = RetrialPolicy.CONSTANT: the orbit retries at rate NU when it is
% not empty. The cut between levels n and n+1 gives LAMBDA*P1(n+1) =
% NU*P0(n+2), and with the balance of (0,n) the levels decay geometrically
% with ratio r = LAMBDA*(LAMBDA+NU)/(MU*NU) (Fayolle 1986):
%   P1(n+1) = rho r^n P0(1),  n >= 0,
%   P0(n+1) = LAMBDA/(LAMBDA+NU) r^n P0(1),  n >= 1,
% stable iff r < 1, i.e. rho < NU/(LAMBDA+NU).
%
% REFERENCES:
%   G. I. Falin and J. G. C. Templeton, Retrial Queues, Chapman & Hall, 1997.
%   G. Fayolle, A simple telephone exchange with delayed feedbacks, in
%   Teletraffic Analysis and Computer Performance Evaluation, 1986.
%   T. Phung-Duc, Retrial queueing models: a survey on theory and
%   applications, arXiv:1906.09560, 2019.

if nargin < 4 || isempty(policy)
    policy = RetrialPolicy.LINEAR;
end
if nargin < 5
    nmax = [];
end
if lambda <= 0 || mu <= 0 || nu <= 0
    line_error(mfilename, 'Rates must be positive.');
end
rho = lambda / mu;
tailTol = 1e-12;
switch policy
    case RetrialPolicy.LINEAR
        if rho >= 1
            line_error('LINE:input:Unstable', mfilename, sprintf('unstable retrial queue: rho = %g >= 1', rho));
        end
        a = lambda / nu;
        Norb = rho^2 / (1 - rho) + lambda * rho / (nu * (1 - rho)); % b2 = 2/mu^2 in qsys_mg11_retrial
        c0 = (1 - rho)^(a + 1);
        P0 = c0; P1 = rho * c0;
        t0 = 1; t1 = 1; n = 0; mass = P0 + P1;
        while (isempty(nmax) && 1 - mass > tailTol) || (~isempty(nmax) && n < nmax)
            n = n + 1;
            t0 = t0 * rho * (a + n - 1) / n;
            t1 = t1 * rho * (a + n) / n;
            P0(end+1) = c0 * t0; %#ok<AGROW>
            P1(end+1) = rho * c0 * t1; %#ok<AGROW>
            mass = mass + P0(end) + P1(end);
            if n > 1e7
                line_error(mfilename, 'Orbit distribution did not reach the tail tolerance within 1e7 levels.');
            end
        end
    case RetrialPolicy.CONSTANT
        r = lambda * (lambda + nu) / (mu * nu);
        if r >= 1
            line_error('LINE:input:Unstable', mfilename, sprintf( ...
                'unstable retrial queue: lambda*(lambda+nu)/(mu*nu) = %g >= 1', r));
        end
        g = lambda / (lambda + nu);
        p00 = 1 / (1 + g * r / (1 - r) + rho / (1 - r));
        if isempty(nmax)
            if r > 0
                nmax = max(0, ceil(log(tailTol * (1 - r)) / log(r)));
            else
                nmax = 0;
            end
        end
        n = 0:nmax;
        P1 = rho * r.^n * p00;
        P0 = g * r.^n * p00;
        P0(1) = p00;
        % E[orbit] = sum_n n (P0+P1) = (g + rho) p00 r/(1-r)^2
        Norb = (g + rho) * p00 * r / (1 - r)^2;
    otherwise
        line_error(mfilename, sprintf('Unknown retrial policy %d.', policy));
end
N = Norb + rho;
end
