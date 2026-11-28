function [shape, scale, meanOrb, varOrb] = qsys_mg11_retrial_ht(lambda, mu, cs, nu, policy)
% [SHAPE, SCALE, MEANORB, VARORB] = QSYS_MG11_RETRIAL_HT(LAMBDA, MU, CS, NU, POLICY)
%
% Heavy-traffic approximation of the orbit size of the M/G/1/1 retrial
% queue (service rate MU, squared coefficient of variation CS^2, retrial
% rate NU): the number in orbit is approximately Gamma(SHAPE, SCALE).
%
% POLICY = RetrialPolicy.LINEAR (default). Falin (Falin and Templeton 1997,
% Sec. 3.7; Phung-Duc 2019, Sec. 3.1): as rho -> 1, (1-rho)*Norb converges in
% distribution to a Gamma law with scale lambda^2*b2/2 and shape
% 1 + 2/(NU*lambda*b2), b2 the second moment of the service time. The
% approximation used here keeps that scale over (1-rho) and takes the
% shape 1 + 2*rho/(NU*lambda*b2), which has the same limit and reproduces
% the exact mean of qsys_mg11_retrial at every rho < 1.
%
% POLICY = RetrialPolicy.CONSTANT. The number in system at departures is a
% reflected random walk whose drift rho - NU/(lambda+NU) tends to 0, so the
% scaled orbit size tends to an exponential law: SHAPE = 1 and SCALE equal
% to the exact mean orbit size.
%
% OUTPUT:
%   shape, scale : Gamma parameters (mean shape*scale, variance shape*scale^2)
%   meanOrb      : shape*scale
%   varOrb       : shape*scale^2
%
% REFERENCES:
%   G. I. Falin and J. G. C. Templeton, Retrial Queues, Chapman & Hall, 1997.
%   T. Phung-Duc, Retrial queueing models: a survey on theory and
%   applications, arXiv:1906.09560, 2019.

if nargin < 5 || isempty(policy)
    policy = RetrialPolicy.LINEAR;
end
[~, Norb] = qsys_mg11_retrial(lambda, mu, cs, nu, policy); % validates and checks stability
rho = lambda / mu;
b2 = (1 + cs^2) / mu^2;
switch policy
    case RetrialPolicy.LINEAR
        scale = lambda^2 * b2 / (2 * (1 - rho));
        shape = 1 + 2 * rho / (nu * lambda * b2);
    case RetrialPolicy.CONSTANT
        shape = 1;
        scale = Norb;
end
meanOrb = shape * scale;
varOrb = shape * scale^2;
end
