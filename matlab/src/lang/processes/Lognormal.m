classdef Lognormal < ContinuousDistribution
    % The Lognormal statistical distribution
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.
    
    methods
        function self = Lognormal(mu, sigma)
            % SELF = LOGNORMAL(MU, SIGMA)
            
            % Constructs a Lognormal distribution with given mu and sigma
            % parameters
            self@ContinuousDistribution('Lognormal',2,[0,Inf]);
            if sigma < 0
                line_error(mfilename,'sigma parameter must be >= 0.0');
            end
            setParam(self, 1, 'mu', mu);
            setParam(self, 2, 'sigma', sigma);
        end
        
        function ex = getMean(self)
            % EX = GETMEAN()
            
            % Get distribution mean
            mu = self.getParam(1).paramValue;
            sigma = self.getParam(2).paramValue;
            ex =  exp(mu+sigma*sigma/2);
        end
        
        function SCV = getSCV(self)
            % SCV = GETSCV()
            
            % Get distribution squared coefficient of variation (SCV = variance / mean^2)
            mu = self.getParam(1).paramValue;
            sigma = self.getParam(2).paramValue;
            ex =  exp(mu+sigma*sigma/2);
            VAR = (exp(sigma*sigma)-1)*exp(2*mu+sigma*sigma);
            SCV = VAR / ex^2;
        end
        
        function X = sample(self, n)
            % X = SAMPLE(N)
            
            % Get n samples from the distribution
            if nargin<2 %~exist('n','var'), 
                n = 1; 
            end
            mu = self.getParam(1).paramValue;
            sigma = self.getParam(2).paramValue;
            X = lognrnd(mu,sigma,n,1);
        end
        
        function Ft = evalCDF(self,t)
            % FT = EVALCDF(SELF,T)
            
            % Evaluate the cumulative distribution function at t
            % AT T            
            mu = self.getParam(1).paramValue;
            sigma = self.getParam(2).paramValue;
            Ft = logncdf(t,mu,sigma);
        end
        
        function L = evalLST(self, s)
            % L = EVALST(S)
            % Evaluate the Laplace-Stieltjes transform of the distribution function at s
            %
            % A*(s) = E[exp(-sX)] has no closed form for the lognormal. With
            % X = exp(mu + sigma*z), z standard normal,
            %
            %     A*(s) = int_R phi(z) exp(-s exp(mu + sigma z)) dz,
            %
            % a smooth, bounded integrand. The window [-40, zhi] drops nothing
            % a double can hold: phi(-40) and phi(40) underflow, and zhi is
            % lowered to (log(745/Re(s)) - mu)/sigma, beyond which
            % exp(-s exp(mu + sigma z)) underflows; an empty window means the
            % transform itself is below the underflow floor. Adaptive
            % Gauss-Kronrod at RelTol 1e-12 (AbsTol at the underflow floor, as
            % Pareto.evalLST), checked against mpmath at 20 digits over
            % mu -1..1, sigma 0.25..2, s 1e-3..1e3. A complex s with Re(s) >= 0
            % is admitted, elementwise for an array. This replaced a 1000-point
            % right-endpoint rectangle sum truncated at exp(mu + 5 sigma), which
            % was biased low by the tail it dropped and by the O(dx) rule.

            mu = self.getParam(1).paramValue;
            sigma = self.getParam(2).paramValue;

            L = zeros(size(s));
            for i = 1:numel(s)
                si = s(i);
                if si == 0
                    L(i) = 1; % A*(0) = 1 exactly; skip the quadrature
                else
                    zlo = -40;
                    zhi = 40;
                    if real(si) > 0
                        zhi = min(zhi, (log(745 / real(si)) - mu) / sigma);
                    end
                    if zhi > zlo
                        g = @(z) exp(-z.^2 / 2 - si .* exp(mu + sigma .* z)) / sqrt(2 * pi);
                        L(i) = integral(g, zlo, zhi, 'RelTol', 1e-12, 'AbsTol', realmin);
                    end
                end
            end
        end
        
        function proc = getProcess(self)
            % PROC = GETPROCESS()

            % Get process representation with actual distribution parameters
            % Returns {mu, sigma} for lognormal distribution
            proc = {self.getParam(1).paramValue, self.getParam(2).paramValue};
        end
    end
    
    methods (Static)
        function pa = fitMeanAndSCV(MEAN, SCV)
            % PA = FITMEANANDSCV(MEAN, SCV)
            
            % Fit distribution with given mean and squared coefficient of variation (SCV=variance/mean^2)
            c = sqrt(SCV);
            mu = log(MEAN  / sqrt(c*c + 1));
            sigma = sqrt(log(c*c + 1));            
            pa = Lognormal(mu,sigma);
        end
    end
    
end
