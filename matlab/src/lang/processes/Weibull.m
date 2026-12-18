classdef Weibull < ContinuousDistribution
    % Weibull Distribution for reliability and failure time modeling
    %
    % Weibull represents the Weibull distribution with shape and scale parameters.
    % This distribution is widely used in reliability engineering and survival
    % analysis for modeling failure times, life distributions, and extreme value
    % phenomena. It can model increasing, decreasing, or constant hazard rates.
    %
    % @brief Weibull distribution for reliability and failure time analysis
    %
    % Key characteristics:
    % - Two parameters: scale (alpha) and shape (r)
    % - Mean = alpha * Γ(1 + 1/r) where Γ is the gamma function
    % - Flexible hazard rate behavior based on shape parameter
    % - Support: (0, ∞)
    % - Includes exponential (r=1) as special case
    %
    % Hazard rate behavior:
    % - r < 1: Decreasing failure rate (infant mortality)
    % - r = 1: Constant failure rate (exponential, random failures)  
    % - r > 1: Increasing failure rate (wear-out failures)
    %
    % The Weibull distribution is used for:
    % - Reliability and survival analysis
    % - Failure time modeling
    % - Lifetime data analysis
    % - Wind speed modeling
    % - Service time distributions with varying hazard rates
    %
    % Example:
    % @code
    % failure_dist = Weibull(2.0, 1000);  % Scale=1000, Shape=2 (wear-out)
    % reliability_time = failure_dist.sample(100);
    % @endcode
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.
    
    methods
        function self = Weibull(shape, scale)
            % WEIBULL Create a Weibull distribution instance
            %
            % @brief Creates a Weibull distribution with specified shape and scale
            % @param shape Shape parameter r (must be positive)
            % @param scale Scale parameter alpha (must be positive)  
            % @return self Weibull distribution instance
            self@ContinuousDistribution('Weibull',2,[0,Inf]);
            if shape < 0
                line_error(mfilename,'shape parameter must be >= 0.0');
            end
            setParam(self, 1, 'alpha', scale);
            setParam(self, 2, 'r', shape);
        end
        
        function ex = getMean(self)
            % EX = GETMEAN()
            
            % Get distribution mean
            alpha = self.getParam(1).paramValue;
            r = self.getParam(2).paramValue;
            ex = alpha * gamma(1+1/r);
        end
        
        function SCV = getSCV(self)
            % SCV = GETSCV()
            
            % Get distribution squared coefficient of variation (SCV = variance / mean^2)
            alpha = self.getParam(1).paramValue;
            r = self.getParam(2).paramValue;
            VAR = alpha^2*(gamma(1+2/r)-(gamma(1+1/r))^2);
            ex = alpha * gamma(1+1/r);
            SCV = VAR / ex^2;
        end
        
        function X = sample(self, n)
            % X = SAMPLE(N)
            
            % Get n samples from the distribution
            if nargin<2 %~exist('n','var'), 
                n = 1; 
            end
            alpha = self.getParam(1).paramValue;
            r = self.getParam(2).paramValue;
            X = wblrnd(alpha,r,n,1);
        end
        
        function Ft = evalCDF(self,t)
            % FT = EVALCDF(SELF,T)
            
            % Evaluate the cumulative distribution function at t
            % AT T            
            alpha = self.getParam(1).paramValue;
            r = self.getParam(2).paramValue;
            Ft = wblcdf(t,alpha,r);
        end
        
        function L = evalLST(self, s)
            % L = EVALST(S)
            % Evaluate the Laplace-Stieltjes transform of the distribution function at s
            %
            % A*(s) = E[exp(-sX)] has no closed form for the Weibull. With
            % y = (x/alpha)^r ~ Exp(1) and y = exp(t),
            %
            %     A*(s) = int_R exp(t - exp(t) - c exp(t/r)) dt,   c = s*alpha,
            %
            % an integrand that is smooth and bounded on the whole line for
            % every shape r (the density's singularity at 0 for r < 1 is gone),
            % decays like exp(t) to the left and doubly exponentially to the
            % right. The window [tlo, thi] drops less than 1e-17 relative:
            % tlo = -40 - r*max(0, log|c|) (the left tail is below exp(tlo),
            % and A*(s) >= |c|^-r/e), thi = log(745) where exp(-exp(t))
            % underflows, lowered to r*log(745/Re(c)) where exp(-c exp(t/r))
            % does. Adaptive Gauss-Kronrod at RelTol 1e-12 (AbsTol at the
            % underflow floor, as Pareto.evalLST), checked against mpmath at 20
            % digits to 1.2e-15 over shapes 0.3..5, scales 0.5..3, s 1e-3..1e3.
            % A complex s with Re(s) >= 0 is admitted, elementwise for an array.
            % This replaced a 1000-point right-endpoint rectangle sum truncated
            % at alpha*(-log(1e-10))^(1/r), which was biased low (2.3% at r = 1,
            % s = alpha = 1, and wrong by 71% at r = 0.5).

            alpha = self.getParam(1).paramValue; % scale parameter
            r = self.getParam(2).paramValue; % shape parameter

            L = zeros(size(s));
            for i = 1:numel(s)
                si = s(i);
                if si == 0
                    L(i) = 1; % A*(0) = 1 exactly; skip the quadrature
                else
                    c = si * alpha;
                    tlo = -40 - r * max(0, log(abs(c)));
                    thi = log(745);
                    if real(c) > 0
                        thi = min(thi, r * log(745 / real(c)));
                    end
                    g = @(t) exp(t - exp(t) - c .* exp(t ./ r));
                    L(i) = integral(g, tlo, thi, 'RelTol', 1e-12, 'AbsTol', realmin);
                end
            end
        end
        
        function proc = getProcess(self)
            % PROC = GETPROCESS()

            % Get process representation with actual distribution parameters
            % Returns {shape (r), scale (alpha)} for Weibull distribution
            proc = {self.getParam(2).paramValue, self.getParam(1).paramValue};
        end
    end
    
    methods (Static)
        function pa = fitMeanAndSCV(MEAN, SCV)
            % PA = FITMEANANDSCV(MEAN, SCV)
            
            % Fit distribution with given mean and squared coefficient of variation (SCV=variance/mean^2)
            c = sqrt(SCV);
            r = c^(-1.086); % Justus approximation (1976)
            alpha = MEAN / gamma(1+1/r);
            pa = Weibull(r,alpha);
        end
    end
    
end
