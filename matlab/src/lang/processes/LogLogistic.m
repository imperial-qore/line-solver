classdef LogLogistic < ContinuousDistribution
    % LogLogistic Log-logistic distribution for lifetimes and service times
    %
    % LogLogistic represents the log-logistic (Fisk) distribution with scale
    % alpha and shape beta, whose cumulative distribution function is
    %
    %   F(t) = 1 / (1 + (t/alpha)^(-beta)),   t >= 0.
    %
    % Its hazard rate h(t) = (beta/alpha)(t/alpha)^(beta-1) / (1 + (t/alpha)^beta)
    % is decreasing for beta <= 1 and rises then falls (unimodal) for beta > 1,
    % a shape the Weibull and Gamma families cannot produce. It is used in
    % reliability engineering for failure laws with an early peak of the
    % failure rate, see K. S. Trivedi, A. Bobbio, "Reliability and Availability
    % Engineering", Cambridge Univ. Press, 2017, Sec. 3.2.7.
    %
    % @brief Log-logistic distribution with scale alpha and shape beta
    %
    % Key characteristics:
    % - Two parameters: shape beta > 0 and scale alpha > 0 (the median)
    % - Moment k exists only for k < beta:
    %       E[X^k] = alpha^k * b_k / sin(b_k),  b_k = k*pi/beta
    % - Mean finite for beta > 1, variance finite for beta > 2
    % - SCV = tan(b)/b - 1 with b = pi/beta
    % - Heavy (power-law) tail: 1 - F(t) ~ (t/alpha)^(-beta)
    %
    % Example:
    % @code
    % lifetime = LogLogistic(3.0, 100);  % shape 3, scale (median) 100
    % R = 1 - lifetime.evalCDF(50);      % reliability at t = 50
    % @endcode
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods
        function self = LogLogistic(shape, scale)
            % LOGLOGISTIC Create a log-logistic distribution instance
            %
            % @brief Creates a log-logistic distribution with given shape and scale
            % @param shape Shape parameter beta (must be positive)
            % @param scale Scale parameter alpha, the median (must be positive)
            % @return self LogLogistic distribution instance
            self@ContinuousDistribution('LogLogistic',2,[0,Inf]);
            if ~(shape > 0)
                line_error(mfilename,'shape parameter must be > 0.0');
            end
            if ~(scale > 0)
                line_error(mfilename,'scale parameter must be > 0.0');
            end
            setParam(self, 1, 'alpha', scale);
            setParam(self, 2, 'beta', shape);
        end

        function mk = getMoment(self, k)
            % MK = GETMOMENT(K)
            %
            % Raw moment E[X^k], Inf when k >= beta (the moment diverges).
            alpha = self.getParam(1).paramValue;
            beta = self.getParam(2).paramValue;
            if k == 0
                mk = 1;
            elseif k >= beta
                mk = Inf;
            else
                b = k*pi/beta;
                mk = alpha^k * b / sin(b);
            end
        end

        function ex = getMean(self)
            % EX = GETMEAN()
            % Get distribution mean, Inf when beta <= 1
            ex = self.getMoment(1);
        end

        function SCV = getSCV(self)
            % SCV = GETSCV()
            % Squared coefficient of variation tan(b)/b - 1, b = pi/beta.
            % Inf when beta <= 2, i.e. when the variance diverges.
            beta = self.getParam(2).paramValue;
            if beta <= 2
                SCV = Inf;
            else
                b = pi/beta;
                SCV = tan(b)/b - 1;
            end
        end

        function X = sample(self, n)
            % X = SAMPLE(N)
            % Inverse-CDF sampling, X = alpha*(U/(1-U))^(1/beta)
            if nargin<2
                n = 1;
            end
            alpha = self.getParam(1).paramValue;
            beta = self.getParam(2).paramValue;
            U = rand(n,1);
            X = alpha * (U./(1-U)).^(1/beta);
        end

        function Ft = evalCDF(self,t)
            % FT = EVALCDF(SELF,T)
            % Evaluate the cumulative distribution function at t
            alpha = self.getParam(1).paramValue;
            beta = self.getParam(2).paramValue;
            z = (max(t,0)/alpha).^beta;
            Ft = z ./ (1 + z);
            Ft(isinf(z)) = 1;
        end

        function ft = evalPDF(self,t)
            % FT = EVALPDF(SELF,T)
            % Evaluate the probability density function at t
            alpha = self.getParam(1).paramValue;
            beta = self.getParam(2).paramValue;
            x = max(t,0)/alpha;
            ft = (beta/alpha) * x.^(beta-1) ./ (1 + x.^beta).^2;
            ft(t < 0) = 0;
        end

        function L = evalLST(self, s)
            % L = EVALLST(S)
            % Evaluate the Laplace-Stieltjes transform E[exp(-sX)] at s.
            %
            % No closed form exists. Substituting the quantile x = Q(u) =
            % alpha*(u/(1-u))^(1/beta) maps the transform onto the unit interval,
            %     L(s) = int_0^1 exp(-s*Q(u)) du,
            % whose integrand is bounded by 1 and decays to 0 at u = 1, so the
            % adaptive quadrature needs no truncation of the power-law tail and
            % L(0) = 1 exactly.
            alpha = self.getParam(1).paramValue;
            beta = self.getParam(2).paramValue;
            L = zeros(size(s));
            for i = 1:numel(s)
                si = s(i);
                if si == 0
                    L(i) = 1;
                else
                    g = @(u) exp(-si .* alpha .* (u./max(1-u, realmin)).^(1/beta));
                    L(i) = integral(g, 0, 1, 'RelTol', 1e-12, 'AbsTol', 1e-15);
                end
            end
        end

        function proc = getProcess(self)
            % PROC = GETPROCESS()
            % Returns the raw parameters {shape (beta), scale (alpha)}, the same
            % order as Weibull.getProcess, not a (D0,D1) pair
            proc = {self.getParam(2).paramValue, self.getParam(1).paramValue};
        end
    end

    methods (Static)
        function pa = fitMeanAndSCV(MEAN, SCV)
            % PA = FITMEANANDSCV(MEAN, SCV)
            %
            % Fit shape and scale to a mean and an SCV. The SCV is
            % tan(b)/b - 1 with b = pi/beta, which rises monotonically from 0 to
            % Inf as b goes from 0 to pi/2, so the shape is found by a bracketed
            % root search and the scale then follows from the mean,
            % alpha = MEAN*sin(b)/b. Every positive SCV is reachable.
            if ~(MEAN > 0) || ~(SCV > 0) || ~isfinite(SCV)
                line_error(mfilename,'fitMeanAndSCV requires a positive mean and a positive finite SCV');
            end
            f = @(b) tan(b)./b - 1 - SCV;
            hi = pi/2*(1 - eps);
            lo = 1e-8;
            b = fzero(f, [lo, hi]);
            shape = pi/b;
            scale = MEAN * sin(b) / b;
            pa = LogLogistic(shape, scale);
        end
    end

end
