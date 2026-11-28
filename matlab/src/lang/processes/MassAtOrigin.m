classdef MassAtOrigin < ContinuousDistribution
    % MassAtOrigin A distribution with an atom of probability at zero
    %
    % MassAtOrigin(DIST, P0) is the law that is zero with probability P0 and
    % otherwise distributed as DIST,
    %
    %   F(t) = P0 + (1 - P0) * G(t),   t >= 0,
    %
    % where G is the CDF of DIST. In reliability it models a unit that fails on
    % demand with probability P0 (a switch that does not close, a standby that
    % does not start) and otherwise fails after a lifetime G; as a service time
    % it models a fraction P0 of jobs that need no work. See K. S. Trivedi,
    % A. Bobbio, "Reliability and Availability Engineering", Cambridge Univ.
    % Press, 2017, Sec. 3.2.10.
    %
    % @brief Mixture of an atom at zero and a nonnegative distribution
    %
    % Moments: E[X^k] = (1 - P0) * E[Y^k], Y ~ DIST, for k >= 1.
    % LST: L(s) = P0 + (1 - P0) * L_Y(s).
    %
    % Analytical solvers read it as a general (non-Markovian) law through its
    % mean and SCV, the same route as a Gamma or a Weibull; the simulators
    % sample it exactly.
    %
    % Example:
    % @code
    % lifetime = MassAtOrigin(Exp(0.01), 0.05);  % 5% fail on demand
    % R = 1 - lifetime.evalCDF(100);             % reliability at t = 100
    % @endcode
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods
        function self = MassAtOrigin(dist, p0)
            % MASSATORIGIN Create a distribution with an atom P0 at zero
            %
            % @param dist Continuous distribution on [0,Inf) used with probability 1-P0
            % @param p0 Probability of the atom at zero, in [0,1)
            self@ContinuousDistribution('MassAtOrigin',2,[0,Inf]);
            if ~isa(dist, 'Distribution') || ~dist.isContinuous()
                line_error(mfilename,'the first argument must be a continuous distribution');
            end
            if isa(dist, 'Defective')
                line_error(mfilename,'nest MassAtOrigin inside Defective, not the other way round');
            end
            if ~(p0 >= 0 && p0 < 1)
                line_error(mfilename,'p0 must lie in [0,1)');
            end
            if dist.support(1) < 0
                line_error(mfilename,'the distribution must be supported on [0,Inf)');
            end
            setParam(self, 1, 'p0', p0);
            setParam(self, 2, 'dist', dist);
            self.support = [0, dist.support(2)];
        end

        function d = getInner(self)
            % D = GETINNER() The distribution used with probability 1-P0
            d = self.getParam(2).paramValue;
        end

        function p0 = getP0(self)
            % P0 = GETP0() The probability of the atom at zero
            p0 = self.getParam(1).paramValue;
        end

        function ex = getMean(self)
            % EX = GETMEAN()
            ex = (1 - self.getP0()) * self.getInner().getMean();
        end

        function SCV = getSCV(self)
            % SCV = GETSCV()
            % From E[X^2] = (1-P0)(1+SCV_Y) E[Y]^2:
            %     SCV = (1 + SCV_Y)/(1 - P0) - 1
            q = 1 - self.getP0();
            SCV = (1 + self.getInner().getSCV()) / q - 1;
        end

        function X = sample(self, n)
            % X = SAMPLE(N)
            if nargin<2
                n = 1;
            end
            X = self.getInner().sample(n);
            X = X(:);
            X(rand(n,1) < self.getP0()) = 0;
        end

        function Ft = evalCDF(self,t)
            % FT = EVALCDF(SELF,T)
            p0 = self.getP0();
            Ft = p0 + (1 - p0) * self.getInner().evalCDF(t);
            Ft(t < 0) = 0;
        end

        function L = evalLST(self, s)
            % L = EVALLST(S)
            p0 = self.getP0();
            Li = self.getInner().evalLST(s);
            Li(s == 0) = 1;  % exact total mass; numerical inner transforms drift at 0
            L = p0 + (1 - p0) * Li;
        end

        function proc = getProcess(self)
            % PROC = GETPROCESS()
            % Raw parameters {P0, inner process}, not a (D0,D1) pair
            proc = {self.getP0(), self.getInner().getProcess()};
        end
    end
end
