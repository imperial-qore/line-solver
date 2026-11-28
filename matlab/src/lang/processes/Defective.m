classdef Defective < ContinuousDistribution
    % Defective A distribution with a probability mass at infinity
    %
    % Defective(DIST, PINF) is the law that is infinite with probability PINF
    % and otherwise distributed as DIST,
    %
    %   F(t) = (1 - PINF) * G(t),   lim_{t->Inf} F(t) = 1 - PINF < 1,
    %
    % where G is the CDF of DIST. In reliability it models a unit that never
    % fails with probability PINF (an immune fraction, a defect that is never
    % activated), see K. S. Trivedi, A. Bobbio, "Reliability and Availability
    % Engineering", Cambridge Univ. Press, 2017, Sec. 3.2.11.
    %
    % @brief Mixture of a nonnegative distribution and a mass at infinity
    %
    % The mean is Inf whenever PINF > 0, so a Defective law is not a valid
    % service or interarrival time: every solver refuses it in a Network. The
    % conditional moments given a finite value are those of DIST.
    %
    % Example:
    % @code
    % lifetime = Defective(Weibull(2, 1000), 0.3);  % 30% never fail
    % Rinf = 1 - lifetime.evalCDF(Inf);             % = 0.3
    % @endcode
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods
        function self = Defective(dist, pInf)
            % DEFECTIVE Create a distribution with a mass PINF at infinity
            %
            % @param dist Continuous distribution on [0,Inf) used with probability 1-PINF
            % @param pInf Probability of the mass at infinity, in [0,1)
            self@ContinuousDistribution('Defective',2,[0,Inf]);
            if ~isa(dist, 'Distribution') || ~dist.isContinuous()
                line_error(mfilename,'the first argument must be a continuous distribution');
            end
            if isa(dist, 'Defective')
                line_error(mfilename,'nested Defective laws: combine them into one, pInf = 1-(1-p1)(1-p2)');
            end
            if ~(pInf >= 0 && pInf < 1)
                line_error(mfilename,'pInf must lie in [0,1)');
            end
            if dist.support(1) < 0
                line_error(mfilename,'the distribution must be supported on [0,Inf)');
            end
            setParam(self, 1, 'pInf', pInf);
            setParam(self, 2, 'dist', dist);
        end

        function d = getInner(self)
            % D = GETINNER() The distribution used with probability 1-PINF
            d = self.getParam(2).paramValue;
        end

        function pInf = getPInf(self)
            % PINF = GETPINF() The probability of the mass at infinity
            pInf = self.getParam(1).paramValue;
        end

        function ex = getMean(self)
            % EX = GETMEAN() Inf when PINF > 0
            if self.getPInf() > 0
                ex = Inf;
            else
                ex = self.getInner().getMean();
            end
        end

        function SCV = getSCV(self)
            % SCV = GETSCV() Inf when PINF > 0
            if self.getPInf() > 0
                SCV = Inf;
            else
                SCV = self.getInner().getSCV();
            end
        end

        function ex = getConditionalMean(self)
            % EX = GETCONDITIONALMEAN() E[X | X < Inf], the mean of DIST
            ex = self.getInner().getMean();
        end

        function X = sample(self, n)
            % X = SAMPLE(N) Samples are Inf with probability PINF
            if nargin<2
                n = 1;
            end
            X = self.getInner().sample(n);
            X = X(:);
            X(rand(n,1) < self.getPInf()) = Inf;
        end

        function Ft = evalCDF(self,t)
            % FT = EVALCDF(SELF,T) Tends to 1-PINF as t -> Inf
            Ft = (1 - self.getPInf()) * self.getInner().evalCDF(t);
            Ft(t < 0) = 0;
        end

        function L = evalLST(self, s)
            % L = EVALLST(S) E[exp(-sX)] with exp(-s*Inf) = 0, so that
            % L(0) = 1 - PINF is the total finite mass, as for any defective law
            Li = self.getInner().evalLST(s);
            Li(s == 0) = 1;  % exact total mass; numerical inner transforms drift at 0
            L = (1 - self.getPInf()) * Li;
        end

        function proc = getProcess(self)
            % PROC = GETPROCESS() Raw parameters {PINF, inner process}
            proc = {self.getPInf(), self.getInner().getProcess()};
        end
    end
end
