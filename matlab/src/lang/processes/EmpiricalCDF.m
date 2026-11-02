classdef EmpiricalCDF < Distribution
    % Empirical Cdf for a distribution
    %
    % The law is the PIECEWISE-LINEAR CDF through the points (x_i, F_i), sorted by F, with an atom of mass F_1 at x_1
    % when the first point does not start at zero. evalCDF, sample, the moments and the LST all read that one law.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties
        data;
    end

    methods
        %Constructor
        function self = EmpiricalCDF(xdata,cdfdata)
            % SELF = EMPIRICAL(data)
            self@Distribution('EmpiricalCdf',2,[-Inf,Inf]);
            if nargin ==1
                self.data = xdata;
            else
                if numel(xdata) ~= numel(cdfdata)
                    line_error(mfilename, 'EmpiricalCDF: x and F must have the same length');
                end
                self.data = unique([cdfdata(:),xdata(:)],'rows');
                F = self.data(:,1);
                if any(F < 0) || any(F > 1 + GlobalConstants.FineTol) || abs(F(end) - 1) > GlobalConstants.FineTol
                    line_error(mfilename, 'EmpiricalCDF: the CDF values F must lie in [0,1] and end at 1 (the call is EmpiricalCDF(x,F))');
                end
                if any(diff(self.data(:,2)) < 0)
                    line_error(mfilename, 'EmpiricalCDF: x must be nondecreasing in F');
                end
            end
        end

        function X = sample(self, n)
            % X = SAMPLE(n)
            % Get n samples from the distribution
            % Inverse transform of the piecewise-linear law: U <= F_1 is the atom at x_1, else linear within its bin
            F = self.data(:,1); x = self.data(:,2); nr = numel(F);
            U = rand(n,1);
            X = x(1)*ones(n,1);
            i = sum(U > F.', 2) + 1; % first point with U <= F(i)
            top = i > nr;
            X(top) = x(nr);
            mid = ~top & i > 1;
            im = i(mid);
            X(mid) = x(im-1) + (x(im)-x(im-1)).*(U(mid)-F(im-1))./(F(im)-F(im-1));
        end

        function RATE = getRate(self)
            % RATE = GETRATE()
            % Get distribution rate
            RATE = 1 / getMean(self);
        end

        function MEAN = getMean(self)
            % MEAN = GETMEAN()
            % Get distribution mean
            MEAN = getMoments(self);
        end

        function SCV = getSCV(self)
            % SCV = GETSCV()
            % Get distribution squared coefficient of variation (SCV = variance / mean^2)
            [~,~,~,SCV,~] = getMoments(self);
        end

        function VAR = getVar(self)
            % VAR = GETVAR()
            % Get distribution variance
            VAR = getSCV(self)*getMean(self)^2;
        end

        function SKEW = getSkewness(self)
            % SKEW = GETSKEWNESS()
            % Get distribution skewness
            [~,~,~,~,SKEW] = getMoments(self);
        end

        function Ft = evalCDF(self,t)
            % FT = EVALCDF(SELF,T)
            % Evaluate the cumulative distribution function at t
            F = self.data(:,1); x = self.data(:,2); nr = numel(F);
            Ft = zeros(size(t));
            for k = 1:numel(t)
                if t(k) < x(1)
                    continue
                end
                j = find(x <= t(k), 1, 'last'); % last point at or below t
                if j == nr || x(j+1) == x(j)
                    Ft(k) = F(j);
                else
                    Ft(k) = F(j) + (F(j+1)-F(j))*(t(k)-x(j))/(x(j+1)-x(j));
                end
            end
        end

        function L = evalLST(self, s)
            % L = EVALLST(S)
            % Evaluate the Laplace transform of the distribution function at t
            cdfdata = self.data;
            row = size(cdfdata,1);
            L = cdfdata(1,1)*exp(-s*cdfdata(1,2)); % the F_1 atom at x_1
            for i = 1:1:row-1
                x = ((cdfdata(i+1,2)-cdfdata(i,2))/2+cdfdata(i,2));
                bin1 = exp(-s*x)*((cdfdata(i+1,1)-cdfdata(i,1)));
                L = L+bin1;
            end
        end

        function [m1,m2,m3,SCV,SKEW] = getMoments(self)
            cdfdata = self.data;
            row = size(cdfdata,1);
            % the F_1 atom at x_1, then each bin's midpoint weighted by its CDF increment
            m1 = cdfdata(1,1)*cdfdata(1,2); % the first moment
            m2 = cdfdata(1,1)*cdfdata(1,2)^2; % the second moment
            m3 = cdfdata(1,1)*cdfdata(1,2)^3; % the third moment
            for i = 1:1:row-1
                x = ((cdfdata(i+1,2)-cdfdata(i,2))/2+cdfdata(i,2));
                bin1 = x*((cdfdata(i+1,1)-cdfdata(i,1)));
                bin2 = x^2*((cdfdata(i+1,1)-cdfdata(i,1)));
                bin3 = x^3*((cdfdata(i+1,1)-cdfdata(i,1)));
                m1 = m1+bin1;
                m2 = m2+bin2;
                m3 = m3+bin3;
            end
            SCV = (m2/m1^2)-1;
            SKEW = (m3-3*m1*(m2-m1^2)-m1^3)/((m2-m1^2)^(3/2));
        end
    end
end

