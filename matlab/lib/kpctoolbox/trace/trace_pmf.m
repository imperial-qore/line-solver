function [pmf,px] = trace_pmf(X)
% [PMF,PX] = TRACE_PMF(X) empirical probability mass function of a discrete
% trace: PX = unique(X) are the distinct observed values and PMF(i) is the
% relative frequency of PX(i), so the two outputs are aligned and PMF sums to 1.
[px,~,ic] = unique(X);
pmf = accumarray(ic(:), 1) ./ numel(X);
end
