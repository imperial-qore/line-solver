function rho=trace_acf(S,lags)
% [rho]=trace_acf(S,L)
%
% DESCRIPTION
% Compute the autocorrelation function for trace S at the lags specified in vector L

if nargin==1
    lags=1;
end

rho=[];

if max(lags)>length(S)-2
    warning('Lags are higher than the trace length, truncating the lags vector.');
    lags = min(lags,length(S)-2);
    lags(lags == length(S)-2) = [];
end

% One estimator whatever toolboxes are installed: autocov.m divides the
% lag-p sum by n-1-p (lag 0 is var(S)), as the JAR, C++ and Python ports do.
% Until 2026-12-05 the Signal Processing Toolbox's xcorr(...,'coeff') was
% used when present, the biased estimator with every lag over n, so the same
% trace gave values smaller by (n-1-p)/(n-1) at lag p on such installs.
S=S(:);
acv = autocov(S-mean(S));
rho=acv(1+lags)'/acv(1);

rho=rho(:);

end