function CDFVALS=map_cdf(MAP,POINTS)
% CDFVALS=map_cdf(MAP,POINTS) - Compute cumulative distribution function of
% interarrival times
%
%  Input:
%  MAP: a MAP in the form of {D0,D1}
%  POINTS: a set of interarrival times
%
%  Output:
%  CDFVALS: values of the cumulative distribution at the specified points
%  returned in the same order of the POINTS vector
%
%  Examples:
%  - map_cdf(MAP,1) returns Pr[T<=1], being T an interarrival time
%  - map_cdf(MAP,[1,5]) returns [Pr[T<=1], Pr[T<=5]]

%  The CDF is the absorption probability of the phase process with an
%  absorbing state appended: with d = -D0*e the exit-rate vector,
%    expm([D0 d; 0 0]*t) = [expm(D0*t), (I - expm(D0*t))*e; 0 1],
%  so F(t) = pie*(I - expm(D0*t))*e is read from the last column. This is
%  the same value as 1 - pie*expm(D0*t)*e, but it is never formed as a
%  difference with 1: at small t that difference has no correct digit
%  (relative error 1 at t = 1e-12 on a PH-3), while the absorbing column
%  keeps full relative accuracy. It is valid for an ME/RAP representation
%  too, since it uses no sign property of D0.

CDFVALS=0*POINTS(:)';
pie = map_pie(MAP);
n = length(MAP{1});
d = -MAP{1}*ones(n,1);
A = [MAP{1}, d; zeros(1,n+1)];
if year(matlabRelease.Date)>2023 || strcmpi(matlabRelease.Release,"R2023b")
    Y = expmv(A',[pie(:);0],POINTS);
    CDFVALS = Y(end,:);
else
    for t=1:length(POINTS)
        E = expm(A*POINTS(t));
        CDFVALS(t) = pie*E(1:n,end);
    end
end
end