function MOMENTS=dmap_moment(DMAP,ORDERS)
% MOMENTS=dmap_moment(DMAP,ORDERS) - Compute raw moments of
% inter-arrival times for a discrete-time MAP
%
%  Input:
%  DMAP: a D-MAP in the form of {D0,D1}
%  ORDERS: set of moment orders, any positive integers (1=>E[X], 2=>E[X^2], ...)
%
%  Output:
%  MOMENTS: moments returned in the same order of ORDERS
%
%  NOTE: the previous formula factorial(i)*al*(I-D0)^-i*e returned neither the
%  raw nor the falling-factorial moment for order>=2 (e.g. it gave 4.447 where
%  the true E[X^2] is 2.958). The raw moments below match the JAR
%  implementation and a brute-force sum over P(X=k)=al*D0^(k-1)*D1*e.
%
%  Method: with A=(I-D0)^-1 and A*D1*e=e, the RISING factorial moments are
%  E[X(X+1)...(X+k-1)] = k!*al*A^k*e, and the raw moments follow from
%  x^n = sum_k (-1)^(n-k)*S(n,k)*x(x+1)...(x+k-1), with S(n,k) the Stirling
%  numbers of the second kind.

D0=DMAP{1};
D1=DMAP{2};
N=size(D0,1);
e=ones(N,1);
P=inv(eye(N)-D0)*D1;
al=dtmc_solve(P);
A=inv(eye(N)-D0);
MOMENTS=zeros(1,length(ORDERS));
for t=1:length(ORDERS)
    i=ORDERS(t);
    if i<1 || i~=round(i)
        line_error('LINE:input:Argument', mfilename, 'moment orders must be positive integers, got %g', i);
    end
    if any(isnan(D0(:)))
        MOMENTS(t)=NaN;
    else
        % Stirling numbers of the second kind S(i,k), k=1..i
        Sn=zeros(1,i);
        Sn(1)=1;
        for n=2:i
            for k=n:-1:2
                Sn(k)=k*Sn(k)+Sn(k-1);
            end
        end
        v=al;
        mom=0;
        for k=1:i
            v=v*A;
            mom=mom+(-1)^(i-k)*Sn(k)*factorial(k)*(v*e);
        end
        MOMENTS(t)=mom;
    end
end
end
