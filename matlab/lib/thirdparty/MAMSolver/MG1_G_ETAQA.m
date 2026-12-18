function G = MG1_G_ETAQA(An)
% MG1_G_ETAQA computes the G matrix for M/G/1-Type Markov Chains [Bini, Meini]
%
%
%	Discrete case:
%	G = MG1_G_ETAQA(An) computes the minimal nonnegative solution to the 
%	matrix equation G = A0 + A1 G + A2 G^2 + A3 G^3 + ... + A_max G^max,
% 	a nonnegative matrix, with (A0+A1+A2+...+A_max) irreducible and
%	stochastic
%
%	Continuous case:
%	G = MG1_G_ETAQA(An) computes the minimal nonnegative solution to the
%	matrix equation 0 = A0 + A1 G + A2 G^2 + A3 G^3 + ... + A_max G^max,
%	a nonnegative matrix, with (A0+A1+A2+...+A_max) irreducible and
%       stochastic 

r = size(An,1);
s = size(An,2);
b = s/r;
psize = r;
Gtemp = zeros(psize,psize);


% check if the matrix is stochastic

% Discrete when every row sums to 1, continuous when every row sums to 0, each
% within 1e-12 scaled by max(1, sum(abs(row))) so that a generator with large
% rates is not misread through its rounding; anything else is an input error.
% (Until 2026-12-05 the flag was assigned as `isdicrete` and read as
% `isdiscrete`, so the uniformization below ran on every input.)
rowsum = sum(An,2);
rowtol = 1e-12 * max(1, sum(abs(An),2));
if all(abs(rowsum - 1) <= rowtol)
	isdiscrete = 1;
elseif all(abs(rowsum) <= rowtol)
	isdiscrete = 0;
else
	error('LINE:input:Argument', ['MG1_G_ETAQA: the rows of [A0 A1 ... A_max] must all sum to 1 ', ...
		'(discrete time) or all to 0 (continuous time); row sums range over [%g, %g]'], ...
		min(rowsum), max(rowsum));
end

if (isdiscrete == 0)
	L = An(:,r+1:2*r);
	t = min(diag(L));
	if (t > 0)
		error('This is not stochastic matrix, neither continuous nor discrete! \n Please make sure every row sum up to 0 or 1');	
	end
	An = An/(-t);
	An(:,r+1:2*r) = An(:,r+1:2*r) + eye(r);

end


G = MG1_CR(An);


%while max(max(abs(G-Gtemp))) > 1e-15
%	Gtemp = G;
%	G = zeros(psize,psize);
%    E=eye(psize);
%	for i = 1:s
%		G = G + An{i}*E;
%        E=E*Gtemp;
%	end
%end




end 
