function [soujt,sts]=ctmc_simulate(Q, pi0, n)
if isempty(pi0)
    r=rand(length(Q),1); pi0=r/sum(r);
end
% initial state drawn from pi0 by inverse transform (the first state whose
% cumulative mass exceeds the uniform draw); scaling the draw by the total mass
% keeps a pi0 that sums to 1 only up to rounding from missing every state
cpi0 = cumsum(pi0(:)');
st = find(rand*cpi0(end) < cpi0, 1);
F = cumsum(Q - diag(diag(Q)),2); F=F./repmat(F(:,end),1,length(F));
for i=1:n
    sts(i) = st; soujt(i) = exprnd(-1/Q(st,st));
    st =  1 + max([0,find( rand - F(st,:) > 0)]);
end

end