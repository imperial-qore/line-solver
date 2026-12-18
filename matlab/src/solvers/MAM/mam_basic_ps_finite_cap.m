%{
%{
 % @file mam_basic_ps_finite_cap.m
 % @brief Bounded processor-sharing station of the SolverMAM decomposition.
%}
%}

%{
%{
 % @brief Mean measures of a PS station that holds at most capK jobs.
 % @fn mam_basic_ps_finite_cap(TNin, S, V, c, capK)
 % @param TNin 1 x K offered per-class arrival rates at the station.
 % @param S 1 x K mean service times.
 % @param V 1 x K visit ratios (a class with V == 0 does not visit).
 % @param c Number of servers.
 % @param capK Station capacity in jobs, service included (finite).
 % @return Q Per-class mean queue lengths.
 % @return U Per-class per-server utilizations.
 % @return R Per-class mean response times.
 % @return T Per-class throughputs (accepted arrivals).
 %
 % A multiclass PS queue is symmetric in Kelly's sense, hence insensitive:
 % with Poisson arrivals and a shared bound K the total population follows
 % the M/M/min(c,K)/K law at the offered load a = sum_k TNin_k S_k, class k
 % holds a_k/a of the mean population, and every class loses the arrivals
 % that find K jobs present. Exact in isolation; inside the decomposition it
 % carries the same renewal assumption on the arrival stream as the rest of
 % solver_mam_basic.
%}
%}
function [Q, U, R, T] = mam_basic_ps_finite_cap(TNin, S, V, c, capK)
K = numel(TNin);
Q = zeros(1,K);
U = zeros(1,K);
R = zeros(1,K);
T = zeros(1,K);
on = V > 0 & isfinite(S) & TNin > 0;
ak = zeros(1,K);
ak(on) = TNin(on) .* S(on);
lamTot = sum(TNin(on));
aTot = sum(ak);
if lamTot <= 0 || aTot <= 0
    return
end
res = qsys_mmck(lamTot, lamTot / aTot, min(c, capK), capK);
for k = find(on)
    T(k) = TNin(k) * (1 - res.lossProbability);
    U(k) = T(k) * S(k) / c;
    Q(k) = res.meanQueueLength * ak(k) / aTot;
    R(k) = Q(k) / T(k);
end
end
