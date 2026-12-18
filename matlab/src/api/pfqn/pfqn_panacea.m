%{
%{
 % @file pfqn_panacea.m
 % @brief PANACEA (PAth-based Normal Approximation for Closed networks Estimation Algorithm).
%}
%}

%{
%{
 % @brief PANACEA (PAth-based Normal Approximation for Closed networks Estimation Algorithm).
 % @fn pfqn_panacea(L, N, Z, terms)
 % @param L Service demand matrix.
 % @param N Population vector.
 % @param Z Think time vector.
 % @param terms Number of terms in the normal-usage asymptotic series, a
 %        positive integer (default 3). Terms 1..3 are those selectable in the
 %        original PANACEA package (Ramakrishnan-Mitra, BSTJ 61(10):2849-2872,
 %        1982); higher orders follow from the general recursion of the local
 %        function panacea_series.
 % @return Gn Normalizing constant.
 % @return lGn Logarithm of normalizing constant.
%}
%}
function [Gn,lGn]=pfqn_panacea(L,N,Z,terms)
% [GN,LGN]=PFQN_PANACEA(L,N,Z,TERMS)

% K = population vector
[q,p]=size(L);
if nargin==2 || isempty(Z)
    Z=N*0+1e-8;
end
if nargin<4 || isempty(terms)
    terms=3;
end
if ~isscalar(terms) || terms<1 || terms~=round(terms)
    line_error('LINE:input:Argument', mfilename,'The terms parameter must be a positive integer.');
end
if isempty(L) | sum(L,1)==zeros(1,p)
    lGn = - sum(factln(N)) + sum(N.*log(sum(Z,1)));
    Gn=exp(lGn);
    return
end
r = L./repmat(Z,q,1);
Nt = max(1./r(r>0));  % ignore structural zeros (classes not visiting a station)
beta = N/Nt;
gamma = r * Nt;
alpha = 1-N*r';
gammatilde = gamma ./ repmat(alpha',1,p);
if min(alpha)<0
    %    line_warning(mfilename,'Model is not in normal usage');
    Gn=NaN;
    lGn=NaN;
    return
end

A0 = 1;
A1 = 0;
if terms>=2
    for j=1:p
        m = zeros(1,p); m(j)=2;
        A1 = A1 -beta(j) * pfqn_ca(gammatilde,m);
    end
end

A2 = 0;
if terms>=3
    for j=1:p
        m = zeros(1,p); m(j)=3;
        A2 = A2 + 2 * beta(j) * pfqn_ca(gammatilde,m);
        m = zeros(1,p); m(j)=4;
        A2 = A2 + 3 * beta(j)^2 * pfqn_ca(gammatilde,m);
        for k=1:p
            if k~=j
                m = zeros(1,p); m(j)=2; m(k)=2;
                A2 = A2 + 0.5 * beta(j) * beta(k) * pfqn_ca(gammatilde,m);
            end
        end
    end
end

I = [A0, A1/Nt, A2/Nt^2];
I = I(1:min(terms,3));
if terms>=4
    % orders 3.. by the general recursion; orders 0..2 stay explicit above
    S = panacea_series(p, terms-1);
    for n = 3:(terms-1)
        An = 0;
        for row = 1:numel(S{n+1}.c)
            An = An + S{n+1}.c(row) * prod(beta.^S{n+1}.a(row,:)) * pfqn_ca(gammatilde,S{n+1}.m(row,:));
        end
        I(end+1) = An/Nt^n; %#ok<AGROW>
    end
end

lGn = - sum(factln(N)) + sum(N.*log(sum(Z,1))) + log(sum(I)) - sum(log(alpha));
Gn = exp(lGn);
if ~isfinite(lGn)
    Gn=NaN;
    lGn=NaN;
end
end

function S = panacea_series(p, order)
% S = PANACEA_SERIES(P, ORDER)
% Coefficients of the McKenna-Mitra normal-usage series, orders 0..ORDER.
% With N_j = beta_j Nt and x_j = sum_i gammatilde_ij v_i, v_i iid Exp(1), the
% PANACEA integral is E[exp(S)] with
% S = sum_{k>=2} (-1)^(k+1)/k Nt^-(k-1) sum_j beta_j x_j^k, and the
% coefficient F_n of Nt^-n follows from the power-series exponential
% n F_n = sum_{k=1..n} k s_k F_{n-k}, s_k = (-1)^k/(k+1) sum_j beta_j x_j^(k+1).
% E[prod_j x_j^m_j] = prod_j m_j! G(gammatilde,m). S{n+1} holds the rows of
% order n: coef (with prod_j m_j! folded in), a (powers of beta) and m (the
% pseudonetwork population), so A_n = sum coef .* prod(beta.^a) .* G(m).
% Terms are not merged. Orders 1 and 2 reproduce the explicit A1 and A2.
F = cell(1, order+1);
F{1} = struct('c', 1, 'a', zeros(1,p), 'm', zeros(1,p));
for n = 1:order
    c = zeros(0,1); a = zeros(0,p); m = zeros(0,p);
    for k = 1:n
        ck = (k/n) * (-1)^k / (k+1);
        P = F{n-k+1};
        for row = 1:numel(P.c)
            for j = 1:p
                a2 = P.a(row,:); a2(j) = a2(j) + 1;
                m2 = P.m(row,:); m2(j) = m2(j) + k + 1;
                c(end+1,1) = ck * P.c(row); %#ok<AGROW>
                a(end+1,:) = a2; %#ok<AGROW>
                m(end+1,:) = m2; %#ok<AGROW>
            end
        end
    end
    F{n+1} = struct('c', c, 'a', a, 'm', m);
end
S = F;
for n = 0:order
    mf = prod(factorial(S{n+1}.m), 2);
    S{n+1}.c = S{n+1}.c .* mf;
end
end
