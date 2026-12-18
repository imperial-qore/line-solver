%{
%{
 % @file pfqn_mva_ilock.m
 % @brief Exact MVA recursion carrying the interlocked-flow correction.
%}
%}

function [XN,QN,UN,CN,lGN] = pfqn_mva_ilock(L,N,Z,mi,IL)
%{
%{
 % @brief Exact MVA recursion carrying the interlocked-flow correction.
 % @fn pfqn_mva_ilock(L, N, Z, mi, IL)
 % @param L Service demand matrix (M x R).
 % @param N Population vector (1 x R).
 % @param Z Think times (1 x R), or (K x R) with one row per delay, summed over rows.
 % @param mi (Optional) Server multiplicity vector (1 x M). Default: single servers.
 % @param IL Interlock matrix (R x R). IL(r,s) is the share of the class-s queue
 %        that a class-r arrival cannot see, because that work was itself caused
 %        by the class-r request (Franks 1999, Ch. 4, Eq. 4.7).
 % @return XN System throughput (1 x R).
 % @return QN Mean queue length (M x R).
 % @return UN Utilization (M x R).
 % @return CN Residence time (M x R).
 % @return lGN Always NaN: the interlock leaves the model outside product form.
%}
%}
% [XN,QN,UN,CN,LGN] = PFQN_MVA_ILOCK(L,N,Z,MI,IL)
%
% Closed single-server models only. The correction replaces the arrival theorem
% term Q(n-1_s,i) by a per-class weighted sum sum_r ILw(s,r)*Qc(n-1_s,i,r), so
% the recursion has to carry per-class queue lengths that PFQN_MVA does not
% need. Pass an empty IL to PFQN_MVA instead.
%
% The discount splits each class's queue at the in-service component, as lqns
% MVA::queueOnly_adjusted does: the queue-only part max(ILw*Qc-Uc, 0) is floored
% at zero, and the in-service part is discounted on its own as ILw*Uc. Flooring
% the whole term at Uc instead cancelled the correction wherever a class holds
% one customer (Qc == Uc), i.e. every task-layer chain (BUGS.md BUG-103).
% A level whose full discount would take a station past mi(i) applies only the
% feasible fraction of it (BUG-107).
% See git show 8bad654e7:_kb/log.md.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

XN=[];
QN=[];
UN=[];
CN=[];
lGN = 0;
InfServ=1;
if nargin == 2
    InfServ=0;
end
N = ceil(N);
[M_original,R]=size(L); % M stations, R classes
N=N(:)';
if nargin<4 || isempty(mi)
    mi=ones(1,M_original);
end
if nargin<3 || isempty(Z)
    Z = zeros(1,R);
end
if nargin<5 || isempty(IL)
    line_error(mfilename,'an interlock matrix is required; use pfqn_mva for the standard arrival theorem');
end
if size(IL,1)~=R || size(IL,2)~=R
    line_error(mfilename,'the interlock matrix must be nclasses x nclasses');
end
ILw = max(0,min(1,1-IL)); % share of each class queue that an arrival still sees
ILw(1:(R+1):end) = 1; % a request always sees its own class in full

M = M_original;
mapping = 1:M_original;
if (~any(N>0))
    return
end
NR=length(N);
if (R~=NR)
    line_error(mfilename,'demand matrix and population vector have different number of classes');
end

XN=zeros(1,R);
QN=zeros(M,R);
UN=zeros(M,R);
CN=zeros(M,R);
if InfServ==1
    % A (K x R) Z carries one row per delay station, as solver_mva passes it:
    % the per-class think time is the column sum, as in PFQN_MVAMS. Flattening
    % it with Z(:)' read entries of the wrong rows once K >= 2.
    if size(Z,2)==R
        Z=sum(Z,1);
    else
        Z=Z(:)';
    end
else
    Z=zeros(1,R);
end

prods=zeros(1,R-1); % generate population indices
for w=1:R-1
    prods(1,w) = prod(ones(1,R-(w+1)+1)+N(1,w+1:R));
end

firstnonempty=R;
while (N(firstnonempty)==0)
    firstnonempty = firstnonempty-1;
end

totpop=prod(N+1);
ctr=totpop;
Q=zeros(totpop,M);
Qc=zeros(totpop,M,R); % per-class queue lengths, needed by the interlock
Uc=zeros(totpop,M,R); % per-class in-service component, where the interlock splits each queue
currentpop=2;

n=zeros(1,R);
n(1,firstnonempty)=1;
while ctr % for each population
    % Arrival-instant queues seen at this level, in full and discounted. The
    % discount follows lqns MVA::queueOnly_adjusted: the queue-only part
    % max(ILw*Qc-Uc, 0) floored at zero plus the in-service part ILw*Uc.
    qfull=zeros(M,R);
    qdisc=zeros(M,R);
    for s=1:R
        if n(s)==0
            continue
        end
        n(s) = n(s)-1;
        pos_n_1s= n(R);
        for w=1:R-1
            pos_n_1s = pos_n_1s + n(w)*prods(w);
        end
        n(s) = n(s)+1;
        for i=1:M
            for r=1:R
                qc=Qc(1+pos_n_1s,i,r);
                uc=Uc(1+pos_n_1s,i,r);
                qfull(i,s)=qfull(i,s)+qc;
                qdisc(i,s)=qdisc(i,s)+max(ILw(s,r)*qc-uc, 0)+ILw(s,r)*uc;
            end
        end
    end
    % THE DISCOUNT MAY NOT TAKE A STATION PAST ITS CAPACITY. Each class removes
    % the interlocked share of the others, in service included, and when two
    % classes do it to each other at once the recursion stops satisfying
    % Little's law at the station: two single-thread tasks on one PS processor
    % reported it at Util 1.02, a throughput above the demand bound that lqsim
    % sits on (BUGS.md BUG-107). The full discount is kept wherever it is
    % feasible; otherwise this level takes the largest fraction theta of it that
    % keeps every station within its servers. theta = 0 is the arrival theorem.
    [XN,CN,Ulev]=ilockLevel(1);
    if any(Ulev > mi(:) * (1 + 1e-12))
        lo=0; hi=1;
        for it=1:60
            mid=(lo+hi)/2;
            [~,~,Umid]=ilockLevel(mid);
            if any(Umid > mi(:) * (1 + 1e-12))
                hi=mid;
            else
                lo=mid;
            end
        end
        [XN,CN]=ilockLevel(lo);
    end
    for s=1:R
        for i=1:M
            QN(i,s)=XN(s)*CN(i,s);
            Q(currentpop,i)=Q(currentpop,i)+QN(i,s);
            Qc(currentpop,i,s)=QN(i,s);
            Uc(currentpop,i,s)=XN(s)*L(i,s);
        end
    end
    s=R;
    while s>0 && (n(1,s)==N(s)) || s>firstnonempty
        s=s-1;
    end
    if s==0
        break;
    end
    n(s)=n(s)+1;
    s=s+1;
    while s<=R
        n(s)=0;
        s=s+1;
    end
    ctr=ctr-1;
    currentpop=currentpop+1;
end
lGN = NaN; % the interlock leaves the model outside product form

for m=1:M
    for r=1:R
        UN(m,r)=XN(r)*L(m,r);
    end
end

% Expand results back to original dimensions if stations were consolidated
if M < M_original
    [QN, UN, CN] = pfqn_expand(QN, UN, CN, mapping, M_original);
end

    function [Xl,Cl,Ul] = ilockLevel(theta)
        % throughput, residence and station utilization of the current level
        % with a fraction THETA of the interlock discount applied
        Xl=zeros(1,R);
        Cl=zeros(M,R);
        for ss=1:R
            Cl(:,ss)=L(:,ss).*(mi(:)+qfull(:,ss)-theta*(qfull(:,ss)-qdisc(:,ss)));
            Xl(ss)=n(ss)/(Z(ss)+sum(Cl(:,ss)));
        end
        Ul=L*Xl(:);
    end
end
