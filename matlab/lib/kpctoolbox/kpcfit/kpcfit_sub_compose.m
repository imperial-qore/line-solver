function [kpcMAP,subMAPs,error]=kpcfit_sub_compose(E1j,SCVj,E3j,G2j,varargin)
% map_kpcfit_compose make a large MAP out of several small MAP(2) or
% MA(1)s.
%
%  MAP=map_kpcfit_compose(E1j,SCVj,E3j,G2j) gives a big MAP composed by
%  many small MAP(2) or MAP(1)s with individual E1, SCV, E3, G2.
%
%   Input:
%       E1j     = a vector of the first moment for every map
%       SCVj    = a vector of squared coefficient of variation for every
%       map
%       E3j     = a vector of the third moment for every map
%       G2j     = a vector of gamma2 for every map
%
%   Output:
%       MAP     = A map composed by J maps, each map(2) has the specified
%       first moment, SCV, third moment, gamma2 in the vectors of E1j,
%       SCVj, E3j and so on.
%
%   Comment:
%       The first map is a mmpp2 while the other J-1 maps are HMAPs
%
J=length(G2j);

verbose=0;
if nargin >= 5
    verbose = varargin{1};
end

% compute the composed process
error=0;
kpcMAP = mmpp2_fit3(E1j(1),(1+SCVj(1))*E1j(1)^2,E3j(1),G2j(1));
if any(imag(kpcMAP{1})>10^-4, 'all') || any(imag(kpcMAP{2})>10^-4, 'all') || map_isfeasible(kpcMAP) == 0
    if SCVj(1)<0.5
        kpcMAP = map_erlang(E1j(1),2);
        if verbose > 0
            fprintf(1,'MAP 1 is erlang-2\n');
        end
    else
        if verbose > 0
            fprintf(1,'MAP 1 has presumably infeasible E3: %f\n', E3j(1));
        end
        [kpcMAP,fitErr] = map2_fit(E1j(1),(1+SCVj(1))*E1j(1)^2,-1,G2j(1));
        if isempty(kpcMAP) || fitErr ~= 0
           if verbose > 0
            fprintf(1,'MAP 1 has infeasible G2: %f (err=%d)\n', G2j(1), fitErr);
           end
           [kpcMAP,fitErr] = map2_fit(E1j(1),(1+SCVj(1))*E1j(1)^2,-1,0);
           
           if fitErr ~= 0 || isempty(kpcMAP)
                %fprintf("map2_fit returned: %d\n", fitErr);
                error=1;
                subMAPs=cell(1,0);
                return
           end
        end
    end
end

subMAPs{1}=kpcMAP;

for j=2:J
    try
        MAPj=map_feasblock(E1j(j),(1+SCVj(j))*E1j(j)^2,E3j(j),G2j(j));
    catch ME
        % map_block refuses an infeasible moment set at SCV >= 3 instead of
        % returning a matrix that is not a MAP: handled as an infeasible MAP
        if ~isBlockRefusal(ME)
            rethrow(ME);
        end
        MAPj = {};
    end
    try
        feasible = ~isempty(MAPj) && map_isfeasible(MAPj);
    catch
        if verbose > 0
            fprintf(1, "Could not check feasibility of MAP-%d", j);
        end
        feasible = 0;
    end
    if feasible == 0
        if SCVj(j)<1
            if verbose > 0
                fprintf(1,'MAP %d has low variability\n',j);
            end
            MAPj = map_exponential(E1j(j));
        else
            if verbose > 0
                fprintf(1,'MAP %d has presumably infeasible E3\n',j);
            end
            [MAPj,fitErr] = map2_fit(E1j(j),(1+SCVj(j))*E1j(j)^2,-1,G2j(j));
            if fitErr ~= 0 || isempty(MAPj)
                [MAPj,fitErr] = map2_fit(E1j(j),(1+SCVj(j))*E1j(j)^2,-1,0);
                
                if verbose > 0
                    fprintf(1,'MAP %d has infeasible G2: %f)\n',j, G2j(j));
                end
                
                if fitErr ~= 0 || isempty(MAPj)
                    error=5;
                    return
                end
            end
            % map2_fit gates the block and supplies its autocorrelation decay
            % rate, the non-unit eigenvalue of the embedded chain, trace(P)-1;
            % the block itself is the moment-preserving H2 of balancedH2Block
            P = map_embedded(MAPj);
            MAPj = balancedH2Block(E1j(j), SCVj(j), trace(P)-1);
        end
    end
    if isempty(MAPj)
        if verbose > 0
            fprintf(1, 'Replacing MAP %d with an exponential\n', j);
        end
        subMAPs{j}=map_exponential(E1j(j));
    else
        subMAPs{j}=MAPj;
    end
    
    kpcMAP= map_kpc(kpcMAP,MAPj);
end
for j=1:J
    if map_isfeasible(subMAPs{j}) == 0
        fprintf(1,'MAP %d is infeasible\n',j);
        error=10;
    end
end


kpcMAP=map_normalize(kpcMAP);

% for j=1:J
%     fprintf("MAP %d: ", j);
%     fprintf("E1: %f (%f)\n", map_mean(subMAPs{j}), E1j(j));
%     fprintf("SCV: %f (%f)\n", map_scv(subMAPs{j}), SCVj(j));
%     fprintf("G2: %f (%f)\n", map_gamma(subMAPs{j}), G2j(j));
% end
end

function MAP = balancedH2Block(E1, SCV, g)
% MAP(2) with a balanced-means hyperexponential marginal of mean E1 and squared
% coefficient of variation SCV >= 1, and autocorrelation decay rate g.
%
% The branch probabilities p1 = (1 + sqrt((SCV-1)/(SCV+1)))/2, p2 = 1 - p1 and
% the rates mu_i = 2 p_i / E1 give each branch the mean contribution E1/2, so
% the marginal has mean E1 and second moment E1^2 (SCV+1) for every SCV >= 1
% (SCV = 1 is the exponential). After each event the next phase is kept with
% probability g and otherwise redrawn from (p1, p2): the embedded chain
% P = g I + (1-g) e (p1, p2) has stationary vector (p1, p2), so every
% inter-event time is the H2 above, and its non-unit eigenvalue g is the decay
% rate of the lag-k autocorrelation. P is a stochastic matrix only for
% g >= -p2/p1, so a more negative g is raised to that bound; the mean and the
% SCV hold for every g.
p1 = (1 + sqrt((SCV-1)/(SCV+1)))/2;
p2 = 1 - p1;
mu = [2*p1/E1; 2*p2/E1];
g = max(g, -p2/p1);
P = g*eye(2) + (1-g)*[p1, p2; p1, p2];
D0 = diag(-mu);
MAP = {D0, -D0*P};
end

function b = isBlockRefusal(ME)
% true for map_block's refusal of an infeasible moment set at SCV >= 3,
% recognised by its error identifier LINE:numerical:Infeasible alone (not by
% the wording or the prefix of its message, which line_error formats and may
% change); any other error, including another input error, is rethrown
b = strcmp(ME.identifier, 'LINE:numerical:Infeasible');
end
