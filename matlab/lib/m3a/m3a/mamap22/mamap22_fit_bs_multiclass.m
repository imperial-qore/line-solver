function [mmap,fB,fS,exact] = mamap22_fit_bs_multiclass(map,p,B,S,classWeights,bsWeights,adjust)
% Performs approximate fitting of a MMAP given the underlying AMAP(2),
% the class probabilities (always fitted exactly), the backward moments,
% and the one-step class transition probabilities.
% Input
% - map:  second-order AMAP underlying the MAMAP[2]
% - p:    vector of class probabilities
% - B:    vector of backward moments
% - S:    matrix of the class transition probabilities
% - classWeights: optional vector of weights for each class
% - bsWeights:    optional 2-vector of weights of backward moments and the
%                 class transition probabilities
% Output
% - mmap: fitted MAMAP[2]
% - fB:   vector of optimal feasible backward moments
% - fS:   vector of optimal feasible class transition probabilities

if (size(map{1},1) ~= 2)
    error('Underlying MAP must be of second-order.');
end
if (map{1}(2,1) ~= 0)
    error('Underlying MAP must be acyclic');
end
if (map{2}(1,2) == 0)
    form = 1;
elseif (map{2}(1,1) == 0)
    form = 2;
else
    error('Underlying MAP must be in canonical acyclic form');
end

m3a_printf('Fitting MAMAP(2,2) B+S: form = %d\n', form);

% number of classes
k = length(p);
if k ~= 2
    error('Fitting MAMAP(2,2) B+S: fitting backward and transition probabilities only supports two classes');
end

% default weights to use in the objective function
if nargin < 5 || isempty(classWeights)
    classWeights = ones(k,1);
end
if nargin < 6 || isempty(bsWeights)
    bsWeights = ones(2,1);
end
if nargin < 7
    adjust = 1;
end

% result
mmap = cell(1,2+k);
mmap{1} = map{1};
mmap{2} = map{2};

% get parameters of the underlying AMAP(2)
h1 = -1/map{1}(1,1);
h2 = -1/map{1}(2,2);
r1 = map{1}(1,2) * h1;
r2 = map{2}(2,2) * h2;

% set tolerance constants
degentol = 1e-6;
feastol  = 1e-4;
denumtol = 1e-12;

% generate required coefficients
if form == 1
    [G,U,Y] = mamap2m_can1_coefficients(h1,h2,r1,r2);
    fit = @fit_can1;
elseif form == 2
    [E,V,Z] = mamap2m_can2_coefficients(h1,h2,r1,r2);
    fit = @fit_can2;
end

exact = 0;

if (form == 1 && (r1 < degentol || r2 > 1-degentol || abs(h2-h1*r2) < degentol )) || ...
        (form == 2 && (r2 > 1-degentol || abs(h1 - h2 - h1*r1 + h1*r1*r2) < degentol ))

    % Transform into a valid second-order Poisson process by perturbing
    % degenerate parameters to maintain 2-state structure
    m3a_printf('Fitting MAMAP(2,2) B+S: perturbing degenerate Poisson to second-order\n');
    if r1 < degentol
        r1 = degentol;
    end
    if r2 > 1-degentol
        r2 = 1 - degentol;
    end
    if form == 1 && abs(h2-h1*r2) < degentol
        h2 = h1 * r2 + degentol;
    end
    if form == 2 && abs(h1 - h2 - h1*r1 + h1*r1*r2) < degentol
        h1 = (h2 + degentol) / (1 - r1 + r1*r2);
    end
    % Reconstruct MAP with perturbed parameters
    if form == 1
        map{1} = [-1/h1, r1/h1; 0, -1/h2];
        map{2} = [(1-r1)/h1, 0; r2/h2, (1-r2)/h2];
        map = map_normalize(map);
        mmap{1} = map{1}; mmap{2} = map{2};
        [G,U,Y] = mamap2m_can1_coefficients(h1,h2,r1,r2);
        fit = @fit_can1;
    else
        map{1} = [-1/h1, r1/h1; 0, -1/h2];
        map{2} = [0, (1-r1)/h1; r2/h2, (1-r2)/h2];
        map = map_normalize(map);
        mmap{1} = map{1}; mmap{2} = map{2};
        [E,V,Z] = mamap2m_can2_coefficients(h1,h2,r1,r2);
        fit = @fit_can2;
    end
    
elseif form == 2 && r2 < degentol && abs(1-r1) < degentol
    
    % DEGENERATE PHASE_TYPE
    m3a_printf('Fitting MAMAP(2,2) B+S: detected degenerate phase-type form\n');
    
    % only one degree of freedom: match class probabilites
    q1 = p(1);
    q2 = p(1);
    q3 = p(1);
    
elseif form == 1 && r2 < degentol
    
    % CANONICAL PHASE_TYPE
    m3a_printf('Fitting MAMAP(2,2) B+S: detected canonical phase-type form\n');
    
    % convert to phase-type
    aph = map;
    aph{2}(2,2) = 0;
    aph = map_normalize(aph);
    
    mmap = maph2m_fit_multiclass(aph, p, B, classWeights);
    
    fB = mmap_backward_moment(mmap, 1);
    fS = mmap_sigma(mmap);
    
    return;
    
elseif (form == 1 && abs(1-r1) < degentol) || ...
        (form == 2 && abs(1-r1) < degentol)
    
    % NON-CANONICAL PHASE_TYPE
    m3a_printf('Fitting MAMAP(2,2) B+S: detected non-canonical phase-type form, converting to canonical form\n');
    
    aph = aph2_fit_map(map);
    
    mmap = maph2m_fit_multiclass(aph, p, B, classWeights);
    
    fB = mmap_backward_moment(mmap, 1);
    fS = mmap_sigma(mmap);
    
    return;
    
elseif form == 2 && r2 < degentol
    
    % DEGENERATE CASE FOR gamma < 0
    m3a_printf('Fitting MAMAP(2,2) B+S: detected degenerate MMAP form\n');
    
    if bsWeights(1) > bsWeights(2)
        m3a_printf('Fitting MAMAP(2,2) B+S: fitting B\n');
        [q1,q2,q3] = fit_can2_degen_backward(B(1));
        if ~(isfeasible(q1) && isfeasible(q2) && isfeasible(q3))
            % four inequalities, one variable
            A = zeros(4,1);
            b = zeros(4,1);
            Aeq = []; % no equality constraints in this one-variable repair
            beq = [];
            % coefficients
            q1_B = - p(1) * (r1-2)/((r1-1)*(h2-h1+h1*r1));
            q1_0 = + p(1) * (r1-2)*(h2+h1*r1)/((r1-1)*(h2-h1+h1*r1));
            q2_B = - p(1) * (r1-2)/(h2-h1+h1*r1);
            q2_0 = + p(1) * (r1-2)*h1/(h2-h1+h1*r1);
            % q1 >= 0
            A(1,1) = -q1_B;
            b(1)   =  q1_0;
            % q1 <= 1
            A(2,1) = +q1_B;
            b(2)   =  1 - q1_0;
            % q2 >= 0
            A(3,1) = -q2_B;
            b(3)   =  q2_0;
            % q2 <= 1
            A(4,1) = +q2_B;
            b(4)   =  1 - q2_0;
            % objective function
            H =  2 / B(1)^2;
            h = -2 / B(1);
            % solve
            fB1 = solve_quadprog();
            % compute coefficient
            [q1,q2,q3] = fit_can2_degen_backward(fB1);
        end
    else
        m3a_printf('Fitting MAMAP(2,2) B+S: fitting S\n');
        [q1,q2,q3] = fit_can2_degen_transition(S(1,1));
        if ~(isfeasible(q1) && isfeasible(q2) && isfeasible(q3))
            % bound constraints on S11
            safetytol = 1e-10;
            q1lb = p(1)^2 * (1 - (1-r1)^2);
            q2ub = p(1)^2 - (1 - p(1))^2;
            if S(1,1) <= q1lb
                fS11 = q1lb + safetytol;
            elseif S(1,1) >= q2ub
                fS11 = q2ub - safetytol;
            else
                fS11 = S(1,1);
            end
            % compute parameters
            [q1,q2,q3] = fit_can2_degen_transition(fS11);
        end
    end
    
else
    
    % FULL FORM or "GOOD" poisson process
    
    if (form == 1 && abs(h1 - h2 + h2*r1) < degentol) || (form == 2 && abs(h1 - h2 + h2*r1) < degentol)
        m3a_printf('Fitting MAMAP(2,2) B+S: detected fittable Poisson process\n')
    end
    
    [q1,q2,q3] = fit(B(1), S(1,1));
    
    % separation of the left/right sides of the repair from M1
    tol = 1e-6;
    
    
    % constants
    M1 = map_mean(map);
    
    if isfeasible(q1) && isfeasible(q2) && isfeasible(q3)
        m3a_printf('Fitting MAMAP(2,2) B+S: exact fit found\n');
        exact = 1;
    elseif adjust
        [q1,q2,q3] = solve_nonlinear();
    end
    
end % end if/then/else for degenerate forms

% check parameter feasibility
if adjust && ~(isfeasible(q1) && isfeasible(q2) && isfeasible(q3))
    error('Fitting MAMAP(2,2) B+S: Feasibility could not be restored');
end
% parameters feasible within feastol: restrict to [0,1]
q1 = fix(q1);
q2 = fix(q2);
q3 = fix(q3);

% compute D11,D12,...,D1k
if form == 1
    mmap{2+1} = mmap{2} .* [q1 0; q2 q3];
    mmap{2+2} = mmap{2} .* [1-q1 0; 1-q2 1-q3];
else
    mmap{2+1} = mmap{2} .* [0 q1; q2 q3];
    mmap{2+2} = mmap{2} .* [0 1-q1; 1-q2 1-q3];
end

fB = mmap_backward_moment(mmap, 1);
fS = mmap_sigma(mmap);

    function feas = isfeasible(q)
        feas = q >= -feastol && q <= (1+feastol);
    end

    function qfix = fix(q)
        qfix = max(min(q,1),0);
    end

    function [q1,q2,q3] = fit_can1(vB1,vS11)
        denum = U(11) * vB1 * p(1) + U(12) * p(1);
        if abs(denum) < denumtol
            q1 = p(1);
            q2 = p(1);
            q3 = p(1);
        else
            q2 = (U(7) * vB1^2 * p(1)^2 + U(8) * vB1 * p(1)^2 + U(9) * vS11 + U(10) * p(1)^2)/denum;
            q1 = -(G(12)*p(1) - vB1*G(3)*p(1) + (G(3)*G(11) - G(2)*G(12))*q2)/Y(3);
            q3 = +(G(10)*p(1) - vB1*G(1)*p(1) + (G(1)*G(11) - G(2)*G(10))*q2)/Y(3);
        end
    end

    function [q1,q2,q3] = fit_can2(vB1,vS11)
        denum = (V(11) * vB1 * p(1) + V(12) * p(1));
        if abs(denum) < denumtol
            q1 = p(1);
            q2 = p(1);
            q3 = p(1);
        else
            q3 = (V(7) * vB1^2 * p(1)^2 + V(8) * vB1 * p(1)^2 + V(9) * p(1)^2 + V(10) * vS11)/denum;
            q1 = +(E(10)*p(1) - vB1*E(2)*p(1) + (E(2)*E(11) - E(3)*E(10))*q3)/Z(3);
            q2 = -(E(9)*p(1) - vB1*E(1)*p(1) + (E(1)*E(11) - E(3)*E(9))*q3)/Z(3);
        end
    end

    function [q1,q2,q3] = fit_can2_degen_backward(vB1)
        q1 = (p(1)*(r1 - 2)*(h2 - vB1 + h1*r1))/((r1 - 1)*(h2 - h1 + h1*r1));
        q2 = -(p(1)*(vB1 - h1)*(r1 - 2))/(h2 - h1 + h1*r1);
        q3 = p(1); % meangingless if really degenerate
    end

    function [q1,q2,q3] = fit_can2_degen_transition(vS11)
        q1 = p(1) + (p(1)^2 - vS11)^(1/2)/(r1 - 1);
        q2 = p(1) + (p(1)^2 - vS11)^(1/2);
        q3 = p(1); % meangingless if really degenerate
    end

    function [q1,q2,q3,obj] = solve_nonlinear()
        
        m3a_printf('Fitting MAMAP(2,2) B+S: running approximate fitting (nonlinear)\n');
        
        % trivial solution
        eobj = make_objective(M1, p(1)^2);
        m3a_printf('Fitting MAMAP(2,2) B+S: B1 == M1, objective = %e\n', eobj);
        % left solution
        [lfeas,lobj,lF1,lS11] = solve_nonlinear_hybrid('left');
        if lfeas
            m3a_printf('Fitting MAMAP(2,2) B+S: B1 < M1, objective = %e\n', lobj);
        else
            m3a_printf('Fitting MAMAP(2,2) B+S: B1 < M1 infeasible\n');
            lobj = Inf;
        end
        % right solution
        [rfeas,robj,rF1,rS11] = solve_nonlinear_hybrid('right');
        if rfeas
            m3a_printf('Fitting MAMAP(2,2) B+S: B1 > M1, objective = %e\n', robj);
        else
            m3a_printf('Fitting MAMAP(2,2) B+S: B1 > M1 infeasible\n');
            robj = Inf;
        end
        % pick best solution; an infeasible side scores Inf
        if eobj <= lobj && eobj <= robj
            obj = eobj;
            q1 = p(1);
            q2 = p(1);
            q3 = p(1);
        elseif lobj <= robj
            obj = lobj;
            [q1,q2,q3] = fit(lF1, lS11);
        else
            obj = robj;
            [q1,q2,q3] = fit(rF1, rS11);
        end
        
    end

% used for non-degenerate cases: hybrid space (B1, free marking, S11).
% The bilinear program is solved exactly by mamap22_bilinear_repair.
    function [feas,bobj,bB1,bS11] = solve_nonlinear_hybrid(side)
        P1 = p(1);
        if form == 1
            % (q1,q3) affine in (B1,q2); q2*den(B1) == num(B1) + U(9)*S11
            alpha = [-G(12)*P1/Y(3), G(10)*P1/Y(3)];
            beta  = [G(3)*P1/Y(3), -G(1)*P1/Y(3)];
            gamma = [-(G(11)*G(3)-G(12)*G(2))/Y(3), (G(11)*G(1)-G(10)*G(2))/Y(3)];
            cf = [P1*U(12), P1*U(11), U(10)*P1^2, U(8)*P1^2, U(7)*P1^2, U(9)];
        else
            % (q1,q2) affine in (B1,q3); q3*den(B1) == num(B1) + V(10)*S11
            alpha = [E(10)*P1/Z(3), -E(9)*P1/Z(3)];
            beta  = [-E(2)*P1/Z(3), E(1)*P1/Z(3)];
            gamma = [(E(11)*E(2)-E(10)*E(3))/Z(3), -(E(11)*E(1)-E(3)*E(9))/Z(3)];
            cf = [P1*V(12), P1*V(11), V(9)*P1^2, V(8)*P1^2, V(7)*P1^2, V(10)];
        end
        if strcmp(side,'left')
            xlo = 0; xhi = M1-tol;
        else
            xlo = M1+tol; xhi = Inf;
        end
        [feas,bobj,bB1,bS11] = mamap22_bilinear_repair(alpha, beta, gamma, ...
            cf(1), cf(2), cf(3), cf(4), cf(5), cf(6), B(1), S(1,1), ...
            classWeights(1)*bsWeights(1), classWeights(1)*bsWeights(2), xlo, xhi);
        if feas
            m3a_printf('Fitting MAMAP(2,2) B+S: exact repair (hybrid space) objective = %f\n', bobj);
        else
            m3a_printf('Fitting MAMAP(2,2) B+S: program is infeasible\n');
        end
    end

    function obj = make_objective(vB1, vS11)
        obj = classWeights(1) * bsWeights(1) * (vB1/B(1) - 1)^2 + ...
            classWeights(1) * bsWeights(2) * (vS11/S(1,1) - 1)^2;
    end

    function x = solve_quadprog()
        m3a_printf('Fitting MAMAP(2,2) B+S: running quadratic programming solver...\n');
        options = optimset('Algorithm','interior-point-convex','Display','none');
        %[x,fx,xflag] = quadprog(H, h, A, b, [], [], [], [], [], options);
        lb = 1e-6*ones( size(A,2),1);
        ub = 1e6*ones( size(A,2),1);
        [x,fx,xflag]=QP(H, h, A, b, Aeq, beq, lb, ub, options);
        
        if xflag ~= 1
            error('Quadratic programming solver failed: %d\n', exit);
        end
        fit_error = fx + length(x);
        m3a_printf('Fitting MAMAP(2,2) B+S: error = %f\n', fit_error);
    end

end
