function [mmap,fF,fS,exact] = mamap22_fit_fs_multiclass(map,p,F,S,classWeights,fsWeights,adjust)
% Performs approximate fitting of a MMAP given the underlying AMAP(2),
% the class probabilities (always fitted exactly), the forward moments,
% and the one-step class transition probabilities.
% Input
% - map:  second-order AMAP underlying the MAMAP[2]
% - p:    vector of class probabilities
% - F:    vector of forward moments
% - S:    matrix of the class transition probabilities
% - classWeights: optional vector of weights for each class
% - fsWeights:    optional 2-vector of weights of forward moments and the
%                 class transition probabilities
% Output
% - mmap: fitted MAMAP[2]
% - fF:   vector of optimal feasible forward moments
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

m3a_printf('Fitting MAMAP(2,2) F+S: form = %d\n', form);

% number of classes
k = length(p);
if k ~= 2
    error('Fitting MAMAP(2,2) F+S: only two classes supported');
end

% default weights to use in the objective function
if nargin < 5 || isempty(classWeights)
    classWeights = ones(k,1);
end
if nargin < 6 || isempty(fsWeights)
    fsWeights = ones(2,1);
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
feastol  = 1e-3;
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

if (form == 1 && (r1 < degentol || r2 > 1-degentol || abs(h1 - h2 + h2*r1) < degentol )) || ...
        (form == 2 && (r2 > 1-degentol || abs(h1 - h2 + h2*r1) < degentol ))

    % Transform into a valid second-order Poisson process by perturbing
    % degenerate parameters to maintain 2-state structure
    m3a_printf('Fitting MAMAP(2,2) F+S: perturbing degenerate Poisson to second-order\n');
    if r1 < degentol
        r1 = degentol;
    end
    if r2 > 1-degentol
        r2 = 1 - degentol;
    end
    if abs(h1 - h2 + h2*r1) < degentol
        h1 = h2 * (1 - r1) + degentol;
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
    m3a_printf('Fitting MAMAP(2,2) F+S: detected degenerate phase-type form\n');
    
    % only one degree of freedom: match class probabilites
    q1 = p(1);
    q2 = p(1);
    q3 = p(1);
    
elseif form == 1 && r2 < degentol

    % CANONICAL PHASE_TYPE
    m3a_printf('Fitting MAMAP(2,2) F+S: detected canonical phase-type form\n');

    % convert to phase-type
    aph = map;
    aph{2}(2,2) = 0;
    aph = map_normalize(aph);

    % detect hypoexponential (SCV <= 1) and convert to non-canonical form
    scv = map_scv(aph);
    if scv < 1.0 + degentol
        m3a_printf('Fitting MAMAP(2,2) F+S: hypoexponential detected (SCV=%.4f), converting to non-canonical form\n', scv);
        aph = aph2_fit_map(map);
    end

    % the forward moments are always equal to the ordinary moments
    % since the backward moments are not provided as arguments,
    % we set the backward moments to the ordinary moments as well
    B = zeros(2,1);
    B(1) = map_mean(aph);
    B(2) = map_mean(aph);
    warning('Fitting MAMAP(2,2) F+S: setting backward moments to ordinary moments, you should try to fit B+S');

    mmap = maph2m_fit_multiclass(aph, p, B, classWeights);

    fF = mmap_forward_moment(mmap, 1);
    fS = mmap_sigma(mmap);

    return;
    
elseif (form == 1 && abs(1-r1) < degentol) || ...
        (form == 2 && abs(1-r1) < degentol)
    
    % NON-CANONICAL PHASE_TYPE
    m3a_printf('Fitting MAMAP(2,2) F+S: detected non-canonical phase-type form\n');
    
    % two degrees of freedom: fit p and F, not S
    [q1,q2,q3] = fit_can1_degen(F(1));
    
    % if unfeasible, perform approximate fitting
    if ~(isfeasible(q1) && isfeasible(q2) && isfeasible(q3))
        % four inequalities, one variable
        A = zeros(4,1);
        b = zeros(4,1);
        Aeq = []; % no equality constraints in this one-variable repair
        beq = [];
        % coefficients
        q2_F = - p(1) / (h1 * (r2-1));
        q2_0 = + p(1) * h2 / (h1 * (r2-1));
        q3_F = - p(1) / (h1 * r2);
        q3_0 = + p(1) *  (h1 + h2) / (h1 * r2);
        % q2 >= 0
        A(1,1) = -q2_F;
        b(1)   =  q2_0;
        % q2 <= 1
        A(2,1) = +q2_F;
        b(2)   =  1 - q2_0;
        % q3 >= 0
        A(3,1) = -q3_F;
        b(3)   =  q3_0;
        % q3 <= 1
        A(4,1) = +q3_F;
        b(4)   =  1 - q3_0;
        % objective function
        H =  2 / F(1)^2;
        h = -2 / F(1);
        % solve
        fF1 = solve_quadprog();
        % compute coefficient
        [q1, q2, q3] = fit_can1_degen(fF1);
    end
    
elseif form == 2 && r2 < degentol
    
    % DEGENERATE CASE FOR gamma < 0
    m3a_printf('Fitting MAMAP(2,2) F+S: detected degenerate MMAP form\n');
    
    if fsWeights(1) > fsWeights(2)
        m3a_printf('Fitting MAMAP(2,2) F+S: fitting F\n');
        [q1,q2,q3] = fit_can2_degen_forward(F(1));
        if ~(isfeasible(q1) && isfeasible(q2) && isfeasible(q3))
            % four inequalities, one variable
            A = zeros(4,1);
            b = zeros(4,1);
            Aeq = []; % no equality constraints in this one-variable repair
            beq = [];
            % coefficients
            q1_F = - p(1) * (r1 - 2) / ((r1-1)*(h1-h2+h2*r1));
            q1_0 = + p(1) * (r1 - 2)*(h1 + h2*r1) / ((r1-1)*(h1-h2+h2*r1));
            q2_F = - p(1) * (r1 - 2) / ((h1-h2+h2*r1));
            q2_0 = + p(1) * (r1 - 2)*h2 / ((h1-h2+h2*r1));
            % q1 >= 0
            A(1,1) = -q1_F;
            b(1)   =  q1_0;
            % q1 <= 1
            A(2,1) = +q1_F;
            b(2)   =  1 - q1_0;
            % q2 >= 0
            A(3,1) = -q2_F;
            b(3)   =  q2_0;
            % q2 <= 1
            A(4,1) = +q2_F;
            b(4)   =  1 - q2_0;
            % objective function
            H =  2 / F(1)^2;
            h = -2 / F(1);
            % solve
            fF1 = solve_quadprog();
            % compute coefficient
            [q1,q2,q3] = fit_can2_degen_forward(fF1);
        end
    else
        m3a_printf('Fitting MAMAP(2,2) F+S: fitting S\n');
        [q1,q2,q3] = fit_can2_degen_transition(S(1,1));
        if ~(isfeasible(q1) && isfeasible(q2) && isfeasible(q3))
            % nearest S11 in the feasible interval: the program
            % min (x - S11)^2 s.t. max(0, p^2(1-(1-r1)^2), p^2-(1-p)^2) <= x <= p^2
            % is a projection, so the clamp below IS its global optimum
            lbS11 = max([0, p(1)^2 * (1 - (1-r1)^2), p(1)^2 - (1 - p(1))^2]);
            ubS11 = p(1)^2;
            if lbS11 > ubS11
                error('Fitting MAMAP(2,2) F+S: the sigma repair of the gamma < 0 degeneracy is infeasible for this (p, r1)');
            end
            % compute coefficient
            [q1,q2,q3] = fit_can2_degen_transition(min(max(S(1,1), lbS11), ubS11));
        end
    end
    
else
    
    % FULL FORM or "GOOD" poisson process
    
    if (form == 1 && abs(h2-h1*r2) < degentol) || (form == 2 && abs(h1 - h2 - h1*r1 + h1*r1*r2) < degentol)
        m3a_printf('Fitting MAMAP(2,2) F+S: detected fittable Poisson process\n')
    end
    
    [q1,q2,q3] = fit(F(1), S(1,1));
    
    % separation of the left/right sides of the repair from M1
    tol = 1e-6;
    
    % constants
    M1 = map_mean(map);
    
    if isfeasible(q1) && isfeasible(q2) && isfeasible(q3)
        m3a_printf('Fitting MAMAP(2,2) F+S: exact fit found\n');
        exact = 1;
    elseif adjust
        [q1,q2,q3] = solve_nonlinear();
    end
    
end % end if/then/else for degenerate forms

% check parameter feasibility
if adjust && ~(isfeasible(q1) && isfeasible(q2) && isfeasible(q3))
    error('Fitting MAMAP(2,2) F+S: Feasibility could not be restored: q1 = %e, q2 = %e, q3 = %e', q1, q2, q3);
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

fF = mmap_forward_moment(mmap, 1);
fS = mmap_sigma(mmap);

    function feas = isfeasible(q)
        feas = q >= -feastol && q <= (1+feastol);
    end

    function qfix = fix(q)
        qfix = max(min(q,1),0);
    end

    function [q1,q2,q3] = fit_can1(vF1,vS11)
        denum = p(1) * (U(5) * vF1 + U(6));
        if abs(denum) < denumtol
            q1 = p(1);
            q2 = p(1);
            q3 = p(1);
        else
            q2 = (U(1) * vF1^2 * p(1)^2 + U(2) * vF1 * p(1)^2 + U(3) * vS11 + U(4) * p(1)^2)/denum;
            q1 = -(G(15)*p(1) - vF1*G(3)*p(1) + (G(3)*G(14) - G(2)*G(15)) * q2)/Y(2);
            q3 = +(G(13)*p(1) - vF1*G(1)*p(1) + (G(1)*G(14) - G(2)*G(13)) * q2)/Y(2);
        end
    end

    function [q1,q2,q3] = fit_can1_degen(vF1)
        q1 = p(1); % meangingless if really degenerate
        q2 = p(1) * (h2 - vF1) / (h1 * (r2-1));
        q3 = p(1) * (h1 + h2 - vF1) / (h1 * r2);
    end

    function [q1,q2,q3] = fit_can2_degen_forward(vF1)
        q1 = + p(1) * (r1 - 2)*(h1 + h2*r1 - vF1)/((r1-1)*(h1-h2+h2*r1));
        q2 = - p(1) * (vF1 - h2)*(r1 - 2)/((h1-h2+h2*r1));
        q3 = p(1); % meangingless if really degenerate
    end

    function [q1,q2,q3] = fit_can2_degen_transition(vS11)
        q1 = p(1) + (p(1)^2 - vS11)^(1/2)/(r1 - 1);
        q2 = p(1) + (p(1)^2 - vS11)^(1/2);
        q3 = p(1); % meangingless if really degenerate
    end

    function [q1,q2,q3] = fit_can2(vF1,vS11)
        denum = (V(5) * vF1 * p(1) + V(6) * p(1));
        if abs(denum) < denumtol
            q1 = p(1);
            q2 = p(1);
            q3 = p(1);
        else
            q3 = (V(1) * vF1^2 * p(1)^2 + V(2) * vF1 * p(1)^2 + V(3) * p(1)^2 + V(4) * vS11)/denum;
            q1 = -(E(13)*p(1) - vF1*E(2)*p(1) + (E(2)*E(14) - E(3)*E(13)) * q3)/Z(2);
            q2 = +(E(12)*p(1) - vF1*E(1)*p(1) + (E(1)*E(14) - E(3)*E(12)) * q3)/Z(2);
        end
    end

    function [q1,q2,q3,obj] = solve_nonlinear()
        
        m3a_printf('Fitting MAMAP(2,2) F+S: running approximate fitting (nonlinear)\n');
        
        % trivial solution
        eobj = make_objective(M1, p(1)^2);
        m3a_printf('Fitting MAMAP(2,2) F+S: F1 == M1, objective = %e\n', eobj);
        % left solution
        [lfeas,lobj,lF1,lS11] = solve_nonlinear_hybrid('left');
        if lfeas
            m3a_printf('Fitting MAMAP(2,2) F+S: F1 < M1, objective = %e\n', lobj);
        else
            m3a_printf('Fitting MAMAP(2,2) F+S: F1 < M1 infeasible\n');
            lobj = Inf;
        end
        % right solution
        [rfeas,robj,rF1,rS11] = solve_nonlinear_hybrid('right');
        if rfeas
            m3a_printf('Fitting MAMAP(2,2) F+S: F1 > M1, objective = %e\n', robj);
        else
            m3a_printf('Fitting MAMAP(2,2) F+S: F1 > M1 infeasible\n');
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

% used for non-degenerate cases: hybrid space (F1, free marking, S11).
% The bilinear program is solved exactly by mamap22_bilinear_repair.
    function [feas,bobj,bF1,bS11] = solve_nonlinear_hybrid(side)
        P1 = p(1);
        if form == 1
            % (q1,q3) affine in (F1,q2); q2*den(F1) == num(F1) + U(3)*S11
            alpha = [-G(15)*P1/Y(2), G(13)*P1/Y(2)];
            beta  = [G(3)*P1/Y(2), -G(1)*P1/Y(2)];
            gamma = [-(G(14)*G(3)-G(15)*G(2))/Y(2), (G(14)*G(1)-G(13)*G(2))/Y(2)];
            cf = [P1*U(6), P1*U(5), U(4)*P1^2, U(2)*P1^2, U(1)*P1^2, U(3)];
        else
            % (q1,q2) affine in (F1,q3); q3*den(F1) == num(F1) + V(4)*S11
            alpha = [-E(13)*P1/Z(2), E(12)*P1/Z(2)];
            beta  = [E(2)*P1/Z(2), -E(1)*P1/Z(2)];
            gamma = [-(E(14)*E(2)-E(13)*E(3))/Z(2), (E(14)*E(1)-E(12)*E(3))/Z(2)];
            cf = [P1*V(6), P1*V(5), V(3)*P1^2, V(2)*P1^2, V(1)*P1^2, V(4)];
        end
        if strcmp(side,'left')
            xlo = 0; xhi = M1-tol;
        else
            xlo = M1+tol; xhi = Inf;
        end
        [feas,bobj,bF1,bS11] = mamap22_bilinear_repair(alpha, beta, gamma, ...
            cf(1), cf(2), cf(3), cf(4), cf(5), cf(6), F(1), S(1,1), ...
            classWeights(1)*fsWeights(1), classWeights(1)*fsWeights(2), xlo, xhi);
        if feas
            m3a_printf('Fitting MAMAP(2,2) F+S: exact repair (hybrid space) objective = %f\n', bobj);
        else
            m3a_printf('Fitting MAMAP(2,2) F+S: program is infeasible\n');
        end
    end


    function obj = make_objective(vF1, vS11)
        obj = classWeights(1) * fsWeights(1) * (vF1/F(1) - 1)^2 + ...
            classWeights(1) * fsWeights(2) * (vS11/S(1,1) - 1)^2;
    end

% used for degenerate case
    function x = solve_quadprog()
        m3a_printf('Fitting MAMAP(2,2) F+S: running quadratic programming solver...\n');
        options = optimset('Algorithm','interior-point-convex','Display','none');
        %[x,fx,xflag] = quadprog(H, h, A, b, [], [], [], [], [], options);
        lb = 1e-6*ones( size(A,2),1);
        ub = 1e6*ones( size(A,2),1);
        [x,fx,xflag]=QP(H, h, A, b, Aeq, beq, lb, ub, options);
        
        if xflag ~= 1
            error('Quadratic programming solver failed: %d\n', exit);
        end
        fit_error = fx + length(x);
        m3a_printf('Fitting MAMAP(2,2) F+S: error = %f\n', fit_error);
    end

end