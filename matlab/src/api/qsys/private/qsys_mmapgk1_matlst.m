function F = qsys_mmapgk1_matlst(law, U, quadNodes)
% Matrix transform int_0^inf exp(U t) dF(t).
%
% Shared by QSYS_MMAPGK1 and QSYS_MMAPGK1_LCFSPR. U may be COMPLEX: the
% LCFS-PR sojourn transform evaluates it at Q*(s) = D0 - sI + ..., and the
% result is then kept complex; a real U returns a real matrix as before.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
n = size(U, 1);
if isstruct(law)
    % The transform handle alone suffices: diagonalizing U turns the MATRIX
    % transform into the SCALAR one at the eigenvalues, which is why sn.lst has
    % to admit a complex argument.
    [Vd, Dd] = eig(U);
    uv = diag(Dd).';
    gv = arrayfun(@(u) law.lst(-u), uv);
    F = Vd * diag(gv) / Vd;
    if isreal(U)
        F = real(F);
    end
    return;
end
if iscell(law)
    % Phase-type service (beta, S). The density is the SCALAR beta exp(St) s0,
    % so the integral is exact on the Kronecker sum: int exp(Ut) x exp(St) dt =
    % -(U (+) S)^-1, and the transform is that sandwiched by beta and s0.
    D0s = law{1};
    ms = size(D0s, 1);
    beta = map_pie(law);
    s0 = -D0s * ones(ms, 1);
    KS = kron(U, eye(ms)) + kron(eye(n), D0s);
    F = kron(eye(n), beta) * (-(KS \ kron(eye(n), s0)));
    return;
end
if isa(law, 'Markovian')
    F = qsys_mmapgk1_matlst(law.getRepresentation(), U, quadNodes);
    return;
end
if isa(law, 'Det')
    F = expm(U * law.getMean());
    return;
end
% A GENERAL service law needs no quadrature: diagonalizing U turns the matrix
% transform into the SCALAR transform at the eigenvalues, F(U) = V g(-u) V^-1,
% and every LINE distribution carries evalLST. Only a defective U or an evalLST
% that refuses a complex argument falls through to the Stieltjes sum below.
[Vd, Dd] = eig(U);
uv = diag(Dd).';
ok = rcond(Vd) > 1e-12;
if ok
    gv = zeros(1, n);
    for i = 1:n
        try
            gv(i) = law.evalLST(-uv(i));
        catch
            ok = false;
            break;
        end
    end
    if ok && all(isfinite(gv))
        F = Vd * diag(gv) / Vd;
        if isreal(U)
            F = real(F);
        end
        return;
    end
end
% Riemann-Stieltjes fallback: true probability weights from the CDF, midpoint
% nodes, so it is a proper measure for any law including one with an atom.
[x, w] = qsys_mmapgk1_quad(law, quadNodes);
F = zeros(n, n);
for i = 1:numel(x)
    F = F + w(i) * expm(U * x(i));
end
end
