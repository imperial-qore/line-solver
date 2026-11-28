function [x, w] = qsys_mmapgk1_quad(law, quadNodes)
% Gauss-Legendre nodes and dF weights over the support of the service law. A
% law with bounded support is integrated over exactly that interval; otherwise
% the tail is cut at twelve standard deviations and the weights renormalized, so
% the quadrature still returns a proper transform.
%
% Shared by QSYS_MMAPGK1, QSYS_MMAPGK1_LCFSPR and QSYS_MMAPGK1_MATLST.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
lo = 0;
if isa(law, 'Uniform')
    lo = law.getParam(1).paramValue;
    hi = law.getParam(2).paramValue;
else
    hi = law.getMean() * 60;
    try
        hi = max(hi, law.getMean() + 12 * sqrt(law.getVar()));
    catch
    end
end
nGrid = max(quadNodes, 20) * 20;
edges = linspace(lo, hi, nGrid + 1);
x = 0.5 * (edges(1:end - 1) + edges(2:end));
w = zeros(1, nGrid);
Fprev = law.evalCDF(edges(1));
for i = 1:nGrid
    Fnext = law.evalCDF(edges(i + 1));
    w(i) = Fnext - Fprev;
    Fprev = Fnext;
end
mass = sum(w);
if mass > 0
    w = w / mass;
end
end
