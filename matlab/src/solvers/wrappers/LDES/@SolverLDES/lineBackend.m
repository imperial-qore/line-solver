function be = lineBackend(self) %#ok<MANU>
% BE = LINEBACKEND() the LineBackend serving this solver: none.
%
% SolverLDES carries options.lang='java' because its engine is the JAR (or the
% native ldes binary built from it), but it is a JSON subprocess client of that
% engine, not a JLINE in-process solve, so no LineBackend serves it. See
% LineBackend.forSolver.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
be = [];
end
