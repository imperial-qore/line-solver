function be = lineBackend(self)
% BE = LINEBACKEND() the LineBackend serving this layered solve, or [] when the
% MATLAB fixed point runs it.
%
% The engine is fixed when the solver is BUILT, not read off options.lang at
% solve time: the constructor resolves the language from its arguments and the
% LINEDefaultLang global, then builds the JAR SolverLN (self.obj) or marks the
% python or cpp delegation. See LineBackend.forSolver.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if ~isempty(self.obj)
    be = JavaBackend();
elseif ~isempty(self.pyMode) && self.pyMode
    be = PythonBackend();
elseif ~isempty(self.cppMode) && self.cppMode
    be = CppBackend();
else
    be = [];
end
end
