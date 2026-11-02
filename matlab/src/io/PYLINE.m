classdef PYLINE < pybridge.Model & pybridge.Matrix & pybridge.Solvers & pybridge.Result
    % PYLINE  MATLAB-to-native-Python bridge (lang='python').
    %
    % Static helpers that construct a native line_solver (pure Python, no JVM)
    % model element-by-element through MATLAB's in-process Python interface
    % (py.*), run a native Python solver, and marshal results back. Mirrors the
    % structure of JLINE.m (line_to_jline/from_line_network/from_line_node/...)
    % with the jline.* Java backend replaced by py.line_solver.* and the Java
    % Matrix class replaced by numpy arrays.
    %
    % Requirements: MATLAB pyenv must point at a CPython where the in-tree
    % python/ line_solver package is importable. No JPype/JVM is used.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.
    %
    % THIS CLASS IS A FACADE. Its static methods live in +pybridge, one class per
    % job (Model, Matrix, Solvers, Result), all inherited here, so every
    % PYLINE.<method> call site resolves unchanged. Add a method to the part that
    % does its job, never here.
end
