classdef CPPLINE < cppbridge.Transport & cppbridge.Options & cppbridge.Result & cppbridge.Analysis
    % CPPLINE  MATLAB-to-C++ bridge (lang='cpp').
    %
    % Static helpers that serialize a LINE model to the canonical model.json
    % interchange (linemodel_save), run the C++ solver binary (line-cli) as a
    % subprocess, and marshal the JSON answer back into MATLAB matrices.
    % Mirrors PYLINE.m (lang='python') and the JLINE.m dispatch (lang='java'),
    % with the transport being subprocess + JSON rather than py.* or the JVM.
    % It is the MATLAB twin of python/line_solver/solvers/cpp_dispatch.py and
    % follows the same rules, flag for flag.
    %
    % WHAT FALLS BACK AND WHAT DOES NOT. lang='cpp' is an assertion about what
    % produced the numbers, so this bridge never substitutes another engine: a
    % missing binary, a construct the C++ analyzer refuses, a non-zero exit or
    % unparseable output are all errors. Silently answering from the MATLAB
    % solver would hide exactly the class of defect cross-language comparison
    % exists to find.
    %
    % LayeredNetwork models reach the C++ layered solver through the .lqnx
    % interchange (writeXML), which is the LQNS file format and covers every
    % construct that reader carries, including fan-in/fan-out replication.
    % A model whose think time sits on a non-reference task cannot be written
    % as .lqnx at all, so it goes over model.json (linemodel_save) instead.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.
    %
    % THIS CLASS IS A FACADE. Its static methods live in +cppbridge, one class per
    % job (Transport, Options, Result, Analysis), all inherited here, so every
    % CPPLINE.<method> call site resolves unchanged. Add a method to the part that
    % does its job, never here.

    properties (Constant)
        % The exponent line-cli smooths min(n_i, S_i) with under --method
        % pnorm: FluidOptions::pstar in
        % cpp/include/line/solvers/fluid/solver_fluid.h. The CLI exposes no
        % flag for it, so it is the ONLY exponent this bridge can ask for, and
        % pnormMethod refuses any other rather than answering at this one.
        CLI_PSTAR = 20;
    end
end
