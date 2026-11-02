classdef JLINE < jlinebridge.Model & jlinebridge.Layered & jlinebridge.Process & jlinebridge.Matrix & jlinebridge.Solvers & jlinebridge.Result
    % JLINE Conversion utilities for JLINE format models
    %
    % JLINE provides static methods to convert between LINE MATLAB models 
    % and JLINE Java models. This class serves as the primary interface
    % for interoperability between the MATLAB and Java implementations of LINE.
    %
    % @brief JLINE format conversion and Java interoperability utilities
    %
    % Main functionality:
    % - Convert LINE MATLAB models to JLINE Java models
    % - Convert JLINE Java models back to LINE MATLAB format  
    % - Access JLINE solvers from MATLAB
    % - Handle serialization between MATLAB and Java representations
    %
    % Example:
    % @code
    % % Convert a LINE model to JLINE format
    % jnetwork = JLINE.from_model(network);
    % % Get a JLINE solver
    % jssa = JLINE.get_solver(jnetwork, 'ssa');
    % @endcode
    %
    % THIS CLASS IS A FACADE. Its static methods live in +jlinebridge, one class per
    % job (Model, Layered, Process, Matrix, Solvers, Result), all inherited here, so every
    % JLINE.<method> call site resolves unchanged. Add a method to the part that
    % does its job, never here.
end
