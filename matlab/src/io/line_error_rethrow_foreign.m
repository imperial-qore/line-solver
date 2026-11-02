function line_error_rethrow_foreign(ME)
%LINE_ERROR_RETHROW_FOREIGN Rethrow ME under the id of the foreign LINE failure it carries.
%
%   LINE_ERROR_RETHROW_FOREIGN(ME) is called in a bridge's catch block. When ME
%   wraps a Java, Python or C++ LINE failure that carried an error-vocabulary id
%   (see LINE_ERROR_FOREIGN_ID), it throws a MATLAB error with that id and ME's
%   message, ME attached as the cause, so callers and SolverAUTO match on
%   ME.identifier exactly as for a native failure. Otherwise ME is rethrown
%   unchanged. It never returns.

%   Copyright (c) 2012-2026, Imperial College London
%   All rights reserved.

id = line_error_foreign_id(ME);
if isempty(id)
    rethrow(ME);
end
err = MException(id, '%s', ME.message);
err = err.addCause(ME);
throw(err);
end
