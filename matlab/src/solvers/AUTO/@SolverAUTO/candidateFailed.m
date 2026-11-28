function candidateFailed(self, ME, candidateName) %#ok<INUSL>
% CANDIDATEFAILED(ME, CANDIDATENAME)
%
% AUTO's fallback policy for a candidate that threw ME, decided by the error
% CATEGORY rather than by the message (_kb/17-error-vocabulary.md, "SolverAUTO"):
%   - unsupported, external: a refusal or a missing tool, move on quietly;
%   - numerical: move on, but report it, since the candidate did run;
%   - input, internal: rethrow, since no other solver fixes a malformed model or a bug;
%   - LINE:numerical:Timeout: rethrow, since the candidates share ONE wall-clock
%     budget (options.timeout) and the next one would start with none left;
%   - unclassified (LINE:Error or a foreign exception): move on, but warn with the
%     candidate's name and the message, since it may be a crash rather than a refusal.
% A candidate lacking the requested method (MATLAB:noSuchMethodOrField) is a refusal.
% Returns normally when the caller should try the next candidate.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if line_error_is(ME, 'input') || line_error_is(ME, 'internal') ...
        || strcmp(ME.identifier, 'LINE:numerical:Timeout')
    rethrow(ME);
end
if line_error_is(ME, 'unsupported') || line_error_is(ME, 'external') ...
        || strcmp(ME.identifier, 'MATLAB:noSuchMethodOrField')
    return
end
if line_error_is(ME, 'numerical')
    line_warning(mfilename, 'AUTO candidate %s failed numerically [%s], trying the next one: %s', ...
        candidateName, ME.identifier, ME.message);
    return
end
line_warning(mfilename, 'AUTO candidate %s failed with an unclassified error [%s], trying the next one: %s', ...
    candidateName, ME.identifier, ME.message);
end
