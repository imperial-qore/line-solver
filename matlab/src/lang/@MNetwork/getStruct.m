function sn = getStruct(self, wantInitialState)
% QN = GETSTRUCT(WANTINITSTATE)

rebuilt = ~self.hasStruct;
if rebuilt
    refreshStruct(self);
    % REFUSE A CLASS ROUTED TO A STATION THAT CANNOT SERVE IT. Runs HERE, not at
    % the end of refreshStruct, because only here is self.sn final: measured
    % inside refreshStruct the guard saw nodevisits that did not yet carry the
    % flow it must test, and passed a model it refuses one frame later. Gated on
    % ~hasStruct so it costs one pass per BUILD, not one per getStruct call.
    checkServiceReachable(self);
elseif self.ratesDirty
    % a setService/setArrival after the build: bring the rates and processes up to date, as refreshProcesses would
    refreshProcesses(self);
end

if nargin == 1 || wantInitialState
    [self.sn.state, self.sn.stateprior, self.sn.space] = self.getState;
end

sn = self.sn;

% THE STRUCT'S CONTRACT, checked once per build in debug mode: see sn_contract.
if rebuilt && validateRequested()
    violations = sn_validate(sn);
    if ~isempty(violations)
        line_warning(mfilename, 'The NetworkStruct of model %s violates sn_contract:\n  %s\n', ...
            self.getName(), strjoin(violations, sprintf('\n  ')));
    end
end

end

function tf = validateRequested()
% Debug mode: VerboseLevel.DEBUG, or LINE_VALIDATE_SN=1 in the environment.
tf = isequal(GlobalConstants.Verbose, VerboseLevel.DEBUG) || strcmp(getenv('LINE_VALIDATE_SN'), '1');
end
