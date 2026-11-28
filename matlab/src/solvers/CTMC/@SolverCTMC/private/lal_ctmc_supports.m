function [bool, reason] = lal_ctmc_supports(comp, method)
% [BOOL, REASON] = LAL_CTMC_SUPPORTS(COMP, METHOD)
% SolverCTMC methods on a LAL Composition: 'default'/'exact' (explicit finite
% CTMC enumeration) and 'mdd' (restricted MDD aggregation).
method = lower(char(method));
bool = true; reason = '';
switch method
    case {'default', 'exact'}
        return
    case 'mdd'
        snapshot = comp.getModel();
        features = lal_model_features(snapshot);
        if ~isempty(features)
            bool = false;
            reason = sprintf(['LAL MDD supports timed hand-declared agents only; the composition uses ' ...
                '%s actions.'], strjoin(features, ', '));
            return
        end
        if ~isempty(snapshot.min_syncs)
            bool = false; reason = 'LAL MDD does not support minimum-rate synchronization.';
            return
        end
        for i = 1:numel(snapshot.agents)
            p = snapshot.agents(i).initial_distribution;
            if ~isempty(p) && nnz(p) ~= 1
                bool = false; reason = 'LAL MDD requires deterministic initial states.';
                return
            end
        end
    otherwise
        bool = false;
        reason = 'LAL compositions support exact finite CTMC enumeration and restricted MDD aggregation.';
end
end
