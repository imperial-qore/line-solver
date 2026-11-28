function snapshot = lal_mam_template(snapshot)
% SNAPSHOT = LAL_MAM_TEMPLATE(SNAPSHOT) the model record with every unbounded
% queue replaced by its finite template (unbounded_queue = false), so that
% the event kernel enumerates its template states including the sentinel.
for a = 1:numel(snapshot.agents)
    snapshot.agents(a).unbounded_queue = false;
end
end
