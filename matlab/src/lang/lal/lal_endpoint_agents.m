function owners = lal_endpoint_agents(endpoints)
% OWNERS = LAL_ENDPOINT_AGENTS(ENDPOINTS) agent names of 'Agent.action' keys
owners = cell(size(endpoints));
for e = 1:numel(endpoints)
    owners{e} = strtok(endpoints{e}, '.');
end
end
