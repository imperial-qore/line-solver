function initDefault(self, nodes)
% INITDEFAULT(NODES)

% open classes empty
% closed classes initialized at ref station
% running jobs are allocated in class id order until all
% servers are busy

%refreshStruct(self);  % we force update of the model before we initialize

sn = self.getStruct(false);

R = sn.nclasses;
N = sn.njobs';
if nargin < 2
    nodes = 1:self.getNumberOfNodes;
end

% see _kb/04-networkstruct.md (initDefault.m/spaceGenerator.m) for rationale
nplace = zeros(sn.nstations, R);
totplace = zeros(sn.nstations, 1);
for r=find(isfinite(N))'
    refist = sn.refstat(r);
    if sn.nodetype(sn.stationToNode(refist)) == NodeType.Place
        nplace(refist,r) = N(r);
        totplace(refist) = totplace(refist) + N(r);
        continue
    end
    remaining = N(r);
    for jst=[refist, setdiff(1:sn.nstations, refist)]
        if remaining == 0
            break
        end
        if sn.sched(jst) == SchedStrategy.EXT || sn.nodetype(sn.stationToNode(jst)) == NodeType.Place
            continue
        end
        avail = min(sn.classcap(jst,r) - nplace(jst,r), sn.cap(jst) - totplace(jst));
        take = min(remaining, max(0, avail));
        nplace(jst,r) = nplace(jst,r) + take;
        totplace(jst) = totplace(jst) + take;
        remaining = remaining - take;
    end
    if remaining > 0
        line_error(mfilename, sprintf('Cannot place the population of class %d: total station capacity is insufficient.', r));
    end
end

for ind=nodes
    if sn.isstation(ind)
        ist = sn.nodeToStation(ind);
        n0 = nplace(ist,:); % number of jobs in the initial state
        if any(abs(n0 - round(n0)) > GlobalConstants.Zero)
            % Fractional closed populations (tolerated by the fluid-family
            % solvers) cannot be encoded in the discrete state space, e.g. the
            % FCFS buffer is an explicit list of class ids. Round the INITIAL
            % state only: the drift still conserves the fractional sn.njobs,
            % and the steady-state solution does not depend on the start point.
            % Clamp to the class capacity, itself fractional here, since
            % State.fromMarginalAndStarted returns empty when n0 exceeds it.
            n0 = min(round(n0), floor(sn.classcap(ist,:) + GlobalConstants.Zero));
            n0 = max(n0, 0);
        end
        s0 = zeros(1,length(N)); % number of active servers in the initial state
        s = sn.nservers(ist); % allocate
        for r=find(isfinite(N))' % for all closed classes
            s0(r) = min(n0(r),s);
            s = s - s0(r);
        end
        % A synchronous-call (REPLY) blocked-server block is the TAIL of the
        % row (State.replyBlockInfo): State.fromMarginalAndStarted appends it,
        % and State.fromMarginal puts it after every other local variable.
        % The Cache and Place rows below are built here, without that block.
        nrep = 0;
        if isfield(sn,'replyblock') && ~isempty(sn.replyblock) && size(sn.replyblock,1) >= ind ...
                && sn.nodetype(ind) ~= NodeType.Cache && sn.nodetype(ind) ~= NodeType.Place
            nrep = sum(sn.replyblock(ind,:) > 0);
        end
        switch sn.nodetype(ind)
            case NodeType.Cache
                state_i = State.fromMarginalAndStarted(sn,ind,n0(:)',s0(:)');
                % Cache state width = totalCacheCapacity + block A (per-item retrieval
                % bitmap) + block B (per-retrieval-class delayed-hit counts).
                % Initialize the cache region with items 1..totalCacheCapacity and both
                % retrieval blocks with zeros (nothing being retrieved, nothing merged).
                % Both blocks are omitted when no retrieval system is configured.
                if isfield(sn.nodeparam{ind}, 'totalCacheCapacity')
                    tcc = sn.nodeparam{ind}.totalCacheCapacity;
                else
                    tcc = sn.nvars(ind,2*R+1);
                end
                rbw = 0; rpw = 0;
                if isfield(sn.nodeparam{ind},'retrievalSystemCapacity') ...
                        && sn.nodeparam{ind}.retrievalSystemCapacity > 0
                    rbw = sn.nodeparam{ind}.nitems;
                    rpw = numel(State.cacheRetrievalClassMap(sn, ind));
                end
                state_i = [state_i, 1:tcc, zeros(1,rbw+rpw)]; %#ok<AGROW>
            case NodeType.Place
                if sum(self.nodes{ind}.state)>0
                    % if the user pre-loaded manually some jobs, keep them
                    state_i = self.nodes{ind}.state;
                else
                    state_i = zeros(1,self.getNumberOfClasses);
                    for r=1:sn.nclasses
                        if sn.refstat(r) == ist
                            state_i(r) = sn.njobs(r);
                        else
                            state_i(r) = 0;
                        end
                    end
                end
            otherwise
                if sn.isstation(ind) && sn.sched(ist) == SchedStrategy.PAS
                    % see _kb/04-networkstruct.md (initDefault.m/spaceGenerator.m) for rationale
                    userState = self.nodes{ind}.getState();
                    hasUser = ~isempty(userState) && any(userState(:) > 0);
                    sg = [];
                    if numel(sn.nodeparam) >= ind && isstruct(sn.nodeparam{ind}) ...
                            && isfield(sn.nodeparam{ind}, 'swapGraph')
                        sg = sn.nodeparam{ind}.swapGraph;
                    end
                    hasSwap = ~isempty(sg) && any(sg(:) ~= 0);
                    isClosed = any(isfinite(N));
                    if hasUser
                        nUser = zeros(1, R);
                        present = userState(userState > 0);
                        for r = 1:R, nUser(r) = sum(present == r); end
                        sU = zeros(1, R); ss = sn.nservers(ist);
                        for r = 1:R, sU(r) = min(nUser(r), ss); ss = ss - sU(r); end
                        space_i = State.fromMarginalAndStarted(sn, ind, nUser, sU);
                        W = size(space_i, 2);
                        urow = zeros(1, W);
                        cols = min(numel(userState), W);
                        urow(1:cols) = userState(1:cols);
                        % keep the user placement as the initial state (row 1)
                        state_i = unique([urow; space_i], 'rows', 'stable');
                    elseif hasSwap && isClosed && sum(n0) > 1
                        line_error(mfilename, sprintf(['A closed pass-and-swap station with a non-empty swapping ' ...
                            'graph requires an explicit initial job placement (station %d). Call setState on the ' ...
                            'station with the ordered class list (oldest first) before solving.'], ind));
                    else
                        state_i = State.fromMarginalAndStarted(sn, ind, n0(:)', s0(:)');
                    end
                else
                    state_i = State.fromMarginalAndStarted(sn,ind,n0(:)',s0(:)');
                    if sn.isstation(ind)
                        for r=1:sn.nclasses
                            switch sn.procid(sn.nodeToStation(ind),r)
                                case {ProcessType.MAP, ProcessType.MMPP2}
                                    % Markov-modulated service: the phase-restart slot
                                    % tracked in sn.nvars (see refreshLocalVars), ahead
                                    % of the REPLY block as State.fromMarginal has it
                                    state_i = [state_i(:,1:end-nrep), ones(size(state_i,1),1), state_i(:,end-nrep+1:end)];
                            end
                        end
                    end
                end
        end
        % The REPLY block is set aside here and put back after the routing
        % variables, the polling controller, the round-robin quantum block and
        % the breakdown status; appended after it, each of them was read in
        % the wrong column and the default state was not a row of the space.
        if nrep > 0 && ~isempty(state_i)
            state_rep = state_i(:, end-nrep+1:end);
            state_i = state_i(:, 1:end-nrep);
        else
            nrep = 0;
        end
        for r=1:sn.nclasses
            switch sn.routing(ind,r)
                case RoutingStrategy.RROBIN
                    % RR slot holds the destination node: start from the first
                    % connected node
                    state_i = State.cartesian(state_i, find(sn.connmatrix(ind,:),1));
                case RoutingStrategy.WRROBIN
                    % WRR slot holds the POSITION in weighted_outlinks (as
                    % State.fromMarginal enumerates it): start at 1
                    state_i = State.cartesian(state_i, 1);
            end
        end
        if sn.sched(ist) == SchedStrategy.POLLING
            % The polling controller trails the routing variables, matching the
            % nvars column order used by State.fromMarginal.
            srvclass0 = find(s0 > 0, 1);
            if isempty(srvclass0)
                srvclass0 = 0;
            end
            nbuf0 = n0;
            if srvclass0 > 0
                nbuf0(srvclass0) = nbuf0(srvclass0) - 1;
            end
            state_i = [state_i, State.pollingInit(sn, ind, nbuf0, srvclass0)];
        end
        if sn.sched(ist) == SchedStrategy.RR
            % Round robin: quantum block trails the routing variables.
            state_i = State.rrSpace(sn, ind, state_i, true);
        end
        if isfield(sn,'hasbreakdown') && numel(sn.hasbreakdown) >= ind && sn.hasbreakdown(ind) == 1
            % Server breakdown status (nvars col 2*R+1, exclusive with polling): start up.
            % It goes just ahead of the REPLY block, where State.fromMarginal and
            % State.afterEventStation read it.
            state_i = State.cartesian(state_i, 1);
        end
        if nrep > 0
            % the REPLY blocked-server block back at the tail (no call held)
            state_i = [state_i, repmat(state_rep(1,:), size(state_i,1), 1)];
        end
        if isempty(state_i)
            line_error(mfilename,sprintf('Default initialization failed on station %d.',ind));
        end
    elseif sn.isstateful(ind) % not a station
        switch sn.nodetype(ind)
            case NodeType.Cache
                % [class counts | cache contents (items 1..tcc) | block A per-item
                % retrieval bitmap | block B per-retrieval-class delayed-hit counts],
                % both blocks zeroed. Both are omitted with no retrieval system.
                tcc = self.nodes{ind}.totalCacheCapacity;
                if self.nodes{ind}.retrievalSystemCapacity > 0
                    rbw = self.nodes{ind}.items.nitems;
                    rpw = numel(self.nodes{ind}.retrievalClassIndices);
                else
                    rbw = 0;
                    rpw = 0;
                end
                state_i = [zeros(1,self.getNumberOfClasses), 1:tcc, zeros(1,rbw+rpw)];
            case NodeType.Router
                state_i = zeros(1, self.getNumberOfClasses);
                for r=1:sn.nclasses
                    switch sn.routing(ind,r)
                        case RoutingStrategy.RROBIN
                            % RR slot holds destination value; start at first connected queue
                            state_i = [state_i, find(sn.connmatrix(ind,:),1)]; %#ok<AGROW>
                        case RoutingStrategy.WRROBIN
                            % WRR slot holds POSITION in weighted_outlinks; start at 1
                            state_i = [state_i, 1]; %#ok<AGROW>
                    end
                end
            case NodeType.Fork
                % Stateful Fork (FJ tag-augmented copies only): per-class
                % count of parent jobs held before the fork firing
                state_i = zeros(1, self.getNumberOfClasses);
            case NodeType.Transition
                % Differently from a server, the first nmodes states in a
                % transitions count the servers that are not enabled and
                % the last nodes count servers that just fired.
                % This is required as the local state does not encode the
                % buffer hence the enabling condition is not available.
                state_i = sn.nodeparam{ind}.nmodeservers;
                % For infinite servers, use large finite value for state (SSA needs finite states)
                state_i(isinf(state_i)) = GlobalConstants.MaxInt();
                % For non-Markovian distributions, firingphases is NaN - treat as 1 phase
                firingphases = sn.nodeparam{ind}.firingphases;
                firingphases(isnan(firingphases)) = 1;
                state_i = [state_i, zeros(1, sum(firingphases)), zeros(size(state_i))]; %#ok<AGROW>
            otherwise
                state_i = [];
        end
        %line_error(mfilename,'Default initialization not available on stateful node %d.',i);
    end

    if sn.isstateful(ind) % not a station
        if size(state_i,1)==1
            self.nodes{ind}.setStateSpace(state_i);
            self.nodes{ind}.setStatePrior(1);
            self.nodes{ind}.setState(state_i);
        elseif size(state_i,1)>1
            prior_state_i = zeros(1,size(state_i,1)); prior_state_i(1) = 1;
            self.nodes{ind}.setStateSpace(state_i);
            self.nodes{ind}.setStatePrior(prior_state_i);
            self.nodes{ind}.setState(state_i(1,:));
        else
            self.nodes{ind}.setStateSpace([]);
            self.nodes{ind}.setStatePrior([]);
            self.nodes{ind}.setState([]);
        end
    end
end

if self.isStateValid % problem with example_initState_2
    self.hasState = true;
else
    line_error(mfilename,sprintf('Default initialization failed.'));
end
end