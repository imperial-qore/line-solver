function sn=NetworkStruct()
 % Data structure representation for a Network object
 %
 % THE FIELDS BELOW ARE THE REQUIRED GROUP of the struct's contract
 % (sn_contract): getStruct produces every one of them for every model, so
 % isfield(sn, name) on a getStruct result is always true and tests nothing.
 % Feature-specific fields (regions, caches, breakdowns, signals, ...) are
 % required too and are EMPTY or neutral when the model does not use the
 % feature; test isempty, not isfield. The DERIVED group -- fields only a
 % solver's own modified copy carries (ctmcmapc, method, procidDeclared) -- is
 % deliberately not initialized here; see sn_contract for who adds each.
 %
 % A new field is added here AND to sn_contract in the same change, or
 % sn_validate reports it as undeclared.
 %
 % Copyright (c) 2012-2026, Imperial College London
 % All rights reserved.
 
 sn=[]; %faster than sn=struct();
 sn.cap=[];     % total buffer size
 sn.cdscaling={}; % class-dependent (product-form) scalings beta_{i,r}(n): per-class output, argument the own-class marginal n_{i,r} or the total; see setClassDependence
 sn.cdscalingpeak=[]; % (nstations x nclasses) declared peak class-dependent rate scaling, for Util=T*S/peak normalization
 sn.jdscaling={}; % joint-dependent (non-product-form) scalings eta_i(n): scalar shared across classes or per-class, argument the joint vector (n_{i,1},...,n_{i,R}); see setJointDependence
 sn.jdscalingpeak=[]; % (nstations x nclasses) declared peak joint-dependent rate scaling, for Util=T*S/peak normalization
 sn.gdscaling=[]; % network-level globally state-dependent (Whittle) scaling phi(n): argument the FULL (nstations x nclasses) population matrix, output scalar, (M x 1) or (M x K); see setGlobalDependence. Empty = none
 sn.gdscalingpeak=[]; % (nstations x nclasses) declared peak global rate scaling, for Util=T*S/peak normalization
 sn.gdscalingcutoff=[]; % per-slot open-class truncation used to materialize gdscaling onto the JSON wire (closed classes use their population); solving ignores it
 sn.chains=[];     % binary CxK matrix where 1 in entry (i,j) indicates that class j is in chain i.
 sn.classcap=[];    % buffer size for each class
 sn.classnames=string([]);  % name of each job class
 sn.classprio=[];       % scheduling priorities in each class (optional)
 sn.classdeadline=[];   % deadline for each class (Inf = no deadline)
 sn.connmatrix=[]; % (i,j) entry if node i can route to node j
 sn.csmask=[]; % (r,s) entry if class r can switch into class s somewhere
 %forks;      % forks table from each station
 % (MKxMK matrix with integer entries), indexed first by
 % station, then by class
 sn.droprule=[]; % (i,r) gives the drop rule for class r at station i
 sn.fj=[]; % (i,j) is true if node j can join jobs forked by node i
 sn.fjsync={}; % fork firing synchronizations (set only on FJ-augmented structs, see ModelAdapter.fjtag)
 sn.fjclassmap=[]; % (1,nclasses) original class of each FJ auxiliary class, 0 for originals (FJ-augmented structs only)
 sn.isfjaugmented=false; % true on FJ tag-augmented structs (Join/Fork carry count-vector states)
 sn.fjauxclass=[]; % (1,nclasses) true where the class is an MMT AUXILIARY OPEN class,
 % i.e. one the fork-join transform added to carry parallelism at rate (fanout-1)*forkLambda. Such a class
 % has infinite njobs but its arrivals come from the finite closed population, so a finite-population
 % correction still applies to it; see ModelAdapter.mmt. Distinct from fjclassmap/isfjaugmented, which
 % describe the CTMC tag augmentation.
 sn.gsync={};
 sn.inchain={}; % entry c is a vector with class ids in chain c
 sn.isstatedep=[]; % state dependent routing
 sn.isstation=[]; % element i is true if node i is a station
 sn.isstateful=[]; % element i is true if node i is stateful
 sn.isslc=[]; % element r is true if class r self-loops at its reference station
 sn.immfeed=[]; % (M x K) boolean matrix: immfeed(i,r) = true if class r uses immediate feedback at station i
 sn.issignal=[]; % element r is true if class r is a signal class (nclasses x 1)
 sn.signaltype={}; % signal type for each class, cell(nclasses,1) with NaN for non-signal classes
 sn.syncreply=[]; % (nclasses x 1) vector where entry r is reply signal class index for class r, -1 if no reply expected
 sn.classspawn=[]; % (nclasses x 1) vector where entry r is the class injected at the same station on each completion of class r, -1 if none
 sn.signalremdist={}; % cell(nclasses,1) with removal distribution for each signal class (empty for single removal)
 sn.signalrempolicy=[]; % (nclasses x 1) with RemovalPolicy for each signal class
 sn.iscatastrophe=[]; % (nclasses x 1) where true indicates catastrophe signal
 sn.lldscaling={}; % limited load-dependent scalings
 sn.lst={}; % laplace-stieltjes transform
 sn.mu={};          % service rate in each service phase, for each job class in each station
 % (MxK cell with n_{i,k}x1 double entries)
 sn.nchains=[];           % number of chains (int)
 sn.nclasses=[];          % number of classes (int)
 sn.nclosedjobs=[];          % total population (int)
 sn.njobs=[];             % initial distribution of jobs in classes (Kx1 int)
 sn.nnodes=[]; % number of nodes (Mn int)
 sn.nservers=[];   % number of servers per station (Mx1 int)
 sn.nstations=[];  % number of stations (int)
 sn.nstateful=[];  % number of stations (int)
 sn.nvars=[]; % number of local variables
 sn.replyblock=[]; % (nnodes,nclasses) 1 iff the node holds a server for class r awaiting a REPLY signal (synchronous call)
 sn.isbasblocking=[]; % (nnodes,1) 1 iff the node is the upstream/blocking side of a true-BAS relation (BUG-83)
 sn.isbasdestination=[]; % (nstations,nclasses) true iff refusing an arrival here must block an upstream BAS station
 sn.nodenames=string([]);   % name of each node
 sn.nodeparam={};     % parameters for local variables
 sn.nodetype=[]; % server type in each node
 sn.nodevisits={};  % visits placed by classes at the nodes
 sn.isph=[]; % true where the process representation is Markovian (MxK logical),
 % so that mu, phi and pie carry their probabilistic reading. False for a
 % matrix-exponential or rational process, whose per-phase quantities are signed
 sn.phases=[]; % number of phases in each service or arrival process
 sn.phasessz=[]; % number of phases
 sn.phaseshift=[]; % shift for phases
 sn.phi={};         % probability of service completion in each service phase,
 % for each job class in each station
 % (MxK cell with n_{i,k}x1 double entries)
 sn.pie={};        % probability of entry in each each service phase
 sn.proc={};     % cell matrix of service and arrival process representations
 sn.procid=[]; % service or arrival process type id
 sn.rates=[];       % service rate for each job class in each station
 sn.refstat=[];    % index of the reference node for each request class (Kx1 int)
 sn.routing=[];     % routing strategy type
 sn.rt=[];         % routing table with class switching
 % (M*K)x(M*K) matrix with double entries), indexed first by
 % station, then by class
 sn.rtorig={};         % linked routing table rtorig{r,s}(i,j)
 sn.rtnodes=[];         % routing table with class switching
 % (Mn*K)x(Mn*K) matrix with double entries), indexed first by
 % node, then by class
 sn.rtfun = @nan; % local routing functions
 % (Mn*K)x(Mn*K) matrix with double entries), indexed first by
 % station, then by class
 sn.sched=[];       % scheduling strategy in each station
 sn.schedparam=[];       % scheduling weights in each station and class (optional)
 sn.sync={};
 sn.space={};    % state space
 sn.state={};    % initial or current state
 sn.stateprior={};  % prior distribution of initial or current state
 sn.scv=[]; % squared coefficient of variation of service times (MxK)
 sn.visits={};           % visits placed by classes at the resources

 % finite capacity regions
 sn.nregions=[];         % number of finite capacity regions (F)
 sn.region={};           % cell(F); region{f} is Matrix(M,K+1); entry (i,r)=max jobs of class r at station i in region f; (i,K+1)=global max at station i; -1=infinite
 sn.regionrule=[];       % Matrix(F, K) where entry (f,r) is DropStrategy for class r in region f
 sn.regionweight=[];     % Matrix(F, K) where entry (f,r) is class weight for class r in region f (default 1.0)
 sn.regionsz=[];         % Matrix(F, K) where entry (f,r) is class size/memory for class r in region f (default 1)
sn.regionmaxmem={};     % cell(F,1); regionmaxmem{f} is Matrix(M,1) with the region global memory budget replicated on member station rows, -1 = unbounded
 sn.regionlincon={};     % cell(F,2); regionlincon{f,1} is Matrix(C_f, K) linear constraint matrix and regionlincon{f,2} is Matrix(C_f, 1) capacity vector for region f
 sn.regionmembers={};    % cell(F,1); regionmembers{f} logical(M,1), true where station i in region f. Not recoverable from region{f}: -1 (unbounded) looks like non-member

 % hashing maps
 sn.nodeToStateful=[];
 sn.nodeToStation=[];
 sn.stationToNode=[];
 sn.stationToStateful=[];
 sn.statefulToStation=[];
 sn.statefulToNode=[];

 % reward definitions for CTMC reward computation
 sn.reward={};  % cell array of reward definitions
                % each entry is a struct with fields:
                %   .name - string identifier for the reward
                %   .fn   - function handle @(state, sn) -> double
                %   .type - reward type ('state' for state-dependent)

 % cache item state tracking (mirrors JAR varsparam)
 sn.varsparam=[];            % (nnodes x 1) item indices for cache state, -1 = none

 % Krzesinski (1987) product-form state-dependent routing. Empty unless a node
 % declares it with Node.setStateDepRouting. Station-indexed twin of the
 % node-indexed copy kept in sn.nodeparam{ind}{r}.sdr; built by
 % MNetwork.refreshStateDepRouting. Branch index 1 denotes the complement M-V
 % and is unused, following the paper's own indexing.
 %   sdr.entry, sdr.departure    station indices of e and d of Q(V,V)
 %   sdr.branch{b}               station indices of branch b, b >= 2
 %   sdr.entryOf(b), .departureOf(b)  station indices of e(b) and d(b)
 %   sdr.level(b)                index t with B_b in V_t - V_{t+1}
 %   sdr.C (1xT), sdr.d (TxB)    the coefficients C_t and d_tb of eq. (11)
 %   sdr.entrynode, .departurenode, .branchnode  the same topology in node indices
 sn.sdr=[];

 % marked (MMAP) source arrivals (populated by refreshStruct)
 sn.markidx=[];              % (nstations x nclasses) mark index (1-based) of class r
                             % at source station i, -1 = not a marked class
 sn.arrivalbatch={};         % (K x 1) batch-size law Source.setArrivalBatch releases per arrival epoch, empty = single arrivals

 % balking and retrial fields (populated by refreshStruct)
 sn.balkingStrategy=[];      % (M x K) BalkingStrategy id per (station,class), 0 = none
 sn.balkingThresholds={};    % (M x K) cell of {minJobs,maxJobs,prob} tuples per (station,class)
 sn.retrialType=[];          % (M x K) ProcessType id of retrial delay distribution, 0 = none
 sn.retrialMu=[];            % (M x K) retrial delay rate (1/mean)
 sn.retrialPhi=[];           % (M x K) retrial delay SCV
 sn.retrialProc={};          % (M x K) cell of {D0,D1} MAP/PH representation
 sn.retrialMaxAttempts=[];   % (M x K) max retrial attempts (-1 = unlimited)
 sn.retrialPolicy=[];        % (M x K) RetrialPolicy: LINEAR = per-customer rate n*nu, CONSTANT = orbit-wide rate nu
 sn.orbitMaxJobs=[];         % (M x K) orbit capacity (-1 = unbounded); a job finding the orbit full is lost
 sn.orbitImpatience={};      % (M x K) cell of {D0,D1} orbit abandonment representation
 sn.batchRejectProb=[];      % (M x K) probability that a batch that does not fit goes to the orbit in full
 sn.orbitJoinProb=[];        % (M x K) prob. that a fresh arrival finding all servers busy joins the orbit (else lost)
 sn.orbitPersistProb=[];     % (M x K) prob. that a job whose retrial fails stays in the orbit (else abandons)
 sn.orbitSearchProb=[];      % (M x K) orbital search prob.: a freed server takes a class-r orbit job

 % impatience and patience fields (populated by refreshStruct)
 sn.impatienceClass=[];      % (M x K) ImpatienceType id (RENEGING, BALKING), 0 = none
 sn.impatienceType=[];       % (M x K) ProcessType id of the patience distribution
 sn.impatienceMu=[];         % (M x K) patience rate (1/mean)
 sn.impatiencePhi=[];        % (M x K) patience SCV
 sn.impatiencePhases=[];     % (M x K) number of phases of the patience distribution
 sn.impatienceProc={};       % (M x K) cell of {D0,D1} patience representation
 sn.impatiencePie={};        % (M x K) cell of patience entry probability vectors
 sn.patienceProc={};         % (M x K) cell of {D0,D1} patience representation, as set on the station

 % per-chain and per-class identities and setup (populated by refreshStruct)
 sn.refclass=[];             % (1 x C) reference class of each chain
 sn.signaltarget=[];         % (K x 1) class a signal of class r removes, -1 = untargeted
 sn.signaltrigger={};        % (K x 1) cell, TRIGGER signal r: (M x M) probability that a job removed at station i moves to station k
 sn.hassetup=[];             % setup/delay-off flags (see refreshStruct)
 % server breakdown / repair fields (populated by refreshStruct)
 sn.hasbreakdown=[];         % (nnodes,1) 1 iff the node's server is subject to breakdowns
 sn.breakdownMu=[];          % (M x 1) failure rate of an up server (0 = never fails)
 sn.repairMu=[];             % (M x 1) repair rate of a down server (0 = never repaired)
 sn.breakdownProc={};        % (M x 1) cell of {D0,D1} failure-time representation
 sn.repairProc={};           % (M x 1) cell of {D0,D1} repair-time representation
 sn.downServiceRates=[];     % (M x K) service rate while the server is down (0 = no service)

 % heterogeneous server fields are ragged, node-type-conditional parameters and
 % therefore live in the nodeparam container (indexed by node), not as flat root
 % fields. For a Queue node ind with server types, sn.nodeparam{ind} carries the
 % fields: nservertypes, servertypenames, serverspertype, servercompat,
 % heteroschedpolicy (see @MNetwork/refreshStruct.m). The same container
 % carries serverparallelism, a (1 x K) count of servers seized per class,
 % present only where a class declares more than one.
end