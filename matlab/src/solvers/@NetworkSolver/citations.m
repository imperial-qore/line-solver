function entries = citations(self)
% ENTRIES = CITATIONS()
%
% Bibliographic references for the algorithms this solver used, as a struct
% array with fields .ref (the reference) and .covers (which part of the
% solution process it covers), plus .key, the internal bibliography key of
% doc/latex/biblio.bib, kept for programmatic lookup and never displayed.
% Printed as a list when called without an output argument.
%
% The references follow what the run actually did: the method the analyzer
% resolved to (not merely the one requested), the fork-join transformation if
% the model has forks, and the percentile method of the last getPerctRespT
% call. Running an AMVA model with method 'bs' and then asking for a fork-join
% tail with 'forktail' therefore returns both papers.
%
% Attribution in LINE is pull-based: nothing is printed during a solve.
% See also libraries, which reports the bundled third-party dependencies.
%
% Example:
%   solver = SolverMVA(model,'method','bs');
%   solver.getAvg();
%   solver.getPerctRespT([95 99], [], 'forktail');
%   solver.citations()
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tokens = {};

% the solver family, both as a method name of its own (for the paradigms whose
% reference IS the paradigm) and as a qualifier on the method names, since the
% same name means different algorithms in different solvers ('mva' is
% Reiser-Lavenberg under MVA and Reiser's convolution under NC)
family = '';
% an alias class (MVA < SolverMVA, NC < SolverNC, ...) answers as the solver it
% aliases: switching on class(self) alone gave MVA(model).citations() no family
solverClass = class(self);
if ~strncmp(solverClass, 'Solver', 6)
    sup = superclasses(self);
    if ~isempty(sup) && strncmp(sup{1}, 'Solver', 6)
        solverClass = sup{1};
    end
end
switch solverClass
    case 'SolverCTMC'
        family = 'ctmc'; tokens{end+1} = 'ctmc';
    case 'SolverSSA'
        family = 'ssa';  tokens{end+1} = 'ssa';
    case {'SolverFLD','SolverFluid'}
        family = 'fld';  tokens{end+1} = 'fld';
    case 'SolverLN'
        family = 'ln';   tokens{end+1} = 'ln';
    case 'SolverJMT'
        family = 'jmt';  tokens{end+1} = 'jmt';
    case 'SolverLQNS'
        family = 'lqns'; tokens{end+1} = 'lqns';
    case 'SolverENV'
        family = 'env';  tokens{end+1} = 'env';
    case 'SolverMVA'
        family = 'mva';
    case 'SolverNC'
        family = 'nc';
    case 'SolverMAM'
        family = 'mam';
    case 'SolverBA'
        family = 'ba';
end

    function addMethodToken(m)
        m = lower(strtrim(char(m)));
        if isempty(m) || strcmp(m,'default')
            return
        end
        if ~isempty(family)
            tokens{end+1} = [family '.' m];
        else
            tokens{end+1} = m;
        end
    end

% the requested method, and the one the analyzer actually resolved to: the
% reported name is 'default/<actual>' when dispatch chose for the user
options = self.getOptions;
if isfield(options,'method') && ~isempty(options.method)
    addMethodToken(options.method);
end
if self.hasAvgResults() && isfield(self.result,'Avg') && isfield(self.result.Avg,'method') ...
        && ~isempty(self.result.Avg.method)
    % the reported name is 'default/<actual>' when dispatch chose for the user
    parts = strsplit(char(self.result.Avg.method), '/');
    for pi = 1:numel(parts)
        addMethodToken(parts{pi});
    end
end

% THE OPEN FORMS OF ABA AND BJB. On a single-class open network 'aba.*' and
% 'bjb.*' run the transaction-workload bounds of Lazowska et al. (1984), Tables
% 5.1-5.2, which the closed-network references do not state.
if strcmp(family,'ba') && isa(self.model,'Network')
    snb = self.model.getStruct(false);
    if snb.nclasses == 1 && all(isinf(snb.njobs))
        mb = ba_resolve_method(char(options.method));
        if startsWith(mb,'aba.')
            tokens{end+1} = 'aba.open';
        elseif startsWith(mb,'bjb.') && ~startsWith(mb,'bjbh')
            tokens{end+1} = 'bjb.open';
        end
    end
end

% AN LCFS-PR STATION UNDER SOLVERMAM is solved by Takine's matrix product form
% (solver_mam_basic), whichever method name reached it.
if strcmp(family,'mam') && isa(self.model,'Network')
    snl = self.model.getStruct(false);
    if any(snl.sched == SchedStrategy.LCFSPR)
        tokens{end+1} = 'mam.lcfspr';
    end
end

% A FLOW-EQUIVALENT SERVER WHOSE RATES ARE NOT PRODUCT-FORM. options.config.
% fes_solver solves the collapsed subsystem as built rather than by MVA; the
% decomposition is then the approximation of Lazowska et al. (1984), 8.5.
if strcmp(family,'ctmc') && isfield(options,'config') && isfield(options.config,'fes_solver') ...
        && ~isempty(options.config.fes_solver) && ~strcmpi(options.config.fes_solver,'mva') ...
        && isfield(options.config,'fes_stations') && ~isempty(options.config.fes_stations)
    tokens{end+1} = 'ctmc.fes.nonpf';
end

% THE BETHE ARM CARRIES ITS OBJECTIVE. The polytope, the quadratic reduction
% and the metric readout of 'qrf.bethe' are the QRF paper's; the functional
% minimised over them is the tree-reweighted free entropy, and the weight
% lambda = 1/M is chosen by the spanning-tree polytope condition of Wainwright,
% Jaakkola and Willsky. Both papers are needed to write the run up.
for ti = 1:numel(tokens)
    tk = char(tokens{ti});
    if strcmp(tk,'qrf.bethe') || strcmp(tk,'ba.qrf.bethe') || ...
            strcmp(tk,'qrf.bas.bethe') || strcmp(tk,'ba.qrf.bas.bethe')
        tokens{end+1} = 'qrf.trw'; %#ok<AGROW>
        break
    end
end

% THE LOAD-DEPENDENT DIVDIFF ROUTE CARRIES TWO PAPERS. The outer divided
% difference over the class populations is Casale (SIGMETRICS 2017); only the
% single-class kernel it substitutes is the limited load-dependent closed form
% of Casale, Harrison and Ong. A run write-up needs both.
for ti = 1:numel(tokens)
    tk = char(tokens{ti});
    if strcmp(tk,'divdiff.ld') || strcmp(tk,'nc.divdiff.ld')
        tokens{end+1} = 'divdiff'; %#ok<AGROW>
        break
    end
end

% THE RCAT ROUTE CARRIES ITS QBD, and a user writing the run up needs it: every
% isolated component is a quasi-birth-death process over (queue length, phase),
% and its open tail is Neuts' rate matrix R rather than a scalar ratio.
for ti = 1:numel(tokens)
    tk = char(tokens{ti});
    if any(strcmp(tk, {'inap','inaprc','inapinf', ...
                       'ag.inap','ag.inaprc','ag.inapinf', ...
                       'mam.inap','mam.inaprc','mam.inapinf'}))
        tokens{end+1} = 'rcat.qbd'; %#ok<AGROW>
        break
    end
end

% THE DAE ROUTE CARRIES THREE METHODS BESIDE ITS CLOSURE, and a user writing the
% run up needs all three: the Rosenbrock integrator that takes the singular mass
% matrix, the active set that decides which capacity limits bind, and -- when a
% finite horizon was asked for with a cap present -- the event location that cuts
% the trajectory into segments.
isDae = false;
for ti = 1:numel(tokens)
    tk = char(tokens{ti});
    if strcmp(tk,'dae') || (numel(tk) > 4 && strcmp(tk(end-3:end), '.dae'))
        isDae = true;
        break
    end
end
if isDae
    tokens{end+1} = 'dae.integrator';
    if isa(self.model,'Network')
        snc = self.model.getStruct;
        % a cap the population cannot reach is not a cap: REFRESHCAPACITY derives a
        % FINITE classcap at every station of every closed model, so finiteness
        % alone would report the active set for models that have no constraint
        hasCap = isfield(snc,'nregions') && ~isempty(snc.nregions) && snc.nregions > 0;
        if ~hasCap && isfield(snc,'cap')
            hasCap = any(isfinite(snc.cap(:)) & snc.cap(:) < sum(snc.njobs));
        end
        if ~hasCap && isfield(snc,'classcap')
            for rr = 1:min(size(snc.classcap,2), numel(snc.njobs))
                if any(isfinite(snc.classcap(:,rr)) & snc.classcap(:,rr) < snc.njobs(rr))
                    hasCap = true;
                    break
                end
            end
        end
        if hasCap
            tokens{end+1} = 'dae.activeset';
            if isfield(options,'timespan') && numel(options.timespan) > 1 && isfinite(options.timespan(2))
                tokens{end+1} = 'dae.events';
            end
        end
    end
end

% THE LDQBD METHOD CARRIES A SECOND CONSTRUCTION when the queue is a multiserver
% with phase-type service: the level's inner coordinate is then the MULTISET of
% the phases the busy servers sit in, which is Asmussen and Moller's state space
% rather than Phung-Duc's recursion. Only that shape uses it -- exponential
% service, or a single server, needs no configuration coordinate at all.
isLdqbd = false;
for ti = 1:numel(tokens)
    tk = char(tokens{ti});
    if strcmp(tk,'ldqbd') || (numel(tk) > 6 && strcmp(tk(end-5:end), '.ldqbd'))
        isLdqbd = true;
        break
    end
end
if isLdqbd && isa(self.model,'Network')
    snq = self.model.getStruct;
    % a Delay carries nservers = Inf and the open Source is exponential by the
    % method's own guard, so a finite c > 1 with a non-EXP process is the queue
    isMultiserver = any(isfinite(snq.nservers(:)) & snq.nservers(:) > 1);
    isPHservice = any(any(snq.procid ~= ProcessType.EXP & isfinite(snq.rates) & snq.rates > 0));
    if isMultiserver && isPHservice
        tokens{end+1} = 'ldqbd_mphc';
    end
end

% EXACT MVA IS TWO PAPERS, and which one runs is a property of the MODEL, not of
% the method name the user asked for. pfqn_mvams sends a model that has an open
% class AND a multiserver station to pfqn_mvaldms, i.e. to Bruell-Balbo-Afshari's
% effective-capacity recursion; everything else reaches Reiser-Lavenberg. Without
% this the open multiserver route -- which dispatch takes on its own since
% 2026-09-12 -- would be written up under the wrong reference.
if strcmp(family,'mva') && isa(self.model,'Network')
    isExact = false;
    for ti = 1:numel(tokens)
        tk = char(tokens{ti});
        if strcmp(tk,'mva.exact') || strcmp(tk,'exact')
            isExact = true;
            break
        end
    end
    if isExact
        snq = self.model.getStruct;
        hasOpenClass = any(isinf(snq.njobs(:)));
        hasMultiserver = any(isfinite(snq.nservers(:)) & snq.nservers(:) > 1);
        if hasOpenClass && hasMultiserver
            tokens{end+1} = 'mvaldmx';
        end
    end
end

% THE TBI ROUTE CARRIES ITS RELAXATION SCHEME: the cell decomposition is one
% method and the sweep that reconciles the cells is another, so a user writing
% the run up needs Lelarasmee's waveform relaxation beside the TBI paper.
isTbi = false;
for ti = 1:numel(tokens)
    tk = char(tokens{ti});
    if strcmp(tk,'tbi') || (numel(tk) > 4 && strcmp(tk(end-3:end), '.tbi'))
        isTbi = true;
        break
    end
end
if isTbi
    tokens{end+1} = 'tbi.relaxation';
end

% THE COUPLED LAYERED TRANSIENT IS THE SAME RELAXATION over the LQN ensemble.
% It only runs when a finite horizon was asked for: without one getTranAvg
% falls back to the decoupled, frozen-demand transient and no sweep happens.
if strcmp(family,'ln') && isfield(options,'timespan') && numel(options.timespan) >= 2 ...
        && all(isfinite(options.timespan))
    lnTran = 'coupled'; % SolverLN.getTranAvg default
    if isfield(options,'config') && isfield(options.config,'ln_transient') ...
            && ~isempty(options.config.ln_transient)
        lnTran = char(options.config.ln_transient);
    end
    if strcmpi(lnTran,'coupled')
        tokens{end+1} = 'ln.transient.coupled';
    end
end

% the layering strategy of a layered solve, when it is not the default one
if strcmp(family,'ln') && isfield(options,'config') && isfield(options.config,'layering') ...
        && any(strcmpi(options.config.layering, {'flat','squashed'}))
    tokens{end+1} = 'ln.flat';
end

% the encoding the layered solve actually BUILT, which the 'srvn' alias resolves
% at layer build time and which options.method therefore does not name
if strcmp(family,'ln') && isprop(self,'lnmethod') && ~isempty(self.lnmethod)
    addMethodToken(self.lnmethod);
end

% THE INTERLOCK CORRECTION IS A METHOD OF ITS OWN, not a variant of the encoding:
% it changes what a layer's client population represents, and config.interlocking
% can switch it off entirely, so it is reported beside lnmethod rather than
% through it. SolverLN.interlockMethod is what was BUILT, after the master
% switch, the encoding and the model features have had their say, so a model
% whose request was downgraded reports the correction it actually received.
%
% NOT CURRENTLY REACHABLE, and neither are the three LN blocks above it.
% SolverLN descends from EnsembleSolver, not from NetworkSolver, so it inherits
% no citations() at all and `family` can never take the value 'ln' here
% (measured 2026-09-13: ismethod('SolverLN','citations') is 0). The registry
% entry itself IS live -- line_citations({'ln.interlock.refpath'}) resolves it --
% so attribution is not lost, only this accessor. The fix is to lift this whole
% body into a plain function and delegate to it from both @NetworkSolver and a
% new @SolverLN/citations.m, which is the only shape with one source of truth;
% it is deliberately not done here because it changes the citations entry point
% of every solver. See _kb/06-solver-catalog.md (LN section).
if strcmp(family,'ln') && isprop(self,'interlockMethod') && ~isempty(self.interlockMethod)
    switch char(self.interlockMethod)
        case 'ilrate'
            tokens{end+1} = 'ln.interlock';
            tokens{end+1} = 'ln.interlock.rate';
        case 'refpath'
            tokens{end+1} = 'ln.interlock';
            tokens{end+1} = 'ln.interlock.refpath';
    end
end

% the fork-join transformation, when the model has one
if isa(self.model,'Network') && self.model.hasFork
    fjm = 'mmt';
    if isfield(options,'config') && isfield(options.config,'fork_join') && ~isempty(options.config.fork_join)
        fjm = options.config.fork_join;
        if any(strcmpi(fjm, {'default','fjt'}))
            fjm = 'mmt';
        elseif strcmpi(fjm, 'heidelberger-trivedi')
            fjm = 'ht';
        end
    end
    tokens{end+1} = fjm;
    % a quorum join is a second method on top of the transformation: the
    % synchronisation delay it charges is an order statistic, not a maximum
    if sn_has_quorum_join(self.model.getStruct)
        tokens{end+1} = 'quorum';
    end
end

% round-robin with a finite quantum (Haverkort 1998, Sect. 6.4), when the
% model has an RR station: the time-slice discipline the run encoded
if isa(self.model,'Network')
    snq = self.model.getStruct;
    if any(snq.sched == SchedStrategy.RR)
        tokens{end+1} = 'rr';
    end
end

% AN NNPP ARRIVAL STREAM is generated by thinning (Lewis-Shedler), and by
% SCIATA (Liu, Kuhl, Liu, Wilson) when its dispersion ratio sn.proc{i}{r}{4}
% is not 1. A dispersion that cannot be read is attributed to both.
if isa(self.model,'Network')
    try
        snn = self.model.getStruct;
        [inn, rnn] = find(snn.procid == ProcessType.NNPP);
        if ~isempty(inn)
            tokens{end+1} = 'nnpp';
            for ki = 1:numel(inn)
                pc = snn.proc{inn(ki)}{rnn(ki)};
                if ~iscell(pc) || numel(pc) < 4 || pc{4} ~= 1
                    tokens{end+1} = 'sciata'; %#ok<AGROW>
                    break
                end
            end
        end
    catch
        % a model that cannot report its struct contributes no token
    end
end

% the delayed-hit (retrieval-system) cache analyzers, when the model has one: both
% MVA paths (open and closed) run the FPI, while NC evaluates the exact constant
if any(strcmp(family, {'mva','nc'})) && isa(self.model,'Network')
    snr = self.model.getStruct;
    ci_cache = find(snr.nodetype == NodeType.Cache, 1);
    if ~isempty(ci_cache) && isfield(snr.nodeparam{ci_cache}, 'retrievalSystemCapacity') ...
            && ~isempty(snr.nodeparam{ci_cache}.retrievalSystemCapacity) ...
            && any(snr.nodeparam{ci_cache}.retrievalSystemCapacity > 0)
        if strcmp(family,'mva')
            tokens{end+1} = 'retrieval.fpi';
        else
            tokens{end+1} = 'retrieval.exact';
        end
    end
end

% the random-environment image of the MAP/MMPP processes, when the run was
% dispatched through it rather than solving the model natively
if self.hasAvgResults() && isfield(self.result,'Avg') && isfield(self.result.Avg,'method') ...
        && contains(char(self.result.Avg.method), 'env.')
    tokens{end+1} = 'env';
    tokens{end+1} = 'map2renv';
    if contains(char(self.result.Avg.method), 'env.dec')
        tokens{end+1} = 'env.dec';
    else
        tokens{end+1} = 'env.avg';
    end
end

% the exact class-deadline tardiness of the MVA priority M/M/c arm (getAvgTard)
if self.hasAvgResults() && isfield(self.result,'Avg') && isfield(self.result.Avg,'SysTard') ...
        && ~isempty(self.result.Avg.SysTard) && strcmp(family, 'mva')
    tokens{end+1} = 'mmc.prio.tard';
end

% the percentile method of the last getPerctRespT call, if any
% The MVA polling analyzer reports 'stationtime' for every polling type; a
% polling table or a k-limited station with K>1 is answered by its own
% formula, so the model says which one ran.
if strcmp(family, 'mva') && isa(self.model,'Network') && self.hasAvgResults() ...
        && isfield(self.result,'Avg') && isfield(self.result.Avg,'method') ...
        && contains(char(self.result.Avg.method), 'stationtime')
    snp = self.model.getStruct;
    for ist = find(snp.sched(:)' == SchedStrategy.POLLING)
        npc = snp.nodeparam{snp.stationToNode(ist)};
        for r = 1:numel(npc)
            if ~isstruct(npc{r}) || ~isfield(npc{r},'pollingType')
                continue
            end
            if isfield(npc{r},'pollingTable') && ~isempty(npc{r}.pollingTable)
                tokens{end+1} = 'polling.table'; %#ok<AGROW>
            elseif PollingType.toId(npc{r}.pollingType) == PollingType.KLIMITED ...
                    && isfield(npc{r},'pollingPar') && ~isempty(npc{r}.pollingPar) && npc{r}.pollingPar > 1
                tokens{end+1} = 'polling.klimited'; %#ok<AGROW>
            end
            break
        end
    end
end

if ~isempty(self.lastPerctMethod)
    tokens{end+1} = self.lastPerctMethod;
end

% the permanent engine of the last getProbSysMarg call, if any. The identity
% behind the metric is Ryser's expansion in every case, so 'perm' is reported
% alongside the estimator that evaluated it.
if ~isempty(self.lastPermEngine)
    tokens{end+1} = 'perm';
    if ~strcmpi(self.lastPermEngine,'exact')
        tokens{end+1} = ['perm.' lower(self.lastPermEngine)];
    end
end

entries = line_citations(tokens);

if nargout == 0
    if isempty(entries)
        line_printf('No algorithm references recorded for this run.\n');
    else
        % The bibliography key (.key) is kept on the struct for programmatic
        % lookup in doc/latex/biblio.bib, but it is internal shorthand and is
        % not shown: a user reads the reference, not 'Sch79'.
        for i = 1:numel(entries)
            line_printf('%s\n    covers: %s\n', entries(i).ref, entries(i).covers);
        end
    end
    clear entries
end
end
