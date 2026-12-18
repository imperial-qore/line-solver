function refreshForkJoinVisits(self)
% REFRESHFORKJOINVISITS(SELF)
%
% Applies the fork-join corrections to the visits of a compiled model:
% the single-token station visits of every chain that crosses a Fork, and
% the node visits of the auxiliary classes of the MMT transformation summed
% into the classes they mirror. sn_refresh_visits knows neither, so the step
% runs at the end of refreshStruct AND after every later refreshChains: a
% caller that re-solves the routing chain of a compiled model (SolverLN on a
% layer, the solvers after a routing update) would otherwise be left with
% mean-flow visits, which doubles or halves ResidT at the stations of a
% branch (fj_cs_postfork, fj_twoclasses_forked, fj_basic_nesting).
%
% It reads sn.nodeparam, so the struct must be compiled.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

sn = self.sn;
if any(sn.nodetype == NodeType.Fork) && ~self.isFJAugmented
    % Station visits of a chain crossing a Fork come from the single-token
    % Petri net: the mean-flow rule of sn_refresh_visits puts 1 at every visited
    % station, which is wrong under a routing choice, a loop or a bypass inside
    % a branch, a partial fork or a random task count. It runs here, after
    % refreshLocalVars, because it reads the Fork and Join parameters. The MMT
    % model has no Fork (mmt turns each into a Router), so it never recurses.
    [spnNodeVisits, spnVisits, spnStatus] = sn_fj_visits_spn(sn);
    for c=1:sn.nchains
        if strcmp(spnStatus{c}, 'ok')
            if any(any(spnNodeVisits{c}(sn.nodetype == NodeType.Fork, :)))
                self.sn.visits{c}(:, sn.inchain{c}) = spnVisits{c}(:, sn.inchain{c});
            end
        elseif ~strcmp(spnStatus{c}, 'empty')
            line_warning('refreshStruct', sprintf('Chain %d keeps the mean-flow visits (%s).\n', c, spnStatus{c}));
        end
    end
    sn = self.sn;
end

if any(sn.fj(:)) && ~self.isFJAugmented % if there are forks
    % Recompute visits post-mmt: sum auxiliary-class visits into originals (skipped on FJ tag-augmented copies) -- see _kb/04-networkstruct.md
    %try
    [nonfjmodel, fjclassmap, forkmap, fanOut] = ModelAdapter.mmt(self);
    if any(fanOut==1)
        % in this case, one of the forks is degenerate with a single
        % outgoing link so no visit correction is needed
        line_warning('refreshStruct','The specified fork-join topology has partial support, only SolverJMT simulation results may be reliable.\n');
        %    return;
    end
    fsn = nonfjmodel.getStruct();
    for new_chain=(sn.nchains+1):fsn.nchains
        anyAuxClass = fsn.inchain{new_chain}(1);
        origFork = forkmap(anyAuxClass);
        origChain = find(sn.chains(:,fjclassmap(anyAuxClass))); % original chain of the class
        fsn.nodevisits{new_chain}(fsn.nodetype == NodeType.Source | fsn.nodetype == NodeType.Sink | fsn.nodetype == NodeType.Fork,:) = 0;
        Vaux = fsn.nodevisits{new_chain}(:,fsn.inchain{new_chain});
        if fsn.nnodes ~= sn.nnodes
            % Build mapping from fsn nodes to sn nodes by name
            % This handles cases where ClassSwitch/Source/Sink differ between models
            VauxMapped = zeros(sn.nnodes, size(Vaux,2));
            for fsnRow = 1:fsn.nnodes
                nodeName = fsn.nodenames{fsnRow};
                snRow = find(strcmp(sn.nodenames, nodeName), 1);
                if ~isempty(snRow)
                    % This fsn node exists in sn - copy its visit data
                    VauxMapped(snRow, :) = Vaux(fsnRow, :);
                end
                % Nodes not in sn (ClassSwitch, Source, Sink) are skipped
            end
            Vaux = VauxMapped;
        end
        X = sn.nodevisits{origChain};
        for jaux=1:length(fsn.inchain{new_chain})
            % Pair via fjclassmap explicitly; positional pairing against sn.inchain{origChain} breaks under mmt confinement -- see _kb/04-networkstruct.md
            a = fsn.inchain{new_chain}(jaux);
            if a > length(fjclassmap) || fjclassmap(a) <= 0
                continue; % not an auxiliary class
            end
            j = fjclassmap(a); % original class mirrored by aux class a
            self.sn.nodevisits{origChain}(:,j) = sn.nodeparam{origFork}.fanOut*(X(:,j) + Vaux(:,jaux));
        end
    end
end

end
