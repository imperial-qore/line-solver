classdef Result
    % line-cli JSON payloads back into MATLAB matrices, events and cache
    % results. Part of the CPPLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function restoreCacheResults(results, model)
            % RESTORECACHERESULTS(RESULTS, MODEL)
            % Write the C++ per-Cache results back onto the MATLAB Cache nodes.
            %
            % A cache's hit, miss and delayed-hit fractions and its retrieval
            % latency are SOLVER RESULTS, not model state: getAvgCacheTable reads
            % them off the node. Solving in the C++ engine used to leave the
            % node untouched, so the table reported whatever the PREVIOUS solver
            % had written -- on retrieval_simple the MVA and NC tables were both
            % the LDES table, identical to five digits, and nothing in those two
            % rows was being measured at all.
            %
            % ABSENT MUST CLEAR, NOT KEEP. Every field is written on every
            % solve, [] included, mirroring the lang='java' path
            % (SolverMVA/runAnalyzer.m:68-75). Writing only the fields the
            % engine filled is what let one solver's delayed-hit fraction
            % survive into another solver's row.
            % The block rides INSIDE the "avg" payload, not beside it: line-cli
            % merges `extra` into the analysis object, the way it already does
            % for ListCost (line_cli.cpp:448). Reading it at envelope level
            % finds nothing and silently restores no cache result at all.
            if ~isa(model, 'Network')
                return
            end
            entries = {};
            if isstruct(results) && isfield(results, 'avg')
                table = results.avg;
                if isstruct(table) && isfield(table, 'Cache')
                    entries = table.Cache;
                end
            end
            % NO BLOCK MEANS THE SOLVER MEASURED NOTHING, WHICH MUST CLEAR. This
            % used to return here, and a solver with no cache branch then left
            % the node holding the previous solver's split -- which is how the
            % MVA and NC rows printed the LDES table. Falling through with an
            % empty list writes [] to every field, so getAvgCacheTable reports
            % NaN and the row disappears, as it does natively.
            if isstruct(entries)
                entries = num2cell(entries);
            end
            if ~iscell(entries)
                entries = {};
            end
            nodes = model.getNodes;
            changed = false;
            % Driven by the MODEL's Cache nodes, not by the payload's entries, so
            % that a cache the solver said nothing about is CLEARED rather than
            % left alone.
            for ind = 1:numel(nodes)
                if ~isa(nodes{ind}, 'Cache')
                    continue
                end
                % MATCHED BY NAME. `e.node` indexes the CLI's OWN node order,
                % which is not this model's: on retrieval_simple the Cache is 2
                % here and 4 there, so an index match landed on the Sink and
                % restored nothing at all.
                e = [];
                for k = 1:numel(entries)
                    c = entries{k};
                    if isstruct(c) && isfield(c, 'name') && ...
                            strcmp(char(c.name), nodes{ind}.getName())
                        e = c;
                        break
                    end
                end
                hit = []; miss = []; dhit = []; residt = [];
                dhq = []; dhqf = [];
                if ~isempty(e)
                    hit = CPPLINE.cacheField(e, 'HitProb');
                    miss = CPPLINE.cacheField(e, 'MissProb');
                    if isempty(miss) && ~isempty(hit)
                        miss = 1 - hit;
                    end
                    dhit = CPPLINE.cacheField(e, 'DelayedHitProb');
                    residt = CPPLINE.cacheField(e, 'ResidT');
                    % Per-item delayed-hit queue lengths, the two DelayedHitQLen
                    % columns of getAvgItemTable. Only the exact chain computes
                    % them, so they are absent from every other C++ solve and
                    % must then CLEAR, like every field above.
                    dhq = CPPLINE.cacheField(e, 'DelayedHitQLen');
                    dhqf = CPPLINE.cacheField(e, 'DelayedHitQLenFull');
                end
                changed = changed || ~isempty(hit) || ~isempty(nodes{ind}.getHitRatio());
                nodes{ind}.setResultHitProb(hit);
                nodes{ind}.setResultMissProb(miss);
                nodes{ind}.setResultDelayedHitProb(dhit);
                nodes{ind}.setResultResidT(residt);
                nodes{ind}.setResultDelayedHitQLen(dhq, dhqf);
            end
            if changed
                % The visits carrying the hit and miss classes are derived from
                % the split, so the struct has to be refreshed hard or a Router
                % downstream of the cache keeps link()'s uniform guess. Same
                % reason as PYLINE.restoreCacheResults. A CLEAR refreshes too:
                % leaving the derived visits behind is the same staleness in the
                % struct that the clear just removed from the node.
                model.refreshStruct(true);
            end
        end

        function v = cacheField(e, name)
            % V = CACHEFIELD(E, NAME)
            % A per-class cache result as a row vector, [] when the solver
            % computed none. The empty is the point: it CLEARS a stale value.
            v = [];
            if isfield(e, name)
                v = CPPLINE.jsonNumericList(e.(name));
                if ~isempty(v)
                    v = v(:)';
                end
            end
        end

        function [QN, UN, RN, TN, AN, WN] = avgMatrices(results, sn)
            % [QN,UN,RN,TN,AN,WN] = AVGMATRICES(RESULTS, SN)
            % Reduce a line-cli avg payload to station x class metric matrices.
            %
            % ROWS ARE KEYED BY NAME, never by position: the CLI emits the
            % stations in the order the model.json declares them, which is the
            % NODE order, while the matrices are indexed by STATION. Reading
            % them positionally would put a station's numbers on another
            % station's row on any model with a non-station node before a
            % station (a Source, a Router, a ClassSwitch).
            if ~isstruct(results) || ~isfield(results, 'avg')
                line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli did not answer -a avg (keys: %s).'], ...
                    strjoin(fieldnames(results)', ', ')));
            end
            table = results.avg;
            if ~isstruct(table) || ~isfield(table, 'QLen')
                line_error('LINE:external:Cpp', 'CPPLINE', 'line-cli did not return a structured AvgTable.');
            end

            M = sn.nstations;
            K = sn.nclasses;
            QN = zeros(M, K); UN = zeros(M, K); RN = zeros(M, K);
            TN = zeros(M, K); AN = zeros(M, K); WN = zeros(M, K);

            % node name -> station index, from the struct's own hashing maps
            nodeToStation = sn.nodeToStation(:);
            stationOfName = configureDictionary('string', 'double');
            for nd = 1:sn.nnodes
                st = nodeToStation(nd);
                if st >= 1
                    stationOfName(string(sn.nodenames(nd))) = st;
                end
            end
            classOfName = configureDictionary('string', 'double');
            for r = 1:K
                classOfName(string(sn.classnames(r))) = r;
            end

            stations = CPPLINE.jsonStringList(table.Station);
            jobclasses = CPPLINE.jsonStringList(table.JobClass);
            qlen = CPPLINE.jsonNumericList(table.QLen);
            util = CPPLINE.jsonNumericList(table.Util);
            respt = CPPLINE.jsonNumericList(table.RespT);
            residt = CPPLINE.jsonNumericList(table.ResidT);
            arvr = CPPLINE.jsonNumericList(table.ArvR);
            tput = CPPLINE.jsonNumericList(table.Tput);

            for i = 1:numel(stations)
                sname = string(stations{i});
                cname = string(jobclasses{i});
                if ~isKey(stationOfName, sname) || ~isKey(classOfName, cname)
                    continue
                end
                st = stationOfName(sname);
                cl = classOfName(cname);
                QN(st, cl) = qlen(i);
                UN(st, cl) = util(i);
                RN(st, cl) = respt(i);
                WN(st, cl) = residt(i);
                AN(st, cl) = arvr(i);
                TN(st, cl) = tput(i);
            end

            % FINITE-CAPACITY REGIONS RIDE PAST THE LAST STATION. getAvgNode
            % reads self.result.Avg rows nstations+1 .. nstations+nregions for
            % the FCR pseudo-nodes and getAvgNodeTable then drops any node whose
            % metrics are all zero, so a bridge that returned only the station
            % rows deleted the FCR row from the node table outright
            % (fcr_mm1waitq[M2C], 'row FCR1 missing'). line-cli carries them in
            % the avg payload's FCR block, in the region order the struct
            % declares.
            F = 0;
            if isfield(sn, 'nregions') && ~isempty(sn.nregions)
                F = double(sn.nregions);
            end
            if F > 0 && isfield(table, 'FCR') && isstruct(table.FCR) ...
                    && isfield(table.FCR, 'QLen')
                fq = CPPLINE.jsonNumericList(table.FCR.QLen);
                fu = CPPLINE.jsonNumericList(table.FCR.Util);
                fr = CPPLINE.jsonNumericList(table.FCR.RespT);
                fw = CPPLINE.jsonNumericList(table.FCR.ResidT);
                fa = CPPLINE.jsonNumericList(table.FCR.ArvR);
                ft = CPPLINE.jsonNumericList(table.FCR.Tput);
                QN = [QN; zeros(F, K)]; UN = [UN; zeros(F, K)];
                RN = [RN; zeros(F, K)]; WN = [WN; zeros(F, K)];
                AN = [AN; zeros(F, K)]; TN = [TN; zeros(F, K)];
                for f = 1:F
                    for cl = 1:K
                        j = (f - 1) * K + cl;   % row-major, as the CLI writes it
                        if j > numel(fq)
                            continue
                        end
                        QN(M + f, cl) = fq(j);
                        UN(M + f, cl) = fu(j);
                        RN(M + f, cl) = fr(j);
                        WN(M + f, cl) = fw(j);
                        AN(M + f, cl) = fa(j);
                        TN(M + f, cl) = ft(j);
                    end
                end
            end
        end

        function c = jsonStringList(v)
            % C = JSONSTRINGLIST(V)
            % Normalize a jsondecode'd JSON array of strings to a cellstr. A
            % one-element array decodes to a char row and an all-equal-length
            % array may decode to a char matrix, so neither shape may be assumed.
            if iscell(v)
                c = cellfun(@char, v, 'UniformOutput', false);
                c = c(:)';
            elseif isstring(v)
                c = cellstr(v(:)');
            elseif ischar(v)
                if size(v, 1) > 1
                    c = cellstr(v)';
                else
                    c = {v};
                end
            else
                c = {};
            end
        end

        function x = jsonNumericList(v)
            % X = JSONNUMERICLIST(V)
            % Normalize a jsondecode'd JSON array of numbers to a row vector,
            % mapping a JSON null (which arrives as an empty cell entry) to 0.
            % An INFINITY crosses as the string 'Infinity'/'-Infinity', since
            % JSON has no infinite literal; read as a name and defaulted to 0 it
            % turns a queue at its stability boundary into an idle one.
            if iscell(v)
                x = zeros(1, numel(v));
                for k = 1:numel(v)
                    if ischar(v{k}) || isstring(v{k})
                        x(k) = CPPLINE.jsonNumericScalar(v{k});
                    elseif isempty(v{k}) || ~isnumeric(v{k})
                        x(k) = 0;
                    else
                        x(k) = double(v{k}(1));
                    end
                end
            else
                x = double(v(:)');
            end
        end

        function v = jsonNumericScalar(x)
            % V = JSONNUMERICSCALAR(X)
            % One wire value as a double: the non-finite string spellings both
            % CLIs emit, or str2double for anything else numeric-looking.
            %
            % A NUMBER IS RETURNED AS ITSELF, and reaching char() with one was a
            % silent zero: jsondecode gives a double for an ordinary JSON
            % number, char(0.2231) is the character at CODE POINT 0, str2double
            % of that empty string is NaN, and the NaN branch below floored it
            % to 0. Every scalar read through here -- ProbSys, ProbSysAggr,
            % logNormConstAggr -- therefore came back 0 whatever the engine
            % said, and 0 is a legal probability, so nothing complained.
            if isnumeric(x) || islogical(x)
                if isempty(x)
                    v = 0;
                else
                    v = double(x(1));
                end
                return
            end
            s = strtrim(char(x));
            switch s
                case {'Infinity','inf','Inf'}
                    v = Inf;
                case {'-Infinity','-inf','-Inf'}
                    v = -Inf;
                case {'NaN','nan'}
                    v = NaN;
                otherwise
                    v = str2double(s);
                    if isnan(v)
                        v = 0;
                    end
            end
        end

        function v = probEntry(p, field, ist, solverName, method)
            % V = PROBENTRY(P, FIELD, IST, SOLVERNAME, METHOD)
            % One station's entry of a -a prob vector, or a named refusal when
            % the solver's arm does not report that view at all.
            v = [];
            if isfield(p, field)
                v = p.(field);
            end
            if isempty(v)
                CPPLINE.cppUnsupported(solverName, method, sprintf(['line-cli''s -a prob ' ...
                    'answer for this solver carries no %s column: the aggregate law it ' ...
                    'reports has no detailed counterpart'], field));
            end
            if ist < 1 || ist > numel(v)
                line_error('LINE:input:Argument', 'CPPLINE', sprintf('station index %d is outside 1..%d.', ist, numel(v)));
            end
            v = v(ist);
        end

        function idx = sampleEventIndices(v)
            % IDX = SAMPLEEVENTINDICES(V)
            % The `event` column of -a sample as one-based synchronization
            % indices, with NaN where the walk absorbed.
            %
            % NOT jsonNumericList: that maps a JSON null to 0, and a 0 here
            % becomes index 1 after the base shift -- naming a synchronization
            % that did not fire, at the one step where none did.
            if iscell(v)
                idx = nan(1, numel(v));
                for k = 1:numel(v)
                    if ~isempty(v{k}) && isnumeric(v{k})
                        idx(k) = double(v{k}(1)) + 1;
                    end
                end
            elseif isempty(v)
                idx = [];
            else
                idx = double(v(:)') + 1;
            end
        end

        function E = syncEvents(sn, eventIdx, t)
            % E = SYNCEVENTS(SN, EVENTIDX, T)
            % The sample getters' `event` cell: every active and passive arm of
            % each fired synchronization, stamped with the epoch it fired at.
            %
            % The synchronization DESCRIPTORS are model structure and are read
            % from sn, as the native getters read them; what the C++ decided is
            % WHICH one fired and WHEN, and that is what eventIdx and t carry.
            E = {};
            for e = 1:numel(eventIdx)
                if ~isfinite(eventIdx(e)) || eventIdx(e) < 1 || eventIdx(e) > numel(sn.sync)
                    continue
                end
                s = sn.sync{eventIdx(e)};
                for a = 1:numel(s.active)
                    E{end+1} = s.active{a}; %#ok<AGROW>
                    E{end}.t = t(e);
                end
                for p = 1:numel(s.passive)
                    E{end+1} = s.passive{p}; %#ok<AGROW>
                    E{end}.t = t(e);
                end
            end
        end

        function M = rowsToMatrix(v)
            % M = ROWSTOMATRIX(V)
            % A matrix sent as an array of row arrays. jsondecode already
            % collapses a rectangular one into a numeric matrix, so this only
            % has to reassemble the cell form and keep the empty case 0x0.
            if isempty(v)
                M = [];
            elseif iscell(v)
                rows = cellfun(@(r) CPPLINE.jsonNumericList(r), v(:)', 'UniformOutput', false);
                M = vertcat(rows{:});
            else
                M = double(v);
            end
        end

        function F = auxFiltFromPayload(gen, key, n)
            % F = AUXFILTFROMPAYLOAD(GEN, KEY, N)
            % Rebuild an {nstations x nclasses} cell of sparse matrices from the
            % wire's per-(station,class) triplet blocks. Each block carries its
            % own Station and Class fields, 0-based like every other index on
            % this transport.
            F = {};
            if ~isfield(gen, key)
                return
            end
            blocks = gen.(key);
            if isstruct(blocks)
                blocks = num2cell(blocks);
            end
            for b = 1:numel(blocks)
                blk = blocks{b};
                i = double(blk.Station) + 1;
                r = double(blk.Class) + 1;
                F{i,r} = CPPLINE.denseFromTriplets(blk, n); %#ok<AGROW>
            end
            for i = 1:size(F,1)
                for r = 1:size(F,2)
                    if isempty(F{i,r})
                        F{i,r} = sparse(n, n);
                    end
                end
            end
        end

        function M = denseFromTriplets(payload, n)
            % M = DENSEFROMTRIPLETS(PAYLOAD, N)
            % Rebuild an (n x n) sparse matrix from the wire's From/To/Rate
            % triplets, whose indices are 0-based.
            rows = []; cols = []; vals = [];
            if isfield(payload, 'From'),  rows = CPPLINE.jsonNumericList(payload.From); end
            if isfield(payload, 'To'),    cols = CPPLINE.jsonNumericList(payload.To);   end
            if isfield(payload, 'Rate'),  vals = CPPLINE.jsonNumericList(payload.Rate); end
            if numel(rows) ~= numel(cols) || numel(cols) ~= numel(vals)
                line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli sent %d row indices, %d column ' ...
                    'indices and %d rates for one sparse matrix; the triplets must be of ' ...
                    'one length.'], numel(rows), numel(cols), numel(vals)));
            end
            M = sparse(rows(:) + 1, cols(:) + 1, vals(:), n, n);
        end

        function v = jsonScalar(s, field)
            % V = JSONSCALAR(S, FIELD)
            % A numeric field of a jsondecode'd row, NaN when absent or null.
            v = NaN;
            if isstruct(s) && isfield(s, field)
                x = s.(field);
                if ischar(x) || isstring(x)
                    v = CPPLINE.jsonNumericScalar(x);
                elseif isnumeric(x) && ~isempty(x)
                    v = double(x(1));
                end
            end
        end

    end
end
