classdef CacheCodec < linemodel.NodeCodecBase
    % CACHECODEC  model.json codec of Cache, the cache: items, lists,
    % replacement, hit/miss classes, popularity, access costs and retrieval
    % system.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Cache'}; end
        function c = types(), c = {'Cache'}; end

        function node = create(model, nd, name)
            % Accept both nested MATLAB (nd.cache.items/capacity/replacement) and flat JAR/Python (nd.numItems/...) schema
            cc = struct();
            if isfield(nd, 'cache')
                cc = nd.cache;
            end
            nitems = 10;
            if isfield(cc, 'items'), nitems = cc.items;
            elseif isfield(nd, 'numItems'), nitems = nd.numItems; end
            cap = 1;
            if isfield(cc, 'capacity'), cap = cc.capacity;
            elseif isfield(nd, 'itemLevelCap'), cap = nd.itemLevelCap(:)'; end
            replStr = 'LRU';
            if isfield(cc, 'replacement'), replStr = cc.replacement;
            elseif isfield(nd, 'replacementStrategy'), replStr = nd.replacementStrategy; end
            replId = linemodel.str_to_repl_id(replStr);
            node = Cache(model, name, nitems, cap, replId);
        end

        function nj = encode(node, nj, ctx)
            nodes = ctx.nodes;
            classes = ctx.classes;
            K = ctx.K;
            % Cache config
            cc = configureDictionary('string','cell');
            cc{'items'} = node.items.nitems;
            ilc = node.itemLevelCap;
            % Replacement policy emitted verbatim; CLIMB is rewritten at solve time, never here -- see _kb/09-ldes-and-cache.md
            if isscalar(ilc)
                cc{'capacity'} = ilc;
            else
                cc{'capacity'} = ilc(:)';
            end
            cc{'replacement'} = linemodel.repl_to_str(node.replacestrategy);
            if isprop(node,'admissionProb') && ~isempty(node.admissionProb)
                cc{'admissionProb'} = node.admissionProb;
            end
            % per-item storage costs and per-list cost caps (ton21cache Sec. IX)
            if isprop(node,'itemSize') && ~isempty(node.itemSize)
                cc{'itemSizes'} = node.itemSize(:)';
            end
            if isprop(node,'costCap') && ~isempty(node.costCap)
                if isprop(node,'costCapGlobal') && node.costCapGlobal
                    cc{'costCaps'} = node.costCap(1);
                else
                    cc{'costCaps'} = node.costCap(:)';
                end
            end

            % Hit/miss class mappings
            hc = full(node.server.hitClass);
            mc = full(node.server.missClass);
            if ~isempty(hc) && any(hc > 0)
                hitMap = configureDictionary('string','cell');
                for hi = 1:length(hc)
                    if hc(hi) > 0 && hi <= K && hc(hi) <= K
                        hitMap{classes{hi}.name} = classes{hc(hi)}.name;
                    end
                end
                if numEntries(hitMap) > 0
                    cc{'hitClass'} = hitMap;
                end
            end
            if ~isempty(mc) && any(mc > 0)
                missMap = configureDictionary('string','cell');
                for mi = 1:length(mc)
                    if mc(mi) > 0 && mi <= K && mc(mi) <= K
                        missMap{classes{mi}.name} = classes{mc(mi)}.name;
                    end
                end
                if numEntries(missMap) > 0
                    cc{'missClass'} = missMap;
                end
            end

            % Read popularity distributions (setRead). popularity is keyed
            % (itemSetIndex, class), so emit only this cache's own row: with more than
            % one cache the other rows belong to other item sets.
            if ~isempty(node.popularity)
                popMap = configureDictionary('string','cell');
                pi = node.items.index;
                if pi <= size(node.popularity, 1)
                    for pj = 1:size(node.popularity, 2)
                        if ~isempty(node.popularity{pi, pj})
                            popDist = node.popularity{pi, pj};
                            dj = linemodel.DistCodec.encode(popDist);
                            if ~isempty(dj) && pj <= K
                                popMap{classes{pj}.name} = dj;
                            end
                        end
                    end
                end
                if numEntries(popMap) > 0
                    cc{'popularity'} = popMap;
                end
            end

            % Per-item classes of a cache network (Cache.setItemReadClasses): the item
            % each such class reads, so the mapping survives the JSON round trip.
            if isprop(node,'itemOfClass') && ~isempty(node.itemOfClass)
                itemClsMap = configureDictionary('string','cell');
                for pj = 1:min(numel(node.itemOfClass), K)
                    if node.itemOfClass(pj) > 0
                        itemClsMap{classes{pj}.name} = node.itemOfClass(pj);
                    end
                end
                if numEntries(itemClsMap) > 0
                    cc{'itemClass'} = itemClsMap;
                end
            end

            % Access-cost graph shared by all classes, or full per-class accessProb; default super-diagonal rebuilt on load
            if ~isempty(node.graph)
                gArr = cell(1, numel(node.graph));
                for gi = 1:numel(node.graph)
                    gArr{gi} = full(node.graph{gi});
                end
                cc{'accessGraph'} = gArr;
            elseif ~isempty(node.accessProb)
                [Kap, Nap] = size(node.accessProb);
                apArr = cell(1, Kap);
                for k1 = 1:Kap
                    rowArr = cell(1, Nap);
                    for k2 = 1:Nap
                        if ~isempty(node.accessProb{k1, k2})
                            rowArr{k2} = full(node.accessProb{k1, k2});
                        else
                            rowArr{k2} = [];
                        end
                    end
                    apArr{k1} = rowArr;
                end
                cc{'accessProb'} = apArr;
            end

            % Initial cache state [class counts | contents | retrieval bitmap]
            cacheState = node.getState;
            if ~isempty(cacheState)
                cc{'initialState'} = num2cell(double(full(cacheState(1, :))));
            end

            nj{'cache'} = cc;

            % Flat cache fields for the Java LineModelIO reader, mirrored from cc so both forms agree -- see _kb/09-ldes-and-cache.md
            nj{'numItems'} = double(node.items.nitems);
            nj{'itemLevelCap'} = num2cell(double(ilc(:)'));
            nj{'replacementStrategy'} = cc{'replacement'};
            flatKeys = {'hitClass', 'missClass', 'popularity', 'accessGraph', ...
                        'accessProb', 'initialState', 'admissionProb', 'itemClass'};
            for fk = 1:numel(flatKeys)
                if isKey(cc, flatKeys{fk})
                    nj{flatKeys{fk}} = cc{flatKeys{fk}};
                end
            end

            % Retrieval system flat block (setRetrievalSystem only) -- see _kb/09-ldes-and-cache.md
            if ~isempty(node.retrievalSystemCapacity) && node.retrievalSystemCapacity > 0
                byClass = configureDictionary('string','cell');
                nItemsR = node.items.nitems;
                rc = node.server.retrievalClasses;
                qKeys = keys(node.retrievalSystemQueueIndices);
                for kk = 1:numel(qKeys)
                    key0 = qKeys(kk);                 % jobinClass.index - 1 (0-based)
                    inIdx = double(key0) + 1;
                    if inIdx < 1 || inIdx > K
                        continue;
                    end
                    entry = configureDictionary('string','cell');
                    qidxs = node.retrievalSystemQueueIndices{key0};
                    qnames = cell(1, numel(qidxs));
                    for qi = 1:numel(qidxs)
                        qnames{qi} = nodes{qidxs(qi)}.name;
                    end
                    entry{'queues'} = qnames;
                    itemsMap = configureDictionary('string','cell');
                    for it = 1:nItemsR
                        if size(rc, 1) >= it && size(rc, 2) >= inIdx
                            rClassIdx = rc(it, inIdx);
                            if rClassIdx > 0 && rClassIdx <= K
                                itemsMap{num2str(it - 1)} = classes{rClassIdx}.name;
                            end
                        end
                    end
                    if numEntries(itemsMap) > 0
                        entry{'items'} = itemsMap;
                    end
                    byClass{classes{inIdx}.name} = entry;
                end
                if numEntries(byClass) > 0
                    rsRoot = configureDictionary('string','cell');
                    rsRoot{'capacity'} = double(node.retrievalSystemCapacity);
                    rsRoot{'byClass'} = byClass;
                    nj{'retrievalSystem'} = rsRoot;
                end
            end
        end

        function configure(node, nd, ctx)
            node_map = ctx.node_map;
            class_map = ctx.class_map;
            % Cache hit/miss/popularity: accept both nested MATLAB (nd.cache.*) and flat JAR/Python schema
            if isfield(nd, 'cache')
                cc = nd.cache;
            else
                cc = struct();
                if isfield(nd, 'hitClass'), cc.hitClass = nd.hitClass; end
                if isfield(nd, 'missClass'), cc.missClass = nd.missClass; end
                if isfield(nd, 'popularity'), cc.popularity = nd.popularity; end
                if isfield(nd, 'accessGraph'), cc.accessGraph = nd.accessGraph; end
                if isfield(nd, 'accessProb'), cc.accessProb = nd.accessProb; end
                if isfield(nd, 'initialState'), cc.initialState = nd.initialState; end
            end
            % Prefer the nested copy, fall back to flat, so any of the three bridges' output loads the same way
            if ~isfield(cc, 'admissionProb') && isfield(nd, 'admissionProb')
                cc.admissionProb = nd.admissionProb;
            end
            if ~isfield(cc, 'retrievalSystem') && isfield(nd, 'retrievalSystem')
                cc.retrievalSystem = nd.retrievalSystem;
            end
            if ~isfield(cc, 'itemSizes') && isfield(nd, 'itemSizes')
                cc.itemSizes = nd.itemSizes;
            end
            if ~isfield(cc, 'costCaps') && isfield(nd, 'costCaps')
                cc.costCaps = nd.costCaps;
            end
            % q-LRU admission probability on a miss
            if isfield(cc, 'admissionProb')
                node.setAdmissionProb(cc.admissionProb);
            end
            % per-item storage costs and per-list cost caps (ton21cache Sec. IX)
            if isfield(cc, 'itemSizes') && ~isempty(cc.itemSizes)
                node.setItemSizes(double(cc.itemSizes(:)'));
            end
            if isfield(cc, 'costCaps') && ~isempty(cc.costCaps)
                node.setCostCaps(double(cc.costCaps(:)'));
            end
            % Restores cache-internal bookkeeping only; classes/routing/service are rebuilt elsewhere -- see _kb/09-ldes-and-cache.md
            if isfield(cc, 'retrievalSystem') && ~isempty(cc.retrievalSystem)
                rs = cc.retrievalSystem;
                if isfield(rs, 'capacity')
                    node.retrievalSystemCapacity = double(rs.capacity);
                end
                if isfield(rs, 'byClass')
                    bcNames = fieldnames(rs.byClass);
                    for bci = 1:length(bcNames)
                        inName = bcNames{bci};
                        if ~isKey(class_map, inName), continue; end
                        jobin = class_map{inName};
                        entry = rs.byClass.(inName);
                        if isfield(entry, 'queues')
                            qNames = linemodel.cellify_string_array(entry.queues);
                            qIdx = [];
                            for qi = 1:numel(qNames)
                                if isKey(node_map, qNames{qi})
                                    qIdx(end+1) = node_map{qNames{qi}}.index; %#ok<AGROW>
                                end
                            end
                            node.retrievalSystemQueueIndices{int32(jobin.index - 1)} = qIdx;
                        end
                        if isfield(entry, 'items')
                            % jsondecode prefixes the 0-based item keys with 'x'
                            itNames = fieldnames(entry.items);
                            for iti = 1:length(itNames)
                                rcName = entry.items.(itNames{iti});
                                if ~isKey(class_map, rcName), continue; end
                                item0 = str2double(strrep(itNames{iti}, 'x', ''));
                                rcIdx = class_map{rcName}.index;
                                node.setRetrievalClass(jobin, class_map{rcName}, item0 + 1);
                                if ~any(node.retrievalClassIndices == rcIdx)
                                    node.retrievalClassIndices(end+1) = rcIdx;
                                end
                            end
                        end
                    end
                end
            end
            % Hit class mapping
            if isfield(cc, 'hitClass')
                hcData = cc.hitClass;
                hcFields = fieldnames(hcData);
                for hci = 1:length(hcFields)
                    inName = hcFields{hci};
                    outName = hcData.(inName);
                    if isKey(class_map, inName) && isKey(class_map, outName)
                        node.setHitClass(class_map{inName}, class_map{outName});
                    end
                end
            end
            % Miss class mapping
            if isfield(cc, 'missClass')
                mcData = cc.missClass;
                mcFields = fieldnames(mcData);
                for mci = 1:length(mcFields)
                    inName = mcFields{mci};
                    outName = mcData.(inName);
                    if isKey(class_map, inName) && isKey(class_map, outName)
                        node.setMissClass(class_map{inName}, class_map{outName});
                    end
                end
            end
            % Popularity distributions (setRead)
            if isfield(cc, 'popularity')
                popData = cc.popularity;
                popFields = fieldnames(popData);
                for pfi = 1:length(popFields)
                    cname = popFields{pfi};
                    if isKey(class_map, cname)
                        popDist = linemodel.DistCodec.decode(popData.(cname));
                        if ~isempty(popDist) && ~isa(popDist, 'Disabled')
                            node.setRead(class_map{cname}, popDist);
                        end
                    end
                end
            end
            % Access-cost (list-move) structure: per-item graph shared by all
            % classes, or full per-class accessProb matrices
            if isfield(cc, 'accessGraph')
                node.graph = linemodel.json2matcell(cc.accessGraph);
            elseif isfield(cc, 'accessProb')
                apData = cc.accessProb;
                if ~iscell(apData)
                    % jsondecode collapsed the uniform [class][item][r][c]
                    % nesting into a 4D numeric array; re-split per class
                    apData = arrayfun(@(k1) squeeze(apData(k1, :, :, :)), ...
                        1:size(apData, 1), 'UniformOutput', false);
                end
                Kap = numel(apData);
                rows = cellfun(@linemodel.json2matcell, apData, 'UniformOutput', false);
                Nap = max(cellfun(@numel, rows));
                R = cell(Kap, Nap);
                for k1 = 1:Kap
                    R(k1, 1:numel(rows{k1})) = rows{k1};
                end
                node.setAccessProb(R);
            end
            % Initial cache state [class counts | contents | retrieval bitmap]
            if isfield(cc, 'initialState')
                node.setState(cc.initialState(:)');
            end
        end
    end
end
