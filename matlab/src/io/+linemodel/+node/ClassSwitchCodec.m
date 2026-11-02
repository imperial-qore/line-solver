classdef ClassSwitchCodec < linemodel.NodeCodecBase
    % CLASSSWITCHCODEC  model.json codec of ClassSwitch, the class switch and
    % its matrix.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'ClassSwitch'}; end
        function c = types(), c = {'ClassSwitch'}; end

        function node = create(model, nd, name)
            node = ClassSwitch(model, name);
        end

        function nj = encode(node, nj, ctx)
            classes = ctx.classes;
            K = ctx.K;
            % ClassSwitch matrix
            csm = node.server.csMatrix;
            if ~isempty(csm)
                csDict = configureDictionary('string','cell');
                for ri = 1:K
                    row = configureDictionary('string','cell');
                    for ci = 1:K
                        if ri <= size(csm,1) && ci <= size(csm,2) && csm(ri,ci) ~= 0
                            row{classes{ci}.name} = csm(ri,ci);
                        end
                    end
                    if numEntries(row) > 0
                        csDict{classes{ri}.name} = row;
                    end
                end
                if numEntries(csDict) > 0
                    nj{'classSwitchMatrix'} = csDict;
                end
            end
        end

        function configure(node, nd, ctx)
            model = ctx.model;
            class_map = ctx.class_map;
            % ClassSwitch matrix (dict format: classSwitchMatrix)
            if isfield(nd, 'classSwitchMatrix')
                csm_data = nd.classSwitchMatrix;
                classes = model.getClasses();
                K = length(classes);
                mat = zeros(K);
                class_idx = configureDictionary('string','double');
                for ci = 1:K
                    class_idx(classes{ci}.name) = ci;
                end
                % the from/to keys arrive as jsondecode field names, so reach each class by that spelling too
                for ci = 1:K
                    vn = matlab.lang.makeValidName(classes{ci}.name);
                    if ~isKey(class_idx, vn) && isKey(class_map, vn) && strcmp(class_map{vn}.name, classes{ci}.name)
                        class_idx(vn) = ci;
                    end
                end
                fromFields = fieldnames(csm_data);
                for fi = 1:length(fromFields)
                    fromName = fromFields{fi};
                    if ~isKey(class_idx, fromName), continue; end
                    ri = class_idx(fromName);
                    toStruct = csm_data.(fromName);
                    toFields = fieldnames(toStruct);
                    for ti = 1:length(toFields)
                        toName = toFields{ti};
                        if ~isKey(class_idx, toName), continue; end
                        ci = class_idx(toName);
                        mat(ri, ci) = toStruct.(toName);
                    end
                end
                node.server = node.server.updateClassSwitch(mat);
            % Legacy 2D array format: csMatrix (from older JAR saves)
            elseif isfield(nd, 'csMatrix')
                mat = nd.csMatrix;
                if iscell(mat)
                    mat = cell2mat(mat);
                end
                node.server = node.server.updateClassSwitch(mat);
            end
        end
    end
end
