classdef LoggerCodec < linemodel.NodeCodecBase
    % LOGGERCODEC  model.json codec of Logger, the logger and the file it
    % writes.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Logger'}; end
        function c = types(), c = {'Logger'}; end

        function node = create(model, nd, name)
            % The Logger constructor needs the log DIRECTORY to have been set on
            % the model, and the wire carries only the base file name; default it
            % to the working directory so a round-trip does not error on a model
            % that saved cleanly.
            if isempty(model.getLogPath)
                model.setLogPath(pwd);
            end
            fileName = 'default.csv';
            if isfield(nd, 'fileName') && ~isempty(nd.fileName)
                fileName = nd.fileName;
            end
            node = Logger(model, name, fileName);
        end

        function nj = encode(node, nj, ctx)
            % A Logger is defined by the file it writes: a Logger with no file name
            % exports as a LogTunnel that logs nowhere, so the solver runs and the
            % trace the user asked for is silently absent.
            if ~isempty(node.fileName)
                nj{'fileName'} = node.fileName;
            end
        end
    end
end
