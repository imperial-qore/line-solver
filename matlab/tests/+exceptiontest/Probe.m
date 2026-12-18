classdef Probe < handle
    % Controllable solver for exercising AUTO through its public entry points.
    properties
        options = struct('method', 'default')
        result = []
        gateId = ''
        runId = ''
        calls = 0
        methodRun = ''
    end
    methods
        function ok = supports(self, ~)
            if ~isempty(self.gateId), error(self.gateId, 'support probe failed'); end
            ok = true;
        end
        function ok = supportsModelMethod(self, method)
            ok = self.supports(method);
        end
        function opts = getOptions(self)
            opts = self.options;
        end
        function setOptions(self, opts)
            self.options = opts;
        end
        function name = getName(~)
            name = 'Probe';
        end
        function value = runAnalyzer(self, opts)
            self.calls = self.calls + 1;
            self.methodRun = opts.method;
            if ~isempty(self.runId), error(self.runId, 'layer failure'); end
            self.result = struct('Avg', 1);
            value = 1;
        end
        function varargout = getAvg(self)
            [varargout{1:nargout}] = deal(self.runAnalyzer(self.options));
        end
        function value = getAvgChainTable(self)
            value = self.runAnalyzer(self.options);
        end
    end
end
