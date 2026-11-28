function [result, parsed] = getResultsJSIM(self)
% [RESULT, PARSED] = GETRESULTSJSIM()

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

%try
fileName = [getFileName(self),'.jsim-result.jsim'];
filePath = [getFilePath(self),filesep,fileName];
if exist(filePath,'file')
    Pref.Str2Num = 'always';
    parsed = xml_read(filePath,Pref);
else
    line_error('LINE:external:JMT', mfilename,'JMT did not output a result file, the simulation has likely failed.');
end
self.result.('solver') = getName(self);
self.result.('model') = parsed.ATTRIBUTE;
metrics = {parsed.measure.ATTRIBUTE};
% JMT >= 1.5.0 writes the measure kind of a result as 'type'; releases before
% 1.5.0 write 'measureType' and never 'type', so they are left untouched.
for k = 1:numel(metrics)
    if ~isfield(metrics{k}, 'measureType') && isfield(metrics{k}, 'type')
        metrics{k}.measureType = metrics{k}.type;
    end
end
self.result.('metric') = metrics;

result = self.result;
end
