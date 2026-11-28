function model = lal_build_layered(text)
% MODEL = LAL_BUILD_LAYERED(TEXT) build a LayeredNetwork from LAL declarations
%
% MATLAB port of line_solver.lal.layered.build_layered. The first
% declaration is 'layered NAME'; the others are
%   processor NAME MULTIPLICITY SCHED
%   task NAME MULTIPLICITY SCHED PROCESSOR      (MULTIPLICITY may be inf)
%   think TASK MEAN
%   entry NAME TASK
%   activity NAME TASK MEAN
%   bind ACTIVITY ENTRY | call ACTIVITY ENTRY MEANCALLS | reply ACTIVITY ENTRY
% with exponential think and host demands given by their means. Words follow
% lal_shlex, so names may be quoted. Errors are LINE:input:Model prefixed with
% the offending line number.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
rows = lal_decl_rows(text);
if isempty(rows) || numel(rows(1).words) ~= 2 || ~strcmp(rows(1).words{1}, 'layered')
    error('LINE:input:Model', 'expected layered NAME');
end
model = LayeredNetwork(rows(1).words{2});
objects = containers.Map('KeyType', 'char', 'ValueType', 'any');
for r = 2:numel(rows)
    w = rows(r).words; nw = numel(w);
    try
        switch w{1}
            case 'processor'
                if nw ~= 4, invalid(); end
                objects(w{2}) = Processor(model, w{2}, lal_number(w{3}, true), lal_constant('SchedStrategy', w{4}));
            case 'task'
                if nw ~= 5, invalid(); end
                objects(w{2}) = Task(model, w{2}, lal_number(w{3}), lal_constant('SchedStrategy', w{4})).on(obj(w{5}));
            case 'think'
                if nw ~= 3, invalid(); end
                obj(w{2}).setThinkTime(Exp.fitMean(lal_number(w{3})));
            case 'entry'
                if nw ~= 3, invalid(); end
                objects(w{2}) = Entry(model, w{2}).on(obj(w{3}));
            case 'activity'
                if nw ~= 4, invalid(); end
                objects(w{2}) = Activity(model, w{2}, Exp.fitMean(lal_number(w{4}))).on(obj(w{3}));
            case 'bind'
                if nw ~= 3, invalid(); end
                obj(w{2}).boundTo(obj(w{3}));
            case 'call'
                if nw ~= 4, invalid(); end
                obj(w{2}).synchCall(obj(w{3}), lal_number(w{4}));
            case 'reply'
                if nw ~= 3, invalid(); end
                obj(w{2}).repliesTo(obj(w{3}));
            otherwise
                invalid();
        end
    catch err
        error('LINE:input:Model', 'line %d: %s', rows(r).line, err.message);
    end
end
% LAL admits Markovian specifications only (LINE:unsupported:NonMarkovian)
lal_check_layered(model);

    function o = obj(name)
        if ~isKey(objects, name), error('LINE:input:Model', '''%s''', name); end
        o = objects(name);
    end
end

function invalid()
error('LINE:input:Model', 'unknown or invalid declaration');
end
