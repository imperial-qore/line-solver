function perfopt_run_examples(names)
% PERFOPT_RUN_EXAMPLES Run example scripts and print their console output, so
% that two trees can be compared by diffing the logs.
for PERFOPT_i = 1:numel(names)
    setappdata(0, 'PERFOPT_names', names); setappdata(0, 'PERFOPT_i', PERFOPT_i);
    try
        PERFOPT_t = perfopt_run_one(names{PERFOPT_i});
    catch PERFOPT_me
        PERFOPT_t = ['ERROR ' PERFOPT_me.message];
    end
    fprintf('PERFOPT EXAMPLE %s >>>\n%s\n<<<\n', names{PERFOPT_i}, PERFOPT_t);
end
end

function PERFOPT_t = perfopt_run_one(PERFOPT_name)
PERFOPT_t = evalc(PERFOPT_name);
end
