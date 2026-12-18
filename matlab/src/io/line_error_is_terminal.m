function tf = line_error_is_terminal(ME)
% Invalid input, internal errors and exhausted shared budgets end a retry loop.
tf = line_error_is(ME, 'input') || line_error_is(ME, 'internal') ...
    || line_error_is(ME, 'numerical', 'Timeout');
end
