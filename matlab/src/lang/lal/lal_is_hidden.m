function tf = lal_is_hidden(hidden, label)
% TF = LAL_IS_HIDDEN(HIDDEN, LABEL) true when Composition.hide removed LABEL
%
% HIDDEN is the cellstr of hidden labels of the model record; an entry
% 'X[*]' hides X and every label X[...].
tf = false;
for k = 1:numel(hidden)
    h = hidden{k};
    if strcmp(h, label)
        tf = true;
        return
    end
    if numel(h) >= 3 && strcmp(h(end-2:end), '[*]')
        base = h(1:end-3);
        if strcmp(label, base) || strncmp(label, [base '['], numel(base) + 1)
            tf = true;
            return
        end
    end
end
end
