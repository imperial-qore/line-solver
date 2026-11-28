function g = firingdep_table_to_handle(frm, node_map, class_map)
% Rebuild the firing-rate dependence handle g(M) from the materialized lattice
% written by FIRINGMOD_SCALING_TABLE (linemodel_save). M is the node-indexed
% marking matrix; the tabulated (input place,class) slots are read off, clamped to the
% cutoffs, and the tabulated multiplier is looked up (default 1 outside range).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
g = [];
if ~isfield(frm, 'slots') || ~isfield(frm, 'scaling'), return; end
slotsData = frm.slots;
if isstruct(slotsData), slotsData = num2cell(slotsData); end
slotIdx = zeros(numel(slotsData), 2);
for s = 1:numel(slotsData)
    sm = slotsData{s};
    if ~isKey(node_map, sm.node) || ~isKey(class_map, sm.class), return; end
    slotIdx(s,:) = [node_map{sm.node}.index, class_map{sm.class}.index];
end
cutoffs = [];
if isfield(frm, 'cutoffs')
    cutoffs = double(linemodel.cell2mat_or_vec(frm.cutoffs));
end
map = configureDictionary('string','cell');
fn = fieldnames(frm.scaling);
for i = 1:numel(fn)
    nm = fn{i};
    parts = strsplit(nm(2:end), '_');   % drop the 'x' prefix jsondecode prepends
    c = cellfun(@str2double, parts);
    map{linemodel.cd_state_key(c)} = double(frm.scaling.(nm));
end
g = @(M) linemodel.firingdep_table_eval(M, slotIdx, map, cutoffs);
end
