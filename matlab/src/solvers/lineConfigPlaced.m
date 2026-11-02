function [tf, places] = lineConfigPlaced(placement)
% [TF, PLACES] = LINECONFIGPLACED(PLACEMENT)
%
% @brief Splits a lineConfigSchema placement into its elements
% @param placement Placement string of one codebase: 'config', 'option:<f>', a line-cli flag, '' or a comma-separated list
% @return tf True when the codebase reads the key at all
% @return places Cellstr of the non-empty placement elements
if isempty(placement)
    places = {};
else
    places = strtrim(strsplit(char(placement), ','));
    places = places(~cellfun(@isempty, places));
end
tf = ~isempty(places);
end
