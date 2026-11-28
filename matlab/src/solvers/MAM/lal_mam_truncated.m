function tf = lal_mam_truncated(comp)
% TF = LAL_MAM_TRUNCATED(COMP) the source truncation flag of a Composition
% (Composition.source_truncated).
tf = ~isempty(comp.source_truncated) && logical(comp.source_truncated(1));
end
