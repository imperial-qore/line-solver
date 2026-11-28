function diagnostics = getAGDiagnostics(self, varargin)
% DIAGNOSTICS = GETAGDIAGNOSTICS(SELF, 'compare_ctmc', TF, 'max_states', N)
% Diagnostics of the LAL AG analysis (structural conditions, fixed-point
% change, product-form certificate, ...). With 'compare_ctmc' true the AG
% result is also compared with the exact finite CTMC (field
% ctmc_comparison); 'max_states' bounds that CTMC (default: only the dense
% storage limit of the LAL CTMC path, as SolverCTMC).
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Model', mfilename, 'getAGDiagnostics currently requires a LAL composition.');
end
p = inputParser;
p.addParameter('compare_ctmc', false);
p.addParameter('max_states', []);
p.parse(varargin{:});
lal = lal_ag_ensure(self);
if isfield(lal, 'diagnostics') && isstruct(lal.diagnostics)
    diagnostics = lal.diagnostics;
else
    diagnostics = struct('product_form_certified', false, ...
        'certificate_reason', 'The selected method is finite CTMC analysis.');
end
if logical(p.Results.compare_ctmc)
    if ~any(strcmp(lal.method, {'inap', 'inaprc', 'rcat', 'meanfield', 'grouped'}))
        line_error('LINE:unsupported:Method', mfilename, 'CTMC comparison requires an AG decomposition result.');
    end
    diagnostics.ctmc_comparison = lal_rcat_compare_ctmc(self.model, self.result.lalSignature.model, ...
        lal, p.Results.max_states);
end
end
