exampleName = 'statepr_sys_aggr_large';
evalc('statepr_sys_aggr_large');
%%
TOL = 1e-6;
ATPr = [Pr_ctmc, Pr_jmt, Pr_nc];
% The third entry is SolverNC's; the joint aggregate probability on this
% multiserver model is now exact, so it pins 3.484356923366283e-04, the exact
% CTMC value of the first column to 3e-9 relative (it was 3.414029e-04, then
% 3.442270e-04).
ATPrEx = [
      0.000348435691610821 0.0003482324304121550 0.0003484356923366283
    ];
try
    assert(max(max(abs(ATPr-ATPrEx)))<TOL,sprintf('%s changed on ATPrEx.',exampleName));
catch me
    fprintf('Assertion failed in %s.\n%s\nNew: %s\nOld: %s\n',exampleName,me.message,mat2str(ATPr),mat2str(ATPrEx))
    rethrow(me)
end
