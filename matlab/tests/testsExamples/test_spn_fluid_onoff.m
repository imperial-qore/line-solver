% test_spn_fluid_onoff - fluid stochastic Petri net example (on-off source, fluid buffer).
% The example builds no solver{}/AvgTable{} cells, so there is no .mat baseline: as in
% test_cdf_respt_*.m its named results are checked directly. Sources of the expected values:
%   - exact: the Anick-Mitra-Sondhi mean level the example computes in closed form, and the
%     guard threshold 1 that the transient level must settle on (both stated in the example);
%   - MATLAB regression: values recorded from this example on 2026-10-26 (SolverFLD 'dae',
%     SolverSSA seed 23000 with 2e5 samples), held at 1e-4 relative for FLD and 1e-2 for SSA.
% Rows of each AvgTable are the places Off, On, Buf (Buf is node 3).
evalc('spn_fluid_onoff');
exampleName = 'spn_fluid_onoff';
exFailures = {};

% exact closed form, independent of any solver
exFailures = exCheck(exFailures, exampleName, 'exactLevel', exactLevel, 0.544580677845091, 1e-10, 0);
% the SSA sample path must reproduce the exact mean level within its Monte Carlo error
exFailures = exCheck(exFailures, exampleName, 'SSA level vs exact', AvgTableSSA.QLen(3), exactLevel, 0, 0.02);
% the fixed point pins a stable buffer to its empty level under fluid_boundary='reflect'
exFailures = exCheck(exFailures, exampleName, 'reflect level', AvgTableReflect.QLen(3), 0, 1e-12, 0);
% the transient starts at 3 and drains to the guard threshold 1 by t = 10
exFailures = exCheck(exFailures, exampleName, 'level(t0)', level.metric(1), 3, 1e-8, 0);
exFailures = exCheck(exFailures, exampleName, 'level(tend)', level.metric(end), 1, 1e-3, 0);

if ~lineTestSmokeMode() % MATLAB-recorded values describe the MATLAB implementation only
    exFailures = exCheck(exFailures, exampleName, 'Reflect.QLen', AvgTableReflect.QLen(:), ...
        [0.679500889408626; 0.320499110591372; 0], 1e-8, 1e-4);
    exFailures = exCheck(exFailures, exampleName, 'Reflect.Tput', AvgTableReflect.Tput(:), ...
        [0.605799147562681; 0.605799147561533; 0.454349362323391], 1e-8, 1e-4);
    exFailures = exCheck(exFailures, exampleName, 'Diffusion.QLen', AvgTableDiffusion.QLen(:), ...
        [0.679500889408626; 0.320499110591372; 0.743158703247917], 1e-8, 1e-4);
    exFailures = exCheck(exFailures, exampleName, 'SSA.QLen', AvgTableSSA.QLen(:), ...
        [0.667706682911762; 0.332293317088272; 0.542734941830674], 0, 1e-2);
    exFailures = exCheck(exFailures, exampleName, 'SSA.Tput', AvgTableSSA.Tput(:), ...
        [0.666458663417675; 0.665834653670631; 0.422770901118942], 0, 1e-2);
    exFailures = exCheck(exFailures, exampleName, 'GuardFLD.QLen', AvgTableGuardFLD.QLen(:), ...
        [0.864350044297420; 0.135649955702580; 1.473231484632306], 1e-8, 1e-4);
    exFailures = exCheck(exFailures, exampleName, 'GuardSSA.QLen', AvgTableGuardSSA.QLen(:), ...
        [0.856518636333241; 0.143481363666781; 1.589114270288040], 0, 1e-2);
end
lineTestAssertChecks(exampleName, exFailures);

function failures = exCheck(failures, exampleName, label, actual, expected, absTol, relTol)
% Record a mismatch beyond max(absTol, relTol*|expected|) elementwise; the caller fails at the end.
ok = numel(actual) == numel(expected);
if ok
    ok = all(abs(actual(:) - expected(:)) <= max(absTol, relTol*abs(expected(:))));
end
if ~ok
    msg = sprintf('%s changed on %s.', exampleName, label);
    failures{end+1} = msg;
    fprintf('Assertion failed in %s.\n%s\nNew: %s\nOld: %s\n', exampleName, msg, mat2str(actual, 15), mat2str(expected, 15));
end
end
