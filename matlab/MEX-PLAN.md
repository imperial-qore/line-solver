# MATLAB MEX coverage plan

Keep the algorithm in its editable `.m` file. MATLAB Coder can compile that file and its supported dependencies into a separately callable `<function>_mex`. A developer can edit, debug and run the ordinary function immediately, then rebuild the accelerated version when ready. [MATLAB Coder command reference](https://www.mathworks.com/help/coder/ref/codegen.html)

## Build and inspect

Run these commands from the `matlab` directory. Inventory and listing require only MATLAB. Building also requires MATLAB Coder and a compiler configured for MEX.

```matlab
run_all_mexify('inventory')                        % coverage counts by directory
files = run_all_mexify('inventory','src/solvers');
backlog = files(~files.Configured,:);             % individual .m paths
run_all_mexify('list','pfqn')                     % active entry points and recipes
run_all_mexify('build','pfqn_mva')                % rebuild after a source edit
run_all_mexify('build','pfqn')                    % rebuild a family
run_all_mexify                                   % rebuild all configured entries
```

The default destination is `build/matlab-mex/<release>/<mexext>/` beside the `matlab` directory. Each target builds in a fresh workspace. A successful build replaces only its own suffixed binary. A failed rebuild leaves an older binary in place and records a failure for this run. With an output argument, the returned table gives an artifact path or error per target. Without one, a failed build raises an error after all selected targets have been attempted. From the repository root the batch command is `matlab/matlab_docker.sh -batch "cd('matlab'); run_all_mexify"`.

To exercise a freshly built binary explicitly, give its output directory precedence over any prebuilt binaries in the distribution. For example, after `lineStart`:

```matlab
out = fullfile(tempdir,'line-mex-demo');
r = run_all_mexify('build','moment_binotrans',out);
assert(all(r.Status == "built"), '%s', r.Detail(1));
addpath(out,'-begin');
assert(strcmp(which('moment_binotrans_mex'),fullfile(out,['moment_binotrans_mex.' mexext])));
x = [1 2 6 22];
assert(isequal(moment_binotrans(x),moment_binotrans_mex(x)));
```

## Building every possible MEX

From the repository root, `matlab/mexify_all.sh` builds a MEX for every function it can, with or without a hand-written recipe. Options: `--select <family|function|subtree>`, `--reharvest`, `--full`, `--force`, `--no-parity`. Inside MATLAB the same steps are:

```matlab
run_all_mexify('harvest')        % record argument types from the example suites
run_all_mexify('recipes')        % write build/matlab-mex/<release>/recipes/mexify_auto_*.m
run_all_mexify('all')            % harvest if needed, write recipes, build, compare, report
run_all_mexify('all','pfqn','Source','auto','Force',true)
```

1. **Harvest.** The tree is copied to `build/matlab-mex/<release>/harvest/matlab`. Every plain function under `src/api`, `util` and `lib` gets a recording call before its first statement. Classdef files, scripts and `@`, `+` and `private/` folders are left out. The call goes on the statement's own line, so line numbers do not change. The example and getting-started suites then run from the copy (`'Suites','full'` runs line-test.git `allTests`). For each argument the recording keeps the class, the minimum and maximum size, complexity, sparsity, struct fields and cell element type, plus the first small input set. Calls made in parallel pool workers are not recorded.
2. **Recipes.** One generated recipe per area. A dimension that was always 1 stays fixed, so row and column orientation is kept. Every other dimension is variable with no upper bound. A function gets no recipe if it was never called, has a hand recipe, shares its name with another candidate, or received an argument Coder cannot take (function handle, object, varying class, varying struct fields, heterogeneous or always-empty cell). The reason is written to `recipes/skipped.csv`. To keep or adjust a generated entry, copy its `codegen` line into a hand-written `mexify_<family>.m`.
3. **Build and compare.** Hand and generated targets are built into `<mexext>/`. A binary newer than its `.m` and its recipe is left alone unless `'Force'` is given, so a killed run picks up where it stopped. Each generated MEX is run on the first recorded input and compared with the `.m`. The `Parity` column reads `match`, `mismatch: ...`, `random` (the source draws random numbers), `nosample` or `error: ...`. `report.csv` gets one row per target as it finishes, and the run ends with per-area counts and the most common failure causes.

The docker image must provide a C compiler (`gcc` in `Dockerfile.line-matlab-deps`). Generated recipes target C only.

## Starting coverage

The initial catalog contains **168 explicitly typed entry points**. The 16 pre-existing recipes contribute 162, and the new `moment` recipe contributes six. The inventory scans `src/`, `util/` and `lib/`, including class methods, private helpers and bundled libraries. It excludes recipe scripts and Coder workspaces. A configured count means a build recipe exists. Use the build report to count successful compilations and parity tests to count validated kernels.

| Area | Configured entries | Next action |
| --- | ---: | --- |
| PFQN and QSYS | 37 and 29 | Exercise exact MVA, linearizer and queueing formulas with real solver inputs. |
| SN and FJ | 23 and 20 | Check actual struct field types, vector orientations and optional arguments used by callers. |
| Utilities | 27 | Build shared numerical primitives. Measure small helpers inside the calling kernel. |
| Cache, AoI, MAM, MC, inference, loss networks and ME | 26 combined | Rebuild the current recipes. Use the errors and representative models to prioritize repairs. |
| Moments | 6 | Exercise the six univariate conversions on row and column inputs. |
| Remaining API families, solver internals, model layer and libraries | 0 additional | Use the inventory and profiler to select unconfigured numerical functions and dependencies. FES, LSN, NPFQN and polling already have recipe files with notes on earlier blockers. |

## Rollout

1. **Establish the baseline.** Run the inventory, then a full build. Save the result table with `writetable` alongside the MATLAB release, platform and compiler. Start timing with `benchmarks/profile_closed_qn.m`, which measures model construction, solver construction and `getAvgTable` separately for MVA, NC and CTMC. Add a representative MAM, fluid and simulation workload. Rank kernel work by time in a warm, uncached solve. Count model construction separately.
2. **Qualify the configured entries.** Start with the six moment kernels and a legacy utility using `addpath('tests'); test_mexify(true)`. For PFQN, compare every requested output of exact MVA on a small closed network, then a larger population. Exercise zero populations, optional arguments, row and column vectors, empty arrays, and the solver timeout path. Use a solver's accepted numerical tolerance, and check output shapes, NaNs, infinities and error behavior. Rebuild after changes to a kernel or its callees.
3. **Expand into uncovered numerical families.** Start with the univariate moment recursions and Laplace inversion coefficient functions under `src/api/lti`. Then profile CTMC state-space and generator assembly, fluid right-hand sides, SSA event updates and MAM matrix iterations. Give each selected entry a recipe with the real input types and sizes. Where object traversal, reporting or callback selection prevents code generation, extract a typed numerical loop into a shared `.m` helper and call it from the original MATLAB function. For bundled libraries, identify the routine and its ownership before changing the source. A helper used only inside a larger compiled routine can be covered transitively.
4. **Enable acceleration at measured call sites.** Add opt-in dispatch at the highest numerical boundary that passed parity. Use MATLAB for unsupported signatures and for ordinary development. Preserve timeout behavior and surface numerical errors from a selected MEX call. Measure with the same model, method, tolerances and seed before and after enabling dispatch. Record warmed kernel timings and end-to-end solver timings separately. Enable a call site once the end-to-end improvement exceeds run-to-run variation.
5. **Maintain coverage per platform.** Rebuild and rerun parity on each supported MATLAB release and OS before distributing binaries. Record configured, successfully built and parity-tested counts separately, along with the fraction of representative solve time accelerated. Use the inventory again after adding a solver family.

## Adding an entry

Place a `mexify_<family>.m` script beside the public functions in the family. The master also recognizes the legacy `mexify.m`. Follow the existing flat recipe format with MATLAB setup statements followed by `codegen -config cfg function_name -args expression`. The expression can reference local type variables or a cell such as `ARGS{1}`. Continued commands using `...` are supported. Keep each public entry name unique. A new recipe is discovered on the next run. [Moment recipe](src/api/moment/mexify_moment.m)
