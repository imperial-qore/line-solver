function profile_closed_qn(outputDir)
% Profile fresh MATLAB solves of a closed multiserver queueing network.
arguments
    outputDir (1,:) char
end

if ~isfolder(outputDir)
    mkdir(outputDir);
end
[ok, outputInfo] = fileattrib(outputDir);
assert(ok, 'Could not resolve the profiling output directory.');
outputDir = outputInfo.Name;
profile off;
start = tic;
initializeLine();
fprintf('MATLAB %s (%s), LINE initialization %.3f s\n', ...
    version(), computer(), toc(start));

solvers = {
    'MVA', @(model) MVA(model, 'lang', 'matlab');
    'NC', @(model) NC(model, 'exact', 'lang', 'matlab');
    'CTMC', @(model) CTMC(model, 'exact', 'lang', 'matlab')
};
for solverIndex = 1:size(solvers, 1)
    name = solvers{solverIndex, 1};
    makeSolver = solvers{solverIndex, 2};
    for population = [5 20 50]
        % Warm up this path, then give each sample a fresh model and solver.
        runCase(makeSolver, population);
        timings = zeros(5, 3);
        for sample = 1:size(timings, 1)
            timings(sample, :) = runCase(makeSolver, population);
        end
        medians = median(timings, 1);
        fprintf('%s N=%d median seconds: build %.6f, constructor %.6f, getAvgTable %.6f\n', ...
            name, population, medians);
        profile clear;
        profile on;
        cleanup = onCleanup(@() profile('off'));
        profiledTimings = runCase(makeSolver, population);
        clear cleanup;
        stats = profile('info');
        stem = fullfile(outputDir, sprintf('%s-N%d', name, population));
        save([stem '.mat'], 'stats', 'timings', 'profiledTimings', 'name', 'population');
        profsave(stats, stem);
    end
end
end

function initializeLine()
lineStart;
end

function timings = runCase(makeSolver, population)
start = tic;
model = Network('closed_multiserver');
delay = Delay(model, 'Delay');
queue = Queue(model, 'Queue1', SchedStrategy.FCFS);
queue.setNumServers(3);
jobs = ClosedClass(model, 'Class1', population, delay, 0);
delay.setService(jobs, Exp.fitMean(1.0));
queue.setService(jobs, Exp.fitMean(0.8));
routing = model.initRoutingMatrix();
routing{1} = [0 1; 1 0];
model.link(routing);
buildTime = toc(start);

start = tic;
solver = makeSolver(model);
constructorTime = toc(start);

start = tic;
results = solver.getAvgTable();
solveTime = toc(start);
assert(height(results) > 0 && all(isfinite(results.Tput)) && any(results.Tput > 0), ...
    'Expected a populated average table with finite positive throughput.');

timings = [buildTime, constructorTime, solveTime];
end
