classdef Process
    % Distributions, signal removal and function handles (rewards, PAS,
    % class dependence) to and from their JAR forms. Part of the JLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function jdist = from_line_distribution(line_dist)
            if isa(line_dist, 'Exp')
                jdist = javaObject('jline.lang.processes.Exp', line_dist.getParam(1).paramValue);
            elseif isa(line_dist, "APH")
                alpha = line_dist.getParam(1).paramValue;
                T = line_dist.getParam(2).paramValue;
                jline_alpha = java.util.ArrayList();
                for i = 1:length(alpha)
                    jline_alpha.add(alpha(i));
                end
                jline_T = JLINE.from_line_matrix(T);
                jdist = javaObject('jline.lang.processes.APH', jline_alpha, jline_T);
            elseif isa(line_dist, 'Coxian')
                jline_mu = java.util.ArrayList();
                jline_phi = java.util.ArrayList();
                if length(line_dist.params) == 3
                    jline_mu.add(line_dist.getParam(1).paramValue);
                    jline_mu.add(line_dist.getParam(2).paramValue);
                    jline_phi.add(line_dist.getParam(3).paramValue);
                else
                    mu = line_dist.getParam(1).paramValue;
                    phi = line_dist.getParam(2).paramValue;
                    for i = 1:length(mu)
                        jline_mu.add(mu(i));
                    end
                    for i = 1:length(phi)
                        jline_phi.add(phi(i));
                    end
                end
                jdist = javaObject('jline.lang.processes.Coxian', jline_mu, jline_phi);
            elseif isa(line_dist, 'Det')
                jdist = javaObject('jline.lang.processes.Det', line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'DiscreteSampler')
                popularity_p = JLINE.from_line_matrix(line_dist.getParam(1).paramValue);
                popularity_val = JLINE.from_line_matrix(line_dist.getParam(2).paramValue);
                jdist = javaObject('jline.lang.processes.DiscreteSampler', popularity_p, popularity_val);
            elseif isa(line_dist, 'Erlang')
                jdist = javaObject('jline.lang.processes.Erlang', line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'Gamma')
                jdist = javaObject('jline.lang.processes.Gamma', line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, "HyperExp")
                jdist = javaObject('jline.lang.processes.HyperExp', line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue, line_dist.getParam(3).paramValue);
            elseif isa(line_dist, 'Lognormal')
                jdist = javaObject('jline.lang.processes.Lognormal', line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'Pareto')
                jdist = javaObject('jline.lang.processes.Pareto', line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'MAP')
                D0 = line_dist.D(0);
                D1 = line_dist.D(1);
                jdist = javaObject('jline.lang.processes.MAP', JLINE.from_line_matrix(D0), JLINE.from_line_matrix(D1));
            elseif isa(line_dist, 'MMPP2')
                lambda0 =  line_dist.getParam(1).paramValue;
                lambda1 =  line_dist.getParam(2).paramValue;
                sigma0 =  line_dist.getParam(3).paramValue;
                sigma1 =  line_dist.getParam(4).paramValue;
                jdist = javaObject('jline.lang.processes.MMPP2', lambda0, lambda1, sigma0, sigma1);
            elseif isa(line_dist, 'NHPP')
                jdist = javaObject('jline.lang.processes.NHPP', line_dist.getBreakpoints(), line_dist.getRates(), logical(line_dist.isCyclic()));
            elseif isa(line_dist, 'NNPP')
                if strcmp(line_dist.getKind(), 'eptmp')
                    jdist = javaMethod('eptmp', 'jline.lang.processes.NNPP', line_dist.alpha, ...
                        line_dist.gamma, line_dist.omega, line_dist.phi, line_dist.getHorizon(), ...
                        line_dist.getDispersion(), logical(line_dist.isCyclic()), int32(line_dist.getQ()));
                else
                    jdist = javaMethod('piecewiseLinear', 'jline.lang.processes.NNPP', line_dist.times, ...
                        line_dist.rates, line_dist.getDispersion(), logical(line_dist.isCyclic()), ...
                        int32(line_dist.getQ()));
                end
            elseif isa(line_dist, 'BMMAPt')
                % Mark-major, then batch, then segment: the JAR constructor takes
                % List<List<List<Matrix>>>. Only the blocks cross; the per-mark and
                % aggregate schedules are derived on the far side, so the two cannot
                % disagree about their own sum.
                segA = line_dist.getD0Segments();
                jA = javaObject('java.util.ArrayList');
                for k = 1:numel(segA)
                    jA.add(JLINE.from_line_matrix(segA{k}));
                end
                jBlocks = javaObject('java.util.ArrayList');
                for c = 1:line_dist.getNumberOfTypes
                    jc = javaObject('java.util.ArrayList');
                    for b = 1:line_dist.getMaxBatchSize
                        jb = javaObject('java.util.ArrayList');
                        segs = line_dist.getBatchSegments(c, b);
                        for k = 1:numel(segs)
                            jb.add(JLINE.from_line_matrix(segs{k}));
                        end
                        jc.add(jb);
                    end
                    jBlocks.add(jc);
                end
                jdist = javaObject('jline.lang.processes.BMMAPt', ...
                    line_dist.getBreakpoints(), jA, jBlocks, logical(line_dist.isCyclic()));
            elseif isa(line_dist, 'MMAPt') || isa(line_dist, 'MPHt')
                % The MARKED schedules: mark-major lists of per-segment matrices,
                % which the JAR constructors take as List<List<Matrix>>.
                if isa(line_dist, 'MMAPt')
                    segA = line_dist.getD0Segments();
                    blocks = line_dist.getMarkSegments();
                else
                    segA = line_dist.getAlphaSegments();
                    blocks = line_dist.getExitSegments();
                end
                jA = javaObject('java.util.ArrayList');
                for k = 1:numel(segA)
                    jA.add(JLINE.from_line_matrix(segA{k}));
                end
                jBlocks = javaObject('java.util.ArrayList');
                for c = 1:numel(blocks)
                    jc = javaObject('java.util.ArrayList');
                    for k = 1:numel(blocks{c})
                        jc.add(JLINE.from_line_matrix(blocks{c}{k}));
                    end
                    jBlocks.add(jc);
                end
                if isa(line_dist, 'MMAPt')
                    jdist = javaObject('jline.lang.processes.MMAPt', ...
                        line_dist.getBreakpoints(), jA, jBlocks, logical(line_dist.isCyclic()));
                else
                    jS = javaObject('java.util.ArrayList');
                    Sseg = line_dist.getSSegments();
                    for k = 1:numel(Sseg)
                        jS.add(JLINE.from_line_matrix(Sseg{k}));
                    end
                    jdist = javaObject('jline.lang.processes.MPHt', ...
                        line_dist.getBreakpoints(), jA, jS, jBlocks, logical(line_dist.isCyclic()));
                end
            elseif isa(line_dist, 'MPH') % before MarkedMAP (MPH < MarkedMAP)
                % Written as (alpha, S, exits); the lowering to the M3A cell is the
                % JAR constructor's job, so the class survives the crossing.
                jExits = javaObject('java.util.ArrayList');
                for c = 1:line_dist.getNumberOfTypes
                    jExits.add(JLINE.from_line_matrix(line_dist.getExitVector(c)));
                end
                jdist = javaObject('jline.lang.processes.MPH', ...
                    JLINE.from_line_matrix(line_dist.getAlpha()), ...
                    JLINE.from_line_matrix(line_dist.getSubgenerator()), jExits);
            elseif isa(line_dist, 'MAPt') || isa(line_dist, 'PHt')
                % Both sides hold the schedule as per-segment matrix lists; the
                % JAR constructors take java.util.List<Matrix>
                if isa(line_dist, 'MAPt')
                    segA = line_dist.getD0Segments();
                    segB = line_dist.getD1Segments();
                else
                    segA = line_dist.getAlphaSegments();
                    segB = line_dist.getSSegments();
                end
                jA = javaObject('java.util.ArrayList');
                jB = javaObject('java.util.ArrayList');
                for k = 1:numel(segA)
                    jA.add(JLINE.from_line_matrix(segA{k}));
                    jB.add(JLINE.from_line_matrix(segB{k}));
                end
                jdist = javaObject(['jline.lang.processes.' class(line_dist)], ...
                    line_dist.getBreakpoints(), jA, jB, logical(line_dist.isCyclic()));
            elseif isa(line_dist, 'BMAP') % before MarkedMAP (BMAP < MarkedMAP)
                % Both sides use MarkedMAP layout {D0,D1_total,D1..DK} -- see _kb/12-interfaces-and-docs.md
                nmp = length(line_dist.process);
                jD = javaArray('jline.util.matrix.Matrix', nmp);
                for k = 1:nmp
                    jD(k) = JLINE.from_line_matrix(line_dist.process{k});
                end
                jdist = javaObject('jline.lang.processes.BMAP', javaObject('jline.util.matrix.MatrixCell', jD));
            elseif isa(line_dist, 'MarkedMMPP')
                nmp = length(line_dist.params); % {D0, D1, D11..D1K}
                jD = javaArray('jline.util.matrix.Matrix', nmp);
                for k = 1:nmp
                    jD(k) = JLINE.from_line_matrix(line_dist.getParam(k).paramValue);
                end
                jdist = javaObject('jline.lang.processes.MarkedMMPP', javaObject('jline.util.matrix.MatrixCell', jD));
            elseif isa(line_dist, 'MarkedMAP')
                nmp = length(line_dist.params); % {D0, D1, D11..D1K}
                jD = javaArray('jline.util.matrix.Matrix', nmp);
                for k = 1:nmp
                    jD(k) = JLINE.from_line_matrix(line_dist.getParam(k).paramValue);
                end
                jdist = javaObject('jline.lang.processes.MarkedMAP', javaObject('jline.util.matrix.MatrixCell', jD));
            elseif isa(line_dist, 'DMAP')
                jdist = javaObject('jline.lang.processes.DMAP', javaObject('jline.util.matrix.MatrixCell', JLINE.from_line_matrix(line_dist.getParam(1).paramValue), JLINE.from_line_matrix(line_dist.getParam(2).paramValue)));
            elseif isa(line_dist, 'ME')
                jdist = javaObject('jline.lang.processes.ME', JLINE.from_line_matrix(line_dist.getParam(1).paramValue), JLINE.from_line_matrix(line_dist.getParam(2).paramValue));
            elseif isa(line_dist, 'RAP')
                jdist = javaObject('jline.lang.processes.RAP', JLINE.from_line_matrix(line_dist.getParam(1).paramValue), JLINE.from_line_matrix(line_dist.getParam(2).paramValue));
            elseif isa(line_dist, 'MMDP2') % before MMDP (MMDP2 < MMDP)
                jdist = javaObject('jline.lang.processes.MMDP2', line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue, line_dist.getParam(3).paramValue, line_dist.getParam(4).paramValue);
            elseif isa(line_dist, 'MMDP')
                jdist = javaObject('jline.lang.processes.MMDP', JLINE.from_line_matrix(line_dist.getParam(1).paramValue), JLINE.from_line_matrix(line_dist.getParam(2).paramValue));
            elseif isa(line_dist, 'Normal')
                jdist = javaObject('jline.lang.processes.Normal', line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'Bernoulli')
                jdist = javaObject('jline.lang.processes.Bernoulli', line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'Geometric')
                jdist = javaObject('jline.lang.processes.Geometric', line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'Poisson')
                jdist = javaObject('jline.lang.processes.Poisson', line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'Binomial')
                jdist = javaObject('jline.lang.processes.Binomial', int32(line_dist.getParam(1).paramValue), line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'DiscreteUniform')
                jdist = javaObject('jline.lang.processes.DiscreteUniform', line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'EmpiricalCDF')
                % MATLAB stores data as [cdf, x] column pairs; the JAR two-argument
                % constructor takes (cdfdata, xdata)
                if size(line_dist.data, 2) >= 2
                    jdist = javaObject('jline.lang.processes.EmpiricalCDF', JLINE.from_line_matrix(line_dist.data(:,1)), JLINE.from_line_matrix(line_dist.data(:,2)));
                else
                    jdist = javaObject('jline.lang.processes.EmpiricalCDF', JLINE.from_line_matrix(line_dist.data));
                end
            elseif isa(line_dist, 'PH')
                alpha = line_dist.getParam(1).paramValue;
                T = line_dist.getParam(2).paramValue;
                jdist = javaObject('jline.lang.processes.PH', JLINE.from_line_matrix(alpha), JLINE.from_line_matrix(T));
            elseif isa(line_dist, 'Uniform')
                jdist = javaObject('jline.lang.processes.Uniform', line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'Weibull')
                jdist = javaObject('jline.lang.processes.Weibull', line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'LogLogistic')
                % JAR constructor takes (shape, scale); getParam(1) is the scale alpha
                jdist = javaObject('jline.lang.processes.LogLogistic', line_dist.getParam(2).paramValue, line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'MassAtOrigin')
                jdist = javaObject('jline.lang.processes.MassAtOrigin', jlinebridge.Process.from_line_distribution(line_dist.getInner()), line_dist.getP0());
            elseif isa(line_dist, 'Defective')
                jdist = javaObject('jline.lang.processes.Defective', jlinebridge.Process.from_line_distribution(line_dist.getInner()), line_dist.getPInf());
            elseif isa(line_dist, 'Zipf')
                jdist = javaObject('jline.lang.processes.Zipf', line_dist.getParam(3).paramValue, line_dist.getParam(4).paramValue);
            elseif isa(line_dist, 'Immediate')
                jdist = javaObject('jline.lang.processes.Immediate');
            elseif isempty(line_dist) || isa(line_dist, 'Disabled')
                jdist = javaObject('jline.lang.processes.Disabled');
                return;
            elseif isa(line_dist, 'Trace') % before Replayer (Trace < Replayer)
                jdist = javaObject('jline.lang.processes.Trace', line_dist.params{1}.paramValue);
            elseif isa(line_dist, 'Replayer')
                jdist = javaObject('jline.lang.processes.Replayer', line_dist.params{1}.paramValue);
            elseif isa(line_dist, 'Prior')
                % Convert Prior: each alternative is a distribution
                dists = line_dist.getParam(1).paramValue;
                probs = line_dist.getParam(2).paramValue;
                jdists = java.util.ArrayList();
                for k = 1:length(dists)
                    jdists.add(JLINE.from_line_distribution(dists{k}));
                end
                jdist = javaObject('jline.lang.processes.Prior', jdists, probs);
            else
                line_error('LINE:unsupported:Backend', 'JLINE','Distribution not supported by JLINE.');
            end
        end

        function [jRemDist, jRemPol] = from_line_signal_removal(line_class)
            % FROM_LINE_SIGNAL_REMOVAL Marshal a signal class's batch-removal
            % distribution and removal policy. Returns empties when the class
            % uses the defaults (remove exactly 1, RANDOM policy), so callers
            % can keep using the short JAR constructors in that case.
            jRemDist = [];
            jRemPol = [];
            if isprop(line_class, 'removalDistribution') && ~isempty(line_class.removalDistribution) ...
                    && ~isa(line_class.removalDistribution, 'Disabled')
                jRemDist = JLINE.from_line_distribution(line_class.removalDistribution);
            end
            if isprop(line_class, 'removalPolicy') && ~isempty(line_class.removalPolicy)
                if ~isempty(jRemDist) || line_class.removalPolicy ~= RemovalPolicy.RANDOM
                    jRemPol = jline.lang.constant.RemovalPolicy.fromID(int32(line_class.removalPolicy));
                end
            elseif ~isempty(jRemDist)
                jRemPol = jline.lang.constant.RemovalPolicy.RANDOM;
            end
        end

        function matlab_dist = from_jline_distribution(jdist)
            if isa(jdist, 'jline.lang.processes.Exp')
                matlab_dist = Exp(jdist.getRate());
            elseif isa(jdist, 'jline.lang.processes.Det')
                matlab_dist = Det(jdist.getParam(1).getValue);
            elseif isa(jdist, 'jline.lang.processes.Erlang')
                matlab_dist = Erlang(jdist.getParam(1).getValue(),jdist.getNumberOfPhases());
            elseif isa(jdist, 'jline.lang.processes.Gamma')
                matlab_dist = Gamma(jdist.getParam(1).getValue,jdist.getParam(2).getValue);
            elseif isa(jdist, 'jline.lang.processes.HyperExp')
                matlab_dist = HyperExp(jdist.getParam(1).getValue, jdist.getParam(2).getValue, jdist.getParam(3).getValue);
            elseif isa(jdist, 'jline.lang.processes.Lognormal')
                matlab_dist = Lognormal(jdist.getParam(1).getValue,jdist.getParam(2).getValue);
            elseif isa(jdist, 'jline.lang.processes.Pareto')
                matlab_dist = Pareto(jdist.getParam(1).getValue,jdist.getParam(2).getValue);
            elseif isa(jdist, 'jline.lang.processes.Uniform')
                matlab_dist = Uniform(jdist.getParam(1).getValue,jdist.getParam(2).getValue);
            elseif isa(jdist, 'jline.lang.processes.Weibull')
                matlab_dist = Weibull(jdist.getParam(1).getValue,jdist.getParam(2).getValue);
            elseif isa(jdist, 'jline.lang.processes.LogLogistic')
                matlab_dist = LogLogistic(jdist.getShape(), jdist.getScale());
            elseif isa(jdist, 'jline.lang.processes.MassAtOrigin')
                matlab_dist = MassAtOrigin(jlinebridge.Process.from_jline_distribution(jdist.getInner()), jdist.getP0());
            elseif isa(jdist, 'jline.lang.processes.Defective')
                matlab_dist = Defective(jlinebridge.Process.from_jline_distribution(jdist.getInner()), jdist.getPInf());
            elseif isa(jdist, 'jline.lang.processes.MAP')
                D0 = JLINE.from_jline_matrix(jdist.D(0));
                D1 = JLINE.from_jline_matrix(jdist.D(1));
                matlab_dist = MAP({D0, D1});
            elseif isa(jdist, 'jline.lang.processes.APH')
                alpha = JLINE.from_jline_matrix(jdist.getInitProb());
                T = JLINE.from_jline_matrix(jdist.getSubgenerator());
                matlab_dist = APH(alpha(:)', T);
            elseif isa(jdist, 'jline.lang.processes.PH')
                alpha = JLINE.from_jline_matrix(jdist.getInitProb());
                T = JLINE.from_jline_matrix(jdist.getSubgenerator());
                matlab_dist = PH(alpha(:)', T);
            elseif isa(jdist, 'jline.lang.processes.Coxian')
                if jdist.getNumberOfPhases == 2
                    matlab_dist = Coxian([jdist.getParam(1).getValue.get(0), jdist.getParam(1).getValue.get(1)], [jdist.getParam(2).getValue.get(0),1]);
                else
                    jmu = jdist.getParam(1).getValue;
                    jphi = jdist.getParam(2).getValue;
                    mu = zeros(1, jmu.size);
                    phi = zeros(1, jphi.size);
                    for i = 1:jmu.size
                        mu(i) = jmu.get(i-1);
                    end
                    for i = 1:jphi.size
                        phi(i) = jphi.get(i-1);
                    end
                    matlab_dist = Coxian(mu, phi);
                end
            elseif isa(jdist, 'jline.lang.processes.Zipf')
                matlab_dist = Zipf(jdist.getParam(3).getValue, jdist.getParam(4).getValue);
            elseif isa(jdist, 'jline.lang.processes.DiscreteSampler')
                jpMat = jdist.getParam(1).getValue;
                jxMat = jdist.getParam(2).getValue;
                p = zeros(1, jpMat.length);
                x = zeros(1, jxMat.length);
                for i = 1:jpMat.length
                    p(i) = jpMat.get(i-1);
                end
                for i = 1:jxMat.length
                    x(i) = jxMat.get(i-1);
                end
                matlab_dist = DiscreteSampler(p, x);
            elseif isa(jdist, 'jline.lang.processes.Immediate')
                matlab_dist = Immediate();
            elseif isa(jdist, 'jline.lang.processes.Disabled')
                matlab_dist = Disabled();
            elseif isa(jdist, 'jline.lang.processes.MMPP2')
                matlab_dist = MMPP2(jdist.getParam(1).getValue, jdist.getParam(2).getValue, jdist.getParam(3).getValue, jdist.getParam(4).getValue);
            elseif isa(jdist, 'jline.lang.processes.NHPP')
                jBp = jdist.getBreakpoints();
                jRates = jdist.getRates();
                bp = zeros(1, length(jBp));
                rates = zeros(1, length(jRates));
                for k = 1:length(jBp)
                    bp(k) = jBp(k);
                end
                for k = 1:length(jRates)
                    rates(k) = jRates(k);
                end
                matlab_dist = NHPP(bp, rates, logical(jdist.isCyclic()));
            elseif isa(jdist, 'jline.lang.processes.NNPP')
                if strcmp(char(jdist.getKind()), 'eptmp')
                    matlab_dist = NNPP.eptmp(double(jdist.getAlpha()), double(jdist.getGamma()), ...
                        double(jdist.getOmega()), double(jdist.getPhi()), jdist.getHorizon(), ...
                        jdist.getDispersion(), logical(jdist.isCyclic()), double(jdist.getQ()));
                else
                    matlab_dist = NNPP.piecewiseLinear(double(jdist.getTimes()), double(jdist.getRates()), ...
                        jdist.getDispersion(), logical(jdist.isCyclic()), double(jdist.getQ()));
                end
            elseif isa(jdist, 'jline.lang.processes.MMAPt') || isa(jdist, 'jline.lang.processes.MPHt')
                jBp = jdist.getBreakpoints();
                bp = zeros(1, length(jBp));
                for k = 1:length(jBp)
                    bp(k) = jBp(k);
                end
                isMMAPt = isa(jdist, 'jline.lang.processes.MMAPt');
                if isMMAPt
                    jA = jdist.getD0Segments(); jBlocks = jdist.getMarkSegments();
                else
                    jA = jdist.getAlphaSegments(); jBlocks = jdist.getExitSegments();
                end
                n = jA.size();
                segA = cell(1, n);
                for k = 1:n
                    segA{k} = JLINE.from_jline_matrix(jA.get(k-1));
                end
                Kmarks = jBlocks.size();
                blocks = cell(1, Kmarks);
                for c = 1:Kmarks
                    jc = jBlocks.get(c-1);
                    blocks{c} = cell(1, n);
                    for k = 1:n
                        blocks{c}{k} = JLINE.from_jline_matrix(jc.get(k-1));
                    end
                end
                if isMMAPt
                    matlab_dist = MMAPt(bp, segA, blocks, logical(jdist.isCyclic()));
                else
                    jS = jdist.getSSegments();
                    segS = cell(1, n);
                    for k = 1:n
                        segS{k} = JLINE.from_jline_matrix(jS.get(k-1));
                    end
                    matlab_dist = MPHt(bp, segA, segS, blocks, logical(jdist.isCyclic()));
                end
            elseif isa(jdist, 'jline.lang.processes.BMMAPt')
                jBp = jdist.getBreakpoints();
                bp = zeros(1, length(jBp));
                for k = 1:length(jBp)
                    bp(k) = jBp(k);
                end
                jA = jdist.getD0Segments();
                n = jA.size();
                segA = cell(1, n);
                for k = 1:n
                    segA{k} = JLINE.from_jline_matrix(jA.get(k-1));
                end
                Kmarks = jdist.getNumberOfTypes();
                Bmax = jdist.getMaxBatchSize();
                blocks = cell(1, Kmarks);
                for c = 1:Kmarks
                    blocks{c} = cell(1, Bmax);
                    for b = 1:Bmax
                        jb = jdist.getBatchSegments(c, b);
                        segs = cell(1, n);
                        for k = 1:n
                            segs{k} = JLINE.from_jline_matrix(jb.get(k-1));
                        end
                        blocks{c}{b} = segs;
                    end
                end
                matlab_dist = BMMAPt(bp, segA, blocks, logical(jdist.isCyclic()));
            elseif isa(jdist, 'jline.lang.processes.MPH')
                % Before the MarkedMAP arm: MPH subclasses it, so the general test
                % would rebuild a marked PH as a plain MarkedMAP and lose the class.
                jExits = jdist.getExitVectors();
                exits = cell(1, jExits.size());
                for c = 1:jExits.size()
                    exits{c} = JLINE.from_jline_matrix(jExits.get(c-1));
                end
                matlab_dist = MPH(JLINE.from_jline_matrix(jdist.getAlpha()), ...
                    JLINE.from_jline_matrix(jdist.getSubgenerator()), exits);
            elseif isa(jdist, 'jline.lang.processes.MAPt') || isa(jdist, 'jline.lang.processes.PHt')
                jBp = jdist.getBreakpoints();
                bp = zeros(1, length(jBp));
                for k = 1:length(jBp)
                    bp(k) = jBp(k);
                end
                isMAPt = isa(jdist, 'jline.lang.processes.MAPt');
                if isMAPt
                    jA = jdist.getD0Segments(); jB = jdist.getD1Segments();
                else
                    jA = jdist.getAlphaSegments(); jB = jdist.getSSegments();
                end
                n = jA.size();
                segA = cell(1, n); segB = cell(1, n);
                for k = 1:n
                    segA{k} = JLINE.from_jline_matrix(jA.get(k-1));
                    segB{k} = JLINE.from_jline_matrix(jB.get(k-1));
                end
                if isMAPt
                    matlab_dist = MAPt(bp, segA, segB, logical(jdist.isCyclic()));
                else
                    matlab_dist = PHt(bp, segA, segB, logical(jdist.isCyclic()));
                end
            elseif isa(jdist, 'jline.lang.processes.Prior')
                % Convert Prior from JAR to MATLAB
                jdists = jdist.getDistributions();
                nalt = jdists.size();
                dists = cell(1, nalt);
                for k = 1:nalt
                    dists{k} = JLINE.from_jline_distribution(jdists.get(k-1));
                end
                probs = jdist.getProbabilities();
                matlab_dist = Prior(dists, probs);
            elseif isa(jdist, 'jline.lang.processes.Normal')
                matlab_dist = Normal(jdist.getParam(1).getValue, jdist.getParam(2).getValue);
            elseif isa(jdist, 'jline.lang.processes.Bernoulli')
                matlab_dist = Bernoulli(jdist.getParam(1).getValue);
            elseif isa(jdist, 'jline.lang.processes.Geometric')
                matlab_dist = Geometric(jdist.getParam(1).getValue);
            elseif isa(jdist, 'jline.lang.processes.Poisson')
                matlab_dist = Poisson(jdist.getParam(1).getValue);
            elseif isa(jdist, 'jline.lang.processes.Binomial')
                matlab_dist = Binomial(double(jdist.getParam(1).getValue), jdist.getParam(2).getValue);
            elseif isa(jdist, 'jline.lang.processes.DiscreteUniform')
                matlab_dist = DiscreteUniform(jdist.getParam(1).getValue, jdist.getParam(2).getValue);
            elseif isa(jdist, 'jline.lang.processes.EmpiricalCDF')
                d = JLINE.from_jline_matrix(jdist.getData());
                if size(d, 2) >= 2 % stored as [cdf, x]; MATLAB ctor is (xdata, cdfdata)
                    matlab_dist = EmpiricalCDF(d(:,2), d(:,1));
                else
                    matlab_dist = EmpiricalCDF(d);
                end
            elseif isa(jdist, 'jline.lang.processes.Trace') % before Replayer (Trace < Replayer)
                v = jdist.getParam(1).getValue;
                if isa(v, 'java.lang.String'), v = char(v); end
                matlab_dist = Trace(v);
            elseif isa(jdist, 'jline.lang.processes.Replayer')
                v = jdist.getParam(1).getValue;
                if isa(v, 'java.lang.String'), v = char(v); end
                matlab_dist = Replayer(v);
            elseif isa(jdist, 'jline.lang.processes.DMAP')
                matlab_dist = DMAP(JLINE.from_jline_matrix(jdist.getParam(1).getValue), JLINE.from_jline_matrix(jdist.getParam(2).getValue));
            elseif isa(jdist, 'jline.lang.processes.ME')
                matlab_dist = ME(JLINE.from_jline_matrix(jdist.getParam(1).getValue), JLINE.from_jline_matrix(jdist.getParam(2).getValue));
            elseif isa(jdist, 'jline.lang.processes.RAP')
                matlab_dist = RAP(JLINE.from_jline_matrix(jdist.getParam(1).getValue), JLINE.from_jline_matrix(jdist.getParam(2).getValue));
            elseif isa(jdist, 'jline.lang.processes.MMDP2') % before MMDP (MMDP2 < MMDP)
                matlab_dist = MMDP2(jdist.getParam(1).getValue, jdist.getParam(2).getValue, jdist.getParam(3).getValue, jdist.getParam(4).getValue);
            elseif isa(jdist, 'jline.lang.processes.MMDP')
                matlab_dist = MMDP(JLINE.from_jline_matrix(jdist.getParam(1).getValue), JLINE.from_jline_matrix(jdist.getParam(2).getValue));
            elseif isa(jdist, 'jline.lang.processes.BMAP') % before MarkedMAP (BMAP < MarkedMAP)
                % JAR cell is MarkedMAP layout; rebuilt to standard {D0,D1,...} -- see _kb/12-interfaces-and-docs.md
                proc = jdist.getProcess();
                K = proc.size() - 2;
                D = cell(1, K+1);
                D{1} = JLINE.from_jline_matrix(proc.get(0));
                for k = 1:K
                    D{1+k} = JLINE.from_jline_matrix(proc.get(1+k));
                end
                matlab_dist = BMAP(D);
            elseif isa(jdist, 'jline.lang.processes.MarkedMMPP')
                proc = jdist.getProcess(); % {D0, D1, D11..D1K}
                K = proc.size() - 2;
                D = cell(1, K+2);
                for k = 1:K+2
                    D{k} = JLINE.from_jline_matrix(proc.get(k-1));
                end
                matlab_dist = MarkedMMPP(D, K);
            elseif isa(jdist, 'jline.lang.processes.MarkedMAP')
                proc = jdist.getProcess(); % {D0, D1, D11..D1K}
                K = proc.size() - 2;
                D = cell(1, K+2);
                for k = 1:K+2
                    D{k} = JLINE.from_jline_matrix(proc.get(k-1));
                end
                matlab_dist = MarkedMAP(D, K);
            else
                line_error('LINE:unsupported:Backend', 'JLINE','Distribution not supported by JLINE.');
            end
        end

        function [remDist, remPol] = from_jline_signal_removal(jclass)
            % FROM_JLINE_SIGNAL_REMOVAL Read back a JAR signal's batch-removal
            % distribution and policy for the MATLAB signal constructors.
            jRemDist = jclass.getRemovalDistribution();
            if isempty(jRemDist)
                remDist = [];
            else
                remDist = JLINE.from_jline_distribution(jRemDist);
            end
            jRemPol = jclass.getRemovalPolicy();
            if isempty(jRemPol)
                remPol = RemovalPolicy.RANDOM;
            else
                remPol = jRemPol.getID();
            end
        end

        function jfun = reward_handle_to_tabulatedfun(rewardFn, sn)
            % REWARD_HANDLE_TO_TABULATEDFUN Convert a MATLAB reward function
            % handle to a Java TabulatedRewardFunction by pre-computing its
            % value over an enumerable superset of the aggregated state space.
            %
            % The domain per class r is: all per-station count vectors with
            % sum <= njobs(r) for closed classes, and per-station counts capped
            % by classcap(i,r) (or the default CTMC cutoff of 100 when
            % infinite) for open classes. The JAR reward analyzer evaluates the
            % function only on reachable stateSpaceAggr rows, which are a
            % subset of this domain; unseen states raise a descriptive error.
            %
            % @param rewardFn MATLAB reward handle @(state) or @(state, sn)
            % @param sn Network struct
            % @return jfun Java jline.lang.reward.TabulatedRewardFunction

            M = sn.nstations;
            K = sn.nclasses;

            % Per-class families of feasible per-station count vectors, with a
            % guard against combinatorial explosion (as in the PAS precompute)
            classVecs = cell(1, K);
            total = 1;
            for r = 1:K
                if isfinite(sn.njobs(r)) && sn.njobs(r) > 0
                    classVecs{r} = JLINE.reward_enum_capped(M, sn.njobs(r)*ones(1,M), sn.njobs(r));
                else
                    caps = zeros(1, M);
                    for i = 1:M
                        if sn.sched(i) == SchedStrategy.EXT
                            % Source never holds jobs in the aggregated CTMC state -- see _kb/04-networkstruct.md
                            caps(i) = 0;
                            continue;
                        end
                        c = sn.classcap(i,r);
                        if ~isfinite(c)
                            c = 100; % default CTMC cutoff (see solver_ctmc_reward)
                        end
                        caps(i) = c;
                    end
                    classVecs{r} = JLINE.reward_enum_capped(M, caps, Inf);
                end
                total = total * size(classVecs{r},1);
                if total > 5e6
                    line_error('LINE:numerical:StateSpace', 'JLINE', 'Reward pre-computation would enumerate more than 5e6 aggregated states; set finite class capacities (or smaller populations) for JLINE conversion.');
                end
            end

            % Index maps for RewardState, as in solver_ctmc_reward
            nodeToStationMap = configureDictionary('int32', 'int32');
            classToIndexMap = configureDictionary('int32', 'int32');
            for ind = 1:sn.nnodes
                if sn.isstation(ind)
                    nodeToStationMap(int32(ind)) = sn.nodeToStation(ind);
                end
            end
            for r = 1:K
                classToIndexMap(int32(r)) = r;
            end

            jfun = javaObject('jline.lang.reward.TabulatedRewardFunction');
            counts = zeros(1, K);
            for r = 1:K
                counts(r) = size(classVecs{r}, 1);
            end
            idx = ones(1, K);
            while true
                row = zeros(1, M*K);
                for r = 1:K
                    row(((1:M)-1)*K + r) = classVecs{r}(idx(r), :);
                end
                rewardState = RewardState(row, sn, nodeToStationMap, classToIndexMap);
                % Try the new single-argument API first, then the backward
                % compatible @(state, sn) signature (as in solver_ctmc_reward)
                try
                    val = rewardFn(rewardState);
                catch ME
                    try
                        val = rewardFn(row, sn);
                    catch
                        rethrow(ME);
                    end
                end
                jfun.addValue(JLINE.from_line_matrix(row), double(val));
                % Advance the mixed-radix odometer over classes
                r = 1;
                while r <= K
                    idx(r) = idx(r) + 1;
                    if idx(r) <= counts(r)
                        break;
                    end
                    idx(r) = 1;
                    r = r + 1;
                end
                if r > K
                    break;
                end
            end
        end

        function V = reward_enum_capped(M, caps, budget)
            % REWARD_ENUM_CAPPED All integer row vectors v (1 x M) with
            % 0 <= v(i) <= caps(i) and sum(v) <= budget.
            if M == 1
                hi = min(caps(1), budget);
                V = (0:hi)';
                return
            end
            V = zeros(0, M);
            hi = min(caps(1), budget);
            for n = 0:hi
                Vsub = JLINE.reward_enum_capped(M-1, caps(2:end), budget - n);
                V = [V; [n*ones(size(Vsub,1),1), Vsub]]; %#ok<AGROW>
            end
        end

        function serfun = pas_handle_to_serializablefun(handle, nclasses, cap)
            % PAS_HANDLE_TO_SERIALIZABLEFUN Convert a PAS service rate function
            % mu(c) (MATLAB handle of the ordered class list) to a Java
            % SerializableFunction by pre-computing mu over every ordered prefix
            % up to the queue capacity.
            %
            % The JAR queries mu(c) with the ordered prefix as a row vector of
            % 0-based class indices (jline.lang.state.AfterEventStation), and the
            % PrecomputedRateFunction keys on the stringified vector, so values
            % are stored under the matching 0-based key.
            %
            % @param handle   MATLAB mu(c) handle taking a 1-based ordered class list
            % @param nclasses Number of classes
            % @param cap      Station capacity (max ordered-list length)
            % @return serfun  Java PrecomputedCDFunction

            % Guard against combinatorial explosion of ordered sequences
            nseq = 0; term = 1;
            for k = 1:cap
                term = term * nclasses;
                nseq = nseq + term;
            end
            if nseq > 5e6
                line_error('LINE:numerical:StateSpace', 'JLINE', sprintf('PAS service rate pre-computation would enumerate %d ordered states (nclasses=%d, cap=%d); too large for JLINE conversion.', nseq, nclasses, cap));
            end

            serfun = jline.util.PrecomputedRateFunction(nclasses, 0.0);
            JLINE.pas_enumerate_seqs(handle, serfun, nclasses, cap, []);
        end

        function pas_enumerate_seqs(handle, serfun, nclasses, cap, prefix)
            % PAS_ENUMERATE_SEQS Recursively enumerate ordered class sequences
            % (1-based, length 1..cap) and store mu(prefix) under the matching
            % 0-based key expected by the JAR.
            if ~isempty(prefix)
                val = handle(prefix);                       % mu(c), 1-based ordered list
                keyMat = JLINE.from_line_matrix(prefix - 1); % 0-based key (1 x p)
                serfun.addValue(keyMat, double(val));
            end
            if length(prefix) >= cap
                return;
            end
            for r = 1:nclasses
                JLINE.pas_enumerate_seqs(handle, serfun, nclasses, cap, [prefix, r]);
            end
        end

        function serfun = handle_to_serializablefun(handle, sn)
            % HANDLE_TO_SERIALIZABLEFUN Convert MATLAB function handle to Java SerializableFunction
            %
            % Pre-computes the function values for all possible state
            % combinations and creates a Java PrecomputedCDFunction object.
            %
            % @param handle MATLAB function handle that takes a vector ni and returns a scalar
            % @param sn Network struct containing njobs (population per class)
            % @return serfun Java PrecomputedCDFunction object

            % Get number of classes and maximum populations
            nclasses = sn.nclasses;
            njobs = sn.njobs;  % Population per class

            % For open classes (njobs=0), use a reasonable bound
            maxPop = njobs;
            for r = 1:nclasses
                if maxPop(r) == 0 || isinf(maxPop(r))
                    % For open classes, use sum of closed class populations or 100 as bound
                    maxPop(r) = max(100, sum(njobs(isfinite(njobs) & njobs > 0)));
                end
            end

            % Create Java PrecomputedCDFunction object
            serfun = jline.util.PrecomputedCDFunction(nclasses);

            % Enumerate all possible state combinations and pre-compute function values
            % Use recursive enumeration to handle arbitrary number of classes
            JLINE.enumerate_states(handle, serfun, maxPop, zeros(1, nclasses), 1);
        end

        function enumerate_states(handle, serfun, maxPop, currentState, classIdx)
            % ENUMERATE_STATES Recursively enumerate all state combinations
            %
            % @param handle MATLAB function handle
            % @param serfun Java PrecomputedCDFunction object to populate
            % @param maxPop Maximum population per class
            % @param currentState Current state being built
            % @param classIdx Current class index being enumerated

            nclasses = length(maxPop);

            if classIdx > nclasses
                % Complete state: errors NOT swallowed here (a lookup miss falls back to beta=1, i.e. unscaled)
                value = handle(currentState);
                % Convert to Java int array and add to serfun
                jstate = jline.util.matrix.Matrix(1, nclasses);
                for r = 1:nclasses
                    jstate.set(0, r-1, currentState(r));
                end
                if isscalar(value)
                    % Chain-independent beta_i(n): one scaling shared by every
                    % class, broadcast on the Java side.
                    serfun.addValue(jstate, double(value));
                else
                    % Chain-specific beta_{i,r}(n): keep the per-class vector whole (double[] overload), not the scalar one
                    serfun.addValue(jstate, double(value(:)'));
                end
                return;
            end

            % Enumerate all populations for current class
            for n = 0:maxPop(classIdx)
                currentState(classIdx) = n;
                JLINE.enumerate_states(handle, serfun, maxPop, currentState, classIdx + 1);
            end
        end

        function result = call_java_cdscaling(jfun, ni)
            % CALL_JAVA_CDSCALING Call a Java SerializableFunction for class dependence
            %
            % Converts a MATLAB vector to a Java Matrix and calls
            % the Java function's apply() method.
            %
            % @param jfun Java SerializableFunction<Matrix, Double> object
            % @param ni MATLAB vector representing the state (jobs per class)
            % @return result The scaling factor returned by the Java function

            % Convert MATLAB vector to Java Matrix
            if isrow(ni)
                jmatrix = jline.util.matrix.Matrix(1, length(ni));
                for r = 1:length(ni)
                    jmatrix.set(0, r-1, ni(r));
                end
            else
                jmatrix = jline.util.matrix.Matrix(length(ni), 1);
                for r = 1:length(ni)
                    jmatrix.set(r-1, 0, ni(r));
                end
            end

            % Call the Java function and convert result to MATLAB double
            jresult = jfun.apply(jmatrix);
            result = double(jresult);
        end

    end
end
