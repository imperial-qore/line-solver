classdef Replayer < Distribution
    % Empirical time series from a trace
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.
    
    properties
        data;
        cursample; 
    end
    
    methods
        %Constructor
        function self = Replayer(data)
            self@Distribution('Replayer',1,[0,Inf]);
            if ischar(data) % interpret as string
                % SELF = REPLAYER(FILENAME)
                fileName = data;
                if isfile(fileName)
                    dirStruct = dir(fileName);
                    fileName = [dirStruct.folder,filesep,dirStruct.name];
                elseif exist(fileName,'file') == 2
                    % found on the MATLAB path rather than relative to pwd, where dir() would return nothing
                    fileName = which(fileName);
                else
                    line_error(mfilename,'The file cannot be located, use the full file path.');
                end
                setParam(self, 1, 'fileName', fileName);
                self.data = [];
                % Create Java object after file validation with validated path
                self.obj = jline.lang.processes.Replayer(fileName);
            else
                self.data = data;
                self.cursample = 0;
                % Create Java object directly with array data
                self.obj = jline.lang.processes.Replayer(data);
            end
        end
        
        function load(self)
            % LOAD()
            
            fileName = self.getParam(1).paramValue;
            self.data = load(fileName);
            self.data = self.data(:);
            self.cursample = 0;
        end
        
        function unload(self)
            % UNLOAD()
            
            self.data = [];
        end
        
        function rate = getRate(self)
            rate = 1 / self.getMean;
        end
        
        function ex = getMean(self)
            % EX = GETMEAN()
            
            % Get distribution mean
            if isempty(self.data)
                self.load();
            end
            ex = mean(self.data);
        end
        
        function SCV = getSCV(self)
            % SCV = GETSCV()
            
            % Get distribution squared coefficient of variation (SCV = variance / mean^2)
            if isempty(self.data)
                self.load();
            end
            SCV = var(self.data)/mean(self.data)^2;
        end
        
        function SKEW = getSkewness(self)
            % SKEW = GETSKEWNESS()
            
            % Get distribution skewness
            if isempty(self.data)
                load(self);
            end
            SKEW = skewness(self.data,0); % ,0 ensures Apache Commons equivalence in Java
        end
        
        function result = isNHPP(self, varargin)
            % RESULT = ISNHPP()
            %
            % Test whether the trace is a sample path of a NON-HOMOGENEOUS
            % POISSON process, by the conditional-uniform KS test with the Lewis
            % refinement (INFER_NHPP_KS).
            %
            % WHY THE QUESTION IS WORTH ASKING. A Replayer is used wherever a
            % measured stream is fed to a solver, and every analytical method
            % that consumes it as an arrival process assumes SOMETHING about its
            % dependence structure. This test says whether the Poisson
            % assumption -- independent increments, whatever the rate does with
            % time -- survives contact with the data, which is the assumption a
            % time-varying analysis (SolverFLD's 'mtginf', 'mol', 'tvms') rests
            % on. A small p-value says the stream is not Poisson at any rate
            % function, so those methods are answering a different process.
            %
            % The trace holds INTER-ARRIVAL times, so the arrival epochs are
            % their cumulative sum and the horizon is the last of them.
            %
            % Returns the struct of INFER_NHPP_KS: statistic, pvalue, n,
            % uniforms and transformed. Options are passed through.
            %
            % Reference: S.-H. Kim, W. Whitt (2014). Are call center and hospital
            % arrivals well modeled by nonhomogeneous Poisson processes?
            % Manufacturing & Service Operations Management 16(3), 464-480.
            %
            % See also INFER_NHPP_KS.
            if isempty(self.data)
                self.load();
            end
            ia = self.data(:);
            if numel(ia) < 2
                line_error(mfilename, 'the trace needs at least two inter-arrival times to test.');
            end
            epochs = cumsum(ia);
            result = infer_nhpp_ks(epochs, epochs(end), varargin{:});
        end

        function distr = fitExp(self)
            % DISTR = FITEXP()
            
            distr = Exp.fitMean(self.getMean);
        end
        
        function distr = fitAPH(self)
            % DISTR = FITAPH()
            distr = APH.fit(self.getMean, self.getSCV, self.getSkewness);
                distr.obj = self.obj.fitAPH();
        end
        
        function distr = fitCoxian(self)
            % DISTR = FITCOXIAN()
            distr = Cox2.fit(self.getMean, self.getSCV, self.getSkewness);
            
        end

        function X = sample(self)
            % X = SAMPLE()
            self.cursample = self.cursample + 1;
            X = self.data(self.cursample);
        end
        
        function L = evalLST(self, s)
            % L = EVALST(S)
            % Evaluate the Laplace-Stieltjes transform of the distribution function at t
            if isempty(self.data)
                self.load();
            end
            L = mean(exp(-s*self.data));
        end
    end
end

