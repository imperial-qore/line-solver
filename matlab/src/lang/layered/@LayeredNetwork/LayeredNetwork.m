classdef LayeredNetwork < Model & Ensemble
    % LayeredNetwork Hierarchical software performance modeling framework
    %
    % LayeredNetwork implements Layered Queueing Networks (LQN) for modeling
    % hierarchical software systems with clients, application servers, and
    % resource layers. It supports modeling of complex software architectures
    % with tasks, entries, activities, and their interactions across multiple
    % system layers.
    %
    % @brief Layered queueing network for hierarchical software performance models
    %
    % Key characteristics:
    % - Hierarchical multi-layer architecture modeling
    % - Software-centric performance analysis
    % - Task and entry abstraction levels
    % - Activity-based detailed modeling
    % - Host resource modeling
    % - Client-server interaction patterns
    %
    % LQN model components:
    % - Hosts: Physical or logical processing resources
    % - Tasks: Software processes or services
    % - Entries: Service request entry points
    % - Activities: Detailed task execution steps
    % - Reference tasks: External workload generators
    %
    % LayeredNetwork is used for:
    % - Software performance engineering
    % - Multi-tier application modeling
    % - Microservice architecture analysis
    % - Distributed system performance evaluation
    % - Capacity planning for software systems
    %
    % Example:
    % @code
    % lqn = LayeredNetwork('WebApp');
    % client = Host(lqn, 'ClientTier', Inf);
    % server = Host(lqn, 'ServerTier', 4);
    % web_task = Task(lqn, 'WebServer', 1, server);
    % request_entry = Entry(lqn, 'ProcessRequest', web_task);
    % @endcode
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Hidden, Transient)
        % jline.lang.layered.LayeredNetwork mirror (set by Java-backed solvers).
        % Transient so copy()/save do not push it through Java serialization;
        % see the obj property of MNetwork.
        obj = [];
    end

    properties (Hidden)
        lsn;
        usedFeatures; % cell with structures of booleans listing the used classes
        % it must be accessed via getUsedLangFeatures
        % Per-layer blocks of the warm start the LAST initFromMarginal split.
        % Kept and not merely applied: see getInitMarginalBlocks.
        initmarginalblocks = {};
    end

    properties
        hosts = [];
        tasks = [];
        reftasks = [];
        activities = [];
        entries = [];
    end

    methods
        %public methods, including constructor

        function self = reset(self, isHard)
            if nargin<2
                isHard = false;
            end
            self.ensemble = {};
            if isHard
                self.hosts = {};
                self.tasks = {};
                self.reftasks = {};
                self.entries = {};
                self.activities = {};
            end
        end

        % constructor
        function self = LayeredNetwork(name, filename)
            % LAYEREDNETWORK Create a layered queueing network model
            %
            % @brief Creates a LayeredNetwork instance for hierarchical modeling
            % @param name String identifier for the layered model
            % @param filename Optional filename for model import/export
            % @return self LayeredNetwork instance ready for hierarchical modeling

            self@Ensemble({})
            if nargin<1 %~exist('name','var')
                [~,name]=fileparts(lineTempName);
            end
            name = char(name);
            self@Model(name);
            self.ensemble = {};
            self.hosts = {};
            self.tasks = {};
            self.reftasks = {};
            self.entries = {};
            self.activities = {};

            if nargin>=2 %exist('filename','var')
                self = LayeredNetwork.parseXML(filename, false);
            end
        end


        function sn = summary(self)
            % sn = SUMMARY()

            sn = self.getStruct;
        end

        plot(self, showTaskGraph)
        plotGraph(self, useNodes)
        plotGraphSimple(self, useNodes)
        plotTaskGraph(self, useNodes)
    end

    methods
        idx = getNodeIndex(self,node)
        node = getNodeByName(self,name)
        [names,hostnames,tasknames,entrynames,actnames] = getNodeNames(self)        

        writeXML(self,filename,useAbstractNames,standardSchema);
        writeSRVN(self,filename,useAbstractNames);
    end

    methods

        LQN = getStruct(self);

        function E = getNumberOfLayers(self)
            % E = GETNUMBEROFLAYERS()

            E = getNumberOfModels(self);
        end

        function E = getNumberOfModels(self)
            % E = GETNUMBEROFMODELS()

            if isempty(self.ensemble)
                self.ensemble = getEnsemble(self);
            end
            E = length(self.ensemble);
        end

        function layers = getLayers(self)
            % LAYERS = GETLAYERS()

            layers = getEnsemble(self);
        end

        % setUsedFeatures : records that a certain language feature has been used
        function self = setUsedLangFeature(self,e,className)
            % SELF = SETUSEDLANGFEATURE(SELF,E,CLASSNAME)

            self.usedFeatures{e}.setTrue(className);
        end

        function self = initUsedFeatures(self)
            % SELF = INITUSEDFEATURES()

            for e=1:getNumberOfModels(self)
                self.usedFeatures{e} = SolverFeatureSet;
            end
        end

        function usedFeatures = getUsedLangFeatures(self)
            % USEDFEATURES = GETUSEDLANGFEATURES()

            E = getNumberOfLayers(self);
            usedFeatures = cell(1,E);
            for e=1:E
                usedFeatures{e} = self.ensemble{e}.getUsedLangFeatures;
            end
            self.usedFeatures = usedFeatures;
        end

        function T = findSolver(self, metric, showAll)
            % T = FINDSOLVER(METRIC, SHOWALL)
            %
            % Which solvers and solver methods can analyze this layered model.
            %
            %   model.findSolver()               every runnable (solver, method) pair
            %   model.findSolver('tran')         ... that returns transients
            %   model.findSolver('', true)       also the refused pairs, and why
            %
            % One row per pair, with columns Solver, Method, Runnable, Class
            % ('exact', 'approx', 'bound' or 'simulation'), Metrics and Reason.
            % Method is the method name to pass as a solver method, so a row can be
            % acted on directly.
            %
            % FINDMETHOD and HELP are aliases.
            %
            % On a LayeredNetwork the families in play are the ones
            % FAMILYACCEPTSMODELCLASS admits for one, 'ln' and 'lqns'; the flat
            % Network families describe what they accept INSIDE a layer and
            % answering with them would answer a question that was not asked.
            %
            % See also SolverAUTO.findSolver, LayeredNetwork.getUsedLangFeatures
            if nargin < 2
                metric = '';
            end
            if nargin < 3
                showAll = false;
            end
            % The guard covers the CONSTRUCTION as well as the walk:
            % SolverAUTO probes every candidate with supports(model) as it
            % builds them, and a report must not print.
            verboseGuard = GlobalConstants.pushVerbose(VerboseLevel.SILENT); %#ok<NASGU>
            T = SolverAUTO(self, 'verbose', 0).findSolver(metric, showAll);
        end

        function T = findMethod(self, metric, showAll)
            % T = FINDMETHOD(METRIC, SHOWALL)
            % Alias of FINDSOLVER; see LayeredNetwork.findSolver.
            if nargin < 2
                metric = '';
            end
            if nargin < 3
                showAll = false;
            end
            T = self.findSolver(metric, showAll);
        end

        function T = help(self, metric, showAll)
            % T = HELP(METRIC, SHOWALL)
            % Alias of FINDSOLVER; see LayeredNetwork.findSolver. It shadows
            % the builtin HELP for LayeredNetwork objects, deliberately: an
            % object handed to HELP is a question about that model, and the
            % class documentation is still reached by name as
            % `help LayeredNetwork`.
            if nargin < 2
                metric = '';
            end
            if nargin < 3
                showAll = false;
            end
            T = self.findSolver(metric, showAll);
        end

        function view(self)
            jlqnmodel = JLINE.from_line_layered_network(self);
            jlqnmodel.view();
        end

        function result = nodeIndex(self, varargin)
            % NODEINDEX Alias for getNodeIndex
            result = self.getNodeIndex(varargin{:});
        end

        function result = nodeByName(self, varargin)
            % NODEBYNAME Alias for getNodeByName
            result = self.getNodeByName(varargin{:});
        end

        function result = nodeNames(self, varargin)
            % NODENAMES Alias for getNodeNames
            result = self.getNodeNames(varargin{:});
        end

        function result = struct(self, varargin)
            % STRUCT Alias for getStruct
            result = self.getStruct(varargin{:});
        end

        function result = numberOfLayers(self, varargin)
            % NUMBEROFLAYERS Alias for getNumberOfLayers
            result = self.getNumberOfLayers(varargin{:});
        end

        function result = numberOfModels(self, varargin)
            % NUMBEROFMODELS Alias for getNumberOfModels
            result = self.getNumberOfModels(varargin{:});
        end

        function result = layers(self, varargin)
            % LAYERS Alias for getLayers
            result = self.getLayers(varargin{:});
        end

        function result = usedLangFeatures(self, varargin)
            % USEDLANGFEATURES Alias for getUsedLangFeatures
            result = self.getUsedLangFeatures(varargin{:});
        end

        function sanitize(self)
            % SANITIZE()
            % Validates the LayeredNetwork configuration.
            % Ensures that if entries are defined, activities are also defined to serve those entries.

            numEntries = length(self.entries);
            numActivities = length(self.activities);

            if numEntries > 0 && numActivities == 0
                msg = sprintf('LayeredNetwork ''%s'' has %d entry(ies) but no activities. Entries must be bound to activities to form a valid LQN model. Use activity.boundTo(entry) to establish the binding.', self.name, numEntries);
                line_error(mfilename, msg);
            end
        end

        % Aggregate flat interface (Network-compatible) used by SolverENV.
        % An LQN is exposed as the block-diagonal union of its layer
        % networks: aggregate station/class/node counts are the sums over
        % layers, and matrices are laid out block-diagonally in the exact
        % ordering produced by SolverLN.getTranAvg. layerBlocks returns the
        % per-layer cumulative offsets and sizes that all these methods and
        % the SolverENV labeling share as a single source of truth.
        function [Roff, Coff, Msz, Ksz] = layerBlocks(self)
            % [ROFF,COFF,MSZ,KSZ] = LAYERBLOCKS()
            % Roff(e)/Coff(e): row/col offset (0-based) of layer e's block;
            % Msz(e)/Ksz(e): number of stations/classes of layer e.
            if isempty(self.ensemble)
                self.ensemble = getEnsemble(self);
            end
            E = length(self.ensemble);
            Msz = zeros(1,E); Ksz = zeros(1,E);
            for e=1:E
                Msz(e) = self.ensemble{e}.getNumberOfStations;
                Ksz(e) = self.ensemble{e}.getNumberOfClasses;
            end
            Roff = [0, cumsum(Msz(1:end-1))];
            Coff = [0, cumsum(Ksz(1:end-1))];
        end

        function M = getNumberOfStations(self)
            % M = GETNUMBEROFSTATIONS()
            % Aggregate (sum over layers) station count.
            [~,~,Msz] = self.layerBlocks;
            M = sum(Msz);
        end

        function K = getNumberOfClasses(self)
            % K = GETNUMBEROFCLASSES()
            % Aggregate (sum over layers) class count.
            [~,~,~,Ksz] = self.layerBlocks;
            K = sum(Ksz);
        end

        function N = getNumberOfNodes(self)
            % N = GETNUMBEROFNODES()
            % Aggregate (sum over layers) node count.
            if isempty(self.ensemble)
                self.ensemble = getEnsemble(self);
            end
            N = 0;
            for e=1:length(self.ensemble)
                N = N + self.ensemble{e}.getNumberOfNodes;
            end
        end

        function N = getNumberOfStatefulNodes(self)
            % N = GETNUMBEROFSTATEFULNODES()
            % Aggregate (sum over layers) stateful-node count. Used by
            % Environment.addStage to validate stage compatibility.
            if isempty(self.ensemble)
                self.ensemble = getEnsemble(self);
            end
            N = 0;
            for e=1:length(self.ensemble)
                N = N + self.ensemble{e}.getNumberOfStatefulNodes;
            end
        end

        function [Qt, Ut, Tt] = getTranHandles(self)
            % [QT,UT,TT] = GETTRANHANDLES()
            % Block-diagonal aggregate transient handles over the layer
            % networks. Off-diagonal cells are left empty (no cross-layer
            % station/class pairing); SolverLN.getTranAvg reproduces the same
            % block-diagonal layout so the handles only fix the M x K shape.
            [Roff, Coff, Msz, Ksz] = self.layerBlocks;
            M = sum(Msz); K = sum(Ksz);
            Qt = cell(M,K); Ut = cell(M,K); Tt = cell(M,K);
            for e=1:length(self.ensemble)
                [Qe, Ue, Te] = self.ensemble{e}.getTranHandles;
                for i=1:Msz(e)
                    for r=1:Ksz(e)
                        Qt{Roff(e)+i, Coff(e)+r} = Qe{i,r};
                        Ut{Roff(e)+i, Coff(e)+r} = Ue{i,r};
                        Tt{Roff(e)+i, Coff(e)+r} = Te{i,r};
                    end
                end
            end
        end

        function initFromMarginal(self, n, options)
            % INITFROMMARGINAL(N, OPTIONS)
            % Split the aggregate (M x K) marginal queue-length matrix N into
            % per-layer blocks and warm-start each layer network. This is the
            % state-continuity mechanism used by SolverENV across environment
            % switches.
            if nargin<3
                options = Solver.defaultOptions;
            end
            [Roff, Coff, Msz, Ksz] = self.layerBlocks;
            blocks = cell(1, length(self.ensemble));
            for e=1:length(self.ensemble)
                block = n(Roff(e)+1:Roff(e)+Msz(e), Coff(e)+1:Coff(e)+Ksz(e));
                self.ensemble{e}.initFromMarginal(block, options);
                blocks{e} = block;
            end
            self.initmarginalblocks = blocks;
        end

        function blocks = getInitMarginalBlocks(self)
            % BLOCKS = GETINITMARGINALBLOCKS()
            % Per-layer blocks of the warm start the last initFromMarginal
            % split, or {} when none was supplied.
            %
            % APPLYING A WARM START TO AN LQN IS NOT ENOUGH TO MAKE IT STICK.
            % The layered fixed point resets every layer it re-solves, so the
            % state written above is back to the layer's default by the time
            % any transient reads it, and each layer's transient then restarts
            % at that layer's own equilibrium. SolverLN replays these blocks
            % after the fixed point and before the layer transients
            % (replayInitMarginal_), which is what carries the queue lengths of
            % a SolverENV stage across an environment switch.
            blocks = self.initmarginalblocks;
        end

        % Getter methods for API consistency with Java/Python
        function val = getHosts(obj)
            % GETHOSTS Get the hosts/processors in the network
            val = obj.hosts;
        end

        function val = getTasks(obj)
            % GETTASKS Get the tasks in the network
            val = obj.tasks;
        end

        function val = getEntries(obj)
            % GETENTRIES Get the entries in the network
            val = obj.entries;
        end

        function val = getActivities(obj)
            % GETACTIVITIES Get the activities in the network
            val = obj.activities;
        end

    end

    methods (Static)
        function myLN = readXML(filename, verbose)
            if nargin < 2
                verbose = false;
            end
            myLN = LayeredNetwork.parseXML(filename, verbose);
        end
        
        function myLN = load(filename, verbose)
            % MYLN = LOAD(FILENAME, VERBOSE) read an LQN file in either interchange:
            % LQN XML, or SRVN text when the file does not open with '<' (srvn_is_file)
            if nargin < 2
                verbose = false;
            end
            if exist(char(filename), 'file') == 2 && srvn_is_file(filename)
                myLN = LayeredNetwork.parseSRVN(filename, verbose);
            else
                myLN = LayeredNetwork.parseXML(filename, verbose);
            end
        end
        
        myLN = parseXML(filename, verbose)

        myLN = parseSRVN(filename, verbose)

        function myLN = fromNetwork(model)
            myLN = QN2LQN(model);
        end
    end
end
