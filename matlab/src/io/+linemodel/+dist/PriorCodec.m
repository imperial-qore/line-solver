classdef PriorCodec
    % PRIORCODEC  Codec of Prior: a discrete mixture of alternatives with prior
    % probabilities, or a continuous parameter law plus the factory it feeds,
    % the factory carried as the distribution it builds with the parameter
    % left in the slots it fills (FACTORY, SLOTSUBST).
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Prior'}; end
        function c = types(), c = {'Prior'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'Prior';
            if dist.isContinuousPrior()
                % getNumAlternatives is NaN here, so the discrete branch below would
                % emit an EMPTY alternative set -- see _kb/09-ldes-and-cache.md
                d{'kind'} = 'continuous';
                d{'paramDist'} = linemodel.DistCodec.encode(dist.paramDist);
                d{'factory'} = linemodel.dist.PriorCodec.factory(dist);
            else
                d{'kind'} = 'discrete';
                alts = {};
                for ai = 1:dist.getNumAlternatives()
                    altDist = dist.getAlternative(ai);
                    altJson = linemodel.DistCodec.encode(altDist);
                    if ~isempty(altJson)
                        alts{end+1} = altJson; %#ok<AGROW>
                    end
                end
                d{'distributions'} = alts;
                d{'probabilities'} = dist.probabilities(:)';
            end
        end
        function dist = decode(d)
            dist = [];
            kind = 'discrete';
            if isfield(d, 'kind') && ~isempty(d.kind)
                kind = char(d.kind);
            end
            if strcmp(kind, 'continuous')
                if ~isfield(d, 'paramDist') || ~isfield(d, 'factory')
                    line_error('LINE:input:Format', 'linemodel_load', ['A continuous Prior carries "paramDist" and "factory" ' ...
                        '(a template distribution plus the parameter slots it fills)']);
                end
                paramDist = linemodel.DistCodec.decode(d.paramDist);
                fac = d.factory;
                if ~isfield(fac, 'template') || ~isfield(fac, 'slots')
                    line_error('LINE:input:Format', 'linemodel_load', 'A continuous Prior factory carries "template" and "slots"');
                end
                tmpl = fac.template;
                slots = fac.slots;
                if ~iscell(slots)
                    slots = cellstr(slots);
                end
                dist = Prior(paramDist, @(theta) linemodel.DistCodec.decode( ...
                    linemodel.dist.PriorCodec.slotSubst(tmpl, slots, theta)));
                return;
            end
            if isfield(d, 'distributions') && isfield(d, 'probabilities')
                altJsons = d.distributions;
                probs = d.probabilities;
                if ~iscell(altJsons)
                    % jsondecode may return struct array instead of cell
                    altJsons = num2cell(altJsons);
                end
                alts = cell(1, length(altJsons));
                for ai = 1:length(altJsons)
                    alts{ai} = linemodel.DistCodec.decode(altJsons{ai});
                end
                probs = probs(:)';
                dist = Prior(alts, probs);
            end
        end

        function f = factory(prior)
            % Encode a continuous Prior's factory as the distribution it BUILDS.
            %
            % The handle theta -> Distribution cannot cross JSON, but the distribution it
            % returns can, with the parameter left in the slot the handle fills: probing at
            % two distinct quantiles of the parameter law identifies that slot, and a reader
            % that substitutes theta there rebuilds the same alternative at ANY node count,
            % so options.samples still means what it means in MATLAB. A factory that
            % transforms the parameter instead of placing it (@(m) Exp(1/m)) has no such
            % slot and is refused by name -- see _kb/09-ldes-and-cache.md.
            tol = 1e-12;
            t1 = Prior.quantile(prior.paramDist, 1/3);
            t2 = Prior.quantile(prior.paramDist, 2/3);
            if ~(t2 > t1 * (1 + tol))
                line_error('LINE:unsupported:Prior', 'linemodel_save', ['A continuous Prior whose parameter law is concentrated at one ' ...
                    'point cannot be encoded: the two probes of the factory coincide, so the parameter ' ...
                    'slot cannot be identified. Use the discrete form Prior({dist}, 1) instead.']);
            end
            d1 = prior.distFactory(t1);
            d2 = prior.distFactory(t2);
            if ~isa(d1, 'Distribution') || ~isa(d2, 'Distribution')
                line_error('LINE:input:Model', 'linemodel_save', 'The distribution factory of a Prior must return a Distribution object');
            end
            j1 = linemodel.DistCodec.encode(d1);
            j2 = linemodel.DistCodec.encode(d2);
            if ~strcmp(char(j1{'type'}), char(j2{'type'}))
                line_error('LINE:unsupported:Prior', 'linemodel_save', sprintf(['The distribution factory of a Prior returned a %s at one ' ...
                    'parameter value and a %s at another; a factory that switches family cannot be ' ...
                    'encoded. Split the model into one Prior alternative per family.'], ...
                    char(j1{'type'}), char(j2{'type'})));
            end
            if ~isKey(j1, 'params') || ~isKey(j2, 'params')
                line_error('LINE:unsupported:Prior', 'linemodel_save', sprintf(['A %s carries its parameters as a fitted or phase-type ' ...
                    'representation, not as named parameters, so a Prior factory returning one has no ' ...
                    'parameter slot to encode. Use a family with explicit parameters (Exp, Erlang, Det, ' ...
                    'Gamma, Uniform, Pareto, Weibull, Lognormal).'], char(j1{'type'})));
            end
            p1 = j1{'params'};
            p2 = j2{'params'};
            ks = sort(keys(p1));
            slots = {};
            for i = 1:numel(ks)
                key = ks(i);
                v1 = p1{key};
                v2 = p2{key};
                if isscalar(v1) && isscalar(v2) && isnumeric(v1) && isnumeric(v2) ...
                        && abs(v1 - t1) <= tol * max(1, abs(t1)) && abs(v2 - t2) <= tol * max(1, abs(t2))
                    slots{end+1} = char(key); %#ok<AGROW>
                    continue;
                end
                same = isequal(size(v1), size(v2)) && isnumeric(v1) && isnumeric(v2) ...
                    && all(abs(v1(:) - v2(:)) <= tol * max(1, abs(v1(:))));
                if ~same
                    line_error('LINE:unsupported:Prior', 'linemodel_save', sprintf(['The distribution factory of a Prior makes the "%s" ' ...
                        'parameter of %s a function of the parameter rather than the parameter itself. ' ...
                        'Only a slot filled verbatim can be encoded: reparameterize the Prior on that ' ...
                        'slot, e.g. Prior(rateLaw, @(lambda) Exp(lambda)) instead of ' ...
                        'Prior(meanLaw, @(m) Exp(1/m)).'], char(key), char(j1{'type'})));
                end
            end
            if isempty(slots)
                line_error('LINE:unsupported:Prior', 'linemodel_save', sprintf(['The distribution factory of a Prior ignores its parameter: ' ...
                    'every parameter of the returned %s is the same at two different parameter values. ' ...
                    'Use the discrete form if the alternative does not depend on the parameter.'], ...
                    char(j1{'type'})));
            end
            f = configureDictionary('string', 'cell');
            f{'template'} = j1;
            f{'slots'} = slots;
        end

        function tmpl = slotSubst(tmpl, slots, theta)
            % Place the Prior parameter into the slots of a factory template distribution.
            %
            % The twin of PriorCodec.factory: the template carries the
            % constant parameters as probed and each named slot is overwritten with theta,
            % so json2dist rebuilds the alternative the MATLAB factory handle would return.
            if ~isfield(tmpl, 'params')
                line_error('LINE:input:Format', 'linemodel_load', 'A continuous Prior factory template carries a "params" object');
            end
            for i = 1:numel(slots)
                slot = slots{i};
                if ~isfield(tmpl.params, slot)
                    line_error('LINE:input:Format', 'linemodel_load', sprintf(['A continuous Prior factory names "%s" as a parameter ' ...
                        'slot, but the template has no such parameter'], slot));
                end
                tmpl.params.(slot) = theta;
            end
        end
    end
end
