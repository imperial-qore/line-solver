classdef ScalarCodec
    % SCALARCODEC  Codec of every distribution whose wire form is a flat list of
    % scalar parameters, {"type": T, "params": {name: value, ...}}.
    %
    % One row of TABLE per family: MATLAB class (also the wire type), the JSON
    % parameter names, the getParam index each is read from, and the
    % constructor that rebuilds the distribution from the decoded params. A new
    % family of this shape is one new row, nothing else.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function t = table()
            t = { ...
                'Det',             {'value'},                       1,       @(p) Det(p.value); ...
                'Erlang',          {'lambda','k'},                  [1 2],   @(p) Erlang(p.lambda, p.k); ...
                'Gamma',           {'alpha','beta'},                [1 2],   @(p) Gamma(p.alpha, p.beta); ...
                'Lognormal',       {'mu','sigma'},                  [1 2],   @(p) Lognormal(p.mu, p.sigma); ...
                'Uniform',         {'a','b'},                       [1 2],   @(p) Uniform(p.a, p.b); ...
                'Zipf',            {'s','n'},                       [3 4],   @(p) Zipf(p.s, p.n); ...
                'Pareto',          {'alpha','scale'},               [1 2],   @(p) Pareto(p.alpha, p.scale); ...
                ... % JSON: alpha = scale (getParam(1)), beta = shape (getParam(2)); Weibull(shape, scale)
                'Weibull',         {'alpha','beta'},                [1 2],   @(p) Weibull(p.beta, p.alpha); ...
                ... % JSON: alpha = scale (getParam(1)), beta = shape (getParam(2)); LogLogistic(shape, scale)
                'LogLogistic',     {'alpha','beta'},                [1 2],   @(p) LogLogistic(p.beta, p.alpha); ...
                'Normal',          {'mu','sigma'},                  [1 2],   @(p) Normal(p.mu, p.sigma); ...
                'Geometric',       {'p'},                           1,       @(p) Geometric(p.p); ...
                'Binomial',        {'n','p'},                       [1 2],   @(p) Binomial(p.n, p.p); ...
                'Poisson',         {'lambda'},                      1,       @(p) Poisson(p.lambda); ...
                'Bernoulli',       {'p'},                           1,       @(p) Bernoulli(p.p); ...
                'DiscreteUniform', {'min','max'},                   [1 2],   @(p) DiscreteUniform(p.min, p.max); ...
                'MMPP2',           {'lambda0','lambda1','sigma0','sigma1'}, 1:4, @(p) MMPP2(p.lambda0, p.lambda1, p.sigma0, p.sigma1); ...
                'MMDP2',           {'r0','r1','sigma0','sigma1'},   1:4,     @(p) MMDP2(p.r0, p.r1, p.sigma0, p.sigma1); ...
                };
        end

        function c = classes()
            t = linemodel.dist.ScalarCodec.table();
            c = t(:,1)';
        end

        function c = types()
            c = linemodel.dist.ScalarCodec.classes();
        end

        function d = encode(dist, cn)
            row = linemodel.dist.ScalarCodec.row(cn);
            d = configureDictionary('string','cell');
            d{'type'} = cn;
            params = configureDictionary('string','cell');
            names = row{2};
            idx = row{3};
            for k = 1:numel(names)
                params{names{k}} = dist.getParam(idx(k)).paramValue;
            end
            d{'params'} = params;
        end

        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            row = linemodel.dist.ScalarCodec.row(d.type);
            dist = row{4}(d.params);
        end
    end

    methods (Static, Access = private)
        function r = row(name)
            t = linemodel.dist.ScalarCodec.table();
            r = t(strcmp(t(:,1), name), :);
        end
    end
end
