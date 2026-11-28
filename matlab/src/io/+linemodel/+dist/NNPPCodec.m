classdef NNPPCodec
    % NNPPCODEC  Codec of the nonstationary non-Poisson process (thinning / SCIATA).
    %
    % Wire form, with every field inside "params" as in NHPPCodec:
    %   {"type":"NNPP","params":{
    %    "rate":{"kind":"eptmp","alpha":[..],"gamma":[..],"omega":[..],"phi":[..]}
    %         | {"kind":"pwlinear","times":[..],"rates":[..]},
    %    "horizon":S, "dispersion":C, "cyclic":bool, "Q":int}}
    % The horizon is redundant for pwlinear (it is the last knot) and is
    % written anyway; on read it is checked against the knots. The majorizer is
    % not written: it is a deterministic function of the fields above.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'NNPP'}; end
        function c = types(), c = {'NNPP'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'NNPP';
            p = configureDictionary('string','cell');
            rate = configureDictionary('string','cell');
            rate{'kind'} = dist.getKind();
            % num2cell keeps a length-1 vector a JSON array and an empty one
            % an empty array, rather than a scalar or null.
            if strcmp(dist.getKind(), 'eptmp')
                rate{'alpha'} = num2cell(double(dist.alpha(:)'));
                rate{'gamma'} = num2cell(double(dist.gamma(:)'));
                rate{'omega'} = num2cell(double(dist.omega(:)'));
                rate{'phi'} = num2cell(double(dist.phi(:)'));
            else
                rate{'times'} = num2cell(double(dist.times(:)'));
                rate{'rates'} = num2cell(double(dist.rates(:)'));
            end
            p{'rate'} = rate;
            p{'horizon'} = dist.getHorizon();
            p{'dispersion'} = dist.getDispersion();
            p{'cyclic'} = logical(dist.isCyclic());
            p{'Q'} = dist.getQ();
            d{'params'} = p;
        end
        function dist = decode(d)
            % Reads the fields from "params"; when "params" is absent the
            % same fields are taken from the top level (tolerance only).
            dist = [];
            src = d;
            if linemodel.DistCodec.hasParams(d)
                src = d.params;
            end
            if ~isfield(src, 'rate') || isempty(src.rate)
                return;
            end
            rate = src.rate;
            dispersion = 1;
            if isfield(src, 'dispersion') && ~isempty(src.dispersion)
                dispersion = double(src.dispersion);
            end
            cyclic = linemodel.DistCodec.cyclic(src);
            Q = 200;
            if isfield(src, 'Q') && ~isempty(src.Q)
                Q = double(src.Q);
            end
            switch lower(char(rate.kind))
                case 'eptmp'
                    dist = NNPP.eptmp(NNPPCodec_vec(rate, 'alpha'), NNPPCodec_vec(rate, 'gamma'), ...
                        NNPPCodec_vec(rate, 'omega'), NNPPCodec_vec(rate, 'phi'), double(src.horizon), ...
                        dispersion, cyclic, Q);
                case {'pwlinear', 'piecewiselinear'}
                    dist = NNPP.piecewiseLinear(NNPPCodec_vec(rate, 'times'), NNPPCodec_vec(rate, 'rates'), ...
                        dispersion, cyclic, Q);
                    if isfield(src, 'horizon') && ~isempty(src.horizon)
                        S = dist.getHorizon();
                        if abs(double(src.horizon) - S) > 1e-12 * max(1, abs(S))
                            line_error('LINE:input:NNPP', 'linemodel_load', sprintf(['NNPP: horizon ' ...
                                '%.17g is inconsistent with the last pwlinear knot %.17g.'], ...
                                double(src.horizon), S));
                        end
                    end
                otherwise
                    line_error('LINE:input:NNPP', 'linemodel_load', sprintf( ...
                        'NNPP: unknown rate kind "%s".', char(rate.kind)));
            end
        end
    end
end

function v = NNPPCodec_vec(s, f)
% A JSON array decoded by jsondecode: numeric vector, cell of numbers, or
% absent/empty (an EPTMP with no sine terms).
if ~isfield(s, f) || isempty(s.(f))
    v = zeros(1, 0);
    return;
end
x = s.(f);
if iscell(x)
    x = cell2mat(x);
end
v = double(x(:)');
end
