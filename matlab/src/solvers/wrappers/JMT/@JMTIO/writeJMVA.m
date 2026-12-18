function outputFileName = writeJMVA(sn, outputFileName, options)
% FNAME = WRITEJMVA(SN, FNAME, OPTIONS)

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

%if ~self.model.hasProductFormSolution
%    line_error(mfilename,'JMVA requires the model to have a product-form solution.');
%end

%if self.model.hasClassSwitching
%    line_error(mfilename,'JMVA does not support class switching.');
%end

mvaDoc = com.mathworks.xml.XMLUtils.createDocument('model');
mvaElem = mvaDoc.getDocumentElement;

xmlnsXsi = 'http://www.w3.org/2001/XMLSchema-instance';
mvaElem.setAttribute('xmlns:xsi', xmlnsXsi);
mvaElem.setAttribute('xsi:noNamespaceSchemaLocation', 'JMTmodel.xsd');

algTypeElement = mvaDoc.createElement('algType');
% The single-server restriction of the closed-form algorithms is asked of
% jmtMethodRefusal, the same predicate SolverJMT.supportsModelMethod asks, so
% the gate that decides whether to OFFER the pair and the run that executes it
% cannot answer differently. It carries the message this switch used to build.
% 'jmva' is passed as the ENGINE because this IS the JMVA writer whoever called
% it: SolverLQNS reaches it with its own method names, and the document it emits
% has no capacity element either. Keyed on the caller's method name instead, a
% qnsolver run was handed JSIM's buffer verdict.
structural = jmtMethodRefusal(sn, options.method, options, 'jmva');
if ~isempty(structural)
    line_error('LINE:unsupported:Structure', mfilename, structural);
end
switch options.method
    case {'jmva.recal'}
        algTypeElement.setAttribute('name','RECAL');
    case {'jmva.comom'}
        % Was missing, so this writer sent 'MVA' and the exact engine answered
        % under the CoMoM name -- the JAR, the C++ port and native python all
        % emit CoMoM here.
        algTypeElement.setAttribute('name','CoMoM');
    case {'jmva.chow'}
        algTypeElement.setAttribute('name','Chow');
    case {'jmva.bs','jmva.amva'}
        algTypeElement.setAttribute('name','Bard-Schweitzer');
    case {'jmva.aql'}
        algTypeElement.setAttribute('name','AQL');
    case {'jmva.lin'}
        algTypeElement.setAttribute('name','Linearizer');
    case {'jmva.dmlin'}
        algTypeElement.setAttribute('name','De Souza-Muntz Linearizer');
    %case {'jmva.ls'}
    %    algTypeElement.setAttribute('name','Logistic Sampling');
    otherwise
        algTypeElement.setAttribute('name','MVA');
end
algTypeElement.setAttribute('tolerance','1.0E-7');
algTypeElement.setAttribute('maxSamples',num2str(options.samples));

%%%%%%%%%%
M = sn.nstations;    %number of stations
NK = sn.njobs';  % initial population per class
C = sn.nchains;
SCV = sn.scv;

% determine service times
ST = 1./sn.rates;
ST(isnan(sn.rates))=0;
SCV(isnan(SCV))=1;

[Lchain,STchain,Vchain,alpha,Nchain,SCVchain] = sn_get_demands_chain(sn);

%%%%%%%%%%
parametersElem = mvaDoc.createElement('parameters');
classesElem = mvaDoc.createElement('classes');
classesElem.setAttribute('number',num2str(sn.nchains));
stationsElem = mvaDoc.createElement('stations');
stationsElem.setAttribute('number',num2str(sn.nstations - sum(sn.nodetype == NodeType.Source)));
refStationsElem = mvaDoc.createElement('ReferenceStation');
refStationsElem.setAttribute('number',num2str(sn.nchains));
algParamsElem = mvaDoc.createElement('algParams');

sourceid = sn.nodetype == NodeType.Source;
for c=1:sn.nchains
    if isfinite(sum(sn.njobs(sn.chains(c,:))))
        classElem = mvaDoc.createElement('closedclass');
        classElem.setAttribute('population',num2str(Nchain(c)));
        classElem.setAttribute('name',sprintf('Chain%02d',c));
    else
        classElem = mvaDoc.createElement('openclass');
        classElem.setAttribute('rate',jmvaNum(sum(sn.rates(sourceid,sn.chains(c,:)))));
        classElem.setAttribute('name',sprintf('Chain%02d',c));
    end
    classesElem.appendChild(classElem);
end

isLoadDep = false(1,sn.nstations);
% Effective server count per station. A load-dependent scaling reaches JMVA as
% the c of an <ldstation>, the same encoding saveNumberOfServers uses for JSIM:
% SolverJMT.supportsModelMethod admits only alpha(n) = min(n,c), so max(alpha)
% is that c. Reading sn.nservers alone wrote a <listation> at nominal service
% time and dropped the scaling.
cEff = sn.nservers(:)';
if ~isempty(sn.lldscaling)
    for i=1:min(sn.nstations, size(sn.lldscaling,1))
        cEff(i) = max(cEff(i), max(sn.lldscaling(i,:)));
    end
end
for i=1:sn.nstations
    switch sn.nodetype(sn.stationToNode(i))
        case NodeType.Delay
            statElem = mvaDoc.createElement('delaystation');
            statElem.setAttribute('name',sn.nodenames{sn.stationToNode(i)});
        case NodeType.Queue
            if cEff(i) == 1
                isLoadDep(i) = false;
                statElem = mvaDoc.createElement('listation');
                statElem.setAttribute('name',sn.nodenames{sn.stationToNode(i)});
                statElem.setAttribute('servers',num2str(1));
            else
                isLoadDep(i) = true;
                statElem = mvaDoc.createElement('ldstation');
                statElem.setAttribute('name',sn.nodenames{sn.stationToNode(i)});
                statElem.setAttribute('servers',num2str(1));
            end
        otherwise
            continue
    end
    srvTimesElem = mvaDoc.createElement('servicetimes');
    for c=1:sn.nchains
        if isLoadDep(i)
            statSrvTimeElem = mvaDoc.createElement('servicetimes');
            statSrvTimeElem.setAttribute('customerclass',sprintf('Chain%02d',c));
            ldSrvString = jmvaNum(STchain(i,c));
            % For open models (Inf population), use nservers as cutoff
            % since service time is constant at S/c for n >= c
            if any(isinf(NK))
                ldLimit = cEff(i);
            else
                ldLimit = sum(NK);
            end

            for n=2:ldLimit
                ldSrvString = sprintf('%s;%s',ldSrvString,jmvaNum(STchain(i,c)/min( n, cEff(i) )));
            end
            statSrvTimeElem.appendChild(mvaDoc.createTextNode(ldSrvString));
            srvTimesElem.appendChild(statSrvTimeElem);
        else
            statSrvTimeElem = mvaDoc.createElement('servicetime');
            statSrvTimeElem.setAttribute('customerclass',sprintf('Chain%02d',c));
            statSrvTimeElem.appendChild(mvaDoc.createTextNode(jmvaNum(STchain(i,c))));
            srvTimesElem.appendChild(statSrvTimeElem);
        end
    end
    statElem.appendChild(srvTimesElem);
    visitsElem = mvaDoc.createElement('visits');
    for c=1:sn.nchains
        statVisitElem = mvaDoc.createElement('visit');
        statVisitElem.setAttribute('customerclass',sprintf('Chain%02d',c));
        if STchain(i,c) > 0
            val = Lchain(i,c) ./ STchain(i,c);
        else
            val = 0;
        end
        statVisitElem.appendChild(mvaDoc.createTextNode(jmvaNum(val)));
        visitsElem.appendChild(statVisitElem);
    end
    statElem.appendChild(visitsElem);

    stationsElem.appendChild(statElem);
end

% JMVA carries one reference station per chain, so the chain anchor is what
% the document can express
refstatchain = sn_get_refstat_chain(sn);

for c=1:sn.nchains
    classRefElem = mvaDoc.createElement('Class');
    classRefElem.setAttribute('name',sprintf('Chain%02d',c));
    % For open chains, the refstat is Source which is excluded from JMVA output.
    % Use the first non-Source station as the reference station instead.
    refIdx = refstatchain(c);
    refNodeType = sn.nodetype(sn.stationToNode(refIdx));
    if refNodeType == NodeType.Source
        for ii=1:sn.nstations
            nt = sn.nodetype(sn.stationToNode(ii));
            if nt ~= NodeType.Source && nt ~= NodeType.Sink
                refIdx = ii;
                break;
            end
        end
    end
    classRefElem.setAttribute('refStation',sn.nodenames{sn.stationToNode(refIdx)});
    refStationsElem.appendChild(classRefElem);
end

compareAlgsElem = mvaDoc.createElement('compareAlgs');
compareAlgsElem.setAttribute('value','false');
algParamsElem.appendChild(algTypeElement);
algParamsElem.appendChild(compareAlgsElem);

parametersElem.appendChild(classesElem);
parametersElem.appendChild(stationsElem);
parametersElem.appendChild(refStationsElem);
mvaElem.appendChild(parametersElem);
mvaElem.appendChild(algParamsElem);

xmlwrite(outputFileName, mvaDoc);
end

function str = jmvaNum(x)
% STR = JMVANUM(X) round-trip decimal text of a rate, demand or visit ratio.
% Bare num2str keeps about five significant digits (0.66667 for 2/3), which
% gave every jmva* result a systematic error of order 1e-6 against the same
% model written at full precision; the JAR, Python and C++ writers already emit
% round-trip text. '%.17g' reads back as the same double.
str = sprintf('%.17g', x);
end
