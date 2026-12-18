function [classResT, jobRespT, jobResTArvTS, classResTJobID] = parseTranRespT(fileArv, fileDep)
% [CLASSREST, JOBRESPT, JOBRESTARVTS, CLASSRESTJOBID] = PARSETRANRESPT(FILEARV, FILEDEP)
%
% Response-time samples of one logged node, recovered by pairing each job's
% arrival and departure records BY JOB ID and in time order.
%
% A job's passages through the node are its arrivals, each matched with the
% departure that follows it. What a JMT log looks like (measured on JMT 1.2.x,
% M/M/1/3 with drop and an M/M/1/3 with Bernoulli feedback):
%   - a DROPPED job is logged at the arrival logger and never at the departure
%     logger; it left the network, so its arrival is the last record of its id
%     and is discarded as unmatched (so is the arrival of a job still inside
%     the node when the run ends);
%   - a job may depart before its first logged arrival (a job preloaded at the
%     node, or one of the first jobs of an open run); that departure has no
%     passage to close and is discarded;
%   - a fed-back job departs and re-arrives AT THE SAME TIMESTAMP, so the order
%     of records sharing a timestamp is not given by time: within such a group a
%     departure is taken first when the job is inside the node, an arrival first
%     when it is not.
%
% Outputs: classResT{c} the samples of the passages that ARRIVED in class c;
% jobRespT{1+id} and jobResTArvTS{1+id} the samples and arrival timestamps of
% job id; classResTJobID{c} the job id of each entry of classResT{c}.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

load(fileArv,'jobArvTS','jobArvClassID','jobArvID');
load(fileDep,'jobDepTS','jobDepClassID','jobDepID');

% columns: timestamp, job id, +1 arrival / -1 departure, class id
jobLogData = [jobArvTS(:), jobArvID(:), ones(numel(jobArvTS),1), jobArvClassID(:); ...
    jobDepTS(:), jobDepID(:), -ones(numel(jobDepTS),1), jobDepClassID(:)];
jobLogData = sortrows(jobLogData,[2,1]); % by job id, then by timestamp

if isempty(jobLogData)
    jobIDs = zeros(0,1);
else
    jobIDs = unique(jobLogData(:,2));
end
nIdx = 0;
if ~isempty(jobIDs)
    nIdx = 1 + max(jobIDs);
end
jobRespT = cell(nIdx,1);
jobResTArvTS = cell(nIdx,1);
jobArvClass = cell(nIdx,1);

[~, firstRow] = unique(jobLogData(:,2),'first');
[~, lastRow] = unique(jobLogData(:,2),'last');
for k = 1:numel(jobIDs)
    id = jobIDs(k);
    E = jobLogData(firstRow(k):lastRow(k),:);
    nE = size(E,1);
    respT = zeros(0,1);
    arvTS = zeros(0,1);
    arvClass = zeros(0,1);
    inside = false;
    pendTS = NaN;
    pendClass = NaN;
    i = 1;
    while i <= nE
        j = i;
        while j < nE && E(j+1,1) == E(i,1)
            j = j + 1;
        end
        arvRows = find(E(i:j,3) > 0) + i - 1;
        depRows = find(E(i:j,3) < 0) + i - 1;
        ia = 1;
        id_ = 1;
        while ia <= numel(arvRows) || id_ <= numel(depRows)
            if inside && id_ <= numel(depRows)
                % the departure closing the pending passage
                respT(end+1,1) = E(depRows(id_),1) - pendTS; %#ok<AGROW>
                arvTS(end+1,1) = pendTS; %#ok<AGROW>
                arvClass(end+1,1) = pendClass; %#ok<AGROW>
                inside = false;
                id_ = id_ + 1;
            elseif ia <= numel(arvRows)
                % an arrival; if one was pending, that job never departed the
                % node (dropped), and its arrival is superseded
                pendTS = E(arvRows(ia),1);
                pendClass = E(arvRows(ia),4);
                inside = true;
                ia = ia + 1;
            else
                % a departure with no arrival before it: the job was already
                % at the node when logging started
                id_ = id_ + 1;
            end
        end
        i = j + 1;
    end
    jobRespT{1+id} = respT;
    jobResTArvTS{1+id} = arvTS;
    jobArvClass{1+id} = arvClass;
end

%% compute per-class residence times at the station
% a passage belongs to the class it ARRIVED in
nClasses = 0;
if ~isempty(jobLogData)
    nClasses = max(jobLogData(:,4));
end
classResT = cell(1,nClasses);
classResTJobID = cell(1,nClasses);
for c = 1:nClasses
    classResT{c} = zeros(0,1);
    classResTJobID{c} = zeros(0,1);
end
for k = 1:numel(jobIDs)
    id = jobIDs(k);
    cls = jobArvClass{1+id};
    for c = unique(cls(:))'
        sel = (cls == c);
        classResT{c} = [classResT{c}; jobRespT{1+id}(sel)];
        classResTJobID{c} = [classResTJobID{c}; repmat(id, nnz(sel), 1)];
    end
end
end
