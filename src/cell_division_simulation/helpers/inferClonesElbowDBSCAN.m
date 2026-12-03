function [inferredClone, knnSummary] = inferClonesElbowDBSCAN(cellsTbl, kNN, legacySmallGroups)
% INFERCLONESELBOWDBSCAN Infer clusters independently for each barcode.
%   Uses distance to the kth OTHER neighbour (query K = kNN+1), the
%   original normalized maximum-distance elbow, and DBSCAN MinPts = kNN.
%   Positive IDs are globally unique across barcodes; -1 denotes noise.
%   legacySmallGroups=true reproduces the original initialization (0 for
%   barcodes with fewer than kNN+1 cells). false marks them as noise instead.
%   Nonpositive or nonfinite epsilon is not accepted by DBSCAN; such
%   groups are marked as noise in both modes.
if nargin < 3, legacySmallGroups = true; end
bc = string(cellsTbl.barcode);
XYall = [cellsTbl.x, cellsTbl.y];
barcodeList = unique(bc);
knnSummary = table(strings(0,1), zeros(0,1), zeros(0,1), ...
    zeros(0,1), zeros(0,1), 'VariableNames', ...
    {'barcode','nCells','kNN','epsElbow','elbowIndex'});
if legacySmallGroups
    inferredClone = zeros(height(cellsTbl),1);
else
    inferredClone = -ones(height(cellsTbl),1);
end
nextClusterID = 1;
for i = 1:numel(barcodeList)
    idx = find(bc == barcodeList(i));
    if numel(idx) < kNN+1, continue; end
    XY = XYall(idx,:);
    [~,D] = knnsearch(XY,XY,'K',kNN+1);
    kDistSorted = sort(D(:,kNN+1),'ascend');
    [epsilon,elbowIdx] = findKDistanceElbow(kDistSorted);
    newRow = table(barcodeList(i),numel(idx),kNN,epsilon,elbowIdx, ...
        'VariableNames',knnSummary.Properties.VariableNames);
    knnSummary = [knnSummary;newRow]; %#ok<AGROW>
end
for i = 1:height(knnSummary)
    idx = find(bc == knnSummary.barcode(i));
    epsilon = knnSummary.epsElbow(i);
    minPts = knnSummary.kNN(i);
    if numel(idx) < minPts || ~isfinite(epsilon) || epsilon <= 0
        inferredClone(idx) = -1;
        continue
    end
    localCluster = dbscan(XYall(idx,:),epsilon,minPts);
    localIDs = unique(localCluster);
    localIDs(localIDs == -1) = [];
    for c = reshape(localIDs,1,[])
        inferredClone(idx(localCluster == c)) = nextClusterID;
        nextClusterID = nextClusterID + 1;
    end
    inferredClone(idx(localCluster == -1)) = -1;
end
end
