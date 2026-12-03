function inferredClone = dbscanPerBarcode(cellsTbl, epsilon, minPts)

bc = string(cellsTbl.barcode);
x  = cellsTbl.x;
y  = cellsTbl.y;

uniqBC = unique(bc);

inferredClone = zeros(height(cellsTbl),1);
nextClusterID = 1;

for i = 1:numel(uniqBC)

    idx = find(bc == uniqBC(i));
    XY = [x(idx), y(idx)];

    if numel(idx) < minPts
        inferredClone(idx) = -1;
        continue
    end

    localID = dbscan(XY, epsilon, minPts);

    localClusters = unique(localID);
    localClusters(localClusters == -1) = [];

    for c = reshape(localClusters,1,[])
        thisIdx = idx(localID == c);
        inferredClone(thisIdx) = nextClusterID;
        nextClusterID = nextClusterID + 1;
    end

    inferredClone(idx(localID == -1)) = -1;
end

end