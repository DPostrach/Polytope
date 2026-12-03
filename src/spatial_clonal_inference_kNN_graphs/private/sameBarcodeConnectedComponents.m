function [componentID,edgeI,edgeJ,edgeDistance,degreeSame] = ...
    sameBarcodeConnectedComponents(code,nnIdx,nnDist)

    n = numel(code);
    K = size(nnIdx,2);

    focal = repmat((1:n)',1,K);
    same = repmat(code,1,K) == code(nnIdx);

    iAll = focal(same);
    jAll = nnIdx(same);
    dAll = nnDist(same);

    lo = min(iAll,jAll);
    hi = max(iAll,jAll);

    pairKey = uint64(lo) + uint64(n).*uint64(hi-1);
    [~,ia] = unique(pairKey,'stable');

    edgeI = lo(ia);
    edgeJ = hi(ia);
    edgeDistance = dAll(ia);

    if isempty(edgeI)
        G = graph([],[],[],n);
    else
        G = graph(edgeI,edgeJ,edgeDistance,n);
    end

    componentID = conncomp(G)';
    degreeSame = degree(G);
end
