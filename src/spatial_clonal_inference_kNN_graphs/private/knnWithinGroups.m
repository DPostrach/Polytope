function [nnIdx,nnDist] = knnWithinGroups(XY,group,K)

    n = size(XY,1);
    nnIdx = nan(n,K);
    nnDist = nan(n,K);

    groups = unique(group(:))';

    for g = groups

        rows = find(group == g);
        ng = numel(rows);

        if ng <= K
            error('Group %d has only %d cells, fewer than K+1.',g,ng);
        end

        coords = XY(rows,:);
        Kask = min(K+3,ng);

        [idxLocal,distLocal] = knnsearch(coords,coords,'K',Kask);

        outIdx = nan(ng,K);
        outDist = nan(ng,K);

        selfFirst = idxLocal(:,1) == (1:ng)';

        outIdx(selfFirst,:) = idxLocal(selfFirst,2:(K+1));
        outDist(selfFirst,:) = distLocal(selfFirst,2:(K+1));

        bad = find(~selfFirst);

        for ii = 1:numel(bad)
            r = bad(ii);
            candidates = idxLocal(r,:);
            distances = distLocal(r,:);

            keep = candidates ~= r;
            candidates = candidates(keep);
            distances = distances(keep);

            if numel(candidates) < K
                error('Could not recover %d non-self neighbours for group %d.',K,g);
            end

            outIdx(r,:) = candidates(1:K);
            outDist(r,:) = distances(1:K);
        end

        nnIdx(rows,:) = rows(outIdx);
        nnDist(rows,:) = outDist;
    end

    nnIdx = round(nnIdx);
end
