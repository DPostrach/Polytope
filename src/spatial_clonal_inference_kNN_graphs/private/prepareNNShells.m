function info = prepareNNShells(ranges,K)

    ranges = double(ranges);

    if size(ranges,2) ~= 2
        error('NN shell ranges must be an N-by-2 matrix.');
    end

    if ranges(1,1) ~= 1 || any(ranges(:,1) < 1) || ...
            any(ranges(:,2) > K) || ...
            any(ranges(2:end,1) ~= ranges(1:end-1,2)+1)
        error('NN shell ranges must be contiguous, begin at 1, and end <= K.');
    end

    centers = mean(ranges,2)';
    upper = ranges(:,2)';

    rankToShell = zeros(1,K);
    for s = 1:size(ranges,1)
        rankToShell(ranges(s,1):ranges(s,2)) = s;
    end

    info = struct;
    info.Ranges = ranges;
    info.Centers = centers;
    info.UpperRanks = upper;
    info.RankToShell = rankToShell;
    info.NShells = size(ranges,1);
end
