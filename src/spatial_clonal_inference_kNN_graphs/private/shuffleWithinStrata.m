function shuffled = shuffleWithinStrata(code,stratum)

    shuffled = code;
    groups = unique(stratum(:))';

    for s = groups
        idx = find(stratum == s);
        shuffled(idx) = code(idx(randperm(numel(idx))));
    end
end
