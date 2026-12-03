function frag = cloneFragmentation(trueLab, predLab)

clones = unique(trueLab);
f = nan(numel(clones),1);

for i = 1:numel(clones)

    idx = trueLab == clones(i);
    f(i) = numel(unique(predLab(idx)));

end

frag = mean(f,'omitnan');

end