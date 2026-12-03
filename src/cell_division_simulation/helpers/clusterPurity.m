function purity = clusterPurity(trueLab, predLab)

clusters = unique(predLab);
p = nan(numel(clusters),1);

for i = 1:numel(clusters)

    idx = predLab == clusters(i);
    clones = trueLab(idx);

    u = unique(clones);
    counts = zeros(numel(u),1);

    for j = 1:numel(u)
        counts(j) = sum(clones == u(j));
    end

    p(i) = max(counts) / sum(counts);
end

purity = mean(p,'omitnan');

end