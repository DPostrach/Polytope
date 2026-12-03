function ari = adjustedRandIndex(labelsTrue, labelsPred)

labelsTrue = labelsTrue(:);
labelsPred = labelsPred(:);

if isempty(labelsTrue) || isempty(labelsPred)
    ari = NaN;
    return
end

[~,~,trueID] = unique(labelsTrue);
[~,~,predID] = unique(labelsPred);

n = numel(labelsTrue);

cont = accumarray([trueID, predID], 1);

sumCombCont = sum(nchoosek2(cont(:)));
sumCombTrue = sum(nchoosek2(sum(cont,2)));
sumCombPred = sum(nchoosek2(sum(cont,1)));

totalComb = nchoosek2(n);

expectedIndex = sumCombTrue * sumCombPred / max(totalComb,eps);
maxIndex = 0.5 * (sumCombTrue + sumCombPred);

ari = (sumCombCont - expectedIndex) / max(maxIndex - expectedIndex,eps);

if isnan(ari)
    ari = 0;
end

end