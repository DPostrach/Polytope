function metrics = evaluateCloneCalling(trueClone, inferredClone)

valid = inferredClone ~= -1;

trueValid = trueClone(valid);
predValid = inferredClone(valid);

metrics.ARI = adjustedRandIndex(trueValid, predValid);

[precision, recall, F1] = pairwisePrecisionRecall(trueValid, predValid);

metrics.precision = precision;
metrics.recall    = recall;
metrics.F1        = F1;

metrics.meanPurity    = clusterPurity(trueValid, predValid);
metrics.meanFragments = cloneFragmentation(trueValid, predValid);

metrics.nClusters = numel(unique(predValid));
metrics.noiseFraction = mean(~valid);

end