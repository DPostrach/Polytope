function [precision, recall, F1] = pairwisePrecisionRecall(trueLab, predLab)
% Count unordered cell pairs through a sparse contingency table rather than
% allocating n-by-n matrices. Equivalent to the original pairwise method.
trueLab = trueLab(:);
predLab = predLab(:);
n = numel(trueLab);
assert(n == numel(predLab), 'Label vectors must have equal length.');
if n < 2
    precision = NaN; recall = NaN; F1 = NaN;
    return
end
[~,~,t] = unique(trueLab);
[~,~,p] = unique(predLab);
C = accumarray([t,p],1,[],@sum,0,true);
TP = sum(nchoosek2(nonzeros(C)));
FP = sum(nchoosek2(full(sum(C,1)))) - TP;
FN = sum(nchoosek2(full(sum(C,2)))) - TP;
precision = TP / max(TP + FP, eps);
recall = TP / max(TP + FN, eps);
F1 = 2 * precision * recall / max(precision + recall, eps);
end
