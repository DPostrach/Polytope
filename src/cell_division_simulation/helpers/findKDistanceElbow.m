function [epsElbow, elbowIdx] = findKDistanceElbow(kDistSorted)
% FINDKDISTANCEELBOW
% Finds elbow point in sorted k-distance curve using maximum distance
% from the straight line connecting first and last point.

y = kDistSorted(:);
n = numel(y);

if n < 3
    epsElbow = NaN;
    elbowIdx = NaN;
    return
end

x = (1:n)';

% Normalize x and y to [0,1]
xN = (x - min(x)) / max(max(x) - min(x), eps);
yN = (y - min(y)) / max(max(y) - min(y), eps);

% Line between first and last point
p1 = [xN(1), yN(1)];
p2 = [xN(end), yN(end)];

lineVec = p2 - p1;
lineVec = lineVec / norm(lineVec);

points = [xN, yN];

% Perpendicular distance of each point to line
distToLine = zeros(n,1);

for i = 1:n
    p = points(i,:);
    proj = p1 + dot(p - p1, lineVec) * lineVec;
    distToLine(i) = norm(p - proj);
end

[~, elbowIdx] = max(distToLine);
epsElbow = y(elbowIdx);

end