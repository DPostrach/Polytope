%% Small deterministic smoke tests (run from MATLAB)
moduleDir = fileparts(mfilename('fullpath'));
addpath(moduleDir,fullfile(moduleDir,'helpers'));
[e,i] = findKDistanceElbow([0;1;2;10]);
assert(i == 3 && e == 2);
a = [1;1;2;2]; b = [3;3;4;4];
assert(abs(adjustedRandIndex(a,b)-1)<1e-12);
[p,r,f] = pairwisePrecisionRecall(a,b);
assert(all(abs([p r f]-1)<1e-12));
assert(clusterPurity(a,b)==1 && cloneFragmentation(a,b)==1);
small = table(["1";"1";"2";"2"],[0;1;10;11],zeros(4,1), ...
    'VariableNames',{'barcode','x','y'});
[legacy,S] = inferClonesElbowDBSCAN(small,4,true);
corrected = inferClonesElbowDBSCAN(small,4,false);
assert(all(legacy==0) && all(corrected==-1) && isempty(S));
% Nontrivial barcode group with positive k-distances.
xy = [0 0; 1 0; 0 1; 1 1; 2 2; 10 10];
C = table(repmat("12",6,1),xy(:,1),xy(:,2), ...
    'VariableNames',{'barcode','x','y'});
[L,S] = inferClonesElbowDBSCAN(C,4,true);
assert(height(S)==1 && S.epsElbow>0 && all(L~=0));
% A tiny two-stage simulation to check interfaces and stable inheritance.
A = simulatePolytopeExcisionSpatialTreeswTimer('nFounders',12, ...
    'T_hours',3,'rngSeed',42);
B = simulatePostInductionStableGrowth2D(A,'T_hours',4,'rngSeed',123);
assert(height(B.cells_post)>=height(A.cells));
assert(all(B.cells_post.barcode==A.cells.barcode(double(B.cells_post.startClone))));
% Check pairwise counts against the original explicit-pair algorithm.
rng(7);
for trial = 1:50
    t = randi(5,25,1); q = randi(7,25,1);
    mask = triu(true(25),1);
    sameT = t == t'; sameP = q == q';
    tp = sum(sameT(mask) & sameP(mask));
    fp = sum(~sameT(mask) & sameP(mask));
    fn = sum(sameT(mask) & ~sameP(mask));
    expectedP = tp/max(tp+fp,eps); expectedR = tp/max(tp+fn,eps);
    expectedF = 2*expectedP*expectedR/max(expectedP+expectedR,eps);
    [pp,rr,ff] = pairwisePrecisionRecall(t,q);
    assert(max(abs([pp rr ff]-[expectedP expectedR expectedF]))<1e-12);
end
% The same coordinates with different barcodes must not merge.
C2 = [C; C]; C2.barcode(7:end) = "34";
[L2,S2] = inferClonesElbowDBSCAN(C2,4,false);
assert(height(S2)==2);
assert(any(L2(1:6)>0) && any(L2(7:12)>0));
assert(isempty(intersect(L2(1:6),L2(7:12))) || ...
    isequal(intersect(L2(1:6),L2(7:12)),-1));
% A degenerate all-coincident group has zero epsilon; no DBSCAN error.
Z = C; Z.x(:)=0; Z.y(:)=0;
[Lz,Sz] = inferClonesElbowDBSCAN(Z,4,true);
assert(all(Lz==-1) && Sz.epsElbow==0);
% Deterministic no-recombination/no-division condition.
N = simulatePolytopeExcisionSpatialTreeswTimer('nFounders',4, ...
    'T_hours',3,'divRatePerHour',0,'exciseRatePerHour',0);
assert(height(N.cells)==4 && all(N.cells.barcode=="123456789"));
% Force divisions with fixed, short cell cycles and validate clone inheritance.
G = simulatePostInductionStableGrowth2D(N,'T_hours',4, ...
    'meanCycleHours',2,'cycleCV',0,'divisionProbability',1,'rngSeed',9);
assert(height(G.cells_post)>height(N.cells));
assert(all(G.cells_post.barcode==N.cells.barcode(double(G.cells_post.startClone))));
% Actual small pipeline, including filtering, spatial inference and metrics.
A = simulatePolytopeExcisionSpatialTreeswTimer('nFounders',30, ...
    'T_hours',24,'rngSeed',42);
B = simulatePostInductionStableGrowth2D(A,'T_hours',72,'rngSeed',1001);
C = B.cells_post;
C = C(C.barcode~="0" & C.barcode~="123456789",:);
assert(height(C)>0);
[L,S] = inferClonesElbowDBSCAN(C,4,false);
M = evaluateCloneCalling(double(C.startClone),L);
assert(numel(L)==height(C) && ~any(L==0));
assert(height(S)>0 && M.noiseFraction>=0 && M.noiseFraction<=1);
fprintf('Polytope smoke tests passed.\n');
