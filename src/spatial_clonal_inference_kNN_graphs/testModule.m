function testModule
% Native MATLAB validation. No external data or Python required.
here=fileparts(mfilename('fullpath')); data=fullfile(here,'..','..','example_data','spatial_clonal_inference_kNN_graphs'); fixture=fullfile(data,'validation_fixture');
out=tempname; mkdir(out); cleanup=onCleanup(@()rmdir(out,'s')); %#ok<NASGU>
R=runSpatialClonalInference(fullfile(fixture,'example_cells.csv'),out,'AnalysisMode','exploratory');
S=readtable(fullfile(fixture,'expected_shells.csv')); G=readtable(fullfile(fixture,'expected_graph.csv')); E=readtable(fullfile(fixture,'expected_ranks.csv'));
assert(height(R.Cells)==512 && numel(R.UniqueBarcodes)==16);
assert(isequal(R.Shells.FirstRank,S.FirstRank)&&isequal(R.Shells.LastRank,S.LastRank));
assert(max(abs(R.Shells.Observed-S.Observed))<1e-12);
assert(max(abs(R.Ranks.ObservedExact-E.ObservedExact))<1e-12);
k=R.GraphK; assert(isequal(R.Graph.LargestComponent,G.LargestComponent(1:k)));
assert(isequal(R.Graph.NComponents2,G.NComponents2(1:k)));
assert(max(abs(R.Graph.FractionCellsInComponents2-G.FractionCellsInComponents2(1:k)))<1e-12);
assert(~R.DiagnosticOnly&&R.SupportedK>=5&&R.Shells.Enriched(1));
assert(all(abs(R.Shells.EmpiricalP*251-round(R.Shells.EmpiricalP*251))<1e-10));
assert(all(R.Shells.FDRQ>=R.Shells.EmpiricalP-1e-12));
assert(all(R.Candidates.P_SameBarcode_Scan>=R.Candidates.P_SameBarcode_SameK-1e-12));
assert(all(R.Candidates.P_Global_Scan>=R.Candidates.P_SameBarcode_Scan-1e-12));
T=readtable(fullfile(fixture,'example_cells.csv'),'TextType','string');
assert(height(R.Candidates)>0);
for i=1:height(R.Candidates)
    rows=R.Membership.SourceRow(R.Membership.CandidateID==i);
    assert(numel(rows)==R.Candidates.NCells(i));
    assert(numel(unique(T.TrueClone(rows)))==1); % no mixed ground-truth clone
    assert(numel(unique(T.Region(rows)))==1);
    b=find(R.UniqueBarcodes==R.Candidates.Barcode(i)); n=R.Candidates.NCells(i); k=R.Candidates.DiscoveryK(i);
    p=(1+sum(double(R.GraphNull.MaxByBarcode(:,k,b))>=n))/101;
    assert(abs(p-R.Candidates.P_SameBarcode_SameK(i))<1e-12);
end
assert(isfile(fullfile(out,'candidate_membership.csv'))&&isfile(fullfile(out,'spatial_results.mat')));
assert(isfile(fullfile(out,'candidate_edges.csv'))&&isfile(fullfile(out,'graph_edges_at_cutoff.csv')));
checkEdges(R);
% Explicit asymmetric edge test: node 3 chooses node 2, not vice versa.
U=struct; U.GraphK=1; U.NeighborIndex=[2;1;2];
U.Cells=table((1:3)',string((1:3)'),[0;1;4],[0;0;0],repmat("12",3,1),repmat("R1",3,1),'VariableNames',{'SourceRow','CellID','X','Y','Barcode','Region'});
[UG,UE]=getSpatialGraph(U,1); assert(isequal([UE.SourceNode UE.TargetNode],[1 2;2 3])&&all(conncomp(UG)==1));
% Realistic synthetic tissue: independent deterministic references.
Rreal=runSpatialClonalInference(fullfile(data,'example_cells.csv'),out,'AnalysisMode','exploratory');
Sreal=readtable(fullfile(data,'expected_shells.csv')); Greal=readtable(fullfile(data,'expected_graph.csv')); Ereal=readtable(fullfile(data,'expected_ranks.csv'));
assert(height(Rreal.Cells)==5519&&numel(Rreal.UniqueBarcodes)==120);
assert(max(abs(Rreal.Shells.Observed-Sreal.Observed))<1e-12);
assert(max(abs(Rreal.Ranks.ObservedExact-Ereal.ObservedExact))<1e-12);
k=Rreal.GraphK; assert(isequal(Rreal.Graph.LargestComponent,Greal.LargestComponent(1:k)));
assert(isequal(Rreal.Graph.NComponents2,Greal.NComponents2(1:k)));
assert(max(abs(Rreal.Graph.FractionCellsInComponents2-Greal.FractionCellsInComponents2(1:k)))<1e-12);
assert(~Rreal.DiagnosticOnly&&Rreal.SupportedK>=5);
Eexpected=readtable(fullfile(data,'expected_edges.csv')); [~,Egot]=getSpatialGraph(Rreal,k);
Eexpected=Eexpected(Eexpected.FirstRank<=k,:);
assert(isequal(Egot{:,{'SourceNode','TargetNode','FirstRank'}},Eexpected{:,{'SourceNode','TargetNode','FirstRank'}}));
checkEdges(Rreal);
fprintf('PASS: realistic tissue, independent graph-edge reference and discovery-scale networks.\n');
% Exercise all visualization entry points without opening visible figures.
oldVisible=get(groot,'DefaultFigureVisible'); set(groot,'DefaultFigureVisible','off'); restoreVisible=onCleanup(@()set(groot,'DefaultFigureVisible',oldVisible)); %#ok<NASGU>
f=plotSpatialClones(R,'SupportedOnly',false); close(f);
f=plotCandidateGraph(R,R.Candidates.CandidateID(1)); close(f);
f=plotGraphGrowth(R,[1 R.GraphK],'CandidateID',R.Candidates.CandidateID(1)); close(f);
fprintf('PASS: graph plotting entry points.\n');
fprintf('PASS: synthetic data, rank/shell reference values, observed graphs, candidate purity and empirical p-values.\n');
% Direct helper checks: frequency preservation, known BH and empirical p.
rng(2); code=[1;1;2;2;3;3;1;2]; strata=[1;1;1;1;2;2;2;2];
for j=1:30
    c=shuffleWithinStrata(code,strata);
    for g=1:2, assert(isequal(sort(c(strata==g)),sort(code(strata==g)))); end
end
assert(max(abs(bhFdr([.01 .04 .03 .002])-[.02 .04 .04 .008]))<1e-12);
assert(isequal(empiricalUpperPByColumn([0;1;2],2),.5));
% No same-barcode edges and no enriched range: typed empty outputs.
x=(1:6)'; y=zeros(6,1); barcode=string(x);
T0=table(x,y,barcode,'VariableNames',{'X','Y','Barcode'});
w=warning('off','Polytope:NoSupportedRange'); restore=onCleanup(@()warning(w)); %#ok<NASGU>
R0=inferSpatialClones(T0,'KMax',2,'AnalysisMode','exploratory');
assert(R0.DiagnosticOnly&&R0.SupportedK==0&&isempty(R0.Candidates)&&isempty(R0.Membership)&&isempty(R0.CandidateEdges));
% Single observed barcode: null equals observed, fallback, no false enrichment.
T0.Barcode=repmat("12",6,1); R1=inferSpatialClones(T0,'KMax',2,'AnalysisMode','exploratory');
assert(R1.DiagnosticOnly&&all(R1.Shells.EmpiricalP==1));
assert(all(R1.Candidates.DiagnosticOnly));
% Retained row identity and explicit filtering of extremes.
T0.Barcode(1)="0"; T0.Barcode(2)="123456789"; T0.TrustedCell=[true;true;false;true;true;true];
R2=inferSpatialClones(T0,'KMax',1,'AnalysisMode','exploratory');
assert(isequal(R2.Cells.SourceRow,[4;5;6]));
fprintf('PASS: stratum preservation, FDR, empirical p, no-signal/empty cases, QC filtering.\n');
fprintf('All Polytope spatial inference module tests passed.\n');
end

function checkEdges(R)
% Exact edges and memberships, no duplicates, and connected candidates.
[~,Eall]=getSpatialGraph(R,R.GraphK);
assert(all(Eall.SourceNode<Eall.TargetNode));
assert(height(unique(Eall(:,{'SourceNode','TargetNode'})))==height(Eall));
for i=1:height(R.Candidates)
    c=R.Candidates(i,:); id=c.CandidateID;
    nodes=find(ismember(R.Cells.SourceRow,R.Membership.SourceRow(R.Membership.CandidateID==id)));
    assert(numel(nodes)==c.NCells);
    [G,E]=getSpatialGraph(R,c.DiscoveryK); lab=conncomp(G)';
    assert(isequal(find(lab==lab(nodes(1))),nodes));
    wanted=E(ismember(E.SourceNode,nodes)&ismember(E.TargetNode,nodes),:);
    got=R.CandidateEdges(R.CandidateEdges.CandidateID==id,:);
    assert(isequal(got(:,E.Properties.VariableNames),wanted));
    assert(all(got.DiscoveryK==c.DiscoveryK & got.FirstRank<=c.DiscoveryK));
end
end
