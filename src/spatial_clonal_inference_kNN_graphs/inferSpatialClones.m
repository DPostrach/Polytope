function R = inferSpatialClones(T,varargin)
% INFERSPATIALCLONES Exact-barcode spatial inference with a stratified null.
% R = inferSpatialClones(T,'AnalysisMode','final')
% Required table columns: X, Y, Barcode. Optional: Region, Compartment,
% CellID, TrustedCell, ValidBarcode. Input must represent ONE sample.
% See README for the original-method defaults and inferential limitations.
p = inputParser;
addParameter(p,'AnalysisMode','final');
addParameter(p,'KMax',100,@(v) isnumeric(v)&&isscalar(v)&&isfinite(v)&&v>=1&&v<=200&&v==floor(v));
addParameter(p,'MaxCandidateGraphK',80,@(v) isnumeric(v)&&isscalar(v)&&isfinite(v)&&v>=1&&v<=200&&v==floor(v));
addParameter(p,'Alpha',0.05,@(v) isnumeric(v)&&isscalar(v)&&v>0&&v<1);
addParameter(p,'Seed',1,@(v) isnumeric(v)&&isscalar(v)&&isfinite(v)&&v>=0&&v==floor(v)&&v<2^32);
addParameter(p,'ExcludeBarcodes',["0","123456789"]);
addParameter(p,'MaxEventsToRecover',1000,@(v) isnumeric(v)&&isscalar(v)&&v>=1&&v==floor(v));
addParameter(p,'MaxCandidates',250,@(v) isnumeric(v)&&isscalar(v)&&v>=1&&v==floor(v));
addParameter(p,'DedupOverlap',0.90,@(v) isnumeric(v)&&isscalar(v)&&v>0&&v<=1);
parse(p,varargin{:}); P=p.Results;
switch lower(string(P.AnalysisMode))
    case "final", nMC=1000; nGraph=1000;
    case "exploratory", nMC=250; nGraph=100;
    otherwise, error('AnalysisMode must be final or exploratory.');
end
assert(istable(T),'Input must be a table.');
assert(all(ismember({'X','Y','Barcode'},T.Properties.VariableNames)),'Required columns: X, Y, Barcode.');
assert(isnumeric(T.X)&&isnumeric(T.Y)&&isreal(T.X)&&isreal(T.Y)&&size(T.X,2)==1&&size(T.Y,2)==1,'X and Y must be numeric column vectors.');
N=height(T); barcode=strtrim(string(T.Barcode)); barcode=barcode(:);
assert(numel(barcode)==N,'Barcode must have one value per cell.');
if ismember('Region',T.Properties.VariableNames), region=strtrim(string(T.Region)); else, region=repmat("all",N,1); end
if ismember('Compartment',T.Properties.VariableNames), compartment=strtrim(string(T.Compartment)); else, compartment=repmat("all",N,1); end
region=region(:); compartment=compartment(:);
assert(numel(region)==N&&numel(compartment)==N,'Region and Compartment must have one value per cell.');
valid= isfinite(T.X)&isfinite(T.Y)&~ismissing(barcode)&strlength(barcode)>0&~ismissing(region)&strlength(region)>0&~ismissing(compartment)&strlength(compartment)>0;
for name={'TrustedCell','ValidBarcode'}
    if ismember(name{1},T.Properties.VariableNames)
        flag=T.(name{1}); assert((isnumeric(flag)||islogical(flag))&&isequal(size(flag),[N,1])&&all(ismember(flag,[0,1])),'QC flags must be logical or numeric 0/1 columns.');
        valid=valid & logical(flag);
    end
end
% Polytope labels are ordered subsets of digits 1...9, or the empty code 0.
for i=find(valid)'
    b=char(barcode(i));
    if ~strcmp(b,'0') && (any(b<'1'|b>'9')||any(diff(double(b))<=0)), valid(i)=false; end
end
valid=valid & ~ismember(barcode,string(P.ExcludeBarcodes));
sourceRow=find(valid); barcode=barcode(valid); region=region(valid); compartment=compartment(valid);
XY=[double(T.X(valid)),double(T.Y(valid))]; n=size(XY,1);
assert(n>0,'No cells remain after filtering.');
% Labels are categorical strings; use the same observable tag set in every cell.
[uniqueBarcodes,~,code]=unique(barcode); nB=numel(uniqueBarcodes);
[~,~,group]=unique(region); [~,~,tissue]=unique(compartment);
[~,~,stratum]=unique([group,tissue],'rows');
K=P.KMax; assert(all(accumarray(group,1)>K),'Every retained region needs at least KMax+1 cells. Reduce KMax explicitly or supply more cells.');
if ismember('CellID',T.Properties.VariableNames)
    cellID=string(T.CellID(valid)); cellID=cellID(:);
    assert(all(~ismissing(cellID)&strlength(cellID)>0)&&numel(unique(cellID))==n,'Retained CellID values must be nonempty and unique.');
else, cellID=string(sourceRow); end
oldRng=rng; restoreRng=onCleanup(@()rng(oldRng)); %#ok<NASGU>
rng(P.Seed,'twister');
[nnIdx,nnDist]=knnWithinGroups(XY,group,K);
ranges=[1 5;6 10;11 20;21 30;31 50;51 75;76 100;101 150;151 200];
ranges=ranges(ranges(:,1)<=K,:); ranges(end,2)=min(ranges(end,2),K);
info=prepareNNShells(ranges,K);
obs=rankStats(code,nnIdx,info);
nullRank=zeros(nMC,K); nullShell=zeros(nMC,info.NShells); nullCum=zeros(nMC,K); nullMicro=zeros(nMC,K);
for r=1:nMC
    S=rankStats(shuffleWithinStrata(code,stratum),nnIdx,info);
    nullRank(r,:)=S.rank; nullShell(r,:)=S.shell; nullCum(r,:)=S.cumulative; nullMicro(r,:)=S.micro;
end
pShell=empiricalUpperPByColumn(nullShell,obs.shell); qShell=bhFdr(pShell);
mu=mean(nullShell,1); sig=qShell<=P.Alpha & obs.shell>mu;
last=lastContiguousTrue(sig); supportedK=0;
if last>0, supportedK=ranges(last,2); end
% Preserve original diagnostic fallback, but explicitly mark it as unsupported.
if supportedK==0
    graphK=min([5,K,P.MaxCandidateGraphK]);
    warning('Polytope:NoSupportedRange','No contiguous enriched NN shell. Candidate graphs are diagnostic only.');
else
    graphK=min([supportedK,K,P.MaxCandidateGraphK]);
end
R=struct; R.Parameters=P; R.Parameters.NMainPermutations=nMC; R.Parameters.NGraphPermutations=nGraph;
R.Cells=table(sourceRow,cellID,XY(:,1),XY(:,2),barcode,region,compartment,stratum,'VariableNames',{'SourceRow','CellID','X','Y','Barcode','Region','Compartment','Stratum'});
R.Shells=table(ranges(:,1),ranges(:,2),obs.shell',mu', (obs.shell./max(mu,eps))',pShell',qShell',sig','VariableNames',{'FirstRank','LastRank','Observed','NullMean','Enrichment','EmpiricalP','FDRQ','Enriched'});
R.Ranks=table((1:K)',obs.rank',mean(nullRank,1)',obs.cumulative',mean(nullCum,1)',obs.micro',mean(nullMicro,1)','VariableNames',{'Rank','ObservedExact','NullExact','ObservedCumulative','NullCumulative','ObservedMicrocluster','NullMicrocluster'});
R.SupportedK=supportedK; R.GraphK=graphK; R.DiagnosticOnly=supportedK==0; R.HitSearchBoundary=supportedK==K;
R.NullShells=nullShell; R.NullRanks=nullRank; R.NullCumulative=nullCum; R.NullMicrocluster=nullMicro;
R.UniqueBarcodes=uniqueBarcodes;
G=graphMultiscaleStats(code,nnIdx,graphK,nB,true);
GN=graphMultiscaleMonteCarlo(code,stratum,nnIdx,graphK,nB,nGraph);
R.Graph=table((1:graphK)',G.LargestComponent',mean(GN.LargestComponent,1)',G.NComponents2',mean(GN.NComponents2,1)',G.FractionCellsInComponents2',mean(GN.FractionCellsInComponents2,1)','VariableNames',{'Rank','LargestComponent','NullLargestComponent','NComponents2','NullNComponents2','FractionCellsInComponents2','NullFractionCellsInComponents2'});
R.GraphObserved=G; R.GraphNull=GN;
% Keep full-region neighbour identities for exact graph reconstruction.
R.NeighborIndex=nnIdx;
[R.Candidates,R.Membership,R.Events]=recoverCandidates(G,GN,code,uniqueBarcodes,nnIdx,nnDist,sourceRow,cellID,P,R.DiagnosticOnly);
R.CandidateEdges=candidateGraphEdges(R);
end

function S=rankStats(code,nnIdx,info)
n=numel(code); K=size(nnIdx,2); same=repmat(code,1,K)==code(nnIdx);
S.rank=mean(same,1); S.cumulative=cumsum(sum(same,1))./(n*(1:K));
S.micro=mean(cumsum(same,2)>=2,1); S.shell=zeros(1,info.NShells);
for i=1:info.NShells
    a=same(:,info.Ranges(i,1):info.Ranges(i,2)); S.shell(i)=mean(a(:));
end
end

function [C,M,E]=recoverCandidates(G,GN,code,barcodes,nnIdx,nnDist,sourceRow,cellID,P,diagnostic)
% Original event ranking, recovery at full discovery k, and overlap deduplication.
E=G.Events; K=size(G.MaxByBarcode,1); nB=numel(barcodes); B=size(GN.LargestComponent,1);
nullScan=reshape(double(max(GN.MaxByBarcode,[],2)),B,nB);
nullGlobal=max(GN.LargestComponent,[],2);
% Typed empty outputs, also when the graph has no same-barcode edges.
C=table(zeros(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),false(0,1),'VariableNames',{'CandidateID','Barcode','DiscoveryK','NCells','P_SameBarcode_SameK','P_SameBarcode_Scan','P_Global_SameK','P_Global_Scan','Q_SameBarcode_Scan','DiagnosticOnly'});
M=table(zeros(0,1),zeros(0,1),strings(0,1),'VariableNames',{'CandidateID','SourceRow','CellID'});
if isempty(E), return; end
p1=zeros(height(E),1); p2=p1;
for i=1:height(E)
    k=E.EventK(i); b=E.EventBarcodeCode(i); s=E.EventNewSize(i);
    p1(i)=(1+sum(double(GN.MaxByBarcode(:,k,b))>=s))/(B+1);
    p2(i)=(1+sum(nullScan(:,b)>=s))/(B+1);
end
E.EmpiricalP_SameK=p1; E.EmpiricalP_Scan=p2; E.FDRQ_Scan=bhFdr(p2);
[~,ord]=sortrows([p1,p2,-E.EventNewSize,E.EventK],[1 2 3 4]);
S=E(ord(1:min(P.MaxEventsToRecover,numel(ord))),:); sets=cell(height(S),1);
for k=unique(S.EventK)'
    comp=sameBarcodeConnectedComponents(code,nnIdx(:,1:k),nnDist(:,1:k));
    for i=find(S.EventK==k)'
        sets{i}=find(comp==comp(S.EventSeedCell(i)));
    end
end
kept=cell(0,1); keptBarcode=zeros(0,1);
for i=1:height(S)
    idx=sets{i}; b=S.EventBarcodeCode(i); k=S.EventK(i); n=numel(idx);
    if n<2, continue; end
    assert(all(code(idx)==b),'Mixed barcode component.');
    redundant=false;
    for j=find(keptBarcode==b)'
        if numel(intersect(idx,kept{j}))/min(n,numel(kept{j}))>=P.DedupOverlap, redundant=true; break; end
    end
    if redundant, continue; end
    id=height(C)+1; kept{end+1,1}=idx; keptBarcode(end+1,1)=b;
    a=(1+sum(double(GN.MaxByBarcode(:,k,b))>=n))/(B+1);
    d=(1+sum(nullScan(:,b)>=n))/(B+1);
    e=(1+sum(GN.LargestComponent(:,k)>=n))/(B+1);
    f=(1+sum(nullGlobal>=n))/(B+1);
    C=[C;table(id,barcodes(b),k,n,a,d,e,f,NaN,diagnostic,'VariableNames',C.Properties.VariableNames)]; %#ok<AGROW>
    M=[M;table(repmat(id,n,1),sourceRow(idx),cellID(idx),'VariableNames',M.Properties.VariableNames)]; %#ok<AGROW>
    if id>=P.MaxCandidates, break; end
end
C.Q_SameBarcode_Scan=bhFdr(C.P_SameBarcode_Scan);
end
