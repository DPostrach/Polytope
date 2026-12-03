function fig=plotGraphGrowth(R,ranks,varargin)
% PLOTGRAPHGROWTH Compare full graphs at successive cumulative ranks.
% Optional 'CandidateID' zooms to a candidate and shows its ENTIRE current
% connected component(s), including cells gained by merging beyond discovery.
p=inputParser; addParameter(p,'CandidateID',[],@(x)isempty(x)||(isscalar(x)&&isnumeric(x))); parse(p,varargin{:});
if nargin<2||isempty(ranks), ranks=unique(round(linspace(1,R.GraphK,min(4,R.GraphK)))); end
validateattributes(ranks,{'numeric'},{'vector','integer','>=',1,'<=',R.GraphK});
id=p.Results.CandidateID; seeds=[];
if ~isempty(id)
    assert(any(R.Candidates.CandidateID==id),'Unknown CandidateID.');
    seeds=find(ismember(R.Cells.SourceRow,R.Membership.SourceRow(R.Membership.CandidateID==id)));
end
if ~isempty(seeds)
    [Gmax,~]=getSpatialGraph(R,max(ranks)); labmax=conncomp(Gmax)'; focus=ismember(labmax,labmax(seeds));
    xx=R.Cells.X(focus); yy=R.Cells.Y(focus); pad=max([max(xx)-min(xx),max(yy)-min(yy),1])*.15;
    limitsX=[min(xx)-pad,max(xx)+pad]; limitsY=[min(yy)-pad,max(yy)+pad];
end
fig=figure('Color','w','Name','Cumulative graph growth');
for j=1:numel(ranks)
    k=ranks(j); [G,E]=getSpatialGraph(R,k); labels=conncomp(G)';
    if isempty(seeds), active=degree(G)>0; else, active=ismember(labels,labels(seeds)); end
    E=E(active(E.SourceNode)&active(E.TargetNode),:);
    subplot(ceil(numel(ranks)/2),min(2,numel(ranks)),j); hold on;
    scatter(R.Cells.X,R.Cells.Y,3,[.84 .84 .84],'.');
    drawEdges(R.Cells,E,[.25 .45 .68],.8);
    scatter(R.Cells.X(active),R.Cells.Y(active),8,[.15 .32 .52],'filled');
    axis equal; set(gca,'YDir','reverse');
    if ~isempty(seeds), xlim(limitsX); ylim(limitsY); end
    title(sprintf('k=%d | %d edges',k,height(E))); xlabel('X'); ylabel('Y');
end
end
