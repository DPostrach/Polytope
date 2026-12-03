function fig=plotCandidateGraph(R,id,varargin)
% PLOTCANDIDATEGRAPH Exact network at its discovery scale over local tissue.
p=inputParser; addParameter(p,'Padding',[],@(v)isempty(v)||(isscalar(v)&&isnumeric(v)&&v>0)); parse(p,varargin{:});
row=find(R.Candidates.CandidateID==id,1); assert(~isempty(row),'Unknown CandidateID.');
c=R.Candidates(row,:); e=R.CandidateEdges(R.CandidateEdges.CandidateID==id,:);
mask=ismember(R.Cells.SourceRow,R.Membership.SourceRow(R.Membership.CandidateID==id));
x=R.Cells.X(mask); y=R.Cells.Y(mask); padding=p.Results.Padding;
if isempty(padding), padding=max([max(x)-min(x),max(y)-min(y),max(e.Distance),1])*.25; end
limsX=[min(x)-padding,max(x)+padding]; limsY=[min(y)-padding,max(y)+padding];
bg=R.Cells.Region==R.Cells.Region(find(mask,1)) & R.Cells.X>=limsX(1)&R.Cells.X<=limsX(2)&R.Cells.Y>=limsY(1)&R.Cells.Y<=limsY(2);
fig=figure('Color','w','Name',sprintf('Candidate %d',id)); hold on;
scatter(R.Cells.X(bg),R.Cells.Y(bg),8,[.83 .83 .83],'.');
drawEdges(R.Cells,e,[.38 .48 .72],1.5);
scatter(x,y,28,[.18 .23 .32],'filled'); axis equal; xlim(limsX); ylim(limsY); set(gca,'YDir','reverse');
xlabel('X'); ylabel('Y'); title(sprintf('#%d | %s | n=%d | k=%d | q=%.3g',id,char(c.Barcode),c.NCells,c.DiscoveryK,c.Q_SameBarcode_Scan));
end
