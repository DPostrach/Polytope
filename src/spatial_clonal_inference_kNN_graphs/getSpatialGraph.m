function [G,E] = getSpatialGraph(R,k)
% GETSPATIALGRAPH Exact undirected same-barcode graph at cumulative rank k.
% Nodes are rows of R.Cells, including isolated cells. An edge exists if
% either cell is in the other's first k neighbours in the full region.
validateattributes(k,{'numeric'},{'scalar','integer','>=',1,'<=',R.GraphK});
n=height(R.Cells); J=R.NeighborIndex(:,1:k); I=repmat((1:n)',1,k);
rank=repmat(1:k,n,1); same=R.Cells.Barcode(I)==R.Cells.Barcode(J);
a=I(same); b=J(same); r=rank(same);
lo=min(a,b); hi=max(a,b);
[pairs,~,ic]=unique([lo hi],'rows');
if isempty(ic), first=zeros(0,1); else, first=accumarray(ic,r,[],@min); end
s=pairs(:,1); t=pairs(:,2);
d=hypot(R.Cells.X(s)-R.Cells.X(t),R.Cells.Y(s)-R.Cells.Y(t));
E=table(s,t,R.Cells.SourceRow(s),R.Cells.SourceRow(t),R.Cells.CellID(s),R.Cells.CellID(t),R.Cells.Barcode(s),R.Cells.Region(s),d,first, ...
 'VariableNames',{'SourceNode','TargetNode','SourceRow','TargetRow','SourceCellID','TargetCellID','Barcode','Region','Distance','FirstRank'});
if isempty(s), G=graph([],[],[],n); else, G=graph(s,t,d,n); end
end
