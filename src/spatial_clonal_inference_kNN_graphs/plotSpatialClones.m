function fig=plotSpatialClones(R,varargin)
% PLOTSPATIALCLONES Shell enrichment and exact candidate network overview.
% 'SupportedOnly',true (default) filters by scan q <= Alpha and excludes
% diagnostic-only candidates. Pass false to inspect all recovered candidates.
p=inputParser; addParameter(p,'SupportedOnly',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'Alpha',R.Parameters.Alpha,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<=1); parse(p,varargin{:});
fig=figure('Name','Polytope spatial inference','Color','w');
subplot(1,2,1); hold on;
x=(R.Shells.FirstRank+R.Shells.LastRank)/2;
plot(x,R.Shells.Enrichment,'-o'); yline(1,'k--');
scatter(x(R.Shells.Enriched),R.Shells.Enrichment(R.Shells.Enriched),40,'filled');
xlabel('NN shell centre'); ylabel('Observed / Monte Carlo mean'); title('Marginal shell enrichment');
subplot(1,2,2); hold on;
scatter(R.Cells.X,R.Cells.Y,3,[.82 .82 .82],'.');
cmap=lines(max(1,height(R.Candidates))); rows=1:height(R.Candidates);
if p.Results.SupportedOnly
    rows=rows(R.Candidates.Q_SameBarcode_Scan<=p.Results.Alpha & ~R.Candidates.DiagnosticOnly);
end
for i=rows
    id=R.Candidates.CandidateID(i);
    e=R.CandidateEdges(R.CandidateEdges.CandidateID==id,:);
    drawEdges(R.Cells,e,cmap(i,:),1);
    members=R.Membership.SourceRow(R.Membership.CandidateID==id);
    mask=ismember(R.Cells.SourceRow,members);
    scatter(R.Cells.X(mask),R.Cells.Y(mask),14,cmap(i,:),'filled');
    text(mean(R.Cells.X(mask)),mean(R.Cells.Y(mask)),sprintf(' #%d',id),'Color',cmap(i,:),'FontWeight','bold');
end
axis equal; set(gca,'YDir','reverse'); xlabel('X'); ylabel('Y');
if p.Results.SupportedOnly, title(sprintf('Selected networks (q <= %.2g): %d',p.Results.Alpha,numel(rows)));
elseif R.DiagnosticOnly, title('Diagnostic components only'); else, title('All candidate networks'); end
end
