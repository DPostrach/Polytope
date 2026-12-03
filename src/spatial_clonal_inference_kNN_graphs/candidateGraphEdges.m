function E = candidateGraphEdges(R)
% CANDIDATEGRAPHEDGES Exact induced edges at each candidate's discovery k.
% A shared edge may occur in multiple candidate networks; IDs disambiguate.
[~,empty]=getSpatialGraph(R,1); E=addvars(empty([],:),zeros(0,1),zeros(0,1),'Before',1,'NewVariableNames',{'CandidateID','DiscoveryK'});
for k=unique(R.Candidates.DiscoveryK)'
    [~,edges]=getSpatialGraph(R,k);
    for i=find(R.Candidates.DiscoveryK==k)'
        id=R.Candidates.CandidateID(i);
        rows=R.Membership.SourceRow(R.Membership.CandidateID==id);
        keep=ismember(edges.SourceRow,rows)&ismember(edges.TargetRow,rows);
        a=edges(keep,:);
        a=addvars(a,repmat(id,height(a),1),repmat(k,height(a),1),'Before',1,'NewVariableNames',{'CandidateID','DiscoveryK'});
        E=[E;a]; %#ok<AGROW>
    end
end
end
