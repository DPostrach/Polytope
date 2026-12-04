function R=runSpatialClonalInference(inputFile,outputDir,varargin)
% RUNSPATIALCLONALINFERENCE Read a CSV, run the method and export results.
% With no arguments, run the bundled synthetic example in final mode.
here=fileparts(mfilename('fullpath'));
if nargin<1||isempty(inputFile)
    inputFile=fullfile(here,'..','..','example_data','spatial_clonal_inference_kNN_graphs','example_cells.csv');
    if isempty(varargin), varargin={'AnalysisMode','final'}; end
end
if nargin<2||isempty(outputDir), outputDir=fullfile(here,'results'); end
opts=detectImportOptions(inputFile);
textColumns=intersect({'Barcode','Region','Compartment','CellID'},opts.VariableNames);
opts=setvartype(opts,textColumns,'string');
T=readtable(inputFile,opts);
R=inferSpatialClones(T,varargin{:});
if ~isfolder(outputDir), mkdir(outputDir); end
writetable(R.Cells,fullfile(outputDir,'retained_cells.csv'));
writetable(R.Shells,fullfile(outputDir,'nn_shells.csv'));
writetable(R.Ranks,fullfile(outputDir,'nn_ranks.csv'));
writetable(R.Graph,fullfile(outputDir,'graph_scan.csv'));
writetable(R.Candidates,fullfile(outputDir,'candidate_clones.csv'));
writetable(R.Membership,fullfile(outputDir,'candidate_membership.csv'));
writetable(R.CandidateEdges,fullfile(outputDir,'candidate_edges.csv'));
[~,E]=getSpatialGraph(R,R.GraphK);
writetable(E,fullfile(outputDir,'graph_edges_at_cutoff.csv'));
save(fullfile(outputDir,'spatial_results.mat'),'R','-v7.3');
fprintf('Supported NN range: %d; graph cutoff: %d; candidates: %d\n',R.SupportedK,R.GraphK,height(R.Candidates));
if R.DiagnosticOnly, fprintf('No supported range: candidates are diagnostic only.\n'); end
fprintf('Results: %s\n',outputDir);
end
