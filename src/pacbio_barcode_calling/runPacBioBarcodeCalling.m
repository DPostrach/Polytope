function [readCalls, barcodeSummary] = runPacBioBarcodeCalling(fastqFile, outputPrefix)
%RUNPACBIOBARCODECALLING Decode the repository example or a user FASTQ file.
%   runPacBioBarcodeCalling                       % example
%   runPacBioBarcodeCalling('/path/to/sample.fastq')
%   runPacBioBarcodeCalling('/path/to/sample.fastq', '/path/to/results/sample')
%   [readCalls, barcodeSummary] = runPacBioBarcodeCalling(...)
% Outputs default to a results/ directory beside this function, not the data.
moduleDir = fileparts(mfilename('fullpath'));
repoDir = fileparts(fileparts(moduleDir));
if nargin < 1 || isempty(fastqFile)
    fastqFile = fullfile(repoDir, 'example_data', 'pacbio', ...
        'Polytope_PacBio_short_example.fastq');
end
if nargin < 2 || isempty(outputPrefix)
    [~, name] = fileparts(char(fastqFile));
    outputPrefix = fullfile(moduleDir, 'results', name);
end
[readCalls, barcodeSummary] = decodePolytopeFastq(fastqFile, outputPrefix);
pass = strcmp(readCalls.Status,'PASS') | strcmp(readCalls.Status,'PASS_ZERO');
fprintf('PASS/PASS_ZERO: %d / %d reads; %d detected barcodes (including 0 if present).\n', ...
    sum(pass), height(readCalls), sum(barcodeSummary.CountPass > 0));
end
