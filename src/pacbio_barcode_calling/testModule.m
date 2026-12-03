function testModule()
%TESTMODULE Validate the example FASTQ and all ideal barcode states.
% Writes only to a temporary directory, removed at the end of the test.
moduleDir = fileparts(mfilename('fullpath'));
repoDir = fileparts(fileparts(moduleDir));
dataDir = fullfile(repoDir, 'example_data', 'pacbio');
workDir = tempname;
mkdir(workDir);
cleanup = onCleanup(@() rmdir(workDir,'s')); %#ok<NASGU>

%% Actual example: compare independent reference calls read by read
prefix = fullfile(workDir,'example');
[reads, counts] = decodePolytopeFastq( ...
    fullfile(dataDir,'Polytope_PacBio_short_example.fastq'), prefix);
expectedFile = fullfile(dataDir,'expected_read_calls.csv');
opts = detectImportOptions(expectedFile);
opts = setvartype(opts, {'ReadName','Orientation','Barcode','Status'}, 'string');
opts = setvartype(opts, {'ReadLength','LoxCount','NumCassettes', ...
    'ExpectedCassettesByLength','LengthResidual'}, 'double');
expected = readtable(expectedFile,opts);
assert(height(reads) == 10501 && height(reads) == height(expected), 'Read count mismatch.');
assert(isequal(string(reads.ReadName), expected.ReadName), 'Read order/name mismatch.');
bc = string(reads.Barcode); bc(strlength(bc)==0) = "-";
assert(isequal(bc, expected.Barcode), 'Read-level barcode mismatch.');
assert(isequal(string(reads.Status),expected.Status), 'Read-level QC mismatch.');
assert(isequal(string(reads.Orientation),expected.Orientation), 'Orientation mismatch.');
for col = {'ReadLength','LoxCount','NumCassettes','ExpectedCassettesByLength','LengthResidual'}
    assert(isequal(reads.(col{1}),expected.(col{1})), ['Mismatch: ' col{1}]);
end
assert(sum(strcmp(reads.Status,'PASS')) == 4854);
assert(sum(strcmp(reads.Status,'PASS_ZERO')) == 39);
assert(sum(counts.CountPass) == 4893 && sum(counts.CountPass>0) == 144);
expectedFile = fullfile(dataDir,'expected_barcode_counts.csv');
opts = detectImportOptions(expectedFile);
opts = setvartype(opts,'Barcode','string');
reference = readtable(expectedFile,opts);
[found,loc] = ismember(reference.Barcode,string(counts.Barcode));
assert(all(found) && height(reference)==height(counts),'Barcode universe mismatch.');
for col = {'CountAllCalls','CountPass','MedianReadLength'}
    actual = counts.(col{1});
    assert(isequal(actual(loc),reference.(col{1})), ['Summary mismatch: ' col{1}]);
end
assert(max(abs(counts.FractionOfPassReads(loc)-reference.FractionOfPassReads)) < 1e-12);
assert(abs(sum(counts.FractionOfPassReads)-1)<1e-12);
assert(exist([prefix '_read_calls.csv'],'file')==2);
assert(exist([prefix '_barcode_summary.csv'],'file')==2);
fprintf('PASS: example FASTQ, all read-level reference calls and abundance counts.\n');

%% Every ideal barcode in both orientations (512 x 2)
refs = load([prefix '_decoder_results.mat'],'cassettes','loxP');
idealFile = fullfile(workDir,'ideal.fastq');
fid = fopen(idealFile,'w'); assert(fid>=0);
expectedBC = cell(1024,1); expectedStatus = cell(1024,1);
expectedLox = zeros(1024,1); expectedN = zeros(1024,1);
expectedOri = cell(1024,1); row = 0;
for mask = 0:511
    ids = find(bitget(uint16(mask),1:9));
    sequence = idealSequence(ids,refs);
    bc = sprintf('%d',ids);
    if isempty(ids), bc='0'; status='PASS_ZERO'; else, status='PASS'; end
    for rev=0:1
        row=row+1;
        s=sequence;
        if rev, s=reverseComplement(s); end
        writeRecord(fid,sprintf('ideal_%d_%d',mask,rev),s);
        expectedBC{row}=bc; expectedStatus{row}=status;
        expectedLox(row)=numel(ids)+1; expectedN(row)=numel(ids);
        if rev, expectedOri{row}='-'; else, expectedOri{row}='+'; end
    end
end
fclose(fid);
[ideal,idealCounts] = decodePolytopeFastq(idealFile,fullfile(workDir,'ideal'));
assert(height(ideal)==1024 && isequal(ideal.Barcode,expectedBC));
assert(isequal(ideal.Status,expectedStatus) && isequal(ideal.LoxCount,expectedLox));
assert(isequal(ideal.NumCassettes,expectedN) && all(ideal.LengthResidual==0));
nonzero = expectedN>0;
assert(isequal(ideal.Orientation(nonzero),expectedOri(nonzero)));
assert(height(idealCounts)==512 && all(idealCounts.CountPass==2));
fprintf('PASS: all 512 ideal barcode states in both orientations (1024 reads).\n');

%% Reject malformed FASTQ rather than silently returning partial results
badFile=fullfile(workDir,'malformed.fastq');
fid=fopen(badFile,'w'); assert(fid>=0); fprintf(fid,'@bad\nACGT\n+\nIII\n'); fclose(fid);
rejected=false;
try
    decodePolytopeFastq(badFile,fullfile(workDir,'bad'));
catch err
    if strcmp(err.identifier,'Polytope:InvalidFASTQ'), rejected=true; else, rethrow(err); end
end
assert(rejected,'Malformed FASTQ was not rejected.');
fprintf('PASS: malformed FASTQ detection.\n');
fprintf('\nAll Polytope PacBio module tests passed.\n');
end

function s=idealSequence(ids,refs)
s=[repmat('A',1,143) refs.loxP];
for i=reshape(ids,1,[])
    s=[s refs.cassettes{i} refs.loxP]; %#ok<AGROW>
end
s=[s repmat('A',1,144)];
end

function s=reverseComplement(seq)
s=seq; s(seq=='A')='T'; s(seq=='T')='A'; s(seq=='C')='G'; s(seq=='G')='C'; s=s(end:-1:1);
end

function writeRecord(fid,name,s)
fprintf(fid,'@%s\n%s\n+\n%s\n',name,s,repmat('I',1,numel(s)));
end
