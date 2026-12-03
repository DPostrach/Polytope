function [readCalls, barcodeSummary] = decodePolytopeFastq(fastqFile, outputPrefix)
%DECODEPOLYTOPEFASTQ Decode Polytope PacBio HiFi FASTQ reads.
%
%   [readCalls, barcodeSummary] = decodePolytopeFastq(fastqFile)
%   [readCalls, barcodeSummary] = decodePolytopeFastq(fastqFile, outputPrefix)
%
% The decoder:
%   1. Detects cassette-specific 19-nt seeds for cassettes 1-9.
%   2. Tests both read orientations without requiring a toolbox.
%   3. Selects the maximum-support biologically valid cassette order:
%         forward reads: 1 < 2 < ... < 9
%         reverse reads: 9 > 8 > ... > 1
%   4. Normalizes the final barcode to forward order (for example 123).
%   5. Detects loxP sites with multiple independent loxP seeds.
%   6. Uses the observed amplicon length series as an independent QC:
%         barcode 0: approximately 321 bp
%         each retained cassette adds approximately 213 bp
%         (= 179-bp cassette + 34-bp loxP)
%
% No Bioinformatics Toolbox is required.
%
% Output files:
%   <outputPrefix>_read_calls.csv
%   <outputPrefix>_barcode_summary.csv
%   <outputPrefix>_decoder_results.mat
%
% Important parameters can be changed in the PARAMETERS section below.

%% Input handling
if nargin < 1 || isempty(fastqFile)
    error('Please provide a FASTQ file path.');
end
if isstring(fastqFile) && isscalar(fastqFile)
    fastqFile = char(fastqFile);
end
if ~ischar(fastqFile) || size(fastqFile,1) ~= 1
    error('Polytope:InvalidPath', 'FASTQ path must be a character vector or scalar string.');
end
if ~exist(fastqFile, 'file')
    error('FASTQ file not found: %s', fastqFile);
end
if numel(fastqFile) >= 3 && strcmpi(fastqFile(end-2:end), '.gz')
    error('Please gunzip the FASTQ file first. This function reads plain-text FASTQ.');
end

if nargin < 2 || isempty(outputPrefix)
    [folder, name, ~] = fileparts(fastqFile);
    if isempty(folder)
        folder = pwd;
    end
    outputPrefix = fullfile(folder, name);
end

if isstring(outputPrefix) && isscalar(outputPrefix)
    outputPrefix = char(outputPrefix);
end
if ~ischar(outputPrefix) || size(outputPrefix,1) ~= 1
    error('Polytope:InvalidPath', 'Output prefix must be a character vector or scalar string.');
end
outputDir = fileparts(outputPrefix);
if ~isempty(outputDir) && ~exist(outputDir, 'dir')
    [ok, msg] = mkdir(outputDir);
    if ~ok, error('Polytope:OutputDirectory', '%s', msg); end
end

%% PARAMETERS
params.CassetteSeedLength = 19;
params.MinCassetteSeedHits = 2;   % minimum independent seeds for a strong call
params.CassetteStartTolerance = 6; % permits small indel-related position shifts
params.LoxSeedLength = 10;
params.LoxStartTolerance = 3;
params.MinLoxSeedHits = 2;

% These values were measured from the supplied example FASTQ.
% Change them if PCR primers or read trimming are changed.
params.ZeroCassetteReadLength = 321;
params.CassetteLengthIncrement = 213;
params.ReadLengthTolerance = 15;

params.ProgressEveryNReads = 20000;

%% Polytope references
[cassettes, loxP] = polytopeReferences();
cassetteDB = buildCassetteSeedDatabase(cassettes, params.CassetteSeedLength);
loxDB = buildLoxSeedDatabase(loxP, params.LoxSeedLength);

%% Open FASTQ and preallocate output
info = dir(fastqFile);
capacity = max(10000, ceil(double(info.bytes) / 700));

readName = cell(capacity, 1);
readLength = zeros(capacity, 1, 'uint32');
meanPhredQ = zeros(capacity, 1);
orientation = cell(capacity, 1);
barcode = cell(capacity, 1);
numCassettes = zeros(capacity, 1, 'uint8');
cassetteSeedSupport = cell(capacity, 1);
minCassetteSeedHits = zeros(capacity, 1, 'uint8');
totalCassetteSeedHits = zeros(capacity, 1, 'uint16');
extraCassetteCandidates = zeros(capacity, 1, 'uint8');
loxCount = zeros(capacity, 1, 'uint8');
loxSeedSupport = cell(capacity, 1);
expectedCassettesByLength = -ones(capacity, 1, 'int8');
lengthResidual = zeros(capacity, 1, 'int16');
status = cell(capacity, 1);

fid = fopen(fastqFile, 'r');
if fid < 0
    error('Could not open FASTQ file: %s', fastqFile);
end
cleanupObject = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf('Decoding %s\n', fastqFile);
readIndex = 0;

while true
    header = fgetl(fid);
    if ~ischar(header)
        break;
    end

    % Accept trailing blank lines, but reject malformed or truncated records.
    if isempty(strtrim(header))
        trailing = fgetl(fid);
        while ischar(trailing)
            if ~isempty(strtrim(trailing))
                error('Polytope:InvalidFASTQ', 'Blank line before record %d.', readIndex + 1);
            end
            trailing = fgetl(fid);
        end
        break;
    end
    seq = fgetl(fid);
    plusLine = fgetl(fid);
    qual = fgetl(fid);

    if ~ischar(seq) || ~ischar(plusLine) || ~ischar(qual) || ...
            header(1) ~= '@' || isempty(plusLine) || plusLine(1) ~= '+' || ...
            isempty(seq) || numel(seq) ~= numel(qual) || ...
            any(double(qual) < 33 | double(qual) > 126) || ...
            ~isempty(regexp(seq, '\s', 'once'))
        error('Polytope:InvalidFASTQ', 'Malformed four-line FASTQ record %d.', readIndex + 1);
    end

    readIndex = readIndex + 1;

    if readIndex > capacity
        oldCapacity = capacity;
        capacity = ceil(capacity * 1.5);

        readName{capacity, 1} = [];
        readLength(capacity, 1) = uint32(0);
        meanPhredQ(capacity, 1) = 0;
        orientation{capacity, 1} = [];
        barcode{capacity, 1} = [];
        numCassettes(capacity, 1) = uint8(0);
        cassetteSeedSupport{capacity, 1} = [];
        minCassetteSeedHits(capacity, 1) = uint8(0);
        totalCassetteSeedHits(capacity, 1) = uint16(0);
        extraCassetteCandidates(capacity, 1) = uint8(0);
        loxCount(capacity, 1) = uint8(0);
        loxSeedSupport{capacity, 1} = [];
        expectedCassettesByLength(capacity, 1) = int8(-1);
        lengthResidual(capacity, 1) = int16(0);
        status{capacity, 1} = [];

        fprintf('Expanded result storage from %d to %d reads.\n', oldCapacity, capacity);
    end

    seq = upper(strtrim(seq));
    qual = strtrim(qual);

    call = decodeOneRead(seq, cassetteDB, loxDB, params);

    if ~isempty(header) && header(1) == '@'
        header = header(2:end);
    end

    readName{readIndex} = header;
    readLength(readIndex) = uint32(numel(seq));

    if isempty(qual)
        meanPhredQ(readIndex) = NaN;
    else
        meanPhredQ(readIndex) = mean(double(qual) - 33);
    end

    orientation{readIndex} = call.orientation;
    barcode{readIndex} = call.barcode;
    numCassettes(readIndex) = uint8(call.numCassettes);
    cassetteSeedSupport{readIndex} = vectorToCommaText(call.cassetteSeedSupport);
    minCassetteSeedHits(readIndex) = uint8(call.minCassetteSeedHits);
    totalCassetteSeedHits(readIndex) = uint16(call.totalCassetteSeedHits);
    extraCassetteCandidates(readIndex) = uint8(call.extraCassetteCandidates);
    loxCount(readIndex) = uint8(call.loxCount);
    loxSeedSupport{readIndex} = vectorToCommaText(call.loxSeedSupport);
    expectedCassettesByLength(readIndex) = int8(call.expectedCassettesByLength);
    lengthResidual(readIndex) = int16(call.lengthResidual);
    status{readIndex} = call.status;

    if params.ProgressEveryNReads > 0 && mod(readIndex, params.ProgressEveryNReads) == 0
        fprintf('Processed %d reads...\n', readIndex);
    end
end

%% Trim preallocation and create result table
keep = 1:readIndex;
readCalls = table( ...
    readName(keep), ...
    double(readLength(keep)), ...
    meanPhredQ(keep), ...
    orientation(keep), ...
    barcode(keep), ...
    double(numCassettes(keep)), ...
    cassetteSeedSupport(keep), ...
    double(minCassetteSeedHits(keep)), ...
    double(totalCassetteSeedHits(keep)), ...
    double(extraCassetteCandidates(keep)), ...
    double(loxCount(keep)), ...
    loxSeedSupport(keep), ...
    double(expectedCassettesByLength(keep)), ...
    double(lengthResidual(keep)), ...
    status(keep), ...
    'VariableNames', { ...
        'ReadName', 'ReadLength', 'MeanPhredQ', 'Orientation', 'Barcode', ...
        'NumCassettes', 'CassetteSeedSupport', 'MinCassetteSeedHits', ...
        'TotalCassetteSeedHits', 'ExtraCassetteCandidates', 'LoxCount', ...
        'LoxSeedSupport', 'ExpectedCassettesByLength', 'LengthResidual', 'Status'});

%% Barcode summary
calledMask = ~cellfun('isempty', readCalls.Barcode);
passMask = strcmp(readCalls.Status, 'PASS') | strcmp(readCalls.Status, 'PASS_ZERO');

if any(calledMask)
    calledBarcodes = readCalls.Barcode(calledMask);
    [uniqueBarcodes, ~, groupIndex] = unique(calledBarcodes);

    countAll = accumarray(groupIndex, 1, [numel(uniqueBarcodes), 1], @sum, 0);
    countPass = accumarray(groupIndex, double(passMask(calledMask)), ...
        [numel(uniqueBarcodes), 1], @sum, 0);
    medianReadLength = accumarray(groupIndex, readCalls.ReadLength(calledMask), ...
        [numel(uniqueBarcodes), 1], @median, NaN);

    totalPass = sum(countPass);
    if totalPass > 0
        fractionOfPassReads = countPass ./ totalPass;
    else
        fractionOfPassReads = zeros(size(countPass));
    end

    barcodeSummary = table(uniqueBarcodes, countAll, countPass, ...
        fractionOfPassReads, medianReadLength, ...
        'VariableNames', {'Barcode', 'CountAllCalls', 'CountPass', ...
        'FractionOfPassReads', 'MedianReadLength'});

    [~, summaryOrder] = sortrows([countPass, countAll], [-1, -2]);
    barcodeSummary = barcodeSummary(summaryOrder, :);
else
    barcodeSummary = table(cell(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), ...
        'VariableNames', {'Barcode', 'CountAllCalls', 'CountPass', ...
        'FractionOfPassReads', 'MedianReadLength'});
end

%% Write output
readCsv = [outputPrefix '_read_calls.csv'];
summaryCsv = [outputPrefix '_barcode_summary.csv'];
matFile = [outputPrefix '_decoder_results.mat'];

writetable(readCalls, readCsv);
writetable(barcodeSummary, summaryCsv);
save(matFile, 'readCalls', 'barcodeSummary', 'params', 'cassettes', 'loxP', '-v7.3');

fprintf('\nFinished: %d reads processed.\n', readIndex);
fprintf('High-confidence reads: %d\n', sum(passMask));
fprintf('Read-level calls: %s\n', readCsv);
fprintf('Barcode summary: %s\n', summaryCsv);
fprintf('MATLAB results: %s\n', matFile);

end


function call = decodeOneRead(seq, cassetteDB, loxDB, params)
% Decode cassette-specific seeds in both orientations.
[candidatesPlus, candidatesMinus] = findCassetteCandidates(seq, cassetteDB, params);

[selectedPlus, scorePlus] = bestMonotonicSubset(candidatesPlus, +1);
[selectedMinus, scoreMinus] = bestMonotonicSubset(candidatesMinus, -1);

call.orientation = '?';
call.barcode = '';
call.numCassettes = 0;
call.cassetteSeedSupport = [];
call.minCassetteSeedHits = 0;
call.totalCassetteSeedHits = 0;
call.extraCassetteCandidates = 0;
call.loxCount = 0;
call.loxSeedSupport = [];
call.expectedCassettesByLength = -1;
call.lengthResidual = 0;
call.status = 'UNRESOLVED';

% Length-based expected cassette number.
readLen = numel(seq);
expectedN = round((readLen - params.ZeroCassetteReadLength) / params.CassetteLengthIncrement);
predictedLen = params.ZeroCassetteReadLength + expectedN * params.CassetteLengthIncrement;
residual = readLen - predictedLen;
lengthSeriesValid = expectedN >= 0 && expectedN <= 9 && ...
    abs(residual) <= params.ReadLengthTolerance;

if lengthSeriesValid
    call.expectedCassettesByLength = expectedN;
end
call.lengthResidual = residual;

% Select orientation. Exact ties with cassette evidence are treated as ambiguous.
if scorePlus > scoreMinus
    chosen = selectedPlus;
    allChosenOrientationCandidates = candidatesPlus;
    call.orientation = '+';
    orientedSeq = seq;
elseif scoreMinus > scorePlus
    chosen = selectedMinus;
    allChosenOrientationCandidates = candidatesMinus;
    call.orientation = '-';
    orientedSeq = reverseComplementDNA(seq);
elseif scorePlus > 0 && scoreMinus > 0
    % Use an orientation-specific loxP core only as a tie-breaker.
    forwardCore = loxDB.forwardCore;
    reverseCore = loxDB.reverseCore;
    nForwardCore = numel(strfind(seq, forwardCore)); %#ok<STREMP>
    nReverseCore = numel(strfind(seq, reverseCore)); %#ok<STREMP>

    if nForwardCore > nReverseCore
        chosen = selectedPlus;
        allChosenOrientationCandidates = candidatesPlus;
        call.orientation = '+';
        orientedSeq = seq;
    elseif nReverseCore > nForwardCore
        chosen = selectedMinus;
        allChosenOrientationCandidates = candidatesMinus;
        call.orientation = '-';
        orientedSeq = reverseComplementDNA(seq);
    else
        call.status = 'ORIENTATION_AMBIGUOUS';
        return;
    end
else
    chosen = struct('id', {}, 'start', {}, 'support', {}, 'spread', {});
    allChosenOrientationCandidates = chosen;
    orientedSeq = seq;
end

% Barcode 0 has no cassette seed. Use length plus loxP evidence.
if isempty(chosen)
    if lengthSeriesValid && expectedN == 0
        [loxStartsPlus, loxSupportPlus] = findLoxSites(seq, loxDB, params);
        rcSeq = reverseComplementDNA(seq);
        [loxStartsMinus, loxSupportMinus] = findLoxSites(rcSeq, loxDB, params);

        scoreLoxPlus = sum(loxSupportPlus);
        scoreLoxMinus = sum(loxSupportMinus);

        if scoreLoxMinus > scoreLoxPlus
            call.orientation = '-';
            call.loxCount = numel(loxStartsMinus);
            call.loxSeedSupport = loxSupportMinus;
        else
            call.orientation = '+';
            call.loxCount = numel(loxStartsPlus);
            call.loxSeedSupport = loxSupportPlus;
        end

        call.barcode = '0';
        call.numCassettes = 0;

        if call.loxCount == 1
            call.status = 'PASS_ZERO';
        else
            call.status = 'ZERO_LENGTH_ONLY';
        end
    end
    return;
end

% Sort selected candidates by their physical order in the oriented sequence.
[~, order] = sort([chosen.start]);
chosen = chosen(order);

idsInReadOrder = [chosen.id];
supportInReadOrder = [chosen.support];

% Normalize barcode and its support values to 1 -> 9 orientation.
[idsNormalized, normalizedOrder] = sort(idsInReadOrder);
supportNormalized = supportInReadOrder(normalizedOrder);
call.barcode = sprintf('%d', idsNormalized);
call.numCassettes = numel(idsNormalized);
call.cassetteSeedSupport = supportNormalized;
call.minCassetteSeedHits = min(supportNormalized);
call.totalCassetteSeedHits = sum(supportNormalized);

% Count only additional strong candidates that were excluded because they
% violate monotonic cassette order. Single-seed noise does not trigger this QC.
allStrongMask = [allChosenOrientationCandidates.support] >= params.MinCassetteSeedHits;
allStrongIds = [allChosenOrientationCandidates(allStrongMask).id];
selectedIds = [chosen.id];
call.extraCassetteCandidates = sum(~ismember(allStrongIds, selectedIds));

% loxP detection is done after orienting the read to the forward Polytope direction.
[loxStarts, loxSupport] = findLoxSites(orientedSeq, loxDB, params); %#ok<ASGLU>
call.loxCount = numel(loxStarts);
call.loxSeedSupport = loxSupport;

strongSeedCall = call.minCassetteSeedHits >= params.MinCassetteSeedHits;
orderOK = call.extraCassetteCandidates == 0;
lengthOK = lengthSeriesValid && expectedN == call.numCassettes;
loxOK = call.loxCount == call.numCassettes + 1;

if strongSeedCall && orderOK && lengthOK && loxOK
    call.status = 'PASS';
elseif ~strongSeedCall
    call.status = 'LOW_SEED_SUPPORT';
elseif ~orderOK
    call.status = 'ORDER_CONFLICT';
elseif ~lengthOK && ~loxOK
    call.status = 'LENGTH_AND_LOX_MISMATCH';
elseif ~lengthOK
    call.status = 'LENGTH_MISMATCH';
else
    call.status = 'LOX_MISMATCH';
end

end


function [candidatesPlus, candidatesMinus] = findCassetteCandidates(seq, db, params)
% Locate all exact cassette-specific seed matches in one regexp pass.
[hitPositions, ~, ~, hitStrings] = regexp(seq, db.pattern);

hitId = [];
hitOrientation = [];
hitSeedId = [];
hitEstimatedStart = [];

for i = 1:numel(hitPositions)
    dbIndex = db.lookup(hitStrings{i});
    hitId(end+1) = db.id(dbIndex); %#ok<AGROW>
    hitOrientation(end+1) = db.orientation(dbIndex); %#ok<AGROW>
    hitSeedId(end+1) = db.seedId(dbIndex); %#ok<AGROW>
    hitEstimatedStart(end+1) = hitPositions(i) - db.orientedOffset(dbIndex) + 1; %#ok<AGROW>
end

candidatesPlus = struct('id', {}, 'start', {}, 'support', {}, 'spread', {});
candidatesMinus = struct('id', {}, 'start', {}, 'support', {}, 'spread', {});

for orientationValue = [1, -1]
    for cassetteId = 1:9
        mask = hitId == cassetteId & hitOrientation == orientationValue;
        if ~any(mask)
            continue;
        end

        [bestStart, support, spread] = bestSeedCluster( ...
            hitEstimatedStart(mask), hitSeedId(mask), params.CassetteStartTolerance);

        if support < 1
            continue;
        end

        newCandidate.id = cassetteId;
        newCandidate.start = bestStart;
        newCandidate.support = support;
        newCandidate.spread = spread;

        if orientationValue == 1
            candidatesPlus(end+1) = newCandidate; %#ok<AGROW>
        else
            candidatesMinus(end+1) = newCandidate; %#ok<AGROW>
        end
    end
end

end


function [selected, totalScore] = bestMonotonicSubset(candidates, orientationValue)
% Maximum-weight monotonic cassette subset.
% Forward orientation requires increasing cassette IDs with read position.
% Reverse orientation requires decreasing cassette IDs with read position.

selected = struct('id', {}, 'start', {}, 'support', {}, 'spread', {});
totalScore = 0;

if isempty(candidates)
    return;
end

[~, order] = sort([candidates.start]);
c = candidates(order);
n = numel(c);

weights = [c.support] - 0.02 .* [c.spread];
dp = weights;
previous = zeros(1, n);

for i = 1:n
    for j = 1:(i-1)
        if orientationValue == 1
            orderAllowed = c(j).id < c(i).id;
        else
            orderAllowed = c(j).id > c(i).id;
        end

        if orderAllowed && dp(j) + weights(i) > dp(i)
            dp(i) = dp(j) + weights(i);
            previous(i) = j;
        end
    end
end

[totalScore, endIndex] = max(dp);
path = [];
while endIndex > 0
    path = [endIndex path]; %#ok<AGROW>
    endIndex = previous(endIndex);
end
selected = c(path);

end


function [bestStart, bestSupport, bestSpread] = bestSeedCluster(estimatedStarts, seedIds, tolerance)
% Select the start-position cluster supported by the largest number of
% independent seeds. This tolerates small indels between seeds.

estimatedStarts = double(estimatedStarts(:));
seedIds = double(seedIds(:));

bestSupport = 0;
bestSpread = Inf;
bestMask = false(size(estimatedStarts));

for i = 1:numel(estimatedStarts)
    mask = abs(estimatedStarts - estimatedStarts(i)) <= tolerance;
    support = numel(unique(seedIds(mask)));
    spread = max(estimatedStarts(mask)) - min(estimatedStarts(mask));

    if support > bestSupport || (support == bestSupport && spread < bestSpread)
        bestSupport = support;
        bestSpread = spread;
        bestMask = mask;
    end
end

if bestSupport == 0
    bestStart = NaN;
    bestSpread = NaN;
    return;
end

% Retain one estimated start per independent seed, nearest to the cluster median.
clusterMedian = median(estimatedStarts(bestMask));
uniqueSeeds = unique(seedIds(bestMask));
representativeStarts = zeros(numel(uniqueSeeds), 1);

for i = 1:numel(uniqueSeeds)
    candidateIndices = find(bestMask & seedIds == uniqueSeeds(i));
    [~, nearestIndex] = min(abs(estimatedStarts(candidateIndices) - clusterMedian));
    representativeStarts(i) = estimatedStarts(candidateIndices(nearestIndex));
end

bestStart = median(representativeStarts);
bestSpread = max(representativeStarts) - min(representativeStarts);
bestSupport = numel(representativeStarts);

end


function [siteStarts, siteSupport] = findLoxSites(seq, db, params)
% Find loxP sites by combining four independent exact loxP seeds.

estimatedStarts = [];
seedIds = [];

for seedId = 1:numel(db.sequences)
    positions = strfind(seq, db.sequences{seedId}); %#ok<STREMP>
    if isempty(positions)
        continue;
    end

    estimatedStarts = [estimatedStarts, positions - db.offsets(seedId) + 1]; %#ok<AGROW>
    seedIds = [seedIds, repmat(seedId, 1, numel(positions))]; %#ok<AGROW>
end

siteStarts = [];
siteSupport = [];

if isempty(estimatedStarts)
    return;
end

[estimatedStarts, order] = sort(estimatedStarts);
seedIds = seedIds(order);
used = false(size(estimatedStarts));

while any(~used)
    available = find(~used);
    bestSupport = 0;
    bestSpread = Inf;
    bestMask = false(size(used));

    for i = available
        mask = ~used & abs(estimatedStarts - estimatedStarts(i)) <= params.LoxStartTolerance;
        support = numel(unique(seedIds(mask)));
        spread = max(estimatedStarts(mask)) - min(estimatedStarts(mask));

        if support > bestSupport || (support == bestSupport && spread < bestSpread)
            bestSupport = support;
            bestSpread = spread;
            bestMask = mask;
        end
    end

    if bestSupport >= params.MinLoxSeedHits
        clusterMedian = median(estimatedStarts(bestMask));
        uniqueSeeds = unique(seedIds(bestMask));
        representativeStarts = zeros(numel(uniqueSeeds), 1);

        for i = 1:numel(uniqueSeeds)
            candidateIndices = find(bestMask & seedIds == uniqueSeeds(i));
            [~, nearestIndex] = min(abs(estimatedStarts(candidateIndices) - clusterMedian));
            representativeStarts(i) = estimatedStarts(candidateIndices(nearestIndex));
        end

        siteStarts(end+1) = median(representativeStarts); %#ok<AGROW>
        siteSupport(end+1) = numel(representativeStarts); %#ok<AGROW>
    end

    used(bestMask) = true;
end

[siteStarts, order] = sort(siteStarts);
siteSupport = siteSupport(order);

end


function db = buildCassetteSeedDatabase(cassettes, seedLength)
% Four non-overlapping, cassette-specific 19-mers per cassette.
% Offsets are 1-based positions within each 179-bp cassette.

seedOffsets = { ...
    [16, 59, 103, 146], ... % cassette 1
    [16, 59, 84, 103],  ... % cassette 2
    [31, 59, 103, 143], ... % cassette 3
    [16, 59, 103, 131], ... % cassette 4
    [27, 59, 103, 146], ... % cassette 5
    [16, 59, 84, 103],  ... % cassette 6
    [31, 59, 103, 146], ... % cassette 7
    [16, 59, 103, 134], ... % cassette 8
    [27, 59, 103, 146]  ... % cassette 9
    };

seedStrings = {};
id = [];
orientation = [];
seedId = [];
orientedOffset = [];

for cassetteId = 1:9
    cassette = cassettes{cassetteId};
    cassetteLength = numel(cassette);

    for localSeedId = 1:numel(seedOffsets{cassetteId})
        offset = seedOffsets{cassetteId}(localSeedId);
        forwardSeed = cassette(offset:(offset + seedLength - 1));
        reverseSeed = reverseComplementDNA(forwardSeed);

        seedStrings{end+1} = forwardSeed; %#ok<AGROW>
        id(end+1) = cassetteId; %#ok<AGROW>
        orientation(end+1) = 1; %#ok<AGROW>
        seedId(end+1) = localSeedId; %#ok<AGROW>
        orientedOffset(end+1) = offset; %#ok<AGROW>

        seedStrings{end+1} = reverseSeed; %#ok<AGROW>
        id(end+1) = cassetteId; %#ok<AGROW>
        orientation(end+1) = -1; %#ok<AGROW>
        seedId(end+1) = localSeedId; %#ok<AGROW>
        orientedOffset(end+1) = cassetteLength - offset - seedLength + 2; %#ok<AGROW>
    end
end

if numel(unique(seedStrings)) ~= numel(seedStrings)
    error('Cassette seed collision detected. Increase seed length or change seed offsets.');
end

db.sequences = seedStrings;
db.id = id;
db.orientation = orientation;
db.seedId = seedId;
db.orientedOffset = orientedOffset;
db.lookup = containers.Map(seedStrings, 1:numel(seedStrings));
db.pattern = ['(?:' strjoin(seedStrings, '|') ')'];

end


function db = buildLoxSeedDatabase(loxP, seedLength)
% Four partially overlapping seeds span the complete 34-bp loxP sequence.
% Exact seed combinations tolerate isolated substitutions and small indels.

offsets = [1, 9, 17, 25];
sequences = cell(size(offsets));

for i = 1:numel(offsets)
    sequences{i} = loxP(offsets(i):(offsets(i) + seedLength - 1));
end

db.offsets = offsets;
db.sequences = sequences;

% The asymmetric spacer distinguishes forward from reverse loxP orientation.
db.forwardCore = loxP(9:26);
reverseLoxP = reverseComplementDNA(loxP);
db.reverseCore = reverseLoxP(9:26);

end


function [cassettes, loxP] = polytopeReferences()
% References supplied by the user. All sequences are converted to uppercase.

cassettes = cell(9,1);

cassettes{1} = upper(['ccGGAGCAGAGGCGGCTGCCGCCAAAGAAGCGGCAGCTGCCAAGGAAGCTGCTGCAGCAAAGGCT' ...
    'gattataaggacgatgacgataaagactacaaagatgatgatgacaag' ...
    'GCTGAGGCAGCAGCAGCCAAAGAAGCCGCGGCAGCCAAAGAGGCTGCAGCAGCCAAGGCAGGAGGA']);

cassettes{2} = upper(['ctGCTGAAGCAGCTGCCGCAAAGGAAGCAGCCGCTGCCAAGGAGGCCGCAGCCGCCAAGGCA' ...
    'TACCCTTATGATGTGCCCGATTATGCCTACCCATACGATGTTCCAGATTACGCT' ...
    'GCCGAGGCTGCTGCAGCAAAAGAGGCCGCTGCCGCAAAGGAAGCCGCCGCTGCAAAAGCCGGA']);

cassettes{3} = upper(['CCGGTGCAGAGGCTGCAGCAGCCAAGGAAGCAGCCGCAGCCAAGGCC' ...
    'GGTAAACCCATTCCAAATCCTCTGCTCGGCCTCGACAGCACGGGTAAGCCCATCCCCAACCCTCTCCTCGGTCTCGATTCCACG' ...
    'GCAGAGGCCGCAGCAGCCAAAGAGGCTGCCGCCGCAAAGGCCGGTGGA']);

cassettes{4} = upper(['ctGCTGAAGCAGCTGCAGCAAAAGAAGCAGCCGCAGCCAAAGAAGCAGCCGCTGCAAAGGCA' ...
    'ATGGCCAGCATGACTGGTGGACAGCAAATGGGTATGGCTTCCATGACCGGAGGTCAGCAAATGGGT' ...
    'GCCGAGGCCGCTGCCGCAAAGGAAGCCGCCGCTGCAAAAGCCGGTGGAAGC']);

cassettes{5} = upper(['CCGCAGAGGCTGCAGCAGCCAAGGAAGCAGCCGCAGCCAAGGCC' ...
    'TACACCGACATCGAGATGAACAGGCTGGGCAAGGGCTATACAGATATCGAAATGAATAGGCTGGGAAAGGGCGCA' ...
    'GAGGCAGCCGCAGCCAAAGAGGCTGCCGCCGCAAAGGAGGCAGCCGCGGCCAAAGCCGGT']);

cassettes{6} = upper(['ctGCTGAAGCAGCTGCCGCAAAAGAAGCTGCCGCCGCGAAGGAGGCCGCCGCAGCCAAGGCA' ...
    'GACACCTACAGGTACATCGATACATATAGATACATTGACACTTACAGGTATATAGCC' ...
    'GAGGCTGCTGCAGCAAAAGAGGCCGCTGCCGCAAAGGAAGCCGCCGCTGCAAAAGCCGGA']);

cassettes{7} = upper(['CCGGTGCAGAGGCTGCAGCAGCCAAGGAAGCAGCCGCAGCCAAGGCC' ...
    'GAGCAGAAGCTGATTTCCGAGGAAGACCTGTGCGAACAAAAGCTGATAAGCGAGGAAGATCTGTGT' ...
    'GCAGAGGCCGCCGCTGCCAAAGAGGCTGCCGCTGCAAAGGAGGCAGCCGCCGCCAAAGCCGGTGGA']);

cassettes{8} = upper(['ctGCTGAAGCTGCAGCCGCCAAGGAAGCAGCAGCTGCCAAGGCAAAGGAGACCGCCGCAGCCAAG' ...
    'TTCGAGAGGCAGCACATGGACAGCAAAGAGACAGCTGCCGCAAAGTTTGAAAGGCAGCATATGGATAGC' ...
    'GCCGAGGCTGCTGCAGCAAAAGAGGCCGCTGCCGCAAAGGCCGGA']);

cassettes{9} = upper(['CCGCAGAGGCTGCAGCAGCCAAGGAAGCAGCCGCAGCCAAGGCC' ...
    'CAACCTGAGCTGGCTCCAGAGGACCCCGAGGACTGCCAACCCGAACTCGCTCCAGAGGATCCTGAGGACTGT' ...
    'GCAGAGGCCGCAGCAGCCAAAGAAGCTGCCGCAGCCAAGGAGGCTGCCGCCGCAAAGGCCGGT']);

loxP = upper('ataacttcgtatagcatacattatacgaagttat');

for i = 1:9
    cassettes{i} = regexprep(cassettes{i}, '[^ACGT]', '');
    if numel(cassettes{i}) ~= 179
        error('Cassette %d has length %d instead of 179 bp.', i, numel(cassettes{i}));
    end
end

if numel(loxP) ~= 34
    error('loxP reference must be 34 bp.');
end

end


function rc = reverseComplementDNA(seq)
seq = upper(seq);
rc = seq;
rc(seq == 'A') = 'T';
rc(seq == 'T') = 'A';
rc(seq == 'C') = 'G';
rc(seq == 'G') = 'C';
rc(seq == 'N') = 'N';
rc = rc(end:-1:1);
end


function text = vectorToCommaText(values)
if isempty(values)
    text = '';
    return;
end
text = sprintf('%d,', values);
text(end) = [];
end
