%% Polytope: barcoding, post-induction growth and DBSCAN motility benchmark
% Default parameters reproduce the supplied original analysis configuration.
% See README.md for the model, output definitions and legacy label handling.
clearvars
moduleDir = fileparts(mfilename('fullpath'));
addpath(moduleDir, fullfile(moduleDir,'helpers'));

%% User-adjustable settings
motilityList = [0.25 0.5 0.75 1 1.25 1.5 1.75 2 2.5 3 3.5 4 4.5 5 6 7 8 9 10 11 12];
nRepeats = 5;
sigmaToPlot = [0.5 2 8]; % Set to [] to skip spatial scatter plots.
kNN = 4;                 % Fourth other neighbour; DBSCAN MinPts = 4.
legacySmallGroups = false; % false: exclude groups too small for elbow estimation.
quickMode = true;       % true: small end-to-end demonstration.
saveResults = false;      % true: save benchmark CSV and MAT files in results/.
inductionSeed = 42;
repeatSeedBase = 1000;
visualizationSeed = 1234;

inductionArgs = { ...
    'T_hours',24, 'dt',1.0, 'nFounders',500, ...
    'divRatePerHour',0.02, 'exciseRatePerHour',0.075, ...
    'exciseRateCV',0.4, 'domainSize',500, 'diffusionSigma',25, ...
    'meanCycleHours',16, 'cycleCV',0.35, 'refractoryHours',1.5, ...
    'rngSeed',inductionSeed};
postArgs = { ...
    'T_hours',72, 'dt',1.0, 'meanCycleHours',18, 'cycleCV',0.25, ...
    'divisionProbability',0.9, 'daughterSigma',18, ...
    'cohesionStrength',0.03, 'cohesionRadius',80, 'domainSize',500};
if quickMode
    motilityList = [0.5 2];
    nRepeats = 1;
    sigmaToPlot = [0.5 2];
    inductionArgs{2*find(strcmp(inductionArgs(1:2:end),'nFounders'))} = 30;
end
plotDomain = postArgs{2*find(strcmp(postArgs(1:2:end),'domainSize'))};

%% Stage 1: simulate barcoding during the induction window
out = simulatePolytopeExcisionSpatialTreeswTimer(inductionArgs{:});

%% Stage 2 and 3: simulate outgrowth and benchmark clone inference
motilityResults = table();


for mi = 1:numel(motilityList)

    motilitySigma = motilityList(mi);

    for rep = 1:nRepeats

        fprintf('\nRunning motilitySigma = %.2f, repeat %d/%d\n', ...
            motilitySigma, rep, nRepeats);

        out2 = simulatePostInductionStableGrowth2D(out,postArgs{:}, ...
            'motilitySigma',motilitySigma,'rngSeed',repeatSeedBase + rep);

        cells = out2.cells_post;

        keep = ...
            string(cells.barcode) ~= "0" & ...
            string(cells.barcode) ~= "123456789";

        cells = cells(keep,:);

        x  = cells.x;
        y  = cells.y;
        bc = string(cells.barcode);

        trueClone = double(cells.startClone);

        [inferredClone,knnSummary] = inferClonesElbowDBSCAN(cells,kNN,legacySmallGroups);

        valid = inferredClone ~= -1;

        trueValid = trueClone(valid);
        predValid = inferredClone(valid);

        ARI = adjustedRandIndex(trueValid, predValid);
        [precision, recall, F1] = pairwisePrecisionRecall(trueValid, predValid);
        meanPurity = clusterPurity(trueValid, predValid);
        meanFragmentation = cloneFragmentation(trueValid, predValid);

        resultRow = table(motilitySigma,rep,ARI,precision,recall,F1, ...
            meanPurity,meanFragmentation,mean(~valid),height(cells), ...
            numel(unique(bc)),numel(unique(trueClone)), ...
            median(knnSummary.epsElbow,'omitnan'), ...
            'VariableNames',{'motilitySigma','repeat','ARI','precision','recall', ...
            'F1','meanPurity','meanFragmentation','noiseFraction','nCells', ...
            'nBarcodes','nTrueClones','medianEpsilon'});
        motilityResults = [motilityResults;resultRow]; %#ok<AGROW>

    end
end

%% Optional export of benchmark results
if saveResults
    resultDir = fullfile(moduleDir,'results');
    if ~isfolder(resultDir), mkdir(resultDir); end
    mode = 'legacy';
    if ~legacySmallGroups, mode = 'excludeSmallGroups'; end
    writetable(motilityResults,fullfile(resultDir,['motilityBenchmark_',mode,'.csv']));
    save(fullfile(resultDir,['motilityBenchmark_',mode,'.mat']), ...
        'motilityResults','out','inductionArgs','postArgs','motilityList', ...
        'nRepeats','kNN','legacySmallGroups','repeatSeedBase','visualizationSeed','quickMode');
end

%% Summarize and plot
uMot = unique(motilityResults.motilitySigma);

ARImean = nan(numel(uMot),1);
ARIstd  = nan(numel(uMot),1);

precisionMean = nan(numel(uMot),1);
recallMean    = nan(numel(uMot),1);
noiseMean     = nan(numel(uMot),1);

for i = 1:numel(uMot)

    idx = motilityResults.motilitySigma == uMot(i);

    ARImean(i) = mean(motilityResults.ARI(idx),'omitnan');
    ARIstd(i)  = std(motilityResults.ARI(idx),'omitnan');

    precisionMean(i) = mean(motilityResults.precision(idx),'omitnan');
    recallMean(i)    = mean(motilityResults.recall(idx),'omitnan');
    noiseMean(i)     = mean(motilityResults.noiseFraction(idx),'omitnan');

end

figure;
errorbar(uMot, ARImean, ARIstd, '-o', 'LineWidth', 1.5);
xlabel('motilitySigma');
ylabel('ARI');
title('Effect of post-induction motility on DBSCAN clone recovery');
ylim([0 1]);
grid on;

figure;
plot(uMot, precisionMean, '-o', 'LineWidth', 1.5);
hold on;
plot(uMot, recallMean, '-o', 'LineWidth', 1.5);
plot(uMot, noiseMean, '-o', 'LineWidth', 1.5);
xlabel('motilitySigma');
ylabel('Metric');
legend({'Precision','Recall','Noise fraction'}, 'Location','best');
title('DBSCAN failure modes with increasing motility');
ylim([0 1]);
grid on;
hold off;

%% ========================================================================
% PLOT SCATTER - diverse 200-color palette
% ========================================================================


% ------------------------------------------------------------------------
% 200 diverse RGB colors
% -------------------------------------------------------------------------

diverse200 = [ ...
191  67  67
 38  83 191
116 191  10
191  57 175
 29 191 164
230 161  80
 92  46 230
 21 230  11
230  69 123
 34 157 230
157 166  58
138  33 166
  8 166  87
166  74  50
 25  37 166
124 209  73
209  42 154
 10 201 209
209 172  63
112  31 209
 67 191  94
191  38  74
 10 158 191
175 191  57
164  29 191
 80 230 112
230  46  84
 11 230 201
230 190  69
151  34 230
 58 166  92
166  33  59
  8 129 166
147 166  50
143  25 166
 73 209 102
209  42  72
 10 209 182
209 174  63
137  31 209
 67 191 123
191  38  58
 10 191 165
191 178  57
121  29 191
 80 230 151
230  46  62
 11 230 177
230 200  69
116  34 230
 58 166 116
166  33  49
  8 166 139
166 156  50
113  25 166
 73 209 139
209  42  56
 10 209 158
209 187  63
102  31 209
 67 191 151
191  38  42
 10 191 138
191 187  57
 91  29 191
 80 230 185
230  46  46
 11 230 153
230 211  69
 81  34 230
 58 166 140
166  38  33
  8 166 112
166 164  50
 82  25 166
 73 209 177
209  50  42
 10 209 134
209 199  63
 67  31 209
 67 191 180
191  54  38
 10 191 111
183 191  57
 61  29 191
 80 226 230
230  62  46
 11 230 129
230 221  69
 47  34 230
 58 166 165
166  54  33
  8 166  86
154 166  50
 52  25 166
 73 203 209
209  66  42
 10 209 110
230 230  69
 34  56 230
 58 142 166
166  70  33
  8 166  59
138 166  50
 25  28 166
 73 175 209
209  82  42
 10 209  86
218 209  63
 31  67 209
 58 118 166
166  86  33
  8 166  33
122 166  50
 25  59 166
 73 147 209
209  98  42
 10 209  62
201 209  63
 31  91 209
 58  94 166
166 102  33
  8 166  12
106 166  50
 25  89 166
 73 119 209
209 114  42
 10 209  38
185 209  63
 31 115 209
 58  70 166
166 118  33
 19 166   8
 90 166  50
 25 119 166
 73  91 209
209 130  42
 10 209  14
169 209  63
 31 139 209
 70  58 166
166 134  33
 43 166   8
 74 166  50
 25 149 166
 83  73 209
209 146  42
 31 209  10
153 209  63
 31 163 209
 94  58 166
166 150  33
 67 166   8
 58 166  50
 25 166 153
111  73 209
209 162  42
 55 209  10
137 209  63
 31 187 209
118  58 166
166 166  33
 91 166   8
 50 166  58
 25 166 123
139  73 209
209 178  42
 79 209  10
121 209  63
 31 209 207
142  58 166
150 166  33
115 166   8
 50 166  74
 25 166  93
167  73 209
209 194  42
103 209  10
105 209  63
 31 209 183
166  58 166
134 166  33
139 166   8
 50 166  90
 25 166  63
195  73 209
209 209  42
127 209  10
 89 209  63
 31 209 159
166  58 142
118 166  33
163 166   8
 50 166 106
 25 166  33
209  73 195
194 209  42
151 209  10
 73 209  63
 31 209 135
166  58 118
102 166  33
166 145   8
 50 166 122
 25 166  25
209  73 167
178 209  42
175 209  10
 63 209  69
 31 209 111 ];

diverse200 = diverse200 / 255;

% Shuffle palette reproducibly so neighboring IDs do not get similar colors
rng(123);
diverse200 = diverse200(randperm(size(diverse200,1)),:);

% Plot appearance
backgroundColor = [0.95 0.95 0.96];
noiseColor      = [0 0 0];
markerSize      = 18;


% ========================================================================
% LOOP OVER MOTILITY VALUES
% ========================================================================

for si = 1:numel(sigmaToPlot)

    motilitySigma = sigmaToPlot(si);

    fprintf('\nGenerating visualization for motilitySigma = %.2f\n', ...
        motilitySigma);

    % --------------------------------------------------------------------
    % Post-induction simulation
    % ---------------------------------------------------------------------

    out2 = simulatePostInductionStableGrowth2D(out,postArgs{:}, ...
        'motilitySigma',motilitySigma,'rngSeed',visualizationSeed);

    cells = out2.cells_post;

    keep = ...
        string(cells.barcode) ~= "0" & ...
        string(cells.barcode) ~= "123456789";

    cells = cells(keep,:);

    x  = cells.x;
    y  = cells.y;
    bc = string(cells.barcode);

    trueClone = double(cells.startClone);


    % Infer spatial clusters separately for each observed barcode.
    [inferredClone,knnSummary] = inferClonesElbowDBSCAN(cells,kNN,legacySmallGroups);

    % ====================================================================
    % METRICS
    % =====================================================================

    valid = inferredClone ~= -1;

    trueValid = trueClone(valid);
    predValid = inferredClone(valid);

    ARI = adjustedRandIndex(trueValid, predValid);

    fprintf('ARI = %.3f\n', ARI);
    fprintf('Noise fraction = %.3f\n', mean(~valid));


    % ====================================================================
    % 1. OBSERVED BARCODES
    % =====================================================================

    figure('Color','w');
    hold on;

    barcodeIDs = unique(bc);

    for i = 1:numel(barcodeIDs)

        idx = bc == barcodeIDs(i);

        % Cycle palette if >200 categories
        colorIdx = mod(i-1,size(diverse200,1)) + 1;

        scatter( ...
            x(idx), ...
            y(idx), ...
            markerSize, ...
            diverse200(colorIdx,:), ...
            'filled');

    end

    ax = gca;
    ax.Color = backgroundColor;

    axis equal;
    xlim([0 plotDomain]);
    ylim([0 plotDomain]);

    box on;
    grid minor;

    xlabel('x');
    ylabel('y');

    title(sprintf( ...
        'Observed barcodes | motilitySigma = %.1f', ...
        motilitySigma));

    hold off;


    % ====================================================================
    % 2. GROUND-TRUTH CLONES
    % =====================================================================

    figure('Color','w');
    hold on;

    trueCloneIDs = unique(trueClone);

    for i = 1:numel(trueCloneIDs)

        idx = trueClone == trueCloneIDs(i);

        colorIdx = mod(i-1,size(diverse200,1)) + 1;

        scatter( ...
            x(idx), ...
            y(idx), ...
            markerSize, ...
            diverse200(colorIdx,:), ...
            'filled');

    end

    ax = gca;
    ax.Color = backgroundColor;

    axis equal;
    xlim([0 plotDomain]);
    ylim([0 plotDomain]);

    box on;
    grid minor;

    xlabel('x');
    ylabel('y');

    title(sprintf( ...
        'Ground truth clones | motilitySigma = %.1f', ...
        motilitySigma));

    hold off;


    % ====================================================================
    % 3. DBSCAN-INFERRED CLONES
    % =====================================================================

    figure('Color','w');
    hold on;

    inferredCloneIDs = unique(inferredClone);

    % Exclude noise from colored cluster list
    inferredCloneIDs(inferredCloneIDs == -1) = [];

    for i = 1:numel(inferredCloneIDs)

        idx = inferredClone == inferredCloneIDs(i);

        colorIdx = mod(i-1,size(diverse200,1)) + 1;

        scatter( ...
            x(idx), ...
            y(idx), ...
            markerSize, ...
            diverse200(colorIdx,:), ...
            'filled');

    end

    % Plot DBSCAN noise in black
    idxNoise = inferredClone == -1;

    if any(idxNoise)

        scatter( ...
            x(idxNoise), ...
            y(idxNoise), ...
            markerSize * 0.7, ...
            noiseColor, ...
            'filled');

    end

    ax = gca;
    ax.Color = backgroundColor;

    axis equal;
    xlim([0 plotDomain]);
    ylim([0 plotDomain]);

    box on;
    grid minor;

    xlabel('x');
    ylabel('y');

    title(sprintf( ...
        'DBSCAN inferred clones | motilitySigma = %.1f | ARI = %.3f', ...
        motilitySigma, ARI));

    hold off;

end