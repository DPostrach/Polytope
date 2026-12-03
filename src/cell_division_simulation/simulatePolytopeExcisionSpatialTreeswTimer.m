function out = simulatePolytopeExcisionSpatialTreeswTimer(varargin)
% SIMULATEPOLYTOPEEXCISIONSPATIALTREESWTIMER
% Excision-only Polytope model (9 cassettes → 512 states).
% Simulates a CreERT2 window with Poisson excisions per step, spatial diffusion,
% AND a biologically realistic cell cycle with age & refractory-like timing.
% Division occurs only when a cell is BOTH "cycle-eligible" AND passes a
% per-hour division-competence gate set by divRatePerHour.
% Records a full lineage tree per founder.
%
% OUTPUT (struct 'out'):
%   .cells       - table of terminal (snapshot) cells: founder, barcode, x, y
%   .summary     - table with key metrics incl. fraction of convergent barcodes
%   .convergent  - table(barcode, n_founders, mean_pairwise_center_distance)
%   .nodes       - table of ALL lineage nodes:
%                  NodeID, ParentID, Founder, Birth, Final, BarcodeBirth, BarcodeFinal, x, y
%   .edges       - table of edges: ParentID, ChildID, Founder
%   .params      - parameters used
%
% Example:
%   out = simulatePolytopeExcisionSpatialTreeswTimer('T_hours',36,'nFounders',300,...
%         'exciseRatePerHour',0.075,'exciseRateCV',0.4,...
%         'meanCycleHours',16,'cycleCV',0.35,'divRatePerHour',0.03);
%   out.summary

%% Parameters
p = inputParser;
addParameter(p,'T_hours',24);
addParameter(p,'dt',1.0);
addParameter(p,'nFounders',300);

% --- Division competence: per-hour probability an eligible cell divides
addParameter(p,'divRatePerHour',0.03);     % fraction of eligible cells per hour

% --- Excision parameters
addParameter(p,'exciseRatePerHour',0.075);  % mean excision count per hour (Poisson)
addParameter(p,'exciseRateCV',0.4);        % cell-to-cell heterogeneity (lognormal CV)

% --- Spatial domain
addParameter(p,'domainSize',500);
addParameter(p,'diffusionSigma',25);

% --- Cell-cycle parameters (age-based)
addParameter(p,'meanCycleHours',16);       % mean cell-cycle duration (includes refractory)
addParameter(p,'cycleCV',0.35);            % CV of cell-cycle duration
addParameter(p,'refractoryHours',1.5);     % conceptual refractory (folded into cycle)
addParameter(p,'initAgeMode','uniform');   % 'uniform' | 'zero'

% --- Simulation safety / reproducibility
addParameter(p,'maxNodes',250000);         % safety stop to preserve tree integrity
addParameter(p,'rngSeed',42);
parse(p,varargin{:});
P = p.Results;
rng(P.rngSeed);

nSteps          = max(1, round(P.T_hours / P.dt));
lambdaBase      = P.exciseRatePerHour * P.dt;
probDivPerStep  = max(0, min(1, P.divRatePerHour * P.dt));  % clamp to [0,1]

%% --- Node storage (lineage) ---
% Each active cell corresponds to a node; division creates a new node (child).
initBC = "123456789";
Ncap   = P.maxNodes;  % hard cap to avoid memory blow-up

nodes_NodeID    = zeros(Ncap,1,'uint32');
nodes_ParentID  = zeros(Ncap,1,'int32');   % -1 for founders
nodes_Founder   = zeros(Ncap,1,'uint32');
nodes_Birth     = zeros(Ncap,1,'uint32');  % time step born
nodes_Final     = zeros(Ncap,1,'uint32');  % last time seen
nodes_x         = zeros(Ncap,1);
nodes_y         = zeros(Ncap,1);
nodes_barBirth  = strings(Ncap,1);         % barcode at node birth (inherited)
nodes_barFinal  = strings(Ncap,1);         % barcode at end (snapshot)

% Per-node dynamic state for the active population
active_bar     = repmat(initBC, P.nFounders, 1);
active_x       = rand(P.nFounders,1)*P.domainSize;
active_y       = rand(P.nFounders,1)*P.domainSize;
active_nodeID  = (1:P.nFounders)';         % mapping: which node this active cell corresponds to
active_founder = (1:P.nFounders)';         % constant per lineage

% Rate heterogeneity for excision (lognormal with mean 1)
rateMul = ones(P.nFounders,1);
if P.exciseRateCV > 0
    sigma2 = log(1 + P.exciseRateCV^2);
    mu = -0.5 * sigma2;
    rateMul = exp(mu + sqrt(sigma2)*randn(P.nFounders,1));
end
active_rateMul = rateMul;

% --- Cell-cycle state (age & target cycle length)
active_ageHours   = zeros(P.nFounders,1);
active_cycleHours = sample_cycle(P.nFounders, P.meanCycleHours, P.cycleCV);

switch lower(P.initAgeMode)
    case 'uniform'
        % Start at random age in [0, cycle); avoids initial synchrony
        u = rand(P.nFounders,1);
        active_ageHours = u .* active_cycleHours;
    case 'zero'
        active_ageHours(:) = 0;
    otherwise
        warning('Unknown initAgeMode="%s". Using "uniform".', P.initAgeMode);
        u = rand(P.nFounders,1);
        active_ageHours = u .* active_cycleHours;
end

% Initialize founders as nodes
for i = 1:P.nFounders
    nodes_NodeID(i)    = i;
    nodes_ParentID(i)  = -1;
    nodes_Founder(i)   = i;
    nodes_Birth(i)     = 0;
    nodes_Final(i)     = 0;
    nodes_x(i)         = active_x(i);
    nodes_y(i)         = active_y(i);
    nodes_barBirth(i)  = active_bar(i);   % '123456789'
    nodes_barFinal(i)  = active_bar(i);
end
nextNode = P.nFounders + 1;

%% --- Simulation over time ---
for t = 1:nSteps
    nAct = numel(active_nodeID);
    if nextNode + nAct > Ncap
        warning('Node cap reached; stopping early at step %d to preserve tree integrity.', t);
        break
    end

    % --- Age accumulation ---
    active_ageHours = active_ageHours + P.dt;

    % --- Excision events (Poisson per step; may be zero) ---
    lamVec = lambdaBase * active_rateMul;
    nExc   = poissrnd(lamVec);
    for r = 1:nAct
        c = nExc(r);
        if c == 0, continue; end
        bc = active_bar(r);
        for e = 1:c
            bc = excise_once(bc);
            if bc == "0", break; end
        end
        active_bar(r) = bc;
    end

    % --- Division: requires eligibility AND competence ---
    eligible = active_ageHours >= active_cycleHours;               % finished cycle
    doDiv    = eligible & (rand(nAct,1) < probDivPerStep);         % competence gate

    if any(doDiv)
        idx = find(doDiv);
        nd  = numel(idx);
        childIDs = (nextNode:nextNode+nd-1)';
        nextNode = nextNode + nd;

        % Daughters inherit current state (birth barcode = parent's current)
        bcNew    = active_bar(idx);
        fNew     = active_founder(idx);
        rateNew  = active_rateMul(idx);
        xNew     = active_x(idx) + randn(nd,1)*P.diffusionSigma;
        yNew     = active_y(idx) + randn(nd,1)*P.diffusionSigma;
        xNew     = min(max(xNew,0), P.domainSize);
        yNew     = min(max(yNew,0), P.domainSize);

        % Create node rows for daughters (birth happens AFTER current excisions)
        nodes_NodeID(childIDs)    = childIDs;
        nodes_ParentID(childIDs)  = int32(active_nodeID(idx));
        nodes_Founder(childIDs)   = fNew;
        nodes_Birth(childIDs)     = t;             % birth time (post-excision)
        nodes_Final(childIDs)     = t;             % will be updated later
        nodes_x(childIDs)         = xNew;
        nodes_y(childIDs)         = yNew;
        nodes_barBirth(childIDs)  = bcNew;         % time-consistent labeling
        nodes_barFinal(childIDs)  = bcNew;

        % Add daughters to active population
        active_nodeID  = [active_nodeID; childIDs];
        active_founder = [active_founder; fNew];
        active_bar     = [active_bar; bcNew];
        active_x       = [active_x; xNew];
        active_y       = [active_y; yNew];
        active_rateMul = [active_rateMul; rateNew];

        % --- Reset & assign cycle timers
        active_ageHours(idx)          = 0;
        active_cycleHours(idx)        = sample_cycle(nd, P.meanCycleHours, P.cycleCV);

        daugAges   = zeros(nd,1);
        daugCycles = sample_cycle(nd, P.meanCycleHours, P.cycleCV);

        active_ageHours   = [active_ageHours;   daugAges];
        active_cycleHours = [active_cycleHours; daugCycles];
    end

    % --- Update "final time" and attributes for active cells ---
    nodes_Final(active_nodeID)    = t;
    nodes_barFinal(active_nodeID) = active_bar;
    nodes_x(active_nodeID)        = active_x;
    nodes_y(active_nodeID)        = active_y;

    if nextNode > Ncap
        warning('Node cap reached; breaking simulation.');
        break
    end
end

%% --- Assemble tables ---
used = nodes_NodeID > 0;
Nodes = table( ...
    nodes_NodeID(used), nodes_ParentID(used), nodes_Founder(used), ...
    nodes_Birth(used), nodes_Final(used), ...
    nodes_barBirth(used), nodes_barFinal(used), ...
    nodes_x(used), nodes_y(used), ...
    'VariableNames', {'NodeID','ParentID','Founder','Birth','Final', ...
                      'BarcodeBirth','BarcodeFinal','x','y'});

Edges = Nodes(Nodes.ParentID~=-1, {'ParentID','NodeID','Founder'});
Edges.Properties.VariableNames = {'ParentID','ChildID','Founder'};

%% --- Snapshot (terminal) cells ---
cells = table(active_founder, active_bar, active_x, active_y, ...
    'VariableNames', {'founder','barcode','x','y'});

%% --- Convergence metrics ---
[uniqBc,~,g]   = unique(cells.barcode);
nUnique        = numel(uniqBc);
F              = splitapply(@(z) numel(unique(z)), cells.founder, g);
nConvergent    = sum(F > 1);
fracConvergent = nConvergent / max(nUnique,1);
meanPerBarcode = height(cells) / max(nUnique,1);
nEmpty         = sum(cells.barcode == "0");
nFull          = sum(cells.barcode == "123456789");  % unrecombined

summary = table( ...
    ["Total cells (snapshot)"; 
     "Unique barcodes"; 
     "Convergent barcodes (>1 founder)"; 
     "Fraction convergent"; 
     "Mean cells per barcode"; 
     "Cells with empty code ('0')"; 
     "Cells with unrecombined code ('123456789')"], ...
    [height(cells); 
     nUnique; 
     nConvergent; 
     fracConvergent; 
     meanPerBarcode; 
     nEmpty; 
     nFull], ...
    'VariableNames', {'metric','value'});

% --- Audit: unrecombined among non-dividers vs all (type-safe) ---
% Identify founders that ever produced a daughter
if ~isempty(Nodes)
    nFoundersMax = double(max(Nodes.Founder));
else
    nFoundersMax = double(P.nFounders);
end
hadChildByFounder = false(nFoundersMax,1);

if ~isempty(Edges)
    % Harmonize types for ismember
    nodeIDs   = double(Nodes.NodeID);
    parentIDs = double(Edges.ParentID);
    hasChildMask = ismember(nodeIDs, parentIDs);

    % Founders that appear as parents (had ≥1 child edge)
    fWithChild = unique(double(Nodes.Founder(hasChildMask)));

    % Mark them in the boolean vector (indices must be double)
    hadChildByFounder(fWithChild) = true;
end

% Snapshot: mark non-dividers among terminal cells
isNonDivider = ~hadChildByFounder(double(cells.founder));

% Fractions among snapshot cells
frac_unrecombined_all  = mean(cells.barcode=="123456789");
frac_unrecombined_nond = mean((cells.barcode=="123456789") & isNonDivider);

summary = [summary;
    table("Unrecombined (all snapshot)",  double(frac_unrecombined_all),  'VariableNames',{'metric','value'});
    table("Unrecombined (non-dividers)", double(frac_unrecombined_nond), 'VariableNames',{'metric','value'})];

% Convergent barcodes: mean pairwise centroid distance (no pdist dependency)
convIdx = find(F > 1);
barcodeList = cell(numel(convIdx),1);
nF = zeros(numel(convIdx),1);
mpd = nan(numel(convIdx),1);
for i = 1:numel(convIdx)
    bc  = uniqBc{convIdx(i)};
    sub = cells(strcmp(cells.barcode, bc), :);
    fids = unique(sub.founder);
    nF(i) = numel(fids);
    centers = zeros(nF(i),2);
    for j = 1:nF(i)
        Sj = sub(sub.founder == fids(j), :);
        centers(j,:) = [mean(Sj.x), mean(Sj.y)];
    end
    if size(centers,1) > 1
        dsum = 0; cnt = 0;
        for a = 1:size(centers,1)-1
            for b = a+1:size(centers,1)
                dx = centers(a,1)-centers(b,1);
                dy = centers(a,2)-centers(b,2);
                dsum = dsum + sqrt(dx*dx + dy*dy);
                cnt  = cnt + 1;
            end
        end
        mpd(i) = dsum / cnt;
    end
    barcodeList{i} = bc;
end
convergent = table(barcodeList, nF, mpd, ...
    'VariableNames', {'barcode','n_founders','mean_pairwise_center_distance'});
convergent = sortrows(convergent, 'mean_pairwise_center_distance', 'descend');

%% --- Pack output
out = struct('cells',cells,'summary',summary,'convergent',convergent, ...
             'nodes',Nodes,'edges',Edges,'params',P);
end

% ======================= Helpers =======================

function d = sample_cycle(n, meanH, cvH)
% Draw Gamma-distributed cycle durations with given mean & CV.
% Shape k = 1/CV^2, scale theta = mean/k.
if cvH <= 0
    d = repmat(meanH, n, 1);
else
    k = 1/(cvH^2); theta = meanH / k;
    d = gamrnd(k, theta, n, 1); % hours
end
% Ensure strictly positive
d = max(d, eps);
end

function bc = excise_once(bc)
% One excision event between two loxP sites; result is a subsequence of '123456789'.
% Empty becomes '0'. This function is monotonic (can only lose characters).
    if bc == "0" || strlength(bc) <= 1
        bc = "0";
        return
    end
    sz  = strlength(bc);
    pos = sort(randi(sz,1,2));
    % SAFE slicing to avoid <missing> when bounds fall at ends
    if pos(1) > 1
        left = extractBetween(bc, 1, pos(1)-1);
    else
        left = "";
    end
    if pos(2) < sz
        right = extractBetween(bc, pos(2)+1, sz);
    else
        right = "";
    end
    bc = left + right;
    if strlength(bc) == 0
        bc = "0";
    end
end

function report = auditMonotonicExcision(out)
% Audit that excision-only constraints hold on every edge.
% 1) Child BarcodeBirth must be a subsequence of Parent BarcodeBirth.
% 2) Node BarcodeFinal must be a subsequence of its own BarcodeBirth.
Nodes = out.nodes; Edges = out.edges;
isSub = @(a,b) isSubsequence(char(a), char(b)); % a ⊆ b ?

violParent = 0; violSelf = 0;
for k = 1:height(Edges)
    p = Edges.ParentID(k); c = Edges.ChildID(k);
    rowP = find(Nodes.NodeID == p, 1);
    rowC = find(Nodes.NodeID == c, 1);
    if isempty(rowP) || isempty(rowC), continue; end
    bp = Nodes.BarcodeBirth(rowP);
    bc = Nodes.BarcodeBirth(rowC);
    if ~isSub(bc, bp), violParent = violParent + 1; end
    bcf = Nodes.BarcodeFinal(rowC);
    if ~isSub(bcf, bc), violSelf = violSelf + 1; end
end
report = table(violParent, violSelf, 'VariableNames', ...
    {'ChildBirth_not_subset_of_ParentBirth', 'Final_not_subset_of_Birth'});
end

function tf = isSubsequence(a, b)
% Return true if string a is a subsequence of string b (excision-only).
if strcmp(a,'0'), tf = true;  return; end
if strcmp(b,'0'), tf = false; return; end
i = 1; j = 1;
while i <= numel(a) && j <= numel(b)
    if a(i) == b(j)
        i = i + 1; j = j + 1;
    else
        j = j + 1;
    end
end
tf = (i > numel(a));
end
