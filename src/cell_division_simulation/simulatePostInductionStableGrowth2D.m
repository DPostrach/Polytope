function out2 = simulatePostInductionStableGrowth2D(out, varargin)

p = inputParser;
addParameter(p,'T_hours',72);
addParameter(p,'dt',1.0);

addParameter(p,'meanCycleHours',18);
addParameter(p,'cycleCV',0.25);
addParameter(p,'divisionProbability',0.9);

addParameter(p,'domainSize',500);
addParameter(p,'daughterSigma',18);
addParameter(p,'motilitySigma',4);
addParameter(p,'cohesionStrength',0.08);
addParameter(p,'cohesionRadius',80);

addParameter(p,'maxCells',500000);
addParameter(p,'rngSeed',123);
parse(p,varargin{:});
P = p.Results;
rng(P.rngSeed);

nSteps = max(1, round(P.T_hours / P.dt));

%% Starting cells are terminally barcoded cells after induction
C0 = out.cells;
n0 = height(C0);

active_startClone = uint32((1:n0)');   % THIS is the new ground truth clone
active_founder    = C0.founder;
active_barcode    = C0.barcode;
active_x          = C0.x;
active_y          = C0.y;
active_nodeID     = uint32((1:n0)');

active_ageHours   = rand(n0,1) .* sample_cycle_post(n0, P.meanCycleHours, P.cycleCV);
active_cycleHours = sample_cycle_post(n0, P.meanCycleHours, P.cycleCV);

%% Node storage
Ncap = P.maxCells;

nodes_NodeID     = zeros(Ncap,1,'uint32');
nodes_ParentID   = zeros(Ncap,1,'int32');
nodes_StartClone = zeros(Ncap,1,'uint32');
nodes_Founder    = zeros(Ncap,1,'uint32');
nodes_Birth      = zeros(Ncap,1,'uint32');
nodes_Final      = zeros(Ncap,1,'uint32');
nodes_Barcode    = strings(Ncap,1);
nodes_x          = zeros(Ncap,1);
nodes_y          = zeros(Ncap,1);

for i = 1:n0
    nodes_NodeID(i)     = i;
    nodes_ParentID(i)   = -1;
    nodes_StartClone(i) = active_startClone(i);
    nodes_Founder(i)    = active_founder(i);
    nodes_Birth(i)      = 0;
    nodes_Final(i)      = 0;
    nodes_Barcode(i)    = active_barcode(i);
    nodes_x(i)          = active_x(i);
    nodes_y(i)          = active_y(i);
end

nextNode = n0 + 1;

%% Simulation
for t = 1:nSteps

    nAct = numel(active_nodeID);

    if nAct >= P.maxCells || nextNode >= Ncap
        warning('Max cell number reached. Stopping post-induction growth at step %d.', t);
        break
    end

    %% Age cells
    active_ageHours = active_ageHours + P.dt;

    %% Random movement
    active_x = active_x + randn(nAct,1) * P.motilitySigma;
    active_y = active_y + randn(nAct,1) * P.motilitySigma;

    %% Cohesion toward local start-clone cluster
    groupKey = string(active_startClone);

    [~,~,g] = unique(groupKey);

    for gi = 1:max(g)

        idx = find(g == gi);

        if numel(idx) < 2
            continue
        end

        cx = mean(active_x(idx));
        cy = mean(active_y(idx));

        dx = cx - active_x(idx);
        dy = cy - active_y(idx);

        dist = sqrt(dx.^2 + dy.^2);
        local = dist <= P.cohesionRadius;

        active_x(idx(local)) = active_x(idx(local)) + P.cohesionStrength * dx(local);
        active_y(idx(local)) = active_y(idx(local)) + P.cohesionStrength * dy(local);
    end

    %% Keep inside domain
    active_x = min(max(active_x,0), P.domainSize);
    active_y = min(max(active_y,0), P.domainSize);

    %% Division
    eligible = active_ageHours >= active_cycleHours;
    doDiv = eligible & (rand(nAct,1) < P.divisionProbability);

    if any(doDiv)

        idx = find(doDiv);
        nd  = numel(idx);

        if nextNode + nd - 1 > Ncap
            warning('Node cap reached during division. Stopping.');
            break
        end

        childIDs = uint32((nextNode:nextNode+nd-1)');
        nextNode = nextNode + nd;

        child_startClone = active_startClone(idx);
        child_founder    = active_founder(idx);
        child_barcode    = active_barcode(idx);

        angle = 2*pi*rand(nd,1);
        r     = abs(randn(nd,1)) * P.daughterSigma;

        child_x = active_x(idx) + r .* cos(angle);
        child_y = active_y(idx) + r .* sin(angle);

        child_x = min(max(child_x,0), P.domainSize);
        child_y = min(max(child_y,0), P.domainSize);

        %% Create child nodes
        nodes_NodeID(childIDs)     = childIDs;
        nodes_ParentID(childIDs)   = int32(active_nodeID(idx));
        nodes_StartClone(childIDs) = child_startClone;
        nodes_Founder(childIDs)    = child_founder;
        nodes_Birth(childIDs)      = t;
        nodes_Final(childIDs)      = t;
        nodes_Barcode(childIDs)    = child_barcode;
        nodes_x(childIDs)          = child_x;
        nodes_y(childIDs)          = child_y;

        %% Reset mothers
        active_ageHours(idx)   = 0;
        active_cycleHours(idx) = sample_cycle_post(nd, P.meanCycleHours, P.cycleCV);

        %% Add daughters
        active_nodeID     = [active_nodeID; childIDs];
        active_startClone = [active_startClone; child_startClone];
        active_founder    = [active_founder; child_founder];
        active_barcode    = [active_barcode; child_barcode];
        active_x          = [active_x; child_x];
        active_y          = [active_y; child_y];

        active_ageHours   = [active_ageHours; zeros(nd,1)];
        active_cycleHours = [active_cycleHours; sample_cycle_post(nd, P.meanCycleHours, P.cycleCV)];
    end

    %% Update active node final state
    nodes_Final(active_nodeID) = t;
    nodes_x(active_nodeID)     = active_x;
    nodes_y(active_nodeID)     = active_y;
end

%% Assemble output
used = nodes_NodeID > 0;

NodesPost = table( ...
    nodes_NodeID(used), nodes_ParentID(used), nodes_StartClone(used), nodes_Founder(used), ...
    nodes_Birth(used), nodes_Final(used), nodes_Barcode(used), ...
    nodes_x(used), nodes_y(used), ...
    'VariableNames', {'NodeID','ParentID','StartClone','Founder','Birth','Final', ...
                      'Barcode','x','y'});

EdgesPost = NodesPost(NodesPost.ParentID ~= -1, ...
    {'ParentID','NodeID','StartClone','Founder'});

EdgesPost.Properties.VariableNames = ...
    {'ParentID','ChildID','StartClone','Founder'};

cells_post = table( ...
    active_startClone, active_founder, active_barcode, active_x, active_y, active_nodeID, ...
    'VariableNames', {'startClone','founder','barcode','x','y','NodeID'});

summary_post = table( ...
    ["Post-growth cells"; 
     "Initial post-induction start clones"; 
     "Expansion fold"; 
     "Unique barcodes"; 
     "Unique start clones"; 
     "Unique original founders"], ...
    [height(cells_post);
     n0;
     height(cells_post)/n0;
     numel(unique(cells_post.barcode));
     numel(unique(cells_post.startClone));
     numel(unique(cells_post.founder))], ...
    'VariableNames', {'metric','value'});

out2 = out;
out2.cells_post   = cells_post;
out2.nodes_post   = NodesPost;
out2.edges_post   = EdgesPost;
out2.summary_post = summary_post;
out2.params_post  = P;

end

function d = sample_cycle_post(n, meanH, cvH)

if cvH <= 0
    d = repmat(meanH, n, 1);
else
    k = 1/(cvH^2);
    theta = meanH / k;
    d = gamrnd(k, theta, n, 1);
end

d = max(d, eps);

end