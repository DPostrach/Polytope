function GN = graphMultiscaleMonteCarlo( ...
    code,stratum,nnIdx,K,nBarcode,nPerm)

    LargestComponent = nan(nPerm,K);
    NComponents2 = nan(nPerm,K);
    NComponents3 = nan(nPerm,K);
    FractionCellsInComponents2 = nan(nPerm,K);
    LargestBarcodeFraction = nan(nPerm,K);

    % uint32 saves substantial memory and safely covers these cell counts.
    MaxByBarcode = zeros(nPerm,K,nBarcode,'uint32');

    for r = 1:nPerm

        c = shuffleWithinStrata(code,stratum);
        G = graphMultiscaleStats(c,nnIdx,K,nBarcode);

        LargestComponent(r,:) = G.LargestComponent;
        NComponents2(r,:) = G.NComponents2;
        NComponents3(r,:) = G.NComponents3;
        FractionCellsInComponents2(r,:) = G.FractionCellsInComponents2;
        LargestBarcodeFraction(r,:) = G.LargestBarcodeFraction;
        MaxByBarcode(r,:,:) = reshape(uint32(G.MaxByBarcode),[1 K nBarcode]);

        if mod(r,max(1,round(nPerm/10))) == 0
            fprintf('  graph MC %d / %d\n',r,nPerm);
        end
    end

    GN = struct;
    GN.LargestComponent = LargestComponent;
    GN.NComponents2 = NComponents2;
    GN.NComponents3 = NComponents3;
    GN.FractionCellsInComponents2 = FractionCellsInComponents2;
    GN.LargestBarcodeFraction = LargestBarcodeFraction;
    GN.MaxByBarcode = MaxByBarcode;
end
