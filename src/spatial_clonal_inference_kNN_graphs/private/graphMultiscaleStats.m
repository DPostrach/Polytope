function G = graphMultiscaleStats(code,nnIdx,K,nBarcode,recordEvents)

    if nargin < 5
        recordEvents = false;
    end

    n = numel(code);

    parent = (1:n)';
    compSize = ones(n,1);

    barcodeCounts = accumarray(code,1,[nBarcode 1]);
    maxByBarcode = ones(nBarcode,1);

    LargestComponent = ones(1,K);
    NComponents2 = zeros(1,K);
    NComponents3 = zeros(1,K);
    FractionCellsInComponents2 = zeros(1,K);
    LargestBarcodeFraction = zeros(1,K);
    MaxByBarcode = zeros(K,nBarcode);

    nComp2 = 0;
    nComp3 = 0;
    cellsInComp2 = 0;

    if recordEvents
        EventK = zeros(max(n-1,1),1,'uint8');
        EventBarcodeCode = zeros(max(n-1,1),1,'uint16');
        EventNewSize = zeros(max(n-1,1),1,'uint32');
        EventSeedCell = zeros(max(n-1,1),1,'uint32');
        eventCount = 0;
    end

    for k = 1:K

        jcol = nnIdx(:,k);
        edgeRows = find(code == code(jcol));

        for e = 1:numel(edgeRows)

            i = edgeRows(e);
            j = jcol(i);

            ri = i;
            while parent(ri) ~= ri
                ri = parent(ri);
            end

            rj = j;
            while parent(rj) ~= rj
                rj = parent(rj);
            end

            if ri == rj
                continue
            end

            a = compSize(ri);
            b = compSize(rj);

            nComp2 = nComp2 - double(a >= 2) - double(b >= 2) + ...
                double(a+b >= 2);

            nComp3 = nComp3 - double(a >= 3) - double(b >= 3) + ...
                double(a+b >= 3);

            cellsInComp2 = cellsInComp2 ...
                - a*double(a >= 2) ...
                - b*double(b >= 2) ...
                + (a+b)*double(a+b >= 2);

            % Union by size.
            if a < b
                temp = ri;
                ri = rj;
                rj = temp;
                temp = a;
                a = b;
                b = temp;
            end

            parent(rj) = ri;
            compSize(ri) = a+b;
            compSize(rj) = 0;

            bc = code(i);
            if compSize(ri) > maxByBarcode(bc)
                maxByBarcode(bc) = compSize(ri);
            end

            if recordEvents && compSize(ri) >= 2
                eventCount = eventCount + 1;
                EventK(eventCount) = uint8(k);
                EventBarcodeCode(eventCount) = uint16(bc);
                EventNewSize(eventCount) = uint32(compSize(ri));
                EventSeedCell(eventCount) = uint32(i);
            end
        end

        MaxByBarcode(k,:) = maxByBarcode';
        LargestComponent(k) = max(maxByBarcode);
        NComponents2(k) = nComp2;
        NComponents3(k) = nComp3;
        FractionCellsInComponents2(k) = cellsInComp2/n;

        eligible = barcodeCounts >= 10;
        if any(eligible)
            frac = maxByBarcode(eligible) ./ barcodeCounts(eligible);
            LargestBarcodeFraction(k) = max(frac);
        else
            LargestBarcodeFraction(k) = LargestComponent(k)/n;
        end
    end

    G = struct;
    G.LargestComponent = LargestComponent;
    G.NComponents2 = NComponents2;
    G.NComponents3 = NComponents3;
    G.FractionCellsInComponents2 = FractionCellsInComponents2;
    G.LargestBarcodeFraction = LargestBarcodeFraction;
    G.MaxByBarcode = MaxByBarcode;
    G.BarcodeCounts = barcodeCounts;

    if recordEvents
        EventK = double(EventK(1:eventCount));
        EventBarcodeCode = double(EventBarcodeCode(1:eventCount));
        EventNewSize = double(EventNewSize(1:eventCount));
        EventSeedCell = double(EventSeedCell(1:eventCount));
        G.Events = table(EventK,EventBarcodeCode,EventNewSize,EventSeedCell);
    else
        G.Events = table;
    end
end
