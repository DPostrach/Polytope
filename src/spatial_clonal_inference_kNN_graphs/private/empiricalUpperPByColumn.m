function p = empiricalUpperPByColumn(nullMatrix,observedRow)

    observedRow = double(observedRow(:)');
    nPerm = size(nullMatrix,1);
    nCol = size(nullMatrix,2);

    if numel(observedRow) ~= nCol
        error('Observed vector length does not match null matrix columns.');
    end

    p = nan(1,nCol);

    for j = 1:nCol
        x = double(nullMatrix(:,j));
        x = x(isfinite(x));

        if isempty(x) || ~isfinite(observedRow(j))
            p(j) = nan;
        else
            p(j) = (1+sum(x >= observedRow(j)))/(numel(x)+1);
        end
    end
end
