function q = bhFdr(p)

    originalSize = size(p);
    pvec = p(:);
    qvec = nan(size(pvec));

    valid = isfinite(pvec);
    pv = pvec(valid);

    if isempty(pv)
        q = reshape(qvec,originalSize);
        return
    end

    [ps,ord] = sort(pv);
    m = numel(ps);

    qSorted = ps.*m./(1:m)';

    for i = m-1:-1:1
        qSorted(i) = min(qSorted(i),qSorted(i+1));
    end

    qSorted = min(qSorted,1);

    qv = nan(m,1);
    qv(ord) = qSorted;
    qvec(valid) = qv;

    q = reshape(qvec,originalSize);
end
