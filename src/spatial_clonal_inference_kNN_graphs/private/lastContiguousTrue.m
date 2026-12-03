function idx = lastContiguousTrue(tf)

    tf = logical(tf(:)');
    idx = 0;

    for i = 1:numel(tf)
        if tf(i)
            idx = i;
        else
            break
        end
    end
end
