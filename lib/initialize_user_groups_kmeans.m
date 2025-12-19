function groups = initialize_user_groups_kmeans(feat, K, N)
    groups = cell(1,N); for n=1:N, groups{n} = []; end
    if K==0 || N==0, return; end
    Ng = min(K,N); if Ng==0, return; end
    if isempty(feat)
        groups{1} = 1:K; return;
    end
    features = [real(feat), imag(feat)];
    if isempty(features) || ~all(isfinite(features(:)))
        groups{1} = 1:K; return;
    end
    opts = statset('Display','off');
    try
        labels = kmeans(features, Ng, 'Replicates', 5, 'Options', opts);
    catch
        labels = ones(K,1);
    end
    for k=1:K
        g = labels(k);
        if g<=N, groups{g} = [groups{g}, k]; end
    end
end