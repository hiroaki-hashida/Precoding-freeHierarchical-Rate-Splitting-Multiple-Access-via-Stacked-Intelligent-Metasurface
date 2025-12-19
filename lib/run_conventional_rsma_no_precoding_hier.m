function final_min_rate = run_conventional_rsma_no_precoding_hier(K, N, H, params)
    [Kchk, S] = size(H); %#ok<ASGLU>
    L = 1+N+K;
    % 物理→論理の順序対応: [p1..pK, g1..gN, c] を [c, g..., p...] に並べ替え
    % 本実装では物理＝論理1:1を仮定してHを並べ替え（SはK+N+1で生成済み）
    if S ~= L
        error('No-prec: S must equal 1+N+K (got %d, need %d)', S, L);
    end
    Heff = zeros(K,L,'like',1i);
    % 物理順: [p(1..K), g(1..N), c]
    Heff(:,1) = H(:, K+N+1);
    if N>0, Heff(:,2:1+N) = H(:, K+1:K+N); end
    if K>0, Heff(:,1+N+1:end) = H(:, 1:K); end

    p = (params.TOTAL_POWER_PT/L) * ones(L,1);
    groups = initialize_user_groups_kmeans(abs(Heff), K, N);
    if N>0
        groups = refine_user_groups_locally_greedy(groups, p, Heff, K, N, params.NOISE_VARIANCE, params);
    end

    Rcur = calculate_sinrs_rates(p, Heff, groups, K, N, params.NOISE_VARIANCE);
    hist = -inf; if K>0 && ~isempty(Rcur), hist = min(Rcur); end

    for it=1:params.MAX_ITERATIONS
        [p, ~] = optimize_powers_spsa(p, Heff, groups, K, N, params);
        if N>0 && mod(it, params.GROUP_UPDATE_INTERVAL)==0
            groups = refine_user_groups_locally_greedy(groups, p, Heff, K, N, params.NOISE_VARIANCE, params);
        end
        Rcur = calculate_sinrs_rates(p, Heff, groups, K, N, params.NOISE_VARIANCE);
        cur_min = -inf; if K>0 && ~isempty(Rcur), cur_min=min(Rcur); end
        hist(end+1) = cur_min; %#ok<AGROW>
        if numel(hist)>2 && abs(hist(end)-hist(end-1))<1e-3, break; end
    end
    final_min_rate = hist(end);
end
