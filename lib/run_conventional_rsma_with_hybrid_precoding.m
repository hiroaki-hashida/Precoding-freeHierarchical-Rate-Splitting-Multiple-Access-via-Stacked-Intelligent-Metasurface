function final_min_rate = run_conventional_rsma_with_hybrid_precoding(K, N, S, H, params, label_str) %#ok<INUSD>
    L = 1+N+K; N_RF = L;               % デジタル自由度はKとNに依存
    if S < N_RF
        final_min_rate = nan;  % 不可
        return;
    end

    % 初期グルーピング（Hを特徴に）
    groups = initialize_user_groups_kmeans(H, K, N);

    % 目標フルデジタル V_target → ハイブリッド分解 (F_RF,F_BB)
    Vt = design_group_rzf_target(H, K, N, S, groups, params);
    [F_RF, F_BB] = hybrid_decompose_altmin(Vt, S, N_RF, 5);
    Heff = H * (F_RF * F_BB);   % K x L

    % 初期電力
    p = (params.TOTAL_POWER_PT/L) * ones(L,1);

    % 初期評価
    Rcur = calculate_sinrs_rates(p, Heff, groups, K, N, params.NOISE_VARIANCE);
    hist = -inf; if K>0 && ~isempty(Rcur), hist = min(Rcur); end

    % 交互最適化
    for it=1:params.MAX_ITERATIONS
        % 電力最適化
        [p, ~] = optimize_powers_spsa(p, Heff, groups, K, N, params);

        % グループ更新→Vt再設計→ハイブリッド再分解
        if N>0 && mod(it, params.GROUP_UPDATE_INTERVAL)==0
            groups = refine_user_groups_locally_greedy(groups, p, Heff, K, N, params.NOISE_VARIANCE, params);
            Vt = design_group_rzf_target(H, K, N, S, groups, params);
            [F_RF, F_BB] = hybrid_decompose_altmin(Vt, S, N_RF, 3);
        end

        % 有効チャネル更新 & 評価
        Heff = H * (F_RF * F_BB);
        Rcur = calculate_sinrs_rates(p, Heff, groups, K, N, params.NOISE_VARIANCE);
        cur_min = -inf; if K>0 && ~isempty(Rcur), cur_min=min(Rcur); end
        hist(end+1) = cur_min; %#ok<AGROW>

        if numel(hist)>2 && abs(hist(end)-hist(end-1))<1e-3, break; end
    end
    final_min_rate = hist(end);
end
