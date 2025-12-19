function [final_min_rate, min_rate_history] = alternating_optimization_hierarchical_sim_rsma( ...
    k_users_hier, n_groups_hier, inter_sim_channel, bs_sim_channel, sim_ue_channel, params_ite)

    % ====== デフォルト値（無指定時） ======
    if ~isfield(params_ite,'MAX_ITERATIONS'),          params_ite.MAX_ITERATIONS = 50;            end
    if ~isfield(params_ite,'GROUP_UPDATE_INTERVAL'),   params_ite.GROUP_UPDATE_INTERVAL = 3;       end
    if ~isfield(params_ite,'L_SIM_LAYERS'),            params_ite.L_SIM_LAYERS = 2;                end
    if ~isfield(params_ite,'Me_META_ATOMS_PER_LAYER'), params_ite.Me_META_ATOMS_PER_LAYER = 64;    end
    if ~isfield(params_ite,'NUM_BS_ANTENNAS'),         params_ite.NUM_BS_ANTENNAS = 1;             end
    if ~isfield(params_ite,'NOISE_VARIANCE'),          params_ite.NOISE_VARIANCE = 1e-3;           end
    if ~isfield(params_ite,'TOTAL_POWER_PT'),          params_ite.TOTAL_POWER_PT = 1.0;            end

    % 安定化関連（任意）
    if ~isfield(params_ite,'POWER_FLOOR'),             params_ite.POWER_FLOOR = 1e-8;              end  % 非負性確保の下限
    if ~isfield(params_ite,'PHASE_EMA'),               params_ite.PHASE_EMA = 0.7;                 end  % 位相スムージング(0~1, 大きいほど現ステップ優先)
    if ~isfield(params_ite,'BACKTRACK_DROP'),          params_ite.BACKTRACK_DROP = 0.02;           end  % 許容ドロップ(=2%)超でロールバック
    if ~isfield(params_ite,'PATIENCE'),                params_ite.PATIENCE = 5;                    end  % 改善が小さい状態に耐える反復数
    if ~isfield(params_ite,'CONV_TOL'),                params_ite.CONV_TOL = 1e-3;                 end
    if ~isfield(params_ite,'POWER_LADDERS'),           params_ite.POWER_LADDERS = linspace(0.3,1.0,3); end % 段階昇圧(相対値)
    if ~isfield(params_ite,'INNER_PHASE_ITERS'),       params_ite.INNER_PHASE_ITERS = 3;           end  % 電力固定での位相更新回数

    % ====== 初期位相 ======
    current_Phi_list = cell(1, params_ite.L_SIM_LAYERS);
    for l = 1:params_ite.L_SIM_LAYERS
        current_Phi_list{l} = diag(exp(1j * rand(params_ite.Me_META_ATOMS_PER_LAYER, 1) * 2 * pi));
    end

    % ====== 初期電力 ======
    num_streams = 1 + n_groups_hier + k_users_hier;
    current_powers = (params_ite.TOTAL_POWER_PT / num_streams) * ones(num_streams, 1);

    % ====== 初期グループ & 初期評価 ======
    G_sim_initial = calculate_G_sim_matrix(current_Phi_list, inter_sim_channel, params_ite);
    eff_ch_initial_phys = calculate_effective_channels(sim_ue_channel, G_sim_initial, bs_sim_channel, k_users_hier, params_ite.NUM_BS_ANTENNAS);
    eff_ch_initial_logical = get_logically_ordered_channels_for_sim(eff_ch_initial_phys, k_users_hier, n_groups_hier);
    current_user_groups = optimize_user_groups_fast(current_powers, eff_ch_initial_logical, k_users_hier, n_groups_hier, params_ite.NOISE_VARIANCE, params_ite);

    R_total_k_init = calculate_sinrs_rates(current_powers, eff_ch_initial_logical, current_user_groups, k_users_hier, n_groups_hier, params_ite.NOISE_VARIANCE);
    min_rate_history = -inf;
    if k_users_hier > 0 && ~isempty(R_total_k_init)
        min_rate_history = min(R_total_k_init);
    end
    best_min_rate = min_rate_history(end);
    best_state.Phi = current_Phi_list;
    best_state.p   = current_powers;
    best_state.grp = current_user_groups;

    no_improve_count = 0;

    % ====== 段階的に電力を昇圧（Two-Timescale + Warm Start） ======
    for pstep = 1:length(params_ite.POWER_LADDERS)
        P_target = params_ite.TOTAL_POWER_PT * params_ite.POWER_LADDERS(pstep);

        for iter_count = 1:params_ite.MAX_ITERATIONS

            % ---- (A) 電力を目標総和へ正規化（非負・総和一致） ----
            current_powers = max(current_powers, params_ite.POWER_FLOOR);
            current_powers = current_powers / sum(current_powers) * P_target;

            % ---- (B) 位相更新（電力固定で複数回：内側ループ） ----
            prev_Phi_list = current_Phi_list;
            for t = 1:params_ite.INNER_PHASE_ITERS
                [current_Phi_list, ~] = optimize_sim_phases_spsa( ...
                    current_Phi_list, current_powers, current_user_groups, ...
                    sim_ue_channel, inter_sim_channel, bs_sim_channel, ...
                    k_users_hier, n_groups_hier, params_ite);

                % 位相スムージング（prox/EMA）＋再投影（unit modulus）
                for l = 1:params_ite.L_SIM_LAYERS
                    % 対角のみ（メタアトム位相）を抽出して平滑化
                    phi_old = diag(prev_Phi_list{l});
                    phi_new = diag(current_Phi_list{l});
                    phi_smooth = params_ite.PHASE_EMA * phi_new + (1 - params_ite.PHASE_EMA) * phi_old;
                    current_Phi_list{l} = diag(exp(1j * angle(phi_smooth))); % unit-modulus 再投影
                end
            end

            % ---- (C) 有効チャネル再計算 ----
            G_sim_after_phase = calculate_G_sim_matrix(current_Phi_list, inter_sim_channel, params_ite);
            eff_ch_after_phase_phys = calculate_effective_channels(sim_ue_channel, G_sim_after_phase, bs_sim_channel, k_users_hier, params_ite.NUM_BS_ANTENNAS);
            eff_ch_current_logical = get_logically_ordered_channels_for_sim(eff_ch_after_phase_phys, k_users_hier, n_groups_hier);

            % ---- (D) 電力更新（位相固定）→ 正規化 ----
            prev_powers = current_powers;
            [current_powers, ~] = optimize_powers_spsa(current_powers, eff_ch_current_logical, current_user_groups, k_users_hier, n_groups_hier, params_ite);
            current_powers = max(current_powers, params_ite.POWER_FLOOR);
            current_powers = current_powers / sum(current_powers) * P_target;

            % ---- (E) グループ更新（間引き実行） ----
            if n_groups_hier > 0 && mod(iter_count, params_ite.GROUP_UPDATE_INTERVAL) == 0
                current_user_groups = optimize_user_groups_fast(current_powers, eff_ch_current_logical, k_users_hier, n_groups_hier, params_ite.NOISE_VARIANCE, params_ite);
            end

            % ---- (F) 評価 ----
            R_total_k_iter = calculate_sinrs_rates(current_powers, eff_ch_current_logical, current_user_groups, k_users_hier, n_groups_hier, params_ite.NOISE_VARIANCE);
            current_min_rate = -inf;
            if k_users_hier > 0 && ~isempty(R_total_k_iter)
                current_min_rate = min(R_total_k_iter);
            end
            min_rate_history(end+1) = current_min_rate;

            % ---- (G) バックトラック（急落を抑止） ----
            if current_min_rate < (1 - params_ite.BACKTRACK_DROP) * min_rate_history(end-1)
                % 直前解にロールバックし、更新を緩和（平均化）
                for l = 1:params_ite.L_SIM_LAYERS
                    phi_prev = diag(prev_Phi_list{l});
                    phi_curr = diag(current_Phi_list{l});
                    current_Phi_list{l} = diag(exp(1j * angle(0.5 * phi_curr + 0.5 * phi_prev)));
                end
                current_powers = 0.5 * current_powers + 0.5 * prev_powers;
                current_powers = max(current_powers, params_ite.POWER_FLOOR);
                current_powers = current_powers / sum(current_powers) * P_target;

                % 再評価
                G_sim_bt = calculate_G_sim_matrix(current_Phi_list, inter_sim_channel, params_ite);
                eff_ch_bt_phys = calculate_effective_channels(sim_ue_channel, G_sim_bt, bs_sim_channel, k_users_hier, params_ite.NUM_BS_ANTENNAS);
                eff_ch_bt_logical = get_logically_ordered_channels_for_sim(eff_ch_bt_phys, k_users_hier, n_groups_hier);
                R_bt = calculate_sinrs_rates(current_powers, eff_ch_bt_logical, current_user_groups, k_users_hier, n_groups_hier, params_ite.NOISE_VARIANCE);
                if ~isempty(R_bt)
                    current_min_rate = min(R_bt);
                    min_rate_history(end) = current_min_rate; % 上書き
                end
            end

            % ---- (H) ベスト更新 & 早期停止管理 ----
            if current_min_rate > best_min_rate + params_ite.CONV_TOL
                best_min_rate = current_min_rate;
                best_state.Phi = current_Phi_list;
                best_state.p   = current_powers;
                best_state.grp = current_user_groups;
                no_improve_count = 0;
            else
                no_improve_count = no_improve_count + 1;
            end
            %{
            if no_improve_count >= params_ite.PATIENCE
                break; % この電力段の収束
            end
            %}
        end

        % 次段のウォームスタート：現ベストを採用
        current_Phi_list   = best_state.Phi;
        current_powers     = best_state.p;
        current_user_groups= best_state.grp;
    end

    final_min_rate = best_min_rate;
end
