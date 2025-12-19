function [final_min_rate] = run_sim_aided_non_hierarchical_rsma( ...
    k_users_cfg, inter_sim_channel, bs_sim_channel, sim_ue_channel, params_ite)

    % ===== デフォルト（未設定時） =====
    if ~isfield(params_ite,'MAX_ITERATIONS'),          params_ite.MAX_ITERATIONS = 50;            end
    if ~isfield(params_ite,'L_SIM_LAYERS'),            params_ite.L_SIM_LAYERS = 2;               end
    if ~isfield(params_ite,'Me_META_ATOMS_PER_LAYER'), params_ite.Me_META_ATOMS_PER_LAYER = 64;   end
    if ~isfield(params_ite,'NOISE_VARIANCE'),          params_ite.NOISE_VARIANCE = 1e-3;          end
    if ~isfield(params_ite,'TOTAL_POWER_PT'),          params_ite.TOTAL_POWER_PT = 1.0;           end

    % 安定化オプション
    if ~isfield(params_ite,'POWER_FLOOR'),             params_ite.POWER_FLOOR = 1e-8;             end
    if ~isfield(params_ite,'PHASE_EMA'),               params_ite.PHASE_EMA = 0.7;                end % 0.6~0.85推奨
    if ~isfield(params_ite,'BACKTRACK_DROP'),          params_ite.BACKTRACK_DROP = 0.02;          end % 2%急落でロールバック
    if ~isfield(params_ite,'PATIENCE'),                params_ite.PATIENCE = 5;                   end
    if ~isfield(params_ite,'CONV_TOL'),                params_ite.CONV_TOL = 1e-3;                end
    if ~isfield(params_ite,'POWER_LADDERS'),           params_ite.POWER_LADDERS = linspace(0.4,1.0,3); end
    if ~isfield(params_ite,'INNER_PHASE_ITERS'),       params_ite.INNER_PHASE_ITERS = 3;          end

    % ===== 物理アンテナ数（共通+各ユーザ） =====
    n_groups_non_hier = 0;
    s_bs_antennas_phys_scenario = k_users_cfg + 1;
    bs_sim_channel = bs_sim_channel(:, 1:s_bs_antennas_phys_scenario);

    % ===== 初期位相 =====
    current_Phi_list = cell(1, params_ite.L_SIM_LAYERS);
    for l = 1:params_ite.L_SIM_LAYERS
        current_Phi_list{l} = diag(exp(1i * rand(params_ite.Me_META_ATOMS_PER_LAYER,1) * 2*pi));
    end

    % ===== 初期電力・グループ =====
    num_streams = 1 + k_users_cfg;  % common + K private
    current_powers = (params_ite.TOTAL_POWER_PT / num_streams) * ones(num_streams, 1);
    user_groups_non_hier = initialize_user_groups_kmeans([], k_users_cfg, n_groups_non_hier);

    % ===== 初期評価 =====
    G0 = calculate_G_sim_matrix(current_Phi_list, inter_sim_channel, params_ite);
    H0 = calculate_effective_channels(sim_ue_channel, G0, bs_sim_channel, k_users_cfg, s_bs_antennas_phys_scenario);
    Heff = get_logically_ordered_channels_for_sim(H0, k_users_cfg, n_groups_non_hier);

    R_init = calculate_sinrs_rates(current_powers, Heff, user_groups_non_hier, k_users_cfg, n_groups_non_hier, params_ite.NOISE_VARIANCE);
    min_rate_history = -inf;
    if k_users_cfg > 0 && ~isempty(R_init), min_rate_history = min(R_init); end
    best_min_rate = min_rate_history(end);
    best_state.Phi = current_Phi_list; best_state.p = current_powers;

    no_improve = 0;

    % ===== 段階的に総電力を昇圧（Two-Timescale + Warm Start）=====
    for pstep = 1:length(params_ite.POWER_LADDERS)
        P_target = params_ite.TOTAL_POWER_PT * params_ite.POWER_LADDERS(pstep);

        for iter = 1:params_ite.MAX_ITERATIONS

            % --- (A) 電力正規化（非負 & 総和=P_target） ---
            current_powers = max(current_powers, params_ite.POWER_FLOOR);
            current_powers = current_powers / sum(current_powers) * P_target;

            % --- (B) 位相更新：電力固定で複数回（内側ループ） ---
            prev_Phi_list = current_Phi_list;
            for t = 1:params_ite.INNER_PHASE_ITERS
                [current_Phi_list, ~] = optimize_sim_phases_spsa( ...
                    current_Phi_list, current_powers, user_groups_non_hier, ...
                    sim_ue_channel, inter_sim_channel, bs_sim_channel, ...
                    k_users_cfg, n_groups_non_hier, params_ite);

                % 位相スムージング（EMA）＋ unit-modulus 再投影
                for l = 1:params_ite.L_SIM_LAYERS
                    phi_old = diag(prev_Phi_list{l});
                    phi_new = diag(current_Phi_list{l});
                    phi_s = params_ite.PHASE_EMA * phi_new + (1 - params_ite.PHASE_EMA) * phi_old;
                    current_Phi_list{l} = diag(exp(1i * angle(phi_s)));
                end
            end

            % --- (C) 有効チャネル更新 ---
            G = calculate_G_sim_matrix(current_Phi_list, inter_sim_channel, params_ite);
            Hphys = calculate_effective_channels(sim_ue_channel, G, bs_sim_channel, k_users_cfg, s_bs_antennas_phys_scenario);
            Heff  = get_logically_ordered_channels_for_sim(Hphys, k_users_cfg, n_groups_non_hier);

            % --- (D) 電力更新（位相固定）→ 正規化 ---
            prev_p = current_powers;
            [current_powers, ~] = optimize_powers_spsa(current_powers, Heff, user_groups_non_hier, k_users_cfg, n_groups_non_hier, params_ite);
            current_powers = max(current_powers, params_ite.POWER_FLOOR);
            current_powers = current_powers / sum(current_powers) * P_target;

            % --- (E) 評価 ---
            R = calculate_sinrs_rates(current_powers, Heff, user_groups_non_hier, k_users_cfg, n_groups_non_hier, params_ite.NOISE_VARIANCE);
            cur_min = -inf;
            if k_users_cfg > 0 && ~isempty(R), cur_min = min(R); end
            min_rate_history(end+1) = cur_min;

            % --- (F) バックトラック（急落時のロールバック） ---
            if cur_min < (1 - params_ite.BACKTRACK_DROP) * min_rate_history(end-1)
                % 位相・電力を半分戻す
                for l = 1:params_ite.L_SIM_LAYERS
                    a = diag(prev_Phi_list{l}); b = diag(current_Phi_list{l});
                    current_Phi_list{l} = diag(exp(1i * angle(0.5*a + 0.5*b)));
                end
                current_powers = 0.5 * current_powers + 0.5 * prev_p;
                current_powers = max(current_powers, params_ite.POWER_FLOOR);
                current_powers = current_powers / sum(current_powers) * P_target;

                % 再評価
                Gbt = calculate_G_sim_matrix(current_Phi_list, inter_sim_channel, params_ite);
                Hbt = calculate_effective_channels(sim_ue_channel, Gbt, bs_sim_channel, k_users_cfg, s_bs_antennas_phys_scenario);
                Heff_bt = get_logically_ordered_channels_for_sim(Hbt, k_users_cfg, n_groups_non_hier);
                Rbt = calculate_sinrs_rates(current_powers, Heff_bt, user_groups_non_hier, k_users_cfg, n_groups_non_hier, params_ite.NOISE_VARIANCE);
                if ~isempty(Rbt)
                    cur_min = min(Rbt);
                    min_rate_history(end) = cur_min;
                end
            end

            % --- (G) ベスト更新 & 早期停止 ---
            if cur_min > best_min_rate + params_ite.CONV_TOL
                best_min_rate = cur_min;
                best_state.Phi = current_Phi_list; best_state.p = current_powers;
                no_improve = 0;
            else
                no_improve = no_improve + 1;
            end
            %{
            if no_improve >= params_ite.PATIENCE
                break; % この電力段は収束
            end
            %}
        end

        % 次段にウォームスタート
        current_Phi_list = best_state.Phi;
        current_powers   = best_state.p;
    end

    final_min_rate = best_min_rate;
end
