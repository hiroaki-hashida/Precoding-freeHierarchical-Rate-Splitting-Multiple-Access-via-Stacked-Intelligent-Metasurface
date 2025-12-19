function [min_rate_val, eff_logical] = min_rate_given_Phi_list( ...
        Phi_list, current_powers, current_user_groups, ...
        h_k_L_vectors, T_list_inter_layer, t_s_1_vectors_T, ...
        k_users_cfg, n_groups_cfg, params_ite)

    s_phys = size(t_s_1_vectors_T, 2);
    G_sim  = calculate_G_sim_matrix(Phi_list, T_list_inter_layer, params_ite);
    eff_ch_phys    = calculate_effective_channels(h_k_L_vectors, G_sim, t_s_1_vectors_T, k_users_cfg, s_phys);
    eff_logical    = get_logically_ordered_channels_for_sim(eff_ch_phys, k_users_cfg, n_groups_cfg);
    R_total_k      = calculate_sinrs_rates(current_powers, eff_logical, current_user_groups, k_users_cfg, n_groups_cfg, params_ite.NOISE_VARIANCE);
    if k_users_cfg > 0 && ~isempty(R_total_k)
        min_rate_val = min(R_total_k);
    else
        min_rate_val = -inf;
    end
end
