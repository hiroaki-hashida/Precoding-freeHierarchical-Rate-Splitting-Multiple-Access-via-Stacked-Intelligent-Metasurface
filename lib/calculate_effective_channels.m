function effective_channels = calculate_effective_channels(h_k_L_all_users, G_sim_matrix, t_s_1_all_streams_transpose, k_users_cfg, s_bs_antennas_cfg)
    effective_channels = zeros(k_users_cfg, s_bs_antennas_cfg, 'like', 1i);
    for k = 1:k_users_cfg
        h_k_L_k_col_vec = h_k_L_all_users(k,:).'; %
        h_k_H_G_sim = h_k_L_k_col_vec' * G_sim_matrix;
        effective_channels(k,:) = h_k_H_G_sim * t_s_1_all_streams_transpose;
    end
end
