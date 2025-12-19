function best_groups = optimize_user_groups_fast(current_powers, effective_channels_input, k_users_cfg, n_groups_cfg, noise_var, params_ite)
    % 全列挙は封印。常に k-means + 局所貪欲で高速に。
    init_groups = initialize_user_groups_kmeans(abs(effective_channels_input), k_users_cfg, n_groups_cfg);
    best_groups = refine_user_groups_locally_greedy(init_groups, current_powers, effective_channels_input, k_users_cfg, n_groups_cfg, noise_var, params_ite);
end
