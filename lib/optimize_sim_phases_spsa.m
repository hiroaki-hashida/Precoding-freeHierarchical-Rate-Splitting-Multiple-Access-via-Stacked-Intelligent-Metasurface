function [best_Phi_list, best_min_rate] = optimize_sim_phases_spsa( ...
        initial_Phi_list, current_powers, current_user_groups, ...
        h_k_L_vectors, T_list_inter_layer, t_s_1_vectors_T, ...
        k_users_cfg, n_groups_cfg, params_ite)

    L  = params_ite.L_SIM_LAYERS;
    Me = params_ite.Me_META_ATOMS_PER_LAYER;

    theta0 = extract_theta_from_Phi_list(initial_Phi_list, L, Me);

    fwrap = @(theta_wrapped) min_rate_given_Phi_list( ...
            build_Phi_list_from_theta(theta_wrapped, L, Me), ...
            current_powers, current_user_groups, ...
            h_k_L_vectors, T_list_inter_layer, t_s_1_vectors_T, ...
            k_users_cfg, n_groups_cfg, params_ite);

    proj = @(theta) wrapTo2PiVec(theta);

    spsa_opts.max_iter = max(12, ceil(0.5*params_ite.PHASE_OPTIMIZATION_ITERATIONS)); % 既存反復の半分程度でOK
    spsa_opts.a       = 0.4;
    spsa_opts.c       = 0.2;
    spsa_opts.A       = 10;
    spsa_opts.alpha   = 0.602;
    spsa_opts.gamma   = 0.101;
    spsa_opts.tol     = 5e-4;

    [theta_opt, best_min_rate] = spsa_optimize(theta0, fwrap, proj, spsa_opts);
    best_Phi_list = build_Phi_list_from_theta(theta_opt, L, Me);
end
