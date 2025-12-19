function h_kL_vectors = get_h_k_L_vectors(sim_layerL_pos, ue_pos_all_users, k_users_cfg, params_ite)
    Me_META_ATOMS_PER_LAYER = params_ite.Me_META_ATOMS_PER_LAYER;
    h_kL_vectors = zeros(k_users_cfg, Me_META_ATOMS_PER_LAYER, 'like', 1i);
    for k = 1:k_users_cfg
        for m = 1:Me_META_ATOMS_PER_LAYER
            dist = norm(ue_pos_all_users(k,:) - sim_layerL_pos(m,:));
            if dist < 1e-9, dist = 1e-9; end
            pl_amp = params_ite.LAMBDA_CARRIER / (4 * pi * dist);
            h_los  = pl_amp * exp(-1i * 2 * pi * dist / params_ite.LAMBDA_CARRIER);
            h_nlos = pl_amp * ((randn() + 1i * randn()) / sqrt(2));
            h_kL_vectors(k, m) = sqrt(params_ite.RICIAN_K_FACTOR / (params_ite.RICIAN_K_FACTOR + 1)) * h_los + sqrt(1 / (params_ite.RICIAN_K_FACTOR + 1)) * h_nlos;
        end
    end
end
