function direct_channels = get_bs_to_ue_direct_channels(bs_ant_pos, ue_pos_all_users, k_users_cfg, s_bs_antennas_cfg, params_ite)
    direct_channels = zeros(k_users_cfg, s_bs_antennas_cfg, 'like', 1i);
    for k = 1:k_users_cfg
        for s = 1:s_bs_antennas_cfg
            dist = norm(ue_pos_all_users(k,:) - bs_ant_pos(s,:));
            if dist < 1e-9, dist = 1e-9; end
            pl_amp = params_ite.LAMBDA_CARRIER / (4 * pi * dist);
            h_los  = pl_amp * exp(-1i * 2 * pi * dist / params_ite.LAMBDA_CARRIER);
            h_nlos = pl_amp * ((randn() + 1i * randn()) / sqrt(2));
            direct_channels(k, s) = sqrt(params_ite.RICIAN_K_FACTOR / (params_ite.RICIAN_K_FACTOR + 1)) * h_los + sqrt(1 / (params_ite.RICIAN_K_FACTOR + 1)) * h_nlos;
        end
    end
end
