function normalized_precoders_V = design_fixed_rsma_precoders(direct_bs_ue_channels_H, k_users_cfg, n_groups_cfg, s_bs_antennas_phys_cfg, user_groups_list_of_lists,  params_ite)
    num_logical_streams = 1 + n_groups_cfg + k_users_cfg;
    normalized_precoders_V = zeros(s_bs_antennas_phys_cfg, num_logical_streams, 'like', 1i);
    
    idx_s0_logical = 1;
    idx_group_logical_start = 2;
    idx_private_logical_start = 1 + n_groups_cfg + 1;

    h_avg_common = mean(direct_bs_ue_channels_H, 1);
    if norm(h_avg_common) > 1e-9
        normalized_precoders_V(:, idx_s0_logical) = h_avg_common' / norm(h_avg_common);
    else
        normalized_precoders_V(1, idx_s0_logical) = 1;
    end
    
    for ng_idx = 1:n_groups_cfg
        logical_stream_idx = idx_group_logical_start + ng_idx - 1;
        users_in_group = user_groups_list_of_lists{ng_idx};
        if ~isempty(users_in_group)
            h_avg_group = mean(direct_bs_ue_channels_H(users_in_group, :), 1);
            if norm(h_avg_group) > 1e-9
                normalized_precoders_V(:, logical_stream_idx) = h_avg_group' / norm(h_avg_group);
            else
                normalized_precoders_V(1, logical_stream_idx) = 1;
            end
        else
            normalized_precoders_V(1, logical_stream_idx) = 1;
        end
    end
    
    H_priv = direct_bs_ue_channels_H;
    if num_logical_streams > 0
        alpha = params_ite.RZF_ALPHA_COEFF * params_ite.NOISE_VARIANCE / (params_ite.TOTAL_POWER_PT / num_logical_streams);
    else
        alpha = params_ite.RZF_ALPHA_COEFF * params_ite.NOISE_VARIANCE;
    end

    if k_users_cfg > 0
        try
            H_H_H = H_priv * H_priv'; % H*H^H
            regularized_term = H_H_H + alpha * eye(k_users_cfg);
            inv_term = inv(regularized_term);
            P_rzf_unnormalized = H_priv' * inv_term; % H^H * (H*H^H + alpha*I)^-1
        catch
            warning('RZFで特異行列が発生。MFにフォールバックします（プライベートストリーム）。');
            P_rzf_unnormalized = H_priv';
        end
        
        for k_idx = 1:k_users_cfg
            logical_stream_idx = idx_private_logical_start + k_idx - 1;
            precoder_k = P_rzf_unnormalized(:, k_idx);
            if norm(precoder_k) > 1e-9
                normalized_precoders_V(:, logical_stream_idx) = precoder_k / norm(precoder_k);
            else
                fallback_vec = zeros(s_bs_antennas_phys_cfg, 1, 'like', 1i);
                fallback_vec(mod(k_idx-1, s_bs_antennas_phys_cfg) + 1) = 1;
                normalized_precoders_V(:, logical_stream_idx) = fallback_vec;
            end
        end
    end
end
