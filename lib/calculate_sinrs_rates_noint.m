function [R_total_k, R0, Rn_per_group, Rpk] = calculate_sinrs_rates(powers_all_streams, effective_channels_for_streams, user_groups_list_of_lists, k_users_calc, n_groups_calc, noise_variance)
    num_logical_streams = 1 + n_groups_calc + k_users_calc;
    if length(powers_all_streams) ~= num_logical_streams
        error('Power vector length mismatch');
    end
    if size(effective_channels_for_streams, 2) ~= num_logical_streams
        error('Effective channels columns mismatch');
    end

    p0 = powers_all_streams(1);
    pg_powers = powers_all_streams(2 : 1 + n_groups_calc);
    pp_powers = powers_all_streams(1 + n_groups_calc + 1 : end);

    idx_s0_logical = 1;
    idx_group_logical_start = 2;
    idx_private_logical_start = 1 + n_groups_calc + 1;

    sinr_0k = zeros(k_users_calc, 1);
    sinr_nk = zeros(k_users_calc, n_groups_calc);
    sinr_pk = zeros(k_users_calc, 1);
    epsilon_denom = 1e-22;

    for k_idx = 1:k_users_calc
        hk_eff_bf = effective_channels_for_streams(k_idx, :);

        % --- Common Stream SINR ---
        signal_s0 = p0 * (abs(hk_eff_bf(idx_s0_logical))^2);
        interference_for_s0 = 0;
        for ng_idx = 1:n_groups_calc
            logical_stream_idx = idx_group_logical_start + ng_idx - 1;
            interference_for_s0 = interference_for_s0 + pg_powers(ng_idx) * (abs(hk_eff_bf(logical_stream_idx))^2);
        end
        for pk_calc_idx = 1:k_users_calc
            logical_stream_idx = idx_private_logical_start + pk_calc_idx - 1;
            interference_for_s0 = interference_for_s0 + pp_powers(pk_calc_idx) * (abs(hk_eff_bf(logical_stream_idx))^2);
        end
        sinr_0k(k_idx) = signal_s0 / (interference_for_s0 + noise_variance + epsilon_denom);

        % --- Group Stream SINR ---
        if n_groups_calc > 0
            for ng_idx_interest = 1:n_groups_calc
                logical_stream_idx_sig = idx_group_logical_start + ng_idx_interest - 1;
                signal_sn = pg_powers(ng_idx_interest) * (abs(hk_eff_bf(logical_stream_idx_sig))^2);
                interference_for_sn = 0;
                for ng_idx_interf = 1:n_groups_calc
                    if ng_idx_interf == ng_idx_interest, continue; end
                    logical_stream_idx_interf = idx_group_logical_start + ng_idx_interf - 1;
                    interference_for_sn = interference_for_sn + pg_powers(ng_idx_interf) * (abs(hk_eff_bf(logical_stream_idx_interf))^2);
                end
                for pk_calc_idx = 1:k_users_calc
                    logical_stream_idx_interf = idx_private_logical_start + pk_calc_idx - 1;
                    interference_for_sn = interference_for_sn + pp_powers(pk_calc_idx) * (abs(hk_eff_bf(logical_stream_idx_interf))^2);
                end
                sinr_nk(k_idx, ng_idx_interest) = signal_sn / (interference_for_sn + noise_variance + epsilon_denom);
            end
        end

        % --- Private Stream SINR ---
        logical_stream_idx_sig = idx_private_logical_start + k_idx - 1;
        signal_spk = pp_powers(k_idx) * (abs(hk_eff_bf(logical_stream_idx_sig))^2);
        interference_for_spk = 0;
        for pk_interf_idx = 1:k_users_calc
            if pk_interf_idx == k_idx, continue; end
            logical_stream_idx_interf = idx_private_logical_start + pk_interf_idx - 1;
            interference_for_spk = interference_for_spk + pp_powers(pk_interf_idx) * (abs(hk_eff_bf(logical_stream_idx_interf))^2);
        end
        sinr_pk(k_idx) = signal_spk / (interference_for_spk + noise_variance + epsilon_denom);
    end

    sinr_0k(sinr_0k < 0) = 0; sinr_nk(sinr_nk < 0) = 0; sinr_pk(sinr_pk < 0) = 0;
    
    if k_users_calc > 0
        R0 = min(log2(1 + sinr_0k));
    else
        R0 = 0;
    end
    
    Rn_per_group = zeros(n_groups_calc, 1);
    if n_groups_calc > 0
        for ng_idx = 1:n_groups_calc
            users_in_group_n = user_groups_list_of_lists{ng_idx};
            if isempty(users_in_group_n)
                Rn_per_group(ng_idx) = 0;
            else
                Rn_per_group(ng_idx) = min(log2(1 + sinr_nk(users_in_group_n, ng_idx)));
            end
        end
    end
    
    Rpk = log2(1 + sinr_pk);
    R_total_k = zeros(k_users_calc, 1);
    for k_idx = 1:k_users_calc
        if k_users_calc > 0
            rate_common_part = R0 / k_users_calc;
        else
            rate_common_part = 0;
        end
        rate_group_part = 0;
        if n_groups_calc > 0
            for ng_idx = 1:n_groups_calc
                if ismember(k_idx, user_groups_list_of_lists{ng_idx})
                    num_users_in_group = length(user_groups_list_of_lists{ng_idx});
                    if num_users_in_group > 0
                        rate_group_part = rate_group_part + Rn_per_group(ng_idx) / num_users_in_group;
                    end
                    break;
                end
            end
        end
        R_total_k(k_idx) = rate_common_part + rate_group_part + Rpk(k_idx);
    end
end
