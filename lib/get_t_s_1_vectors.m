function t_s1_vectors = get_t_s_1_vectors(bs_ant_pos, sim_layer1_pos, normal_bs_array_plane, s_bs_antennas_cfg, params_ite)
    Me_META_ATOMS_PER_LAYER = params_ite.Me_META_ATOMS_PER_LAYER;
    t_s1_vectors = zeros(s_bs_antennas_cfg, Me_META_ATOMS_PER_LAYER, 'like', 1i);
    for s = 1:s_bs_antennas_cfg
        for m = 1:Me_META_ATOMS_PER_LAYER
            t_s1_vectors(s, m) = get_t_element(sim_layer1_pos(m, :), bs_ant_pos(s, :), normal_bs_array_plane, params_ite.LAMBDA_CARRIER, params_ite.A_META_ATOM);
        end
    end
end
