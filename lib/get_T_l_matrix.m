function T_l = get_T_l_matrix(sim_meta_pos_layer_l, sim_meta_pos_layer_l_minus_1, normal_sim_layer_tx_surface,params_ite)
    Me_META_ATOMS_PER_LAYER = params_ite.Me_META_ATOMS_PER_LAYER;
    T_l = zeros(Me_META_ATOMS_PER_LAYER, Me_META_ATOMS_PER_LAYER, 'like', 1i);
    for n_rx = 1:Me_META_ATOMS_PER_LAYER
        for n_tx = 1:Me_META_ATOMS_PER_LAYER
            T_l(n_rx, n_tx) = get_t_element(sim_meta_pos_layer_l(n_rx, :), sim_meta_pos_layer_l_minus_1(n_tx, :), normal_sim_layer_tx_surface, params_ite.LAMBDA_CARRIER, params_ite.A_META_ATOM);
        end
    end
end
