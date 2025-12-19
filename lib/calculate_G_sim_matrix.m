function G_sim = calculate_G_sim_matrix(Phi_list, T_list_inter_layer, params_ite)
    if params_ite.L_SIM_LAYERS == 0
        G_sim = eye(params_ite.Me_META_ATOMS_PER_LAYER, 'like', 1i); return;
    end
    G_sim = Phi_list{1};
    for l = 2:params_ite.L_SIM_LAYERS
        G_sim = Phi_list{l} * T_list_inter_layer{l-1} * G_sim;
    end
end
