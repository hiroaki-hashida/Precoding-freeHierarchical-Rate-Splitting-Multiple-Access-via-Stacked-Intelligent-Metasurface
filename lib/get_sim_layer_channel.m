function [inter_sim_channel,sim_layer_positions] = get_sim_layer_channel(params_ite,normal_sim_layer_tx_surface)

    sim_layer_positions = cell(1, params_ite.L_SIM_LAYERS);
    for l = 1:params_ite.L_SIM_LAYERS
        sim_layer_positions{l} = get_sim_meta_atom_positions(l, params_ite.Me_X_META_ATOMS, params_ite.Me_Y_META_ATOMS, params_ite.SIM_pos, params_ite.META_ATOM_SPACING, params_ite.SIM_LAYER_SPACING_Z); 
    end
    %SIMの層間チャネル
    inter_sim_channel = cell(1, params_ite.L_SIM_LAYERS - 1);
    if params_ite.L_SIM_LAYERS > 1
        for l_idx = 2:params_ite.L_SIM_LAYERS
            inter_sim_channel{l_idx-1} = get_T_l_matrix(sim_layer_positions{l_idx}, sim_layer_positions{l_idx-1}, normal_sim_layer_tx_surface,params_ite); 
        end
    end
    
end
