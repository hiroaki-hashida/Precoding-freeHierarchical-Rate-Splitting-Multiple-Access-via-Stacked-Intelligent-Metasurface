function positions = get_sim_meta_atom_positions(layer_idx_1_based, me_y, me_z, sim_pos, meta_spacing, layer_spacing)
    me_total = me_y * me_z;
    positions = zeros(me_total, 3);
    idx = 1;
    for my_idx = 1:me_z
        for mx_idx = 1:me_y
            positions(idx, 2) = sim_pos(2) + (mx_idx - 1 - (me_y - 1) / 2) * meta_spacing;
            positions(idx, 3) = sim_pos(3) + (my_idx - 1 - (me_z - 1) / 2) * meta_spacing;
            idx = idx + 1;
        end
    end
    positions(:, 1) = sim_pos(1) + (layer_idx_1_based - 1) * layer_spacing;
end
