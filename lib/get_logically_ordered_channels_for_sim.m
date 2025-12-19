function logical_channels = get_logically_ordered_channels_for_sim(physical_channels, k, n)
    % SIMシナリオでは物理アンテナと論理ストリームが1対1に対応
    % 物理アンテナの順序: [p1..pK, g1..gN, c]
    % 論理ストリームの順序: [c, g1..gN, p1..pK]
    num_logical = 1 + n + k;
    if size(physical_channels, 2) ~= num_logical
        error('Channel dimension mismatch in SIM scenario');
    end
    logical_channels = zeros(k, num_logical, 'like', 1i);
    
    phys_private_indices = 1:k;
    phys_group_indices = k+1 : k+n;
    phys_common_index = k+n+1;

    logical_channels(:, 1) = physical_channels(:, phys_common_index);
    if n > 0, logical_channels(:, 2:1+n) = physical_channels(:, phys_group_indices); end
    if k > 0, logical_channels(:, 1+n+1:end) = physical_channels(:, phys_private_indices); end
end
