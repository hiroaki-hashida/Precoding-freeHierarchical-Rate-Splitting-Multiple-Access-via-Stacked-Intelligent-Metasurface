%{
function t_elem = get_t_element(pos_rx, n_rx, pos_tx, n_tx, lambda, dA, use_rx_cosine)
% pos_*: [x;y;z], 単位m。n_*: 単位法線ベクトル（送受とも面の外向き）
% lambda: 波長[m], dA: メタアトム面積[m^2]
% use_rx_cosine: 受側の斜入射因子も掛けるか（true/false）

    k = 2*pi/lambda;
    r_vec = pos_rx - pos_tx;
    r = norm(r_vec);
    if r < 1e-9, t_elem = 0; return; end

    u = r_vec / r;                 % 送→受の単位方向
    cos_tx = max(0, dot(u, n_tx)); % 送側のobliquity（背面は0）
    if use_rx_cosine
        % 観測点側は、入射方向は -u（受面の外向き法線と成す角）
        cos_rx = max(0, dot(-u, n_rx));
    else
        cos_rx = 1.0;
    end

    t_elem = dA * (cos_tx * cos_rx) * exp(1i*k*r) / (1i*lambda*r);
end
%}

function t_elem = get_t_element(pos_rx, pos_tx, normal_tx, lambda_carrier, A_meta_atom)
    prop_vec = pos_rx - pos_tx;
    dist = norm(prop_vec);
    if dist < 1e-9
        t_elem = 0 + 0i; return;
    end
    propagation_direction = prop_vec / dist;
    cos_xi = dot(propagation_direction, normal_tx);
    if cos_xi <= 0
        t_elem = 0 + 0i; return;
    end
    t_elem = (A_meta_atom * cos_xi / dist) * (1 / (2 * pi * dist) - 1i / lambda_carrier) * exp(1i * 2 * pi * dist / lambda_carrier);
    %t_elem = (A_meta_atom * cos_xi) * (1i / (lambda_carrier*dist)) * exp(1i * 2 * pi * dist / lambda_carrier);
end


