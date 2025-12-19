function plot_bs_sim_ue_3d(bs_ant_positions, sim_layer_positions, ue_positions, n_bs, n_sim, lambda_c)
% bs_ant_positions : [N_b x 3]  BSアンテナ各素子の座標
% sim_layer_positions : {L}     各セルに [Me x 3] （メタアトム座標）
% ue_positions : [K x 3]        UE座標
% n_bs : [1 x 3]                BSアレイ面の法線ベクトル
% n_sim: [1 x 3]                SIM面の法線ベクトル（層で共通を想定）
% lambda_c : double             矢印のスケールに使用

    figure; hold on; grid on; box on; view(45,25);
    xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]');
    title('3D mapping of BS / SIM / UE');
    axis equal;

    % --- BS アンテナ素子
    if ~isempty(bs_ant_positions)
        s1 = scatter3(bs_ant_positions(:,1), bs_ant_positions(:,2), bs_ant_positions(:,3), ...
                      45, '^', 'filled', 'DisplayName','BS antennas');
        % BS 面の代表位置（重心）と法線
        bs_ctr = mean(bs_ant_positions, 1);
        quiver3(bs_ctr(1), bs_ctr(2), bs_ctr(3), ...
                n_bs(1), n_bs(2), n_bs(3), 2*lambda_c, ...
                'LineWidth',1.8, 'MaxHeadSize',1.2, 'DisplayName','BS normal');
    end

    % --- SIM 各層メタアトム
    L = numel(sim_layer_positions);
    for ell = 1:L
        P = sim_layer_positions{ell};
        if isempty(P), continue; end

        % メタアトムをプロット（点が多いのでマーカー小さめ）
        scatter3(P(:,1), P(:,2), P(:,3), 20, '.', 'DisplayName',sprintf('SIM layer %d atoms', ell));

        % 層の外形ガイド（薄い枠）※格子なのでmin/max箱でOK
        px = [min(P(:,1)) max(P(:,1)) max(P(:,1)) min(P(:,1))];
        py = [min(P(:,2)) min(P(:,2)) max(P(:,2)) max(P(:,2))];
        pz = mean(P(:,3))*ones(1,4);
        plot3([px px(1)], [py py(1)], [pz pz(1)], '-', 'LineWidth',0.8, 'HandleVisibility','off');

        % 代表点（重心）と法線（全層同一向き想定）
        ctr = mean(P, 1);
        quiver3(ctr(1), ctr(2), ctr(3), ...
                n_sim(1), n_sim(2), n_sim(3), 2*lambda_c, ...
                'LineWidth',1.2, 'MaxHeadSize',5.0, ...
                'DisplayName', sprintf('SIM normal (L=%d)', ell));
    end
    
    % --- UE
    if ~isempty(ue_positions)
        s3 = scatter3(ue_positions(:,1), ue_positions(:,2), ue_positions(:,3), ...
                      60, 'o', 'LineWidth',1.2, 'DisplayName','UEs');
        % ラベル（近すぎると重なるので少し上にずらす）
        for k = 1:size(ue_positions,1)
            text(ue_positions(k,1), ue_positions(k,2), ue_positions(k,3)+0.5, ...
                 sprintf('UE%d', k), 'FontSize',10, 'HorizontalAlignment','center');
        end
    end
    

    legend('Location','bestoutside');
end