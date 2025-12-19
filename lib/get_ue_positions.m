function positions = get_ue_positions( ...
    k_users_cfg, sim_pos_xy_cfg, ue_max_radius_cfg, ue_height_z_cfg, ...
    distribution_type, num_clusters, cluster_center_spread_factor, ...
    cluster_radius_factor, Q_degree, cluster_center_radii)

    positions = zeros(k_users_cfg, 3);

    % 角度制約：y軸正方向(=90°)を中心に±Q度
    Q_rad = Q_degree * pi / 180;
    angle_center = pi/2;  % 90deg

    if strcmp(distribution_type, "clustered")
        if k_users_cfg == 0, positions(:,3)=ue_height_z_cfg; return; end
        actual_num_clusters = num_clusters;%min(num_clusters, k_users_cfg);
        if actual_num_clusters == 0
            distribution_type = "uniform";
        else
            %fprintf('  ユーザー配置: %d個のクラスター (中心角度±%.1f度, UEは半径制約なし)\n', ...
               % actual_num_clusters, Q_degree);

            % --- クラスター中心を y軸±Q度・y>0 の扇形内で生成（中心は半径制約ありのまま）
            if isempty(cluster_center_radii)
                cluster_centers = zeros(actual_num_clusters, 2);
                for i = 1:actual_num_clusters
                    valid = false;
                    while ~valid
                        ang  = (angle_center - Q_rad) + rand() * (2*Q_rad);
                        rad  = (rand()) * (ue_max_radius_cfg-30) * cluster_center_spread_factor + 30;
                        cx   = sim_pos_xy_cfg(1) + rad * cos(ang);
                        cy   = sim_pos_xy_cfg(2) + rad * sin(ang);
                        if cy > 0
                            cluster_centers(i,:) = [cx, cy];
                            valid = true;
                        end
                    end
                end
            else
                for i = 1:actual_num_clusters
                    ang  = (angle_center - Q_rad) + rand() * (2*Q_rad);
                    rad = cluster_center_radii(i);
                    cx   = sim_pos_xy_cfg(1) + rad * cos(ang);
                    cy   = sim_pos_xy_cfg(2) + rad * sin(ang);
                    if cy > 0
                        cluster_centers(i,:) = [cx, cy];
                        valid = true;
                    end
                end
            end

            % 各クラスターにユーザ数を割当
            ue_cluster_radius = cluster_radius_factor; % UEはこれを上限に使うが、全体maxには縛られない
            users_per_cluster = floor(k_users_cfg / actual_num_clusters) * ones(1, actual_num_clusters);
            for i = 1:mod(k_users_cfg, actual_num_clusters), users_per_cluster(i) = users_per_cluster(i) + 1; end

            % --- UE生成：クラスター中心を基準に「y軸±Q度・y>0」。全体max radiusでのクリップはしない。
            user_idx = 1;
            for c = 1:actual_num_clusters
                for i = 1:users_per_cluster(c)
                    if user_idx > k_users_cfg, break; end
                    valid = false;
                    while ~valid
                        ang = (angle_center - Q_rad) + rand() * (2*pi);
                        rad = sqrt(rand()) * ue_cluster_radius;  % クラスタ半径内にばらす
                        pos_x = cluster_centers(c,1) + rad * cos(ang);
                        pos_y = cluster_centers(c,2) + rad * sin(ang);

                        % UEは y>0 のみチェック（全体max半径での縮退・クリップは行わない）
                        if pos_y > 0
                            positions(user_idx,1) = pos_x;
                            positions(user_idx,2) = pos_y;
                            valid = true;
                        end
                    end
                    user_idx = user_idx + 1;
                end
            end
        end
    end

    if strcmp(distribution_type, "uniform")
        %fprintf('  ユーザー配置: 一様ランダム (y軸±%.1f度, y>0, UEは半径制約なし)\n', Q_degree);
        for k = 1:k_users_cfg
            valid = false;
            while ~valid
                ang = (angle_center - Q_rad) + rand() * (2*Q_rad);
                % 一様でもUEはmax半径に縛られない → 半径は任意スケールを選べる設計に
                % 例：最大半径パラメータを使って局所的に広げる（必要に応じて係数を調整）
                rad = sqrt(rand()) * ue_max_radius_cfg; % ここを好みでスケール可能
                pos_x = sim_pos_xy_cfg(1) + rad * cos(ang);
                pos_y = sim_pos_xy_cfg(2) + rad * sin(ang);
                if pos_y > 0
                    positions(k,1) = pos_x;
                    positions(k,2) = pos_y;
                    valid = true;
                end
            end
        end
    end

    positions(:,3) = ue_height_z_cfg;
end
