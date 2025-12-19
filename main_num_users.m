%%
clear; clc;
format long;

% 乱数生成器を初期化 (再現性のため)
rng(2025-2); 

% --- パス設定 ---
addpath(genpath('lib'));

%% parameter

run("parameters.m")
min_rate_sim_Hrsma = zeros(20,mean_ite);
min_rate_sim_rsma = zeros(20,mean_ite);

min_rate_Hrsma_no_prec = zeros(20,mean_ite);
min_rate_rsma_no_prec  = zeros(20,mean_ite);

min_rate_Hrsma_prec  = zeros(20,mean_ite);
min_rate_rsma_prec   = zeros(20,mean_ite);


%%

%%
x_axis_param = 3:10;
parfor k = 1:mean_ite
    fprintf('k = %d\n', k);

    for j = x_axis_param
        fprintf('k = %d j = %d\n', k, j);
        params_ite = params;
        params_ite.K_USERS_MAIN = j;

        params_ite.NUM_BS_ANTENNAS = 1 + N_GROUPS_MAIN + params_ite.K_USERS_MAIN;
        params_ite.num_RF_Hrsma = 1 + N_GROUPS_MAIN + params_ite.K_USERS_MAIN;
        params_ite.num_RF_rsma = 1 + params_ite.K_USERS_MAIN;
        params_ite.num_antenna_Hrsma = 1 + N_GROUPS_MAIN + params_ite.K_USERS_MAIN;
        params_ite.num_antenna_rsma = 1 + params_ite.K_USERS_MAIN;

        % UE位置
        ue_positions_main = get_ue_positions(params_ite.K_USERS_MAIN, SIM_pos, UE_MAX_RADIUS, UE_height, ...
                                             UE_DISTRIBUTION_TYPE, params.NUM_UE_CLUSTERS, ...
                                             params.CLUSTER_CENTER_SPREAD_FACTOR, params.CLUSTER_RADIUS_FACTOR, params.Q_degree,cluster_centers);
        
        bs_ant_positions_forSIM = get_bs_antenna_positions(params_ite.NUM_BS_ANTENNAS, params.BS_pos, params.BS_ANTENNA_SPACING);
        [inter_sim_channel, sim_layer_positions] = get_sim_layer_channel(params_ite,normal_sim_layer_tx_surface);
        bs_sim_channel = get_t_s_1_vectors(bs_ant_positions_forSIM, sim_layer_positions{1}, normal_bs_array_plane, params_ite.NUM_BS_ANTENNAS, params_ite).';%BS-SIMチャネル
        
        bs_ant_pos_Hrsma_non_prec = get_bs_antenna_positions(params_ite.num_RF_Hrsma, params.BS_pos, params.BS_ANTENNA_SPACING);
        bs_ant_pos_rsma_non_prec = get_bs_antenna_positions(params_ite.num_RF_rsma, params.BS_pos, params.BS_ANTENNA_SPACING);
        bs_ant_pos_Hrsma_prec = get_bs_antenna_positions(params_ite.num_antenna_Hrsma, params.BS_pos, params.BS_ANTENNA_SPACING);
        bs_ant_pos_rsma_prec = get_bs_antenna_positions(params_ite.num_antenna_rsma, params.BS_pos, params.BS_ANTENNA_SPACING);

        %% --- SIM ---
        sim_ue_channel = get_h_k_L_vectors(sim_layer_positions{end}, ue_positions_main, params_ite.K_USERS_MAIN, params_ite);%SIM-UEチャネル
    
        [min_rate_sim_Hrsma(j,k), min_rate_sim_rsma(j,k)] = ...
                evaluate_min_rates_SIM(ite, inter_sim_channel, bs_sim_channel, sim_ue_channel, params_ite);
        
        %% --- no SIM ---
        H_no_prec_Hrsma = get_bs_to_ue_direct_channels(bs_ant_pos_Hrsma_non_prec, ue_positions_main, params_ite.K_USERS_MAIN, params_ite.num_RF_Hrsma, params_ite);
        H_no_prec_rsma = get_bs_to_ue_direct_channels(bs_ant_pos_rsma_non_prec, ue_positions_main, params_ite.K_USERS_MAIN, params_ite.num_RF_rsma, params_ite);
        H_Hrsma = get_bs_to_ue_direct_channels(bs_ant_pos_Hrsma_prec, ue_positions_main, params_ite.K_USERS_MAIN, params_ite.num_antenna_Hrsma, params_ite);
        H_rsma = get_bs_to_ue_direct_channels(bs_ant_pos_rsma_prec, ue_positions_main, params_ite.K_USERS_MAIN, params_ite.num_antenna_rsma, params_ite);

        [min_rate_Hrsma_no_prec(j,k), min_rate_rsma_no_prec(j,k), min_rate_Hrsma_prec(j,k), min_rate_rsma_prec(j,k)] = ...
                        evaluate_min_rates_noSIM(H_no_prec_Hrsma, H_no_prec_rsma, H_Hrsma, H_rsma, params_ite);
        

    end
    
end
%%
save('result_users_2.mat', ...
     'min_rate_sim_Hrsma', ...
     'min_rate_sim_rsma', ...
     'min_rate_Hrsma_no_prec', ...
     'min_rate_rsma_no_prec', ...
     'min_rate_Hrsma_prec', ...
     'min_rate_rsma_prec', 'x_axis_param');

%%
min_rate_sim_Hrsma_mean = mean(min_rate_sim_Hrsma, 2);
min_rate_sim_rsma_mean = mean(min_rate_sim_rsma, 2);
min_rate_Hrsma_no_prec_mean = mean(min_rate_Hrsma_no_prec,2);
min_rate_rsma_no_prec_mean = mean(min_rate_rsma_no_prec,2);
min_rate_Hrsma_prec_mean = mean(min_rate_Hrsma_prec,2);
min_rate_rsma_prec_mean = mean(min_rate_rsma_prec,2);

x = 1:20;

% それぞれの系列をプロット
% 元のプロット
figure;
plot(x, min_rate_sim_Hrsma_mean, '-o', 'LineWidth', 1.5); hold on;
plot(x, min_rate_sim_rsma_mean, '-s', 'LineWidth', 1.5);
plot(x, min_rate_Hrsma_no_prec_mean, '--^', 'LineWidth', 1.5);
plot(x, min_rate_rsma_no_prec_mean, '--v', 'LineWidth', 1.5);
plot(x, min_rate_Hrsma_prec_mean, ':d', 'LineWidth', 1.5);
plot(x, min_rate_rsma_prec_mean, ':x', 'LineWidth', 1.5);

% 軸ラベルと凡例
xlabel('num users');   % ← xの意味を明確化
ylabel('Minimum Rate [bps/Hz]');
title('Minimum Rate vs. SIM grid size');
legend({'SIM-HRSMA', 'SIM-RSMA', 'HRSMA (no prec)', 'RSMA (no prec)', 'HRSMA (prec)', 'RSMA (prec)'}, ...
       'Location', 'best');
grid on;
