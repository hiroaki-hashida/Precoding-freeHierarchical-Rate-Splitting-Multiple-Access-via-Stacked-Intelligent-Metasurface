%%
clear; clc;
format long;

% 乱数生成器を初期化 (再現性のため)
rng(2025); 

% --- パス設定 ---
addpath(genpath('lib'));

%% parameter

run("parameters.m")
min_rate_sim_Hrsma = zeros(20,mean_ite);
min_rate_sim_rsma = zeros(20,mean_ite);

min_rate_Hrsma_no_prec = zeros(1,mean_ite);
min_rate_rsma_no_prec  = zeros(1,mean_ite);

min_rate_Hrsma_prec  = zeros(1,mean_ite);
min_rate_rsma_prec   = zeros(1,mean_ite);


%%
% UE位置
ue_positions_main = get_ue_positions(params.K_USERS_MAIN, SIM_pos, UE_MAX_RADIUS, UE_height, ...
                                     UE_DISTRIBUTION_TYPE, params.NUM_UE_CLUSTERS, ...
                                     params.CLUSTER_CENTER_SPREAD_FACTOR, params.CLUSTER_RADIUS_FACTOR, params.Q_degree,cluster_centers);

% BSアンテナ位置，チャネル
bs_ant_positions_forSIM = get_bs_antenna_positions(params.NUM_BS_ANTENNAS, params.BS_pos, params.BS_ANTENNA_SPACING);

bs_ant_pos_Hrsma_non_prec = get_bs_antenna_positions(params.num_RF_Hrsma, params.BS_pos, params.BS_ANTENNA_SPACING);
bs_ant_pos_rsma_non_prec = get_bs_antenna_positions(params.num_RF_rsma, params.BS_pos, params.BS_ANTENNA_SPACING);

bs_ant_pos_Hrsma_prec = get_bs_antenna_positions(params.num_antenna_Hrsma, params.BS_pos, params.BS_ANTENNA_SPACING);
bs_ant_pos_rsma_prec = get_bs_antenna_positions(params.num_antenna_rsma, params.BS_pos, params.BS_ANTENNA_SPACING);

x_axis_param = LAMBDA_CARRIER/12:LAMBDA_CARRIER/24:LAMBDA_CARRIER;
iteration = length(x_axis_param);
%%
parfor k = 1:mean_ite
    fprintf('k = %d\n', k);

    for j = 1:iteration
        fprintf('k = %d j = %d\n', k, j);
        params_ite = params;
        params_ite.SIM_LAYER_SPACING_Z = x_axis_param(j);
        
        %% --- SIM ---
        [inter_sim_channel, sim_layer_positions] = get_sim_layer_channel(params_ite,normal_sim_layer_tx_surface);
        bs_sim_channel = get_t_s_1_vectors(bs_ant_positions_forSIM, sim_layer_positions{1}, normal_bs_array_plane, params_ite.NUM_BS_ANTENNAS, params_ite).';%BS-SIMチャネル
        sim_ue_channel = get_h_k_L_vectors(sim_layer_positions{end}, ue_positions_main, K_USERS_MAIN, params_ite);%SIM-UEチャネル
    
        [min_rate_sim_Hrsma(j,k), min_rate_sim_rsma(j,k)] = ...
                evaluate_min_rates_SIM(ite, inter_sim_channel, bs_sim_channel, sim_ue_channel, params_ite);

    end
    %% --- no SIM ---
    H_no_prec_Hrsma = get_bs_to_ue_direct_channels(bs_ant_pos_Hrsma_non_prec, ue_positions_main, K_USERS_MAIN, num_RF_Hrsma, params);
    H_no_prec_rsma = get_bs_to_ue_direct_channels(bs_ant_pos_rsma_non_prec, ue_positions_main, K_USERS_MAIN, num_RF_rsma, params);
    H_Hrsma = get_bs_to_ue_direct_channels(bs_ant_pos_Hrsma_prec, ue_positions_main, params.K_USERS_MAIN, params.num_antenna_Hrsma, params);
    H_rsma = get_bs_to_ue_direct_channels(bs_ant_pos_rsma_prec, ue_positions_main, params.K_USERS_MAIN, params.num_antenna_rsma, params);
    
    [min_rate_Hrsma_no_prec(k), min_rate_rsma_no_prec(k), min_rate_Hrsma_prec(k), min_rate_rsma_prec(k)] = ...
        evaluate_min_rates_noSIM(H_no_prec_Hrsma, H_no_prec_rsma, H_Hrsma, H_rsma, params);
    
end
%%
save('result_layer_spacing.mat', ...
     'min_rate_sim_Hrsma', ...
     'min_rate_sim_rsma', ...
     'min_rate_Hrsma_no_prec', ...
     'min_rate_rsma_no_prec', ...
     'min_rate_Hrsma_prec', ...
     'min_rate_rsma_prec', 'x_axis_param');   

%%
min_rate_sim_Hrsma_mean = mean(min_rate_sim_Hrsma, 2);
min_rate_sim_rsma_mean = mean(min_rate_sim_rsma, 2);
min_rate_Hrsma_no_prec_mean = mean(min_rate_Hrsma_no_prec) * ones(length(min_rate_sim_Hrsma_mean), 1);
min_rate_rsma_no_prec_mean = mean(min_rate_rsma_no_prec) * ones(length(min_rate_sim_Hrsma_mean), 1);
min_rate_Hrsma_prec_mean = mean(min_rate_Hrsma_prec) * ones(length(min_rate_sim_Hrsma_mean), 1);
min_rate_rsma_prec_mean = mean(min_rate_rsma_prec) * ones(length(min_rate_sim_Hrsma_mean), 1);

x = x_axis_param;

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
xlabel('num layer spacing');   % x軸の意味を明確に
ylabel('Minimum Rate [bps/Hz]');
title('Minimum Rate vs. SIM grid size');
legend({'SIM-HRSMA', 'SIM-RSMA', 'HRSMA (no prec)', 'RSMA (no prec)', 'HRSMA (prec)', 'RSMA (prec)'}, ...
       'Location', 'best');
grid on;
