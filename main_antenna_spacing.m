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

min_rate_Hrsma_no_prec = zeros(4,20,mean_ite);
min_rate_rsma_no_prec  = zeros(4,20,mean_ite);

min_rate_Hrsma_prec  = zeros(4,20,mean_ite);
min_rate_rsma_prec   = zeros(4,20,mean_ite);


%%
% UE位置
ue_positions_main = get_ue_positions(params.K_USERS_MAIN, SIM_pos, UE_MAX_RADIUS, UE_height, ...
                                     UE_DISTRIBUTION_TYPE, params.NUM_UE_CLUSTERS, ...
                                     params.CLUSTER_CENTER_SPREAD_FACTOR, params.CLUSTER_RADIUS_FACTOR, params.Q_degree,cluster_centers);

% BSアンテナ位置，チャネル
[inter_sim_channel, sim_layer_positions] = get_sim_layer_channel(params,normal_sim_layer_tx_surface);
sim_ue_channel = get_h_k_L_vectors(sim_layer_positions{end}, ue_positions_main, K_USERS_MAIN, params);%SIM-UEチャネル

%%

mean_ite = 64*10;

x_axis_param = LAMBDA_CARRIER/6:LAMBDA_CARRIER/6:3*LAMBDA_CARRIER;
iteration = length(x_axis_param);
antenna_param = [50,100,1000,5000];

parfor k = 1:mean_ite
    fprintf('k = %d\n', k);

    for j = 1:iteration
        fprintf('k = %d j = %d\n', k, j);
        params_ite = params;
        params_ite.BS_ANTENNA_SPACING = x_axis_param(j);

        for n=1:4
            params_ite.num_antenna_Hrsma = antenna_param(n);
            params_ite.num_antenna_rsma = antenna_param(n);

            bs_ant_pos_Hrsma_prec = get_bs_antenna_positions(params_ite.num_antenna_Hrsma, params.BS_pos, params_ite.BS_ANTENNA_SPACING);
            bs_ant_pos_rsma_prec = get_bs_antenna_positions(params_ite.num_antenna_rsma, params.BS_pos, params_ite.BS_ANTENNA_SPACING);
            bs_ant_pos_Hrsma_non_prec = get_bs_antenna_positions(params.num_RF_Hrsma, params.BS_pos, params_ite.BS_ANTENNA_SPACING);
            bs_ant_pos_rsma_non_prec = get_bs_antenna_positions(params.num_RF_rsma, params.BS_pos, params_ite.BS_ANTENNA_SPACING);
    
            H_Hrsma = get_bs_to_ue_direct_channels(bs_ant_pos_Hrsma_prec, ue_positions_main, params.K_USERS_MAIN, params_ite.num_antenna_Hrsma, params_ite);
            H_rsma = get_bs_to_ue_direct_channels(bs_ant_pos_rsma_prec, ue_positions_main, params.K_USERS_MAIN, params_ite.num_antenna_rsma, params_ite);
            H_no_prec_Hrsma = get_bs_to_ue_direct_channels(bs_ant_pos_Hrsma_non_prec, ue_positions_main, K_USERS_MAIN, num_RF_Hrsma, params_ite);
            H_no_prec_rsma = get_bs_to_ue_direct_channels(bs_ant_pos_rsma_non_prec, ue_positions_main, K_USERS_MAIN, num_RF_rsma, params_ite);
            
            %% --- no SIM ---
            [min_rate_Hrsma_no_prec(n,j,k), min_rate_rsma_no_prec(n,j,k), min_rate_Hrsma_prec(n,j,k), min_rate_rsma_prec(n,j,k)] = ...
                evaluate_min_rates_noSIM(H_no_prec_Hrsma, H_no_prec_rsma, H_Hrsma, H_rsma, params_ite);
        end
        
    end
    
end
%%
save('result_antenna_spacing_nonSIM.mat', ...
     'min_rate_Hrsma_no_prec', ...
     'min_rate_rsma_no_prec', ...
     'min_rate_Hrsma_prec', ...
     'min_rate_rsma_prec', 'x_axis_param');   
%%
min_rate_Hrsma_no_prec_mean = mean(min_rate_Hrsma_no_prec, 2);
min_rate_rsma_no_prec_mean = mean(min_rate_rsma_no_prec, 2);
min_rate_Hrsma_prec_mean = mean(min_rate_Hrsma_prec, 2);
min_rate_rsma_prec_mean = mean(min_rate_rsma_prec, 2);

x = 1:20;

% それぞれの系列をプロット
% 元のプロット
figure;
plot(x, min_rate_Hrsma_no_prec_mean(1,:), '--^', 'LineWidth', 1.5);hold on;
plot(x, min_rate_Hrsma_no_prec_mean(2,:), '--^', 'LineWidth', 1.5);
plot(x, min_rate_Hrsma_no_prec_mean(3,:), '--^', 'LineWidth', 1.5);
plot(x, min_rate_rsma_no_prec_mean(1,:), '--v', 'LineWidth', 1.5);
plot(x, min_rate_Hrsma_prec_mean(1,:), ':d', 'LineWidth', 1.5);
plot(x, min_rate_Hrsma_prec_mean(2,:), ':d', 'LineWidth', 1.5);
plot(x, min_rate_Hrsma_prec_mean(3,:), ':d', 'LineWidth', 1.5);
plot(x, min_rate_rsma_prec_mean(1,:), ':x', 'LineWidth', 1.5);

% 軸ラベルと凡例
xlabel('antenna spacing');   % x軸の意味を明確に
ylabel('Minimum Rate [bps/Hz]');
title('Minimum Rate vs. SIM grid size');
grid on;
