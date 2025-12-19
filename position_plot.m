% =========================================================================
% メイン処理 (Main Script)  — 高速化版（SPSA最適化＋高速グルーピング）
% =========================================================================
clear; clc;
format long;

% --- パス設定 ---
addpath(genpath('lib'));

run("parameters.m")

% --- メイン処理開始 ---

ue_positions_main = get_ue_positions(params.K_USERS_MAIN, SIM_pos, UE_MAX_RADIUS, UE_height, ...
                                     UE_DISTRIBUTION_TYPE, params.NUM_UE_CLUSTERS, ...
                                     CLUSTER_CENTER_SPREAD_FACTOR, params.CLUSTER_RADIUS_FACTOR, params.Q_degree,cluster_centers);

%ue_positions_main = [30,30,1.5;33,33,1.5;200,-200,1.5;200,-200,1.5;-30,-30,1.5;-33,-33,1.5];

fprintf('メインユーザー配置タイプ: %s\n', UE_DISTRIBUTION_TYPE);

%%
%% SIM
mean_ite = 18;
ite = 5;

min_rate_sim_Hrsma = zeros(20,mean_ite);
min_rate_sim_rsma = zeros(20,mean_ite);

min_rate_Hrsma_no_prec = zeros(20,mean_ite);
min_rate_rsma_no_prec  = zeros(20,mean_ite);

min_rate_Hrsma_prec  = zeros(20,mean_ite);
min_rate_rsma_prec   = zeros(20,mean_ite);

% BSアンテナ位置
bs_ant_positions_forSIM = get_bs_antenna_positions(params.NUM_BS_ANTENNAS, params.BS_pos, params.BS_ANTENNA_SPACING);


% 必須RF本数（BB自由度）= 1 + N + K
num_RF_Hrsma = 1 + N_GROUPS_MAIN + K_USERS_MAIN;
num_RF_rsma = 1 +  K_USERS_MAIN;

num_antenna_Hrsma = 1 + N_GROUPS_MAIN + K_USERS_MAIN;
num_antenna_rsma = 1 +  K_USERS_MAIN;

bs_ant_pos_Hrsma_non_prec = get_bs_antenna_positions(num_RF_Hrsma, params.BS_pos, params.BS_ANTENNA_SPACING);
bs_ant_pos_rsma_non_prec = get_bs_antenna_positions(num_RF_rsma, params.BS_pos, params.BS_ANTENNA_SPACING);

bs_ant_pos_Hrsma_prec = get_bs_antenna_positions(num_antenna_Hrsma, params.BS_pos, params.BS_ANTENNA_SPACING);
bs_ant_pos_rsma_prec = get_bs_antenna_positions(num_antenna_rsma, params.BS_pos, params.BS_ANTENNA_SPACING);

%%
params_ite = params;
%% --- SIM ---
[inter_sim_channel, sim_layer_positions] = get_sim_layer_channel(params_ite,normal_sim_layer_tx_surface);

plot_bs_sim_ue_3d( ...
    bs_ant_positions_forSIM, ...                 % BSアンテナ要素( Nx3 )
    sim_layer_positions, ...                 % {L}セル, 各セルが( Me_x*Me_y x 3 )
    ue_positions_main, ...                       % Kx3
    normal_bs_array_plane, ...                   % BS面の法線
    normal_sim_layer_tx_surface, ...             % SIM面の法線（全層同一を想定）
    LAMBDA_CARRIER);                             % 矢印スケール用



