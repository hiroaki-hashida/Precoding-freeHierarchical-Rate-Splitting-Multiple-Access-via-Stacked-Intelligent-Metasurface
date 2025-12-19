%%
clear; clc;
format long;

% 乱数生成器を初期化 (再現性のため)
rng(2025); 

% --- パス設定 ---
addpath(genpath('lib'));

%% parameter
run("parameters.m")

params.MAX_ITERATIONS = 50000;
%%
% UE位置
ue_positions_main = get_ue_positions(params.K_USERS_MAIN, SIM_pos, UE_MAX_RADIUS, UE_height, ...
                                     UE_DISTRIBUTION_TYPE, params.NUM_UE_CLUSTERS, ...
                                     params.CLUSTER_CENTER_SPREAD_FACTOR, params.CLUSTER_RADIUS_FACTOR, params.Q_degree,cluster_centers);

% BSアンテナ位置，チャネル
bs_ant_positions_forSIM = get_bs_antenna_positions(params.NUM_BS_ANTENNAS, params.BS_pos, params.BS_ANTENNA_SPACING);


%%
x_axis_param = [1,4,7,10];
num_iteration = 50001;
min_rate_sim_Hrsma = zeros(4,num_iteration);
min_rate_history = zeros(4,num_iteration);

for j = x_axis_param
    fprintf('j = %d\n', j);
    params_ite = params;
    params_ite.L_SIM_LAYERS=j;
    
    %% --- SIM ---
    [inter_sim_channel, sim_layer_positions] = get_sim_layer_channel(params_ite,normal_sim_layer_tx_surface);
    bs_sim_channel = get_t_s_1_vectors(bs_ant_positions_forSIM, sim_layer_positions{1}, normal_bs_array_plane, params_ite.NUM_BS_ANTENNAS, params_ite).';%BS-SIMチャネル
    sim_ue_channel = get_h_k_L_vectors(sim_layer_positions{end}, ue_positions_main, K_USERS_MAIN, params_ite);%SIM-UEチャネル

    %% 1) SIM-RSMA 系（イテレーションあり）
    min_rate_sim_Hrsma_ite = zeros(ite,1);
    min_rate_sim_rsma_ite  = zeros(ite,1);
    min_rate_history_temp = zeros(ite,num_iteration);
    for ii = 1:ite
        % 1-a) 階層型 SIM-RSMA（高速化版：SPSA + 高速グルーピング）
        [min_rate_sim_Hrsma_ite(ii), min_rate_history_temp(ii,:)] = alternating_optimization_hierarchical_sim_rsma_convergence( ...
            params.K_USERS_MAIN, params.N_GROUPS_MAIN, ...
            inter_sim_channel, bs_sim_channel, sim_ue_channel, ...
            params_ite);
    end
    min_rate_history(j,:) = mean(min_rate_history_temp,1);

end

    

%%
save('result_convergence.mat', ...
     'min_rate_sim_Hrsma', ...
     'min_rate_history', ...
     'x_axis_param');   
%%
min_rate_sim_Hrsma_mean = mean(min_rate_sim_Hrsma, 2);

x = 1:num_iteration;

% それぞれの系列をプロット
% 元のプロット
figure;
plot(x, min_rate_history(1,:), '-o', 'LineWidth', 1.5); hold on;
plot(x, min_rate_history(4,:), '-o', 'LineWidth', 1.5);
plot(x, min_rate_history(7,:), '-o', 'LineWidth', 1.5);
plot(x, min_rate_history(10,:), '-o', 'LineWidth', 1.5);

% 軸ラベルと凡例
xlabel('num iterations');   % x軸の意味を明確に
ylabel('Minimum Rate [bps/Hz]');
legend({'1', '4', '7', '10'}, ...
       'Location', 'best');
grid on;
