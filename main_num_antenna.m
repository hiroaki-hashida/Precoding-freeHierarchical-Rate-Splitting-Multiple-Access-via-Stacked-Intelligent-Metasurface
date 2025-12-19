%%
clear; clc;
format long;

% 乱数生成器を初期化 (再現性のため)
rng(2025); 

% --- パス設定 ---
addpath(genpath('lib'));

%% parameter

run("parameters.m")

min_rate_Hrsma_no_prec = zeros(100,mean_ite);
min_rate_rsma_no_prec  = zeros(100,mean_ite);

min_rate_Hrsma_prec  = zeros(100,mean_ite);
min_rate_rsma_prec   = zeros(100,mean_ite);



%%
x_axis_param = 1:80;
parfor k = 1:mean_ite
    fprintf('k = %d\n', k);

    ue_positions_main = get_ue_positions(params.K_USERS_MAIN, SIM_pos, UE_MAX_RADIUS, UE_height, ...
                                             UE_DISTRIBUTION_TYPE, params.NUM_UE_CLUSTERS, ...
                                             params.CLUSTER_CENTER_SPREAD_FACTOR, params.CLUSTER_RADIUS_FACTOR, params.Q_degree,cluster_centers);

    for j = x_axis_param
        J = j^2;
        fprintf('k = %d j = %d\n', k, j);
        params_ite = params;
        params_ite.num_antenna_Hrsma = J;
        params_ite.num_antenna_rsma = J;

        if J < params.num_RF_Hrsma
            % 実装上、同時送信ストリーム数 < RF本数 だとRSMA/HRSMAが成立しないためスキップ
            continue;
        end

        bs_ant_pos_Hrsma_non_prec = get_bs_antenna_positions(params.num_RF_Hrsma, params.BS_pos, params.BS_ANTENNA_SPACING);
        bs_ant_pos_rsma_non_prec = get_bs_antenna_positions(params.num_RF_rsma, params.BS_pos, params.BS_ANTENNA_SPACING);
        bs_ant_pos_Hrsma_prec = get_bs_antenna_positions(params_ite.num_antenna_Hrsma, params.BS_pos, params.BS_ANTENNA_SPACING);
        bs_ant_pos_rsma_prec = get_bs_antenna_positions(params_ite.num_antenna_rsma, params.BS_pos, params.BS_ANTENNA_SPACING);
                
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
save('result_num_antennas.mat', ...
     'min_rate_Hrsma_no_prec', ...
     'min_rate_rsma_no_prec', ...
     'min_rate_Hrsma_prec', ...
     'min_rate_rsma_prec', 'x_axis_param');   
%%
min_rate_Hrsma_no_prec_mean = mean(min_rate_Hrsma_no_prec,2);
min_rate_rsma_no_prec_mean = mean(min_rate_rsma_no_prec,2);
min_rate_Hrsma_prec_mean = mean(min_rate_Hrsma_prec,2);
min_rate_rsma_prec_mean = mean(min_rate_rsma_prec,2);

x = (1:100).^2;

% それぞれの系列をプロット
% 元のプロット
figure;
plot(x, min_rate_Hrsma_no_prec_mean, '--^', 'LineWidth', 1.5); hold on;
plot(x, min_rate_rsma_no_prec_mean, '--v', 'LineWidth', 1.5);
plot(x, min_rate_Hrsma_prec_mean, ':d', 'LineWidth', 1.5);
plot(x, min_rate_rsma_prec_mean, ':x', 'LineWidth', 1.5);

% 軸ラベルと凡例
xlabel('num antennas');   % ← xの意味を明確化
ylabel('Minimum Rate [bps/Hz]');
title('Minimum Rate vs. SIM grid size');
legend({'HRSMA (prec)', 'RSMA (prec)'}, ...
       'Location', 'best');
grid on;
