
clear;

filename='result_num_antennas.mat';

load(filename, ...
    'min_rate_Hrsma_no_prec', ...
    'min_rate_rsma_no_prec', ...
    'min_rate_Hrsma_prec', ...
    'min_rate_rsma_prec', ...
    'x_axis_param');


if size(min_rate_Hrsma_prec,1)==1
    % 平均値の計算
    min_rate_Hrsma_no_prec_mean = mean(min_rate_Hrsma_no_prec)*ones(size(min_rate_sim_Hrsma, 1),1);
    min_rate_rsma_no_prec_mean  = mean(min_rate_rsma_no_prec)*ones(size(min_rate_sim_Hrsma, 1),1);
    min_rate_Hrsma_prec_mean    = mean(min_rate_Hrsma_prec)*ones(size(min_rate_sim_Hrsma, 1),1);
    min_rate_rsma_prec_mean     = mean(min_rate_rsma_prec)*ones(size(min_rate_sim_Hrsma, 1),1);
else
    min_rate_Hrsma_no_prec_mean = mean(min_rate_Hrsma_no_prec,2);
    min_rate_rsma_no_prec_mean  = mean(min_rate_rsma_no_prec,2);
    min_rate_Hrsma_prec_mean    = mean(min_rate_Hrsma_prec,2);
    min_rate_rsma_prec_mean     = mean(min_rate_rsma_prec,2);
end

% 縦方向に結合して1つの変数にまとめる
all_min_rate_means = cat(2, min_rate_Hrsma_prec_mean, min_rate_rsma_prec_mean, ...
                            min_rate_Hrsma_no_prec_mean, min_rate_rsma_no_prec_mean);

x_axis_param = x_axis_param.';