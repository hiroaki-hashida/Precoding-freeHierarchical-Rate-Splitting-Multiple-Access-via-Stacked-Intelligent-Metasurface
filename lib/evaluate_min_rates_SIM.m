function [min_rate_sim_Hrsma_val, min_rate_sim_rsma_val] = evaluate_min_rates_SIM( ...
              ite, inter_sim_channel, bs_sim_channel, sim_ue_channel, params)
%=========================================================================%
%  各種 RSMA／SIM-RSMA 方式の最小レートを一括計算するユーティリティ
%
%  返り値
%   - min_rate_sim_Hrsma_val      : 階層型 SIM-RSMA の最小レート
%   - min_rate_sim_rsma_val       : SIM 支援 非階層型 RSMA の最小レート
%   - min_rate_Hrsma_no_prec_val  : 従来型 階層 RSMA（プリコーディング無）
%   - min_rate_rsma_no_prec_val   : 従来型 非階層 RSMA（プリコーディング無）
%   - min_rate_Hrsma_prec_val     : 従来型 階層 RSMA（プリコーディング最適化）
%   - min_rate_rsma_prec_val      : 従来型 非階層 RSMA（プリコーディング最適化）
%   - s_phys_struct               : 物理ストリーム数などを必要に応じて返却
%=========================================================================%
    
    %% 1) SIM-RSMA 系（イテレーションあり）
    min_rate_sim_Hrsma_ite = zeros(ite,1);
    min_rate_sim_rsma_ite  = zeros(ite,1);
    
    for ii = 1:ite
        % 1-a) 階層型 SIM-RSMA（高速化版：SPSA + 高速グルーピング）
        [min_rate_sim_Hrsma_ite(ii),~] = alternating_optimization_hierarchical_sim_rsma( ...
            params.K_USERS_MAIN, params.N_GROUPS_MAIN, ...
            inter_sim_channel, bs_sim_channel, sim_ue_channel, ...
            params);
    
        % 1-b) SIM 支援 非階層型 RSMA（SPSA）
        min_rate_sim_rsma_ite(ii)  = run_sim_aided_non_hierarchical_rsma( ...
            params.K_USERS_MAIN, ...
            inter_sim_channel, bs_sim_channel, sim_ue_channel, ...
            params);
    end
    
    min_rate_sim_Hrsma_val = max(min_rate_sim_Hrsma_ite);
    min_rate_sim_rsma_val  = max(min_rate_sim_rsma_ite);
   
end
