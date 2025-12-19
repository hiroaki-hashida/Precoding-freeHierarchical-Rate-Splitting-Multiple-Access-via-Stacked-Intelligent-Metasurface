function [min_rate_Hrsma_no_prec, min_rate_rsma_no_prec, ...
          min_rate_Hrsma_prec,   min_rate_rsma_prec] = evaluate_min_rates_noSIM( ...
    H_no_prec_Hrsma, H_no_prec_rsma, H_Hrsma, H_rsma, params)

% --- SIMなし・ノンプリ（参照） ---
min_rate_Hrsma_no_prec = run_conventional_rsma_no_precoding_hier( ...
    params.K_USERS_MAIN, params.N_GROUPS_MAIN, H_no_prec_Hrsma, params);

min_rate_rsma_no_prec = run_conventional_rsma_no_precoding_hier( ...
    params.K_USERS_MAIN, 0, H_no_prec_rsma, params);

% --- SIMなし・ハイブリッド ---
% HRSMA（ハイブリッド）
min_rate_Hrsma_prec = run_conventional_rsma_with_hybrid_precoding( ...
    params.K_USERS_MAIN, params.N_GROUPS_MAIN, params.num_antenna_Hrsma, H_Hrsma, params, "HRSMA-hybrid");

% RSMA（ハイブリッド）
min_rate_rsma_prec = run_conventional_rsma_with_hybrid_precoding( ...
    params.K_USERS_MAIN, 0, params.num_antenna_rsma, H_rsma, params, "RSMA-hybrid");

end