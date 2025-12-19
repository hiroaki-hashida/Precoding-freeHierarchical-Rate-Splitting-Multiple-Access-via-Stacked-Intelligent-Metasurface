function best_groups = refine_user_groups_locally_greedy(groups, p, Heff, K, N, noise_var, params)
    if N<=1, best_groups = groups; return; end
    best_groups = groups;
    Rcur = calculate_sinrs_rates(p, Heff, best_groups, K, N, noise_var);
    if isempty(Rcur), return; end
    minr_best = min(Rcur);

    for it=1:params.GROUP_REFINEMENT_ITERATIONS
        changed = false;
        [~, bottleneck] = min(Rcur);
        g0 = -1;
        for g=1:numel(best_groups)
            if ismember(bottleneck, best_groups{g}), g0=g; break; end
        end
        if g0==-1, break; end
        for g=1:N
            if g==g0, continue; end
            tmp = best_groups;
            tmp{g0}(tmp{g0}==bottleneck) = [];
            tmp{g}  = [tmp{g}, bottleneck];
            Rtmp = calculate_sinrs_rates(p, Heff, tmp, K, N, noise_var);
            if isempty(Rtmp), continue; end
            if min(Rtmp) > minr_best
                minr_best = min(Rtmp);
                best_groups = tmp; Rcur = Rtmp; changed = true;
            end
        end
        if ~changed, break; end
    end
end