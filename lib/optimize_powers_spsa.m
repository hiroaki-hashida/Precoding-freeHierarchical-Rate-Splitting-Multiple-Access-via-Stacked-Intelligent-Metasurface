function [p_opt, best] = optimize_powers_spsa(p0, Heff, groups, K, N, params)
    proj = @(p) project_to_simplex(max(p,0), params.TOTAL_POWER_PT);
    f = @(p) min( calculate_sinrs_rates(p, Heff, groups, K, N, params.NOISE_VARIANCE) );
    spsa.max_iter = max(10, ceil(0.5*params.POWER_OPTIMIZATION_ITERATIONS));
    spsa.a=0.3; spsa.c=0.1; spsa.A=5; spsa.alpha=0.602; spsa.gamma=0.101; spsa.tol=1e-4;

    p = proj(p0(:)); cur = f(p); best=cur; pbest=p;
    for k=1:spsa.max_iter
        ak = spsa.a / (k + spsa.A)^spsa.alpha;
        ck = spsa.c / (k)^spsa.gamma;
        delta = sign(rand(size(p))-0.5); delta(delta==0)=1;
        p_plus  = proj(p + ck.*delta);
        p_minus = proj(p - ck.*delta);
        f_plus  = f(p_plus);
        f_minus = f(p_minus);
        ghat = (f_plus - f_minus) ./ (2*ck) .* (1./delta);
        p_new = proj(p + ak.*ghat);
        cur_new = f(p_new);
        if cur_new > best, best=cur_new; pbest=p_new; end
        if abs(cur_new-cur) < spsa.tol, p=pbest; break; end
        p=p_new; cur=cur_new;
    end
    p_opt = pbest;
end