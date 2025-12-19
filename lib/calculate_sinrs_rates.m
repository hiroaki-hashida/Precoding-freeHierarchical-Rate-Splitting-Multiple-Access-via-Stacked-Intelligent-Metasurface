function [R_total_k, R0, Rn, Rpk] = calculate_sinrs_rates(p, Heff, groups, K, N, noise_var)
    L = 1+N+K;
    p0 = p(1); pg = p(2:1+N); pp = p(1+N+1:end);
    idx_c = 1; idx_g0 = 2; idx_p0 = 1+N+1;

    belong = zeros(K,1);
    for n=1:N
        if n<=numel(groups)
            belong(groups{n}) = n;
        end
    end

    % 【修正】数値下限をnoise依存で設定
    epsd = max(1e-22, 1e-12*noise_var);
    sinr0 = zeros(K,1);
    sinrg = zeros(K,N);
    sinrp = zeros(K,1);

    for k=1:K
        hk = Heff(k,:);

        % Common
        sig = p0*abs(hk(idx_c))^2;
        interf = 0;
        for n=1:N, interf=interf+pg(n)*abs(hk(idx_g0+n-1))^2; end
        for q=1:K, interf=interf+pp(q)*abs(hk(idx_p0+q-1))^2; end
        sinr0(k) = sig/(interf+noise_var+epsd);

        % Group
        for n=1:N
            sig = pg(n)*abs(hk(idx_g0+n-1))^2;
            interf = 0;
            for n2=1:N
                if n2==n, continue; end
                interf = interf + pg(n2)*abs(hk(idx_g0+n2-1))^2;
            end
            for q=1:K
                interf = interf + pp(q)*abs(hk(idx_p0+q-1))^2;
            end
            sinrg(k,n) = sig/(interf+noise_var+epsd);
        end

        % Private
        sig = pp(k)*abs(hk(idx_p0+k-1))^2;
        interf = 0;
        for q=1:K
            if q==k, continue; end
            interf = interf + pp(q)*abs(hk(idx_p0+q-1))^2;
        end
        if N>0
            myg = belong(k);
            for n=1:N
                if n==myg, continue; end
                interf = interf + pg(n)*abs(hk(idx_g0+n-1))^2;
            end
        end
        sinrp(k) = sig/(interf+noise_var+epsd);
    end

    sinr0 = max(sinr0,0); sinrg = max(sinrg,0); sinrp = max(sinrp,0);

    if K>0, R0 = min(log2(1+sinr0)); else, R0=0; end
    Rn = zeros(N,1);
    for n=1:N
        G = groups{n};
        if isempty(G), Rn(n)=0; else, Rn(n) = min(log2(1+sinrg(G,n))); end
    end
    Rpk = log2(1+sinrp);

    R_total_k = zeros(K,1);
    for k=1:K
        rc = (K>0) * (R0/K);
        rg = 0;
        if N>0
            for n=1:N
                if ismember(k, groups{n})
                    gsz = numel(groups{n});
                    if gsz>0, rg = rg + Rn(n)/gsz; end
                    break;
                end
            end
        end
        R_total_k(k) = rc + rg + Rpk(k);
    end
end