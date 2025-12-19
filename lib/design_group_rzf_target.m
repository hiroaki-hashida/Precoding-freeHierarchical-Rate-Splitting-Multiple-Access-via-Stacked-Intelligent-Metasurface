function Vt = design_group_rzf_target(H, K, N, S, groups, params)
    L = 1+N+K;
    Vt = zeros(S, L, 'like', 1i);
    idx_c = 1; idx_g0 = 2; idx_p0 = 1+N+1;

    % Common（全ユーザ平均のMF）
    hbar_all = mean(H,1).';
    if norm(hbar_all)>1e-9, Vt(:,idx_c) = hbar_all / norm(hbar_all);
    else, Vt(1,idx_c) = 1; end

    % 正則化係数
    if L>0
        alpha = params.RZF_ALPHA_COEFF * params.NOISE_VARIANCE / (params.TOTAL_POWER_PT / L);
    else
        alpha = params.RZF_ALPHA_COEFF * params.NOISE_VARIANCE;
    end

    % Group （モード切替）
    mode = params.GROUP_PRECODER_MODE;
    for n=1:N
        Gn = groups{n};
        if isempty(Gn), Vt(1,idx_g0+n-1)=1; continue; end
        hbar_n = mean(H(Gn,:),1).';

        switch mode
            case "MF"
                v = hbar_n;

            case "RZF-orth"
                others = setdiff(1:K, Gn);
                if ~isempty(others)
                    Hnon = H(others,:);
                    A = Hnon*Hnon' + alpha*eye(size(Hnon,1));
                    Pperp = eye(S,'like',1i) - (Hnon'/A)*Hnon;
                    v = Pperp*hbar_n;
                else
                    v = hbar_n;
                end

            case "RZF-reg"
                Hn = H(Gn,:);
                v = (Hn'*Hn + alpha*eye(S)) \ hbar_n;

            otherwise
                v = hbar_n;
        end
        if norm(v)>1e-9, Vt(:,idx_g0+n-1) = v/norm(v);
        else, Vt(1,idx_g0+n-1)=1; end
    end

    % Private（RZF, fallback MF）
    if K>0
        try
            P = H' / (H*H' + alpha*eye(K));
        catch
            P = H';
        end
        for k=1:K
            v = P(:,k);
            if norm(v)>1e-9, Vt(:,idx_p0+k-1) = v/norm(v);
            else, Vt(mod(k-1,S)+1, idx_p0+k-1)=1; end
        end
    end
end
