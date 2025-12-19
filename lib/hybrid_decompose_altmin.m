function [F_RF, F_BB] = hybrid_decompose_altmin(Vt, S, N_RF, iters)
    [~, L] = size(Vt);
    % 初期：各列の位相をRFへ（N_RF=L前提; 余る場合は先頭L列使用）
    if N_RF < L
        error('N_RF < L（論理ストリーム数）。RSMA/HRSMAが同時送信できません。');
    end
    F_RF = zeros(S, N_RF, 'like', 1i);
    for l=1:L
        v = Vt(:,l);
        if norm(v)<1e-12, v(1)=1; end
        F_RF(:,l) = exp(1i*angle(v)) / sqrt(S);  % unit-modulus
    end
    if N_RF > L
        % 余剰RFはランダム初期化（使わないが直交性を多少確保）
        for l=L+1:N_RF
            F_RF(:,l) = exp(1i*angle(randn(S,1)+1i*randn(S,1))) / sqrt(S);
        end
    end

    reg = 1e-8; % 微小正則化

    % AltMin
    for it=1:iters
        % BB最小二乗（正則化）
        G = (F_RF' * F_RF) + reg*eye(size(F_RF,2),'like',1i);
        F_BB = G \ (F_RF' * Vt);
        % 列正規化をBBに吸収
        Vcur = F_RF*F_BB;
        for l=1:L
            nc = norm(Vcur(:,l));
            if nc>1e-12, F_BB(:,l) = F_BB(:,l)/nc; end
        end
        % RF更新：phase projection
        Grad = Vt * F_BB';          % S x N_RF の目標方向
        F_RF = exp(1i*angle(Grad)) / sqrt(S);
    end
    % 最終：列正規化（正則化込み）
    G = (F_RF' * F_RF) + reg*eye(size(F_RF,2),'like',1i);
    F_BB = G \ (F_RF' * Vt);
    Vcur = F_RF*F_BB;
    for l=1:L
        nc = norm(Vcur(:,l));
        if nc>1e-12, F_BB(:,l) = F_BB(:,l)/nc; end
    end
end