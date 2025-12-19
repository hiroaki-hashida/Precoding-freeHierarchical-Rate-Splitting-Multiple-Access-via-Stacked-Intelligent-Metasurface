function [x, fbest] = spsa_optimize(x0, fhandle, proj, opts)
% x0: 初期ベクトル
% fhandle: @(x) -> f(x)  （スカラー、ここでは min-rate を返す最大化問題）
% proj: @(x) -> x_proj   （制約射影）
% opts: struct('max_iter',50,'a',0.2,'c',0.1,'A',10,'alpha',0.602,'gamma',0.101,'tol',1e-4)

    if ~isfield(opts,'max_iter'), opts.max_iter = 60; end
    if ~isfield(opts,'a'),       opts.a       = 0.2; end
    if ~isfield(opts,'c'),       opts.c       = 0.1; end
    if ~isfield(opts,'A'),       opts.A       = 10; end
    if ~isfield(opts,'alpha'),   opts.alpha   = 0.602; end
    if ~isfield(opts,'gamma'),   opts.gamma   = 0.101; end
    if ~isfield(opts,'tol'),     opts.tol     = 1e-4; end

    x = x0(:);
    fcur = fhandle(x);
    fbest = fcur; xbest = x;

    for k=1:opts.max_iter
        ak = opts.a / (k + opts.A)^opts.alpha;
        ck = opts.c / (k)^opts.gamma;

        % ±1 の同時摂動
        delta = sign(rand(size(x))-0.5); delta(delta==0)=1;

        x_plus  = proj(x + ck .* delta);
        x_minus = proj(x - ck .* delta);

        f_plus  = fhandle(x_plus);
        f_minus = fhandle(x_minus);

        ghat = (f_plus - f_minus) ./ (2*ck) .* (1./delta); % SPSA勾配推定

        % 上昇更新（最大化）
        x_new = proj(x + ak .* ghat);
        f_new = fhandle(x_new);

        % 改善判定＋早期終了
        if f_new > fbest
            fbest = f_new; xbest = x_new;
        end
        if abs(f_new - fcur) < opts.tol
            x = xbest; fcur = fbest; break;
        end
        x = x_new; fcur = f_new;

        % 学習率ダイナミクス（微調整）
        if k>5 && f_new < fbest - 1e-5
            opts.a = max(opts.a*0.9, 1e-3);
        end
    end
    x = xbest; fbest = fcur;
end
