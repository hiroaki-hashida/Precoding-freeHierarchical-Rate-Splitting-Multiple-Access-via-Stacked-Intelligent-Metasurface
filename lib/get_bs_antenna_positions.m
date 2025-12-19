function positions = get_bs_antenna_positions(num_BS_antenna, bs_pos, BS_antenna_spacing)
% 平面アレー（y–z平面, 法線は +x 方向想定）で BS アンテナ要素を配置します。
% 要素数が平方数でない場合は、ceil(sqrt(M))^2 の格子を作り、
% 中心からの距離が大きい順に余剰要素を削って「欠けた配列」を作ります。
%
% 入力:
%   num_BS_antenna      : 配置したいアンテナ本数 (M)
%   bs_pos              : [x0, y0, z0] BSの基準位置（面の中心）
%   BS_antenna_spacing  : 格子間隔（y,z 方向のピッチ）
%
% 出力:
%   positions           : [M x 3] 各アンテナの (x,y,z) 座標

    if num_BS_antenna <= 0
        positions = zeros(0,3);
        return;
    end

    % --- 正方格子サイズの決定 ---
    N = ceil(sqrt(num_BS_antenna));   % 辺長
    M_full = N^2;                      % 仮の総セル数
    num_remove = M_full - num_BS_antenna;

    % --- 中心 bs_pos を基準に y-z の格子を作成（等間隔, 中心化） ---
    y0 = bs_pos(2);
    z0 = bs_pos(3);
    half = (N-1)/2;

    offs = (-half:half) * BS_antenna_spacing;  % 対称オフセット
    [Yg, Zg] = meshgrid(offs, offs);           % N×N

    % 平面は y-z に張る。x は全て同じ（bs_pos(1)）
    Xg = bs_pos(1) * ones(numel(Yg), 1);
    Yg = y0 + Yg(:);
    Zg = z0 + Zg(:);

    % --- 余剰セルの削除規則：中心からの半径が大きい順に削除（角→辺→中心） ---
    % これにより、例: 7本なら 3x3 から遠い2点（多くは角）が欠けた形になります。
    r2 = (Yg - y0).^2 + (Zg - z0).^2;                 % 中心からの距離^2
    [~, idx_desc] = sort(r2, 'descend');              % 遠い順
    mask = true(M_full,1);
    if num_remove > 0
        mask(idx_desc(1:num_remove)) = false;         % 余剰を削る
    end

    Y_keep = Yg(mask);
    Z_keep = Zg(mask);

    % （見やすさのため）y→z の昇順で整列
    keep_idx = sortrows([(1:numel(Y_keep))', Y_keep, Z_keep], [2 3]);
    Y_keep = Y_keep(keep_idx(:,1));
    Z_keep = Z_keep(keep_idx(:,1));

    % 出力（x は一定）
    positions = [ ...
        bs_pos(1)*ones(num_BS_antenna,1), ...
        Y_keep, ...
        Z_keep ...
    ];
end

%{
function positions = get_bs_antenna_positions(num_BS_antenna, bs_pos, BS_antenna_spacing)
    positions = zeros(num_BS_antenna, 3);
    center_y = bs_pos(2);
    center_z = bs_pos(3);
    for i = 1:num_BS_antenna
        positions(i, 2) = center_y;
        positions(i, 3) = center_z + (i - 1 - (num_BS_antenna - 1) / 2) * BS_antenna_spacing;
    end
    positions(:, 1) = bs_pos(1);
end
%}