function meas = clusterToMeasurement(z, snr, labels, noiseSigma)
% clusterToMeasurement 把每个 DBSCAN 簇压缩成一个等效量测 (z, R)
%
% 质心：按 SNR 加权平均（角度用 wrapToPiLocal 处理跨 ±pi）
% 协方差：加权样本协方差与雷达单次测量噪声协方差做收缩融合，
%         再保证正定，供后续卡方门限和 EKF 增益使用。
%
% 输入:
%   z         : n x 3 点迹
%   snr       : n x 1 信噪比（dB，仅作相对权重）
%   labels    : n x 1 DBSCAN 标签
%   noiseSigma: 1 x 3 单次量测标准差 [sr, stheta, svr]
% 输出:
%   meas : 结构体数组，字段 z(3x1), R(3x3), nPts, label, meanSnr

    ids = unique(labels);
    ids(ids < 0) = [];
    meas = struct('z', {}, 'R', {}, 'nPts', {}, 'label', {}, 'meanSnr', {});

    floorR = diag(noiseSigma(:).^2);   % 单次量测噪声下限

    for c = ids(:)'
        idx = find(labels == c);
        zc = z(idx, :);
        wc = snr(idx) - min(snr(idx)) + 1;   % 平移成正权重
        wc = wc / sum(wc);

        mu = sum(zc .* repmat(wc(:), 1, 3), 1)';
        mu(2) = wrapToPiLocal(mu(2));

        dz = zc - repmat(mu', size(zc, 1), 1);
        dz(:, 2) = wrapToPiLocal(dz(:, 2));
        if size(zc, 1) > 1
            denom = max(1 - sum(wc.^2), 1e-3);
            S = (dz' * (dz .* repmat(wc(:), 1, 3))) / denom;
        else
            S = zeros(3);
        end

        % 收缩估计：簇内散布 + 单次测量噪声，避免协方差过小导致门限失效
        R = 0.6 * S + 0.4 * floorR;
        R = (R + R') / 2;
        [~, p] = chol(R);
        if p > 0
            R = R + 1e-3 * trace(R) / 3 * eye(3);
        end

        meas(end+1) = struct('z', mu, 'R', R, 'nPts', numel(idx), ...
                             'label', c, 'meanSnr', mean(snr(idx)));
    end
end
