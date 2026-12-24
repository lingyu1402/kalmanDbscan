function labels = dbscanPolar(z, scale, epsRadius, minPts)
% dbscanPolar 在极坐标量测空间 [r, theta, vr] 上做 DBSCAN 聚类
%
% 关键：三个量纲完全不同，必须先按 scale = [sr, stheta, svr] 归一化，
% 否则距离被范围维（几十米）主导，角度和速度维不起作用。
% 角度维的差值用 wrapToPiLocal 处理 ±pi 跨越问题。
%
% 输入:
%   z        : n x 3 量测点 [r(m), theta(rad), vr(m/s)]
%   scale    : 1 x 3 各维归一化尺度
%   epsRadius: 归一化空间中的邻域半径
%   minPts   : 核心点所需的最少邻域点数（含自身）
% 输出:
%   labels   : n x 1 标签，-1 为噪声点，正整数为簇号

    n = size(z, 1);
    labels = zeros(n, 1);   % 0=未访问, -1=噪声, >0=簇号

    if n == 0
        return;
    end

    % 预先算两两归一化距离矩阵，避免内层循环重复计算
    D = inf(n, n);
    for i = 1:n-1
        for j = i+1:n
            dRaw = [(z(i,1) - z(j,1)) / scale(1), ...
                    wrapToPiLocal(z(i,2) - z(j,2)) / scale(2), ...
                    (z(i,3) - z(j,3)) / scale(3)];
            D(i, j) = norm(dRaw);
            D(j, i) = D(i, j);
        end
    end

    clusterId = 0;
    for i = 1:n
        if labels(i) ~= 0
            continue;
        end
        neighbors = find(D(i, :) <= epsRadius);
        if numel(neighbors) < minPts
            labels(i) = -1;          % 暂标噪声，后续可能被吸收为边界点
            continue;
        end

        clusterId = clusterId + 1;
        labels(i) = clusterId;
        seeds = neighbors(neighbors ~= i);
        seeds = seeds(:);

        while ~isempty(seeds)
            j = seeds(1);
            seeds(1) = [];

            if labels(j) == -1
                labels(j) = clusterId;          % 边界点
            elseif labels(j) == 0
                labels(j) = clusterId;
                jNeighbors = find(D(j, :) <= epsRadius);
                if numel(jNeighbors) >= minPts  % j 是核心点，扩展
                    cand = jNeighbors(labels(jNeighbors) <= 0);
                    cand = cand(~ismember(cand, seeds));
                    seeds = [seeds; cand(:)]; %#ok<AGROW>
                end
            end
        end
    end
end
