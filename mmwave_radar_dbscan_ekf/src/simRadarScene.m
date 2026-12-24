function det = simRadarScene(cfg, targets, t, truth)
% simRadarScene 生成一帧毫米波雷达点迹（距离 r、方位角 theta、径向速度 vr）
%
% 扩展目标用若干散射点表示：散射点相对目标中心在 (r, theta, vr) 三维上
% 各加高斯扰动，再叠加距离/角度/速度测量噪声；同时加入均匀杂波点。
%
% 输入:
%   cfg    : 参数结构体，见 main_demo.m
%   targets: 目标定义（初始位置、速度）
%   t      : 当前时刻（秒）
%   truth  : nT x 4 真值 [px py vx vy]
% 输出:
%   det.z   : nDet x 3 点迹 [r(m), theta(rad), vr(m/s)]
%   det.snr : nDet x 1 信噪比（dB，仅用于聚类质心加权）

    nT = size(truth, 1);
    z = zeros(0, 3);
    snr = zeros(0, 1);

    for i = 1:nT
        p = truth(i, 1:2);
        v = truth(i, 3:4);
        rTrue = hypot(p(1), p(2));
        thTrue = atan2(p(2), p(1));
        vrTrue = (p * v') / max(rTrue, 1e-6);% 目标径向速度

        nScatter = cfg.scatterPerTarget(i);
        for j = 1:nScatter
            if rand > cfg.pDet       % 漏检
                continue;
            end
            % 散射点相对目标中心的展宽
            off = randn(1, 3) .* cfg.scatterSpread;
            r0  = rTrue + off(1);
            th0 = wrapToPiLocal(thTrue + off(2));
            vr0 = vrTrue + off(3);

            % 雷达量测噪声
            rMeas  = r0 + randn * cfg.radarNoise(1);
            thMeas = wrapToPiLocal(th0 + randn * cfg.radarNoise(2));
            vrMeas = vr0 + randn * cfg.radarNoise(3);

            if rMeas < cfg.clutterRange(1) || rMeas > cfg.clutterRange(2)
                continue;
            end
            z(end+1, :) = [rMeas, thMeas, vrMeas]; %#ok<AGROW>
            snr(end+1, 1) = 12 + 6 * rand;          %#ok<AGROW>
        end
    end

    % 杂波：均匀分布在距离/角度/速度观测窗内
    nClutter = round(cfg.nClutter * (0.8 + 0.4 * rand));
    for i = 1:nClutter
        r  = cfg.clutterRange(1) + rand * diff(cfg.clutterRange);
        th = cfg.clutterAngle(1) + rand * diff(cfg.clutterAngle);
        vr = cfg.clutterVel(1) + rand * diff(cfg.clutterVel);
        z(end+1, :) = [r, th, vr]; %#ok<AGROW>
        snr(end+1, 1) = 5 + 5 * rand; %#ok<AGROW>
    end

    det.z = z;
    det.snr = snr;
end
