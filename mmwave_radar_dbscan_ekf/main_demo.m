%% 毫米波雷达：DBSCAN 聚类 -> 数据关联 -> EKF 跟踪 联合仿真
% 量测包含距离 r、方位角 theta、径向速度 vr 三个维度。
% 纯 base MATLAB，可直接运行：在 MATLAB 命令行执行 main_demo
%
% 流程:
%   真值 -> 扩展目标散射点 + 杂波 -> DBSCAN -> 簇质心/协方差
%        -> 卡方门限 + 匈牙利关联 -> EKF(CV 状态, 极坐标量测) -> 航迹管理
%
% 详细说明见 README.md，公式推导见 算法推导.md

clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src'));

%% ===================== 参数配置 =====================
cfg = struct();
cfg.T             = 0.1;                 % 扫描周期 (s)
cfg.Nscan         = 60;                  % 扫描帧数
cfg.seed          = 20261201;            % 固定随机种子，结果可复现
cfg.noPlot        = ~isempty(getenv('RADAR_NO_PLOT'));  % 无界面校验时跳过绘图

% 雷达单次量测噪声标准差: [距离 m, 角度 rad, 径向速度 m/s]
cfg.radarNoise    = [0.15, 0.3*pi/180, 0.12];

% 扩展目标散射点模型
cfg.scatterPerTarget = [10, 12, 9];      % 每帧每个目标的散射点数
cfg.scatterSpread    = [0.35, 0.6*pi/180, 0.25];  % 散射点展宽
cfg.pDet             = 0.95;             % 单散射点检测概率
  
% 杂波
cfg.nClutter      = 20;                  % 平均每帧杂波点数
cfg.clutterRange  = [5, 80];             % 距离观测窗 (m)
cfg.clutterAngle  = [-60, 60]*pi/180;    % 角度观测窗 (rad)
cfg.clutterVel    = [-10, 10];           % 速度观测窗 (m/s)

% DBSCAN（归一化空间中的参数）
cfg.dbscanScale   = [0.6, 0.02, 0.5];    % [r, theta, vr] 归一化尺度
cfg.eps           = 1.5;                 % 邻域半径
cfg.minPts        = 5;                   % 核心点最小邻域点数（含自身）

% EKF
cfg.qAcc          = 0.6;                 % 过程噪声：加速度白噪声标准差 (m/s^2)
cfg.gateProb      = 0.99;                % 卡方门限置信概率
cfg.pInitPosExtra = 2.0;                 % 新航迹位置初值不确定度 (m)
cfg.pInitVelExtra = 1.5;                 % 新航迹速度初值不确定度 (m/s)

% 航迹管理
cfg.nConfirmHits  = 2;                   % 连续命中 2 次转为确认航迹
cfg.nDeleteMisses = 5;                   % 确认航迹连续丢失 5 帧删除
cfg.tentMaxMisses = 2;                   % 暂定航迹连续丢失 2 帧删除
cfg.matchGateDist = 5;                   % 评估时航迹-真值匹配门限 (m)

%% ===================== 目标真值 =====================
% targets(i).p0 = [x0, y0] (m), targets(i).v = [vx, vy] (m/s)
targets(1) = struct('p0', [20, -5],  'v', [1.0,  0.2]);
targets(2) = struct('p0', [35, 12],  'v', [-0.6, -0.3]);
targets(3) = struct('p0', [50, -18], 'v', [0.2,  0.8]);
nT = numel(targets);

rng(cfg.seed);
gateThr = chi2Threshold(3, cfg.gateProb);   % 量测维数 = 3

%% ===================== 状态初始化 =====================
tracks = struct('id', {}, 'x', {}, 'P', {}, 'status', {}, ...
                'hits', {}, 'misses', {}, 'age', {}, 'hist', {});
nextId = 1;
log = struct('truth', {}, 'z', {}, 'labels', {}, 'meas', {}, ...
             'matchTruth', {}, 'trackX', {}, 'rmsePos', {});

errSum = zeros(nT, 4);
errCnt = zeros(nT, 1);

%% ===================== 主循环 =====================
for k = 1:cfg.Nscan
    if mod(k,5) == 1
    end
    t = (k-1) * cfg.T;

    % ---- 1. 真值与雷达点迹 ----
    truth = zeros(nT, 4);
    for i = 1:nT
        truth(i, :) = [targets(i).p0 + targets(i).v*t, targets(i).v];
    end
    det = simRadarScene(cfg, targets, t, truth);

    % ---- 2. DBSCAN 聚类 + 簇压缩 ----
    labels = dbscanPolar(det.z, cfg.dbscanScale, cfg.eps, cfg.minPts);
    meas = clusterToMeasurement(det.z, det.snr, labels, cfg.radarNoise);
    nMeas = numel(meas);

    % ---- 3. 航迹一步预测 ----
    nTrk = numel(tracks);
    for m = 1:nTrk
        [tracks(m).x, tracks(m).P] = ekfPredict(tracks(m).x, tracks(m).P, ...
                                                cfg.T, cfg.qAcc);
    end

    % ---- 4. 卡方门限 + 马氏距离代价矩阵 ----
    nuCell = cell(nTrk, nMeas);
    SCell  = cell(nTrk, nMeas);
    HCell  = cell(nTrk, nMeas);
    cost   = inf(nTrk, nMeas);
    for m = 1:nTrk
        for n = 1:nMeas
            [nu, S, H, d2] = innovationPolar(tracks(m).x, tracks(m).P, ...
                                             meas(n).z, meas(n).R);
            if d2 <= gateThr               % 通过门限才参与关联
                cost(m, n) = d2;
                nuCell{m, n} = nu;
                SCell{m, n}  = S;
                HCell{m, n}  = H;
            end
        end
    end

    % ---- 5. 匈牙利最优一对一关联 ----
    assign = hungarianAssign(cost);
    updatedTrk = false(nTrk, 1);
    usedMeas   = false(nMeas, 1);
    for a = 1:size(assign, 1)
        m = assign(a, 1);
        n = assign(a, 2);
        [tracks(m).x, tracks(m).P] = ekfUpdatePolar(tracks(m).x, tracks(m).P, ...
            nuCell{m, n}, SCell{m, n}, HCell{m, n}, meas(n).R);
        tracks(m).hits   = tracks(m).hits + 1;
        tracks(m).misses = 0;
        updatedTrk(m) = true;
        usedMeas(n)   = true;
    end

    % ---- 6. 航迹管理：未关联的航迹外推，未关联的量测起新航迹 ----
    for m = 1:nTrk
        if ~updatedTrk(m)
            tracks(m).misses = tracks(m).misses + 1;
        end
        tracks(m).age = tracks(m).age + 1;
        tracks(m).hist = [tracks(m).hist, tracks(m).x(1:2)]; %#ok<AGROW>
        if strcmp(tracks(m).status, 'tentative')
            if tracks(m).hits >= cfg.nConfirmHits
                tracks(m).status = 'confirmed';
            elseif tracks(m).misses >= cfg.tentMaxMisses
                tracks(m).misses = inf;      % 标记删除
            end
        elseif tracks(m).misses >= cfg.nDeleteMisses
            tracks(m).misses = inf;          % 标记删除
        end
    end

    for n = 1:nMeas
        if ~usedMeas(n)
            tr = initTrackFromPolar(meas(n).z, meas(n).R, cfg);
            tr.id = nextId;
            nextId = nextId + 1;
            tracks(end+1) = tr; %#ok<AGROW>
        end
    end
    tracks([tracks.misses] == inf) = [];

    % ---- 7. 评估：确认航迹与真值最近邻匹配 ----
    matchTruth = zeros(numel(tracks), 1);
    pairs = [];
    for m = 1:numel(tracks)
        if ~strcmp(tracks(m).status, 'confirmed')
            continue;
        end
        pos = tracks(m).x(1:2)';
        d = sqrt(sum((truth(:, 1:2) - repmat(pos, nT, 1)).^2, 2));
        [dmin, ti] = min(d);
        if dmin < cfg.matchGateDist
            pairs = [pairs; dmin, m, ti]; %#ok<AGROW>
        end
    end
    if ~isempty(pairs)
        pairs = sortrows(pairs, 1);
        usedTruth = false(nT, 1);
        usedTrk = false(numel(tracks), 1);
        for a = 1:size(pairs, 1)
            ti = pairs(a, 3); m = pairs(a, 2);
            if ~usedTruth(ti) && ~usedTrk(m)
                matchTruth(m) = ti;
                usedTruth(ti) = true;
                usedTrk(m) = true;
            end
        end
    end

    posErr2 = [];
    for m = 1:numel(tracks)
        ti = matchTruth(m);
        if ti == 0
            continue;
        end
        e = tracks(m).x - truth(ti, :)';
        errSum(ti, :) = errSum(ti, :) + (e.^2)';
        errCnt(ti) = errCnt(ti) + 1;
        posErr2(end+1, 1) = e(1)^2 + e(2)^2; %#ok<AGROW>
    end
    rmsePos = sqrt(mean(posErr2));
    if isempty(posErr2)
        rmsePos = NaN;
    end

    % ---- 8. 记录 ----
    trackX = zeros(4, numel(tracks));
    for m = 1:numel(tracks)
        trackX(:, m) = tracks(m).x;
    end
    log(k) = struct('truth', truth, 'z', det.z, 'labels', labels, ...
                    'meas', meas, 'matchTruth', matchTruth, ...
                    'trackX', trackX, 'rmsePos', rmsePos);
end

%% ===================== 结果输出 =====================
fprintf('\n===== 仿真统计 =====\n');
fprintf('总帧数: %d, 扫描周期: %.2f s\n', cfg.Nscan, cfg.T);
fprintf('DBSCAN 参数: eps=%.2f, minPts=%d, 门限(chi2_%d,%.2f)=%.3f\n', ...
        cfg.eps, cfg.minPts, 3, cfg.gateProb, gateThr);
fprintf('最终确认航迹数: %d / 目标数 %d\n', ...
        sum(strcmp({tracks.status}, 'confirmed')), nT);
fprintf('\n各目标 RMSE:\n');
for i = 1:nT
    if errCnt(i) > 0
        rms = sqrt(errSum(i, :) ./ errCnt(i));
        fprintf('  目标%d (匹配%d帧): 位置 %.3f m, 速度 %.3f m/s, 角度 %.2f deg\n', ...
                i, errCnt(i), hypot(rms(1), rms(2)), hypot(rms(3), rms(4)), ...
                rms(2) / norm(targets(i).p0) * 180/pi);
    else
        fprintf('  目标%d: 无匹配航迹\n', i);
    end
end

if ~cfg.noPlot
%% ---- 图1: 最后一帧点迹、聚类与航迹 ----
figure('Name', '最后一帧：聚类与航迹', 'NumberTitle', 'off');
k = cfg.Nscan;
L = log(k).labels;
hold on; grid on;
cmap = lines(max(max(L), 1));
for i = 1:size(log(k).z, 1)
    r = log(k).z(i, 1); th = log(k).z(i, 2);
    if L(i) < 0
        plot(r*cos(th), r*sin(th), '.', 'Color', [0.65 0.65 0.65], ...
             'MarkerSize', 6);
    else
        plot(r*cos(th), r*sin(th), 'o', 'Color', cmap(L(i), :), ...
             'MarkerFaceColor', cmap(L(i), :), 'MarkerSize', 4);
    end
end
for n = 1:numel(log(k).meas)
    zc = log(k).meas(n).z;
    plot(zc(1)*cos(zc(2)), zc(1)*sin(zc(2)), 'd', ...
         'MarkerFaceColor', cmap(log(k).meas(n).label, :), ...
         'MarkerEdgeColor', 'k', 'MarkerSize', 9);
end
plot(log(k).truth(:, 1), log(k).truth(:, 2), 'ks', ...
     'MarkerFaceColor', 'y', 'MarkerSize', 10, 'DisplayName', '真值');
for m = 1:size(log(k).trackX, 2)
    xm = log(k).trackX(:, m);
    if strcmp(tracks(m).status, 'confirmed')
        plot(xm(1), xm(2), 'ro', 'LineWidth', 2, 'MarkerSize', 10, ...
             'DisplayName', 'EKF 航迹');
    else
        plot(xm(1), xm(2), 'bo', 'MarkerSize', 8);
    end
end
xlabel('x / m'); ylabel('y / m'); title(sprintf('第 %d 帧：点迹/簇心/航迹', k));
legend({'杂波点', '簇内点迹', '簇质心', '真值', '确认航迹'}, ...
       'Location', 'best');
axis equal;

%% ---- 图2: 目标与航迹轨迹 ----
figure('Name', '轨迹叠加', 'NumberTitle', 'off');
hold on; grid on;
for i = 1:nT
    tt = 0:cfg.T:(cfg.Nscan-1)*cfg.T;
    px = targets(i).p0(1) + targets(i).v(1)*tt;
    py = targets(i).p0(2) + targets(i).v(2)*tt;
    plot(px, py, '--', 'LineWidth', 2, 'Color', cmap(i, :));
end
for m = 1:numel(tracks)
    h = tracks(m).hist;
    if size(h, 2) > 1
        plot(h(1, :), h(2, :), '-', 'Color', cmap(m, :), 'LineWidth', 1);
    end
end
xlabel('x / m'); ylabel('y / m'); title('真值轨迹（虚线）与航迹（实线）');
axis equal;

%% ---- 图3: 目标1的距离/角度/速度观测与滤波对比 ----
figure('Name', '距离-角度-速度时序', 'NumberTitle', 'off');
tVec = (0:cfg.Nscan-1)*cfg.T;
ti = 1;
rTrue = zeros(cfg.Nscan,1); thTrue = zeros(cfg.Nscan,1); vrTrue = zeros(cfg.Nscan,1);
rMeas = nan(cfg.Nscan,1);  thMeas = nan(cfg.Nscan,1);  vrMeas = nan(cfg.Nscan,1);
rEst  = nan(cfg.Nscan,1);  thEst  = nan(cfg.Nscan,1);  vrEst  = nan(cfg.Nscan,1);
for k = 1:cfg.Nscan
    tru = log(k).truth(ti, :);
    rr = hypot(tru(1), tru(2));
    rTrue(k) = rr;
    thTrue(k) = atan2(tru(2), tru(1));
    vrTrue(k) = (tru(1)*tru(3) + tru(2)*tru(4)) / rr;

    % 找离目标1真值最近的簇质心（极坐标归一化距离）
    best = NaN; bestScore = inf;
    for n = 1:numel(log(k).meas)
        zm = log(k).meas(n).z;
        score = ((zm(1)-rr)/cfg.dbscanScale(1))^2 + ...
                (wrapToPiLocal(zm(2)-thTrue(k))/cfg.dbscanScale(2))^2 + ...
                ((zm(3)-vrTrue(k))/cfg.dbscanScale(3))^2;
        if score < bestScore && score < 25
            bestScore = score; best = zm;
        end
    end
    if ~isnan(best(1))
        rMeas(k)=best(1); thMeas(k)=best(2); vrMeas(k)=best(3);
    end

    % 找匹配到目标1的确认航迹
    mt = find(log(k).matchTruth == ti, 1);
    if ~isempty(mt)
        xe = log(k).trackX(:, mt);
        re = hypot(xe(1), xe(2));
        rEst(k)=re; thEst(k)=atan2(xe(2), xe(1));
        vrEst(k)=(xe(1)*xe(3)+xe(2)*xe(4))/re;
    end
end

subplot(3,1,1); hold on; grid on;
plot(tVec, rTrue, 'k--', tVec, rMeas, '.', tVec, rEst, 'r-', 'LineWidth', 1.2);
ylabel('r / m'); legend('真值', '簇质心量测', 'EKF'); title('目标1：距离 / 角度 / 径向速度');

subplot(3,1,2); hold on; grid on;
plot(tVec, thTrue*180/pi, 'k--', tVec, thMeas*180/pi, '.', tVec, thEst*180/pi, 'r-', 'LineWidth', 1.2);
ylabel('\theta / deg');

subplot(3,1,3); hold on; grid on;
plot(tVec, vrTrue, 'k--', tVec, vrMeas, '.', tVec, vrEst, 'r-', 'LineWidth', 1.2);
ylabel('v_r / (m/s)'); xlabel('t / s');

%% ---- 图4: 位置 RMSE ----
figure('Name', 'RMSE', 'NumberTitle', 'off');
plot(tVec, [log.rmsePos], 'b-', 'LineWidth', 1.5); grid on;
xlabel('t / s'); ylabel('位置 RMSE / m');
rmseVec = [log.rmsePos];
rmseVec = rmseVec(isfinite(rmseVec));
title(sprintf('平均位置 RMSE（确认航迹，均值 %.3f m）', mean(rmseVec)));
end   % ~cfg.noPlot
