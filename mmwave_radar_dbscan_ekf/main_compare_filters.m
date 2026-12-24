%% main_compare_filters  EKF / UKF / 粒子滤波 三滤波器公平对比仿真
% -------------------------------------------------------------------------
% 目的：对同一条目标轨迹、同一组极坐标量测噪声，分别用 EKF、UKF、PF 滤波，
%       比较位置/速度 RMSE，验证手册第 4.6~4.8 节的理论结论。
%
% 两个场景：
%   场景 A（常规）：初值偏差小、P0 适中 —— 弱非线性，检验基准精度；
%   场景 B（压力）：初值偏差大、P0 很大 —— 强非线性区，检验线性化误差。
% 三者使用完全相同的初值、P0、过程噪声 qAcc 和量测噪声 R，
% 唯一差别是滤波算法本身。
%
% 运行：cd 到本目录后执行 main_compare_filters
%       设环境变量 RADAR_NO_PLOT=1 可跳过绘图，只输出数值结果。
% -------------------------------------------------------------------------

clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src'));
addpath(here);

%% ---- 公共参数 ----
cfg.T        = 0.1;                % 采样周期 (s)
cfg.Nscan    = 60;                 % 每帧数
cfg.nMC      = 20;                 % 蒙特卡洛次数
cfg.nPart    = 1000;               % PF 粒子数
cfg.qAcc     = 0.6;                % 加速度过程噪声标准差 (m/s^2)
cfg.sigR     = 0.15;               % 距离噪声标准差 (m)
cfg.sigTheta = 0.3 * pi / 180;     % 角度噪声标准差 (rad)
cfg.sigVr    = 0.12;               % 径向速度噪声标准差 (m/s)
cfg.skip     = 6;                  % 跳过前几帧收敛期，不参与 RMSE 统计
cfg.R = diag([cfg.sigR^2, cfg.sigTheta^2, cfg.sigVr^2]);

xTrue0 = [20; -10; 0.8; 0.3];      % 真值初值
F = [1 0 cfg.T 0; 0 1 0 cfg.T; 0 0 1 0; 0 0 0 1];

% 场景 A：常规初值（PF 用 1000 粒子，足够覆盖小范围不确定性）
caseA.xInit = xTrue0 + [0.6; -0.5; 0.3; -0.25];
caseA.P0    = diag([1.5^2, 1.5^2, 1.0^2, 1.0^2]);
caseA.seed  = 20261201;
caseA.nPart = 1000;
caseA.name  = '场景 A（常规：小初值误差）';

% 场景 B：大初值误差 —— 把滤波器推入极坐标强非线性区。
% 注意：PF 的粒子数必须随初始不确定性增大，否则粒子会严重贫化。
% 实测本场景 1000 粒子 RMSE 约 6 m，5000 粒子降到约 0.5 m，
% 这是粒子滤波的固有局限而非代码缺陷（详见手册 4.8 节）。
caseB.xInit = xTrue0 + [7.0; -6.0; 3.5; -2.5];
caseB.P0    = diag([8^2, 8^2, 4^2, 4^2]);
caseB.seed  = 20261202;
caseB.nPart = 5000;
caseB.name  = '场景 B（压力：大初值误差）';

names = {'EKF', 'UKF', 'PF'};
colors = {'#1f77b4', '#d62728', '#2ca02c'};
results = cell(1, 2);

%% ---- 依次运行两个场景 ----
for c = 1:2
    sc = caseA;
    if c == 2, sc = caseB; end
    fprintf('\n%s：%d 次蒙特卡洛，每次 %d 帧，PF %d 粒子\n', ...
            sc.name, cfg.nMC, cfg.Nscan, sc.nPart);
    results{c} = runCase(cfg, sc, xTrue0, F, names);
end

%% ---- 保存数值结果 ----
meanPosA = results{1}.meanPos; meanVelA = results{1}.meanVel;
meanPosB = results{2}.meanPos; meanVelB = results{2}.meanVel;
save(fullfile(here, 'filter_compare_results.mat'), ...
     'results', 'meanPosA', 'meanVelA', 'meanPosB', 'meanVelB', 'cfg');

%% ---- 绘图 ----
if ~strcmpi(getenv('RADAR_NO_PLOT'), '1')

    figure('Name', '三滤波器轨迹对比', 'NumberTitle', 'off');
    for c = 1:2
        subplot(1, 2, c);
        r = results{c};
        plot(r.truth(1, :), r.truth(2, :), 'k--', 'LineWidth', 1.5); hold on;
        for f = 1:3
            plot(r.est{f}(1, :), r.est{f}(2, :), 'Color', colors{f}, ...
                 'LineWidth', 1.1);
        end
        plot(r.truth(1, 1), r.truth(2, 1), 'ko', 'MarkerFaceColor', 'k');
        legend({'真值', 'EKF', 'UKF', 'PF'}, 'Location', 'best');
        xlabel('x (m)'); ylabel('y (m)'); grid on; axis equal;
        title(caseNames(c));
    end

    figure('Name', '位置 RMSE 随时间变化', 'NumberTitle', 'off');
    for c = 1:2
        subplot(1, 2, c);
        r = results{c};
        for f = 1:3
            plot(mean(r.posErrSeries(:, :, f), 1), 'Color', colors{f}, ...
                 'LineWidth', 1.3); hold on;
        end
        ylabel('位置误差 (m)'); xlabel('帧号');
        legend(names, 'Location', 'best'); grid on;
        title(caseNames(c));
    end

    figure('Name', '平均位置 RMSE 汇总', 'NumberTitle', 'off');
    avg = [meanPosA; meanPosB];
    b = bar(avg, 'grouped');
    b(1).FaceColor = colors{1}; b(2).FaceColor = colors{2};
    b(3).FaceColor = colors{3};
    set(gca, 'XTickLabel', {'场景 A 常规', '场景 B 压力'});
    ylabel('位置 RMSE (m)'); legend(names, 'Location', 'best');
    title('蒙特卡洛平均位置 RMSE 对比'); grid on;
    for i = 1:2
        for j = 1:3
            text(b(j).XData(i) + b(j).XOffset, avg(i, j) + 0.003, ...
                 sprintf('%.3f', avg(i, j)), 'HorizontalAlign', 'center', ...
                 'FontSize', 9);
        end
    end
end

fprintf('\n对比完成。数值结果已保存至 filter_compare_results.mat\n');

%% ==================== 局部函数 ====================
function r = runCase(cfg, sc, xTrue0, F, names)
% runCase 运行一个场景的全部蒙特卡洛，返回统计结果与最后一次轨迹

    rng(sc.seed, 'twister');
    rmsePos = zeros(cfg.nMC, 3);
    rmseVel = zeros(cfg.nMC, 3);
    posErrSeries = zeros(cfg.nMC, cfg.Nscan, 3);
    velErrSeries = zeros(cfg.nMC, cfg.Nscan, 3);

    for mc = 1:cfg.nMC
        % 1) 真值轨迹（确定性匀速）
        truth = zeros(4, cfg.Nscan);
        xt = xTrue0;
        for k = 1:cfg.Nscan
            truth(:, k) = xt;
            xt = F * xt;
        end

        % 2) 量测（三种滤波器共享同一组带噪量测）
        meas = zeros(3, cfg.Nscan);
        for k = 1:cfg.Nscan
            zt = polarMeasure(truth(:, k));
            meas(:, k) = zt + [cfg.sigR * randn; ...
                               cfg.sigTheta * randn; ...
                               cfg.sigVr * randn];
        end

        % 3) EKF
        x = sc.xInit; P = sc.P0;
        estEKF = zeros(4, cfg.Nscan);
        for k = 1:cfg.Nscan
            [x, P] = ekfPredict(x, P, cfg.T, cfg.qAcc);
            [nu, S, H, ~] = innovationPolar(x, P, meas(:, k), cfg.R);
            [x, P, ~] = ekfUpdatePolar(x, P, nu, S, H, cfg.R);
            estEKF(:, k) = x;
        end

        % 4) UKF
        x = sc.xInit; P = sc.P0;
        estUKF = zeros(4, cfg.Nscan);
        for k = 1:cfg.Nscan
            [x, P] = ukfPolar(x, P, meas(:, k), cfg.R, cfg.T, cfg.qAcc);
            estUKF(:, k) = x;
        end

        % 5) 粒子滤波
        Lp = chol(sc.P0)';
        particles = repmat(sc.xInit, 1, sc.nPart) + Lp * randn(4, sc.nPart);
        weights = ones(1, sc.nPart) / sc.nPart;
        estPF = zeros(4, cfg.Nscan);
        for k = 1:cfg.Nscan
            [x, ~, particles, weights] = pfPolar(particles, weights, ...
                meas(:, k), cfg.R, cfg.T, cfg.qAcc);
            estPF(:, k) = x;
        end

        % 6) 统计（跳过收敛期）
        ests = {estEKF, estUKF, estPF};
        idx = cfg.skip:cfg.Nscan;
        for f = 1:3
            err = ests{f}(:, idx) - truth(:, idx);
            rmsePos(mc, f) = sqrt(mean(sum(err(1:2, :).^2, 1)));
            rmseVel(mc, f) = sqrt(mean(sum(err(3:4, :).^2, 1)));
            pe = ests{f}(1:2, :) - truth(1:2, :);
            ve = ests{f}(3:4, :) - truth(3:4, :);
            posErrSeries(mc, :, f) = sqrt(sum(pe.^2, 1));
            velErrSeries(mc, :, f) = sqrt(sum(ve.^2, 1));
        end
        if mc == cfg.nMC
            lastTruth = truth;
            lastEst = ests;
        end
        if mod(mc, 10) == 0
            fprintf('  已完成 %d / %d 次\n', mc, cfg.nMC);
        end
    end

    r.meanPos = mean(rmsePos, 1);
    r.meanVel = mean(rmseVel, 1);
    r.stdPos  = std(rmsePos, 0, 1);
    r.rmsePos = rmsePos;
    r.rmseVel = rmseVel;
    r.posErrSeries = posErrSeries;
    r.velErrSeries = velErrSeries;
    r.truth = lastTruth;
    r.est = lastEst;

    fprintf('  %-28s 位置 RMSE (m)  速度 RMSE (m/s)\n', '滤波器');
    for f = 1:3
        fprintf('  %-28s %8.4f +/- %6.4f   %8.4f\n', ...
                names{f}, r.meanPos(f), r.stdPos(f), r.meanVel(f));
    end
    [best, bi] = min(r.meanPos);
    fprintf('  -> 位置精度最佳：%s（相对 EKF 改善 %+.1f%%）\n', ...
            names{bi}, 100 * (r.meanPos(1) - best) / r.meanPos(1));
end

function s = caseNames(c)
    if c == 1, s = '场景 A（常规）'; else, s = '场景 B（压力）'; end
end
