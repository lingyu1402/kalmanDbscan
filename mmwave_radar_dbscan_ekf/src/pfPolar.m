function [xp, P, particles, weights] = pfPolar(particles, weights, z, R, T, qAcc, neffThresh)
% pfPolar 粒子滤波（PF）一步预测+更新，极坐标量测
%
% 用 N 个带权粒子直接表示后验密度，不假设高斯，也不需要雅可比。
% 状态 x = [px, py, vx, vy]'，量测 z = [r, theta, vr]'
%
% 输入：
%   particles   4xN  上一帧粒子集合（每列一个粒子）
%   weights     1xN  上一帧归一化权重
%   z           3x1  本帧量测
%   R           3x3  量测噪声协方差
%   T           标量  采样周期
%   qAcc        标量  加速度过程噪声标准差 (m/s^2)
%   neffThresh  标量  重采样阈值，默认 0.5（Neff/N 低于此值才重采样）
% 输出：
%   xp          4x1  后验状态估计（粒子加权均值）
%   P           4x4  后验协方差（粒子加权样本协方差）
%   particles   4xN  更新后的粒子（必要时已重采样）
%   weights     1xN  更新后的归一化权重
%
% 关键细节：
%   1. 预测噪声用 PCA 模型（每轴独立常加速度），与 EKF/UKF 的 Q 对应；
%   2. 似然计算时角度新息必须 wrapToPi，否则 ±pi 跨越会把粒子权重压成 0；
%   3. 按有效粒子数 Neff 触发系统重采样，避免粒子退化；
%   4. 权重下溢时重置为均匀分布，防止数值崩溃。

    if nargin < 7 || isempty(neffThresh), neffThresh = 0.5; end

    [~, N] = size(particles);
    T2 = T^2;

    % ---- 1. 预测：每个粒子按 CV 模型传播，附加过程噪声 ----
    ax = qAcc * randn(1, N);       % 各轴独立加速度噪声（PCA 模型）
    ay = qAcc * randn(1, N);
    particles(1, :) = particles(1, :) + T * particles(3, :) + 0.5 * T2 * ax;
    particles(2, :) = particles(2, :) + T * particles(4, :) + 0.5 * T2 * ay;
    particles(3, :) = particles(3, :) + T * ax;
    particles(4, :) = particles(4, :) + T * ay;

    % ---- 2. 量测更新：按高斯似然加权 ----
    logLike = zeros(1, N);
    for i = 1:N
        zi = polarMeasure(particles(:, i));
        nu = z - zi;
        nu(2) = wrapToPiLocal(nu(2));          % 角度环绕，关键
        logLike(i) = -0.5 * (nu' * (R \ nu));  % 用对数似然避免下溢
    end
    % 减去最大值（log-sum-exp 技巧），再指数化
    logW = log(weights + realmin) + logLike;
    logW = logW - max(logW);
    weights = exp(logW);
    sw = sum(weights);
    if sw < realmin || ~isfinite(sw)
        weights = ones(1, N) / N;              % 权重全部下溢时重置
    else
        weights = weights / sw;
    end

    % ---- 3. 有效粒子数判定与系统重采样 ----
    neff = 1 / sum(weights.^2);
    if neff < neffThresh * N
        u0 = rand(1) / N;
        u = u0 + (0:N-1) / N;
        cw = cumsum(weights);
        idx = zeros(1, N);
        j = 1;
        for i = 1:N
            while j < N && u(i) > cw(j)
                j = j + 1;
            end
            idx(i) = j;
        end
        particles = particles(:, idx);
        weights = ones(1, N) / N;
    end

    % ---- 4. 状态估计 ----
    xp = particles * weights';
    dev = particles - xp;
    P = zeros(4);
    for i = 1:N
        P = P + weights(i) * (dev(:, i) * dev(:, i)');
    end
    P = (P + P') / 2;
end
