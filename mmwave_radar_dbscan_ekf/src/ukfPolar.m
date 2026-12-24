function [xu, Pu] = ukfPolar(x, P, z, R, T, qAcc, alpha, beta, kappa)
% ukfPolar 无迹卡尔曼滤波（UKF）一步预测+更新，极坐标量测
%
% 状态 x = [px, py, vx, vy]'，量测 z = [r, theta, vr]'
% 状态转移用 CV 线性模型 F，量测用非线性函数 h(x)（polarMeasure.m）
% UKF 不需要解析雅可比：用 2n+1 个 sigma 点传播高斯分布。
%
% 输入：
%   x      4x1  上一步后验状态
%   P      4x4  上一步后验协方差
%   z      3x1  本帧量测
%   R      3x3  量测噪声协方差
%   T      标量  采样周期
%   qAcc   标量  加速度过程噪声标准差 (m/s^2)
%   alpha/beta/kappa  UKF 参数，默认 alpha=1, beta=2, kappa=0
%                     此时 lambda=0，权重恒正，数值最稳
% 输出：
%   xu     4x1  本帧后验状态
%   Pu     4x4  本帧后验协方差
%
% 关键细节：
%   1. sigma 点的角度先"对齐"到本帧量测角度附近，再求均值，
%      否则 ±pi 跨越时会算出完全错误的平均角度；
%   2. 协方差用 P(-) - K S K' 并做对称化，避免不对称累积。

    if nargin < 7 || isempty(alpha),  alpha  = 1; end
    if nargin < 8 || isempty(beta),   beta   = 2; end
    if nargin < 9 || isempty(kappa),  kappa  = 0; end

    n = numel(x);
    m = numel(z);

    % ---- CV 状态转移与过程噪声（与 ekfPredict.m 完全一致）----
    F = [1 0 T 0;
         0 1 0 T;
         0 0 1 0;
         0 0 0 1];
    T2 = T^2; T3 = T^3; T4 = T^4;
    Q = qAcc^2 * [T4/4,   0,   T3/2,   0;
                    0,  T4/4,   0,   T3/2;
                  T3/2,   0,   T2,     0;
                    0,  T3/2,   0,   T2];

    % ---- 1. 生成 sigma 点 ----
    lambda = alpha^2 * (n + kappa) - n;
    c = n + lambda;
    if c <= 0
        error('ukfPolar: 参数导致 n+lambda<=0，请增大 alpha 或 kappa');
    end
    L = chol(c * P)';              % 下三角因子，L*L' = c*P
    chi = zeros(n, 2*n + 1);
    chi(:, 1) = x;
    for i = 1:n
        chi(:, i + 1)   = x + L(:, i);
        chi(:, i + n + 1) = x - L(:, i);
    end

    Wm = zeros(1, 2*n + 1);
    Wc = zeros(1, 2*n + 1);
    Wm(1) = lambda / c;
    Wc(1) = lambda / c + (1 - alpha^2 + beta);
    for i = 1:2*n
        Wm(i + 1) = 1 / (2*c);
        Wc(i + 1) = 1 / (2*c);
    end

    % ---- 2. 预测：传播 sigma 点，加权得到预测均值与协方差 ----
    chiPred = F * chi;
    xPred = chiPred * Wm';
    devX = chiPred - xPred;
    PPred = zeros(n);
    for i = 1:2*n + 1
        PPred = PPred + Wc(i) * (devX(:, i) * devX(:, i)');
    end
    PPred = PPred + Q;
    PPred = (PPred + PPred') / 2;

    % ---- 3. 量测 sigma 点，角度对齐后求均值 ----
    zeta = zeros(m, 2*n + 1);
    for i = 1:2*n + 1
        zi = polarMeasure(chiPred(:, i));
        % 把每个 sigma 点的角度搬到本帧量测角度附近，避免 ±pi 环绕撕裂
        zi(2) = z(2) + wrapToPiLocal(zi(2) - z(2));
        zeta(:, i) = zi;
    end
    zbar = zeta * Wm';
    devZ = zeta - zbar;

    Szz = zeros(m);
    Cxz = zeros(n, m);
    for i = 1:2*n + 1
        Szz = Szz + Wc(i) * (devZ(:, i) * devZ(:, i)');
        Cxz = Cxz + Wc(i) * (devX(:, i) * devZ(:, i)');
    end
    Szz = Szz + R;
    Szz = (Szz + Szz') / 2;

    % ---- 4. 更新 ----
    K = Cxz / Szz;                 % 等价于 Cxz * inv(Szz)
    nu = z - zbar;
    nu(2) = wrapToPiLocal(nu(2));  % 新息角度再环绕一次

    xu = xPred + K * nu;
    Pu = PPred - K * Szz * K';
    Pu = (Pu + Pu') / 2;
end
