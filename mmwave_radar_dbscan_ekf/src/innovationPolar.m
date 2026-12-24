function [nu, S, H, d2] = innovationPolar(x, P, z, R)
% innovationPolar 计算新息、新息协方差与马氏距离
%
%   nu = z - h(x_pred)          % 角度差做 ±pi 环绕
%   S  = H P H' + R
%   d2 = nu' * inv(S) * nu      % 服从自由度 = dim(z) 的卡方分布（线性高斯近似）

    [zhat, H] = polarMeasJacobian(x);
    nu = z - zhat;
    nu(2) = wrapToPiLocal(nu(2));

    S = H * P * H' + R;
    S = (S + S') / 2;
    d2 = nu' * (S \ nu);
end
