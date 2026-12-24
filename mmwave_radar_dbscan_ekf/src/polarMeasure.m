function z = polarMeasure(x)
% polarMeasure 极坐标量测函数 h(x)，不含雅可比
%
% 状态 x = [px, py, vx, vy]'，量测 z = [r, theta, vr]'
%   r     = sqrt(px^2 + py^2)
%   theta = atan2(py, px)
%   vr    = (px*vx + py*vy) / r
%
% 与 polarMeasJacobian.m 的区别：本函数只返回量测值，供 UKF / 粒子滤波
% 使用——这两种方法不需要解析雅可比，只需要能"正向计算"量测函数。
% 极坐标量测的极角天然在 [-pi, pi) 内；跨 ±pi 的环绕由调用方处理。

    px = x(1); py = x(2); vx = x(3); vy = x(4);
    r = hypot(px, py);
    if r < 1e-3
        r = 1e-3;                  % 防止原点附近的除零奇点
    end
    z = [r; atan2(py, px); (px*vx + py*vy) / r];
end
