function [zhat, H] = polarMeasJacobian(x)
% polarMeasJacobian 极坐标量测函数 h(x) 及其雅可比
%
% 状态 x = [px, py, vx, vy]'，量测 z = [r, theta, vr]'
%   r   = sqrt(px^2 + py^2)
%   theta = atan2(py, px)
%   vr  = (px*vx + py*vy) / r      % 径向速度 = 速度在视线方向的投影
%
% 雅可比 H = dh/dx 的推导见 算法推导.md 第 5 节

    px = x(1); py = x(2); vx = x(3); vy = x(4);
    r = hypot(px, py);
    if r < 1e-3
        r = 1e-3;                  % 防止原点奇点
    end
    r2 = r^2;

    zhat = [r; atan2(py, px); (px*vx + py*vy) / r];

    H = zeros(3, 4);
    H(1, 1) = px / r;
    H(1, 2) = py / r;
    H(2, 1) = -py / r2;
    H(2, 2) =  px / r2;
    H(3, 1) = vx / r - zhat(3) * px / r2;
    H(3, 2) = vy / r - zhat(3) * py / r2;
    H(3, 3) = px / r;
    H(3, 4) = py / r;
end
