function [xp, Pp] = ekfPredict(x, P, T, qAcc)
% ekfPredict 匀速(CV)模型一步预测
%
%   x_k|k-1 = F x_k-1|k-1
%   P_k|k-1 = F P_k-1|k-1 F' + Q
%   Q = q^2 * [T^4/4  0    T^3/2 0   ;
%              0     T^4/4 0     T^3/2;
%              T^3/2 0    T^2   0   ;
%              0     T^3/2 0     T^2  ]
% 其中 qAcc 为连续白加速度噪声标准差 (m/s^2)

    F = [1 0 T 0;
         0 1 0 T;
         0 0 1 0;
         0 0 0 1];

    T2 = T^2; T3 = T^3; T4 = T^4;
    Q = qAcc^2 * [T4/4,   0,   T3/2,   0;
                   0,   T4/4,   0,   T3/2;
                 T3/2,   0,   T2,     0;
                   0,   T3/2,   0,   T2];

    xp = F * x;
    Pp = F * P * F' + Q;
    Pp = (Pp + Pp') / 2;
end
