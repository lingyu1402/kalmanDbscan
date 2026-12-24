function tr = initTrackFromPolar(z, R, cfg)
% initTrackFromPolar 用一帧等效量测启动一条新航迹
%
% 位置: px = r cos(theta), py = r sin(theta)
% 伪速度: vx = vr cos(theta), vy = vr sin(theta)
% 注意：单雷达单帧只能测到径向速度，切向速度不可观测，
%       这里用伪速度只是给滤波器一个初值，因此附加较大的初值协方差。
%
% P0 = G R G' + P_extra
% G = d[px,py,vx,vy] / d[r,theta,vr]

    r = z(1); th = z(2); vr = z(3);
    c = cos(th); s = sin(th);

    px = r * c;
    py = r * s;
    vx = vr * c;
    vy = vr * s;

    G = [ c, -r*s,  0;
          s,  r*c,  0;
          0, -vr*s, c;
          0,  vr*c, s];

    Pextra = diag([cfg.pInitPosExtra^2, cfg.pInitPosExtra^2, ...
                   cfg.pInitVelExtra^2, cfg.pInitVelExtra^2]);
    P0 = G * R * G' + Pextra;

    tr = struct('id', 0, ...
                'x', [px; py; vx; vy], ...
                'P', P0, ...
                'status', 'tentative', ...
                'hits', 1, ...
                'misses', 0, ...
                'age', 1, ...
                'hist', [px; py]);
end
