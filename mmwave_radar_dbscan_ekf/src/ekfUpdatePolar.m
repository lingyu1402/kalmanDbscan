function [xu, Pu, K] = ekfUpdatePolar(x, P, nu, S, H, R)
% ekfUpdatePolar EKF 量测更新（Joseph 形式协方差更新）
%
%   K  = P H' S^-1
%   x+ = x- + K nu
%   P+ = (I-KH) P- (I-KH)' + K R K'
% Joseph 形式比 (I-KH)P- 数值上更稳定，能保证对称正定性。

    K = P * H' / S;
    xu = x + K * nu;
    I = eye(size(P));
    Pu = (I - K*H) * P * (I - K*H)' + K * R * K';
    Pu = (Pu + Pu') / 2;
end
