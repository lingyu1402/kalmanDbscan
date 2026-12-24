function thr = chi2Threshold(dof, prob)
% chi2Threshold 卡方分布分位数表（不依赖 Statistics Toolbox）
% dof  : 自由度，1~6
% prob : 置信概率，只支持 0.95 / 0.99
% 返回 thr，使得 P(chi2_dof <= thr) = prob
% 量测维数为 3（距离、角度、径向速度）时常用 dof=3, prob=0.99 -> 11.345

    if nargin < 2
        prob = 0.99;
    end

    t95 = [3.841, 5.991, 7.815, 9.488, 11.070, 12.592];
    t99 = [6.635, 9.210, 11.345, 13.277, 15.086, 16.812];

    if dof < 1 || dof > 6
        error('chi2Threshold: 自由度仅支持 1~6，当前为 %d', dof);
    end

    if abs(prob - 0.95) < 1e-9
        thr = t95(dof);
    elseif abs(prob - 0.99) < 1e-9
        thr = t99(dof);
    else
        error('chi2Threshold: 置信概率仅支持 0.95 / 0.99');
    end
end
