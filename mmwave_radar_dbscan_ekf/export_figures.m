%% 导出 main_demo 生成的 4 幅图为 PNG（可选脚本）
% 注意：main_demo 开头有 clear，因此变量必须在调用它之后定义
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src'));

main_demo;

outdir = fullfile(here, 'figures');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

nameMap = containers.Map( ...
    {'最后一帧：聚类与航迹', '轨迹叠加', '距离-角度-速度时序', 'RMSE'}, ...
    {'cluster_snapshot', 'trajectories', 'range_angle_velocity', 'rmse'});

figs = findall(0, 'Type', 'figure');
for i = 1:numel(figs)
    nm = figs(i).Name;
    if isKey(nameMap, nm)
        outFile = fullfile(outdir, [nameMap(nm), '.png']);
        exportgraphics(figs(i), outFile, 'Resolution', 150);
        fprintf('已导出: %s\n', outFile);
    end
end
