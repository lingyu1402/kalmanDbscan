function y = wrapToPiLocal(x)
% wrapToPiLocal 把角度折算到 [-pi, pi)，不依赖任何工具箱
% 输入 x 可以是标量或数组，输出与输入同尺寸
    y = mod(x + pi, 2*pi) - pi;
end
