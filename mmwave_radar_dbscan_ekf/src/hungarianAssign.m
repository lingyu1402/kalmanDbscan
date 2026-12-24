function assign = hungarianAssign(cost)
% hungarianAssign 匈牙利算法求解最小代价一对一指派
%
% 输入 cost : M x N 非负代价矩阵，inf 表示该组合被门限禁止
% 输出 assign: K x 2，每行 [行索引, 列索引]，K 为实际可行配对数
%
% 带势函数的最短增广路实现，复杂度 O(n^3)，只依赖 base MATLAB。
% 注意：算法内部把列 c=1..N 映射到数组下标 j=c+1，
%       j=1 是虚拟列（对应经典实现里的 0 号列），漏掉这个偏移会死循环。

    [M, N] = size(cost);
    assign = zeros(0, 2);
    if M == 0 || N == 0
        return;
    end

    finiteVals = cost(isfinite(cost));
    if isempty(finiteVals)
        return;
    end
    bigCost = max(finiteVals) * 100 + 100;
    C = cost;
    C(isinf(C)) = bigCost;

    % 算法要求行数 <= 列数，必要时转置
    transposed = false;
    if M > N
        C = C';
        transposed = true;
        [M, N] = size(C);
    end

    u = zeros(M+1, 1);        % 行势，行 i -> 下标 i
    v = zeros(N+2, 1);        % 列势，列 c -> 下标 c+1
    p = zeros(N+2, 1);        % p(j) = 匹配到列 j-1 的行号
    way = zeros(N+2, 1);      % 增广路前驱

    for i = 1:M
        p(1) = i;             % 虚拟列指向当前行
        j0 = 1;               % 当前列下标（1 为虚拟列）
        minv = inf(N+2, 1);
        used = false(N+2, 1);

        while true
            used(j0) = true;
            i0 = p(j0);
            delta = inf;
            j1 = 1;
            for c = 1:N
                j = c + 1;
                if ~used(j)
                    cur = C(i0, c) - u(i0) - v(j);
                    if cur < minv(j)
                        minv(j) = cur;
                        way(j) = j0;
                    end
                    if minv(j) < delta
                        delta = minv(j);
                        j1 = j;
                    end
                end
            end
            for j = 1:N+1
                if used(j)
                    u(p(j)) = u(p(j)) + delta;
                    v(j) = v(j) - delta;
                else
                    minv(j) = minv(j) - delta;
                end
            end
            j0 = j1;
            if p(j0) == 0
                break;
            end
        end

        while true
            j1 = way(j0);
            p(j0) = p(j1);
            j0 = j1;
            if j0 == 1
                break;
            end
        end
    end

    assign = zeros(M, 2);
    for c = 1:N
        j = c + 1;
        if p(j) > 0
            assign(p(j), :) = [p(j), c];
        end
    end

    if transposed
        assign = [assign(:, 2), assign(:, 1)];
    end

    % 去掉不可行组合（原代价 inf）对应的伪配对
    keep = true(size(assign, 1), 1);
    for a = 1:size(assign, 1)
        cv = cost(assign(a, 1), assign(a, 2));
        if ~isfinite(cv) || cv >= bigCost
            keep(a) = false;
        end
    end
    assign = assign(keep, :);
end
