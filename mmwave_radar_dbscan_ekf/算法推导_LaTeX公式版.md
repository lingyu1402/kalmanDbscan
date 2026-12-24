# 毫米波雷达点迹聚类—数据关联—卡尔曼滤波：算法推导

> **注意：本文件含 LaTeX 公式源码，MATLAB 编辑器 / MATLAB Markdown 预览不支持公式渲染，打开会显示成转义乱码。**
> 在 MATLAB 里请打开同目录的 `算法推导.md`（纯 ASCII 公式版）。本文件仅用于 Typora、VS Code + Markdown 插件等支持 LaTeX 的环境，或转 PDF 后阅读。

本文对应 `main_demo.m` 中的完整处理链：

```
FMCW 点迹 [r, θ, vr]  →  DBSCAN 聚类  →  簇质心与等效协方差
                     →  卡方门限 + 匈牙利关联  →  EKF(CV/极坐标量测)  →  航迹管理
```

全文只使用 base MATLAB 可实现的运算，不依赖 Statistics / Mapping / Optimization 工具箱。

---

## 0. 符号约定

| 符号 | 含义 |
|---|---|
| $r$ | 目标到雷达的斜距 (m) |
| $\theta$ | 方位角 (rad)，$\theta\in[-\pi,\pi)$ |
| $v_r$ | 径向速度 (m/s)，远离雷达为正 |
| $z=[r,\theta,v_r]^T$ | 单帧等效量测 |
| $x=[p_x,p_y,v_x,v_y]^T$ | 滤波状态，笛卡尔匀速模型 |
| $T$ | 扫描周期 (s) |
| $F$ | 状态转移矩阵 |
| $Q$ | 过程噪声协方差 |
| $R$ | 等效量测噪声协方差 |
| $h(\cdot)$ | 非线性量测函数，$H=\partial h/\partial x$ |
| $\nu$ | 新息（残差） |
| $S$ | 新息协方差 |
| $d^2$ | 马氏距离平方 |

---

## 1. FMCW 雷达量测模型

### 1.1 距离

线性调频连续波（锯齿波）发射频率为

$$
f_T(t) = f_0 + \mu t,\qquad \mu = B/T_c
$$

其中 $B$ 为扫频带宽，$T_c$ 为 chirp 周期。目标回波延时 $\tau = 2R/c$，混频后差拍频率

$$
f_b = \mu \tau = \frac{2\mu R}{c}
\quad\Longrightarrow\quad
R = \frac{c f_b}{2\mu}
$$

对差拍信号做 FFT 即可估计 $f_b$。距离分辨率由 FFT 可分辨的频率间隔 $\Delta f_b = 1/T_c$ 决定：

$$
\Delta R = \frac{c}{2\mu}\cdot\frac{1}{T_c} = \frac{c}{2B}
$$

**工程含义**：77 GHz 雷达若 $B=1\,\mathrm{GHz}$，则 $\Delta R\approx0.15\,\mathrm{m}$，与仿真中的距离噪声标准差 $\sigma_r=0.15\,\mathrm{m}$ 一致。

### 1.2 角度

接收阵列阵元间距 $d$，远场平面波入射角 $\theta$，相邻阵元接收信号的相位差

$$
\phi = \frac{2\pi d\sin\theta}{\lambda}
\quad\Longrightarrow\quad
\theta = \arcsin\!\left(\frac{\phi\lambda}{2\pi d}\right)
$$

对阵列维做 FFT（或超分辨算法）估计 $\phi$。均匀线阵的瑞利角分辨率约为

$$
\Delta\theta \approx \frac{\lambda}{N d\cos\theta}
$$

仿真取 $\sigma_\theta=0.3^\circ$，对应中等规模阵列的量测精度。

### 1.3 径向速度

相邻 chirp 之间目标位移引起相位变化（慢时间维）：

$$
\Delta\phi = \frac{4\pi v_r T_c}{\lambda}
\quad\Longrightarrow\quad
v_r = \frac{\lambda\,\Delta\phi}{4\pi T_c}
$$

最大无模糊速度 $v_{\max}=\lambda/(4T_c)$。速度分辨率随帧长增加而改善。仿真取 $\sigma_{v_r}=0.12\,\mathrm{m/s}$。

**关键点**：单帧只给出**径向**速度，切向速度不可观测。这是后面 EKF 初值必须加辅助不确定度的原因。

---

## 2. 极坐标到笛卡尔：伪速度的偏差

常用转换：

$$
p_x = r\cos\theta,\qquad p_y = r\sin\theta
$$

$$
\hat v_x = v_r\cos\theta,\qquad \hat v_y = v_r\sin\theta
$$

真实速度在极坐标下为

$$
\mathbf{v} = v_r\,\mathbf{e}_r + v_t\,\mathbf{e}_\theta ,
\qquad
\mathbf{e}_r=(\cos\theta,\sin\theta)^T,\quad
\mathbf{e}_\theta=(-\sin\theta,\cos\theta)^T
$$

上式只用 $v_r\mathbf{e}_r$，**丢失了切向分量 $v_t\mathbf{e}_\theta$**。当目标横向运动时，伪速度会有系统性偏差（量测值偏向视线方向），这是单雷达单帧的固有信息缺失，不是滤波器设计错误。处理方式：

1. 只在**新航迹初始化**时使用伪速度，并附加较大的初值方差 `cfg.pInitVelExtra`；
2. 后续由 EKF 用多帧量测把速度分量逐步观察出来（角度随时间变化带来可观测性）；
3. 若必须消除偏差，需要多雷达、多帧微分关联，或引入 IMM/运动约束。

由 $z=[r,\theta,v_r]^T$ 到初值 $x_0=[p_x,p_y,\hat v_x,\hat v_y]^T$ 的雅可比：

$$
G = \frac{\partial[p_x,p_y,\hat v_x,\hat v_y]}{\partial[r,\theta,v_r]}
=
\begin{bmatrix}
\cos\theta & -r\sin\theta & 0\\
\sin\theta &  r\cos\theta & 0\\
0 & -v_r\sin\theta & \cos\theta\\
0 &  v_r\cos\theta & \sin\theta
\end{bmatrix}
$$

新航迹协方差取

$$
P_0 = G R G^T + P_{\text{extra}},\qquad
P_{\text{extra}}=\mathrm{diag}(\sigma_{p}^2,\sigma_{p}^2,\sigma_{v}^2,\sigma_{v}^2)
$$

其中 $\sigma_p,\sigma_v$ 由 `cfg.pInitPosExtra`、`cfg.pInitVelExtra` 给出。

---

## 3. DBSCAN 聚类

### 3.1 密度定义

给定点集 $D$ 和距离度量 $d(\cdot,\cdot)$：

- **$\varepsilon$ 邻域**：$N_\varepsilon(p)=\{q\in D\mid d(p,q)\le\varepsilon\}$
- **核心点**：$|N_\varepsilon(p)|\ge \text{minPts}$
- **直接密度可达**：$q\in N_\varepsilon(p)$ 且 $p$ 是核心点
- **密度可达**：存在点链 $p_1,\dots,p_n$，$p_1=p$，$p_n=q$，且 $p_{i+1}$ 从 $p_i$ 直接密度可达
- **密度相连**：存在 $o$ 使得 $p,q$ 都从 $o$ 密度可达
- **簇**：极大密度相连点集；不属于任何簇的点为噪声点

DBSCAN 不需要预设簇数，能识别任意形状簇并显式标记噪声——这正适合雷达点云：目标回波是局部高密度区，杂波是稀疏离群点。

### 3.2 为什么必须归一化

原始量测三个分量的量纲和动态范围完全不同：

- 距离：几米到上百米
- 角度：约 $\pm 1$ rad
- 径向速度：约 $\pm 10$ m/s

若直接用欧氏距离，距离维主导，$r$ 相差 1 m 的点几乎不可能聚到一起，而角度/速度维被忽略。因此采用逐维尺度归一化的距离：

$$
d_{ij}^2 =
\left(\frac{r_i-r_j}{s_r}\right)^2
+
\left(\frac{\mathrm{wrap}_\pi(\theta_i-\theta_j)}{s_\theta}\right)^2
+
\left(\frac{v_{r,i}-v_{r,j}}{s_v}\right)^2
$$

其中 $\mathrm{wrap}_\pi(\cdot)$ 把角度差折算到 $[-\pi,\pi)$，避免 $\pm\pi$ 跨越处把同一个目标切成两个簇。仿真取

$$
(s_r,s_\theta,s_v)=(0.6\ \mathrm{m},\ 0.02\ \mathrm{rad},\ 0.5\ \mathrm{m/s})
$$

尺度可按"一个目标散射点的典型散布"来整定：$s_r\approx 2\sigma_{\text{scatter},r}$，$s_\theta\approx 2\sigma_{\text{scatter},\theta}$，$s_v\approx 2\sigma_{\text{scatter},v}$。然后 $\varepsilon$ 取 1.2–2.0，$\text{minPts}$ 取 4–8。

### 3.3 算法流程

```
labels[i] = 0                      % 0=未访问, -1=噪声
for i = 1..n:
    if labels[i] != 0: continue
    N = { j : d(i,j) <= eps }
    if |N| < minPts:
        labels[i] = -1; continue   % 暂标噪声
    c = new cluster id; labels[i] = c; seeds = N \ {i}
    while seeds 非空:
        j = pop(seeds)
        if labels[j] == -1:  labels[j] = c        % 边界点吸收
        elif labels[j] == 0:
            labels[j] = c
            Nj = { k : d(j,k) <= eps }
            if |Nj| >= minPts:                    % j 是核心点
                seeds += Nj 中未访问/噪声且不在 seeds 中的点
            end
        end
    end
end
```

**复杂度**：预计算 $n\times n$ 距离矩阵为 $O(n^2)$ 时间/空间；扩展过程每个点最多进出种子队列若干次，整体 $O(n^2)$。单帧几十到几百点足够实时。点数上千时可用 KD-tree 把邻域查询降到平均 $O(n\log n)$。

---

## 4. 簇质心与等效量测协方差

一个簇代表一个扩展目标的多散射点。压成一个量测：

**加权质心**（权重取 SNR 平移后的正值 $w_i$）：

$$
\mu = \frac{\sum_i w_i z_i}{\sum_i w_i},\qquad w_i = \mathrm{snr}_i-\min(\mathrm{snr})+1
$$

**加权样本协方差**（可靠性权重无偏形式）：

$$
S = \frac{\sum_i w_i (z_i-\mu)(z_i-\mu)^T}{1-\sum_i w_i^2}
$$

若直接用 $S$ 作为量测噪声，簇内点数少时会低估噪声、门限过紧，导致正确量测被拒。因此做收缩融合：

$$
R = \alpha S + (1-\alpha)\,R_0,\qquad
R_0 = \mathrm{diag}(\sigma_r^2,\sigma_\theta^2,\sigma_{v_r}^2),\quad \alpha=0.6
$$

再做对称化与 Cholesky 正定性检查，必要时加对角加载。这样 $R$ 同时包含"单次测量噪声"和"扩展目标散射展宽"，使后续卡方门限有正确的统计尺度。

---

## 5. 状态空间模型与过程噪声 $Q$ 的推导

### 5.1 连续时间模型

取匀速（CV）模型，连续白加速度噪声 $w(t)=[w_{p_x},w_{p_y}]^T$，谱密度 $q$：

$$
\dot x(t) = A x(t) + G w(t)
$$

$$
A=
\begin{bmatrix}
0&0&1&0\\
0&0&0&1\\
0&0&0&0\\
0&0&0&0
\end{bmatrix},
\qquad
G=
\begin{bmatrix}
0&0\\0&0\\1&0\\0&1
\end{bmatrix}
$$

### 5.2 离散状态转移

利用 $A^2=0$ 的幂零性质：

$$
F = e^{AT} = I + AT =
\begin{bmatrix}
1&0&T&0\\
0&1&0&T\\
0&0&1&0\\
0&0&0&1
\end{bmatrix}
$$

### 5.3 过程噪声协方差

$$
Q = \int_0^T F(\tau)\,G\,qI_2\,G^T F(\tau)^T\,d\tau
$$

其中 $F(\tau)=I+A\tau$，故

$$
G^T F(\tau)^T =
\begin{bmatrix}
\tau&0&1&0\\
0&\tau&0&1
\end{bmatrix}
$$

逐元素积分得到

$$
Q=q
\begin{bmatrix}
T^4/4 & 0 & T^3/2 & 0\\
0 & T^4/4 & 0 & T^3/2\\
T^3/2 & 0 & T^2 & 0\\
0 & T^3/2 & 0 & T^2
\end{bmatrix}
$$

代码中 `qAcc` 就是加速度白噪声标准差 $\sqrt{q}$。**整定经验**：$q$ 取小了滤波器跟不上机动，取大了跟踪抖动。对 $T=0.1$ s、$q^{1/2}=0.6\,\mathrm{m/s^2}$，位置过程噪声标准差约 $T^2 q^{1/2}/2=0.003$ m，很保守；若目标有机动可提高到 2–5。

---

## 6. 扩展卡尔曼滤波（EKF）推导

### 6.1 非线性量测函数

$$
h(x)=
\begin{bmatrix}
r\\\theta\\v_r
\end{bmatrix}
=
\begin{bmatrix}
\sqrt{p_x^2+p_y^2}\\
\operatorname{atan2}(p_y,p_x)\\
\dfrac{p_x v_x+p_y v_y}{r}
\end{bmatrix}
$$

第三行是速度在视线方向的投影：$v_r=\mathbf{v}^T\mathbf{e}_r$。

### 6.2 雅可比 $H=\partial h/\partial x$ 逐项推导

记 $r^2=p_x^2+p_y^2$，则 $\partial r/\partial p_x=p_x/r$、$\partial r/\partial p_y=p_y/r$。

**距离行**：

$$
\frac{\partial r}{\partial p_x}=\frac{p_x}{r},\quad
\frac{\partial r}{\partial p_y}=\frac{p_y}{r},\quad
\frac{\partial r}{\partial v_x}=\frac{\partial r}{\partial v_y}=0
$$

**角度行**：由 $\theta=\operatorname{atan2}(p_y,p_x)$，

$$
\frac{\partial\theta}{\partial p_x}=-\frac{p_y}{r^2},\qquad
\frac{\partial\theta}{\partial p_y}=\frac{p_x}{r^2}
$$

**径向速度行**：令 $v_r=(p_xv_x+p_yv_y)/r$。对 $p_x$ 求偏导（乘积 + 复合）：

$$
\frac{\partial v_r}{\partial p_x}
= \frac{v_x}{r} + (p_xv_x+p_yv_y)\frac{\partial (1/r)}{\partial p_x}
= \frac{v_x}{r} - v_r\frac{p_x}{r^2}
$$

同理

$$
\frac{\partial v_r}{\partial p_y}=\frac{v_y}{r}-v_r\frac{p_y}{r^2},\qquad
\frac{\partial v_r}{\partial v_x}=\frac{p_x}{r},\qquad
\frac{\partial v_r}{\partial v_y}=\frac{p_y}{r}
$$

因此

$$
H=
\begin{bmatrix}
p_x/r & p_y/r & 0 & 0\\
-p_y/r^2 & p_x/r^2 & 0 & 0\\
v_x/r-v_r p_x/r^2 & v_y/r-v_r p_y/r^2 & p_x/r & p_y/r
\end{bmatrix}
$$

代码里对 $r<10^{-3}$ 做了保护，避免原点附近除零。

### 6.3 预测

$$
\hat x_{k|k-1}=F\hat x_{k-1|k-1},\qquad
P_{k|k-1}=F P_{k-1|k-1}F^T+Q
$$

### 6.4 更新

在当前预测点线性化，计算新息与新息协方差：

$$
\nu = z - h(\hat x_{k|k-1}),\qquad \nu_\theta=\mathrm{wrap}_\pi(\nu_\theta)
$$

$$
S = H P_{k|k-1} H^T + R
$$

卡尔曼增益与状态更新：

$$
K = P_{k|k-1}H^T S^{-1},\qquad
\hat x_{k|k} = \hat x_{k|k-1}+K\nu
$$

协方差采用 **Joseph 形式**：

$$
P_{k|k} = (I-KH)P_{k|k-1}(I-KH)^T + K R K^T
$$

它被写成 $(I-KH)P(I-KH)^T$ 而不是简洁的 $(I-KH)P$，原因是后者在数值误差累积下容易失去对称性/正定性；Joseph 形式即使增益略有偏差也保持半正定，对定点实现尤其重要。

### 6.5 EKF 的一致性边界

- 门限的卡方分布在**线性高斯**假设下成立；EKF 线性化后有近似性，所以门限不能取太紧（本文用 0.99）。
- 目标接近雷达原点时 $\theta$、$v_r$ 的雅可比病态，需加距离下限保护。
- 量测维数为 3，状态维数为 4；单帧不能同时完整观测 $v_x,v_y$，可观测性靠多帧积累。

---

## 7. 数据关联

### 7.1 马氏距离与卡方门限

对每个"航迹 $m$ — 量测 $n$"组合，用该航迹的预测量测和新息协方差计算

$$
d_{mn}^2 = \nu_{mn}^T S_{mn}^{-1}\nu_{mn}
$$

在线性高斯假设下 $d^2\sim\chi^2_m$，其中 $m=\dim(z)=3$。取置信概率 $P$，门限 $\gamma$ 满足

$$
P(\chi^2_3\le\gamma)=P
$$

常用数值：

| 自由度 $m$ | $P=0.95$ | $P=0.99$ |
|---|---|---|
| 2 | 5.991 | 9.210 |
| **3** | **7.815** | **11.345** |
| 4 | 9.488 | 13.277 |
| 5 | 11.070 | 15.086 |

本文代码用 `chi2Threshold(3, 0.99) = 11.345`。**$d^2 > \gamma$ 的组合直接判为不可行**，代价矩阵对应元素置 `inf`，不参与指派。门限太小会拒绝正确量测，太大则把杂波关联进航迹。

### 7.2 一对一指派问题

单帧内，一个簇质心最多来自一个目标，一条航迹最多接收一个量测，因此是标准线性指派问题：

$$
\min_{x_{mn}\in\{0,1\}} \sum_{m,n} d_{mn}^2 x_{mn}
$$

$$
\text{s.t.}\quad \sum_n x_{mn}=1\ (\forall m),\qquad \sum_m x_{mn}=1\ (\forall n)
$$

**为什么不用贪心最近邻**：贪心在代价接近时会因处理顺序不同而得到不同结果，且可能出现"一个量测被先到的航迹抢走、后到的航迹被迫关联远量测"的次优解。匈牙利算法给出全局最优。

### 7.3 匈牙利算法（势函数 / 最短增广路）

引入行势 $u_m$、列势 $v_n$，保持对偶可行（约化代价非负）：

$$
\bar c_{mn} = c_{mn}-u_m-v_n \ge 0
$$

初始 $u=\max$ 行最小、$v=0$。对每一行执行一次增广路搜索：

1. 从未匹配行出发，遍历可达列，维护每列的最小约化代价 `minv` 与前驱 `way`；
2. 取 $\delta=\min \bar c$，对已访问的行列更新势：$u_m\!\mathrel{+}=\delta$，$v_n\!\mathrel{-}=\delta$；
3. 沿增广路翻转匹配状态，直到找到未匹配列；
4. 重复 $M$ 次得到最优匹配，复杂度 $O(M^2N)$（$M\le N$ 时 $O(n^3)$）。

代码中 `cost` 里的 `inf` 先被替换成大数，求解完成后再把对不可行组合的伪配对剔除。

### 7.4 关联后的处理

- 成功关联：EKF 更新，$hits\!+\!1$，$misses\!=\!0$
- 未关联航迹：只做预测（coasting），$misses\!+\!1$
- 未关联量测：启动暂定航迹（见第 8 节）

---

## 8. 航迹管理

采用最朴素的 M-of-N 逻辑（本文 2-of-2）：

1. **起始**：一帧未关联量测 → 暂定航迹（tentative），初值由第 2 节的 $G$ 变换给出；
2. **确认**：累计命中次数 `hits >= 2` → 转为 confirmed；
3. **暂定航迹删除**：连续 2 帧未命中 → 删除（有效抑制杂波起假航迹）；
4. **确认航迹删除**：连续 5 帧未命中 → 删除；
5. **航迹历史**：每帧记录位置用于绘图与评估。

这种逻辑简单可靠。更复杂的场景可换成概率数据关联（JPDA）处理密集回波，或用 IMM 处理机动目标。

---

## 9. 仿真设置与实测结果

### 9.1 场景

- 3 个扩展目标，匀速运动，初始位置 $(20,-5)$、$(35,12)$、$(50,-18)$ m
- 每目标每帧 9–12 个散射点，检测概率 0.95
- 平均每帧 20 个均匀杂波点
- 扫描周期 $T=0.1$ s，共 60 帧

### 9.2 评估指标

对每个确认航迹，每帧与真值做距离小于 5 m 的最近邻匹配（一对一，按距离升序贪心），然后统计

$$
\mathrm{RMSE}_{\text{pos}}=\sqrt{\frac{1}{N}\sum_k\left[(\hat p_x-p_x)^2+(\hat p_y-p_y)^2\right]}
$$

$$
\mathrm{RMSE}_{\text{vel}}=\sqrt{\frac{1}{N}\sum_k\left[(\hat v_x-v_x)^2+(\hat v_y-v_y)^2\right]}
$$

### 9.3 实测输出

```
最终确认航迹数: 3 / 目标数 3

目标1 (匹配59帧): 位置 0.068 m, 速度 0.128 m/s, 角度 0.14 deg
目标2 (匹配59帧): 位置 0.101 m, 速度 0.142 m/s, 角度 0.12 deg
目标3 (匹配59帧): 位置 0.143 m, 速度 0.296 m/s, 角度 0.14 deg
```

三目标全部正确起航并维持 59/60 帧，说明 DBSCAN 参数、门限和 EKF 初值协方差的搭配是自洽的。目标 3 速度误差略大，因为它横向速度最大（$v_y=0.8$ m/s），而单雷达对切向速度的可观测性最弱——这正是第 2 节所述的物理限制。

---

## 10. 工程实现注意事项

1. **量测空间选择**：在极坐标做 DBSCAN 更贴近传感器物理分辨率；若目标跨越 $\pm\pi$ 或原点，需包装角度差。
2. **协方差尺度**：门限和 Kalman 增益完全由 $R$ 决定，宁可稍大也不要低估。Hyper 参数整定时优先调 `cfg.dbscanScale` 和 `clusterToMeasurement` 里的收缩系数。
3. **矩阵求逆**：量测协方差 $S$ 是 3×3 对称正定阵。定点实现时用 Cholesky 分解解线性方程代替显式求逆（$K = (S\backslash (HP)^T)^T$ 形式），数值更稳、运算量更小。
4. **计算量**：DBSCAN 的 $O(n^2)$ 距离矩阵在主频几百 MHz 的 DSP 上、每帧百点量级是可接受的；点数更多时改用网格哈希或 KD-tree。匈牙利算法规模为"航迹数 × 簇数"，通常不到 10×10，可忽略。
5. **定点化**：状态量 $p$、$v$ 动态范围不同，建议分别定标；$F$ 中 $T$、$Q$ 中的 $T^2/T^3/T^4$ 用查表或右移实现；Joseph 更新比标准形式多几次乘法，但换取数值稳定性，值得。
6. **扩展方向**：密集多目标 → JPDA；强机动 → IMM（CV + CA）；多雷达 → 量测维数扩展，第 6 节雅可比按同样方法逐项求偏导即可。
