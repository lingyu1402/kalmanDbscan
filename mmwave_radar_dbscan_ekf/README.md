# 毫米波雷达 DBSCAN — 数据关联 — EKF 联合仿真

一套可直接运行的 MATLAB 仿真：从雷达点迹（**距离 / 方位角 / 径向速度**三个维度）出发，完成 DBSCAN 聚类、簇质心提取、卡方门限 + 匈牙利一对一关联、扩展卡尔曼滤波跟踪与航迹管理，并给出可视化与 RMSE 评估。

**全部函数只用 base MATLAB 实现**，不依赖 Statistics / Mapping / Optimization 工具箱。已在 MATLAB R2025b 无界面模式下完整跑通。

---

## 1. 运行方法

```matlab
cd('C:/Users/Jango/WorkBuddy/2026-12-01-08-53-46/mmwave_radar_dbscan_ekf')
main_demo
```

运行后命令行输出各目标 RMSE，并弹出 4 个图形窗口：

1. **最后一帧**：点迹（灰色为杂波，彩色为簇）、簇质心（菱形）、真值（方块）、EKF 航迹（圆圈）
2. **轨迹叠加**：真值虚线 + 航迹实线
3. **目标 1 的距离 / 角度 / 径向速度时序**：真值、簇质心量测、EKF 估计三条曲线对比
4. **位置 RMSE 曲线**

**EKF / UKF / 粒子滤波对比**（双场景、20 次蒙特卡洛）：

```matlab
main_compare_filters
```

无图形环境下做数值校验：

```bash
RADAR_NO_PLOT=1 matlab -batch "cd('.../mmwave_radar_dbscan_ekf'); main_demo"
RADAR_NO_PLOT=1 matlab -batch "cd('.../mmwave_radar_dbscan_ekf'); main_compare_filters"
```

打印学习材料：`毫米波雷达跟踪算法学习手册.html`（浏览器 Ctrl+P）、`毫米波雷达跟踪算法学习手册.pdf`（已生成 A4 版）。

---

## 2. 文件结构

```
mmwave_radar_dbscan_ekf/
├── main_demo.m                  主程序：参数配置、仿真循环、评估、绘图
├── main_compare_filters.m       EKF/UKF/PF 双场景蒙特卡洛对比仿真
├── build_printable_html.py      由 Markdown 生成 A4 打印 HTML（纯标准库）
├── 毫米波雷达跟踪算法学习手册.md     综合学习手册（六篇 + 附录，纯 ASCII 公式）
├── 毫米波雷达跟踪算法学习手册.html   同上，A4 打印排版，浏览器 Ctrl+P
├── 毫米波雷达跟踪算法学习手册.pdf    同上，已生成的 A4 PDF
├── 算法推导.md                  完整公式推导（纯 ASCII 公式版，MATLAB 里直接可读）
├── 算法推导_LaTeX公式版.md      同一推导的 LaTeX 排版版（MATLAB 打开会乱码，仅供支持公式渲染的环境使用）
├── README.md                    本文件
└── src/
    ├── simRadarScene.m          一帧点迹生成：扩展目标散射点 + 漏检 + 杂波
    ├── wrapToPiLocal.m          角度折算到 [-pi, pi)，不依赖 Mapping Toolbox
    ├── chi2Threshold.m          卡方分位数表（自由度 1~6，概率 0.95 / 0.99）
    ├── dbscanPolar.m            极坐标三维 DBSCAN，含角度环绕与归一化
    ├── clusterToMeasurement.m   簇 -> 等效量测 z(3x1) + 协方差 R(3x3)
    ├── polarMeasure.m           量测函数 h(x)，UKF/PF 共用（无雅可比）
    ├── polarMeasJacobian.m      量测函数 h(x) 与雅可比 H
    ├── ekfPredict.m             CV 模型一步预测与过程噪声 Q
    ├── innovationPolar.m        新息、S、马氏距离 d^2
    ├── ekfUpdatePolar.m         EKF 更新（Joseph 形式协方差）
    ├── ukfPolar.m               无迹卡尔曼滤波（sigma 点 + 角度对齐）
    ├── pfPolar.m                粒子滤波（对数域加权 + 按需重采样）
    ├── hungarianAssign.m        匈牙利算法一对一指派，支持 inf 禁止组合
    └── initTrackFromPolar.m     单帧量测启动新航迹（伪速度 + 附加不确定度）
```

---

## 3. 处理流程

```
真值 (px,py,vx,vy)
      │
      ├─ 散射点展宽 + 检测概率 + 杂波 ──> 点迹 z=[r,theta,vr] + snr
      │                                      │
      │                                  DBSCAN（归一化空间）
      │                                      │
      │                          簇质心 mu 与收缩协方差 R
      │                                      │
      ├────────────── 航迹预测 (F, Q) ────────┤
      │                                      │
      │                      马氏距离 d^2 + chi^2 门限 -> 代价矩阵
      │                                      │
      │                         匈牙利最优一对一关联
      │                                      │
      └────── EKF 更新 / 外推 ──> 航迹管理（起始、确认、删除）──> 评估
```

---

## 4. 关键参数说明

参数集中在 `main_demo.m` 顶部的 `cfg` 结构体。

| 参数 | 默认值 | 含义 / 整定建议 |
|---|---|---|
| `T` | 0.1 s | 扫描周期 |
| `Nscan` | 60 | 仿真帧数 |
| `seed` | 20261201 | 固定随机种子，结果可复现 |
| `radarNoise` | `[0.15, 0.3π/180, 0.12]` | 单次量测标准差 `[r(m), theta(rad), vr(m/s)]` |
| `scatterPerTarget` | `[10, 12, 9]` | 每目标每帧散射点数，模拟扩展目标 |
| `scatterSpread` | `[0.35, 0.6π/180, 0.25]` | 散射点在三维量测空间的展宽 |
| `pDet` | 0.95 | 单散射点检测概率 |
| `nClutter` | 20 | 平均每帧杂波点数 |
| `dbscanScale` | `[0.6, 0.02, 0.5]` | **DBSCAN 各维归一化尺度，最重要的聚类参数** |
| `eps` | 1.5 | 归一化空间邻域半径，典型 1.2–2.0 |
| `minPts` | 5 | 核心点最小邻域点数，典型 4–8 |
| `qAcc` | 0.6 m/s^2 | 过程噪声（加速度白噪声标准差）；目标机动时提高到 2–5 |
| `gateProb` | 0.99 | 卡方门限置信概率；密集杂波可放宽到 0.999 |
| `pInitPosExtra` / `pInitVelExtra` | 2.0 / 1.5 | 新航迹附加不确定度，抑制伪速度偏差 |
| `nConfirmHits` | 2 | 暂定转确认所需命中数 |
| `nDeleteMisses` | 5 | 确认航迹连续丢失删除阈值 |
| `tentMaxMisses` | 2 | 暂定航迹连续丢失删除阈值 |
| `matchGateDist` | 5 m | 评估时航迹-真值匹配门限 |

**整定顺序建议**：先固定 `cfg.radarNoise` 和 `scatterSpread`（由传感器/目标特性决定），再调 `dbscanScale` 使同一目标的散射点能聚成一簇，然后调 `eps`/`minPts` 使杂波不成簇，最后调 `gateProb` 和 `qAcc` 平衡误关联与跟踪抖动。

---

## 5. 实测结果（默认参数）

```
最终确认航迹数: 3 / 目标数 3

目标1 (匹配59帧): 位置 0.068 m, 速度 0.128 m/s
目标2 (匹配59帧): 位置 0.101 m, 速度 0.142 m/s
目标3 (匹配59帧): 位置 0.143 m, 速度 0.296 m/s
```

三个目标全部正确起航并保持跟踪。目标 3 速度误差略大，原因是其横向速度分量最大（vy=0.8 m/s），而单雷达单帧只测径向速度，切向速度靠多帧积累才可观——这是物理限制，不是调参问题。

**三滤波器对比**（20 次蒙特卡洛，详见手册 4.8.2 节）：

| 场景 | EKF 位置 RMSE | UKF 位置 RMSE | PF 位置 RMSE |
|---|---|---|---|
| A 常规 | 0.0737 m | 0.0743 m | 0.1098 m |
| B 大初值误差 | 0.0798 m | 0.0764 m | 2.5831 m（粒子贫化） |

结论：常规场景 EKF 性价比最高；大初值误差下 UKF 速度精度改善约 26%；标准 PF 在初始不确定性大时需要数千粒子且仍可能发散，不宜默认选用。

---

## 6. 接入真实雷达数据

只需替换 `main_demo.m` 第 1 步的数据来源，后续链路不用改：

```matlab
% 把你的数据整理成 nDet x 3 矩阵，单位统一为 [m, rad, m/s]
det.z   = yourRangeAngleVelocityMatrix;
det.snr = yourSnrVector;              % 没有 SNR 就全设为 1
```

然后按真实传感器特性修改：

1. `cfg.radarNoise`：取数据手册或静态标定的距离/角度/速度噪声；
2. `cfg.dbscanScale`：按目标散射点数与展宽调整；
3. `cfg.clutterRange/Angle/Vel`：改成实际观测窗；
4. 若角度用角度制，输入前先转弧度。

若数据已经是笛卡尔坐标 `[x, y]`，则跳过 DBSCAN 的极坐标归一化，直接把 `polarMeasJacobian.m` 换成线性量测 `H=[1 0 0 0; 0 1 0 0]`，其余结构不变。

---

## 7. 已知边界

- DBSCAN 在目标距离很近、簇互相重叠时会合并，此时应改用 GMM 或基于跟踪门限的关联。
- EKF 的卡方门限在线性化后是近似成立；量测噪声大、目标接近原点时门限应适当放宽。
- 单雷达单航迹对切向速度的可观测性弱，强机动目标建议换 IMM（CV + CA）。
- `chi2Threshold.m` 只覆盖自由度 1–6、概率 0.95/0.99；其他取值请扩展查表或调用 `chi2inv`。
