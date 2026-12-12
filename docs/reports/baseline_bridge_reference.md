# 等径球间液桥的吸力与断桥距离

2026-12-12。对照目标是分清两个问题。计量过的静止液桥，在固定球间距下能产生多大的吸力？给定桥体积时，准静态轴对称解能延续到多远？这里同时给出文献实验点、独立的 Young–Laplace 解、两种颗粒模型和原生 P1 联合求解器的固定双球实跑。[G3 湿球碰撞](../../cases/g3_soft_wet_ipc/g3_wet_soft_balls_collision.py)只用于提取尺度和判定适用范围。

**主要发现**　1.35 µL 液桥连接两颗固定的 3 mm 半径球时，三个间距下的联合求解器末段平均吸力均低于光滑球 Young–Laplace 解，偏差约 4.9%–20.9%。最大偏差出现在 0.860 mm。文献的准静态断桥距离约为 1.446 mm，独立解的折返间距为 1.433 mm。另将同一初态的球缓慢拉开，30° 的动态断桥间隙随拉开速度减半从约 1.90 降至 1.68 mm。

[原生记录与误差索引](baseline_bridge_reference/reference.json) · [148 组球间距数据](baseline_bridge_reference/isolated.csv) · [矢量图](baseline_bridge_reference/bridge.pdf)

## 相同最大间隙，停留时间会改变结果吗

**主对照。** 先在 0.86 mm 间隙静置 24 ms，再以 50 mm/s 的相对速度张开、以相同速率返回。在最大间隙分别停留 0.4 和 24.4 ms。长停留组将返回后的一段静止时间移到最宽处，保持总时长 108 ms、几何、材料、初始 128 个液点、夹具运动距离和速度不变。逐臂重建输入，核对两组从开始到最初 0.4 ms 停留结束的所有外步节点和粒子坐标完全相同，回到原位后逐节点复核固体几何。

![停留对照的规定运动、静止时的力衰减与不同峰值间隙下的返回力](baseline_bridge_reference/dwell.png)

图中蓝色为短停留，紫色为长停留。右图圆圈为 0.2 ms 外步，叉号为 0.1 ms。只画配对完成的点。橙线用 0.2 ms 的出发前拉力标定。[逐外步数据](baseline_bridge_reference/dwell.csv) · [所有完整与中止记录](baseline_bridge_reference/dwell.json) · [论文图与剪辑说明](baseline_sticky_ipc.md)

| 最大间隙 / mm | 外步 / ms | 短停留返回力 / mN | 长停留返回力 / mN | 长停留的跨接丢失时刻 / ms |
|---:|---:|---:|---:|---|
| 1.56 | 0.2 | 0.2038 | 0.1760 | 保持跨接 |
| 1.56 | 0.1 | 0.2038 | 0.1803 | 保持跨接 |
| 1.66 | 0.2 | 0.1862 | 约 0 | 59.6–59.8 |
| **1.70** | **0.2** | **0.1848** | **约 0** | **47.8–48.0** |
| 1.70 | 0.1 | 0.1941 | 约 0 | 45.7–45.8 |
| 1.74 | 0.2 | 0.1902 | 约 0 | 45.4–45.6 |

返回力取最后 6 ms 的向内反力均值，表中“约 0”均小于 0.0001 mN 的绝对值。以 1.70 mm 为展示点，长停留的最宽时段为 40.8–65.2 ms，液体在球静止时失去跨接，末态两团点数为 62 和 66，半步复核相同。两组分别在 58 和 82 ms 返回。改按各自返回后第 14–20 ms 统计，0.2 ms 外步的短、长停留仍为 0.1863 和约 0 mN。1.56 mm 则两组始终跨接。断开时刻受离散影响，128 点的分配只作定性证据。

**两个简化对照给出相反的预测。** 下节 4.128 mm 的 Sticky 静态法向势在出发前已对齐至 0.20784 mN，回到同一姿态仍给两组相同拉力。Willett 公式外接 1.446 mm 的不可逆断桥判据，则两组都预测为零。即使重调单一最大间隙阈值，在相同峰值下仍无法区分这对返回状态。这里未比较可积累时间、耗散或损伤的液桥模型。

**覆盖范围。** 16 次运行中 14 次完成，共 10,261 个接受段通过质量和独立几何审计。另有 1.84 mm 短停留的 0.2、0.1 ms 两次运行在返回静置阶段分别于 94.4、91.65 ms 后 Armijo 搜索失败。对应长停留虽完成，整档退出成对比较。下方早期行程对照另计。

## 回到相同位置，液体还在两球之间吗

**相同的静止球面几何，可以对应不同的液体分布与拉力。** 从上述 0.860 mm 桥出发，保持 24 ms，随后用 48 ms 拉开、48 ms 返回，再停留 20 ms。短行程最大间隙 1.260 mm，长行程 3.260 mm。行程与速度一起变化，这里检验运动历史，不分离两者各自的贡献。两端均用最后 6 ms 外步的平均反力，按每颗球向内为正。脚本逐节点复核初末固体位置，容差 10⁻¹² m。图中显示局部正投影，蓝点是液体采样。

![相同静止姿态下的初始液桥、小行程回程与大行程回程](baseline_bridge_reference/cycle.png)

| 原生 CPU 对照 | 出发前 / mN | 回到原间隙 / mN | 末段跨接占比 | 140 ms 液团点数 |
|---|---:|---:|---:|---|
| 始终静止 | 0.2078 | 0.2166 | 100% | 128 |
| 小行程 | 0.2078 | 0.1853 | 100% | 128 |
| 大行程 | 0.2078 | < 10⁻⁶ | 0% | 61 + 67 |
| 大行程，外步减半 | 0.2219 | < 10⁻⁶ | 0% | 62 + 66 |
| 大行程，零张力 | < 10⁻⁵ | < 10⁻⁵ | 100% | 128 |

[逐帧间隙、反力与液团数](baseline_bridge_reference/cycle.csv) · [两种组装与五种力程的 Sticky 静态探针](baseline_bridge_reference/cycle_sticky.csv) · [运行、阈值和审计记录](baseline_bridge_reference/cycle.json)

- **给干黏附完整的初始标定。** 在实际 P1 表面上调用与[自由双球](baseline_sticky_ipc.md)相同的 IPC Toolkit 法向势，仅测试给定姿态的瞬时反力。取 0.129、0.516、1.032、2.580、4.128 mm 五种范围，分别用单位强度的合力匹配出发前 0.20784 mN。合力为零或反向的配置没有正强度解，表中留空。图中选用覆盖整个行程的 4.128 mm、`IPC` 组装，ε_c = 1.5102×10⁻⁵。直接复核返回时合力仍为 0.20784 mN。这是对瞬时法向势的限制，未覆盖切向黏附、损伤或其他历史模型。
- **给简化液桥保留状态。** 已知桥量和起始连通性，在超过 Willett 极限 1.446 mm 后记为已断，间隙始终为正，本试验不添加重新成桥规则。此处把同一开关分别接到 Willett 和 Bagheri 力公式上，属于本仓对照假设。两者都能解释小行程保留吸引、大行程回到零。未断开时返回力分别为 0.1821、0.2523 mN。单独展示断桥开关不足以说明显式液体的价值。渲染出的颈缩、两侧残液和随流动变化的传力才是可继续核查的输出。
- **区别连通与拉力。** 零张力组有两次跨接状态切换，回程再次跨接但平均拉力近零。液点连通是几何探针。仅 128 个点，61/67 和 62/66 的细小差别不作残液分配精度结论。
- **时间步复核。** 原 0.1 ms 外步的 144 ms 运行 `20261212T060449Z_3c8b036a` 在 141.6 ms 后 Armijo 搜索失败，排除整条记录。只将最后静止阶段缩短到 20 ms 后，从头重算并通过审计。其余四臂保留完整 144 ms 审计，表中统一截到 140 ms。五条有效轨迹均通过质量审计和流固、固固、翻转 0/0/0 回放。

## 定量吸力与准静态极限

![公开测量点、独立解和固定间隙下的原生力值](baseline_bridge_reference/bridge.png)

## 固定球实跑

[hold.py](../../scripts/bridge_reference/hold.py) 从原算例的 `standard` 构型派生仓外临时 IR `bridge_reference_hold`。保留两球的 P1 剖分、半径、材料参数、粒距 0.215 mm、表面张力 0.072 N/m、接触角 30°、零重力和薄液臂运动黏度 10⁻⁵ m²/s。球心改为 ±(R + D/2)，固定全部固体节点，初速归零，移除两层球壳涂液。每次用高 D、半径 √(V/(πD)) 的圆柱独立采样液桥，保证初始质量除以参考密度为 V = 1.35 µL。改变 D 会改变初始采样及粒子数。固定边界排除了软体变形，所有实跑均从圆柱松弛，未用理论曲面初始化或据结果调参。

求解器 `sphipc_cpu`，版本 `a2290ee9b5896357a0bcf65e3392b7170ec52642`，可执行文件 SHA-256 为 `d8e0c14e2f680e22c125f3b426c86fbddba5684e3f468a35d06aeace30aad8f1`。每组运行 24 ms。按[标准轨迹的壁面合力](../../src/sphbench/adapters/native.py)取 `(F_left,x − F_right,x)/2`，相吸为正。包含 IPC 和壁面交换各项。对 (18,24] ms 等间隔外步末帧求均值和总体标准差，与 (12,18] ms 比较。标准差只描述时间波动。下表力的单位均为 mN，偏差为末段均值相对 Young–Laplace 解的有符号差。

| D / mm | Δt / ms | 粒子数 | 前段均值 | 末段均值 ± 标准差 | Young–Laplace | Willett 简式 | Bagheri | 偏差 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.645 | 0.2 | 135 | 0.30754 | 0.30772 ± 0.00185 | 0.34817 | 0.27202 | 0.33987 | −11.62% |
| 0.860 | 0.2 | 128 | 0.20804 | 0.20784 ± 0.00010 | 0.26282 | 0.18208 | 0.25226 | −20.92% |
| 1.075 | 0.2 | 125 | 0.19473 | 0.19464 ± 0.00011 | 0.20465 | 0.12912 | 0.19397 | −4.89% |
| 0.860 | 0.1 | 128 | 0.22193 | 0.22193 ± 0.00132 | 0.26282 | 0.18208 | 0.25226 | −15.56% |

三个 0.2 ms 算例末段各 30 帧均连通两壁，且全部粒子属于单个连通分量。液体 RMS 速度依次为 11.09、1.83、2.61 mm/s，以此计算的 We、Ca 分别小于 0.00513、0.00155。最小间距组仍有 61.7 mm/s 的瞬时局部速度。两侧 x 向力之和的最大绝对值低于 0.90 µN。

**步长敏感性**　0.860 mm 的两组 `solids_sha256` 与 `initial_liquid_sha256` 分别相同。步长减半后末段 60 帧均连通，平均力增加 6.78%，RMS 速度为 7.75 mm/s，两侧 x 向力之和的峰值为 4.55 µN。时间波动小不能证明步长收敛。球面三角化、接触角离散误差、圆柱初态及仅 3–5 层的粒子采样也可能影响结果。

四个运行的独立重放均为流固穿越 0、固固穿越 0、四面体翻转 0，质量预算通过。按表顺序的运行 ID 分别为 `20261212T030116Z_159f8cc3`、`20261212T025935Z_5610d768`、`20261212T025940Z_30455a35`、`20261212T030150Z_43d91415`。

## 同一液桥的拉伸与脱开

[拉开脚本](../../scripts/bridge_reference/pull.py)从四层间距的固定球输入生成五臂，逐字段核查两球与 128 个液点的初态。先在 0.860 mm 间隙松弛 24 ms，再沿球心连线对称拉开，每球移动 1.2 mm。球形固定，球间距由夹具指定。全程间隙均大于[湿球对照](baseline_sticky_ipc.md)所用的 0.129 mm 法向黏附范围。下图虚线仅给出 30° 静态参考。图中彩条表示在接受端点上观测到同一团液体同时邻近两球。

![受控拉开时的壁面反力及跨接状态](baseline_bridge_reference/pull.png)

| 条件 | 相对速度 / (m/s) | 外步 / ms | 拉开前吸力 / mN | 失去跨接的间隙区间 / mm | 随后液团数 | 开启功 / µJ |
|---|---:|---:|---:|---:|---:|---:|
| 30° | 0.050 | 0.2 | 0.20784 | 1.890–1.900 | 2 | 0.14020 |
| 30° 减半步长 | 0.050 | 0.1 | 0.22193 | 1.845–1.850 | 2 | 0.14633 |
| 30° 减半速度 | 0.025 | 0.2 | 0.20784 | 1.675–1.680 | 2 | 0.11544 |
| 90° | 0.050 | 0.2 | 0.09823 | 2.520–2.530 | 2 | 0.20882 |
| 零表面张力 | 0.050 | 0.2 | <0.00001 | 1.320–1.330 | 1 | 0.00009 |

吸力取拉开前最后 6 ms 的均值。开启功按每个接受段的末端向内合力乘间隙增量累加，包含黏性和其他壁面交换。沿用 [G3 跨接判据](../../src/sphbench/probes_group3.py)，两端分别给出最后跨接和首次失去跨接的间隙。五臂均从跨接开始且仅切换一次。零张力时仍有空间上连续的粒子，开启功却接近零。此时脱开后一帧仍为单团液体，不能写成颈缩断裂。

减慢拉开比减半步长更显著地缩短 30° 桥的延续距离。当前仅两档速度和单一空间分辨率，不能推断准静态收敛。90° 起始吸力较小却能延续到更大间隙，和自由碰撞中两档接触角的连通时长排序不同。这里控制了桥体积和拉开运动，碰撞中可流入液桥的液量、球体变形与分离速度都在变化。两组结果不支持接触角单独决定断开时刻。

五臂共 2,400 个接受段使用与固定球相同的 CPU 程序，通过质量和独立几何审计，流固、固固命中及四面体翻转均为零。[逐段记录](baseline_bridge_reference/pull.csv) · [参数、静态参考与运行指纹](baseline_bridge_reference/pull.json)

## 外部实验核验

[Willett 等，Langmuir 2000](https://doi.org/10.1021/la000657y) 的等径蓝宝石球试验由 [Gladkyy 与 Schwarze，2014，表 1、图 2](https://arxiv.org/pdf/1403.7926#page=4) 复绘。取 W11 工况，R = 2.381 mm，γ = 20.6 mN/m，θ = 0°，V = 13.6 **nL**。[compare.py](../../scripts/bridge_reference/compare.py) 读取[复绘论文的源文件](https://arxiv.org/src/1403.7926v2)，核对 `willett_1a_1.eps` 与配套 TeX 文件的 SHA-256，从主图的 `TriU` 标志提取 47 个实验点，排除图例和两处嵌图。按横轴刻度 (858,4365) 对应 (0,250) µm、纵轴 (704,4497) 对应 (0,350) µN 线性还原。源坐标网格约 0.071 µm × 0.092 µN，原论文读图和复绘另有误差。

比较区间统一取 0 ≤ D ≤ 0.9 min(D折返, D断桥)，避开断桥附近的强敏感区。W11 中分别预测 240.56 和 241.09 µm，39 个标志点落入区间，最远 214.29 µm。其余 8 点仍在图中显示。逐点等权，MAPE 的分母为该点实测吸力，未拟合接触角或体积。

| 模型 | MAE / µN | RMSE / µN | MAPE |
|---|---:|---:|---:|
| 轴对称 Young–Laplace 数值解 | 3.04 | 4.74 | 3.24% |
| Willett 简式 | 6.45 | 9.38 | 11.54% |
| Bagheri、Roy 与 Pöschel | 2.96 | 4.75 | 2.96% |

这一对照核验的是文献模型和独立数值解。实验液体、球材质与 G3 不同，且 W11 来自 Willett 自身工作，不能视为留出实验。两种较接近的预测之间仅约 0.07 µN 的 MAE 差异不足以判别优劣。

## 模型、适用范围与数值检查

- [Willett 简式](https://doi.org/10.1021/la000657y) 采用 [Gladkyy 与 Schwarze 式 2、6、8](https://arxiv.org/pdf/1403.7926#page=2) 的记号。令 D 为两球面之间的完整间隙，v = V/R³，s = D/(2√(V/R))。吸力为 2πRγ cosθ / (1 + 2.1s + 10s²)。断桥距为 R(1 + θ/2)(v¹ᐟ³ + 0.1v²ᐟ³)，θ 以弧度计。简式对等径球给出的范围为 θ < 50°、v < 0.1。
- [Bagheri、Roy 与 Pöschel，Computational Particle Mechanics 2024](https://doi.org/10.1007/s40571-024-00772-5) 的颗粒桥力按[公开版式 17、18、24–30](https://arxiv.org/pdf/2310.11485#page=15) 独立实现。该式以 D/D断桥 标度距离，与 Willett 共用断桥律。式 25 的指数作用于正弦函数内的角度。两种拟合律都是已有桥的准静态吸力近似，不描述涂层汇流、撞击耗散及接触线迟滞。图形学中的[湿衣物毛细桥模型](https://doi.org/10.1111/cgf.70236)针对织物与人体的湿黏附，此处只比较具有相同等径球边界条件的模型。
- [bridge_models.py](../../scripts/bridge_reference/bridge_models.py) 另解等径球、等接触角、零重力、定体积的 Young–Laplace 边值问题。几何边界与分支见 [Kruyt 与 Millet，JFM 2017](https://doi.org/10.1017/jfm.2016.790)。三种方法的脚本共同限制为 10⁻⁶ ≤ v < 0.1、0° ≤ θ ≤ 40°，拒绝负间隙和超出各自极限的输入。这里的 40° 是此次实现的保守计算范围。

长度用 R 无量纲化，轴向坐标 z 从颈部起算，径向坐标 r，子午线弧长 ℓ，颈半径 n，接触线半径 b。利用一次积分 dz/dℓ = (A + Br²)/r，边界条件给出 B = [b sin(θ + asin b) − n]/(b² − n²)，A = n − Bn²。实际吸力为 2πRγA。以 r = n + (b − n)t² 消除颈部可积奇异性，积分后扣除两个球冠体积。固定 n 求解满足体积的 b，再对 n 求间距极大值，取连接至 D = 0 的较大颈分支。折返点只是该对称平衡分支的极限，未求扰动稳定性。

[测试](../../tests/test_bridge_reference.py) 覆盖零压差悬链面解析解、折返两侧和定容能量导数。下表每个体积在共同极限一半处的能量差分与力相对差均小于 4×10⁻¹⁰。48 点增至 96 点 Gauss–Legendre 求积后，该处的力及折返距离相对差均低于 10⁻¹²。

## G3 尺度的隔离桥预测

取薄液臂 R、γ、θ，另行指定桥体积。每档在共同区间上等间隔取 37 点，误差分母改为独立 Young–Laplace 解。最后一列为折返颈直径相对 `standard` 粒距的比值。每个体积只对应一种光滑球预测。

| v | V / µL | 折返 / mm | 断桥律 / mm | Willett MAPE | Bagheri MAPE | 颈直径 / dx |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | 0.027 | 0.3734 | 0.3823 | 19.05% | 3.63% | 0.69 |
| 0.010 | 0.270 | 0.8175 | 0.8331 | 21.16% | 3.36% | 1.48 |
| 0.050 | 1.350 | 1.4329 | 1.4459 | 23.35% | 3.04% | 2.54 |
| 0.080 | 2.160 | 1.6948 | 1.7014 | 24.27% | 2.68% | 2.97 |

0.027 µL 只有约 2.67 个原涂膜粒子的等效质量。1.35 µL 在 `fine` 的折返颈直径也只跨 2.87 个粒距。当前更适合比较远离折返的力值，断桥点仍需要空间细化验证。

## 原湿球碰撞的边界

[g3_inventory.py](../../scripts/bridge_reference/g3_inventory.py) 重新构建并验证 IR。两颗球相对初速 U = 1.5 m/s，初始间隙 2.5 mm，E = 3.2 kPa，γ/(ER) = 0.0075，ρ = 1000 kg/m³，We = ρU²R/γ = 93.75。Ca = ρνU/γ，薄、厚液分别为 0.208 和 20.83。`base`、`standard`、`fine` 两层涂膜总量分别为 244.50、230.90、229.09 µL。膜内半径随 dx 变化，相应 v 均大于 8。拟合律要求的是单个隔离桥体积，在此尺度下须小于 2.7 µL。

以下只读复核 `runs/g3_ball_linear/single/g3_wet_soft_balls_collision` 的 18 ms 历史端点。已按同一时窗核对当前 IR 的输入哈希、物理参数和分组，检查原审计通过、三类几何失败均为 0、质量预算通过，并以[原探针](../../src/sphbench/probes_group3.py)重算端点。三组当时均处于连通状态。`bridge_mass_kg` 仅计入同时接触两球的连通分量落在限定轴向薄层和径向范围内的质量。它随运动与采样改变，不能直接换算成拟合公式所需的定容桥。

| 臂 | 归档 ID | 角度 | 端点间隙 / mm | 相对速度 / (m/s) | 探针质量 / mg |
|---|---|---:|---:|---:|---:|
| thin_liquid | `20261204T061925Z_5b3135da` | 30° | 3.560 | 0.422 | 56.96 |
| thick_liquid | `20261204T061924Z_1d27407e` | 30° | 0.555 | −0.081 | 19.39 |
| no_wetting | `20261204T062610Z_981e449a` | 90° | 3.935 | 0.495 | 58.19 |

液量未知、运动剧烈且存在变形，三组均不参与静态力误差排名。90° 还超出了角度适用域。干态没有液桥，吸力与断桥位置记 N/A。

## 复现

在基准仓根目录运行 PowerShell。只生成隔离桥预测时，执行 `.venv/Scripts/python.exe scripts/bridge_reference/compare.py --out ../baselines/bridge_reference/isolated`，无需下载文件或运行原生求解器。

下列命令重算 W11 和固定双球。`hold.py` 通过基准仓 `execute` 入口运行，依赖已构建的 `sphipc_cpu`。默认没有联网测试，设定源文件环境变量后开启 W11 核验。

```powershell
$root = '../baselines/bridge_reference'
New-Item -ItemType Directory -Force $root | Out-Null
$env:SPHBENCH_W11_SOURCE = "$root/glad.tar.gz"
curl.exe -fSL https://arxiv.org/src/1403.7926v2 -o $env:SPHBENCH_W11_SOURCE
.venv/Scripts/python.exe -m pytest tests/test_bridge_reference.py -q
$holds = "$root/holds"
foreach ($n in 3,4,5) {
    .venv/Scripts/python.exe scripts/bridge_reference/hold.py --out $holds --layers $n
}
.venv/Scripts/python.exe scripts/bridge_reference/hold.py --out $holds --layers 4 --half-dt
$held = Get-ChildItem $holds -Recurse -File -Filter hold.json | ForEach-Object {
    '--hold-run'
    $_.DirectoryName
}
.venv/Scripts/python.exe scripts/bridge_reference/compare.py --out "$root/results" --w11-source $env:SPHBENCH_W11_SOURCE @held
```

可在同一条 `compare.py` 命令中重复追加 `--collision-run <存档目录>`，以复核上表三份湿球轨迹。示例目录为 `runs/g3_ball_linear/single/g3_wet_soft_balls_collision/thin_liquid/sphipc_cuda/standard/20261204T061925Z_5b3135da`。重新跑多轮时，可用 `--hold-run` 逐项选择该轮归档。脚本检查原生版本一致性，并从轨迹重算末段统计。

结果目录中的 `reference.json` 保存材料、哈希、端点、误差和数值自检。`isolated.csv` 保存 148 个间隙采样的 SI 力值。`bridge.png` 与 `bridge.pdf` 给出 W11 和 G3 尺度两幅曲线，联合求解器标记的误差线为末段一倍标准差。原生轨迹和下载文件均保留在仓外。

拉开实验另选干净的输出根目录。`--arms` 支持分批执行，`--report` 要求每臂各一条完整记录，重新校验输入、实际夹具位置、时钟和审计。下例与实跑使用相同分组。

```powershell
python scripts/bridge_reference/pull.py --out runs/spull --arms wet neutral zero_gamma
python scripts/bridge_reference/pull.py --out runs/spull --arms half_dt slower
$pulls = (Get-ChildItem runs/spull/*/bridge_reference_pull/*/sphipc_cpu/standard/* -Directory).FullName
python scripts/bridge_reference/pull.py --report @pulls --out runs/spull/results
```

[往返对照](../../scripts/bridge_reference/cycle.py)复用相同的初始桥和分段运动检查。先按[法向黏附环境](baseline_sticky_ipc.md)设置 `SPHBENCH_STICKY_PYTHON`，在独立目录执行。`--report` 会在该环境中调用[静态反力探针](../../scripts/sticky_ipc/traction.py)。本机 `runs/bcy` 另含一次中止记录，复核时只选已完成的五臂。

```powershell
python scripts/bridge_reference/cycle.py --out runs/bridge_cycle
$cycles = Get-ChildItem runs/bridge_cycle/*/bridge_reference_cycle/*/sphipc_cpu/standard/*/summary.json | Where-Object {
    (Get-Content $_.FullName -Raw | ConvertFrom-Json).status -eq 'completed'
} | Select-Object -ExpandProperty DirectoryName
python scripts/bridge_reference/cycle.py --report @cycles --out runs/bridge_cycle/results --video
```

影片以原生 0.2 ms 外步的静止、小行程、大行程三臂生成，包含最后额外的 4 ms 静止段。半步核查与上表一律截止到 140 ms。

[停留实验](../../scripts/bridge_reference/dwell.py)沿用同一液桥。对照仅允许两处静止阶段时长变化。`--arms brief` 和 `--arms held` 可分别运行。下列每个输出目录只放一轮，汇总接受中止记录但不把它计入配对。`--reference` 默认读取上方往返实验的 `cycle.json`，检查初始桥、求解器版本和初始拉力。绘制图中法向势参考线时固定原始步长的标定。

```powershell
foreach ($g in 1560,1660,1700,1740,1840) {
    foreach ($a in 'brief','held') {
        python scripts/bridge_reference/dwell.py --peak-um $g --arms $a --out "runs/bridge_dwell/$g"
    }
}
foreach ($g in 1560,1700,1840) {
    foreach ($a in 'brief','held') {
        python scripts/bridge_reference/dwell.py --peak-um $g --half-dt --arms $a --out "runs/bridge_dwell/${g}_half"
    }
}
$runs = (Get-ChildItem runs/bridge_dwell/*/*/bridge_reference_dwell/*/sphipc_cpu/standard/*/summary.json).DirectoryName
python scripts/bridge_reference/dwell.py --report @runs --out runs/bridge_dwell/results
```
