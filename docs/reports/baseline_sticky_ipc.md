# Sticky IPC 法向黏附与显式液体的受控对照

本轮复现 [Fang 等人论文](https://xuan-li.github.io/pdf/publications/fang2023adhesion.pdf) §4.1–4.2 的法向黏附，检验在完全相同的软体初态上，仅靠短程法向吸引能多大程度改变回弹。论文引用见 [IEEE TVCG 30(8), 5596–5608](https://doi.org/10.1109/TVCG.2023.3295656)。

## 论文插图与展示影片

[正文候选图 PDF](baseline_sticky_ipc/demo/comparison.pdf) · [高清 PNG](baseline_sticky_ipc/demo/comparison.png) · [本机英文影片](baseline_sticky_ipc/demo/comparison.mp4) · [剪辑帧号、输入与指纹](baseline_sticky_ipc/demo/edit.json)

![调到相近的初次回弹和软片间隙，再观察后续运动、形变路径及返回同一姿态的液体状态](baseline_sticky_ipc/demo/comparison.png)

**写作建议。** 先承认法向黏附能再现回弹抑制和软片合拢，再逐步固定易被质疑的因素。球匹配分离速度，片匹配尖端间隙，最后直接规定同一路径和最大间隙。在最后一组中，仅移动一段静止时间，返回后仍能留下完全不同的液体分布和拉力。这是显式液体给动画带来的可见差异。带有时间或损伤状态的简化模型也可能复现其中部分现象，本文只比较实测的法向势与给定断桥规则。

**英文图注草稿**

> **Wet contact under matched observations.** (a) We fit the normal adhesion term of Fang et al. (2024) on the same tetrahedral mesh. At 18 ms the opening speed and center distance agree with the film-coated pair to within 1%. The wet pair continues to slow as the bridge stretches. (b) After a separate fit to the strip tip gap at 16 ms, the wet strips show an earlier outward flare and greater midspan deflection. (c) Both simulations use the same liquid inventory, prescribed stroke and peak gap. Moving 24 ms of rest to the widest gap lets the bridge break before the return. The dashed line shows the normal attraction fitted at the initial resting pose. Liquid surfaces are reconstructed for display.

| 影片位置 / s | 镜头与解说重点 |
|---|---|
| 0–9.43 | 开场先看 18 ms 的对齐结果，再回放碰撞。指出只有右侧有液体质量，左侧是法向项复现。 |
| 9.43–23.90 | 同步切宽景并继续分离。保留碰撞全程速度曲线，让读者看到峰值差异。 |
| 23.90–37.37 | 允许软片重新调参。8 ms 看尖端运动方向，16 ms 看中部内移。斜视投影重叠不能作为接触判据。 |
| 37.37–54.00 | [相同最大间隙的停留实验](baseline_bridge_reference.md)。两侧均为本方法。右侧球静止期间发生断桥。 |
| 54.00–59.93 | 切回原始粒子与三种返回力。Sticky 是静态法向探针，Willett 是另接断桥开关的简化对照。 |
| 59.93–64.77 | 固定液量展示 60 ms 的三组涂层和黏度结果。高黏度组只说明此时两球仍接近。 |

影片为 1,920 × 1,080、30 fps、1,943 帧，无声，含英文说明。球使用全部 301 个外步姿态，在 18 ms 两机位同时切换。片使用 51 个外步姿态。停留组每隔 0.4 ms 取一帧。关键时刻定格，屏幕标注物理时间。Mitsuba CPU 提供 P1 面和重建液面的可见性、深度与法线，橙色为软体，透明蓝色便于同时观察液体与软体。力、间隙和连通性直接来自求解记录。视频按本仓约定只在本机留存。

## 2026-12-12 同网格标定与后续运动

**把分离速度与球心距都调到相差 1% 以内后，法向黏附和稀液膜仍给出不同的后续运动。** 比较对象是 IPC Toolkit 的 Sticky IPC 法向势加本仓 P1 积分器。30° 稀膜是动画目标，未用作实验真值。两者液体质量不同。此处考察所测干黏附能否复现湿球的运动和液体形态，无法据此排出物理精度名次。

![同网格软球在 18 ms 的标定和后续分离](baseline_sticky_ipc/calibrated/curves.png)

| 模型 | 18 ms 速度 / (m/s) | 18 ms 球心距 / mm | 60 ms 速度 / (m/s) | 60 ms 球心距 / mm |
|---|---:|---:|---:|---:|
| 原生干球 | 1.0480 | 15.456 | 1.0480 | 59.473 |
| 外部零黏附 | 1.0383 | 15.357 | 1.0383 | 58.967 |
| Sticky 0.129 mm，ε_c = 0.665 | 0.4196 | 9.729 | 0.4196 | 27.353 |
| Sticky 0.258 mm，ε_c = 0.097 | 0.4108 | 9.689 | 0.4108 | 26.944 |
| **Sticky 0.516 mm，ε_c = 0.064** | **0.4283** | **9.621** | **0.4283** | **27.611** |
| Sticky 0.516 mm，ε_c = 0.0641 | 0.4403 | 9.681 | 0.4403 | 28.172 |
| Sticky 2.580 mm，ε_c = 0.002 | 0.4447 | 10.086 | 0.4447 | 28.763 |
| **稀膜 30°** | **0.4252** | **9.713** | **0.2395** | **23.225** |

![对齐后的法向黏附、两档接触角与高黏度液膜，共用相机与时钟](baseline_sticky_ipc/calibrated/oblique.png)

[带比例尺的正投影](baseline_sticky_ipc/calibrated/keyframes.png) · [逐臂指标](baseline_sticky_ipc/calibrated/summary.csv) · [公共外步](baseline_sticky_ipc/calibrated/validation.csv) · [来源与审计](baseline_sticky_ipc/calibrated/validation.json)

**标定办法。** 共用 1,458 个节点、6,144 个 P1 四面体、0.2 ms 外步和相同干球初态。锁定屏障距离 0.0645 mm、材料与初速度。法向吸引只跨体，保留全网格的屏障和 CCD。令 `d_p = d_a / 2`，分别考察 0.129、0.1935、0.258、0.516、1.032、2.580 mm，按距离分别细化强度。最大 ε_c 为 0.9。面积加权下同时试验 `IMPROVED_MAX_APPROX` 和 `IPC` 候选项组装。长距离下前者在某些静态姿势的合力甚至反号，参见[静态压力探针](baseline_bridge_reference/cycle_sticky.csv)。表内 0.129 mm 用前者，另两档用后者。不同组装下的 ε_c 不宜直接比较。

[初筛 52 次](baseline_sticky_ipc/calibrated/pilot.csv)中 47 次通过，2 次求解不完整，3 次未通过独立几何审计。修复后用[同版本复核组](baseline_sticky_ipc/calibrated/grid.csv)选参数。只看 18 ms 及以前的外步，要求正强度、通过审计、正在分开、球心距偏差不超过 5%，按 18 ms 速度相对误差绝对值最小选取。是否仍在作用范围内不作筛选。长窗另起运行，逐帧核对前 18 ms。18 ms 是回弹后的对齐时刻。后续区间已在旧实验中看过，属于同算例的条件对照。

**能匹配到什么程度。** 所选参数的速度和球心距偏差分别为 +0.74% 和 −0.94%。沿用旧报告的 6–12 ms 速度均方根误差，初筛主容差下也选出这一档，仍有 0.1365 m/s 残差。0–18 ms 内峰值为 0.827 和 0.714 m/s。18–60 ms 里，所选干黏附的最小轴向间隙为 3.491 mm，已经超出其力程。湿球速度下降 43.7%，每颗球收到 10.305 µN·s 的向内壁面冲量。60 ms 两者球心距相差 4.386 mm。若从湿球自己的 18 ms 位姿和速度匀速外推，差值仍为 4.344 mm。未排除更长程的力或带状态的黏附模型。

**换一种选法。** 在 12 次同版本复核中，若按 6–12 ms 整段速度误差最小选，细扫新增的 0.0641 会胜出，误差为 0.1331 m/s。它在 18 ms 的速度偏差为 +3.55%，60 ms 球心距比湿球大 4.947 mm。最长的 2.580 mm 作用距离约为半径的 86%，其 18–60 ms 轴向间隙下界为 4.029 mm。各档分离后的减速差异方向一致。

四条原生轨迹和六条外部轨迹的共同窗口共 3,055 个接受段，独立回放固固命中和翻转均为零，湿态另通过流固与质量审计。表中速度指两球质量加权质心的轴向相对速度，正号为分开。间隙下界使用固体沿碰撞轴投影的两侧极值，负值只说明投影重叠。湿球的液桥仍在承力，不能把该速度当成自由恢复系数。

### 强黏附为何跑不完

- 原 ε_c = 0.30 运行在 5.625 ms 后停滞。对最后接受态重放一次牛顿搜索，方向导数约 −5.29×10⁻¹³ J，步长缩到 10⁻⁸ 仍多出约 4.06×10⁻¹² J，黏附项数从 1,844 变成 1,842。局部候选集变化使该搜索无法满足 Armijo。旧 ε_c = 0.45 只确定为超时。初筛改用 [Fang 等 §5.6.2](https://xuan-li.github.io/pdf/publications/fang2023adhesion.pdf) 多数算例的 0.01 m/s 牛顿修正阈值并加速线性求解。0.129 mm 的 0.30 和 0.45 均完成 18 ms。完整保留失败记录。
- 独立回放发现 0.516 mm 的 0.060 和 1.032 mm 的 0.020、0.025 各有 1、3、2 个固固命中。逐次牛顿搜索即便都安全，两接受态间的直线段仍可穿过。现对写出前的整条线段再做 CCD 和正行列式检查，拒绝后按原规则二分。这三档复跑全部通过。1.032 mm 的 0.025 在 18 ms 已经回拉，速度 −0.427 m/s，说明吸引足够强时也能复现回拉。
- 阈值和离散会影响定量结果。0.516 mm 的 0.064 将修正阈值减半后，18 ms 速度从 0.4283 变为 0.4534 m/s。微调至 0.0641、0.0642 也未单调改善。主表比较调参后的表现，不主张参数收敛或迁移性。

### 同一尖端间隙，软片怎样合拢

![双软片在 8、16 ms 的形状以及同一时钟上的尖端间隙](baseline_sticky_ipc/strips.png)

[双片来源、审计与各档误差](baseline_sticky_ipc/strips.json) · [逐外步间隙](baseline_sticky_ipc/strips.csv) · [CPS 固定方程与步长控制](baseline_cps_xie23.md)

沿用 `g3_elastocapillary_clumping/base` 的 3,840 个四面体、夹持、重力和 0.4 ms 外步。CPS、原生零张力和 30° 亲水组共用初始液体。把球的两档参数直接移到干片，初始间隙 2.4 mm 超出力程。进一步将力程扩至 2.58 mm，在干片上重新调强度。所有干片统一用 0.0001 m/s 修正阈值，低于单步重力增速。按 16 ms 尖端间隙最接近选 ε_c = 0.000020。灰线展示其余完成档位，部分只跑到 16 ms。这里的选点与观察均属探索性对照。

| 观测 | CPS 零张力 | 原生零张力 | 干黏附重调 | 原生 30° |
|---|---:|---:|---:|---:|
| 8 ms 尖端间隙 / mm | 2.354 | 2.392 | 2.190 | 2.920 |
| 16 ms 尖端间隙 / mm | 2.462 | 2.392 | 0.1064 | 0.1072 |
| 16 ms 中段内移 / mm | −0.021 | −0.014 | 0.588 | 1.007 |
| 20 ms 尖端间隙 / mm | 2.523 | 2.420 | 0.114 | 0.270 |

共九档干片通过审计。将 2.58 mm 球臂的强度 0.0012、0.002 原样移到软片，两次均达到 1,200 s 预算，分别只到 1.6、1.0 ms，留在运行索引，未参与选点。最早三个迁移试验使用初筛版，重调档和 0.516 mm 迁移使用带整段检查的版本。

中段内移取参考长度中点截面所有节点的横向位移，按左右各自朝内为正，再取两片平均。湿片先从中部内弯，尖端间隙扩大到 2.969 mm 后合拢。调好的干黏附几乎复现了 16 ms 的尖端间隙，中部形状和靠近路径仍有明显区别。若改按 0–16 ms 全程间隙均方根误差选择，已测最小值为 0.571 mm，来自 ε_c = 0.000018。CPS 与原生零张力用于辨认液体与接触求解本身能带来多少变化，当前亲水臂另含表面能与润湿，不能将差异全归给耦合算法。

### 同一姿态能否记住断桥

[球间液桥往返](baseline_bridge_reference.md)固定末态几何，直接标定初始拉力，另与带断桥判据的简化液桥对照。该试验能排除自由碰撞后球心和速度没有完全对齐的影响。

## 早期同网格试验，仅作固定短程与严格容差的记录

旧组只有 0.129 mm 一档力程，严格容差下强黏附未跑完。这里保留[旧图](baseline_sticky_ipc/standard/oblique.png)与失败记录追溯选点，论文主图使用上方的标定组。碰撞挤出的液片先向周围展开，再缩回球间。到 60 ms，90° 稀膜已从一侧脱开，30° 稀膜仍跨接两球，高黏度膜让分开的球再次靠拢。

[含原生干态的正投影与比例尺](baseline_sticky_ipc/standard/keyframes.png) · [逐臂数表](baseline_sticky_ipc/standard/comparison_table.csv) · [公共外步轨迹](baseline_sticky_ipc/standard/curves.csv) · [来源、指纹和审计](baseline_sticky_ipc/standard/runs.json)

`standard` 共用 1,458 个固体节点、6,144 个 P1 四面体，外步 0.2 ms。原生干态和两个低黏度臂来自 `runs/dec12/g3_wet_soft_balls_collision/20261212T022421Z_d52a4a05`，高黏度臂来自 `20261212T040109Z`。后者通过完整 150 ms 审计后取前 60 ms。三组湿态均为同一批 22,820 个液点，初始液体总质量 230.90 mg，每颗干球 111.03 mg。原生 90° 臂仅将接触角改到 90°，仍保留液气张力。黏度由 0.01 Pa·s 提到 1 Pa·s 时固定 30°。

`v` 是两球质量加权质心的轴向相对速度，正号表示分开。`D` 是轴向质心距。拟合列为相对 30° 稀膜的 6–12 ms 速度均方根差。只用这 31 个外步时刻从完整的非零黏附臂中选最小者，然后固定强度观察 18–60 ms。灰线保留其余完整强度，包括零黏附。该选法挑出的是已测档位中最接近者，残差仍很大。

| 算法与参数 | 拟合差 / (m/s) | v₁₈ / (m/s) | v₆₀ / (m/s) | D₆₀ / mm | 18–60 ms 最小轴向间隙 / mm |
|---|---:|---:|---:|---:|---:|
| 原生干态 | 0.3685 | 1.0480 | 1.0480 | 59.473 | 9.534 |
| Sticky IPC ε_c = 0 | 0.3804 | 1.0607 | 1.0607 | 60.135 | 9.675 |
| ε_c = 0.01 | 0.3914 | 1.0735 | 1.0735 | 60.802 | 9.814 |
| ε_c = 0.025 | 0.4051 | 1.0892 | 1.0892 | 61.620 | 9.984 |
| ε_c = 0.05 | 0.3955 | 1.0784 | 1.0784 | 61.049 | 9.863 |
| ε_c = 0.15 | 0.4046 | 1.0894 | 1.0894 | 61.595 | 9.980 |
| 稀膜 90° | 0.0204 | 0.5077 | 0.3829 | 28.560 | 4.025 |
| 稀膜 30° | 0 | 0.4252 | 0.2395 | 23.225 | 3.572 |
| 稠膜 30° | 0.2251 | −0.0812 | −0.0039 | 6.235 | 0.296 |

非零档选中 ε_c = 0.01。它在 6–12 ms 的误差仍高于零黏附，18–60 ms 误差为 0.7529 m/s。选择它不代表已匹配碰撞响应。标准网格下 ε_c = 0.30 在 5.625 ms 后线搜索失败，ε_c = 0.45 达到 1,800 s 预算，最后接受到 5.850 ms。两者均为 `partial`，在[未完成记录](baseline_sticky_ipc/extra_windows.json)中保留。无法由此判断两个强度的最终回弹。相同 ε_c 在基础和标准网格上也不等效，例如 0.15 对应的恢复系数分别为 0.6210 和 0.7262。两档的作用距离、网格和步长一起改变，不能用它们作单项收敛结论。

[旧图与同位置同速度的匀速外推](baseline_sticky_ipc/standard/curves.png)

- **排除初次回弹差异的影响。** 即使在 18 ms 精确匹配 30° 稀膜的球心距和速度，此后匀速分开，60 ms 时球心距也会达到 27.570 mm，比实跑多 4.344 mm。虚线是无外力的质心运动外推。实跑速度下降 43.7%。同液量的 90° 稀膜下降 24.6%，两者的初次回弹很接近，后半段才明显分开。
- **核实牵引。** 本扫描的法向黏附范围为 0.129 mm。每个接受端点上取右球最左节点与左球最右节点的轴向间隙。若两端都大于作用范围，则整条线性段上所有跨体点对也在范围外。30° 与 90° 稀膜在 (18,60] ms 的向内壁面冲量分别为 10.305 和 6.928 µN·s。稠膜在 10–18 ms 全段间隙至少 0.554 mm，速度由 +0.420 降到 −0.081 m/s，14.8–15.0 ms 反向，向内冲量 27.843 µN·s。逐段积分 `(F左,x − F右,x)/2`，三者与单球质量乘相对速度降幅的一半吻合到 0.001 µN·s。该量含全部壁面交换，液体惯性、黏性和界面能的贡献尚未拆开。
- **区分断开与自由分离。** [算例探针](../../src/sphbench/probes_group3.py)以 1.65 倍粒距连通液点，同一分量需在两侧分别达到距真实表面 1.25 倍粒距内。90° 稀膜最后连通与首次不连通夹在 58.6–58.8 ms，之后仅观察了 1.2 ms。不能由此判断颈缩断裂。30° 两臂到 60 ms 仍连通，不给恢复系数。隔离桥的实测拉开见[定量液桥](baseline_bridge_reference.md)。
- **可比范围。** 同一套固体网格、材料和入射速度下，原生干态与零黏附的末速相差 1.2%。九条完整轨迹的共同窗口共 2,897 个接受段。独立回放的固固命中和翻转均为零，三条湿态流固命中为零且质量审计通过。流固指标与液桥对纯固体记 N/A。源轨迹的最小行列式、拒步数与恢复系数按整条源记录保存。上述实测约束的是当前固定作用范围，在此范围之外调大强度仍不会产生跨体吸引。没有比较更长程的势，也没有以湿态轨迹为实验真值。

## 基础网格与强度扫描

**基础网格的低强度组在 60 ms 内都重新分开。** 零黏附基线的恢复系数和原生干态差 0.00128。低强度扫描有小幅非单调变化，二分次数也不同。仅凭这组数据无法将回弹的细小差异归因于黏附强度，更不能据此判断哪种方法更稳定。

共用 250 节点、768 个 P1 四面体、384 个表面三角形，屏障激活距离 0.12 mm。外层步长 0.25 ms，共 240 帧加初态。各臂首次自由分开均在 10.25 ms。恢复系数按项目探针定义，为进入持续自由分离时的轴向质心相对速度除以初始相对速度 1.5 m/s。峰值压缩按各自全部接受段统计。

| 方法 | 标定点吸引压力 (Pa) | 恢复系数 | 峰值轴向压缩 | 最小段 det F | 接受段 / 拒步 | 墙钟 (s) |
|---|---:|---:|---:|---:|---:|---:|
| 原生 CPU 干态 | 0 | 0.66432 | 32.45% | 0.68594 | 240 / 0 | 13.36 |
| Sticky IPC ε_c = 0 | 0 | 0.66560 | 32.51% | 0.69758 | 241 / 1 | 27.86 |
| ε_c = 0.01 | 32 | 0.67161 | 32.86% | 0.69673 | 244 / 4 | 45.55 |
| ε_c = 0.025 | 80 | 0.66148 | 32.50% | 0.69160 | 241 / 1 | 39.97 |
| ε_c = 0.05 | 160 | 0.66202 | 32.72% | 0.69903 | 243 / 3 | 39.05 |

五臂共 1,209 个接受段通过独立回放，固固 CCD 命中和四面体翻转均为零。干态的流固 CCD、液桥质量和残液归属均为 N/A。可复核[扫描原表](baseline_sticky_ipc/base/comparison_table.csv)、[公共时刻数据](baseline_sticky_ipc/base/curves.csv)和[运行指纹及几何审计](baseline_sticky_ipc/base/runs.json)。本机扫描目录为 `runs/sticky_contact/20261212T023459Z_de4af362`，原生干态为 `runs/sticky_native/single/g3_wet_soft_balls_collision/dry/sphipc_cpu/base/20261212T022649Z_9d5562bc`。

![同网格干态与法向黏附扫描的球心距离、相对速度和轴向压缩](baseline_sticky_ipc/base/curves.png)

### 加强黏附与跨分辨率检查

将同网格的 `ε_c` 扫描扩到 0.70，全程 60 ms。0.15、0.30、0.35、0.40 的恢复系数依次为 0.6210、0.4716、0.4164、0.3028。在 0.40 时，18 ms 和 60 ms 的分离速度均为 0.4542 m/s。0.45 和 0.70 到末帧仍未进入持续自由分离，球心距分别为 5.895 和 4.935 mm，恢复系数缺测。两条速度曲线均反复变号，故单独展示回拉也不足以区分两种机制。更有区分度的是回拉发生时的间隙和液桥状态。

六个新增运行共 1,543 个接受段，固固命中和翻转均为零。基础网格与上表湿球网格不同，只作干态强度检查。[强度曲线](baseline_sticky_ipc/base_strong/curves.png) · [轨迹](baseline_sticky_ipc/base_strong/curves.csv) · [审计](baseline_sticky_ipc/base_strong/runs.json)

以下为早期预算较短的独立尝试，保留用于追踪运行成本。

在额外 18 ms 窗口内，ε_c = 0.15（480 Pa）完成 76 段，发生 4 次二分，恢复系数 0.62102，首次自由分离为 10.75 ms，最小段 det F 0.67702，独立固固命中与翻转均为零。ε_c = 0.7（2240 Pa）达到 100 s 预算，最后接受时刻为 9 ms，状态为 `partial`。这两臂只作压力测试，未混入 60 ms 表格。命令为 `python scripts/sticky_ipc/sweep.py --window-s .018 --eps .15 .7 --no-compare --runs-root runs/sticky_contact_stress --timeout-s 100`，本机批次为 `20261212T023547Z_275ad166`。

在 standard 网格（1,458 个节点、6,144 个四面体、外步 0.2 ms）上复跑 18 ms，零黏附与 ε_c = 0.05 分别在 270 s 和 290 s 预算内到达 5.6 ms、4.0 ms，工况均为 `partial`。牛顿迭代超限和线搜索拒步增加了二分次数。计时预算不同，不能用停止时刻排序。复现时分别加 `--resolution standard --window-s .018 --eps 0 --timeout-s 270` 与 `--resolution standard --window-s .018 --eps .05 --timeout-s 290`。

原生 CPU 的 `thin_liquid/base` 试跑在 300 s 预算内仅完成 1 ms，未进入定量比较。见[补充窗口与中止记录](baseline_sticky_ipc/extra_windows.json)。湿球配对统一使用上面的 standard 网格。

## 实现边界

- `sticky_ipc` 通过独立 Python 进程运行 [IPC Toolkit 1.6.1](https://pypi.org/project/ipctk/1.6.1/) 的 [NormalAdhesionPotential](https://github.com/ipc-sim/ipc-toolkit/blob/v1.6.1/src/ipc/potentials/normal_adhesion_potential.cpp)、物理屏障和 Tight Inclusion CCD。P1 有限元和隐式积分由本仓[参考实现](../../plugins/sticky_ipc/sphbench_sticky/worker.py)提供。PolyFEM Windows 构建 `14670514676` 只有 [GUI 入口](https://github.com/polyfem/polyfem/blob/76205bfd1247570abbb9e552347b8b44cc62b0b2/app/app.cpp#L141)，所测 conda-forge `polyfempy 0.5.2` 也缺少所需黏附接口。本文档的数值仅代表上述组合，不能归作 PolyFEM 或作者原程序的结果。
- 三维可压缩 log-J Neo-Hookean P1、集中质量、后向欧拉。大系统先尝试对角预条件 CG，复核相对残差 ≤ 10⁻⁸ 和下降方向，失败则退回稀疏 LU。接触项面积加权、局部 Hessian 负特征值截断，屏障和默认黏附采用 `IMPROVED_MAX_APPROX`，弹性项采用解析切线。牛顿修正无穷范数除以步长与指定阈值比较，旧组为 `1e-5 m/s`，新组见上文。每次搜索检查下降方向、CCD、四面体行列式的 Bernstein 系数和 Armijo 条件。整段复核失败也触发二分，保留原有 80 轮牛顿和最多 8 次二分限制。
- 只接受一段无摩擦的干态 P1 输入，可含静止固定节点。湿算例须选择同网格 `dry` 臂，避免隐式删除液体后改变探针语义。无切向黏附、RCC 历史、运动夹具、外载、涂层及流体。对外部轨迹，液桥质量和流固 CCD 都标 N/A。
- [适配器](../../plugins/sticky_ipc/sphbench_sticky/adapter.py)保持 IR 节点、面、四面体顺序和 SI 单位。两球材料 `E = 3200 Pa`、`ν = 0.38`、`ρ = 1050 kg/m³`，半径 3 mm，左右初速各 0.75 m/s，重力为零。取 `d_p = h`、`d_a = 2h`，其中 `h` 为屏障激活距离。按论文式 (11) 在 `d_p` 处将单位权重法向吸引标定为 `Y ε_c`，`Y` 为最小杨氏模量。Toolkit 用距离平方计算势，`d_p` 处的值是标定点，不将它当成对连续距离求极值后的峰值。
- 屏障取 `h = min(dhat, 最小参考三角形高 / 2)`。原生 `material` 模式在 `h/2` 处取剪切模量 `G = E/[2(1+ν)]` 为单位权重压力。Toolkit 物理屏障对应的无量纲导数绝对值为 `9/4 + 3 ln(4)/2`，故输入刚度 `267.79904 Pa`。通过原生 `--contact-health` 与 Toolkit 单对梯度双重检查，半间隙压力为 `1159.42029 Pa`。原生旧模型的 `kappa` 单位为 J/m⁴，不能直接作 Pa 使用。早期未校准的尝试已排除，`match.py` 会拒绝缺少压力标定的轨迹。
- 本机独立审计使用 `sphipc_benchmark_cpu --audit-material-geometry` 逐段重放初态和全部接受端点，包含发生二分的中间状态。无该可执行文件时退回端点 `det F`，缺失的连续指标填 N/A，跨方法汇总拒绝此类输入。两者的固固接触离散、候选集和迭代路径仍可不同，零黏附臂用于量化该差异。

## 复现命令

在基准仓根目录使用已装好基准依赖的 Python，另建独立 worker 环境。Windows PowerShell 示例使用 Python 3.12，已配置 `sticky_python` 的机器可复用该路径。

```powershell
python -m venv ../baselines/sticky-env
../baselines/sticky-env/Scripts/python.exe -m pip install ipctk==1.6.1 numpy==2.5.5 scipy==1.18.1
$env:SPHBENCH_STICKY_PYTHON = (Resolve-Path ../baselines/sticky-env/Scripts/python.exe).Path
python -m pip install --no-deps -e plugins/sticky_ipc
python -m sphbench solvers check sticky_ipc
python -m pytest -q tests/test_sticky_ipc.py
python scripts/sticky_ipc/sweep.py --verify-only
python scripts/sticky_ipc/sweep.py --runs-root runs/sticky_contact --timeout-s 180
python -m sphbench run g3_wet_soft_balls_collision --arm dry --resolution base --solver sphipc_cpu --no-preview --runs-root runs/sticky_native --timeout-s 180
```

[扫描脚本](../../scripts/sticky_ipc/sweep.py)复用已登记的 `g3_wet_soft_balls_collision/dry`，在独立 IR 中显式记录 `external_baselines.ipctk.sticky_ipc`。`verify_controls` 只允许 `eps_c` 变化并锁定 `solids_sha256`。成功后自动生成同机位视频、关键帧和扫描表。`--window-s` 可缩短观察窗，`--eps` 可指定其他强度，`--half-dt` 对每臂的外层步长一起减半。`--no-compare` 仅省略汇总和渲染。各臂的 `native_raw` 保留输入、参数映射、命令、逐段 NPZ 和失败日志。

[跨方法汇总](../../scripts/sticky_ipc/match.py)接收独立运行目录，逐个重建当前算例的对应物理窗口，检查动态输入、初态、固体指纹、完整时钟与独立审计，只在公共外层时钟上重算质量加权质心距离、相对轴向速度和轴向压缩。首次运行后可直接使用以下命令，若已有多次结果则将通配符限制到对应批次。

```powershell
$dry = (Get-ChildItem runs/sticky_native/single/g3_wet_soft_balls_collision/dry/sphipc_cpu/base/* -Directory).FullName
$sticky = (Get-ChildItem runs/sticky_contact/*/g3_wet_soft_balls_collision/*/sticky_ipc/base/* -Directory).FullName
python scripts/sticky_ipc/match.py $dry @sticky --out runs/sticky_match --video
```

### 标定和复核

用下面早期试验命令中的 `$native` 四个湿球算例目录，按[复核网格](baseline_sticky_ipc/calibrated/grid.csv)逐点执行。初筛的候选参数也可从 `pilot.csv` 读取，在另一个目录复跑。旧版没有最后的整段检查，不能将旧版失败状态当成新版输出。`--between-bodies` 只作用于吸引。去掉该选项且保留原始 0.129 mm 作用距离，0.30 和 0.45 也完成了 18 ms，末速分别为 0.94194、0.83485 m/s。两者单独存于 `runs/sticky_recovery`。

```powershell
$grid = Import-Csv docs/reports/baseline_sticky_ipc/calibrated/grid.csv
foreach ($point in $grid) {
    $factor = [double]$point.dhat_a_m / .000129
    python scripts/sticky_ipc/sweep.py --resolution standard --window-s .018 --eps $point.eps_c --range-factor $factor --between-bodies --adhesion-set $point.adhesion_set --newton-tol $point.newton_tol --timeout-s 1800 --no-compare --runs-root runs/sticky_fit
}
python scripts/sticky_ipc/calibrate.py @native --grid runs/sticky_fit --out runs/sticky_fit/results
$controls = Import-Csv docs/reports/baseline_sticky_ipc/calibrated/summary.csv | Where-Object { $_.eps_c -ne '' }
foreach ($point in $controls) {
    $factor = [double]$point.dhat_a_m / .000129
    python scripts/sticky_ipc/sweep.py --resolution standard --window-s .06 --eps $point.eps_c --range-factor $factor --between-bodies --adhesion-set $point.adhesion_set --newton-tol .01 --timeout-s 1800 --no-compare --runs-root runs/sticky_long
}
$dest = 'runs/sticky_fit/results'
python scripts/sticky_ipc/calibrate.py @native --grid runs/sticky_fit --validate runs/sticky_long --out $dest --video
$selected = (Get-Content "$dest/validation.json" -Raw | ConvertFrom-Json).selected_run_id
$chosen = (Get-ChildItem "runs/sticky_long/*/*/*/sticky_ipc/standard/$selected" -Directory).FullName
```

[标定脚本](../../scripts/sticky_ipc/calibrate.py)按求解器和 worker 指纹分组，核对 18 ms 与 60 ms 的公共前缀。若新平台选出另一档，补跑对应的长窗。渲染使用下文相同的可选依赖，执行 `python -m scripts.sticky_ipc.gallery @native $chosen --validation "$dest/validation.json" --out $dest --samples 96 --oidn ../tools/oidn-2.5.1/bin/oidnDenoise.exe`。本机初筛根目录为 `runs/fit` 和 `runs/ftol`，复核为 `runs/fixed` 与 `runs/fixedval`。

[双片脚本](../../scripts/sticky_ipc/strips.py)接收标准网格球的单臂运行目录。`python scripts/sticky_ipc/strips.py --source $chosen --out runs/sticky_strips` 原样传递强度和作用距离。将 `$chosen` 换成 2.58 mm 球臂并追加 `--eps .00002` 即可单独重调。`--window-s` 默认 0.020。用三个[既有液体对照](baseline_cps_xie23/index.json)中 `comparisons.wet_bridge_base.ids` 对应目录与各干片目录作为 `--report` 参数，另给 `--out` 即可汇总。本机干片位于 `runs/fstrip`。

重调的 0.000002、0.000011、0.000020 用 20 ms，0.000018、0.0000182、0.00001855、0.0000186 用 16 ms。`--report` 配合 `--video` 调用仓内同钟渲染，输出 CPS、选定的干黏附与 30° 湿片三条轨迹。

### 从本机归档重建论文图与影片

在基准仓根目录运行。以下命令用[剪辑索引](baseline_sticky_ipc/demo/edit.json)定位已审计的单臂目录。新批次需先用上文和[停留实验](baseline_bridge_reference.md)的汇总脚本生成对应报告，再向渲染器提供新运行目录。`--reports` 可改用另一份报告树。影片中展示的标定条件、最大间隙及时间窗口与此组数据绑定，变更实验后需一起复核字幕。

```powershell
$index = Get-Content docs/reports/baseline_sticky_ipc/demo/edit.json -Raw | ConvertFrom-Json
$ids = $index.sources
$balls = "runs/dec12/g3_wet_soft_balls_collision/*/single/*/*/sphipc_cuda/standard"
$wet = (Get-Item "$balls/$($ids.thin_liquid)").FullName
$dry = (Get-Item "runs/fixedval/*/*/*/*/sticky_ipc/standard/$($ids.sticky)").FullName
$controls = foreach ($a in $ids.no_wetting,$ids.thick_liquid) { (Get-Item "$balls/$a").FullName }
$film = (Get-Item "runs/dec12/g3_elastocapillary_clumping/*/single/*/*/sphipc_cuda/base/$($ids.film)").FullName
$sheet = (Get-Item "runs/fstrip/*/*/sticky_ipc/base/$($ids.sheet)").FullName
$bridges = foreach ($a in $ids.brief,$ids.held) { (Get-Item "runs/bridge_dwell/1700/*/*/*/sphipc_cpu/standard/$a").FullName }
$cache = 'runs/sticky_demo/frames'
$env:PYTHONPATH = (Resolve-Path ../tools/mitsuba_render_lib).Path
python -m scripts.sticky_ipc.demo_render $wet $dry --views impact coast --out $cache
python -m scripts.sticky_ipc.demo_render $sheet $film --views strip --out $cache
python -m scripts.sticky_ipc.demo_render @bridges --views bridge --out $cache
python -m scripts.sticky_ipc.demo_render @controls --views coast --frames 90 150 300 --out $cache
python -m scripts.sticky_ipc.demo --cache $cache --bridges @bridges --out runs/sticky_demo/export
```

[渲染器](../../scripts/sticky_ipc/demo_render.py)以运行 ID、机位、外步序号和渲染代码指纹缓存图像，`--workers` 默认 2。[合成脚本](../../scripts/sticky_ipc/demo.py)只读缓存、报告和两条停留轨迹。重剪时只需运行最后一条命令。英文标注和视频停帧设置在同一脚本，正文图的标签与曲线在 PDF 中保留矢量。

### 早期湿球与加强扫描

下例按本机归档组织。重跑任选新的根目录。强度各自独立执行，给未完成记录单独留档。新原生轨迹也可由 `sphbench run` 生成，选同一求解器的四臂，物理时长至少覆盖 60 ms。[湿球汇总](../../scripts/sticky_ipc/rebound.py)会拒收未完成、网格不一致、混合版本或外层时刻不匹配的输入。初始液体指纹仅在湿态之间校验。

```powershell
$case = 'g3_wet_soft_balls_collision'
foreach ($e in 0,.01,.025,.05,.15,.3,.45) {
    $budget = if ($e -in .01,.025) { 1440 } else { 1800 }
    python scripts/sticky_ipc/sweep.py --resolution standard --window-s .06 --eps $e --runs-root runs/sball --timeout-s $budget --no-compare
}
python scripts/sticky_ipc/sweep.py --resolution base --window-s .06 --eps .15 .30 .35 .40 .45 .70 --runs-root runs/sbase --timeout-s 600 --no-compare
$strong = (Get-ChildItem "runs/sbase/*/$case/*/sticky_ipc/base/*" -Directory).FullName
$control = (Get-ChildItem "runs/sticky_contact/*/$case/eps_0p0/sticky_ipc/base/*" -Directory).FullName
python scripts/sticky_ipc/match.py $control @strong --out runs/sball/base_strong

$native = foreach ($a in 'dry','no_wetting','thin_liquid','thick_liquid') {
    $batch = if ($a -eq 'thick_liquid') { '20261212T040109Z' } else { '20261212T022421Z_d52a4a05' }
    (Get-ChildItem "runs/dec12/$case/$batch/single/$case/$a/sphipc_cuda/standard/*" -Directory).FullName
}
$completed = Get-ChildItem "runs/sball/*/$case/*/sticky_ipc/standard/*/summary.json" | Where-Object {
    (Get-Content $_.FullName -Raw | ConvertFrom-Json).status -eq 'completed'
} | Select-Object -ExpandProperty DirectoryName
python scripts/sticky_ipc/rebound.py @native @completed --out runs/sball/report --video
```

`rebound.mp4` 为固定正投影、30 fps、301 帧，蓝色为粒子投影，金色为实际 P1 表面。可选的[斜视渲染](../../scripts/sticky_ipc/gallery.py)复用 Group 4 的液面重建，仅用于展示。液面和降噪像素均不参与连通判定。已安装可选依赖时，从仓根运行以下命令。

```powershell
$env:PYTHONPATH = (Resolve-Path ../tools/mitsuba_render_lib).Path
python -m scripts.sticky_ipc.gallery @native @completed --samples 96 --oidn ../tools/oidn-2.5.1/bin/oidnDenoise.exe --out runs/sball/report
```

环境为 Windows 11、Xeon Platinum 8462Y+、Python 3.12.10，IPC Toolkit 与 BLAS 各设 1 线程。基准仓基于 `d731fc2019c1bd79a964a6c33d70d149908bbc73` 的开发工作区，CPU 审计器为 `a2290ee9b5896357a0bcf65e3392b7170ec52642`。`run_meta.json` 与运行索引记录原生模块和 worker SHA-256。多任务共享机器，成本记录仅用于复核。
