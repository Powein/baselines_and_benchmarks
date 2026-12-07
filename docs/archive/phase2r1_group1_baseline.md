# Phase 2R-1 · Group 1 早期 CUDA 基线（已归档）

> **归档说明**：本报告记录早期 Phase 2R-1 的 18 臂基线数据，现已被带符号 Newton 复测并提速 6.05× 的 [Group 1 现行正式报告](../reports/group1_adhesion_cohesion.md) 替代，保留于此供历史对照与可追溯查证。

五个算例的 18 个正式 base 对照臂全部跑满 36–130 ms。独立几何审计全部通过，标准轨迹的活跃液体质量漂移为零。

本批使用 RTX 4090、FP64 与 Phase 0 Release 可执行文件 `sphipc_next.exe`。求解器提交为 `3d4167eb232055d81cda7ce15d2b2f0c2a48b4a8`，二进制 SHA-256 为 `ca2011886c44ad106879e15cf5ae4816c83fc85692bdf640ef0cf4d5a387aa4a`。本机正式轨迹位于 `runs/phase2r1/`。`runs/phase2r1_verify/` 保存五个 Group 1 base 对照的输入包，以及表中三档输入的体检清单与哈希。每个影片目录都有指向实际运行的 `comparison_manifest.json`。MP4 按项目约定保存在本地，图板、曲线、表格和原生诊断记录可随仓库版本化。

## 本地回放

各臂使用相同的坐标范围和物理时钟。视频包含逐帧模拟时刻、活跃粒子数与即时指标，图板列出含首末态在内的六个时刻。五段并排影片及五段基线多视角影片均已解码核验，每段 120 帧、24 fps、5 秒。所有播放时刻均对应真实外层端点。[回放时钟与影片校验值](phase2r1_results/playback_checks.csv)

| 算例 | 并排影片 | 基线多视角 | 六时刻图板 | 指标曲线 | 定量表 | 原生诊断 |
| --- | --- | --- | --- | --- | --- | --- |
| 静滴 | [MP4](phase2r1_results/g1_sessile_drop/comparison_side_by_side.mp4) | [MP4](phase2r1_results/g1_sessile_drop/baseline/preview.mp4) | [PNG](phase2r1_results/g1_sessile_drop/comparison_keyframes.png) | [PNG](phase2r1_results/g1_sessile_drop/comparison_curves.png) | [表格](phase2r1_results/g1_sessile_drop/comparison_table.md) · [CSV](phase2r1_results/g1_sessile_drop/comparison_table.csv) | [逐阶段 CSV](phase2r1_results/g1_sessile_drop/native_diagnostics.csv) |
| 毛细管 | [MP4](phase2r1_results/g1_capillary_tube/comparison_side_by_side.mp4) | [MP4](phase2r1_results/g1_capillary_tube/baseline/preview.mp4) | [PNG](phase2r1_results/g1_capillary_tube/comparison_keyframes.png) | [PNG](phase2r1_results/g1_capillary_tube/comparison_curves.png) | [表格](phase2r1_results/g1_capillary_tube/comparison_table.md) · [CSV](phase2r1_results/g1_capillary_tube/comparison_table.csv) | [逐阶段 CSV](phase2r1_results/g1_capillary_tube/native_diagnostics.csv) |
| 方块变球 | [MP4](phase2r1_results/g1_cube_to_sphere/comparison_side_by_side.mp4) | [MP4](phase2r1_results/g1_cube_to_sphere/baseline/preview.mp4) | [PNG](phase2r1_results/g1_cube_to_sphere/comparison_keyframes.png) | [PNG](phase2r1_results/g1_cube_to_sphere/comparison_curves.png) | [表格](phase2r1_results/g1_cube_to_sphere/comparison_table.md) · [CSV](phase2r1_results/g1_cube_to_sphere/comparison_table.csv) | [逐阶段 CSV](phase2r1_results/g1_cube_to_sphere/native_diagnostics.csv) |
| 双滴合并 | [MP4](phase2r1_results/g1_droplet_coalescence/comparison_side_by_side.mp4) | [MP4](phase2r1_results/g1_droplet_coalescence/baseline/preview.mp4) | [PNG](phase2r1_results/g1_droplet_coalescence/comparison_keyframes.png) | [PNG](phase2r1_results/g1_droplet_coalescence/comparison_curves.png) | [表格](phase2r1_results/g1_droplet_coalescence/comparison_table.md) · [CSV](phase2r1_results/g1_droplet_coalescence/comparison_table.csv) | [逐阶段 CSV](phase2r1_results/g1_droplet_coalescence/native_diagnostics.csv) |
| 涂层互换 | [MP4](phase2r1_results/g1_coating_swap/comparison_side_by_side.mp4) | [MP4](phase2r1_results/g1_coating_swap/baseline/preview.mp4) | [PNG](phase2r1_results/g1_coating_swap/comparison_keyframes.png) | [PNG](phase2r1_results/g1_coating_swap/comparison_curves.png) | [表格](phase2r1_results/g1_coating_swap/comparison_table.md) · [CSV](phase2r1_results/g1_coating_swap/comparison_table.csv) | [逐阶段 CSV](phase2r1_results/g1_coating_swap/native_diagnostics.csv) |

## 输入与分辨率

| 算例 | base / standard / fine 粒距（mm） | 基线三档液体粒子数 | 完整时长 | 基线设置 |
| --- | --- | --- | ---: | --- |
| 静滴 | 0.25 / 0.16 / 0.10 | 1,088 / 3,960 / 16,776 | 40 ms | 2 mm 半球，γ = 0.072 N/m。零张力臂沿用 60° 的所有其他输入。 |
| 毛细管 | 0.43 / 0.30 / 0.215 | 7,052 / 21,316 / 60,982 | 60 ms | 圆杯半径 5.8 mm，液深 6.5 mm，中管直径为 10.23 个 base 粒距。 |
| 方块变球 | 0.40 / 0.25 / 0.16 | 1,000 / 4,096 / 15,625 | 36 ms | 边长 4 mm，无重力。等体积球的 Laplace 压差为 58.0 Pa。 |
| 双滴合并 | 0.28 / 0.175 / 0.112 | 1,502 / 6,368 / 24,320 | 40 ms | 两个半径 1.6 mm 的球，速度 ±0.08 m/s，名义表面间隙 0.504 mm。 |
| 涂层互换 | 0.3571 / 0.2381 / 0.1786 | 734 / 2,433 / 5,832 | 130 ms | 初始板距 5 mm，25 ms 压下 1 mm，70 ms 拉开 7 mm，35 ms 保持。 |

standard、fine 的外层步长依次取 base 的 1/2、1/4，物理终点相同。三个分辨率共 72 组 Group 1 输入通过逐臂受控变量校验和原生初态体检。四个 Group 2 套件采用新的壁面或喷口后，其三档共 51 组输入也通过了同样检查。表内共 123 行。每行记录净空、静息力、粒子数、材料单元数及对照指纹。[逐臂体检表](phase2r1_results/verification.csv)

## 测量口径

- **静滴**按实际液量求解轴对称 Bashforth–Adams 方程。以顶点曲率半径为射击参数，积分至指定 Young 角，使旋转体体积与初始质量除以密度一致。用同一几何估计量 `2 atan2(高度, 足印半径)` 比较理论与轨迹，另记粒子中心最低高度除以粒距。无张力时理论参考为空。[方程与坐标约定](https://pmc.ncbi.nlm.nih.gov/articles/PMC9960144/) · [数值实现](../../src/sphbench/drop_physics.py)
- **毛细管**的内半径为 1.6、2.2、2.8 mm，导出的管内面 512 片使用指定涂层，管外与端面 640 片及杯壁 144 片均为中性。中管 30° / 140° 按 Δh = 2γ cos θ/(ρgr) 算得的 Jurin 高差为 +5.62 / −4.97 mm，两臂都采用 1,000 kg/m³ 和 0.070 N/m。浸深为 5.4 mm。按中管与外池的自由截面积分摊体积，准静态亲水工况预期外池下降约 0.87 mm。有限外池也会移动，图表记录管内减外池的液位以及近壁减中心的高度。各高度取每个横向格柱的最高液面样本后再求中位数。管内另记入口以上的液体质量，质量增量除以 ρ₀πr² 给出等效进液柱高，可与内外液位差分别查阅。[Jurin 的毛细管实验](https://doi.org/10.1098/rstl.1717.0026)
- **方块**的中心球半径为等体积球半径的 0.5 倍。各粒子对按键段落在中心球内的长度占比贡献维里应力，机械压差为压缩、表面、互斥三项之和，外部气压为零。密度比使用半径大于等于 0.8 倍等体积球半径的外壳与中心球的算术平均。初态的自由流体核密度可按位置重建，视频将没有原生密度的初帧绘为灰色。基线末帧的三项结果已与原仓测量脚本独立对读，最大绝对差低于 3 × 10⁻¹³ Pa。[探针](../../src/sphbench/probes_group1.py)
- **双滴**的 base 最近粒心初距为 0.904 mm，大于 0.84 mm 的表面核支撑。1.65 倍粒距内的中心组成连通分量。单个连通液体的液颈由初始交会平面 x = 0 附近的薄层体积估算等效截面半径。完全合并后，此列仍记录同一平面截面，不等半径臂的质心会随时间平移。若混合体已碎裂，保留混合液体的中截面等效半径，液颈列记为缺测。
- **涂层互换**沿用 40° / 115° 两种涂层、0.045 N/m 张力及 0.04 Pa·s 动力黏度。初始母线为端部半径 1.65 mm、中央 1.35 mm 的抛物线，base 有 14 个纵向粒子层。两软板臂仅互换表面材料编号。互斥归属使用真实变形三角面与 0.95 倍粒距判定接触，整连通分量继承接触标记。断桥窗记录最后一次持续分离前的两个真实接受端点，独占上下板的质量分别计算。液颈半径由两板之间最窄内部横截面估算，将桥连液体按约一个粒距的厚度分层，舍去贴板两层，用粒子体积除以层厚换算圆截面半径。`first_two_sided_separation_s` 单独记录分离后两面各自还带液体的首帧。

## 完整窗观测

### 静滴

五档涂层的末态表观角随 Young 角单调增加。90° 臂的表观角为 80.90°，重力修正参考为 83.51°，最低粒子中心距板 0.354 个粒距。140° 臂最后 5 ms 从 118.93° 回弹到 130.92°，仍有明显运动。下表的误差为实测值减去重力修正参考。

| Young 角或对照 | BA 表观角 | 40 ms 表观角 | 误差 | 高度（mm / 粒距） | 足印半径（mm） | y_min / Δx | 末 5 ms 角度范围 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 30° | 27.05° | 15.00° | -12.05° | 0.530 / 2.12 | 4.030 | 0.219 | 15.00°–15.32° |
| 60° | 55.60° | 47.68° | -7.92° | 1.220 / 4.88 | 2.761 | 0.230 | 47.49°–47.68° |
| 90° | 83.51° | 80.90° | -2.61° | 1.787 / 7.15 | 2.096 | 0.354 | 79.26°–80.90° |
| 120° | 109.89° | 111.15° | 1.26° | 2.300 / 9.20 | 1.576 | 0.385 | 111.15°–113.02° |
| 140° | 125.93° | 130.92° | 4.99° | 2.638 / 10.55 | 1.205 | 0.520 | 118.93°–130.92° |
| γ = 0 | — | 11.58° | — | 0.508 / 2.03 | 5.008 | 0.284 | 11.58°–14.47° |

30° 臂的理论高度为 0.835 mm，实际高度为 0.530 mm，仅 2.12 个粒距。末 5 ms 角度的变幅小于 0.33°，与重力修正参考仍差 12.05°。按理论高度估计，已登记的 standard 与 fine 分别提供约 5.2 和 8.4 个纵向粒距，可用于检验这项偏差对分辨率的依赖。零张力臂的足印半径在六臂中最大。

### 毛细管

两臂从平液面出发，初始管内有 70.92 mg 液体。60 ms 时，30° 内壁产生凹弯月面，140° 内壁产生凸弯月面。亲水臂最后 5 ms 的相对高差继续从 +4.399 mm 增至 +4.795 mm，疏水臂同期由 −4.332 mm 降至 −4.480 mm。表中外池位移均以各自初态为零点。

| 内壁角 | 内外高差 / Jurin（mm） | 达到 Jurin 比例 | 近壁减中心（mm） | 管内末态质量（mg） | 等效进液柱高（mm） | 外池位移（mm） |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 30° | +4.795 / +5.618 | 85.35% | +0.809 | 131.58 | +3.990 | −1.691 |
| 140° | −4.480 / −4.969 | 90.15% | −0.351 | 10.97 | −3.943 | −0.234 |

亲水臂外池降幅为浸深的 31%，高于自由截面积估算的 0.87 mm。疏水臂的末态近壁液面仍比管口高 0.567 mm。中管 Bond 数为 0.678，半径毛细时间为 12.3 ms。入口至杯底的 1.1 mm 间隙约为 2.56 个 base 粒距，圆壁和浸入端附近的离散采样值得在后续加密时复核。

### 方块变球

36 ms 时，基线凸包球度从 0.8060 升至 0.9972，零张力臂保持 0.8060。基线中心维里压差为 39.17 Pa，其中压缩项为 +101.70 Pa、表面项为 −62.53 Pa、互斥项为 0。与 58.03 Pa 的 Laplace 标度相差 −32.5%。最后四分之一个窗口的外层端点均值为 39.66 Pa，标准差 0.51 Pa。外壳和核心的平均 ρ/ρ₀ 分别为 1.00318、1.00151，比值 1.00167。剖面能看见粒子排成径向层，所测外壳平均密度仅高出核心 0.17%。

将表面张力从 0.072 增至 0.144 N/m，中心机械压差增为 2.04 倍。高黏度臂保持相同张力，末态互斥项为 +0.032 Pa。四臂均完成 144 个外层间隔，拒步数均为零。

| 36 ms 工况 | 球度 | 压缩 + 表面 + 互斥（Pa） | 中心机械压差（Pa） | Laplace（Pa） | 外壳 / 核心密度 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 常规水 | 0.9972 | +101.70 − 62.53 + 0 | 39.17 | 58.03 | 1.00167 |
| 双倍张力 | 0.9982 | +204.43 − 124.35 + 0 | 80.08 | 116.06 | 1.0031 |
| 40 倍黏度 | 0.9978 | +119.19 − 83.99 + 0.032 | 35.23 | 58.03 | 1.0015 |
| 零张力 | 0.8060 | 0 + 0 + 0 | 0 | 0 | 0.8524 |

### 双滴合并

常规水在 0.96 ms 首次成为一个连通分量，40 ms 的截面半径为 1.872 mm，惯性轴比为 1.217，仍有形状振荡。零张力臂也在 1.92 ms 达到单分量，随后液体横向铺开并碎裂，40 ms 时有 41 个分量，最大分量仍含 94.67% 的液体质量。常规水臂原生求解耗时 493.3 秒，125 个外层间隔产生 134 个接受段及 9 次牛顿触顶拒绝，最长接受段 8.49 秒。零张力臂耗时 20.1 秒。两臂采用共同的固定相机，完整包含碎片。

将运动黏度提高 40 倍后，首次成为单分量的时刻为 1.28 ms，末态轴比降至 1.034，显示形状振荡更为充分地衰减。另一对照把右滴半径从 1.6 mm 减至 1.2 mm，两表面起始间隙相同，40 ms 时也只剩一个液团。

| 工况 | 首次单分量（ms） | 40 ms 分量数 | 最大分量质量占比 | 中截面液颈（mm） | 惯性轴比 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 常规水 | 0.96 | 1 | 100% | 1.872 | 1.217 |
| 40 倍黏度 | 1.28 | 1 | 100% | 1.993 | 1.034 |
| 不等半径 | 0.96 | 1 | 100% | 1.743 | 1.020 |
| 零张力 | 1.92 | 41 | 94.67% | — | 3.856 |

### 涂层互换

采用 33.15 µL 液桥时，两种涂层次序均在拉开阶段失去跨板连通。亲水上板的末态转移率为 100%，亲水下板为 0%，两个末态一直保持到 130 ms。全程液体连通分量数均为 1。轨迹显示接触线从疏水板脱附，液体完整地跟随亲水板，双侧同时带有独立残滴的帧数为零。亲水上板的悬滴在保持段仍有细颈，表中转移率对应 130 ms 的归属。用每帧的粒子归属重新求和，质量分区总和与活跃质量完全一致，各列与归档质量的最大差为 6.1 × 10⁻²⁰ kg。

| 亲水侧 | 最后跨接 → 首次持续分离（ms） | 最后跨接内颈半径（mm） | 末态下板 / 上板（mg） | 末态桥连 / 游离（mg） | 最低段内 det F | 原生耗时 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 下板 | 25.5 → 26.0 | 0.795 | 33.152 / 0 | 0 / 0 | 0.9811 | 25.42 分钟 |
| 上板 | 71.0 → 72.0 | 0.665 | 0 / 33.152 | 0 / 0 | 0.9764 | 29.06 分钟 |

## 数值耗时与独立审计

正式运行共 22 个原生阶段、2,508 个接受段。独立轨迹重放报告的流固穿透、固固相交、四面体反转均为 0。每个阶段的起止液体质量一致，单粒子质量最大变化为 0。原生质量与基准输入质量独立求和的最大差为 1.26 × 10⁻¹⁷ kg。每个阶段的 `steps.csv`、`joint_timing.csv`、`rejections.csv` 与 `segments.csv` 均与原文件逐个核对 SHA-256，共 88 个文件。

| 套件 | 完整臂数 | 接受段 | 牛顿触顶拒步 | 原生耗时合计（分钟） |
| --- | ---: | ---: | ---: | ---: |
| 静滴 | 6 | 872 | 122 | 151.28 |
| 毛细管 | 2 | 245 | 5 | 47.59 |
| 方块变球 | 4 | 576 | 0 | 3.67 |
| 双滴合并 | 4 | 525 | 25 | 17.69 |
| 涂层互换 | 2 | 290 | 30 | 54.48 |
| 合计 | 18 | 2,508 | 182 | 274.71 |

毛细管两臂为 27.46 / 20.13 分钟，涂层互换两臂为 25.42 / 29.06 分钟。按 15 分钟止损约定，毛细管的 `r_small`、`r_large`、`neutral_90`，以及涂层互换的 `rigid_wettable_lower`、`rigid_wettable_upper`、`no_wetting` 均交付三档受控输入与原生体检，完整动力学实跑延后。本轮毛细管结论限于中管径。所有已报告实跑均使用 CUDA，包括 734 粒子的软板臂。

本批最高原生跟踪设备分配为 1,414.4 MiB，来自 base 亲水毛细管。standard、fine 的记录是输入体检，完整速度和显存峰值仍待实跑。工程回归 `python -m pytest -q` 为 **47 passed**（22.85 秒），涵盖真实 CPU/CUDA 发射与流出、兼容旧 JSON、切片轮廓、驱动时钟、质量核对及新增物理探针。求解器工作树复核为干净。

本批外层牛顿迭代上限为 80，速度修正阈值为 10⁻⁵ m/s。原生停止准则同时检查位移方向的无穷范数除以步长，以及每个自由节点的梯度无穷范数除以节点质量和实际步长。拒步文件中的 `gradient_norm` 是整场梯度二范数，保留了原始单位。即使它的数量级很小，小质量粒子仍可能无法通过逐节点检验。拆半后求解器重新尝试同一物理区间。求解器参数（`sphandipc/SOLVER_PARAMETERS.md`） · 牛顿停止准则（`sphandipc/src/newton.cpp`）

强润湿的 30° 静滴把 125 个外层间隔拆成 230 个接受段，完整 40 ms 耗时 98.53 分钟。105 次拒步全部记录为牛顿触顶，最慢接受段 34.24 秒。拒步末次速度修正的中位数为 7.98 × 10⁻⁵ m/s，整场梯度二范数中位数为 1.49 × 10⁻¹⁵，最深拒步发生在两次拆半之后。30° 臂接受段中的流体项占 57.0%，60° 臂为 52.6%，后者线性求解占 32.3%。

## 复跑与查证

例如从仓库根目录执行以下命令，可重跑配对的两个软板臂。完整套件省略 `--arms`。

```powershell
$batch = bench suite run g1_coating_swap --arms soft_wettable_lower soft_wettable_upper
$review = Join-Path $batch review
bench compare $batch --out $review
python scripts/common/collect_native_diagnostics.py $review
```

各臂的 `steps.csv` 给出接受段耗时、牛顿迭代与线搜索数。`joint_timing.csv` 细分耗时并记录求解器显式跟踪的设备内存。`rejections.csv` 给出拒绝的尝试区间、外层帧、拆分深度和原始原因。逐阶段诊断表中的接受段耗时取自步表，整段墙钟取自实际原生进程，涵盖拒步重算与文件输出。完整轨迹可以直接执行 `bench audit <run>` 和 `bench measure <run>` 复核。[工作流与本地归档命令](../guides/workflow.md#group-1-完整-cuda-对照与本地影片)
